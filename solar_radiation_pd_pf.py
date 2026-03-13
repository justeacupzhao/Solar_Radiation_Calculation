import csv
import datetime
import math
import os
import warnings
from multiprocessing import Process, Queue

import geopandas as gpd
import numpy as np
from pysolar import radiation
from pysolar.solar import get_altitude, get_azimuth
from shapely.geometry import Point, LineString
from shapely.ops import polygonize

warnings.filterwarnings('ignore')


def get_angle_dic(_images_path):
    """
    读取存储旋转角度及坐标信息的csv文件，跳过表头，返回列表
    每行包含：[fid, lon, lat, ...]
    """
    image_list = []
    with open(_images_path, mode='r', encoding='utf-8') as f:
        lines = csv.reader(f)
        for num, line in enumerate(lines):
            if num == 0:  # 跳过表头
                continue
            image_list.append(line)
    return image_list


def process_shp(streetview_shp):
    """
    处理经过语义分割之后的shp文件，包括：
    1. 将原始图像中心移动到(0,0)
    2. 按比例缩放（从326转到180）
    3. 筛选出属性value不为0的区域（认为是天空区域）
    """
    gdf = gpd.read_file(streetview_shp)
    gdf['geometry'] = gdf['geometry'].translate(xoff=-326 / 2, yoff=-326 / 2)
    gdf['geometry'] = gdf.scale(xfact=180 / 326, yfact=180 / 326, origin=(0, 0))
    streetview_gdf = gdf[gdf['value'] != 0]
    return streetview_gdf


class UTC(datetime.tzinfo):
    """UTC时区设置"""
    def __init__(self, offset=0):
        self._offset = offset

    def utcoffset(self, dt):
        return datetime.timedelta(hours=self._offset)

    def tzname(self, dt):
        return "UTC+%s" % self._offset

    def dst(self, dt):
        return datetime.timedelta(hours=self._offset)


def get_PF(streetview_gdf):
    """
    计算漫射辐射比例PF，流程与原函数类似，不依赖时间。
    """
    # 构造天区
    lstx = [i * 90 / 8 for i in range(1, 9)]
    mls = [LineString(Point(0, 0).buffer(i).exterior.coords[:]) for i in lstx] + \
          [LineString(((0, 0), (math.cos((22.5 * i / 360) * 2 * math.pi) * 95,
                                    math.sin((22.5 * i / 360) * 2 * math.pi) * 95))) for i in range(16)]
    gmls = gpd.GeoSeries(mls, name='geometry').reset_index()
    polar = list(polygonize(gmls['geometry'].unary_union))
    gdf = gpd.GeoDataFrame(polar, columns=['geometry'])
    gdf['area'] = gdf['geometry'].area

    if streetview_gdf.empty:
        PF = 0
    else:
        dfv = gpd.overlay(streetview_gdf, gdf, how='identity')
        dfv['area2'] = dfv['geometry'].area
        dfv['inner_zenith'] = dfv['geometry'].apply(lambda x: 90 - Point(0, 0).distance(x))
        dfv['outer_zenith'] = dfv['geometry'].apply(lambda x: 90 - Point(0, 0).hausdorff_distance(x))
        dfv['centroid_zenith'] = dfv['geometry'].apply(lambda x: 90 - Point(x.centroid.x, x.centroid.y).distance(Point(0, 0)))

        def get_pf(x):
            gaz = x['area2'] / x['area']
            theta2 = (x['outer_zenith'] / 360) * 2 * np.pi
            theta1 = (x['inner_zenith'] / 360) * 2 * np.pi
            thetaz = (x['centroid_zenith'] / 360) * 2 * np.pi
            cos_theta2_1 = np.cos(theta2) - np.cos(theta1)
            cos_thetaz = np.cos(thetaz)
            return gaz * cos_theta2_1 * cos_thetaz

        dfv['vl'] = dfv.apply(get_pf, axis=1)
        PF = np.nansum(dfv['vl']) / 16
    return PF


def convert_solar(altitude, azimuth):
    """
    将太阳高度角和方位角转换为二维平面坐标，
    采用与原代码相同的分段转换方式。
    """
    if azimuth < 90:
        az = 90 - azimuth
        vx = np.cos((az / 360) * 2 * np.pi) * (90 - altitude)
        vy = np.sin((az / 360) * 2 * np.pi) * (90 - altitude)
    elif 90 <= azimuth < 180:
        az = azimuth - 90
        vx = np.cos((az / 360) * 2 * np.pi) * (90 - altitude)
        vy = -np.sin((az / 360) * 2 * np.pi) * (90 - altitude)
    elif 180 <= azimuth < 270:
        az = azimuth - 180
        vx = -np.sin((az / 360) * 2 * np.pi) * (90 - altitude)
        vy = -np.cos((az / 360) * 2 * np.pi) * (90 - altitude)
    else:  # 270 <= azimuth < 360
        az = azimuth - 270
        vx = -np.cos((az / 360) * 2 * np.pi) * (90 - altitude)
        vy = np.sin((az / 360) * 2 * np.pi) * (90 - altitude)
    return vx, vy


def compute_solar_parameters(lng, lat, streetview_gdf, dt):
    """
    对于指定的经纬度和时间dt，计算太阳高度角、方位角、直射辐射量；
    同时利用街景矢量数据判断该时刻的太阳位置是否处于天空区域，
    从而计算PD值：如果太阳点在sky区域内，则PD = cos(altitude_r)，否则为0。
    """
    altitude = get_altitude(lat, lng, dt)
    azimuth = get_azimuth(lat, lng, dt)
    solar_radiation = radiation.get_radiation_direct(dt, altitude)

    # 将角度转为弧度，注意360度对应2π
    altitude_r = (altitude / 360) * 2 * np.pi
    azimuth_r = (azimuth / 360) * 2 * np.pi

    # 计算太阳在二维平面上的投影坐标
    vx, vy = convert_solar(altitude, azimuth)
    # 构造一个GeoDataFrame用于空间查询
    gdf_point = gpd.GeoDataFrame({'geometry': [Point(vx, vy)],
                                  'cos_altitude_r': [np.cos(altitude_r)]})
    # 空间连接判断该点是否在街景sky区域内
    join_result = gpd.sjoin(gdf_point, streetview_gdf, how='left', predicate='within')
    if not join_result.empty and not join_result['index_right'].isna().all():
        PD = np.sin(altitude_r)
    else:
        PD = 0

    return altitude, azimuth, solar_radiation, PD


def set_csv(result_name):
    """
    创建csv文件，并写入新的表头：
    ['fid', 'lon', 'lat', 'hour', 'minute', 'altitude', 'azimuth', 'solar_radiation', 'PD', 'PF']
    若文件已存在，则读取已有的复合键（fid_hour_minute）避免重复处理。
    """
    headers = ['fid', 'lon', 'lat', 'hour', 'minute', 'altitude', 'azimuth', 'solar_radiation', 'PD', 'PF']
    exist_keys = set()
    if not os.path.exists(result_name):
        with open(result_name, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(headers)
    else:
        with open(result_name, 'r', newline='') as f:
            csv_reader = csv.reader(f)
            # 跳过表头
            header = next(csv_reader, None)
            for row in csv_reader:
                # 确保这一行至少有5个字段（fid, lon, lat, hour, minute）
                if len(row) < 5:
                    continue
                key = "{}_{}_{}".format(row[0], row[3], row[4])
                exist_keys.add(key)
    return exist_keys



def set_sequence(_q, _images_list):
    """
    将输入csv中每一行的数据（fid, lon, lat, ...）放入队列中供多进程处理。
    """
    for record in _images_list:
        # 假设csv的前三列依次为fid, lon, lat
        FID, lon, lat = record[0], record[1], record[2]
        _q.put([FID, lon, lat])


def start(_q, exist_keys, shp_path, result_name, year, months, day, start_hour=7, end_hour=19):
    """
    多进程执行函数：
    对于队列中的每个fid，读取对应的shp文件，处理sky区域；
    计算PF一次；
    然后对于指定的每个月份（或日期），从start_hour到end_hour每10分钟计算一次太阳参数及PD值，
    每个时间点写入一行包含fid, lon, lat, hour, minute, altitude, azimuth, solar_radiation, PD, PF到csv。
    """
    while not _q.empty():
        record = _q.get()
        FID, lon, lat = record[0], float(record[1]), float(record[2])
        print('开始处理:', FID)

        shp_file = os.path.join(shp_path, "{}.shp".format(FID))
        if not os.path.exists(shp_file):
            print("未找到shp文件:", shp_file)
            continue

        # 处理shp文件，获取sky区域矢量数据
        streetview_gdf = process_shp(shp_file)
        # 计算PF（漫射辐射比例），仅计算一次
        PF = get_PF(streetview_gdf)

        # 对于每个指定的月份（即不同的日期），逐时计算
        for month in months:
            # 构造当天日期，时分秒稍后补充
            base_date = datetime.datetime(year, month, day, tzinfo=UTC(8))
            # 从start_hour到end_hour，每10分钟一个时间点
            for hour in range(start_hour, end_hour + 1):
                for minute in range(0, 60, 10):
                    # 如果设定结束时间为19:00，则仅取19:00这一刻
                    if hour == end_hour and minute > 0:
                        continue
                    # 构造带具体时分的datetime对象
                    dt = base_date.replace(hour=hour, minute=minute, second=0, microsecond=0)
                    altitude, azimuth, solar_radiation, PD = compute_solar_parameters(lon, lat, streetview_gdf, dt)

                    # 构造唯一键，避免重复处理（fid_hour_minute）
                    key = "{}_{}_{}".format(FID, hour, minute)
                    if key in exist_keys:
                        print("该记录已存在:", key)
                        continue

                    result_row = [FID, lon, lat, hour, minute, altitude, azimuth, solar_radiation, PD, PF]
                    # 写入结果csv
                    with open(result_name, 'a', newline='') as f:
                        writer = csv.writer(f)
                        writer.writerow(result_row)
                    exist_keys.add(key)
                    print("处理结果:", result_row)
        print("处理完毕:", FID)
        print('---' * 10)


if __name__ == "__main__":
    # 设定计算的日期信息
    year = 2025
    # 如果需要处理多个日期（按月份区分），可在此列表中设置（加减#字符符调整运行）
    #months = [3]
    #day = 20
    #months = [6]
    #day = 21
    #months = [9]
    #day = 22
    months = [12]
    day = 21
    # 文件路径设置
    shp_path = r"输入天空区域矢量图像保存文件夹地址"
    images_path = r"输入含有fid、经纬坐标文件夹地址"
    result_name = './data/yl.pd&pf_{}.csv'.format(months)

    # 进程数设置
    process_num = 1

    # 获取输入csv中保存的旋转角度及坐标信息列表
    images_list = get_angle_dic(images_path)
    # 创建并初始化结果csv文件
    exist_keys = set_csv(result_name)

    # 设置多进程队列，并将每条记录放入队列
    q = Queue()
    set_sequence(q, images_list)

    # 创建并启动多进程
    process_list = []
    for i in range(process_num):
        process = Process(target=start, args=(q, exist_keys, shp_path, result_name, year, months, day))
        print("--> 进程", i)
        process_list.append(process)
        process.start()
    for t in process_list:
        t.join()
    while not q.empty():
        pass

    print('[-] 本次太阳辐射处理完成，谢谢使用\n\n                   __Development by Phd.WangLei')

