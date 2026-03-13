import pandas as pd
import pvlib
import os

# 设置输出目录（统一路径变量）
output_dir = r"输出文件位置"  # 使用相对当前目录的路径
output_path = os.path.join(output_dir, '文件名设置.csv')#修改文件名建议备注月份

# 确保输出目录存在（自动创建）
os.makedirs(output_dir, exist_ok=True)  # 替换原来的判断逻辑

# 假设 CSV 文件中包含至少 'fid', 'lat', 'lon' 三列
csv_filename = r"坐标保存文件夹路径"
df = pd.read_csv(csv_filename)

# 设置计算时间，这里以 每10分钟为例
times = pd.date_range(start='2024-9-22 07:00', end='2024-9-22 19:00', freq='10min', tz='Asia/Shanghai')

# 设置一个 Linke 湿度因子，这个值可以根据实际情况选取，一般在 2 到 5 之间
linke_turbidity = 3

# 定义一个函数，用于计算某个坐标点的清空辐射模型结果
def compute_diffuse_irradiance(lat, lon, altitude=433):
    # 创建地点对象
    location = pvlib.location.Location(latitude=lat, longitude=lon, tz='Asia/Shanghai', altitude=altitude)
    # 计算清空模型结果，指定使用 Ineichen 模型
    clearsky = location.get_clearsky(times, model='ineichen', linke_turbidity=linke_turbidity)
    # 返回散射辐射 DHI
    return clearsky['dhi']

# 对于 CSV 中的每个点，计算其散射辐射时间序列
results = []
for index, row in df.iterrows():
    fid = row['FID']
    lat = row['lat']
    lon = row['lon']
    altitude = row.get('altitude', 433)  # 使用安全的 get 方法获取可选字段

    # 计算散射辐射（DHI）的时间序列
    dhi_series = compute_diffuse_irradiance(lat, lon, altitude)

    # 转换为 DataFrame 并添加元数据
    dhi_df = dhi_series.reset_index().rename(columns={'index': 'time'})
    dhi_df['fid'] = fid
    dhi_df['lat'] = lat
    dhi_df['lon'] = lon

    results.append(dhi_df)

# 合并结果并保存
results_df = pd.concat(results, ignore_index=True)

try:
    results_df.to_csv(output_path, index=False)
    print(f"散射辐射结果已保存至：{os.path.abspath(output_path)}")
except Exception as e:
    print(f"保存失败，错误信息：{str(e)}")