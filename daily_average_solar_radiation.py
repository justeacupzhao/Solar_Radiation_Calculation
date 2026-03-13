import pandas as pd

# 读取原始数据
file_path = r"每日各时段辐射计算结果文件保存路径" # 替换为你的文件路径
data = pd.read_csv(file_path)

# 选择辐射量的列（从第4列开始是辐射数据）
radiation_columns = data.columns[3:]

# 计算每一行的总辐射量 (Wh/m²)
data['Daily Radiation (Wh/m²)'] = data[radiation_columns].sum(axis=1) * (1 / 6)

# 创建新的 DataFrame 包含 fid, lon, lat 和计算出的日总辐射量
output_data = data[['fid', 'lon', 'lat', 'Daily Radiation (Wh/m²)']]

# 输出为新的 CSV 文件（注意扩展名为 .csv）
output_file_path = r"日总辐射两结果保存文件路径"
output_data.to_csv(output_file_path, index=False)

print(f"数据已成功保存到 {output_file_path}")
