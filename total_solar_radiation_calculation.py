import pandas as pd

# 1. 读取 CSV
#    a) dhi 来源于 diffuse_3.csv
df_dhi = pd.read_csv(
    r"散射辐射结果文件路径",
    usecols=['fid', 'lon', 'lat', 'dhi']
)

#    b) 其余字段来源于 bdj2.pd&pf_[3].csv
df = pd.read_csv(
    r"pd、pf结果文件路径",
    usecols=['fid', 'lon', 'lat', 'solar_radiation', 'PD', 'PF', 'hour', 'minute']
)

# 2. 转换数据类型
for col in ['solar_radiation', 'PD', 'PF']:
    df[col] = pd.to_numeric(df[col], errors='coerce')
df_dhi['dhi'] = pd.to_numeric(df_dhi['dhi'], errors='coerce')

# 3. 合并 df 和 df_dhi
#    按照 fid、lon、lat 三列做左连接，确保所有辐射数据都能对应上相应的 dhi
df = df.merge(df_dhi, on=['fid', 'lon', 'lat'], how='left')

# 4. 计算 D（保持原有规则）
df['D'] = df['solar_radiation'] * df['PD'] + df['dhi'] * df['PF']

# 5. 生成时间字段
df['time'] = (
    df['hour'].astype(int).astype(str).str.zfill(2)
    + ':' +
    df['minute'].astype(int).astype(str).str.zfill(2)
)

# 6. 透视表
pivot = (
    df.pivot_table(index=['fid', 'lon', 'lat'],
                   columns='time',
                   values='D')
      .reset_index()
)
pivot.columns.name = None

# 7. 保存为 CSV
pivot.to_csv(
    r"汇总结果保存位置",
    index=False
)
print("已将汇总结果保存")
