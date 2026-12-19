# 数据说明 · 15 种装配与 19 盘切片

**Enze Li**　·　Independent Researcher　·　[ORCID 0009-0000-7743-1878](https://orcid.org/0009-0000-7743-1878)　·　[@enzel-create](https://github.com/enzel-create)

字符编码为 UTF-8，部分 CSV 带 BOM。ID 按版本排序，key 为设计代号，configuration 为装配名称。程序从 0 编号，V01 对应索引 0。归档输入 gc0 至 gc18 的编号对应切片任务，同一版可能分盘或复用零件。组合逻辑见 grid.py 的 route 函数。

| 表格 | 内容与单位 |
|---|---|
| versions.csv | 每种装配一行。scope 为切片范围。slice_g 含附着边，installed_g 为装机质量，slice_s 为预计秒数。|
| static.csv | 初始接触工况。lower_N 为两臂下支承反力之和。total_mm 为总位移，net_mm 为相对空架的净位移。|
| hold.csv | hours 为持载小时。net750_mm、net1000_mm 已扣同龄空架漂移。N750、N1000 为相应杯重下的下支承合反力。|
| load.csv | 四个载荷位置的质量扫描和应力。kg 为杯与内容物的总质量。|
| grid.csv | 网格尺寸、单元数、反力、位移、应力和力平衡残差。|
| perturb.csv | 过盈比例、柔量倍率和时间步敏感性。first_cross_h 是预测交叉小时数，空值表示未获得交叉点。|
| sensitivity.csv | 以 8、11、15 MPa 为参考的敏感性及移除预紧的计算。空白交点表示在 2 kg 内未达到设定筛查线。|
| cycle.csv | 每档杯重按 4 s 加载、4 s 卸载，保存部分循环的状态。global_history 指标按完整历程汇总，在同一工况中重复列示。|
| drop.csv | 无阻尼能量等效释放。h_mm 是释放高度，F_N 是等效力，不能代替动态破坏试验。|

## 版本汇总表的主要符号

- N_empty、N_750g、N_1kg 为空载和两档载荷的初始下反力，单位 N。empty96_N、full96_N 是 96 h 时的空载及 1 kg 下反力。
- d1_mm、d96_mm 是 1 kg 初始和 96 h 净挠度。d750_mm、d750_96_mm 对应 0.75 kg。下沉为正。
- VM1_MPa、s1_MPa 分别为 1 kg 下的 von Mises 和最大拉主应力指标。armP995_MPa 为夹臂体积加权 99.5 百分位。eq10_MPa 为模拟循环热点指标。
- line11_kg 为筛查线的估算交点。retention96 对应空载下支承反力的保留比例。两者均不能直接换算为安全承重。
- 经济算例使用材料 20 美元/kg、机时 1 美元/h，未计人工、研发和报废。数值均为切片预计或模型预测。V12 与 V13 仅补环盘，V14 与 V15 才是末两版同口径整套比较。

数值结果采用 CC BY 4.0。设计几何采用 CC BY-NC-SA 4.0。详见[分项许可](LICENSING.md)与[AI 辅助声明](AI_STATEMENT.md)。
