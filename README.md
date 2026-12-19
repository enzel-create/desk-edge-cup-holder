# 桌边杯架的渐进优化与持载分析

**Enze Li**　·　Independent Researcher　·　[ORCID 0009-0000-7743-1878](https://orcid.org/0009-0000-7743-1878)　·　[@enzel-create](https://github.com/enzel-create)

**Desk-edge cup holder · SIMP, BESO and time-dependent finite element analysis**

把杯架做轻之后，刚放上杯子时和持续放置四天后，哪一版托盘下沉得更少？这个项目记录了 15 版桌边杯架的结构迭代，并选取杯形接口相同的 M6 双 B4 与 M7 S6，比较打印成本和持载挠度。

## M7 S6 成品实拍

| 桌边安装 · Installed | 双夹臂与托盘 · Assembly |
|:---:|:---:|
| <a href="images/01_Installed_photo.jpg"><img src="images/01_Installed_photo.jpg" width="292" alt="M7 S6 夹在木桌边缘，玻璃杯穿过护环，杯底落入托盘"></a> | <a href="images/02_Assembly_photo.jpg"><img src="images/02_Assembly_photo.jpg" width="292" alt="白色 PLA 杯架侧面，双夹臂的上部和下部分别连接护环与托盘"></a> |

早期的 V11 曾把玻璃杯卡在护环上，杯底悬空。左图中，玻璃杯的下部能穿过 M7 S6 的护环，杯底落入托盘。右图可以看到护环、托盘与两只夹臂的位置。点击照片可看完整尺寸。

两张照片对应技术报告第 2.5 节图 4，仅记录装配和杯形适配。下文的 1 kg 载荷和 96 h 持载时间均为仿真输入。实拍照片保留权利，详见[许可说明](LICENSING.md)。

<details>
<summary>查看 M7 S6 桌边安装 CAD 渲染图</summary>

![M7 S6 桌边装配渲染，白色杯架悬挂在方钢管桌边](images/assembly.png)

</details>

## 最值得复核的结果

下表均为同一杯形接口、同一盘八件的切片估计或仿真。名义配合下将 1 kg 竖向载荷施加在托盘中心区域，扣除同龄空架漂移。

| 指标 | V14 · M6 双 B4 | V15 · M7 S6 |
|---|---:|---:|
| 整盘预计用料 | 86.26 g | 77.70 g |
| 预计机时 | 3 h 21 min 10 s | 3 h 09 min 41 s |
| 初始净挠度 | 0.963 mm | 0.908 mm |
| 96 h 净挠度 | 1.702 mm | 1.929 mm |
| 96 h 两臂下支承合反力 | 28.970 N | 28.974 N |

S6 每套预计节约 8.55 g 和 689 s。两版 96 h 的下支承合反力很接近，托盘下沉量仍相差约 0.227 mm。过盈量减半后，S6 的初始优势消失。所有差值先用未舍入的数值计算。

## 30 秒读数据

在仓库根目录运行以下命令。只用 Python 标准库，读取归档结果并核对成本，不启动求解器。

```bash
python results.py
```

## 复算

在空白 Python 3.11 虚拟环境下安装依赖。数值计算使用 CPU。部分 Linux 发行版需要为 Gmsh 安装系统 GLU 库。请在可写目录运行。

```bash
python -m pip install -r requirements.txt
python comparison/pair.py
python optimization/run_design.py
python optimization/cad.py
```

1. **对照计算**　pair.py 在临时目录从基础网格、体积分数和沉积数据重算 V14 与 V15，核对初始和 96 h 的净挠度、下支承反力。预期出现 V14 OK、V15 OK。
2. **优化迭代**　run_design.py 读取 B4 夹臂载荷和 F1 中间装配的反力。执行夹臂、护环及托盘的二维 SIMP 和三维 BESO，并比对六份历史 CSV 和 S6 参数。计算写到 optimization/work。该入口从存档载荷开始，不包含所有中间候选的逐次切片和自动搜索。
3. **几何重建**　cad.py 使用 optimization/reference/S6.json 中的参数，基于 B4 网格生成夹臂 STL，另外生成环、盘和止退块 STEP，输出到 optimization/build。定位销沿用已有几何，完整打印配置和全部八件见单独的 M7 S6 生产模型包。纯几何没有分区填充信息。

![二维与三维材料保留分布](images/fields.png)

## 数据范围

- [15 版汇总](comparison/reference/versions.csv) 和 [字段说明](DATA.md) 可直接查看。V11 曾在试装中卡杯。V12、V13 的切片只包含两个补换件，计算仍为整架。
- GitHub 精简包内含两版 1.95 mm 基准网格输入。完整 15 版输入在同一项目的研究归档 replication-15.zip 中。将其单独解压，在解压目录执行 python check_reactions.py。完整流程为 python run.py，含多网格、模拟循环、冲击筛查及制图，需更长时间。详见 [REFERENCE.md](comparison/REFERENCE.md)。
- [复核范围](VALIDATION.md) 列出已执行的检查。修改模型后应使用干净的工作目录，以防沿用旧的响应缓存。

## 局限

本文按等效材料和单边竖向接触计算。尚未标定该卷 PLA 的时间响应，没有证明夹具能承受的安全载荷、抗拔极限或疲劳寿命。插销与止退块计入质量，未作破坏模拟。36 500 次是数值循环数。

## English

Compare estimated print costs and predicted deflection under a sustained centred load. The matched revision saves 9.9% of filament and 5.7% of printer time. It sags less at first but more after 96 hours in the nominal model. Run python results.py for the tables, then python comparison/pair.py for the finite element check. The optimization entry point starts from archived reactions. The photographs in Figure 4 of the report and at the top of this page show the printed M7 S6 on a desk and off the desk. They document the fit of one glass. The 1 kg load and 96 h holding period are simulation inputs. No physical load rating or measured fatigue life is provided.

## 署名、许可与 AI 辅助声明

除两张实拍照片外，报告、原创图文和数值结果采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。原创程序采用 [MIT](LICENSE)。模型和可还原设计的几何输入采用 [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/)。

OpenAI Codex 辅助完成参数化建模、数值程序编写、结构优化、数据处理、可视化及文字起草。设计取舍、结果复核和发布责任由署名人承担。两张 M7 S6 实拍照片由作者提供。装配渲染图和应力云图分别来自数字模型和数值计算。模拟结果仍需独立试验验证。

Original software is covered by the [MIT License](LICENSE). The report, original documentation, figures and results, excluding the two photographs, use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Model files and design geometry use [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/).

OpenAI Codex assisted with parametric modeling, numerical programming, structural optimization, data processing, visualization and drafting. The credited creator is responsible for design decisions, review and publication. The author provided the two photographs of the M7 S6 prototype. CAD renders and stress contours are identified separately. Simulations do not establish a tested load rating or fatigue life.

[分项许可 · Licensing](LICENSING.md)　·　[AI 辅助声明 · Disclosure](AI_STATEMENT.md)　·　[引用程序 · Cite the software](CITATION.cff)
