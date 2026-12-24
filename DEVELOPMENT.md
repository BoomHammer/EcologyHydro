# 黄河流域 SWAT+ 水文模拟开发计划

更新于 2026-12-24

**阶段 4 进行中，优先解决年径流误差。** 全流域精简工程已跑通 2011–2024 年。兰州试点和干流分区方案均已回测，尚未通过全流域径流验收。坡度已修复，新增分区年度水量核算。下一步优先复核龙门至花园口的支流来水和河道损失。

## 1. 研究目标与评价口径

以重要测站的**年径流量**为主要率定和验收指标，保留**年输沙量**作为辅助诊断。检验精细地表分类能否改善模拟，按站、按年报告改善与退化。地表分类对比、CMIP6 和地表覆盖改变三组实验均沿用这一优先级。

| 项目 | 使用规则 |
| --- | --- |
| 年径流 | 用核实的公报年水量评价，统一为 m³，展示时可折算为亿 m³。仅对时段平均流量按对应秒数积分，计入闰年。 |
| 空间评价 | 同时检查各站年水量和相邻站净增量（下游减上游）。嵌套站点不能直接相加，区间差额包含支流、蓄放、取退水及河道损失。 |
| 年输沙 | 保留测站实测值、模拟值、误差和异常年份。公报记录悬移质，须核对 SWAT+ `sed_out` 的质量单位和粒级口径。 |
| 日过程 | 早 8 时水情仅辅助诊断，不作日均流量积分。逐日资料截至 2024-04-09，年值拟合不能证明洪峰或季节过程可靠。 |

**输沙的解释范围。** 现有测站记录可以检验年输沙量级。项目缺少连续的水库排沙量、库区冲淤及淤地坝、梯田等工程资料，难以分离人工干预与地表覆盖的贡献。输沙误差不单独阻塞径流验收，也不据此反调已冻结的水文参数。若水沙同时异常，仍要检查共同的降雨、汇流和水库过程。资料补齐前，输沙情景结果仅作探索性分析，不据此判定地类方案优劣。

## 2. 数据、时段与进度

| 阶段 | 已完成 | 依据与限制 |
| --- | --- | --- |
| 0 环境 | 固定 SWAT+ 62.0.1、Python 运行器和 Ames 示例 | [配置](config.yaml)记录内核哈希，环境见 `locks/`。示例验证运行链路。 |
| 1 观测 | 整理 11 个径流站、10 个输沙站及区域用水、库蓄水资料 | [数据目录](data/DATA_CATALOG.md)和[观测口径](project/data_review/hydrology/OBSERVATION_DECISION.md)。2011–2020 年部分原公报和旧站坐标仍需核实。 |
| 2 输入 | 完成 300 m 地形河网、HWSD 土壤、地类映射及 AgERA5 逐日气象 | 复用现有地形成果，保留控制面积、站位和水体连接标记。48 个细类保留面积比例，半小时雨强仍为假设。 |
| 3 基准 | 建成 335 条河段、2,423 个 HRU 的精简工程，接入农业灌溉、两座源头湖泊、龙羊峡和刘家峡 | [工程验收](experiments/stage3/baseline/acceptance.json) · [建模记录](project/data_review/stage3/history.md)。原基准 `baseline` 保留，`width_mainstem` 为阶段 4 的未率定参照。 |
| 4 率定 | 完成兰州试点、干流分区和开发期回测 | [算法复核](STAGE4_REVIEW.md)记录问题、证据及修正顺序。现有方案留作对照。 |

- **2011–2013 年预热**，不计入拟合。若要评价 2011 年，需补充更早的驱动数据。
- **2014–2019 年率定**，按[观测筛选表](data/Preprocessed/stage3/annual_screen.csv)选样。兰州已核实 5 年，缺 2017 年。下游分区试算使用待核年表，仅作探索。
- **2020–2024 年开发回测**，这些年份已参与诊断，后续需另留未参与方案选择的资料做独立验证。唐乃亥于 2024-08-01 迁站，衔接核实前隔离该站 2024 年记录。

## 3. 阶段 4 径流复核

| 问题 | 已完成 | 当前限制 |
| --- | --- | --- |
| 河段坡度 | [沿同一主支累加长度和落差](src/ecologyhydro/stage3/domain.py)，在保留断面同步重置。335 条河段与[独立回溯](project/data_review/stage4/regional_v2_slopes.csv)一致。 | 修正几何后 44 个站年 MAE 从 66.25 变为 66.51 亿 m³，仍需核实 DEM 平坦段和满岸宽度。 |
| 上游降水 | 驱动仍为 `data/Climate/AgERA5_v2`。在相同 300 m 像元上[对比气象产品](experiments/stage4/runoff_v3/precipitation.csv)。2021–2024 年龙羊峡以上 AgERA5 与 CMFD prec 年均为 855.8、717.7 mm。 | 公报折算为 545.5 mm，统计边界略有差别。年报降水 CSV 只用于核对，尚无充分依据直接订正。 |
| 用水与调蓄 | 关闭原有灌溉代理，在[七区年度水量表](experiments/stage4/runoff_v3/water_ledger.csv)中扣除含调出的地表耗水，以分区蓄变量替换已模拟的人工库蓄变量。地下水单列。 | 仅用于历史年尺度诊断。缺少逐日调度与回归水位置，2014 年部分库蓄和 2018 年用水等缺测。2016、2017 年共 4 个断面年水量不足，保留缺口，未作为有效径流。 |
| 分区率定 | [按区间增量独立检查渗漏](experiments/stage4/runoff_v3/loss_constraints.csv)，同时评价测站总量，不再联动调整前两段参数。 | 兰州至头道拐只有 2 个配对年。其余两段的训练期水量已偏少，无法据此认定实际导水率。 |

**同样本回测。** 仅比较与年度核算边界重合的 6 站 25 个站年，平均绝对误差从原参照的 66.08 降到 45.18 亿 m³。头道拐、龙门变差。新方案假设兰州以下 52 个干流河段渗漏为零，用于检验水量是否充足，不能当作实测参数。该结果包含外部年度核算，不能推广到全部 11 站或直接用作未来情景基准。

**最新年度校正。** 2022–2024 年[七站相对 RMSE](experiments/stage4/runoff_v6/relative_rmse_pct.csv)从 v4 的 13.74% 降至 v5 的 12.66%、v6 的 11.63%。v6 历史留年误差升至 25.01%，地类测试中校正明显缩小了径流变化。保留 v5 为重建基线，v6 仅作对照。优先核实历史观测和龙门区间水量，情景分析保留原始差值。

[本轮方法与结果](STAGE4_REVIEW.md) · [站点指标](experiments/stage4/runoff_v3/station_scores.csv) · [区间收支](experiments/stage4/runoff_v3/reach_budget_m3.csv) · [兰州试点](experiments/stage4/lanzhou_v1/index.html) · [旧分区方案](experiments/stage4/regional_v2/index.html)

## 4. 后续实验

| 阶段 | 实验与约束 |
| --- | --- |
| 5 地表分类对比 | 优先比较精细细类、同图聚合大类、ESA 和 Copernicus。统一网格、河网、土壤、气象、观测和 HRU 筛选，报告地图年份、保留面积及 HRU 数。先固定共同参数，再按相同自由度和预算分别率定。精细图与产品同时报告输沙，细类与大类重点比较径流。 |
| 6 CMIP6 | 选择配套的历史与未来模拟，记录模式、成员、SSP、时段和许可。统一单位、日历和偏差订正流程，固定地类与管理，说明调度假设及多模式不确定性。现有 14 年气象不足以代表 30 年气候态。 |
| 7 地表覆盖改变 | 明确区位、类别和面积转换，同步调整管理与灌溉，保护水体并检查面积守恒。固定历史气象和水文参数，逐站报告径流与输沙变化，基准接近零时只报绝对量。 |
| 8 归档复现 | 保存数据来源、代码版本、输入标识、参数、随机种子、日志与评价。复现至少一个基准和一个情景，保留未改善及失败的结果。 |

正式地类对比前还需统一排除地表的面积口径，复核作物物候、轮作、稻田蓄水、温室、城市透水区及土层约束。原生分辨率影响与分类精细度分开分析。

## 5. 复现与工程规范

以下为项目根目录下的独立入口。阶段 4 沿用 [config.yaml](config.yaml) 指定的 `width_mainstem` 工程、历史运行和观测筛选表。修改方案时另设输出目录，保留原始基准和已冻结的试验档案。

```powershell
# 在新目录构建使用修正坡度的阶段 3 基准
& .venv/python.exe scripts/run_stage3_baseline.py project/stage3/my_baseline experiments/stage3/my_baseline

# 按 stage4_runoff 配置构建或复用两套工程。只复核已有结果时加 --report-only
& .venv/python.exe scripts/run_stage4_runoff.py

# 补充陆地、含水层年度输出并做分区校正。已有输出可加 --report-only
& .venv/python.exe scripts/run_stage4_balance.py

# 复核 v4 并运行独立目录中的 v5 年度统计校正，无需再运行 SWAT+
& .venv/python.exe scripts/run_stage4_joint.py

# v6 首次运行增加一组地类对照，归档后可加 --report-only 复算
& .venv/python.exe scripts/run_stage4_ensemble.py

# 阶段 4 回归测试
& .venv/python.exe -m pytest scripts/test -q
```

旧试验完整入口为 `scripts/run_stage4.py` 和 `scripts/run_stage4_regional.py`，默认包含输沙步骤。分区入口依赖第一轮冻结档案及 `project/data_review/hydrology/annual_reconciliation.csv`。仅运行径流步骤不会生成完整水沙报告。

- `scripts/` 放命令入口，`src/ecologyhydro/` 放实现，测试放 `scripts/test/`。Python 遵循 Ruff，`AGENTS.md` 仅由人工修改。
- `data/Preprocessed/` 保存可复用中间数据，`project/` 保存基础工程，`project/data_review/` 保存核查依据，`experiments/` 按方案隔离运行目录。超过 100 MB 的一次性中间文件在核验后及时清理。
- 面向 Ryzen 3700X / 32 GB，复用公共输入，气象分块处理。阶段 4 最多并行 4 个独立 SWAT+ 进程，每进程 1 个数值线程，按内存和 I/O 调整。

## 6. 方法与资料来源

- [SWAT+ 62.0.1 安装](https://docs.swat.tamu.edu/62.0.1/getting-started/install/) · [Ames 固定示例](https://github.com/swat-model/swatplus/tree/6f515368525e7d84089ae0f9d33f4c9115de5679/refdata/Ames_sub1) · [气象](https://docs.swat.tamu.edu/62.0.1/model-theory/climate-weather/) · [土壤](https://docs.swat.tamu.edu/62.0.1/input-reference/sol/) · [土地利用](https://docs.swat.tamu.edu/62.0.1/input-reference/lum/)
- [率定方法](https://docs.swat.tamu.edu/62.0.1/calibration/) · [率定与验证流程](https://swat.tamu.edu/media/39989/kannan-2.pdf) · [Knoben 等，2019，NSE 与 KGE 的解释](https://doi.org/10.5194/hess-23-4323-2019)
- [河道损失](https://docs.swat.tamu.edu/62.0.1/model-theory/channels/) · [黄河下游主槽宽度表 1](https://www.geog.com.cn/EN/abstract/article/0375-5444/51508) · [水库与湿地过程](https://docs.swat.tamu.edu/62.0.1/model-theory/reservoirs-wetlands/) · [刘家峡 2018 年排沙记录](https://news.cnr.cn/native/city/20180928/t20180928_524372488.shtml)
- 《黄河水资源公报》及其他数据版本、单位和限制见[数据目录](data/DATA_CATALOG.md)。兰州年值核对依据见 `config.yaml` 的 `annual_crosscheck`。
