### 1. 项目介绍 (Project Introduction)
这是一个基于SWAT，对黄河流域进行水文模拟的项目，输出数据为几个重要测站的年径流量。需要做的实验有3个：
1. ①分别用精细的地表划分数据和现成的地表覆盖产品计算径流量和输沙量，证明精细的地表划分数据比现成的产品能更准确地模拟水文（测站流量）。②分别用精细的地表划分数据的大类和细类计算径流量，证明精细的地表划分数据比大类数据能更准确地模拟水文（测站流量）。
2. 根据CMIP6不同气候场景模拟水文变化（测站流量、输沙量）。
3. 改变地表覆盖类别后模拟水文变化（测站流量、输沙量）。
### 2. 项目结构 (Project Structure)
 
├── AGENTS.md  
├── DEVELOPMENT.md  
├── config.yaml  
├── .gitignore  
├── data/  
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;├── Preprocessed/  # 预处理后的数据  
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;├── Climate/  # 气象数据  
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;├── DEM/  # DEM数据、河流湖泊数据  
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;├── LCLU/  # 地表覆盖数据   
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;├── Soil/  #土壤数据  
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── Hydrology/  #实际的水文数据  
├── project/   # 存储计算后的基础数据，避免后续做实验时重复计算  
├── experiments/   # 存储每次实验的log、结果   
├── scripts/  # 程序入口（train.py, test.py）  
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── test/  # 各种测试模块功能的脚本  
└── src/  # 源码  

### 3. 项目背景与约束 (Context & Constraints)
**个人背景:** 我对水文模拟一窍不通，需要你经常思考，并上网查阅相关资料。
**硬件环境:** 本地单机部署，CPU：3700x，内存32Gb
### 4. 严格行为准则 (Strict Directives for Agent)
1. 必须考虑SWAT的计算速度，执行并行计算或计算加速，优化算法，保证效率。
2. 超过100mb的中间数据要及时删除，重复使用的中间数据要保存到Preprocessed目录中（不论大小）。
3. 测试用脚本必须放在scripts\test目录中，禁止直接放在scripts目录中
4. 所有提供的 Python 代码必须遵循 Ruff 的规范。
5. 本AGENTS.md文档只能由人工修改，AI Agent禁止修改。
6. 开发中如有使用到外部数据或方法，请留下参考文献