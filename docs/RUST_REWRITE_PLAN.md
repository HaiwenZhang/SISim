# Rust SI 仿真引擎 — HSPICE 全网表语法兼容与探针电压输出

**状态**　规划阶段，尚未实现或通过 HSPICE 实机验证。主体采用 Apache-2.0，移植自 ngspice 的代码保留原 BSD 类声明。

**输入契约**　直接读取用户已有的 HSPICE 顶层网表及其引用的库、子电路、IBIS（.ibs）与 Touchstone（.sNp、.ts）等原始数据文件。激励、模型、分析、扫描及测量均在网表中定义。无需额外配置文件、专用指令或手动改写。CLI 只负责选取输入、执行后端和输出目录。

**仿真输出**　按 `.TRAN` 和 `.PROBE TRAN` 返回时间序列以及指定节点的电压值。上层应用可用这些数据绘制眼图。仿真引擎不折叠波形、不生成图片、不计算眼高或眼宽。HSPICE 全语法兼容仍按版本推进。

**链路**　LFSR 或 PAT → 驱动器 → Touchstone、RLC 或 SP 模型 → 接收器。可在发送端、通道中间节点、接收端及层次子电路内设置探针。

## 1. 范围与里程碑

| 里程碑 | 用户能完成的任务 | 完成条件 |
| --- | --- | --- |
| M1 参考波形 | 提交 HSPICE 网表，由 Rust 前端适配 ngspice 47 | 两种激励和两组基准负载均返回指定电压列，通过第 5 节解析校验 |
| M2 原生 Rust 波形 | 在没有 ngspice 的环境中执行相同网表，支持 RLC 和 .sp 子电路 | 对照参考后端逐探针比较时间与电压，验证层次节点和差分极性 |
| M3 PCB 互连 | IBIS 收发器接入三类通道，支持级联 | 第 1.2 节联合仿真通过，所有通道共用第 3.3 节的输出接口 |
| M4 全语法兼容 | 原样读取目标版本全部 HSPICE 网表语法 | 第 1.1 节逐项验收，无缺失、静默忽略或未验证的语法项 |

本仓库作为独立 Rust 项目，在仓库根目录建立 Cargo workspace。`references/ngspice-47` 仅作为本地参考源码与参考后端构建来源，已通过 `.gitignore` 忽略、不纳入本仓库版本控制。M1 先验证探针解析与电压输出流程，M2 起默认使用原生引擎，禁止遇到不支持的模型时静默切回 C。首版输入为已知电气参数，PCB 几何提取和场求解单独排期。

全量兼容 ngspice 47 仍为长期目标。对照本地参考源码中的 [ANALYSES](../references/ngspice-47/ANALYSES)、[DEVICES](../references/ngspice-47/DEVICES)、[构建选项](../references/ngspice-47/configure.ac) 和 [测试入口](../references/ngspice-47/tests/Makefile.am) 维护兼容矩阵。XSPICE、完整半导体模型库、CIDER 和交互命令不阻塞首批探针波形。

### 1.1 HSPICE 兼容范围与验收

P0 建立版本化清单，记录目标 HSPICE 版本、手册版次、已启用模块和真实网表来源。当前未指定发行版，先以 [HSPICE 命令参考](https://cseweb.ucsd.edu/classes/wi10/cse241a/assign/hspice_cmdref.pdf) 和 [仿真与分析指南](https://cseweb.ucsd.edu/classes/wi10/cse241a/assign/hspice_sa.pdf) 的 B-2008.09 版启动，后续版本新增及变更语法按版次补齐。不能据此宣称已兼容所有发行版。

以下为清单分类，实际覆盖分母取自逐章枚举的指令、器件卡、选项、别名、参数组合和上下文规则。

| 分类 | 覆盖内容举例 |
| --- | --- |
| 词法和文件 | 标题、大小写、节点及层次名、引号、注释、续行、工程后缀、表达式、相对路径、.INCLUDE、.LIB/.ENDL |
| 参数与层次 | .PARAM、函数、作用域与覆盖规则、.GLOBAL、.SUBCKT/.ENDS、X 实例、条件分支、.ALTER、.DATA、重复运行 |
| 激励与器件 | V/I 独立源全部波形、PAT/.PAT、LFSR、受控源、行为源、无源及半导体器件、.MODEL、模型等级与参数 |
| SI 与扩展 | T、W、S、P 等元件、端口和耦合线、外部模型与数据引用、IBIS、Touchstone、版本相关扩展 |
| 分析与控制 | .OPTION、.TEMP、.IC、.NODESET、OP/DC/AC/TRAN、噪声、灵敏度、扫描、统计、优化、RF 和 .STATEYE 等专用分析 |
| 输出与测量 | .PROBE、.PRINT、.PLOT、.MEASURE 的触发与目标、窗口、表达式、跨分析引用、输出选择和错误行为 |

- 前端按“源文件与位置 → 语法树 → 名称和参数绑定 → 展开电路与分析任务 → 后端”分层。保留引用链、层次路径和原始语句。禁止将未知选项丢弃后继续仿真。
- 各条目分别登记**解析、展开、执行、结果对照**四列状态。每种合法形式有正例，边界和非法组合有反例。解析成功但后端缺失时，明确报告文件、行号、语句及缺失能力。
- 从 P0 起每阶段新增覆盖，按目标版本用可用的授权 HSPICE 环境或带版本信息的参考输出对照位序、默认值、波形、测量值和错误行为。ngspice 只作电路数值对照。没有 HSPICE 证据的条目标为待验证。
- M4 要求语法清单全部通过解析与适用的展开测试。只有执行及结果对照也全部通过，才能声明对应版本的仿真兼容。加密模型和专有外部运行库分别登记语法识别与实际可执行性，受阻项保留在清单内。

### 1.2 HSPICE 外部模型接口与文件语法

HSPICE 元件卡决定如何连接和选择模型，IBIS 与 Touchstone 规范决定文件内容如何解析。三者分别维护版本和测试清单。P0 建立文件解析与引用测试，M3 必须跑通联合仿真，M4 逐项补齐目标版本支持的所有写法。用户无需将模型转换为子电路或中间表格。

#### IBIS 缓冲器

依据 [HSPICE B 元件说明](https://cseweb.ucsd.edu/classes/wi10/cse241a/assign/hspice_sa.pdf#page=216) 和 [IBIS Open Forum 规范](https://ibis.org/ver7.2/)。以下为接收器引用片段，示例文件与模型名待测试夹具提供。

```spice
Brx vdd 0 pad_rx logic_rx
+ BUFFER=1 FILE='models/io.ibs' MODEL='RX_IN'
```

- 按目标 HSPICE 版本解析 B 卡的 FILE、MODEL、BUFFER、端子顺序、电源和参考节点、输入输出、使能、角点及封装选项。按缓冲器类型验证端子，不能把接收器的四节点顺序套用于驱动器。区分 HSPICE IBIS B 卡和 ngspice 行为源。
- 按文件声明的 [IBIS Ver] 解析关键字、注释、单位、NA、典型/最小/最大列及块边界。覆盖 [Component]、[Package]、[Pin]、[Model Selector]、[Model]、Model_type、C_comp、参考电压和各类模型关联。
- 接入 [Pullup]、[Pulldown]、[POWER Clamp]、[GND Clamp]、[Ramp]、[Rising Waveform]、[Falling Waveform] 及测试夹具参数。分别验证输入、输出、I/O、三态和开漏模式，检查电流方向、参考电压、角点选择和封装寄生是否重复计入。
- 用同一文件的不同模型名验证选择结果，比较静态 I/V、动态 V/T 及接收端阈值判决。缺少模型、未知关键字、缺失必需表格或不支持的外部模型应定位到文件及行号。

#### Touchstone S 参数网络

依据 [HSPICE S 元件说明](https://dartec.com/MIC4120/SPICE/hspice_sim_analysis.pdf#page=168) 和 [Touchstone 2.1 规范](https://www.ibis.org/touchstone_ver2.1/)。以下两种网表写法分别测试，不能同时接入同一链路。

```spice
* Direct two-port reference
Sch pad_tx pad_rx 0 TSTONEFILE='channels/link.s2p'
```

```spice
* Equivalent model-card reference
.MODEL channel S TSTONEFILE='channels/link.s2p'
Sch pad_tx pad_rx 0 MNAME=channel
```

- 解析 S 卡的信号端口、参考节点、MNAME、TSTONEFILE、Z0、频率及延迟处理选项，验证实例参数覆盖模型参数的规则。按照目标版分别测试公共参考和独立参考端口写法。
- 支持 Touchstone 1.x、2.0、2.1 的版本化语法。解析 .s1p、.s2p、.s4p、任意 .sNp 和 .ts，处理 ! 注释、跨行记录、科学计数法、选项行、默认值、Hz/kHz/MHz/GHz、RI/MA/DB、相角单位及参考阻抗。
- 覆盖 [Version]、[Number of Ports]、[Number of Frequencies]、[Reference]、[Two-Port Data Order]、[Matrix Format]、[Mixed-Mode Order]、[Network Data]、[Noise Data] 和 [End] 等块。校验完整及三角矩阵、端口方向、混合模顺序、每端口阻抗与频点数量。
- 先以非互易二端口验证 S21/S12 未对调，再用四端口验证差分极性和串扰。频域比较复数矩阵，瞬态验证直流处理、插值、延迟、因果性和无源性。记录拟合误差与任何修正，不得静默修改原始数据。

#### RLC 与 SP 通道

三类通道可替换或级联。以下片段分别展示同一 RLC 网络的直接写法和 .sp 子电路写法，使用与 S 卡相同的外部节点。

```spice
* Inline RLC
Rseg pad_tx n1 0.25
Lseg n1 pad_rx 2n
Cseg pad_rx 0 1p
.PROBE TRAN V(pad_tx) V(n1) V(pad_rx)
```

```spice
* Top-level deck
.INCLUDE 'channels/link.sp'
Xlink pad_tx pad_rx 0 link
.PROBE TRAN V(pad_tx) V(Xlink.n1) V(pad_rx)
```

```spice
* channels/link.sp
.SUBCKT link in out ref
Rseg in n1 0.25
Lseg n1 out 2n
Cseg out ref 1p
.ENDS link
```

- **RLC** 支持集总元件、分段梯形网络、耦合电容和 K 互感。保留回流节点、互感方向与中间节点，覆盖单端、差分和串扰场景。
- **SPICE 文件（.sp）** 支持直接包含的器件语句，以及经 .INCLUDE 或 .LIB 引入、用 X 实例化的 .SUBCKT。验证端口次序、嵌套、参数覆盖和多实例隔离。将展开后的节点映射回原始层次路径。
- **HSPICE 的 SP 模型卡** 另行覆盖 `.MODEL ... SP` 定义的频域模型及 S 元件的 `FQMODEL` 引用，按目标版本验证数据、端口和频域到时域的转换。文件扩展名不决定模型类型。

#### 联合验收

1. 从不同工作目录运行含嵌套引用的网表，按目标 HSPICE 搜索规则定位文件。缺失文件、未知模型、端口错配或矩阵截断必须报告引用链和源位置。
2. 比较 S 卡直接引用与模型卡引用的频响和探针波形。比较同一 RLC 电路内联及封装为 .sp 后的外部和内部节点电压。
3. 交叉测试 LFSR、PAT 与三类通道，至少六组 IBIS 收发链路。增加 RLC 封装、Touchstone 走线和 .sp 连接器级联案例。不同物理通道分别与自己的参考解比较。
4. 在差分链路探测 `V(rx_p) V(rx_n) V(rx_p,rx_n)`，逐点验证第三列电压等于前两列之差。模拟焊盘与逻辑输出分别按探针选择，不能互相替代。
5. 对照同版本 HSPICE 的时间轴及各探针波形，分别登记文件解析、模型绑定、数值执行和电压误差。

## 2. 许可证与来源管理

本项目主体采用 **Apache License 2.0**（[LICENSE](../LICENSE)、[NOTICE](../NOTICE)）。移植或派生自 [ngspice 47](../references/ngspice-47/COPYING) 的文件，在 Apache-2.0 声明之外**增加并保留原 BSD 类版权与许可声明**，许可原文放在 `licenses/`，逐文件登记在 [THIRD-PARTY-NOTICES.md](../THIRD-PARTY-NOTICES.md)。语言转换本身不会消除原许可义务。

| 来源 | 迁移动作 |
| --- | --- |
| 原版 Modified BSD 代码 | 文件头同时保留原版权、BSD-3-Clause 条件与免责声明和 SISim 的 Apache-2.0 声明；二进制分发随附 `NOTICE` 与 `licenses/` |
| Sparse 1.3 | 宽松许可（Kundert/UC），可直接移植到自研 `sisim-linalg`，文件头保留原版权声明并署名，另加 Apache-2.0 声明 |
| KLU、AMD、BTF、COLAMD | ngspice 内为 LGPL-2.1。依据公开论文独立实现，ngspice 版本只作行为参考与数值对照，不逐行翻译，按 Apache-2.0 发布 |
| numparam、Tcl 接口 | 分别核对各自许可，记录移植、链接或独立实现方案 |
| OSDI、XSPICE | 分开登记 MPL 文件、公有领域部分及 GPL 的 table 模块，核对组合分发条件 |
| 器件模型和测试数据 | 逐版本检查文件头，例如 [BSIM4 4.8.3](../references/ngspice-47/src/spicelib/devices/bsim4/b4ld.c) 声明 ECL-2.0，不能只依赖顶层清单 |

在仓库根目录 `THIRD-PARTY-NOTICES.md` 记录来源路径（对应 `references/ngspice-47/...`）、版本、版权人、许可文本、修改和分发方式。每个 crate 按实际内容声明许可。引入例外模块前先核对授权范围，发布时检查源码包、二进制包和依赖清单。不能仅凭拆包或功能开关推定合规。

## 3. 第一组探针电压实验

### 3.1 固定链路和激励

以下参数是便于解析校验的工程测试值。实际项目从网表读取速率、电平、负载和时钟相位。

```text
PRBS/PAT 源 ── Rs 50 Ω ── tx ── T 线 (50 Ω, 250 ps) ── rx
                                                      ├── 50 Ω ── GND
                                                      └── Cload ── GND
```

- 采用 1 Gb/s NRZ，单位间隔 UI 为 1 ns。源电压为 0 至 1 V，上升和下降均使用 100 ps 线性全摆幅斜坡，斜坡中点对齐发送位边界。
- 按 HSPICE 的 LFSR 种子和抽头规则产生 PRBS7，验证最小周期 127 位，并核对首位、移位方向和启动时刻。
- A 组省略 Cload。B 组仅增加 20 pF 并联负载。匹配源端与传输线使接收端等效电阻为 25 Ω，B 组时间常数为 500 ps，可独立校验带宽引起的码间干扰。
- 基准测试的内部最大步长先设 5 ps，复测时减半。独立核对输出时间间隔和内部求解步长，按网表要求保存完整输出区间。

### 3.2 直接提交 HSPICE 网表

示例为待验证的 A 组 `cases/prbs7.sp`。B 组只需在 .END 前增加 `Cload rx 0 20p`，回归套件保存两份独立输入。

```spice
PRBS7 matched channel
Vstim src 0 LFSR (0 1 1n 100p 100p 1G 127 [7,6])
Rs src tx 50
T1 tx 0 rx 0 Z0=50 TD=250p
Rterm rx 0 50
.OPTION POST=2
.TRAN 5p 1300n
.PROBE TRAN V(src) V(tx) V(rx)
.END
```

A 组 `cases/pat.sp` 保持同一电路，将 Vstim 行换为以下源。两份示例均为直接输入的网表，测试套件提供完整文件。

```spice
Vstim src 0 PAT (1 0 1n 100p 100p 1n B0010111100001010 R=-1)
```

- **LFSR** 使用低电平、高电平、延迟、上升时间、下降时间、速率、种子及抽头。验证零种子、抽头范围、输出阻抗和版本特有参数。按目标版手册验证位序，不能把种子的文本表示直接当作发送序列。
- **PAT** 使用高电平、低电平、延迟、上升时间、下降时间、位周期及码型。覆盖 B 串、.PAT 命名引用、嵌套组合、R 和 RB 的作用范围、重复起点与结束行为。M 表示中间电平，Z 表示电压源高阻，禁止用固定电压代替高阻。保留所有状态对应的电路电压。
- **后端适配**　两种激励都从网表解析。M1 对可等效的二进制源在内存中生成 PWL 供 ngspice 求解，保留时序与源阻抗。M2 直接执行同一前端展开结果。不要求用户提交 PWL。对无法等效的语句明确报错。

### 3.3 探针电压输出契约

计划中的调用方式如下，分析和探针都由输入网表指定。

```sh
cargo run --release --bin spice-si -- cases/prbs7.sp --backend ngspice --out out/reference
cargo run --release --bin spice-si -- cases/prbs7.sp --backend rust --out out/native
```

- Rust API 按仿真任务返回时间数组（秒）、探针名及等长的电压数组（伏）。长波形可分块读取。**CLI 默认将瞬态结果导出为 SPICE3/ngspice 二进制 raw 文件**（格式见第 3.4 节），CSV 仅作调试和回归辅助格式。HSPICE 原生结果文件（.tr0）与 .OPTION POST 行为另行验证。
- `V(n)` 表示相对地的电压，`V(p,n)` 表示同一时刻的正端减负端。保留网表探针名称和顺序，支持多条 .PROBE、层次路径及多实例。未请求的内部变量不混入探针结果。
- 对每个 .ALTER 或扫描点分别保存参数、时间轴和电压列。按网表规定的起止时间与输出选项返回实际时间戳。内部试算或拒步不得写入结果。禁止自动裁掉启动过程、相位平移或按码型周期折叠。
- 未知或歧义节点应报告表达式、原文件和行号，禁止用零填充。时间范围、列长、有限值和任务完成状态均须校验。输出不依赖已知码率或时钟。

### 3.4 二进制 raw 文件格式

格式与 ngspice 47 `write` 命令生成的二进制 raw 一致（参考 [rawfile.c](../references/ngspice-47/src/frontend/rawfile.c) 的 `raw_write`），可直接被 ngspice `load`、LTspice 波形查看器及常用 raw 读取库打开。第 3.2 节示例输出 `out/native/prbs7.raw`，文件头如下（ASCII，`\n` 换行）：

```text
Title: PRBS7 matched channel
Date: Tue Dec 22 14:10:00 2026
Plotname: Transient Analysis
Flags: real
No. Variables: 4
No. Points: 260001
Command: spice-si 0.1.0
Variables:
	0	time	time
	1	v(src)	voltage
	2	v(tx)	voltage
	3	v(rx)	voltage
Binary:
```

- `Binary:\n` 之后紧跟数据区，按**时间点优先**排列：每个点依次写 `time, v(src), v(tx), v(rx)`，每个值为 8 字节 IEEE-754 double，小端序，无分隔和填充。数据区字节数恒等于 `No. Points × No. Variables × 8`。
- 第 0 列固定为 `time`（类型 `time`），其余列严格按网表探针顺序排列。`V(n)` 写为 `v(n)`，`V(p,n)` 写为 `v(p,n)`，层次节点保留完整路径如 `v(xlink.n1)`，类型均为 `voltage`。瞬态结果 `Flags` 恒为 `real`。
- 只写入接受的时间点。流式写出时先预留定宽的 `No. Points` 字段，仿真结束后回填实际点数；仿真异常中止时回填已写点数，并在运行报告中标记失败，不得留下头部与数据不一致的文件。
- 每个 .ALTER 或扫描点生成一个独立 plot，多个 plot 顺序拼接在同一 raw 文件中，各自带完整文件头，`Plotname` 后附任务标签以区分。
- 回归测试用自带读取器解析 raw 并逐字节核对头部、点数和数据长度；兼容性测试用参考 ngspice 的 `load` 读回本引擎生成的 raw，并与同一网表的 ngspice 原生 raw 逐列比较。

调试用 CSV 表头与 raw 变量名一一对应，差分表达式含逗号时按 CSV 规则加引号：

```csv
time,v(src),v(tx),v(rx)
```

## 4. 实施顺序

| 阶段 | 主要任务 | 验收依据 |
| --- | --- | --- |
| P0 参考环境 | 基于 `references/ngspice-47` 独立构建参考版 ngspice（构建目录置于被忽略位置），记录版本、平台与选项。建立根目录 Cargo workspace、Rust CLI、HSPICE 前端、LFSR/PAT 解析、内部 PWL 适配器、批处理适配器和波形读取器 | A、B 两组参考版瞬态波形可复跑，分压比和时间常数可核对 |
| P1 探针输出（M1） | 解析 .PROBE TRAN，绑定探针，输出时间与电压数组 | 四组基准用例通过解析校验和异常测试 |
| P2 Rust 电路核心 | 实现节点编号、修正节点分析、直流工作点、RLC、独立源、PWL、.sp 引用和子电路展开 | 通过分压、浮空、RC 阶跃、RLC 振铃和层次探针测试 |
| P3 Rust 瞬态与传输线（M2） | 处理初值、积分、断点、步长、拒步回滚及参考 [TRA](../references/ngspice-47/src/spicelib/devices/tra/) 的延迟历史 | 两组电路独立运行，各探针波形通过差分测试 |
| P4 PCB 互连 | 增加稀疏求解，并参考 [LTRA](../references/ngspice-47/src/spicelib/devices/ltra/)、[TXL](../references/ngspice-47/src/spicelib/devices/txl/) 和 [CPL](../references/ngspice-47/src/spicelib/devices/cpl/) 实现传输线模型，覆盖阻抗失配、差分对、串扰和 TDR | 对照匹配、开路和短路反射，验证差分极性、奇偶模延迟及近端和远端串扰 |
| P5 工程模型（M3） | 完成第 1.2 节 B/S 卡、IBIS 驱动与接收、封装寄生、Touchstone 多端口、频变 RLGC 和时域拟合 | 核对 I/V、V/T、端口顺序和参考阻抗，检查拟合误差、因果性和无源性，输出差分电压 |
| P6 高速链路扩展 | 长码型、分块输出、抖动、均衡与 IBIS-AMI 适配 | 分块和整段读取的时间轴与各电压列一致 |
| P7 通用兼容 | 按兼容矩阵继续迁移非线性求解、器件模型、完整分析、控制语言、共享库、XSPICE、OSDI、CIDER 和随附工具 | 逐配置运行参考版回归与模型 QA，所有未覆盖项明确列出 |
| P8 全语法收尾（M4） | 汇总各阶段 HSPICE 覆盖，补齐所有剩余语法和版本差异，持续消除执行差距 | 发布逐项兼容报告及未通过的执行用例 |

P4 优先从参考源码 [传输线示例](../references/ngspice-47/examples/TransmissionLines/) 提取线性测试电路（提取前核对许可，将自建或派生用例纳入本仓库测试目录）。部分原例包含 MOS 驱动，简化后的结果仅用于验证互连，原例保留在参考目录。P5 的 IBIS 与多端口时域建模按新增功能独立验证。

## 5. 验收与回归

以下容差只用于首组实验，P0 记录基线后复核。调整时须附误差分析和步长收敛证据。

| 检查项 | 初始通过条件 |
| --- | --- |
| A 组解析解 | tx 为源电压的一半，rx 再延迟 250 ps。最大电压误差 ≤ 2 mV，边沿延迟误差 ≤ 5 ps |
| 输入等价性 | 将 PRBS7 的完整周期写为 PAT 的 B 串，保持位序和时序一致。同一后端的各探针电压应一致 |
| PAT 边界 | 直接 B 串与等价 .PAT 引用结果一致。循环播放 `B0011` 得到 `00110011`，验证第 4 位到第 5 位的下降沿。单次播放不得回绕，非法字符与越界 RB 必须报错 |
| B 组解析解 | 对延迟后的半幅源波形，以 500 ps 时间常数独立计算一阶响应，rx 最大绝对误差 ≤ 5 mV |
| 输出选择 | 仅探测 V(rx) 时只返回时间及该列。增加探针不改变原有波形。检查差分符号、层次节点、重复实例和扫描隔离 |
| 步长收敛 | 最大步长由 5 ps 降至 2.5 ps 后，各探针最大电压变化 ≤ 2 mV |
| M2 双后端 | 在共同物理时刻逐列比较，最大绝对差 ≤ 5 mV。仅在测试中对齐采样点，禁止平移波形掩盖延迟误差 |
| 失败路径 | 缺失节点、非有限值、时间倒退、波形提前结束及列长不符均触发诊断，验收命令返回非零状态 |

持续集成保留解析测试和端到端回归。使用优化构建记录求解与波形导出耗时、峰值内存和样本数，验证分块边界无丢点或重复点。

## 6. 第一轮执行清单

- [ ] 基于 `references/ngspice-47` 构建参考版 ngspice CLI（构建产物放在被忽略的目录），记录构建命令、版本、校验值和许可证来源。
- [ ] 在仓库根目录初始化 Cargo workspace，主体 Apache-2.0，保持 `.gitignore` 忽略 `references/` 与构建产物，建立 `spice-si` 和首组 HSPICE 网表及版本化语法清单。
- [ ] 建立 B/S 卡与 .ibs、.s2p、.s4p、.ts 的正反例，核对测试文件再分发权限，登记版本与参考结果。
- [ ] 验证 PRBS7 周期、PAT 直接码型和 .PAT 引用、循环与单次模式。每种激励生成 A、B 两份网表，检查两者仅有负载差异。
- [ ] 运行参考版 ngspice 瞬态分析，保存三处波形，独立验证延迟、幅值和 RC 响应。
- [ ] 验证三类通道的网表入口，建立内联 RLC 与 .sp 子电路等价用例。
- [ ] 验证单端、差分及层次探针，导出四组基准电压序列，执行步长减半与失败路径测试。
- [ ] M1 验收后冻结输入与参考数据，开始替换为 Rust 原生求解器。
