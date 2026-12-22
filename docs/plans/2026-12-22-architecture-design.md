# SISim 架构与模块划分设计

**状态**　草案，待评审。**日期**　2026-12-22。**需求来源**　[RUST_REWRITE_PLAN.md](../RUST_REWRITE_PLAN.md)。**参考代码**　`references/ngspice-47`（只读，被 `.gitignore` 忽略）。

## 1. 设计原则

1. **分层单向依赖**　源文件 → 语法 → 展开 → IR → 后端 → 波形输出。下层不感知上层：解析器不知道求解器，求解器不知道 HSPICE 语法。
2. **IR 是唯一契约**　原生引擎和 ngspice 参考后端都只消费同一份展开后的 `SimJob`，保证双后端对比的是同一电路。
3. **不静默**　每条语句要么被消费，要么产生带文件、行号、引用链的诊断。后端通过能力声明拒绝不支持的器件，禁止回退到其他后端。
4. **源位置贯穿到底**　IR 中每个器件、节点和探针都携带 `Origin`（原始语句 Span + 层次路径），运行期错误也能定位到网表行。
5. **外部数据格式独立成库**　Touchstone、IBIS 解析与网表无关，可单独测试、单独 fuzz，后续也可单独发布。
6. **纯 Rust、自研数值内核**　稀疏/稠密线性代数全部自己实现（`sisim-linalg`），不依赖第三方数值库。参考 ngspice 47 的 Sparse 1.3 与 KLU 实现，并按各自许可处理（见第 5.0 节）。

## 2. 端到端数据流

```mermaid
flowchart LR
    A["顶层 .sp 网表"] --> B["sisim-netlist<br/>加载/词法/语法"]
    B -->|"Deck: Vec of Stmt + Span"| C["sisim-elab<br/>参数/库/子电路展开"]
    T["sisim-touchstone"] --> C
    I["sisim-ibis"] --> C
    C -->|"Vec of SimJob"| D{"Backend"}
    D --> E["sisim-engine<br/>原生 MNA 求解"]
    D --> F["sisim-ngspice<br/>参考后端适配"]
    G["sisim-fit<br/>有理拟合/无源性"] --> E
    E --> H["sisim-wave<br/>WaveSink"]
    F --> H
    H --> O["二进制 raw（默认）/ 内存 / CSV"]
```

## 3. Workspace 目录总览

```text
SISim/
├── Cargo.toml                 # [workspace]，统一 edition/lints/依赖版本
├── rust-toolchain.toml        # 固定 stable 版本
├── LICENSE                    # Apache-2.0（主体）
├── NOTICE                     # Apache NOTICE，列出 BSD 类派生部分
├── licenses/                  # ngspice-BSD-3-Clause.txt、Sparse-1.3.txt 原文
├── THIRD-PARTY-NOTICES.md     # 参考/移植来源登记
├── crates/
│   ├── sisim-linalg/          # 自研线性代数：Markowitz 稀疏 LU、KLU 式稀疏 LU、稠密 LU/QR/特征值
│   ├── sisim-source/          # 源文件表、Span、诊断、路径搜索
│   ├── sisim-expr/            # 数值字面量、表达式 AST 与求值
│   ├── sisim-netlist/         # HSPICE 加载器、词法、语句级 AST
│   ├── sisim-touchstone/      # Touchstone 1.x/2.x 解析与网络参数换算
│   ├── sisim-ibis/            # IBIS 解析、校验、模型选择
│   ├── sisim-ir/              # 展开后电路、激励波形、SimJob、Backend trait
│   ├── sisim-elab/            # 展开器：AST → IR
│   ├── sisim-wave/            # 探针结果、WaveSink、二进制 raw 读写、CSV、波形比较
│   ├── sisim-fit/             # Vector Fitting、因果/无源性、状态空间
│   ├── sisim-engine/          # 原生求解器：MNA、器件、OP/TRAN
│   ├── sisim-ngspice/         # ngspice-47 批处理适配（M1 与回归对照）
│   ├── sisim/                 # 门面库：run_netlist() 公共 API
│   ├── sisim-cli/             # 二进制 spice-si
│   └── sisim-testkit/         # 仅测试用：用例运行器、解析解、黄金数据比较
├── xtask/                     # cargo xtask：构建参考 ngspice、回归、更新黄金数据
├── cases/                     # 端到端用例（网表 + 期望描述）
├── compat/                    # 机器可读的 HSPICE 兼容清单
├── docs/                      # 需求、设计、计划
└── references/                # 被忽略：ngspice-47 源码
```

## 4. Crate 依赖关系

```mermaid
graph TD
    source["sisim-source"]
    expr["sisim-expr"] --> source
    netlist["sisim-netlist"] --> expr
    ts["sisim-touchstone"] --> source
    ibis["sisim-ibis"] --> source
    wave["sisim-wave"]
    ir["sisim-ir"] --> source
    ir --> wave
    ir --> ts
    ir --> ibis
    elab["sisim-elab"] --> netlist
    elab --> ir
    fit["sisim-fit"] --> ts
    linalg["sisim-linalg"]
    fit --> linalg
    engine["sisim-engine"] --> ir
    engine --> fit
    engine --> linalg
    ng["sisim-ngspice"] --> ir
    facade["sisim"] --> elab
    facade --> engine
    facade --> ng
    cli["sisim-cli"] --> facade
```

**分层规则**（由 CI 中的 `cargo deny` / 依赖检查脚本强制）：

| 层 | Crate | 禁止依赖 |
| --- | --- | --- |
| L0 基础 | source、wave、linalg | 任何 sisim crate（三者均完全独立） |
| L1 格式 | expr、netlist、touchstone、ibis | ir、engine、后端 |
| L2 契约 | ir | netlist、elab、任何后端 |
| L3 变换 | elab、fit | engine、ngspice |
| L4 后端 | engine、ngspice | netlist、elab，两个后端互不依赖 |
| L5 入口 | sisim、sisim-cli | — |

## 5. 各 Crate 职责与文件划分

### 5.0 `sisim-linalg` — 自研线性代数

不依赖任何外部数值库。提供两套可互换的稀疏 LU，实数与复数共用泛型实现（复数用于 AC/SP 频域验证）。

| 模块 | 参考实现 | 算法要点 | 定位 |
| --- | --- | --- | --- |
| `markowitz` | [ngspice Sparse 1.3](../../references/ngspice-47/src/maths/sparse/) | 正交链表存储；元素句柄直接戳记（对应 `spGetElement`）；Markowitz 乘积选主 + 相对阈值 + 对角优先；首次 `order_and_factor`，之后沿用主元序列只做数值 `factor`，主元过小时自动重新选主 | 首个稀疏求解器，ngspice 默认方案，对电路矩阵鲁棒 |
| `klu` | [ngspice KLU](../../references/ngspice-47/src/maths/KLU/)（SuiteSparse 3.7.0） | BTF（最大匹配 + Tarjan 强连通分量）→ 块内 AMD 排序 → Gilbert-Peierls 左视 LU（DFS 求可达集 + 部分选主、对角优先容差）→ `refactor` 复用主元与结构；行缩放、rcond 与主元增长因子诊断 | 大规模、重复重分解的瞬态主力求解器 |
| `dense` | 教科书算法 | 部分选主 LU、Householder QR 最小二乘、Hessenberg 约化 + 隐式双位移 QR 特征值（实/复） | 小矩阵、测试对照；Vector Fitting 与 Hamiltonian 无源性检测 |

```text
src/
├── lib.rs
├── scalar.rs        # Scalar trait：f64 / Complex64（自带复数类型，不引 num-complex）
├── complex.rs       # Complex64 运算
├── traits.rs        # SparseLu trait：analyze / factor / refactor / solve / solve_transpose / diagnostics
├── csc.rs           # CSC 与三元组格式、重复项合并、结构哈希（判断能否 refactor）
├── perm.rs          # 置换、逆置换、缩放
├── error.rs         # 奇异（含行列号）、主元过小、结构变化
├── markowitz/       # 参考 Sparse 1.3
│   ├── matrix.rs    # 正交链表（行/列首指针、元素池）、内外索引映射   ← spalloc.c spdefs.h
│   ├── build.rs     # 元素句柄、清零、戳记                       ← spbuild.c
│   ├── pivot.rs     # Markowitz 计数、阈值、对角优先搜索             ← spfactor.c
│   ├── factor.rs    # order_and_factor / factor、填充元创建           ← spfactor.c
│   ├── solve.rs     # 前代/回代、转置求解                         ← spsolve.c
│   └── extra.rs     # 行列式、条件数估计、奇异定位、调试输出       ← spextra.c spoutput.c
├── klu/             # KLU 算法（依论文独立实现，ngspice KLU 仅作行为参考）
│   ├── btf/
│   │   ├── maxtrans.rs   # 最大横截（零自由对角）
│   │   └── strongcomp.rs # Tarjan 强连通分量 → 块上三角
│   ├── amd.rs       # 近似最小度排序
│   ├── analyze.rs   # 符号分析：BTF + 块内排序
│   ├── kernel.rs    # Gilbert-Peierls 左视 LU，DFS 可达集、部分选主、对称剪枝
│   ├── factor.rs    # 分块数值分解与非对角块
│   ├── refactor.rs  # 复用主元与结构的快速重分解
│   ├── scale.rs     # 行缩放
│   ├── solve.rs     # 块回代、转置求解
│   └── diag.rs      # rcond、主元增长因子、flops 统计
└── dense/
    ├── lu.rs        # 部分选主 LU
    ├── qr.rs        # Householder QR、最小二乘
    └── eig.rs       # Hessenberg + 隐式双位移 QR（非对称特征值）
```

**许可处理**（依据 [ngspice COPYING](../../references/ngspice-47/COPYING)）
- **Sparse 1.3**：宽松许可（Kundert / UC Berkeley，MIT 类，要求保留版权声明并署名）。可以直接移植数据结构与算法；`markowitz/` 各文件头保留原版权声明，并登记到 `THIRD-PARTY-NOTICES.md`。
- **KLU / AMD / BTF / COLAMD**：ngspice 内的 SuiteSparse 3.7.0 为 **LGPL-2.1**。逐行翻译会使该模块成为 LGPL 衍生作品，而 Rust 默认静态链接，会把重新链接义务带到整个二进制。**已定方案（2026-12-22）**：依据公开论文独立实现（Davis & Palamadai Natarajan, *Algorithm 907: KLU*, ACM TOMS 2010；Gilbert & Peierls 1988；Amestoy, Davis & Duff, *AMD*, ACM TOMS 2004；Duff MC21 / Tarjan 1972）。ngspice 的 KLU 只用作行为参考和数值/性能对照，不逐行翻译、不复制注释或代码片段，`klu/` 按 Apache-2.0 发布。`klu/` 各文件头注明所依据的论文，代码评审时核查未逐行翻译 LGPL 源码。

### 5.1 `sisim-source` — 源文件与诊断

```text
src/
├── lib.rs
├── file.rs          # FileId、SourceFile（路径、内容、行起始表）、SourceMap
├── span.rs          # Span { file, start, end }，行列换算
├── origin.rs        # Origin { span, include_chain, hier_path }
├── diag.rs          # Diagnostic、Severity、DiagCode、notes、渲染为文本
├── code.rs          # 稳定的错误码表（E0001… 供测试断言与文档引用）
└── search.rs        # 路径解析：相对当前文件/工作目录/.OPTION SEARCH
```

### 5.2 `sisim-expr` — 数值与表达式

```text
src/
├── lib.rs
├── number.rs        # 工程后缀：T G MEG X K M MIL U N P F A；HSPICE 中 M=milli
├── lexer.rs         # 表达式词法（引号/大括号两种包裹）
├── ast.rs           # Expr：常量、标识符、一元/二元、三元、函数调用
├── parser.rs        # Pratt 解析，运算符优先级按 HSPICE 手册
├── eval.rs          # 求值上下文 trait（变量查找、用户函数）
└── builtins.rs      # sin/exp/sqrt/pow/min/max/abs/int/sgn/…
```

### 5.3 `sisim-netlist` — HSPICE 语法层

只做“文本 → 语句级 AST”，不求值参数、不展开子电路。未知语句保留为 `Unknown`，交由展开器报错。

```text
src/
├── lib.rs
├── loader.rs        # 读取顶层文件，处理 .INCLUDE/.LIB 引用，生成带引用链的逻辑行
├── logical_line.rs  # 标题行、注释（* $）、续行（+）、大小写归一但保留原文
├── token.rs         # 字段切分：节点名、key=value、括号组、引号
├── ast/
│   ├── mod.rs       # Deck、Stmt { kind, span, raw }
│   ├── element.rs   # ElementCard：首字母、节点列表、位置参数、命名参数
│   ├── dot.rs       # 各点命令结构体
│   └── source_fn.rs # PULSE/PWL/SIN/EXP/SFFM/LFSR/PAT 参数 AST
├── parse/
│   ├── mod.rs       # 语句分派
│   ├── element.rs   # R L C K V I E F G H T W S B X 的卡片解析
│   ├── dot.rs       # .PARAM .SUBCKT .ENDS .MODEL .LIB .ENDL .TRAN .OPTION
│   │                # .PROBE .PRINT .IC .NODESET .GLOBAL .TEMP .PAT .ALTER .DATA .END
│   ├── source_fn.rs # 独立源波形函数
│   └── output.rs    # 输出变量：V(n) V(a,b) I(x) 及层次名
└── lower.rs         # 校验语句结构（节点数、必需参数），产生语法级诊断
```

### 5.4 `sisim-touchstone` — S 参数文件

```text
src/
├── lib.rs
├── lexer.rs         # ! 注释、跨行记录、关键字块
├── option_line.rs   # # <unit> <param> <format> R <z0>
├── v1.rs            # 1.x：按端口数推断数据排布
├── v2.rs            # 2.0/2.1：[Version] [Number of Ports] [Reference] [Matrix Format] …
├── network.rs       # Network { freqs, ports, z_ref, kind(S/Y/Z/H/G), data: Vec<CMatrix> }
├── convert.rs       # S↔Y↔Z、参考阻抗重归一化、单端↔混合模
├── noise.rs         # [Noise Data]（先解析保存，不参与 TRAN）
└── write.rs         # 写回 Touchstone，用于往返测试与生成夹具
```

### 5.5 `sisim-ibis` — IBIS 模型

```text
src/
├── lib.rs
├── lexer.rs         # [Keyword] 块、[Comment Char] 可变注释符、typ/min/max 列、NA
├── parse/
│   ├── mod.rs       # 顶层块分派与 [IBIS Ver] 版本门控
│   ├── component.rs # [Component] [Package] [Pin] [Model Selector] [Diff Pin]
│   ├── model.rs     # [Model] Model_type C_comp Vinl/Vinh 参考电压 …
│   ├── iv.rs        # [Pullup] [Pulldown] [POWER Clamp] [GND Clamp]
│   └── vt.rs        # [Ramp] [Rising Waveform] [Falling Waveform] 及夹具参数
├── model.rs         # 强类型数据结构 IbisFile/Component/Model/IvTable/VtTable
├── corner.rs        # Typ/Min/Max 选择
├── validate.rs      # 必需表格、单调性、电流方向、单位检查
└── select.rs        # 按 HSPICE B 卡 MODEL/BUFFER 选取模型
```

### 5.6 `sisim-ir` — 展开后电路与后端契约

```text
src/
├── lib.rs
├── node.rs          # NodeId、NodeTable（层次名 ↔ id，别名，ground=0）
├── device.rs        # Device { name, kind, origin }；DeviceKind 枚举
├── kinds/
│   ├── passive.rs   # Resistor Capacitor Inductor Mutual
│   ├── source.rs    # VSource ISource（含 Waveform）、受控源 E F G H
│   ├── tline.rs     # IdealTLine(T)、RlgcLine(W：常系数/频变表)
│   ├── sparam.rs    # SParamBlock { network: Arc<Network>, ports, ref_node, opts }
│   └── ibis.rs      # IbisBuffer { model: Arc<ibis::Model>, kind, terminals, corner }
├── waveform/
│   ├── mod.rs       # Waveform 枚举 + value(t) + breakpoints(t0,t1)
│   ├── pulse.rs  pwl.rs  sin.rs  exp.rs
│   ├── lfsr.rs      # 种子/抽头/位序/启动时刻，生成比特流
│   └── pat.rs       # B 串、嵌套、R/RB 重复、M 中间电平、Z 高阻（源开路）
├── analysis.rs      # Tran { tstep, tstop, tstart, tmax, uic }、Op
├── options.rs       # 求解相关 .OPTION 的强类型视图（reltol/abstol/method/…）
├── probe.rs         # ProbeSpec { text, expr: V(n)|V(p,n)|…, origin }，保留顺序
├── job.rs           # SimJob { circuit, analysis, options, probes, label(.ALTER/扫描点) }
└── backend.rs       # Backend trait、Capability、RunStats
```

### 5.7 `sisim-elab` — 展开器

```text
src/
├── lib.rs           # elaborate(deck) -> Result<Vec<SimJob>, Diagnostics>
├── context.rs       # 展开上下文：诊断收集器、文件缓存
├── library.rs       # .LIB 节选择、重复包含去重
├── params/
│   ├── scope.rs     # 全局/子电路/实例三级作用域与覆盖规则
│   ├── order.rs     # 依赖拓扑排序、循环检测
│   └── funcs.rs     # .PARAM 用户函数
├── subckt.rs        # 定义表、X 实例展开、端口映射、层次名 X1.X2.n1
├── globals.rs       # .GLOBAL 节点
├── models.rs        # .MODEL 绑定、实例参数覆盖模型参数
├── elements/
│   ├── mod.rs       # 首字母分派
│   ├── passive.rs  sources.rs  controlled.rs  tline.rs
│   ├── sparam.rs    # S 卡：TSTONEFILE / MNAME 两种写法统一
│   └── ibis.rs      # B 卡：按 BUFFER 类型校验端子
├── external.rs      # 加载并缓存 .sNp / .ibs（Arc 共享）
├── stimulus.rs      # .PAT 命名引用解析、LFSR/PAT 参数校验
├── analyses.rs      # .TRAN/.OPTION/.TEMP/.IC → Analysis + Options
├── probes.rs        # 绑定探针到 NodeId，未知节点报错（禁止补零）
├── variants.rs      # .ALTER / .DATA / 扫描 → 多个 SimJob（P6 起）
└── capability.rs    # 语法清单状态表；遇到“已解析未实现”给出定位诊断
```

### 5.8 `sisim-wave` — 波形输出

```text
src/
├── lib.rs
├── header.rs        # WaveHeader { job_label, columns: Vec<ColumnInfo> }
├── sink.rs          # WaveSink trait
├── memory.rs        # MemorySink → Waveforms（time + 各列 Vec<f64>）
├── raw/
│   ├── mod.rs       # RawVariable { index, name, kind(time/voltage/current) }
│   ├── writer.rs    # RawSink：ASCII 头 + 小端 f64 点优先数据；预留定宽 No. Points 回填
│   └── reader.rs    # 解析 binary/ascii raw，多 plot；用于回归与读取 ngspice 输出
├── csv.rs           # CsvSink（调试用，表头含逗号时加引号）
├── chunked.rs       # 分块写出/读取，块边界无重复无丢点
├── validate.rs      # 单调时间、有限值、列长一致、结束时刻检查
└── compare.rs       # 公共时刻插值对比、最大绝对误差、边沿延迟测量
```

### 5.9 `sisim-fit` — 频域到时域

```text
src/
├── lib.rs
├── prep.rs          # DC 外推、频点检查、延迟提取
├── vector_fit.rs    # 公共极点多端口 Vector Fitting（含松弛迭代）
├── causality.rs     # 因果性检测（Kramers-Kronig/最小相位近似）
├── passivity.rs     # Hamiltonian 特征值检测 + 最小扰动修正
├── realization.rs   # 极点留数 → 状态空间 / 递归卷积系数
└── report.rs        # 拟合误差、修正量、极点表，供诊断输出
```

### 5.10 `sisim-engine` — 原生求解器

```text
src/
├── lib.rs           # NativeBackend: impl Backend
├── build.rs         # IR → 引擎器件实例、未知量分配、能力检查
├── mna/
│   ├── layout.rs    # 未知量编号：节点电压 + 支路电流 + 内部状态
│   ├── pattern.rs   # 稀疏结构收集，符号分解只做一次
│   └── stamp.rs     # Stamper：G/C/RHS 累加接口，按 NodeId 写入
├── linalg.rs        # 把 Stamper 句柄映射到 sisim-linalg；--solver markowitz|klu 选择，结构不变时走 refactor
├── devices/
│   ├── mod.rs       # Element trait
│   ├── resistor.rs  capacitor.rs  inductor.rs  mutual.rs
│   ├── vsource.rs   isource.rs  controlled.rs
│   ├── tline_ideal.rs  # T：特征线法 + 延迟历史
│   ├── tline_rlgc.rs   # W：常系数 → 频变（经 sisim-fit）
│   ├── sparam.rs       # S：递归卷积宏模型
│   └── ibis_buffer.rs  # B：I/V 表 + K(t) 开关系数 + C_comp
├── integrate/
│   ├── method.rs    # BE / Trapezoidal / Gear2 系数
│   ├── state.rs     # 历史状态环形缓冲，接受/回滚
│   └── lte.rs       # 局部截断误差 → 建议步长
├── history/
│   ├── delay.rs     # 传输线延迟历史（插值读取）
│   └── convolution.rs # 递归卷积状态
├── analysis/
│   ├── op.rs        # 直流工作点：直接解 → gmin 步进 → 源步进
│   ├── tran.rs      # 主循环：断点调度、步长控制、拒步回滚
│   └── breakpoints.rs
├── newton.rs        # NR 迭代、收敛判据、电压限幅
├── options.rs       # 默认容差与 .OPTION 映射
└── probe.rs         # 仅在接受步上计算探针并写入 WaveSink
```

### 5.11 `sisim-ngspice` — 参考后端

```text
src/
├── lib.rs           # NgspiceBackend: impl Backend
├── capability.rs    # 只接受 R L C K V I E F G H T、子电路已展开的电路
├── emit.rs          # IR → ngspice 网表（扁平化、节点名转义）
├── pwl.rs           # LFSR/PAT → PWL，保留边沿时刻
├── runner.rs        # 定位二进制（环境变量 / xtask 产物）、批处理执行、超时
└── import.rs        # 用 sisim-wave::raw::reader 读取 ngspice 生成的 raw → WaveSink
```

### 5.12 `sisim` 门面与 `sisim-cli`

```text
sisim/src/
├── lib.rs           # run_netlist(path, RunConfig, &mut dyn SinkFactory)
├── config.rs        # 后端选择、输出目录
└── report.rs        # 运行汇总：每个 SimJob 的状态与统计

sisim-cli/src/
├── main.rs          # spice-si <netlist> --backend rust|ngspice --out DIR [--format raw|csv]，默认 raw
└── commands/
    ├── run.rs
    ├── check.rs     # 只解析+展开，输出诊断（用于兼容清单回归）
    └── compare.rs   # 比较两份输出目录（双后端差分）
```

### 5.13 测试支撑

```text
sisim-testkit/src/
├── case.rs          # 读取 cases/**/case.toml
├── analytic.rs      # 解析解：分压、RC/RL 阶跃、匹配传输线延迟
└── check.rs         # 根据期望描述执行断言

cases/
├── basic/           # 分压、RC、RLC、子电路、层次探针
├── stimulus/        # prbs7_a.sp prbs7_b.sp pat_a.sp pat_b.sp、.PAT 边界
├── tline/           # 匹配/开路/短路反射、耦合线
├── touchstone/      # 自生成 .s2p/.s4p（非互易、差分）
├── ibis/            # 自编 .ibs 夹具
├── link/            # IBIS + 通道级联联合用例
└── errors/          # 每个失败路径一个网表 + 期望错误码
    └── <case>/
        ├── netlist.sp
        └── case.toml # backend、checks（analytic/golden/diff/error_code）、tolerance

compat/
└── hspice-B-2008.09.toml  # 每个语法项：parse/elab/exec/verified 四列状态 + 用例路径
```

## 6. 关键接口草图

```rust
// sisim-source
pub struct Diagnostic {
    pub severity: Severity,
    pub code: DiagCode,
    pub message: String,
    pub origin: Origin,        // 主位置 + include 链 + 层次路径
    pub notes: Vec<String>,
}

// sisim-netlist
pub struct Stmt { pub kind: StmtKind, pub span: Span, pub raw: Arc<str> }
pub enum StmtKind {
    Element(ElementCard), Subckt(SubcktHeader), Ends, Param(Vec<ParamAssign>),
    Model(ModelCard), Tran(TranCmd), Probe(ProbeCmd), Option(Vec<OptionItem>),
    Pat(PatDef), /* … */ Unknown(UnknownDot),   // 绝不丢弃
}

// sisim-ir
pub trait Backend {
    fn name(&self) -> &'static str;
    /// 运行前检查，返回所有不支持项（而非第一个）
    fn check(&self, job: &SimJob) -> Result<(), Vec<Diagnostic>>;
    fn run(&self, job: &SimJob, sink: &mut dyn WaveSink) -> Result<RunStats, Vec<Diagnostic>>;
}

// sisim-wave
pub trait WaveSink {
    fn begin(&mut self, header: &WaveHeader) -> io::Result<()>;
    fn push(&mut self, t: f64, values: &[f64]) -> io::Result<()>; // 只推送接受步
    fn finish(&mut self, status: RunStatus) -> io::Result<()>;
}

// sisim-engine
pub trait Element {
    fn allocate(&mut self, alloc: &mut UnknownAllocator);
    fn pattern(&self, p: &mut PatternBuilder);
    fn load(&mut self, ctx: &LoadContext, s: &mut Stamper<'_>);
    fn breakpoints(&self, _w: TimeWindow, _out: &mut Vec<f64>) {}
    fn suggest_dt(&self, _ctx: &LteContext) -> Option<f64> { None }
    fn is_nonlinear(&self) -> bool { false }
    fn accept(&mut self, _ctx: &AcceptContext) {}
    fn reject(&mut self) {}
}
```

## 7. 诊断与错误策略

| 阶段 | 典型错误 | 处理 |
| --- | --- | --- |
| 加载 | 文件不存在、.LIB 节缺失、循环包含 | 报错并附完整引用链 |
| 语法 | 节点数不足、括号不配对、非法字符 | 收集所有错误后统一返回 |
| 展开 | 未定义参数/子电路/模型、端口数不符、参数循环 | 定位到实例行与定义行 |
| 绑定 | 探针节点不存在或歧义 | 报告探针原文与位置，禁止补零 |
| 能力 | 已解析但后端未实现 | 列出全部缺失能力，非零退出 |
| 运行 | 不收敛、步长过小、非有限值 | 报告时间点、相关器件 Origin |

库内统一使用 `thiserror` 定义错误类型；CLI 层负责渲染。错误码稳定，测试按错误码断言而非文本。

## 8. 外部依赖选型

| 用途 | 选型 | 许可 | 备注 |
| --- | --- | --- | --- |
| 稀疏/稠密线性代数、特征值、复数 | **自研 `sisim-linalg`** | Apache-2.0（Sparse 1.3 移植部分另保留原声明） | 不引入任何第三方数值库 |
| 错误类型 | `thiserror` | MIT/Apache | 库内 |
| CLI | `clap` | MIT/Apache | |
| 配置/用例描述 | `serde` + `toml` | MIT/Apache | case.toml、compat 清单 |
| 测试 | `proptest`、`insta`、`approx` | MIT/Apache | 属性测试、快照、浮点比较 |
| 性能 | `criterion` | MIT/Apache | 求解与卷积基准 |
| Fuzz | `cargo-fuzz` | MIT/Apache | netlist/touchstone/ibis 解析器 |

> [!IMPORTANT]
> 线性代数全部自研，正确性靠三重对照保证：`markowitz`、`klu`、`dense` 互相比对（proptest 随机电路矩阵），再与参考 ngspice 分别在 Sparse 和 KLU 模式下的仿真结果比对。

## 9. 待确认决策

1. **目标 HSPICE 版本**　默认 B-2008.09 手册起步；是否有更新版本手册或授权 HSPICE 可产出黄金数据？
2. ~~**KLU 许可路线**~~　已定：依论文独立实现（见第 5.0 节）。项目许可已定为 Apache-2.0（见第 10 节）。
3. **Crate 粒度**　当前 15 个 crate。若希望前期更轻，可先把 `sisim-expr` 并入 `sisim-netlist`、`sisim-testkit` 并入 `xtask`，接口稳定后再拆。

## 10. 许可与文件头规范

主体许可为 **Apache-2.0**。每个 `.rs` 文件以 SPDX 头开始，CI 检查缺失。

**自研文件**

```rust
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
```

**移植/派生自 ngspice Modified BSD 代码的文件**（例如参考 `tra/`、`dctran.c` 写出的实现）

```rust
// SPDX-License-Identifier: Apache-2.0 AND BSD-3-Clause
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/spicelib/devices/tra/traload.c
// Copyright 1985 - 2018, Regents of the University of California and others.
// Licensed under the BSD-3-Clause license; see licenses/ngspice-BSD-3-Clause.txt
```

**移植自 Sparse 1.3 的文件**（`sisim-linalg/src/markowitz/*`）

```rust
// SPDX-License-Identifier: Apache-2.0 AND LicenseRef-Sparse-1.3
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/maths/sparse/spfactor.c (Sparse 1.3)
// Copyright (c) 1985,86,87,88,89,90 by Kenneth S. Kundert and the
// University of California. See licenses/Sparse-1.3.txt
```

**依论文独立实现的 KLU 文件**（`sisim-linalg/src/klu/*`）只写自研头，另加一行 `// Algorithm: <论文引用>`，不出现 ngspice KLU 的代码或注释。

**Crate 元数据**

| Crate | `license` 字段 |
| --- | --- |
| 默认（workspace 继承） | `Apache-2.0` |
| `sisim-linalg` | `Apache-2.0 AND LicenseRef-Sparse-1.3`（发布 crates.io 时配合 `license-file`） |
| `sisim-engine` 等含 ngspice 派生文件的 crate | `Apache-2.0 AND BSD-3-Clause` |

新增派生文件时同步更新 [THIRD-PARTY-NOTICES.md](../../THIRD-PARTY-NOTICES.md) 的“Derived files”表；二进制分发随附 `LICENSE`、`NOTICE` 和 `licenses/`。
