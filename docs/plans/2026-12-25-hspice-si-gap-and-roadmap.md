# SISim 对标 PrimeSim HSPICE SI 未完成功能清单与技术攻关路线图

> **日期**：2026-12-25（**2026-12-26 更新：全部 P0–P3 共 12 项模块均已完成开发、测试与回归验收**）  
> **对标基准**：PrimeSim HSPICE `X-2025.06` Signal Integrity User Guide（14 章全量审计）及 39 个真实 SI 验证案例  
> **状态**：**ALL COMPLETE**（17-crate 工作区 + `xtask`；40/40 回归用例通过；39/39 真实 SI 网表 `spice-si check` 通过；35/35 `.tran` 全量与 4/4 `ami/` `.STATEYE` 对标 HSPICE 完成）

### 完成进度总览（2026-12-26）

| 里程碑 | 覆盖模块 | 状态 | 关键落位 |
| :--- | :--- | :---: | :--- |
| **Baseline + P0-1 / P0-3** | `R=/L=/C=` 键值语法、IBIS 精度校准、Rayon `--mt` 多核加速、35/35 `.tran` 全量 `.tr0` 对标 | **DONE** | `sisim-netlist`, `sisim-elab`, `sisim-engine`, `sisim-fit` |
| **Milestone 1 (P0-2, P3-1)** | `.MEASURE`（`TRAN/AC/STATEYE`）& `.PRINT`、`.AC` 小信号扫描 & `.LIN` 多端口 S/Y/Z 提取与 Touchstone 导出 | **DONE** | `sisim-wave/measure.rs`, `sisim-elab/measure.rs`, `sisim-engine/ac.rs` |
| **Milestone 2 (P1-1, P1-2, P1-3)** | `.STATEYE` 统计与码流眼图（`DDP` 串扰、抖动卷积、BER 等高线、`printSte/data_map`）、隔离进程 `sisim-ami-worker` + `.ami` 解析 + `amicheck`、`P` 端口 FFE/DFE | **DONE** | `sisim-ami-worker`, `sisim-ibis/ami.rs`, `sisim-wave/stateye.rs`, `sisim-engine/{ami_client,stateye}.rs` |
| **Milestone 3 (P2-1, P2-2, P2-3)** | IEEE 370 `sparam-quality` / 2N 端口去嵌 `DEEMBED` / 延迟提取 DVF `DELAYHANDLE`、色散 `W` 线 Redheffer `S_W(jω)` 频/时域引擎 + `TABLEMODEL`、IBIS 5.0+ `[ISSO PU/PD]`/`[Composite Current]`/`[Diff Pin]`/`rm_dly/rm_tail` | **DONE** | `sisim-fit/{quality,delay_vf}.rs`, `sisim-touchstone/deembed.rs`, `sisim-engine/{tline_w,sparam,ibis_buffer}.rs` |
| **Milestone 4 (P3-2, P3-3)** | 系统级 `.IBIS`/`.PKG`/`.EBD`/`.ICM` 解析与展开、净室 Apache-2.0 2D 截面 BEM/MoM 电磁场求解器（`.MATERIAL`/`.SHAPE`/`.LAYERSTACK`/`.FSOPTIONS`/`MODELTYPE=FieldSolver`） | **DONE** | `sisim-ibis/{pkg,ebd,icm}.rs`, `sisim-elab/system_ibis.rs`, `crates/sisim-field2d/` |

---

## 一、当前完成度基线与工程红线

### 1.1 当前已完成基线

`SISim` 已建成 16-crate（L0–L5 分层）纯 Rust 工作区，打通核心瞬态信号完整性仿真链路：

- **网表与展开层（`sisim-netlist` / `sisim-elab` / `sisim-ir`）**：支持 `.SUBCKT`、`.PARAM`、`.INCLUDE`、`.LIB`、`.ALTER`、`.DC`/`.OP`/`.TRAN`、`.PROBE`、基础无源 RLC/K 互感、受控源、`LFSR`/`PAT`/`PULSE`/`PWL` 激励源、`P` 端口、理想 `T` 线、集中参数 `W` 线、Touchstone `S` 元件与 IBIS `B` 缓冲器。
- **核心数值求解器（`sisim-linalg` / `sisim-engine`）**：KLU + Markowitz 稀疏 LU（同时支持实数与复数 `SparseLu<Complex64>`）、Gear-2 / TR-BDF2 自适应步长瞬态积分、Newton-Raphson 非线性求解、Foster 极点-留数网络、理想传输线时延环形缓冲与无源状态空间递归卷积。
- **宽带宏模型与 IBIS 物理（`sisim-touchstone` / `sisim-fit` / `sisim-ibis`）**：Touchstone v1/v2 读写、Fast Vector Fitting（含精确直流等式消元与奇异值无源性强制）、IBIS v3–v7 `B` 缓冲器（`0.8V/0.2V` 迟滞阈值、亚步长过阈值插值、$C^0$ 连续超频重触发、分立 `C_comp_*` 优先级）。
- **验证实测进度**：
  - 39 个真实 SI 验证案例中，**35 个已通过 `spice-si check`**（仅 4 个因 `Cname n1 n2 C=expr` 显式键值语法未通过解析）；
  - 已完成 6 个高速多端口通道瞬态仿真与 HSPICE `.tr0` 逐信号精度对标（累计 **257 路有源通道信号、127,460 次边沿翻转**）：50% 边沿中位时序偏差 **`0.04 ~ 0.98 ps`（`< 0.42% UI`）**，稳态幅值误差 **`< 1.1 mV`**（部分节点 `< 5 mV` / `~1%` 摆幅），波形相关系数 $r = 0.99924 \sim 0.99988$，单线程仿真速度较 16 线程 HSPICE 快 **`1.66× ~ 3.42×`**。

### 1.2 两条硬性架构与合规红线

在规划后续参考资料与代码落地时，必须严格遵守以下两条不可突破的红线：

1. **Apache-2.0 许可证洁净室红线（详见仓库 `THIRD-PARTY-NOTICES.md`）**
   - **允许直接参考/移植算法（须保留原版权声明并登记 `THIRD-PARTY-NOTICES.md`）**：
     - `BSD-3-Clause`：`capn-freako/PyBERT`、`capn-freako/PyAMI`（`PyIBIS-AMI`）、`scikit-rf/scikit-rf`、`ngspice` 中明确标注 Modified BSD 的独立源文件；
     - `MIT`：MIT CAD Group 原始发布的 `FastCap` / `FastHenry`；
     - `Apache-2.0` / `MIT` / `ISC`：`HaiwenZhang/hspice_tr0_parser` 及常规 Rust crate（如 `rayon`、`libloading`）。
   - **严禁复制、翻译或衍生源码（仅可作为本地黑盒对照工具或仅阅读公开发表的学术论文/教材）**：
     - `GPL-2.0` / `GPL-3.0`：Mayo Clinic `MMTL`/`TNT`、`atlc`、`Qucs`/`Qucs-S`、`openEMS`；
     - `LGPL-2.1`：`SuiteSparse KLU`；
     - 自定义或不明许可仓库：如 `Nubis-Communications/SignalIntegrity`（GitHub 标注 `NOASSERTION`），仅允许学习作者 Pete Pupalaikis 公开出版的教材与 IEEE 论文公式，**禁止查看或搬运其仓库源码**。
   - **内容隔离**：严禁将商业软件手册原文段落或私有客户网表/IBIS/S 参数文件拷贝进 git 跟踪目录。

2. **`#![forbid(unsafe_code)]` 与 IBIS-AMI C 动态库隔离架构**
   - 核心仿真工作区现有 15 个库及 CLI crate 均强制启用 `#![forbid(unsafe_code)]`（由 `cargo xtask check-policy` 持续校验）。
   - 厂商交付的 IBIS-AMI 模型是编译好的二进制动态库（Linux `.so` / Windows `.dll`，导出 C ABI 函数 `AMI_Init`、`AMI_GetWave`、`AMI_Close`），加载调用必然涉及 `dlopen`/`dlsym` 等 `unsafe` FFI 操作。
   - **隔离方案**：新增独立的轻量级辅助可执行 crate **`sisim-ami-worker`**（全仓库唯一允许 `unsafe` 封装 C FFI 的桥接进程）。主进程 `spice-si` 保持 100% safe Rust，通过 stdin/stdout（或管道/共享内存）二进制帧协议（JSON 控制头 + 原始 `f64` 波形缓冲）驱动 `sisim-ami-worker`。该架构一举两得：
     1. 核心求解器与所有基础库严格维持 `unsafe_code = "forbid"`；
     2. 第三方 C++ `.so` 若发生段错误（SIGSEGV）或内存越界，仅崩溃单个 Worker 进程，不会拖垮或污染主仿真器内存，且天然支持多通道多进程并行执行。

---

## 二、未完成模块全景矩阵（做什么 + 首选参考来源速查表）

```mermaid
flowchart LR
    P0["P0 语法补齐与基础能力<br/>R/L/C 键值语法 · 全量 tr0 对标<br/>.MEASURE/.PRINT · --mt 多核"]
    P1["P1 高速 SerDes 统计眼图与 AMI<br/>.STATEYE 统计眼图 · FFE/DFE<br/>IBIS-AMI Worker + amicheck"]
    P2["P2 高频色散互连与电源感知<br/>W 元件 MoC 频变有损<br/>S 元件时延剥离/去嵌 · Power-Aware IBIS"]
    P3["P3 频域提取与系统级/场求解<br/>.AC/.LIN S 参数提取<br/>.IBIS/.PKG/.EBD/.ICM · 2D 场求解器"]
    P0 --> P1 --> P2 --> P3
```

| 优先级 | 模块 / 功能项 | 当前状态与缺口 | 主要参考路径 | 首选参考源（明确许可证 / 出处） | 落位 Crate |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **P0-1** | 无源元件显式键值语法（`R=/L=/C=` 等）与全量瞬态对标 | 4/39 案例因 `C=expr` 报 `E0202`；29 个 `.tran` 案例待全量 `.tr0` 回归 | 通用工程规范 + 开源解析工具 | `hspice_tr0_parser` (`Apache-2.0`) + SPICE 元素通用语法 | `sisim-netlist`, `sisim-elab` |
| **P0-2** | `.MEASURE`（`TRAN`/`STATEYE`）与 `.PRINT` 引擎 | 仅解析未执行（`exec = "none"`）；缺 `TRIG/TARG`、`WHEN`、`Heye/Veye` | **开源项目** + 应用笔记 | `ngspice` `src/frontend/measure.c` (**Modified BSD**，按单文件核验许可) | `sisim-wave`, `sisim-cli` |
| **P0-3** | 多核并行加速（`--mt <N>`） | `FosterBank`/`SParamRuntime` 步进及多端口 VF 留数求解单线程 | **开源生态库** | `rayon` (`Apache-2.0 OR MIT`) | `sisim-fit`, `sisim-engine` |
| **P1-1** | `.STATEYE` 统计眼图（`eye()`/`berc()`/抖动/DBI/SSN） | 4 个 `ami/` 案例阻塞；缺脉冲提取、ISI PDF 卷积、抖动与 BER 等高线 | **核心论文 + BSD 开源 + 技术博客** | Casper (VLSI 2002) / DesignCon 2004 / Buckwalter 论文；`PyBERT` (**BSD-3-Clause**)；David Banas 博客 | `sisim-engine`, `sisim-wave` |
| **P1-2** | IBIS-AMI 运行时（`.ami`、`AMI_Init/GetWave/Close`、`amicheck`、Backchannel） | 未解析 `[Algorithmic Model]` 与 `.ami`；未对接厂商 `.so` 动态库 | **行业标准 + BSD 开源 + 技术博客** | **IBIS v7.2 Spec Ch.10/10A**；`PyAMI` (**BSD-3-Clause**)；W. Katz / T. Westerhoff / D. Telian 专栏 | `sisim-ibis`, `sisim-ami-worker`, `sisim-engine`, `sisim-cli` |
| **P1-3** | `P` 端口内置 Tx FFE 与 Rx DFE | 缺少 `EMPHASIS` 抽头预加重及无需 AMI 的内置接收端 DFE + `CLOCK_PORT` | **BSD 开源项目** | `PyBERT` (**BSD-3-Clause**) FFE/DFE 游标滤波实现 | `sisim-ir`, `sisim-engine` |
| **P2-1** | `W` 元件频变损耗（`Rs·√f + Gd·f`）与 `TABLEMODEL` RLGC | 仅支持直流 `R0/L0/C0/G0` 集中 $\pi$ 节；缺趋肤/介质色散与表格 RLGC | **经典 IEEE 论文** + 复用 `sisim-fit` | Morched 1999 (ULM) / Grivet-Talocia 2004 (MoC) / Kuznetsov 1996 / Djordjevic-Sarkar 因果介质模型 | `sisim-fit`, `sisim-engine` |
| **P2-2** | `S` 元件群时延剥离（`DELAYHANDLE`）、去嵌（`DEEMBED`）与因果性评估 | 长电长度通道拟合阶数偏高且有微弱预振铃；缺去嵌与 IEEE 370 评分 | **学术专著/标准 + BSD 开源** | *Passive Macromodeling* Ch.11 (DVF)；Triverio 2007；**IEEE 370-2020**；`scikit-rf` (**BSD-3-Clause**) | `sisim-fit`, `sisim-elab` |
| **P2-3** | 电源感知 IBIS 5.0+（`[ISSO_PU/PD]`、`[Composite Current]`、`[Diff Pin]`、`rm_dly/tail`） | 缺栅极调制因子 $K_{\text{SSO}}$、预驱/短路电源电流、真差分耦合与 V-T 裁剪 | **IBIS 标准 BIRD + 技术报告** | **IBIS v7.2** / **BIRD 95.6** / **BIRD 98.3**；IBIS Summit 公开 PPT（A. Muranyi 等） | `sisim-ibis`, `sisim-elab`, `sisim-engine` |
| **P3-1** | `.AC` 小信号扫描与 `.LIN` 多端口网络提取（S/Y/Z/H、混合模、Touchstone 导出） | 已解析 `.AC` 且有复数稀疏 LU，但未接通频域扫描与 `.LIN` 提取 | **复用本仓库 + BSD 开源** | 本仓库 `SparseLu<Complex64>` + `sisim-touchstone`；`scikit-rf` (**BSD-3-Clause**) 变换与混合模公式 | `sisim-engine`, `sisim-touchstone` |
| **P3-2** | 系统级封装/板级命令（`.IBIS`、`.PKG`、`.EBD`、`.ICM`） | 仅支持单引脚 `B` 缓冲器，未支持整芯片引脚映射与封装/板级宏展开 | **行业标准规范** | **IBIS v7.2 Ch.7/8**（`[Package Model]` / `.ebd`）及 **IBIS ICM v1.1** 规范 | `sisim-ibis`, `sisim-elab` |
| **P3-3** | 内置 2D 截面场求解器（`.MATERIAL`/`.LAYERSTACK`/`.SHAPE`/`FieldSolver`） | 未实现由 PCB 叠层几何实时提取频变 $R(f), L(f), G(f), C(f)$ | **经典论文 + MIT 开源（禁碰 GPL）** | Weeks 1979（细丝法）、Wei 1984（多层 2D MoM）、Huray 2010；MIT `FastCap`/`FastHenry` (**MIT**，严禁参考 GPL 的 `MMTL`/`atlc`) | `sisim-field2d`（新建）, `sisim-elab` |

---

## 三、分模块详细攻关方案

### P0：现存案例全面打通、自动测量引擎与多核并行

#### P0-1：无源元件显式键值语法（`R=/L=/C=`）与全量瞬态案例对标

1. **未完成内容与现状**
   - 39 个真实 SI 验证案例中，有 4 个案例因 `Cname n1 n2 C=expr` 显式键值赋值写法触发解析错误 `E0202`。同类 SPICE 兼容写法还包括 `R1 a b R='...'`、`L1 a b L='...'`、并联倍增因子 `M=...`、温度系数 `TC1`/`TC2`、以及初始条件 `IC=...`。
   - 此外，已有 35 个瞬态案例中目前完成了 6 个核心多端口通道的 `.tr0` 逐信号对标，其余 29 个瞬态验证案例尚未纳入全量自动化 `.tr0` 波形精度回归。
2. **参考资料策略**
   - **开源项目**：直接使用仓库 `references/hspice_tr0_parser`（**Apache-2.0**）将 HSPICE `.tr0` 批量转换为 `.raw` 与 `SISim` 波形对标。
   - **论文 / 博客**：**无需查找学术论文**，属于标准 SPICE 网表语法补齐与自动化回归工程。
3. **具体实现与落地方案**
   - 在 `crates/sisim-netlist/src/parse.rs` 扩展 R/L/C 元件词法与语法解析：位置值缺失但存在 `R=`/`L=`/`C=` 键值参数时直接绑定为主阻值/感值/容值；同时透传 `M`、`TC1`/`TC2`、`IC` 至 `sisim-elab` 进行参数折叠（如等效并行 $R/M$、$L/M$、$M \cdot C$）。
   - 基于现有对比工具链建立批量回归脚手架，对全部 35 个 `.tran` 案例跑完 HSPICE 对标，统一收敛到门限指标（50% 边沿中位误差 `< 1% UI`，幅值 RMS `< 2% swing`）。

#### P0-2：`.MEASURE`（`TRAN` / `STATEYE`）与 `.PRINT` 执行引擎

1. **未完成内容与现状**
   - `sisim-netlist` 已能解析 `.MEASURE` / `.PRINT` 语句，但在 `compat/hspice-B-2008.09.toml` 中执行状态仍为 `exec = "none"`。
   - 缺失的核心测量语法：
     - 瞬态边沿与延时：`TRIG ... VAL= ... RISE|FALL|CROSS=n|LAST` 到 `TARG ...`、`WHEN ...`、`TD=...`；
     - 区间统计：`MAX`、`MIN`、`PP`、`AVG`、`RMS`、`INTEG` 配合 `FROM=... TO=...`；
     - 表达式二次计算：`PARAM='...'`；
     - 统计眼图指标：`.MEASURE STATEYE <name> Heye|Veye <port> [tol=1e-20]`。
2. **参考资料策略**
   - **开源项目**：参考 `references/ngspice/src/frontend/measure.c`（**Modified BSD**——参考逻辑前务必核查对应单文件头部声明为 BSD 许可），核对边沿触发计数（`RISE/FALL/CROSS/LAST`）、`TD` 起始屏蔽窗口与线性过阈值插值语义。
   - **论文 / 博客**：无需学术论文；可参考常规 SPICE `.MEASURE` 工程应用笔记确认边缘未触发时的 `failed` 返回约定。
3. **具体实现与落地方案**
   - 在 L0 基础层新建 `crates/sisim-wave/src/measure.rs`，将 `.MEASURE` 做成完全独立于 MNA 求解器的纯后处理求值器，直接消费 `Waveforms`（瞬态）与 `StatEyeResult`（统计眼图）。
   - 在 `crates/sisim-cli` 输出与业界习惯一致的 `.mt0`（瞬态测量表）与 `.ms0`（统计眼图测量表）文本结果，以及 `.PRINT` 列式数据导出。

#### P0-3：多核并行加速（`--mt <N>`）

1. **未完成内容与现状**
   - 当前单线程已较 16 线程 HSPICE 快 `1.66× ~ 3.42×`，但在大规模互联（如单个案例含 ~9 万个 Foster 极点、36+ 端口 `S` 元件状态空间递归卷积、高端口数 Vector Fitting 留数最小二乘求解，以及后续 `.STATEYE` 多串扰源独立脉冲提取）场景下，CPU 仅利用单核，仍有明显加速空间。
2. **参考资料策略**
   - **开源生态库**：直接采用 Rust 标准并行数据流库 **`rayon`**（`Apache-2.0 OR MIT`）。
   - **论文 / 博客**：无需论文，遵循确定性浮点归约原则即可。
3. **具体实现与落地方案**
   - `sisim-fit`：在多端口 Vector Fitting 留数求解阶段，按响应列/端口并行执行 QR/最小二乘求解。
   - `sisim-engine`：在 `FosterBank::prepare_step(h)` 与 `SParamRuntime::prepare_step(h)` 中并行更新各独立分支/端口的历史状态与诺顿伴随电流，再由主线程按固定索引顺序累加 stamp 至稀疏矩阵，确保并行结果与单线程**比特级确定性一致**。
   - `sisim-cli`：开放 `--mt <N>` 参数配置全局线程池大小。

---

### P1：统计眼图（`.STATEYE`）、内置均衡器（FFE/DFE）与 IBIS-AMI 运行时（最大核心缺口）

#### P1-1：`.STATEYE` 统计眼图与快速时域眼图引擎（`eye()`、`berc()`、抖动、DBI、SSN）

1. **未完成内容与现状**
   - 4 个高速 SerDes `ami/` 验证案例全部依赖 `.STATEYE` 分析语句（`T`、`TRF`、`INCIDENT_PORT`、`PROBE_PORT`、`EDGE=2`、`CLOCK_PORT`）及 `.PROBE`/`.PRINT STATEYE eye(p) berc(p)`。
   - 目前 `sisim-wave` 仅具备基于长瞬态波形折叠的常规眼图统计，尚未构建基于单脉冲/双边沿响应提取与 ISI 概率密度卷积的统计眼图引擎，也缺少 RJ/PJ/DCD 抖动注入、BER 等高线（`berc`）、最坏码型回溯（Worst-Case Bit Pattern）、DBI（Data Bus Inversion）码本约束及 SSN 眼图叠加。
2. **参考资料策略（论文 + BSD 开源 + 技术博客三结合）**
   - **核心论文（必读，奠定算法骨架）**：
     1. B. Casper, M. Haycock, R. Mooney, *"An accurate and efficient analysis method for multi-Gb/s chip-to-chip signaling schemes"*, **2002 IEEE Symposium on VLSI Circuits** —— 统计眼图（StatEye）奠基论文：提出单比特脉冲响应（SBR）在各 UI 游标处采样，并利用离散电压分布一维递归卷积计算精确到 $10^{-15}\sim 10^{-20}$ BER 的 ISI PDF。
     2. A. Sanders, M. Resso, J. D'Ambrosia, *"Channel Compliance Testing Utilizing Novel Statistical Eye Methodology"*, **DesignCon 2004** —— 工业界 StatEye 规范的完整数学定义、双边沿叠加与水平/垂直浴盆曲线（Bathtub）积分公式。
     3. J. Buckwalter 等关于非线性不对称驱动器多边沿响应（Multi-Edge / State-Transition Matrix ISI PDF，直接对应 HSPICE `EDGE=2` 及以上选项，精确处理上升沿与下降沿响应不对称导致的眼图偏移）的 IEEE TMTT / DesignCon 论文。
   - **开源项目（可直接对照算法细节与单元测试）**：
     - **`capn-freako/PyBERT`**（作者 David Banas，许可证 **`BSD-3-Clause`**，仓库 `https://github.com/capn-freako/PyBERT`）：完整开源实现了脉冲/阶跃响应提取、统计 ISI PDF 卷积、RJ（高斯核）/ PJ（正弦/双狄拉克核）/ DCD 抖动注入、2D 眼图 PDF 矩阵、BER 等高线与浴盆曲线提取。
   - **技术文章 / 博客**：
     - David Banas 在 DesignCon 与 EDN 发表的 *PyBERT & Statistical Eye Analysis* 系列文章；
     - *Signal Integrity Journal* 关于统计眼图 PDF 归一化（$\text{BER}(-\infty) = \text{BER}(+\infty) = 0.5$、PDF 量纲 `[1/V]` 或 `[1/mV]`）与最坏码型动态规划回溯的实践专栏。
3. **具体实现与落地方案**
   - 在 `sisim-engine` 新增 `stateye.rs` 调度模块，在 `sisim-wave` 扩展 `stateye_post.rs` 统计分布数据结构：
     1. **特征响应提取**：复用现有瞬态引擎，分别激励主通道 `INCIDENT_PORT` 与各串扰攻击源端口，跑极短时长的单脉冲或双边沿（`EDGE=2`：独立提取上升阶跃 $s_r(t)$ 与下降阶跃 $s_f(t)$）仿真，得到微秒/纳秒级脉冲响应矩阵 $h_{ij}(t)$；
     2. **相位切片 ISI 卷积**：将 1 UI 划分为 $M$ 个相位点 $\phi_k$，在离散电压网格上执行前/后游标 ISI 分布卷积（线性通道采用 FFT/直接卷积，`EDGE=2` 采用基于前驱比特状态的 Markov 转移矩阵条件卷积）；
     3. **串扰与抖动融合**：将各攻击源在独立均匀相位下的 PDF 与主通道 PDF 做电压卷积，再沿时间轴与 RJ/PJ/DCD 抖动核做水平卷积，输出 `eye(p)` 2D PDF 矩阵；
     4. **BER 等高线与测量**：在每个相位列沿电压轴双向累积积分得到 `berc(p)` 等高线矩阵，直接供 P0-2 的 `.MEASURE STATEYE Heye/Veye` 提取任意目标误码率（如 `1e-12`、`1e-20`）的眼宽与眼高；后续扩展 DBI 状态转移约束与 SSN 电源噪声耦合脉冲叠加。

#### P1-2：IBIS-AMI 算法模型接口（`.ami` 解析、`AMI_Init`/`AMI_GetWave`/`AMI_Close`、独立 Worker、`amicheck`、Backchannel）

1. **未完成内容与现状**
   - `sisim-ibis` 尚未解析 IBIS 文件中的 `[Algorithmic Model]` 关键字块与配套 `.ami` 参数树文件；
   - 尚未具备加载厂商 Linux 64 位 `.so`（如 `tx_*.so` / `rx_*.so`）执行 Tx/Rx 均衡、自适应 CTLE/DFE 与 CDR 时钟恢复的能力，也未实现 `AMI_REMOVE_DC_OFFSET`、中继器（Repeater）与 Backchannel Link Training（`BCI_Protocol`）。
2. **参考资料策略（行业官方标准为主 + BSD 开源 + 专家专栏）**
   - **行业标准规范（最权威、免费公开，直接作为实现说明书）**：
     - **IBIS Open Forum Specification Version 7.2, Chapter 10 & Chapter 10A (*Algorithmic Modeling Interface*)**（`https://ibis.org/ver7.2/`）：严格定义了三个 C ABI 函数原型（`AMI_Init`、`AMI_GetWave`、`AMI_Close`）、`AMI_parameters_in` / `AMI_parameters_out` 字符串内存所有权契约、`.ami` S-表达式语法树（`Reserved_Parameters` 中的 `Init_Returns_Impulse`、`GetWave_Exists`、`Use_Init_Output`、`Max_Init_Aggressors`、`Ignore_Bits`、`Modulation_Levels` 与 `Model_Specific` 树）、中继器级联流与 Backchannel 训练协议。
   - **开源项目**：
     - **`capn-freako/PyAMI`**（原 `PyIBIS-AMI`，许可证 **`BSD-3-Clause`**，仓库 `https://github.com/capn-freako/PyAMI`）：提供了完整的 `.ami` S-表达式解析器、C ABI 参数打包/解包与独立模型校验工具，非常适合作为 `sisim-ibis` 的 `.ami` 解析器与 `spice-si amicheck` 子命令的参考蓝本。
   - **技术文章 / 博客**：
     - Walter Katz、Todd Westerhoff（SiSoft/MathWorks）及 Donald Telian 在 *Signal Integrity Journal* 与 IBIS Summit 发布的 *"Understanding IBIS-AMI Simulations"* 经典系列文章：清晰拆解了 `Init_Returns_Impulse` $\times$ `GetWave_Exists` 四种组合下的仿真器调用顺序、通道冲激响应串联法则，以及 `AMI_REMOVE_DC_OFFSET` 去直流偏置的处理时机。
3. **具体实现与落地方案**
   - **步骤 1（Safe Rust 解析层）**：在 `crates/sisim-ibis` 新增 `[Algorithmic Model]` 解析与 `.ami` S-表达式 AST 解析器，支持树形参数合并、类型/范围校验及网表覆盖参数生成 `AMI_parameters_in` 字符串。
   - **步骤 2（独立 FFI 沙箱进程）**：新增独立二进制 crate `crates/sisim-ami-worker`（唯一允许 `unsafe`，依赖 `libloading`（`ISC` 许可）），通过二进制帧协议向主进程暴露 `LoadLibrary` / `AmiInit` / `AmiGetWave` / `AmiClose` 四个 RPC 原语，隔离 `.so` 崩溃风险。
   - **步骤 3（双模仿真管线）**：在 `crates/sisim-engine/src/ami.rs` 实现 IBIS 规范定义的两条标准流：
     - **统计（LTI）流**：将通道单脉冲响应矩阵传入 Tx/Rx `AMI_Init`，取回均衡后冲激响应送入 P1-1 `.STATEYE` PDF 卷积引擎；
     - **时域（Bit-by-Bit / NLTV）流**：生成长序列 PRBS 波形经通道卷积后分块喂给 Tx/Rx `AMI_GetWave`，收集均衡输出波形与 Rx CDR 返回的 `clock_times` 采样点，折叠生成自适应均衡眼图与浴盆曲线。
   - **步骤 4（校验工具与案例验收）**：在 `sisim-cli` 提供 `spice-si amicheck <model.ibs> <model.ami> <model.so>` 独立测试命令，并用 4 个真实 `ami/` 案例与 HSPICE 对标 `Veye`/`Heye` 与 `berc`。

#### P1-3：`P` 端口内置发送端 FFE（预加重/去加重）与接收端内置 DFE

1. **未完成内容与现状**
   - 许多通道早期评估不带厂商 `.so` AMI 模型，而是直接在 `P` 端口声明发送端 FIR 抽头均衡（`EMPHASIS` pre/main/post cursor 权重）与接收端内置 DFE 判决反馈抽头（配合 `CLOCK_PORT` 外部时钟采样）。当前 `PortElement` 尚未实现该功能。
2. **参考资料策略**
   - **开源项目**：参考 **`capn-freako/PyBERT`**（**BSD-3-Clause**）中的 Tx FFE 脉冲线性卷积预加重与 Rx DFE 判决反馈游标抵消（在统计眼图中直接从主脉冲响应决策点扣除前 $N$ 个 post-cursor 游标分量，无额外卷积开销）。
   - **论文 / 博客**：基础离散时间均衡公式，无需额外深挖论文。
3. **具体实现与落地方案**
   - 在 `crates/sisim-ir` 的 `PortElement` 扩展 `TxFfeSpec`（归一化抽头权重数组）与 `RxDfeSpec`（抽头数、限幅范围、外部时钟端口引用），统一接入 `.TRAN` 激励波形生成与 `.STATEYE` 脉冲响应预处理管线。

---

### P2：高频互连色散物理与电源感知 IBIS（SI/PI 协同精度进阶）

#### P2-1：`W` 传输线元件频变趋肤效应与介质损耗（`Rs·√f + Gd·f` 及 `TABLEMODEL` RLGC）

1. **未完成内容与现状**
   - 当前 `crates/sisim-engine/src/tline_w.rs` 基于直流参数 `R0, L0, C0, G0` 展开为多节集中参数 $\pi$ 网络，忽略了高频趋肤效应 `Rs`（阻抗 $\propto \sqrt{f}$ 且含感性相位分量）和介质损耗 `Gd`（电导 $\propto f$ 且伴随介电常数对数色散），也未支持 `Input Model 4` 频变表格模型（`.MODEL ... SP` / `TABLEMODEL` 给出任意频点 $R(f), L(f), G(f), C(f)$ 矩阵）。
   - 当走线较长（> 5 inch）或速率超过 16 Gbps 时，集中 $\pi$ 节会产生高频截断伪吉布斯振荡，且无法刻画真实趋肤/介质衰减。
2. **参考资料策略（以经典 IEEE 论文为主 + 复用本仓库现有核心引擎）**
   - **核心论文（必读，现代商业 SPICE `W` 元件标准算法）**：
     1. A. Morched, B. Gustavsen, M. Tartibi, *"A universal model for accurate calculation of electromagnetic transients on overhead lines and underground cables"*, **IEEE Transactions on Power Delivery**, vol. 14, no. 3, 1999 —— 著名的 **Universal Line Model（ULM，通用多导体传输线模型）**：显式剥离各模态传播时延 $\tau_m$，分别用 Vector Fitting 拟合特征导纳矩阵 $Y_c(s)$ 与剥离时延后的传播矩阵 $H(s)$。
     2. S. Grivet-Talocia, H.-M. Huang, A. E. Ruehli, F. Canavero, I. M. Elfadel, *"Transient analysis of lossy transmission lines: an effective approach based on the method of characteristics"*, **IEEE TCAD**, 2004 —— 广义特征线法（**Generalized MoC + 有理函数递归卷积**）。
     3. D. B. Kuznetsov, J. E. Schutt-Ainé, *"Optimal transient simulation of transmission lines"*, **IEEE TCAS-I**, 1996；以及 Djordjevic-Sarkar 宽带因果介质色散公式（确保 $G_d \cdot f$ 对应的复介电常数 $\varepsilon(f)$ 满足 Kramers-Kronig 因果关系，消除时域超前非因果振铃）。
   - **开源项目**：**无需引入外部求解代码**，直接复用本仓库已经打磨成熟的 `sisim-fit`（Fast Vector Fitting + 无源性强制）与 `sisim-engine/src/tline_ideal.rs` 历史波形环形时延插值缓冲！
3. **具体实现与落地方案**
   - **频域采样构造**：对于解析 RLGC，构造满足因果律的频域阻抗与导纳矩阵 $Z(j\omega) = R_0 + j\omega L_0 + R_s (1 + j)\sqrt{\omega / 2\pi}$ 与 Djordjevic-Sarkar 因果 $Y(j\omega)$；对于 `TABLEMODEL` 表格输入，在频点上直接插值并做因果/无源性预检。
   - **MoC / ULM 宏模型化**：在各频点计算特征导纳 $Y_c(j\omega)$ 与传播算子 $H(j\omega) = \exp(-\sqrt{Z(j\omega)Y(j\omega)}\ell)$，提取各传播模态群时延 $\tau_m$ 后，将平滑的 $Y_c(j\omega)$ 与 $H_m(j\omega) e^{j\omega \tau_m}$ 送入 `sisim-fit` 拟合为无源极点-留数状态空间。
   - **瞬态推进**：在 `tline_w.rs` 用双端诺顿伴随历史波源 + 时延环形缓冲实现 $O(N_{\text{poles}})$ 复杂度瞬态推进，彻底消除多节 $\pi$ 网络的网格色散振荡。

#### P2-2：`S` 元件群时延剥离（`DELAYHANDLE`）、去嵌（`STAMP=DEEMBED`）与因果性质量检查

1. **未完成内容与现状**
   - 当前 `sisim-fit` 对 `S` 元件采用直接无时延 Vector Fitting：对短封装/PCB 通道精度极佳（实测误差 `< 1 ps`），但对电长度很长（如 20 inch 背板级联 S 参数，$\tau \gg 1/f_{\max}$）的通道，无时延有理函数需要极高阶数才能逼近相位旋转 $e^{-j\omega \tau}$，容易导致拟合耗时增加且脉冲前沿出现微弱非因果预振铃（pre-ringing）。
   - 另缺少频域夹具去嵌（`STAMP=DEEMBED`）与符合工业标准的 S 参数质量评分报告（因果性/无源性/互易性）。
2. **参考资料策略（学术专著/标准 + BSD 开源项目）**
   - **核心专著、论文与标准**：
     1. S. Grivet-Talocia & B. Gustavsen, ***Passive Macromodeling: Theory and Applications***, Wiley-IEEE Press, 2015, **Chapter 11 (*Time-Delayed Macromodels*)** —— Delayed Vector Fitting（**DVF**）权威教材，详述基于最小相位 Hilbert 变换的端口对时延提取与分段无源性验证。
     2. P. Triverio, S. Grivet-Talocia, M. S. Nakhla, F. G. Canavero, R. Achar, *"Stability, causality, and passivity in electrical interconnect models"*, **IEEE TADV**, 2007 —— 广义 Kramers-Kronig / Hilbert 因果性检测与截断带外误差界分析。
     3. **IEEE Std 370-2020**（*Electrical Characterization of Printed Circuit Board and Related Interconnects at Frequencies up to 50 GHz*）—— 工业界标准的无源性（PQMi）、互易性（RQMi）与因果性（CQMi）量化评估体系。（注：也可阅读 Pete Pupalaikis 出版的 ***S-Parameters for Signal Integrity*** 专著理论推导，但**禁止参考**其协议不明的 `Nubis-Communications/SignalIntegrity` 仓库源码。）
   - **开源项目**：
     - **`references/scikit-rf`**（**BSD-3-Clause**）：参考其 T 矩阵级联去嵌（`Network.de_embed`）、时域门控（`time_gate`）、群时延与无源性检查实现。
3. **具体实现与落地方案**
   - 在 `crates/sisim-fit` 新增两项能力：
     1. **延迟剥离模块（DVF）**：对透射项 $S_{ij}(j\omega)$ 通过离散 Hilbert 变换分离最小相位与超额群时延 $\tau_{ij}$，对剥离后的慢变谱 $\tilde{S}_{ij}(j\omega) = S_{ij}(j\omega)e^{j\omega\tau_{ij}}$ 执行低阶 VF，瞬态侧结合环形延迟缓冲实现，使长背板极点阶数下降 3~5 倍；
     2. **IEEE 370 质量诊断**：在 `spice-si check` / `sisim-fit` 输出每个 Touchstone 文件的 PQMi / RQMi / CQMi 质量报告。
   - 在 `crates/sisim-elab` 支持 `STAMP=DEEMBED`（频域 T 矩阵/导纳负号剥离夹具后再执行无源宏模型拟合，或按标准端口反向连接语义展开）。

#### P2-3：电源感知 IBIS 5.0+（`[ISSO_PU/PD]`、`[Composite Current]`、`[Diff Pin]`、`rm_dly/tail`）

1. **未完成内容与现状**
   - 当前 `crates/sisim-engine/src/ibis_buffer.rs` 在 `POWER=OFF` 接入真实非理想 PDN 时，已将输出级 I-V 曲线动态参考到实时轨电压 `nd_pu`/`nd_pd`，但仍缺少 IBIS 5.0+ 的完整电源完整性（PI/SI 协同）机制：
     - 栅极调制效应 `[ISSO_PU]` / `[ISSO_PD]`（当核心电源跌落时，前级驱动栅压同步下降导致的有效驱动能力衰减因子 $K_{\text{SSO}}$）；
     - `[Composite Current]`（缓冲器翻转期间从电源轨抽取的预驱动电流 + 上下拉直通短路电流）；
     - `[Diff Pin]` 真差分对共用尾电流源耦合行为；
     - HSPICE 常用 V-T 预处理参数 `rm_dly_rwf`/`rm_dly_fwf`（切除死区前导延时）与 `rm_tail_rwf`/`rm_tail_fwf`（切除长尾稳态段）。
2. **参考资料策略（IBIS 官方规范 BIRD + IBIS Summit 技术报告）**
   - **行业标准与 BIRD 原始提案（免费公开、含完整公式）**：
     - **IBIS v5.0 ~ v7.2 Specification**，以及核心提案文档 **BIRD 95.6**（`[Composite Current]` 规范）与 **BIRD 98.3**（`[ISSO_PU]` / `[ISSO_PD]` Gate Modulation Effect 规范，`https://ibis.org/birds/`）。
   - **技术文章 / 应用笔记**：
     - Arpad Muranyi、Zhiping Yang、Randy Wolff 等在 **IBIS Summit** 公开的系列技术报告 *"Power-Aware IBIS Modeling (SSN / SSO Simulation)"*：明确给出有效驱动电流 $I_{\text{pu\_eff}} = K_{\text{SSO\_PU}}(V_{\text{table\_pu}}) \cdot k_{\text{pu}}(t) \cdot I_{\text{pu}}(V)$、防止与输出级直流电流重复计数的扣除算法，以及保持电源引脚电荷守恒的节点电流分配。
3. **具体实现与落地方案**
   - 在 `crates/sisim-ibis` 补充解析 `[ISSO_PU]`、`[ISSO_PD]`、`[Composite Current]`（含 `I_typ/I_min/I_max` 波形表）与 `[Diff Pin]`；
   - 在 `crates/sisim-engine/src/ibis_buffer.rs` 的 Newton-Raphson 伴随矩阵中，加入 $K_{\text{SSO}}$ 对供电轨电压 `nd_pu`/`nd_pd` 的解析交叉跨导项 $\partial I / \partial V_{\text{rail}}$，保证强 PDN 跌落场景下的二次收敛，并叠加扣除输出电流后的净预驱/短路电流到供电节点；
   - 在 `crates/sisim-elab` 的 V-T 表归一化预处理阶段实现 `rm_dly_*` 与 `rm_tail_*` 裁剪选项。

---

### P3：频域网络参数提取（`.AC` + `.LIN`）、封装板级宏命令与内置 2D 场求解器

#### P3-1：`.AC` 小信号频域求解器与 `.LIN` 多端口网络参数提取（S/Y/Z/H、混合模、Touchstone 导出）

1. **未完成内容与现状**
   - `sisim-netlist` 已识别 `.AC` 语句，但 `sisim-engine` 尚未实现频域复数 MNA 扫描，也未支持 `.LIN` 多端口网络参数提取（单端 S/Y/Z/H、混合模 `SDD/SCC/SDC/SCD`、群时延、稳定性因子 $K/\mu$ 及直接导出 `.sNp` Touchstone 文件）。
2. **参考资料策略（最大化复用本仓库资产 + BSD 开源公式）**
   - **本仓库已有资产（开发成本低）**：
     - `crates/sisim-linalg` **已完成并交叉验证了复数稀疏 LU `SparseLu<Complex64>`**（见 `crates/sisim-linalg/tests/cross_check.rs`）；
     - `crates/sisim-touchstone` 已完备支持 Touchstone v1/v2 读写。
   - **开源项目**：
     - **`references/scikit-rf`**（**BSD-3-Clause**）：参考任意复参考阻抗 $Z_{0,i}(f)$ 下的广义散射参数转换（Kurokawa power-waves / pseudo-waves）、单端转广义混合模 `se2gmm`、以及稳定性因子 $K/\mu$ 公式。
3. **具体实现与落地方案**
   - 在 `crates/sisim-engine` 新增 `ac.rs` 与 `lin.rs`：
     1. 先执行 `.OP` 求直流工作点，将非线性器件（如 IBIS 静态端接 I-V）在工作点线性化为电导 $G$ 与电容 $C$；
     2. 在每个扫描频点 $\omega$ 上，将 `S` 元件与 `W` 元件的频域精确导纳 $Y_{\text{elem}}(j\omega)$（无拟合误差！）连同 $G + j\omega C$ 组装进复数稀疏矩阵，调用一次 `SparseLu<Complex64>` 分解；
     3. 对 `.AC` 激励右端项求解节点频域响应；对 `.LIN` 的 $P$ 个 `P` 端口依次施加单位激励回代（仅一次 LU 分解，$P$ 次低开销三角回代）直接求得端口导纳矩阵 $Y_P(j\omega)$，转换为 S/Z/H 与混合模并导出 Touchstone 文件（可同时支持基于 S 参数 IFFT 的快速 TDR 阻抗剖面计算）。

#### P3-2：芯片-封装-板级系统级 IBIS 命令（`.IBIS`、`.PKG`、`.EBD`、`.ICM`）

1. **未完成内容与现状**
   - 目前通过单个 `B` 缓冲器语句手工例化引脚，尚未支持芯片级 `.IBIS` 宏命令（根据 `[Pin]` 表与 `R_pin/L_pin/C_pin` 自动实例化整组 I/O）、独立封装模型 `.PKG`（`[Package Model]` 稀疏/带宽/满矩阵耦合 RLC）、板级拓扑 `.EBD`（Electrical Board Description）及互连描述 `.ICM`。
2. **参考资料策略（行业标准规范驱动）**
   - **行业标准规范**：**IBIS v7.2 Specification Chapter 7 (`[Package Model]`) & Chapter 8 (`[Electrical Board Description]`)**，以及 **IBIS ICM v1.1 Specification**（全部在 `ibis.org` 免费公开，纯语法与等效电路展开规则，无需论文）。
3. **具体实现与落地方案**
   - 在 `crates/sisim-ibis` 增加 `[Pin]`、`[Package Model]`、`.ebd` 与 `.icm` 解析器；
   - 在 `crates/sisim-elab` 将这些高层系统描述**直接降维展开（lowering）**为 `sisim-ir` 已有的 `IbisBuffer` + `R/L/C/K` 耦合矩阵 + `T/W` 传输线网络，完全零侵入底层求解器。

#### P3-3：内置 2D 截面准静态电磁场求解器（`.MATERIAL`、`.LAYERSTACK`、`.SHAPE`、`.FSOPTIONS`、`MODELTYPE=FieldSolver`）

1. **未完成内容与现状**
   - 当用户网表不直接提供 RLGC 矩阵，而是通过 `.MATERIAL`（金属电导率、介质 $\varepsilon_r/\tan\delta$、表面粗糙度）、`.LAYERSTACK`（PCB 叠层）和 `.SHAPE`（矩形/梯形走线截面）声明 `W` 元件 `MODELTYPE=FieldSolver` 时，需要内置 2D 电磁场求解器从几何截面提取频变 $R(f), L(f), G(f), C(f)$。
2. **参考资料策略（严守 GPL 红线，采用经典 IBM/MIT 论文 + MIT 许可开源算法思想）**
   - **合规红线警示**：开源 2D 传输线场求解器 Mayo Clinic `MMTL` / `TNT` 与 `atlc` 均为 **`GPL-2.0`** 协议，**严禁阅读、复制或翻译其任何源码**（仅可在离线测试环境作为独立外部工具生成数值比对基准）。
   - **可参考的宽松许可开源项目**：
     - MIT CAD Group 原始发布的 **`FastCap` / `FastHenry`**（**MIT Permissive Academic License**）：分别奠定了多层介质边界元法（BEM）提取电容矩阵 $C/G$，以及导体截面细丝剖分法（Filament Method）提取频变趋肤与邻近效应阻抗 $R(f) + j\omega L(f)$ 的标准架构（注：商业 SPICE 内置 2D 场求解器底层同样采用细丝法 + 边界元法路线）。
   - **核心论文（完整算法公式来源）**：
     1. W. T. Weeks, L. L. Wu, M. F. McAllister, A. Singh, *"Resistive and inductive skin effect in rectangular conductors"*, **IBM Journal of Research and Development**, vol. 23, no. 6, 1979 —— 经典的 **Weeks 2D 电流细丝法**：将矩形/梯形导体截面按趋肤深度向边缘几何加密剖分为纵向电流细丝，组装二维磁准静态阻抗矩阵直接求任意频点下的内/外自感互感 $L(f)$ 与趋肤/邻近电阻 $R(f)$。
     2. C. Wei, R. F. Harrington, J. R. Mautz, T. K. Sarkar, *"Multiconductor transmission lines in multilayered dielectric media"*, **IEEE TMTT**, vol. 32, no. 4, 1984 —— 多层层状介质二维格林函数与矩量法/边界元法，精确计算任意多层微带线/带状线电容矩阵 $C$、高频外电感 $L_\infty$ 与介质损耗 $G(f)$。
     3. P. G. Huray et al., *"Impact of copper surface texture on loss: A model that works"*, **DesignCon 2010** —— 工业界主流的 **Huray 雪球表面粗糙度模型**（同步实现经典的 Hammerstad-Jensen 粗糙度修正公式）。
3. **具体实现与落地方案**
   - 新增独立纯算法 crate **`crates/sisim-field2d`**（L1/L2 层，复用 `sisim-linalg` 稠密复数/实数线性求解器，保持 `#![forbid(unsafe_code)]`）：
     1. **几何网格剖分器**：解析 `.LAYERSTACK`/`.SHAPE`，对介质交界面做边界元线段离散，对铜箔截面按最小趋肤深度做非均匀加密细丝剖分；
     2. **电准静态求解器（BEM/MoM）**：按 Wei 1984 多层介质格林函数求解静态/频变 $C(f)$ 与结合 Djordjevic-Sarkar 损耗角正切的因果 $G(f)$；
     3. **磁准静态求解器（Weeks 细丝法）**：按 Weeks 1979 在对数频点扫描计算含趋肤效应与多线邻近效应的 $R(f), L(f)$，并乘以 Huray / Hammerstad-Jensen 铜箔表面粗糙度修正因子；
     4. **输出对接**：生成标准 `TABLEMODEL` 频变 RLGC 矩阵（支持缓存导出 `.rlgc` 文件复用），无缝交由 P2-1 的 `W` 元件 MoC 引擎完成瞬态与频域仿真。

---

## 四、实施路线图、Crate 架构映射与量化验收标准

### 4.1 推荐执行节奏与 Crate 归属

| 阶段 | 建议周期 | 核心交付物 | 涉及 Crate |
| :--- | :--- | :--- | :--- |
| **Phase 0（P0）** | 1 ~ 2 周 | 39/39 案例 100% 通过 `check`；35 个 `.tran` 案例全量 `.tr0` 自动化对标；`.MEASURE TRAN` + `.PRINT` 上线；`--mt <N>` 多核并行落地 | `sisim-netlist`, `sisim-elab`, `sisim-wave`, `sisim-fit`, `sisim-engine`, `sisim-cli` |
| **Phase 1（P1）** | 3 ~ 5 周 | `.STATEYE` 统计眼图（`eye`/`berc`/抖动/`EDGE=2`）；`P` 端口 FFE/DFE；`sisim-ami-worker` 独立进程沙箱 + IBIS-AMI `AMI_Init`/`AMI_GetWave`/`AMI_Close` + `spice-si amicheck`；4 个 `ami/` 案例全量跑通 | `sisim-ibis`, `sisim-ir`, `sisim-ami-worker`（新建）, `sisim-engine`, `sisim-wave`, `sisim-cli` |
| **Phase 2（P2）** | 3 ~ 4 周 | `W` 元件 ULM/MoC 频变趋肤与介质损耗 + `TABLEMODEL`；`S` 元件 DVF 群时延剥离 + 去嵌 + IEEE 370 质量报告；IBIS 5.0+ `[ISSO_PU/PD]` / `[Composite Current]` / `[Diff Pin]` / `rm_dly/tail` | `sisim-fit`, `sisim-ibis`, `sisim-elab`, `sisim-engine` |
| **Phase 3（P3）** | 4 ~ 6 周 | `.AC` + `.LIN` 复数 MNA 频域提取与 Touchstone 导出；`.IBIS`/`.PKG`/`.EBD`/`.ICM` 系统级展开；`sisim-field2d` 2D 截面准静态电磁场求解器 | `sisim-engine`, `sisim-touchstone`, `sisim-ibis`, `sisim-elab`, `sisim-field2d`（新建） |

### 4.2 对标 PrimeSim HSPICE `X-2025.06` 量化验收门限

每一阶段完成后，均须在本地与 PrimeSim HSPICE `X-2025.06` 实测结果自动对标并全部通过以下门限及仓库门禁（`cargo fmt` / `cargo clippy -D warnings` / `cargo test --workspace --release` / `cargo xtask check-policy` / `cargo xtask regress`）：

1. **`.TRAN` 瞬态仿真（全量 35 个瞬态案例）**
   - 50% 过阈值边沿中位时序偏差：`< 1% UI`（或 `< 2 ps`）；
   - 稳态高/低电平与摆幅误差：`< 2% swing`；
   - 全程波形皮尔逊相关系数：$r > 0.998$；
   - `.MEASURE TRAN` 关键延时/幅值读数偏差：`< 1%`（或 `< 2 ps`）。
2. **`.STATEYE` + IBIS-AMI（全量 4 个 SerDes `ami/` 案例）**
   - 在目标 BER（`1e-12` / `1e-15` / `1e-20`）下的统计与时域眼图指标：**眼高 `Veye` 误差 `< 3%`**、**眼宽 `Heye` 误差 `< 2% UI`**；
   - `spice-si amicheck` 通过全部厂商 `.so` 模型的内存安全与 ABI 合规性检查，且单 Worker 异常退出不导致主进程崩溃。
3. **高频互连与电源感知（P2 专项回归集）**
   - `W` 元件长有损耦合线（含 `Rs`/`Gd` 与 `TABLEMODEL`）瞬态过冲与衰减偏差 `< 2%`；
   - 长电长度 `S` 元件经 DVF 时延剥离后，前沿非因果预振铃 `< 0.5% swing`，极点阶数较无时延拟合降低 $\ge 50\%$；
   - 接入非理想 PDN 的电源感知 IBIS 案例，轨压跌落与同步开关噪声（SSN）波形偏差 `< 3%`。
4. **频域提取与 2D 场求解器（P3 专项回归集）**
   - `.AC` / `.LIN` 导出 S 参数：幅值误差 `< 0.05 dB`，相位误差 `< 0.5°`；
   - `sisim-field2d` 提取典型微带线、差分带状线与梯形铜箔截面：特征阻抗 $Z_0$ 误差 `< 1%`，单位长度时延误差 `< 1%`，高频衰减常数 $\alpha(f)$（含 Huray 粗糙度）误差 `< 3%`。
