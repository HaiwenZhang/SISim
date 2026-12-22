# SISim 详细开发计划

**状态**　草案，待评审。**日期**　2026-12-22。**关联**　[需求](../RUST_REWRITE_PLAN.md)、[架构设计](2026-12-22-architecture-design.md)。

阶段编号与需求文档第 4 节的 P0–P8 一一对应，本文把每个阶段细化为按 crate 拆分的任务、交付物和退出条件。工期按 **1 名全职开发者** 估算，含测试与文档。

## 0. 总体路线

```mermaid
flowchart LR
    P0["P0 工程基建<br/>W1-2"] --> P1["P1 前端+M1<br/>W3-7"]
    P1 --> P2["P2 线性核心+Sparse<br/>W8-11"]
    P2 --> P3["P3 瞬态+T线 M2<br/>W12-14"]
    P3 --> P4["P4 KLU+PCB 互连<br/>W15-20"]
    P3 --> P5a["P5a Touchstone+拟合<br/>W21-26"]
    P4 --> P5b["P5b IBIS+联合 M3<br/>W27-32"]
    P5a --> P5b
    P5b --> P6["P6 高速扩展<br/>W33-38"]
    P6 --> P7["P7/P8 全语法 M4<br/>持续"]
```

| 里程碑 | 预计周次 | 对外可用能力 |
| --- | --- | --- |
| M1 | W7 | HSPICE 网表（RLC/T/LFSR/PAT/.PROBE）经 ngspice 出探针电压二进制 raw 文件 |
| M2 | W14 | 同一网表在纯 Rust 引擎（自研 Markowitz 稀疏 LU）运行，与 M1 逐探针一致 |
| M3 | W32 | IBIS 收发 + Touchstone/RLC/.sp/W 线通道联合仿真 |
| M4 | 持续 | 目标版本 HSPICE 语法清单全部通过 |

> [!NOTE]
> 线性代数全部自研（不用 faer），相比原计划总工期增加约 4 周：Sparse 1.3 移植 +1 周、KLU +2 周、稠密 QR/特征值 +1 周。P4 与 P5a 依赖 P3 但彼此独立，有第二名开发者时可并行，M3 可提前约 5 周。

## P0 工程基建（W1–W2）

**目标**　仓库可构建、可测试、可一键得到参考 ngspice。

| 任务 | 位置 | 说明 |
| --- | --- | --- |
| 建立 workspace | `Cargo.toml`、`rust-toolchain.toml` | edition 2024，统一 `[workspace.lints]`（`unsafe_code = "forbid"`、clippy pedantic 子集） |
| 创建全部 crate 空壳 | `crates/*` | 按架构文档建 `lib.rs` 与模块占位，确保依赖方向正确 |
| 许可文件 | `LICENSE`、`NOTICE`、`licenses/`、`THIRD-PARTY-NOTICES.md` | 主体 Apache-2.0（已就位）；workspace `license = "Apache-2.0"`，含移植代码的 crate 声明组合许可；CI 检查每个 `.rs` 文件有 SPDX 头 |
| CI | `.github/workflows/ci.yml` | fmt、clippy `-D warnings`、test、`cargo deny`（许可+分层检查） |
| 参考 ngspice 构建 | `xtask/src/ngspice.rs` | `cargo xtask ngspice-build`：在 `target/ngspice-47/` 外部构建，记录 configure 选项、版本与二进制校验值 |
| 用例框架 | `sisim-testkit`、`cases/` | `case.toml` schema、用例发现、`cargo xtask regress` |
| 兼容清单骨架 | `compat/hspice-B-2008.09.toml` | 先录入 M1 涉及的约 40 项语法 |

**退出条件**
- `cargo test --workspace` 与 CI 全绿。
- `cargo xtask ngspice-build` 后能用参考 ngspice 手工跑通一个 RC 网表。

## P1 HSPICE 前端与 M1 参考波形（W3–W7）

**目标**　需求第 3 节的 4 组基准网表（PRBS7/PAT × A/B）经 ngspice 输出正确探针电压。

### W3 `sisim-source` + `sisim-expr`
- [ ] `SourceMap`、`Span` 行列换算、`Origin` 引用链、`Diagnostic` 文本渲染。
- [ ] 稳定错误码表 `code.rs`，首批约 30 个。
- [ ] 工程后缀数值解析（重点：`M`=milli、`MEG`/`X`、`MIL`、尾随单位字母忽略）。
- [ ] 表达式 Pratt 解析与求值，内建函数首批 15 个。
- 测试：后缀全组合表驱动测试；表达式 proptest（打印→解析往返）。

### W4 `sisim-netlist` 词法与加载
- [ ] 逻辑行：首行标题、`*` 整行注释、`$` 行内注释、`+` 续行、空行。
- [ ] 字段切分：`key=value`、括号组、单/双引号、大括号表达式。
- [ ] `.INCLUDE`、`.LIB file section` / `.LIB section ... .ENDL`，相对路径按 HSPICE 规则，循环包含检测。
- 测试：insta 快照（网表 → 逻辑行/Token 列表）；fuzz 目标 `fuzz_netlist`。

### W5 `sisim-netlist` 语句解析
- [ ] 元件卡：R L C K V I E F G H T X（W S B 先识别为“已识别未实现”结构）。
- [ ] 点命令：.PARAM .SUBCKT/.ENDS .MODEL .TRAN .OPTION .PROBE/.PRINT .IC .GLOBAL .TEMP .PAT .END；其余进入 `Unknown`。
- [ ] 源函数：DC/PULSE/PWL/SIN/EXP 以及 **LFSR**、**PAT**（B 串、嵌套、R/RB）。
- [ ] 输出变量：`V(n)`、`V(a,b)`、层次名 `V(X1.n1)`。

### W6 `sisim-ir` + `sisim-elab` 首版
- [ ] IR：NodeTable、DeviceKind（无源、独立源、受控源、IdealTLine）、Waveform、Analysis、ProbeSpec、SimJob、Backend trait。
- [ ] Waveform 求值与断点：PULSE/PWL/SIN/EXP；**LFSR**（种子/抽头/位序/启动时刻）；**PAT**（重复、M 电平、Z 高阻表示）。
- [ ] 展开：参数三级作用域与拓扑排序、子电路展开与层次命名、.GLOBAL、.MODEL 绑定、探针绑定。
- [ ] `capability.rs`：遇到 `Unknown` 或未实现器件，汇总报错。
- 测试：PRBS7 周期 127、首位与移位方向；PAT `B0011` 循环 → `00110011`；非法字符与越界 RB 报错。

### W7 `sisim-wave` + `sisim-ngspice` + CLI → **M1**
- [ ] `WaveSink`、`MemorySink`、`CsvSink`、`validate.rs`。
- [ ] **二进制 raw**：`raw/writer.rs`（ASCII 头、小端 f64 点优先、定宽 `No. Points` 回填、多 plot 拼接、异常中止回填）与 `raw/reader.rs`（binary/ascii、多 plot）。
- [ ] ngspice 适配：`emit.rs` 扁平网表、`pwl.rs`（LFSR/PAT → PWL；Z 态在能力检查中拒绝）、`runner.rs`、`import.rs`（复用 raw 读取器）。
- [ ] 门面 `run_netlist()`，CLI `spice-si run` / `spice-si check`。
- [ ] `cases/stimulus/` 4 组基准 + `cases/errors/` 首批失败路径。

**M1 退出条件**（对应需求第 5 节）
- A 组：tx = 源/2，rx 延迟 250 ps；电压误差 ≤ 2 mV，边沿误差 ≤ 5 ps。
- B 组：500 ps 一阶响应解析解，误差 ≤ 5 mV。
- PRBS7 与等价 PAT 结果一致；步长 5 ps → 2.5 ps 变化 ≤ 2 mV。
- 缺失节点、未知语句、文件缺失均以非零码退出并定位行号。
- `spice-si` 默认生成二进制 raw：数据区长度 = 点数 × 变量数 × 8；参考 ngspice `load` 可读回且与其原生 raw 逐列一致。

## P2 原生线性电路核心与 Sparse 移植（W8–W11）

**目标**　自研稀疏求解器就绪，纯 Rust 求解线性电路的直流工作点与基础瞬态。

| 周 | 任务 | 参考 |
| --- | --- | --- |
| W8 | `sisim-linalg`：`scalar`/`complex`、`csc`、`perm`、`dense/lu`（部分选主，作为后续对照基准）、`SparseLu` trait。`sisim-engine`：`mna/layout`、`pattern`、`stamp`；R、独立源、受控源 E/F/G/H 的 DC 戳记；`analysis/op.rs` 线性直解（先用 dense） | ngspice `src/spicelib/devices/<dev>/<dev>load.c` |
| W9 | `linalg/markowitz`：正交链表 `matrix.rs`、元素句柄与清零 `build.rs`、内外索引映射 | `src/maths/sparse/spalloc.c`、`spbuild.c`、`spdefs.h` |
| W10 | `markowitz/pivot.rs`（Markowitz 计数、相对阈值、对角优先）、`factor.rs`（`order_and_factor` 与仅数值 `factor`、填充元、主元过小自动重选主）、`solve.rs`、`extra.rs`（奇异定位、条件数估计）；复数实例化 | `spfactor.c`、`spsolve.c`、`spextra.c` |
| W11 | 引擎切换到 Markowitz；C、L、K 伴随模型；`integrate/method.rs` BE + Trapezoidal；定步长瞬态；浮空节点/电压源回路诊断（奇异行列号映射回节点名）；`probe.rs`；`NativeBackend` 接入门面 | `src/maths/ni/niinteg.c`、`nicomcof.c`、`src/spicelib/analysis/cktop.c` |

**退出条件**
- 分压、浮空报错、RC 阶跃、RL 阶跃、RLC 振铃、层次探针用例通过解析解校验。
- Markowitz 与 dense 在 proptest 随机电路矩阵（含零对角、MNA 电压源支路）上解一致，相对残差 ≤ 1e-12。
- 填充元数量与参考 ngspice Sparse 在同一矩阵上同量级（记录对比表）。

## P3 瞬态控制与理想传输线 → M2（W12–W14）

| 周 | 任务 | 参考 |
| --- | --- | --- |
| W12 | `analysis/breakpoints.rs`（源断点、tstop、输出时刻）；`integrate/lte.rs` 截断误差步长控制；Gear2；拒步回滚（`integrate/state.rs` 接受/回滚） | `src/spicelib/analysis/dctran.c`、`cktterr.c` |
| W13 | `devices/tline_ideal.rs`：特征线法 + `history/delay.rs` 插值历史；延迟引入的断点 | `src/spicelib/devices/tra/` |
| W14 | 原生 LFSR/PAT（含 Z 高阻：源支路断开）；`spice-si compare`；双后端回归纳入 CI | — |

**M2 退出条件**
- M1 全部用例原生后端通过；与 ngspice 在公共物理时刻逐列最大差 ≤ 5 mV。
- 默认后端改为 `rust`；任何不支持器件直接报错，不回退。
- 输出只含接受步；时间单调、无重复点。

## P4 KLU 求解器与 PCB 互连（W15–W20）

| 周 | 任务 | 验证 |
| --- | --- | --- |
| W15 | `linalg/klu`：`btf/maxtrans.rs`、`btf/strongcomp.rs`、`amd.rs`、`analyze.rs` | 随机矩阵上 BTF 块结构正确；AMD 填充量与参考 ngspice KLU 同量级 |
| W16 | `klu/kernel.rs`（Gilbert-Peierls、DFS 可达集、部分选主 + 对角优先容差、对称剪枝）、`factor.rs`、`refactor.rs`、`scale.rs`、`solve.rs`、`diag.rs`（rcond、增长因子）；复数实例化 | 与 Markowitz、dense 三方一致；refactor 在结构不变时被复用 |
| W17 | 引擎 `--solver markowitz\|klu`，默认 KLU；`newton.rs` 框架；性能基线：1e4 节点 RLC 梯形网络，对比两种求解器及参考 ngspice（Sparse / KLU 模式） | criterion 基准入库 |
| W18 | W 元件常系数 RLGC：单线有损（解析/特征线 + 卷积） | 对照 ngspice LTRA 示例（`examples/TransmissionLines/ltra*`） |
| W19 | W 元件多导体耦合：模态分解，差分对、近端/远端串扰 | 对照 ngspice CPL/TXL 示例；奇偶模延迟解析解 |
| W20 | 匹配/开路/短路反射、TDR 用例；`cases/tline/` 补齐 | 反射系数解析解 |

> [!NOTE]
> ngspice 的 `LTRA/TXL/CPL` 只支持常系数 RLGC，本阶段用它们做数值对照；频变 RLGC 放到 P5a 依赖 `sisim-fit` 完成。

## P5a Touchstone 与宏模型（W21–W26）

| 周 | 任务 | 验证 |
| --- | --- | --- |
| W21 | `sisim-touchstone`：1.x/2.0/2.1 全语法、`network.rs`、`convert.rs`、`write.rs` | 往返测试、规范示例、fuzz |
| W22 | `linalg/dense`：Householder QR 最小二乘、Hessenberg 约化 + 隐式双位移 QR 特征值（实/复） | 与解析特征值、随机正交相似变换对照；病态矩阵残差检查 |
| W23 | `sisim-fit`：`prep.rs`（DC 外推、延迟提取）+ `vector_fit.rs` | 已知有理函数拟合误差 < 1e-6 |
| W24 | `causality.rs` + `passivity.rs`（Hamiltonian 检测与扰动修正）+ `report.rs` | 人为破坏无源性的数据可被检出并修正，修正量写入诊断 |
| W25 | `devices/sparam.rs` 递归卷积戳记；`elab/elements/sparam.rs` 两种 S 卡写法 | 由解析 RLC 生成 .s2p，时域响应与原 RLC 比较 |
| W26 | 非互易二端口（S21≠S12 不得对调）、四端口差分极性与串扰；W 元件频变 RLGC（趋肤 + 介损） | 频域复数矩阵逐频点比对；长时仿真无发散 |

## P5b IBIS 与联合仿真 → M3（W27–W32）

| 周 | 任务 | 验证 |
| --- | --- | --- |
| W27 | `sisim-ibis` 词法与解析（[Component] [Pin] [Package] [Model Selector] [Model]） | 规范示例解析、fuzz |
| W28 | I/V、V/T 表解析，`validate.rs`、`corner.rs`、`select.rs` | 缺表、非单调、方向错误均报错定位 |
| W29 | `newton.rs` 完善：限幅、阻尼、gmin/源步进联动；静态 I/V 缓冲器 | 单体 I/V 扫描还原表格 |
| W30 | 动态缓冲器：由上升/下降波形 + 夹具求 Ku(t)/Kd(t)；C_comp；封装 RLC | 标准 50 Ω 夹具 V/T 还原 |
| W31 | 输入/输出/I/O/三态/开漏模式；B 卡端子校验；接收端阈值判决 | 各模式单体用例 |
| W32 | `cases/link/`：LFSR/PAT × 三类通道 × IBIS ≥ 6 组；封装 + Touchstone 走线 + .sp 连接器级联 | 差分探针 V(p,n)=V(p)−V(n) 逐点成立；各通道与自身参考解比较 |

**M3 退出条件**　需求第 1.2 节“联合验收”5 项全部通过。

## P6 高速链路扩展（W33–W38）

- [ ] 长码型：百万比特 PRBS 的分块输出（`sisim-wave/chunked.rs`），内存占用与码长无关。
- [ ] `.ALTER`、`.DATA`、参数扫描 → 多 SimJob；Rayon 并行执行。
- [ ] `.MEASURE` 首批（TRIG/TARG、FIND/WHEN、MAX/MIN/AVG）。
- [ ] 抖动注入、均衡（CTLE/FFE 行为级）；IBIS-AMI 接口评估。
- [ ] 性能：KLU 符号分析复用、BTF 块级并行、递归卷积向量化、步长策略调优。
- 验证：分块与整段输出逐点一致；扫描点之间结果隔离。

## P7/P8 通用兼容与全语法收尾 → M4（持续）

- 按 `compat/` 清单逐项推进：每项四列状态（parse / elab / exec / verified），每项至少一正一反用例。
- 非线性器件：二极管 → MOS（BSIM3/4，或经 OSDI 接入 Verilog-A），满足晶体管级驱动场景。
- 剩余语法：条件网表、.MODEL SP / FQMODEL、完整 .MEASURE、更多 .OPTION。
- 每次发布生成兼容报告（由 `spice-si check` + 清单自动产出）。

## 1. 工作规范

**每个 PR 的完成定义**
1. 新功能有单元测试；涉及网表语法的有 `cases/` 正例与反例。
2. 更新 `compat/` 对应条目状态。
3. `cargo fmt`、`clippy -D warnings`、全部测试通过；性能敏感改动附基准对比。
4. 参考了 ngspice 源码的文件，在文件头注明参考来源并更新 `THIRD-PARTY-NOTICES.md`。移植自 ngspice（Modified BSD）或 Sparse 1.3 的文件按架构文档第 10 节的模板同时写 Apache-2.0 与原版权声明；KLU 相关文件只引用论文与算法，不复制 LGPL 源码。

**分支与提交**　`main` 保持可用；功能分支 `feat/<crate>-<topic>`；提交信息用 Conventional Commits。

## 2. 风险登记

| 风险 | 影响 | 应对 |
| --- | --- | --- |
| 缺少 HSPICE 授权，无法产出黄金数据 | 语法语义只能依据手册推断 | 优先解析解与频时互验；条目标记“待验证”，不宣称兼容 |
| LFSR/PAT 位序与手册描述有歧义 | 激励错位 | 位序做成可测试的独立模块，拿到 HSPICE 输出后一次性校准 |
| Vector Fitting 对高端口、宽频数据不稳定 | P5a 延期 | 先支持 ≤ 8 端口；预留按列拟合与分段拟合 |
| 无源性修正改变数据 | 精度争议 | 修正量与误差强制写入诊断，提供“不修正即报错”选项 |
| IBIS 动态模型（Ku/Kd 求解）病态 | M3 延期 | 先实现 [Ramp] 简化模型保底，再上双波形求解 |
| 自研稀疏 LU 数值稳定性不足（零对角、病态 MNA） | 不收敛或结果错误 | 三方交叉验证（Markowitz / KLU / dense）；保留 ngspice 的阈值选主与对角优先策略；rcond 与增长因子超限时报诊断 |
| 自研 KLU 性能不及 C 版本 | 大电路慢 | 以参考 ngspice KLU 为性能基线；优先优化 DFS 与 refactor 路径；Markowitz 作为后备求解器 |
| KLU LGPL 许可污染 | 发布受限 | 已定依论文独立实现；文件头注明依据论文，代码评审核查不逐行翻译 ngspice KLU |
| 语法面过大导致前端反复重构 | 返工 | 语句级 AST 保留原文；未知语句不丢弃；兼容清单驱动增量 |

## 3. 前两周的具体动作

| 天 | 动作 |
| --- | --- |
| D1 | workspace、toolchain、lints、15 个 crate 空壳（许可文件已就位），确认 `cargo build` |
| D2 | CI（fmt/clippy/test/deny），分层依赖检查脚本 |
| D3–D4 | `xtask ngspice-build`：外部构建 references/ngspice-47，记录版本与校验值 |
| D5 | 手写 `cases/stimulus/` 四份基准网表与 `case.toml` schema |
| D6–D7 | `sisim-testkit` 用例发现与 `cargo xtask regress` 空跑 |
| D8 | `compat/hspice-B-2008.09.toml` 首批条目与校验测试 |
| D9–D10 | `sisim-source` 全部实现与测试，进入 P1 |
