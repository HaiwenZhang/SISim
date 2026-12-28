# SISim

[English](README.md) | 简体中文

SISim 是用 Rust 编写的信号完整性（SI）SPICE 仿真器。命令行工具 `spice-si` 可读取 HSPICE 风格的网表，仿真电路和互连链路，并将电压、电流和功率波形保存为二进制 RAW 或 CSV 文件。

原生引擎支持 HSPICE B-2008.09 的部分语法和 SI 扩展。[兼容性矩阵](compat/hspice-B-2008.09.toml) 分别列出了各项功能在语法解析、网表展开、仿真执行和验证阶段的支持情况。

## 运行第一次仿真

准备好稳定版 Rust 和 Cargo，在仓库根目录执行以下命令。所有仿真均使用原生 Rust 引擎。

```sh
cargo build --release --locked -p sisim-cli
./target/release/spice-si check cases/basic/rc_step.sp
./target/release/spice-si run cases/basic/rc_step.sp --format csv --out out/rc
```

`check` 解析并展开网表，检查器件、节点和探针，随后退出，不执行仿真。[RC 示例](cases/basic/rc_step.sp) 用 1 V 脉冲驱动由 50 Ω 电阻和 10 pF 电容组成的电路，时间常数为 500 ps。

打开 `out/rc/rc_step.csv`，三列依次为 `time,v(in),v(out)`，时间单位为秒，电压单位为伏。输入电压从 0.5 ns 开始上升，到 4 ns 时输出电压应达到约 0.999 V。

## 直流工作点和扫描

用 `.OP` 求静态工作点。没有指定输出且未设置 `.OPTION PROBE` 时，原生引擎默认保存全部非地节点电压。用 `.DC` 改变一个独立电压源或电流源，逐点求解工作点。

```sh
./target/release/spice-si run cases/basic/dc_voltage_sweep.sp --format csv --out out/dc
./target/release/spice-si run cases/basic/dc_current_sweep.sp --format csv --out out/dc
```

[分压器](cases/basic/dc_voltage_sweep.sp) 用 `.DC Vsrc -1 1 0.1` 扫描 21 个电压点，输出电压是输入的一半。[电流源示例](cases/basic/dc_current_sweep.sp) 用 `START`、`STOP` 和参数化的负 `STEP` 从 1 mA 扫到 −1 mA。CSV 第一列是扫描源的值，单位为 V 或 A。`.PRINT DC` 生成表格文件 `.print`，`.MEAS DC` 生成 `.ms0`。

原生引擎支持对单个独立源、顶层参数或 R/L/C 元件值做固定步长的直流扫描，步长必须指向终点。扫描只包含步长能到达的点。用 .TEMP 指定多组温度。普通电路可用 `I(R1)`、`I(C1)`、`I(I1)`、`I(F1)`、`I(G1)` 等探针，电流正方向为元件第一个输出端到第二个输出端。交流分析可用 `IM(C1)` 和 `IP(C1)` 查看幅值和相位。

## 基础器件、功率和温度

以下网表可用原生引擎直接运行。以整流器为例，打开 `out/basic/diode_rectifier.csv` 可对比输入正弦波和输出正半波。

```sh
./target/release/spice-si run cases/basic/diode_rectifier.sp --format csv --out out/basic
```

| 示例 | 支持的基础模型 |
| --- | --- |
| [半波整流器](cases/basic/diode_rectifier.sp) | `D` 指数二极管，支持 `IS N RS AREA` |
| [迟滞开关](cases/basic/switch_hysteresis.sp) | SPICE `S` 元件配合 `.MODEL ... SW`，支持 `RON ROFF VT VH` 和初态 `ON/OFF` |
| [CMOS 反相器](cases/basic/cmos_inverter.sp) | `NMOS/PMOS LEVEL=1`，支持 `W L VTO KP LAMBDA GAMMA PHI` |
| [共射放大器](cases/basic/bjt_amplifier.sp) | `NPN/PNP`，支持 `IS BF BR NF NR VAF AREA` |
| [电阻温漂](cases/basic/resistor_temperature.sp) | `.TEMP 25 50 75` 分别运行三个温度点，`.OPTION TNOM` 默认 25 °C |

- 开关控制电压超过 `VT+VH` 时导通，低于 `VT-VH` 时断开，中间保持状态。瞬态求解检测到跨阈值后，会插值估算切换时刻并缩短步长重算。短脉冲仍需足够小的步长。
- 电阻温度修正因子为 `1 + TC1*ΔT + TC2*ΔT²`，其中 `ΔT = TEMP + DTEMP - TNOM`。也可用 `TC` 表示 `TC1`。
- `.PROBE V(*) I(R*) P(V*)` 和 `.PRINT` 支持用星号匹配展开后的节点及基础器件名称，例如 `V(x1.*)`。电压通配符跳过地节点。`I(M1)`、`I(Q1)` 分别为漏极和集电极电流。
- `P(R1)`、`P(V1)` 的单位为瓦，吸收为正，供电为负。`.MEAS TRAN loss AVG P(R1)` 计算平均损耗。交流功率采用峰值相量，计算周期平均有功功率。

原生引擎在工作点线性化，用同一组端口电荷计算交流和瞬态电流。二极管支持 `BV IBV CJO TT`，MOS 支持体二极管和 `CGSO CGDO RS RD`，BJT 支持 `CJE CJC TF RB RC RE`。基础模型采用恒定结电容，扩散电荷按正向电流与渡越时间的乘积估算。热电压随温度变化，饱和电流参数保持固定。R/L/C 可用 `TC1 TC2 DTEMP SCALE`、串联电阻 `ESR`、并联电阻 `RLEAK` 和并联电容 `CP`。附加支路在工作点报告中单列。

## 组合分析与行为建模

```sh
./target/release/spice-si run cases/general/multi.sp --format csv --out out/general
./target/release/spice-si run cases/general/behavior.sp --format csv --out out/general
```

- [分压器](cases/general/multi.sp) 在一份网表中执行 .OP、.DC、两组 .AC 和两组 .TRAN。用 `SWEEP rval LIN 2 1k 2k` 或 `SWEEP DATA=loads` 改变参数，内联 .DATA 表的每一行生成独立任务。工作点文件 .op 列出节点电压、电流和功率收支。.TF 生成 .tf 文件，本例增益为 0.5，输入电阻为 2 kΩ，输出电阻为 500 Ω。
- [行为源](cases/general/behavior.sp) 演示 .IF、.ELSEIF、.ELSE、.ENDIF 支持的顶层参数条件选择，以及 E/G VALUE、B 源、TABLE、POLY 和 PAR 表达式。用 `B1 out 0 I='v(in)*1m'` 生成电流。交流 PAR 中的一般非线性公式使用信号幅值。.FOUR 对最后一个完整周期的分段线性波形积分，将直流分量、前九次谐波和总谐波失真写入 .four。本例混合信号的失真约为 10%。
- [外部激励](cases/general/stimulus.sp) 读取两列 CSV 或空白分隔的时间和值。PWL 可用 `TD` 延时、`R` 指定重复起点、`PER` 指定周期。PULSE 和阻尼 SIN 可用末尾的周期数限制持续时间。`SIMSTART` 指定仿真起点，`START` 指定保存起点，多个步长和截止时刻对可限制各段步长。用 .NODESET 提供迭代初值，用 .IC 指定初始电压。`UIC` 跳过初始工作点，电容和电感的 `IC=` 分别指定电压和电流。
- [电流控制开关](cases/general/switch.sp) 用 W 和 CSW 模型的 `IT IH` 定义阈值与迟滞。SW 和 CSW 都可设置正的 `SMOOTH` 控制双曲正切过渡宽度。[运放宏模型](cases/general/opamp.inc) 提供开环增益、增益带宽积、输入输出阻抗和对称限幅，可参考[同相放大器](cases/general/opamp.sp)。

## 仿真 IBIS 链路

[链路示例](cases/link/pat_ts_ibis.sp) 使用仓库自带的模型文件，将循环码型 `00110101` 从 IBIS 发送端经双端口 Touchstone 信道送到 IBIS 接收端。

```sh
./target/release/spice-si run cases/link/pat_ts_ibis.sp --out out/link
```

生成的 `out/link/pat_ts_ibis.raw` 包含发送端电压 `v(tx_pad)` 和接收端电压 `v(rx_pad)`。在命令末尾加上 `--format csv`，即可用电子表格查看两路电压。其他示例包括 [PRBS 激励](cases/stimulus/prbs7_a.sp)、[TDR 反射](cases/tline/tdr_reflections.sp) 和[差分链路](cases/link/diff_link_identity.sp)。

## 测量时钟抖动和边沿斜率

运行[时钟网表](cases/stimulus/clock_jitter.sp)，查看 `out/clock/clock_jitter.mt0`。

```sh
./target/release/spice-si run cases/stimulus/clock_jitter.sp --out out/clock
```

上升沿之间依次相隔 4、5、4 ns。`PPJITTER TYPE=period` 得到 1 ns 的周期峰峰抖动。`TYPE=edge` 默认用平均周期对齐参考时钟，得到约 667 ps 的峰峰时间误差，也可以用 `REF_FREQ` 指定参考频率。若边沿恰好位于两个参考时刻的中点，SISim 选取偶数序号的时刻，结果可能与 HSPICE 不同。

`DERIV` 可在 `AT` 指定的位置或 `WHEN` 过阈点测量探针斜率。SISim 使用相邻采样点的直线斜率，在内部采样点取左侧区间。`FROM` 和 `TO` 限定窗口，`REVERSE` 从窗口末端向前计数，保持边沿方向。

## 检查和转换 S 参数

`sparam-quality` 报告无源性、互易性和因果性指标。`sparam-to-spice` 根据同一组数据拟合 SPICE 子电路。完成首次仿真后，执行以下命令即可生成 `out/channel.sp`，其中的子电路名为 `s_equivalent`。

```sh
./target/release/spice-si sparam-quality cases/touchstone/rlc_pi_50ohm.s2p
./target/release/spice-si sparam-to-spice cases/touchstone/rlc_pi_50ohm.s2p --out out/channel.sp
```

## 命令行速查

运行 `./target/release/spice-si --help` 查看全部命令，也可在子命令后加上 `--help` 查看参数。

| 选项或命令 | 用法 |
| --- | --- |
| `run --out DIR --format raw\|csv` | 默认在 `out/` 下生成二进制 RAW 文件。 |
| `run --solver klu\|markowitz\|dense` | 选择原生引擎的线性求解器，默认为 KLU。 |
| `run --mt N` | 设为 `1` 时使用单线程。默认值 `0` 表示自动选择，最多 16 个线程。 |
| `compare REF.raw ACTUAL.raw --tol 0.005` | 在相同时间点比较两份 RAW 波形，默认电压绝对误差容限为 5 mV。 |

## 开发与测试

```sh
cargo build -p sisim-ami-worker
cargo test --workspace
cargo xtask check-policy
cargo xtask regress
```

每个回归用例都用 `.case.toml` 文件描述对应网表的检查项。[RC 回归用例](cases/basic/rc_step.case.toml) 会对比 KLU 和 Markowitz 两种求解器的波形，并检查读回 RAW 文件后探针列、时间戳和采样值是否保持一致。运行 `cargo xtask regress --filter rc_step` 可单独执行该用例。格式和静态检查命令见 [CI 工作流](.github/workflows/ci.yml)。

## 许可证

SISim 采用 [Apache-2.0](LICENSE) 许可证。版权归属和第三方许可条款见 [NOTICE](NOTICE) 和[第三方声明](THIRD-PARTY-NOTICES.md)。
