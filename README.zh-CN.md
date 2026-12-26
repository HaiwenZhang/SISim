# SISim

[English](README.md) | 简体中文

SISim 是用 Rust 编写的信号完整性（SI）SPICE 仿真器。命令行工具 `spice-si` 可读取 HSPICE 风格的网表，仿真电路和互连链路，并将电压波形保存为二进制 RAW 或 CSV 文件。

原生引擎支持 HSPICE B-2008.09 的部分语法和 SI 扩展。[兼容性矩阵](compat/hspice-B-2008.09.toml) 分别列出了各项功能在语法解析、网表展开、仿真执行和验证阶段的支持情况。

## 运行第一次仿真

准备好稳定版 Rust 和 Cargo，在仓库根目录执行以下命令。默认的 Rust 后端无需安装 ngspice。

```sh
cargo build --release --locked -p sisim-cli
./target/release/spice-si check cases/basic/rc_step.sp
./target/release/spice-si run cases/basic/rc_step.sp --format csv --out out/rc
```

`check` 解析并展开网表，检查器件、节点和探针，随后退出，不执行仿真。[RC 示例](cases/basic/rc_step.sp) 用 1 V 脉冲驱动由 50 Ω 电阻和 10 pF 电容组成的电路，时间常数为 500 ps。

打开 `out/rc/rc_step.csv`，三列依次为 `time,v(in),v(out)`，时间单位为秒，电压单位为伏。输入电压从 0.5 ns 开始上升，到 4 ns 时输出电压应达到约 0.999 V。

## 仿真 IBIS 链路

[链路示例](cases/link/pat_ts_ibis.sp) 使用仓库自带的模型文件，将循环码型 `00110101` 从 IBIS 发送端经双端口 Touchstone 信道送到 IBIS 接收端。

```sh
./target/release/spice-si run cases/link/pat_ts_ibis.sp --out out/link
```

生成的 `out/link/pat_ts_ibis.raw` 包含发送端电压 `v(tx_pad)` 和接收端电压 `v(rx_pad)`。在命令末尾加上 `--format csv`，即可用电子表格查看两路电压。其他示例包括 [PRBS 激励](cases/stimulus/prbs7_a.sp)、[TDR 反射](cases/tline/tdr_reflections.sp) 和[差分链路](cases/link/diff_link_identity.sp)。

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
| `run --backend ngspice` | 调用外部 ngspice，可用 `--ngspice-bin PATH` 指定可执行文件路径。 |
| `compare REF.raw ACTUAL.raw --tol 0.005` | 在相同时间点比较两份 RAW 波形，默认电压绝对误差容限为 5 mV。 |

## 开发与测试

```sh
cargo test --workspace
cargo xtask check-policy
cargo xtask regress
```

每个回归用例都用 `.case.toml` 文件描述对应网表的检查项。运行 `cargo xtask regress --filter rc_step` 可单独执行 [RC 回归用例](cases/basic/rc_step.case.toml)。格式和静态检查命令见 [CI 工作流](.github/workflows/ci.yml)。

## 许可证

SISim 采用 [Apache-2.0](LICENSE) 许可证。版权归属和第三方许可条款见 [NOTICE](NOTICE) 和[第三方声明](THIRD-PARTY-NOTICES.md)。
