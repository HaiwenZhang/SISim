# SISim

English | [简体中文](README.zh-CN.md)

SISim is a Rust SPICE simulator for signal integrity analysis. Its `spice-si` command-line tool reads HSPICE-style netlists, simulates circuits and interconnects, and writes voltage, current and power waveforms in binary RAW or CSV format.

The native engine supports a subset of HSPICE B-2008.09 and SI extensions. Check the [compatibility matrix](compat/hspice-B-2008.09.toml) for separate parsing, elaboration, execution, and verification status.

## Run your first simulation

Use stable Rust and Cargo. Run the following commands from the repository root. All simulations use the native Rust engine.

```sh
cargo build --release --locked -p sisim-cli
./target/release/spice-si check cases/basic/rc_step.sp
./target/release/spice-si run cases/basic/rc_step.sp --format csv --out out/rc
```

`check` parses the netlist and resolves devices, nodes, and probes without simulating. The [RC example](cases/basic/rc_step.sp) drives a 50 Ω resistor and a 10 pF capacitor with a 1 V pulse. The time constant is 500 ps.

Open `out/rc/rc_step.csv`. Its columns are `time,v(in),v(out)`, with time in seconds and voltages in volts. The input starts rising at 0.5 ns. By 4 ns, the output should reach approximately 0.999 V.

## Find the operating point and sweep a source

Use `.OP` for a single operating point. Without explicit outputs or `.OPTION PROBE`, the native engine records all non-ground node voltages. Use `.DC` to solve for a range of independent voltage or current source values.

```sh
./target/release/spice-si run cases/basic/dc_voltage_sweep.sp --format csv --out out/dc
./target/release/spice-si run cases/basic/dc_current_sweep.sp --format csv --out out/dc
```

The [divider](cases/basic/dc_voltage_sweep.sp) uses `.DC Vsrc -1 1 0.1` for 21 points with a gain of 0.5. The [current sweep](cases/basic/dc_current_sweep.sp) uses `START`, `STOP`, and a parameterized negative `STEP` to sweep from 1 mA to −1 mA. The first CSV column is the source value in volts or amperes. `.PRINT DC` writes a `.print` table and `.MEAS DC` writes a `.ms0` file.

The native backend supports a fixed-step .DC sweep of one independent source, top-level parameter or R/L/C value. Steps must progress toward the stop value. Only reachable points are included. Use .TEMP for a list of temperatures. Current probes such as `I(R1)`, `I(C1)`, `I(I1)`, `I(F1)`, and `I(G1)` are positive from the first output terminal to the second. Use `IM(C1)` and `IP(C1)` for AC magnitude and phase.

## Basic devices, power and temperature

Run the rectifier on the native backend and compare the input sine wave with the positive half cycles in `out/basic/diode_rectifier.csv`.

```sh
./target/release/spice-si run cases/basic/diode_rectifier.sp --format csv --out out/basic
```

| Example | Supported model |
| --- | --- |
| [Half-wave rectifier](cases/basic/diode_rectifier.sp) | Exponential diode `D` with `IS N RS AREA` |
| [Hysteretic switch](cases/basic/switch_hysteresis.sp) | SPICE `S` with `.MODEL ... SW`, `RON ROFF VT VH` and initial `ON/OFF` |
| [CMOS inverter](cases/basic/cmos_inverter.sp) | `NMOS/PMOS LEVEL=1` with `W L VTO KP LAMBDA GAMMA PHI` |
| [Common-emitter amplifier](cases/basic/bjt_amplifier.sp) | `NPN/PNP` with `IS BF BR NF NR VAF AREA` |
| [Resistor temperature sweep](cases/basic/resistor_temperature.sp) | `.TEMP 25 50 75` creates three runs. `.OPTION TNOM` defaults to 25 °C. |

- Switches turn on above `VT+VH`, turn off below `VT-VH` and hold their state in between. The transient solver interpolates threshold crossings and retries with a shorter step. Use small enough steps to capture short pulses.
- Resistance scales by `1 + TC1*ΔT + TC2*ΔT²` where `ΔT = TEMP + DTEMP - TNOM`. `TC` aliases `TC1`.
- Use `.PROBE V(*) I(R*) P(V*)` or the same selectors in `.PRINT`. Patterns match flattened node and basic device names, including `V(x1.*)`. Voltage patterns omit ground. `I(M1)` and `I(Q1)` report drain and collector currents.
- Power in watts is positive for absorption and negative for delivery. Use `.MEAS TRAN loss AVG P(R1)` for average resistor dissipation. AC power uses peak phasors and reports cycle-average real power.

The native backend linearizes at the bias point and uses terminal charge for AC and transient currents. Diodes support `BV IBV CJO TT`, MOS devices include body diodes and `CGSO CGDO RS RD`, and BJTs support `CJE CJC TF RB RC RE`. These basic models use constant junction capacitances and approximate diffusion charge as forward current times transit time. Thermal voltages track temperature with fixed saturation currents. R/L/C devices accept `TC1 TC2 DTEMP SCALE`, series resistance `ESR`, parallel resistance `RLEAK` and parallel capacitance `CP`. The operating point report lists added branches separately.

## Combine analyses and model behavior

```sh
./target/release/spice-si run cases/general/multi.sp --format csv --out out/general
./target/release/spice-si run cases/general/behavior.sp --format csv --out out/general
```

- The [divider](cases/general/multi.sp) runs .OP, .DC, two .AC jobs and two .TRAN jobs. Choose `SWEEP rval LIN 2 1k 2k` or `SWEEP DATA=loads` to vary a parameter. Each inline .DATA row creates a separate job. The .op report lists node voltages, currents and power balance. The .tf file gives a gain of 0.5, an input resistance of 2 kΩ and an output resistance of 500 Ω.
- The [behavioral example](cases/general/behavior.sp) uses top-level parameter conditions, E/G VALUE, B sources, TABLE, POLY and PAR expressions. Use `B1 out 0 I='v(in)*1m'` for a current source. General nonlinear AC PAR formulas operate on signal magnitudes. .FOUR integrates the piecewise linear waveform over its last full period and writes DC, harmonics 1 through 9 and THD to .four. The mixed signal has about 10% THD.
- The [stimulus deck](cases/general/stimulus.sp) reads two time/value columns separated by commas or whitespace. PWL accepts delay `TD`, repeat start `R` and period `PER`. PULSE and damped SIN accept a final cycle count. `SIMSTART` starts the simulation and `START` starts recording. Consecutive step/stop pairs set segment step limits. Use .NODESET for a solver guess and .IC for initial voltages. `UIC` skips the bias solve and uses capacitor voltage and inductor current from `IC=`.
- The [current switch](cases/general/switch.sp) uses W with a CSW model and `IT IH` for threshold and hysteresis. A positive `SMOOTH` sets the tanh transition width for SW or CSW. The [op amp macro](cases/general/opamp.inc) provides open-loop gain, gain-bandwidth product, input and output resistances and symmetric limiting. See the [non-inverting amplifier](cases/general/opamp.sp).

## Simulate an IBIS link

The [link example](cases/link/pat_ts_ibis.sp) sends a repeating `00110101` pattern through an IBIS transmitter, a two-port Touchstone channel, and an IBIS receiver. It uses the model files included in this repository.

```sh
./target/release/spice-si run cases/link/pat_ts_ibis.sp --out out/link
```

The resulting `out/link/pat_ts_ibis.raw` contains `v(tx_pad)` and `v(rx_pad)`. Add `--format csv` to inspect both voltages in a spreadsheet. For more examples, see [PRBS stimulus](cases/stimulus/prbs7_a.sp), [TDR reflections](cases/tline/tdr_reflections.sp), and [a differential link](cases/link/diff_link_identity.sp).

## Measure clock jitter and slew

Run the [clock example](cases/stimulus/clock_jitter.sp) and inspect `out/clock/clock_jitter.mt0`.

```sh
./target/release/spice-si run cases/stimulus/clock_jitter.sp --out out/clock
```

The rising edges are 4, 5, and 4 ns apart. `PPJITTER TYPE=period` reports 1 ns peak to peak. `TYPE=edge` uses the mean period by default and reports about 667 ps of peak-to-peak timing error. Set `REF_FREQ` to specify the reference clock. Half-period ties go to the even reference cycle, which can differ from HSPICE.

`DERIV` measures the local probe slope at an `AT` coordinate or a `WHEN` crossing. It uses the linear segment between samples, taking the incoming segment at interior knots. Use `FROM` and `TO` to restrict the window and `REVERSE` to count crossings from the end while preserving edge polarity.

## Inspect and convert S-parameters

`sparam-quality` reports passivity, reciprocity, and causality metrics. `sparam-to-spice` fits a SPICE subcircuit to the same data. After the quick start, run the following commands to create `out/channel.sp` with the subcircuit name `s_equivalent`.

```sh
./target/release/spice-si sparam-quality cases/touchstone/rlc_pi_50ohm.s2p
./target/release/spice-si sparam-to-spice cases/touchstone/rlc_pi_50ohm.s2p --out out/channel.sp
```

## CLI reference

Run `./target/release/spice-si --help` for all commands or append `--help` to a subcommand.

| Option or command | Behavior |
| --- | --- |
| `run --out DIR --format raw\|csv` | Defaults to binary RAW files in `out/`. |
| `run --solver klu\|markowitz\|dense` | Selects the native linear solver. KLU is the default. |
| `run --mt N` | Uses one thread for `1`. The default `0` selects up to 16 automatically. |
| `compare REF.raw ACTUAL.raw --tol 0.005` | Compares RAW waveforms at common timestamps. The default absolute voltage tolerance is 5 mV. |

## Development

```sh
cargo build -p sisim-ami-worker
cargo test --workspace
cargo xtask check-policy
cargo xtask regress
```

Regression cases pair a netlist with a `.case.toml` file describing the checks. The [RC regression](cases/basic/rc_step.case.toml) compares the KLU and Markowitz solvers and verifies that the RAW file preserves probe columns, timestamps and values. Run it with `cargo xtask regress --filter rc_step`. See the [CI workflow](.github/workflows/ci.yml) for formatting and lint checks.

## License

SISim is licensed under [Apache-2.0](LICENSE). See [NOTICE](NOTICE) and [third-party notices](THIRD-PARTY-NOTICES.md) for attribution and additional license terms.
