# SISim

English | [简体中文](README.zh-CN.md)

SISim is a Rust SPICE simulator for signal integrity analysis. Its `spice-si` command-line tool reads HSPICE-style netlists, simulates circuits and interconnects, and writes voltage waveforms in binary RAW or CSV format.

The native engine supports a subset of HSPICE B-2008.09 and SI extensions. Check the [compatibility matrix](compat/hspice-B-2008.09.toml) for separate parsing, elaboration, execution, and verification status.

## Run your first simulation

Use stable Rust and Cargo. Run the following commands from the repository root. The default Rust backend works without ngspice.

```sh
cargo build --release --locked -p sisim-cli
./target/release/spice-si check cases/basic/rc_step.sp
./target/release/spice-si run cases/basic/rc_step.sp --format csv --out out/rc
```

`check` parses the netlist and resolves devices, nodes, and probes without simulating. The [RC example](cases/basic/rc_step.sp) drives a 50 Ω resistor and a 10 pF capacitor with a 1 V pulse. The time constant is 500 ps.

Open `out/rc/rc_step.csv`. Its columns are `time,v(in),v(out)`, with time in seconds and voltages in volts. The input starts rising at 0.5 ns. By 4 ns, the output should reach approximately 0.999 V.

## Simulate an IBIS link

The [link example](cases/link/pat_ts_ibis.sp) sends a repeating `00110101` pattern through an IBIS transmitter, a two-port Touchstone channel, and an IBIS receiver. It uses the model files included in this repository.

```sh
./target/release/spice-si run cases/link/pat_ts_ibis.sp --out out/link
```

The resulting `out/link/pat_ts_ibis.raw` contains `v(tx_pad)` and `v(rx_pad)`. Add `--format csv` to inspect both voltages in a spreadsheet. For more examples, see [PRBS stimulus](cases/stimulus/prbs7_a.sp), [TDR reflections](cases/tline/tdr_reflections.sp), and [a differential link](cases/link/diff_link_identity.sp).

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
| `run --backend ngspice` | Runs an external ngspice executable. Use `--ngspice-bin PATH` to specify its location. |
| `compare REF.raw ACTUAL.raw --tol 0.005` | Compares RAW waveforms at common timestamps. The default absolute voltage tolerance is 5 mV. |

## Development

```sh
cargo test --workspace
cargo xtask check-policy
cargo xtask regress
```

Regression cases pair a netlist with a `.case.toml` file describing the checks. Use `cargo xtask regress --filter rc_step` to run just the [RC regression](cases/basic/rc_step.case.toml). See the [CI workflow](.github/workflows/ci.yml) for formatting and lint checks.

## License

SISim is licensed under [Apache-2.0](LICENSE). See [NOTICE](NOTICE) and [third-party notices](THIRD-PARTY-NOTICES.md) for attribution and additional license terms.
