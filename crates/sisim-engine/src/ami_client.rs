// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! 100% safe Rust IPC client for the isolated `sisim-ami-worker` FFI child process.

use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

const CMD_LOAD: u8 = 1;
const CMD_INIT: u8 = 2;
const CMD_GETWAVE: u8 = 3;
const CMD_CLOSE: u8 = 4;
const CMD_SHUTDOWN: u8 = 5;

const RESP_OK: u8 = 0;

#[derive(Debug, Clone)]
pub struct AmiInitResult {
    pub status: i64,
    pub params_out: String,
    pub msg: String,
    pub impulse_matrix: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct AmiGetWaveResult {
    pub status: i64,
    pub params_out: String,
    pub wave: Vec<f64>,
    pub clock_times: Vec<f64>,
}

pub struct AmiWorkerClient {
    child: Child,
    writer: BufWriter<ChildStdin>,
    reader: BufReader<ChildStdout>,
    pub has_getwave: bool,
}

impl AmiWorkerClient {
    /// Locate the `sisim-ami-worker` executable adjacent to the current binary or in `PATH`.
    pub fn locate_worker_bin() -> PathBuf {
        if let Ok(explicit) = std::env::var("SISIM_AMI_WORKER") {
            let p = PathBuf::from(explicit);
            if p.exists() {
                return p;
            }
        }
        let bin_name = if cfg!(windows) {
            "sisim-ami-worker.exe"
        } else {
            "sisim-ami-worker"
        };
        if let Ok(exe) = std::env::current_exe() {
            for anc in exe.ancestors().skip(1).take(6) {
                let cand = anc.join(bin_name);
                if cand.is_file() {
                    return cand;
                }
            }
        }
        for profile in ["release", "debug"] {
            let cand = Path::new("target").join(profile).join(bin_name);
            if cand.is_file() {
                return cand;
            }
        }
        // Fallback: check workspace target directories relative to manifest or cwd
        for rel in ["target/release", "target/debug"] {
            let cand = Path::new(rel).join(bin_name);
            if cand.exists() {
                return cand;
            }
        }
        PathBuf::from(bin_name)
    }

    /// Resolve a platform-compatible shared library path on Linux (auto-mapping `*_win64.dll`
    /// to sibling `*_glnxa64.so` / `*.so` when present).
    pub fn resolve_shared_lib(path: &Path) -> PathBuf {
        if path.exists() && path.extension().and_then(|e| e.to_str()) != Some("dll") {
            return path.to_path_buf();
        }
        if cfg!(unix)
            && let Some(fname) = path.file_name().and_then(|n| n.to_str())
            && let Some(dir) = path.parent()
        {
            let stem = fname
                .trim_end_matches(".dll")
                .trim_end_matches(".DLL")
                .trim_end_matches("_win64")
                .trim_end_matches("_x64");
            for cand_name in [
                format!("{stem}_glnxa64.so"),
                format!("{stem}_linux64.so"),
                format!("{stem}_x64.so"),
                format!("{stem}.so"),
            ] {
                let cand = dir.join(cand_name);
                if cand.exists() {
                    return cand;
                }
            }
        }
        path.to_path_buf()
    }

    /// Spawn a new isolated worker process and load the specified IBIS-AMI `.so` library.
    pub fn spawn_and_load(so_path: &Path) -> Result<Self, String> {
        let resolved = Self::resolve_shared_lib(so_path);
        let worker_bin = Self::locate_worker_bin();
        let mut child = Command::new(&worker_bin)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|e| {
                format!(
                    "failed to spawn AMI worker '{}': {e} (build workspace with `cargo build --workspace --release`)",
                    worker_bin.display()
                )
            })?;

        let stdin = child
            .stdin
            .take()
            .ok_or_else(|| "failed to open AMI worker stdin".to_string())?;
        let stdout = child
            .stdout
            .take()
            .ok_or_else(|| "failed to open AMI worker stdout".to_string())?;

        let mut client = Self {
            child,
            writer: BufWriter::new(stdin),
            reader: BufReader::new(stdout),
            has_getwave: false,
        };
        client.load(&resolved)?;
        Ok(client)
    }

    fn load(&mut self, so_path: &Path) -> Result<(), String> {
        let s = so_path.to_string_lossy();
        write_u8(&mut self.writer, CMD_LOAD).map_err(|e| e.to_string())?;
        write_string(&mut self.writer, &s).map_err(|e| e.to_string())?;
        self.writer.flush().map_err(|e| e.to_string())?;

        let code =
            read_u8(&mut self.reader).map_err(|e| format!("AMI worker crashed on Load: {e}"))?;
        if code != RESP_OK {
            let msg = read_string(&mut self.reader).unwrap_or_default();
            return Err(msg);
        }
        self.has_getwave = read_u8(&mut self.reader).map_err(|e| e.to_string())? != 0;
        Ok(())
    }

    pub fn ami_init(
        &mut self,
        impulse_matrix: &[f64],
        row_size: usize,
        aggressors: usize,
        sample_interval: f64,
        bit_time: f64,
        params_in: &str,
    ) -> Result<AmiInitResult, String> {
        write_u8(&mut self.writer, CMD_INIT).map_err(|e| e.to_string())?;
        write_u32(&mut self.writer, row_size as u32).map_err(|e| e.to_string())?;
        write_u32(&mut self.writer, aggressors as u32).map_err(|e| e.to_string())?;
        write_f64(&mut self.writer, sample_interval).map_err(|e| e.to_string())?;
        write_f64(&mut self.writer, bit_time).map_err(|e| e.to_string())?;
        write_string(&mut self.writer, params_in).map_err(|e| e.to_string())?;
        write_f64_slice(&mut self.writer, impulse_matrix).map_err(|e| e.to_string())?;
        self.writer.flush().map_err(|e| e.to_string())?;

        let code =
            read_u8(&mut self.reader).map_err(|e| format!("AMI worker failed in AMI_Init: {e}"))?;
        if code != RESP_OK {
            let msg = read_string(&mut self.reader).unwrap_or_default();
            return Err(msg);
        }
        let status = read_i64(&mut self.reader).map_err(|e| e.to_string())?;
        let params_out = read_string(&mut self.reader).map_err(|e| e.to_string())?;
        let msg = read_string(&mut self.reader).map_err(|e| e.to_string())?;
        let out_imp = read_f64_vec(&mut self.reader).map_err(|e| e.to_string())?;
        Ok(AmiInitResult {
            status,
            params_out,
            msg,
            impulse_matrix: out_imp,
        })
    }

    pub fn ami_getwave(
        &mut self,
        wave: &[f64],
        want_clocks: bool,
    ) -> Result<AmiGetWaveResult, String> {
        write_u8(&mut self.writer, CMD_GETWAVE).map_err(|e| e.to_string())?;
        write_u8(&mut self.writer, u8::from(want_clocks)).map_err(|e| e.to_string())?;
        write_f64_slice(&mut self.writer, wave).map_err(|e| e.to_string())?;
        self.writer.flush().map_err(|e| e.to_string())?;

        let code = read_u8(&mut self.reader)
            .map_err(|e| format!("AMI worker failed in AMI_GetWave: {e}"))?;
        if code != RESP_OK {
            let msg = read_string(&mut self.reader).unwrap_or_default();
            return Err(msg);
        }
        let status = read_i64(&mut self.reader).map_err(|e| e.to_string())?;
        let params_out = read_string(&mut self.reader).map_err(|e| e.to_string())?;
        let out_wave = read_f64_vec(&mut self.reader).map_err(|e| e.to_string())?;
        let clock_times = read_f64_vec(&mut self.reader).map_err(|e| e.to_string())?;
        Ok(AmiGetWaveResult {
            status,
            params_out,
            wave: out_wave,
            clock_times,
        })
    }

    pub fn ami_close(&mut self) -> Result<i64, String> {
        write_u8(&mut self.writer, CMD_CLOSE).map_err(|e| e.to_string())?;
        self.writer.flush().map_err(|e| e.to_string())?;
        let code = read_u8(&mut self.reader).map_err(|e| e.to_string())?;
        if code != RESP_OK {
            let msg = read_string(&mut self.reader).unwrap_or_default();
            return Err(msg);
        }
        read_i64(&mut self.reader).map_err(|e| e.to_string())
    }
}

impl Drop for AmiWorkerClient {
    fn drop(&mut self) {
        let _ = write_u8(&mut self.writer, CMD_SHUTDOWN);
        let _ = self.writer.flush();
        let _ = self.child.wait();
    }
}

fn read_u8(r: &mut impl Read) -> io::Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

fn read_u32(r: &mut impl Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_i64(r: &mut impl Read) -> io::Result<i64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(i64::from_le_bytes(b))
}

fn read_string(r: &mut impl Read) -> io::Result<String> {
    let len = read_u32(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    Ok(String::from_utf8_lossy(&buf).into_owned())
}

fn read_f64_vec(r: &mut impl Read) -> io::Result<Vec<f64>> {
    let len = read_u32(r)? as usize;
    let mut raw = vec![0u8; len * 8];
    r.read_exact(&mut raw)?;
    let mut out = Vec::with_capacity(len);
    for chunk in raw.as_chunks::<8>().0 {
        out.push(f64::from_le_bytes(*chunk));
    }
    Ok(out)
}

fn write_u8(w: &mut impl Write, v: u8) -> io::Result<()> {
    w.write_all(&[v])
}

fn write_u32(w: &mut impl Write, v: u32) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_f64(w: &mut impl Write, v: f64) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_string(w: &mut impl Write, s: &str) -> io::Result<()> {
    let bytes = s.as_bytes();
    write_u32(w, bytes.len() as u32)?;
    w.write_all(bytes)
}

fn write_f64_slice(w: &mut impl Write, data: &[f64]) -> io::Result<()> {
    write_u32(w, data.len() as u32)?;
    for &v in data {
        w.write_all(&v.to_le_bytes())?;
    }
    Ok(())
}
