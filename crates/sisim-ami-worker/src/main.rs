// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Isolated IBIS-AMI v7.2 C ABI worker process.
//!
//! Communicates with the safe Rust `sisim-engine` parent process over a binary
//! length-prefixed stdin/stdout RPC channel (redirecting the vendor plugin's own
//! `stdout` to `stderr` so stray `printf` calls never corrupt the IPC framing).

use std::ffi::{CStr, CString, c_char, c_long, c_void};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::os::fd::FromRawFd;

use libloading::Library;

const CMD_LOAD: u8 = 1;
const CMD_INIT: u8 = 2;
const CMD_GETWAVE: u8 = 3;
const CMD_CLOSE: u8 = 4;
const CMD_SHUTDOWN: u8 = 5;

const RESP_OK: u8 = 0;
const RESP_ERR: u8 = 1;

type AmiInitFn = unsafe extern "C" fn(
    impulse_matrix: *mut f64,
    row_size: c_long,
    aggressors: c_long,
    sample_interval: f64,
    bit_time: f64,
    ami_parameters_in: *const c_char,
    ami_parameters_out: *mut *mut c_char,
    ami_memory_handle: *mut *mut c_void,
    msg: *mut *mut c_char,
) -> c_long;

type AmiGetWaveFn = unsafe extern "C" fn(
    wave: *mut f64,
    wave_size: c_long,
    clock_times: *mut f64,
    ami_parameters_out: *mut *mut c_char,
    ami_memory: *mut c_void,
) -> c_long;

type AmiCloseFn = unsafe extern "C" fn(ami_memory: *mut c_void) -> c_long;

struct LoadedAmi {
    _lib: Library,
    init_fn: AmiInitFn,
    getwave_fn: Option<AmiGetWaveFn>,
    close_fn: AmiCloseFn,
    handle: *mut c_void,
}

impl Drop for LoadedAmi {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                let _ = (self.close_fn)(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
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

fn read_f64(r: &mut impl Read) -> io::Result<f64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(f64::from_le_bytes(b))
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

fn write_i64(w: &mut impl Write, v: i64) -> io::Result<()> {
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

fn write_err(w: &mut impl Write, msg: &str) -> io::Result<()> {
    write_u8(w, RESP_ERR)?;
    write_string(w, msg)?;
    w.flush()
}

fn cstr_to_string(ptr: *mut c_char) -> String {
    if ptr.is_null() {
        return String::new();
    }
    unsafe { CStr::from_ptr(ptr).to_string_lossy().into_owned() }
}

fn main() {
    // Isolate IPC stdout onto a private duplicated fd so vendor `.so` printf calls go to stderr.
    let ipc_file = unsafe {
        let dup_fd = libc::dup(libc::STDOUT_FILENO);
        if dup_fd < 0 {
            eprintln!("sisim-ami-worker: dup(STDOUT_FILENO) failed");
            std::process::exit(2);
        }
        let _ = libc::dup2(libc::STDERR_FILENO, libc::STDOUT_FILENO);
        File::from_raw_fd(dup_fd)
    };

    let stdin = io::stdin();
    let mut reader = BufReader::new(stdin.lock());
    let mut writer = BufWriter::new(ipc_file);

    let mut loaded: Option<LoadedAmi> = None;

    loop {
        let cmd = match read_u8(&mut reader) {
            Ok(c) => c,
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
            Err(e) => {
                eprintln!("sisim-ami-worker: read error: {e}");
                break;
            }
        };

        match cmd {
            CMD_LOAD => {
                let path = match read_string(&mut reader) {
                    Ok(p) => p,
                    Err(e) => {
                        let _ = write_err(&mut writer, &format!("read path failed: {e}"));
                        break;
                    }
                };
                loaded = None;
                let res: Result<LoadedAmi, String> = (|| unsafe {
                    let lib =
                        Library::new(&path).map_err(|e| format!("dlopen '{path}' failed: {e}"))?;
                    let init_fn: AmiInitFn = *lib
                        .get::<AmiInitFn>(b"AMI_Init\0")
                        .map_err(|e| format!("symbol AMI_Init missing in '{path}': {e}"))?;
                    let close_fn: AmiCloseFn = *lib
                        .get::<AmiCloseFn>(b"AMI_Close\0")
                        .map_err(|e| format!("symbol AMI_Close missing in '{path}': {e}"))?;
                    let getwave_fn: Option<AmiGetWaveFn> =
                        lib.get::<AmiGetWaveFn>(b"AMI_GetWave\0").ok().map(|s| *s);
                    Ok(LoadedAmi {
                        _lib: lib,
                        init_fn,
                        getwave_fn,
                        close_fn,
                        handle: std::ptr::null_mut(),
                    })
                })();
                match res {
                    Ok(ami) => {
                        let has_gw = ami.getwave_fn.is_some();
                        loaded = Some(ami);
                        let _ = write_u8(&mut writer, RESP_OK);
                        let _ = write_u8(&mut writer, u8::from(has_gw));
                        let _ = writer.flush();
                    }
                    Err(msg) => {
                        let _ = write_err(&mut writer, &msg);
                    }
                }
            }
            CMD_INIT => {
                let row_size = match read_u32(&mut reader) {
                    Ok(v) => v as usize,
                    Err(_) => break,
                };
                let aggressors = match read_u32(&mut reader) {
                    Ok(v) => v as usize,
                    Err(_) => break,
                };
                let sample_interval = match read_f64(&mut reader) {
                    Ok(v) => v,
                    Err(_) => break,
                };
                let bit_time = match read_f64(&mut reader) {
                    Ok(v) => v,
                    Err(_) => break,
                };
                let params_in = match read_string(&mut reader) {
                    Ok(s) => s,
                    Err(_) => break,
                };
                let mut impulse = match read_f64_vec(&mut reader) {
                    Ok(v) => v,
                    Err(_) => break,
                };

                let Some(ami) = loaded.as_mut() else {
                    let _ = write_err(&mut writer, "AMI_Init called before Load");
                    continue;
                };
                if !ami.handle.is_null() {
                    unsafe {
                        let _ = (ami.close_fn)(ami.handle);
                    }
                    ami.handle = std::ptr::null_mut();
                }
                let expected = row_size * (aggressors + 1);
                if impulse.len() != expected {
                    let _ = write_err(
                        &mut writer,
                        &format!(
                            "impulse matrix length {} != row_size({}) * (aggressors({}) + 1)",
                            impulse.len(),
                            row_size,
                            aggressors
                        ),
                    );
                    continue;
                }
                let c_params = match CString::new(params_in) {
                    Ok(c) => c,
                    Err(e) => {
                        let _ = write_err(&mut writer, &format!("invalid NUL in params_in: {e}"));
                        continue;
                    }
                };
                let mut params_out_ptr: *mut c_char = std::ptr::null_mut();
                let mut handle: *mut c_void = std::ptr::null_mut();
                let mut msg_ptr: *mut c_char = std::ptr::null_mut();

                let status = unsafe {
                    (ami.init_fn)(
                        impulse.as_mut_ptr(),
                        row_size as c_long,
                        aggressors as c_long,
                        sample_interval,
                        bit_time,
                        c_params.as_ptr(),
                        &mut params_out_ptr,
                        &mut handle,
                        &mut msg_ptr,
                    )
                };
                ami.handle = handle;
                let params_out = cstr_to_string(params_out_ptr);
                let msg = cstr_to_string(msg_ptr);

                let _ = write_u8(&mut writer, RESP_OK);
                let _ = write_i64(&mut writer, status as i64);
                let _ = write_string(&mut writer, &params_out);
                let _ = write_string(&mut writer, &msg);
                let _ = write_f64_slice(&mut writer, &impulse);
                let _ = writer.flush();
            }
            CMD_GETWAVE => {
                let want_clocks = match read_u8(&mut reader) {
                    Ok(v) => v != 0,
                    Err(_) => break,
                };
                let mut wave = match read_f64_vec(&mut reader) {
                    Ok(v) => v,
                    Err(_) => break,
                };

                let Some(ami) = loaded.as_mut() else {
                    let _ = write_err(&mut writer, "AMI_GetWave called before Load");
                    continue;
                };
                let Some(gw_fn) = ami.getwave_fn else {
                    let _ = write_err(&mut writer, "AMI_GetWave not exported by library");
                    continue;
                };
                let mut clock_times = if want_clocks {
                    vec![-1.0_f64; wave.len().max(1)]
                } else {
                    Vec::new()
                };
                let clock_ptr = if want_clocks {
                    clock_times.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                };
                let mut params_out_ptr: *mut c_char = std::ptr::null_mut();

                let status = unsafe {
                    (gw_fn)(
                        wave.as_mut_ptr(),
                        wave.len() as c_long,
                        clock_ptr,
                        &mut params_out_ptr,
                        ami.handle,
                    )
                };
                let params_out = cstr_to_string(params_out_ptr);
                // Trim trailing -1.0 sentinel clock_times per IBIS v7.2 spec
                if want_clocks && let Some(pos) = clock_times.iter().position(|&t| t < 0.0) {
                    clock_times.truncate(pos);
                }

                let _ = write_u8(&mut writer, RESP_OK);
                let _ = write_i64(&mut writer, status as i64);
                let _ = write_string(&mut writer, &params_out);
                let _ = write_f64_slice(&mut writer, &wave);
                let _ = write_f64_slice(&mut writer, &clock_times);
                let _ = writer.flush();
            }
            CMD_CLOSE => {
                let status = if let Some(ami) = loaded.as_mut() {
                    if !ami.handle.is_null() {
                        let st = unsafe { (ami.close_fn)(ami.handle) };
                        ami.handle = std::ptr::null_mut();
                        #[allow(clippy::unnecessary_cast)]
                        let st_i64 = st as i64;
                        st_i64
                    } else {
                        1
                    }
                } else {
                    1
                };
                let _ = write_u8(&mut writer, RESP_OK);
                let _ = write_i64(&mut writer, status);
                let _ = writer.flush();
            }
            CMD_SHUTDOWN => {
                drop(loaded.take());
                let _ = write_u8(&mut writer, RESP_OK);
                let _ = writer.flush();
                break;
            }
            other => {
                let _ = write_err(&mut writer, &format!("unknown command opcode {other}"));
                break;
            }
        }
    }
}
