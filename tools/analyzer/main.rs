//! Harness nativo para medir el núcleo DSP del plugin.
//!
//! Uso:
//!   enhancer-analyzer <in.f32> <out.f32> <sample_rate> <block_frames> \
//!       <preset> [bass bass_freq harmonics exciter_freq width drive]
//!
//! Los ficheros son f32 little-endian estéreo intercalado (L,R,L,R…).
//! El procesamiento se hace por bloques de `block_frames`, igual que en el host.

#[path = "../../src/dsp.rs"]
mod dsp;

use dsp::{Enhancer, Params};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 6 {
        eprintln!(
            "uso: {} in.f32 out.f32 rate block_frames preset [bass bass_freq harmonics exciter_freq width drive]",
            args[0]
        );
        std::process::exit(2);
    }
    let rate: u32 = args[3].parse().expect("rate");
    let block: usize = args[4].parse().expect("block_frames");
    let preset = args[5].as_str();
    let manual: Vec<f32> = args[6..].iter().map(|s| s.parse().expect("num")).collect();

    let params = Params::resolve(true, preset, |key, def, min, max| {
        let idx = match key {
            "bass" => 0,
            "bass_freq" => 1,
            "harmonics" => 2,
            "exciter_freq" => 3,
            "width" => 4,
            "drive" => 5,
            _ => usize::MAX,
        };
        manual.get(idx).copied().unwrap_or(def).clamp(min, max)
    });

    let raw = std::fs::read(&args[1]).expect("read input");
    let mut samples: Vec<f32> = raw
        .chunks_exact(4)
        .map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
        .collect();

    let mut fx = Enhancer::new();
    fx.reset(rate);

    let t0 = Instant::now();
    for chunk in samples.chunks_mut(block * 2) {
        fx.process(chunk, &params);
    }
    let elapsed = t0.elapsed().as_secs_f64();

    let out: Vec<u8> = samples.iter().flat_map(|s| s.to_le_bytes()).collect();
    std::fs::write(&args[2], out).expect("write output");

    let audio_secs = samples.len() as f64 / 2.0 / rate as f64;
    // stdout: JSON con params efectivos y rendimiento
    println!(
        "{{\"params\":{{\"bass_db\":{},\"bass_freq\":{},\"harmonics_pct\":{},\"exciter_freq\":{},\"width_pct\":{},\"drive_pct\":{}}},\"elapsed_s\":{},\"audio_s\":{},\"realtime_x\":{}}}",
        params.bass_db,
        params.bass_freq,
        params.harmonics_pct,
        params.exciter_freq,
        params.width_pct,
        params.drive_pct,
        elapsed,
        audio_secs,
        if elapsed > 0.0 { audio_secs / elapsed } else { f64::INFINITY }
    );
}
