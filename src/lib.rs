use extism_pdk::*;
use popamp_plugin_api::{bytes_of, samples_of, Format, VERSION};
use std::f32::consts::PI;
use std::sync::Mutex;

#[derive(Clone, Copy, Default)]
struct BiquadCoeffs {
    b0: f32,
    b1: f32,
    b2: f32,
    a1: f32,
    a2: f32,
}

impl BiquadCoeffs {
    fn low_shelf(sample_rate: f32, freq: f32, slope: f32, gain_db: f32) -> Self {
        let a = 10.0_f32.powf(gain_db / 40.0);
        let w0 = 2.0 * PI * (freq / sample_rate).clamp(0.0001, 0.49);
        let cos_w0 = w0.cos();
        let sin_w0 = w0.sin();
        let alpha = (sin_w0 / 2.0) * ((a + 1.0 / a) * (1.0 / slope - 1.0) + 2.0).max(0.0).sqrt();
        let two_sqrt_a_alpha = 2.0 * a.sqrt() * alpha;

        let b0 = a * ((a + 1.0) - (a - 1.0) * cos_w0 + two_sqrt_a_alpha);
        let b1 = 2.0 * a * ((a - 1.0) - (a + 1.0) * cos_w0);
        let b2 = a * ((a + 1.0) - (a - 1.0) * cos_w0 - two_sqrt_a_alpha);
        let a0 = (a + 1.0) + (a - 1.0) * cos_w0 + two_sqrt_a_alpha;
        let a1 = -2.0 * ((a - 1.0) + (a + 1.0) * cos_w0);
        let a2 = (a + 1.0) + (a - 1.0) * cos_w0 - two_sqrt_a_alpha;

        Self {
            b0: b0 / a0,
            b1: b1 / a0,
            b2: b2 / a0,
            a1: a1 / a0,
            a2: a2 / a0,
        }
    }

    fn high_pass(sample_rate: f32, freq: f32, q: f32) -> Self {
        let w0 = 2.0 * PI * (freq / sample_rate).clamp(0.0001, 0.49);
        let cos_w0 = w0.cos();
        let sin_w0 = w0.sin();
        let alpha = sin_w0 / (2.0 * q);

        let b0 = (1.0 + cos_w0) / 2.0;
        let b1 = -(1.0 + cos_w0);
        let b2 = (1.0 + cos_w0) / 2.0;
        let a0 = 1.0 + alpha;
        let a1 = -2.0 * cos_w0;
        let a2 = 1.0 - alpha;

        Self {
            b0: b0 / a0,
            b1: b1 / a0,
            b2: b2 / a0,
            a1: a1 / a0,
            a2: a2 / a0,
        }
    }
}

#[derive(Clone, Copy, Default)]
struct BiquadState {
    z1: f32,
    z2: f32,
}

impl BiquadState {
    #[inline]
    fn process(&mut self, x: f32, c: &BiquadCoeffs) -> f32 {
        let y = c.b0 * x + self.z1;
        self.z1 = c.b1 * x - c.a1 * y + self.z2;
        self.z2 = c.b2 * x - c.a2 * y;
        if self.z1.abs() < 1e-20 {
            self.z1 = 0.0;
        }
        if self.z2.abs() < 1e-20 {
            self.z2 = 0.0;
        }
        y
    }

    fn clear(&mut self) {
        self.z1 = 0.0;
        self.z2 = 0.0;
    }
}

struct EnhancerState {
    sample_rate: f32,
    cached_bass_db: f32,
    cached_bass_freq: f32,
    cached_hp_freq: f32,
    cached_rate: f32,
    bass_coeffs: BiquadCoeffs,
    hp_coeffs: BiquadCoeffs,
    bass_l: BiquadState,
    bass_r: BiquadState,
    hp_l: BiquadState,
    hp_r: BiquadState,
    envelope: f32,
}

static STATE: Mutex<EnhancerState> = Mutex::new(EnhancerState {
    sample_rate: 44100.0,
    cached_bass_db: -1.0,
    cached_bass_freq: -1.0,
    cached_hp_freq: -1.0,
    cached_rate: 0.0,
    bass_coeffs: BiquadCoeffs {
        b0: 1.0,
        b1: 0.0,
        b2: 0.0,
        a1: 0.0,
        a2: 0.0,
    },
    hp_coeffs: BiquadCoeffs {
        b0: 1.0,
        b1: 0.0,
        b2: 0.0,
        a1: 0.0,
        a2: 0.0,
    },
    bass_l: BiquadState { z1: 0.0, z2: 0.0 },
    bass_r: BiquadState { z1: 0.0, z2: 0.0 },
    hp_l: BiquadState { z1: 0.0, z2: 0.0 },
    hp_r: BiquadState { z1: 0.0, z2: 0.0 },
    envelope: 0.0,
});

#[derive(Clone, Copy)]
struct Params {
    enabled: bool,
    bass_db: f32,
    bass_freq: f32,
    harmonics_pct: f32,
    exciter_freq: f32,
    width_pct: f32,
    drive_pct: f32,
}

fn read_number(key: &str, default: f32, min: f32, max: f32) -> f32 {
    config::get(key)
        .ok()
        .flatten()
        .and_then(|v| v.trim().parse::<f32>().ok())
        .unwrap_or(default)
        .clamp(min, max)
}

fn load_params() -> Params {
    let enabled = config::get("enabled")
        .ok()
        .flatten()
        .map(|v| v.trim() != "false")
        .unwrap_or(true);

    let preset = config::get("preset")
        .ok()
        .flatten()
        .unwrap_or_else(|| "Manual".to_string());

    // Orden: (bass_db, bass_freq, harmonics_pct, exciter_freq, width_pct, drive_pct)
    let (bass_db, bass_freq, harmonics_pct, exciter_freq, width_pct, drive_pct) =
        match preset.trim() {
            "Suave" => (2.5, 80.0, 20.0, 4500.0, 108.0, 15.0),
            "Rock / Metal" => (4.0, 72.0, 30.0, 5200.0, 115.0, 25.0),
            "Acústico" => (2.0, 95.0, 28.0, 4000.0, 112.0, 10.0),
            _ => (
                read_number("bass", 3.0, 0.0, 12.0),
                read_number("bass_freq", 85.0, 40.0, 180.0),
                read_number("harmonics", 25.0, 0.0, 100.0),
                read_number("exciter_freq", 3500.0, 2000.0, 10000.0),
                read_number("width", 110.0, 0.0, 150.0),
                read_number("drive", 20.0, 0.0, 100.0),
            ),
        };

    Params {
        enabled,
        bass_db,
        bass_freq,
        harmonics_pct,
        exciter_freq,
        width_pct,
        drive_pct,
    }
}

#[inline]
fn soft_limit(x: f32) -> f32 {
    const THRESHOLD: f32 = 0.85;
    const HEADROOM: f32 = 1.0 - THRESHOLD;
    let abs_x = x.abs();
    if abs_x <= THRESHOLD {
        x
    } else {
        let over = (abs_x - THRESHOLD) / HEADROOM;
        x.signum() * (THRESHOLD + HEADROOM * over.tanh())
    }
}

#[plugin_fn]
pub fn api_version(_: String) -> FnResult<Json<popamp_plugin_api::Version>> {
    Ok(Json(VERSION))
}

#[plugin_fn]
pub fn reset(Json(format): Json<Format>) -> FnResult<()> {
    let mut st = STATE.lock().unwrap();
    st.sample_rate = format.rate.max(8000) as f32;
    st.cached_rate = 0.0;
    st.bass_l.clear();
    st.bass_r.clear();
    st.hp_l.clear();
    st.hp_r.clear();
    st.envelope = 0.0;
    Ok(())
}

#[plugin_fn]
pub fn process(block: Vec<u8>) -> FnResult<Vec<u8>> {
    let params = load_params();
    if !params.enabled {
        return Ok(block);
    }

    let mut samples = samples_of(&block);
    let mut st = STATE.lock().unwrap();

    if (st.sample_rate - st.cached_rate).abs() > 0.5
        || (params.bass_db - st.cached_bass_db).abs() > 0.01
        || (params.bass_freq - st.cached_bass_freq).abs() > 0.5
        || (params.exciter_freq - st.cached_hp_freq).abs() > 0.5
    {
        st.bass_coeffs =
            BiquadCoeffs::low_shelf(st.sample_rate, params.bass_freq, 0.75, params.bass_db);
        st.hp_coeffs = BiquadCoeffs::high_pass(st.sample_rate, params.exciter_freq, 0.707);
        st.cached_rate = st.sample_rate;
        st.cached_bass_db = params.bass_db;
        st.cached_bass_freq = params.bass_freq;
        st.cached_hp_freq = params.exciter_freq;
    }

    let harm_mix = (params.harmonics_pct / 100.0) * 0.35;
    let width_factor = params.width_pct / 100.0;
    let punch_amount = (params.drive_pct / 100.0) * 0.35;

    let attack_coeff = (-1.0 / (0.005 * st.sample_rate)).exp();
    let release_coeff = (-1.0 / (0.080 * st.sample_rate)).exp();

    let bass_c = st.bass_coeffs;
    let hp_c = st.hp_coeffs;

    for frame in samples.chunks_exact_mut(2) {
        let mut l = frame[0];
        let mut r = frame[1];

        if params.bass_db > 0.01 {
            l = st.bass_l.process(l, &bass_c);
            r = st.bass_r.process(r, &bass_c);
        }

        if harm_mix > 0.001 {
            let hi_l = st.hp_l.process(l, &hp_c);
            let hi_r = st.hp_r.process(r, &hp_c);
            l += (hi_l * 2.4).tanh() * harm_mix;
            r += (hi_r * 2.4).tanh() * harm_mix;
        }

        if (width_factor - 1.0).abs() > 0.005 {
            let mid = 0.5 * (l + r);
            let side = 0.5 * (l - r) * width_factor;
            l = mid + side;
            r = mid - side;
        }

        if punch_amount > 0.001 {
            let peak = l.abs().max(r.abs());
            let coeff = if peak > st.envelope {
                attack_coeff
            } else {
                release_coeff
            };
            st.envelope = coeff * st.envelope + (1.0 - coeff) * peak;

            let boost = 1.0 + punch_amount * (1.0 - st.envelope.min(1.0));
            l *= boost;
            r *= boost;
        }

        frame[0] = soft_limit(l);
        frame[1] = soft_limit(r);
    }

    Ok(bytes_of(&samples))
}