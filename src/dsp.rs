//! Núcleo DSP puro v0.2 (sin dependencias de Extism/host ni asignaciones en tiempo real).
//!
//! Cadena de procesamiento:
//!   1. Saneamiento de entrada (NaN/Inf -> 0) + HPF subsónico / DC blocker (20 Hz, 2º orden)
//!   2. Low-Shelf RBJ (Bass Boost)
//!   3. Harmonic Exciter con oversampling 2× (polinomio 2º+3º armónico limitado en banda, sin término lineal)
//!   4. Mid/Side Stereo Widener con crossover Linkwitz-Riley 4º orden a 120 Hz (graves protegidos en mono)
//!   5. Transient Shaper (Punch real: doble envolvente rápida/lenta)
//!   6. Compensación automática de sonoridad (auto-gain analítico)
//!   7. Limitador True-Peak con lookahead (1.5 ms, detección 4× Catmull-Rom, techo -1.0 dBTP)

use std::f32::consts::PI;

// ============================================================================
// Biquad (RBJ Audio EQ Cookbook)
// ============================================================================

#[derive(Clone, Copy, Default, Debug)]
pub struct BiquadCoeffs {
    pub b0: f32,
    pub b1: f32,
    pub b2: f32,
    pub a1: f32,
    pub a2: f32,
}

impl BiquadCoeffs {
    pub const IDENTITY: Self = Self {
        b0: 1.0,
        b1: 0.0,
        b2: 0.0,
        a1: 0.0,
        a2: 0.0,
    };

    pub fn low_shelf(sample_rate: f32, freq: f32, slope: f32, gain_db: f32) -> Self {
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

    pub fn high_pass(sample_rate: f32, freq: f32, q: f32) -> Self {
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

    pub fn low_pass(sample_rate: f32, freq: f32, q: f32) -> Self {
        let w0 = 2.0 * PI * (freq / sample_rate).clamp(0.0001, 0.49);
        let cos_w0 = w0.cos();
        let sin_w0 = w0.sin();
        let alpha = sin_w0 / (2.0 * q);

        let b0 = (1.0 - cos_w0) / 2.0;
        let b1 = 1.0 - cos_w0;
        let b2 = (1.0 - cos_w0) / 2.0;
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

#[derive(Clone, Copy, Default, Debug)]
pub struct BiquadState {
    z1: f32,
    z2: f32,
}

impl BiquadState {
    pub const ZERO: Self = Self { z1: 0.0, z2: 0.0 };

    #[inline]
    pub fn process(&mut self, x: f32, c: &BiquadCoeffs) -> f32 {
        let y = c.b0 * x + self.z1;
        self.z1 = c.b1 * x - c.a1 * y + self.z2;
        self.z2 = c.b2 * x - c.a2 * y;
        if !self.z1.is_finite() || self.z1.abs() < 1e-20 {
            self.z1 = 0.0;
        }
        if !self.z2.is_finite() || self.z2.abs() < 1e-20 {
            self.z2 = 0.0;
        }
        if y.is_finite() { y } else { 0.0 }
    }

    pub fn clear(&mut self) {
        self.z1 = 0.0;
        self.z2 = 0.0;
    }
}

// ============================================================================
// Oversampling 2× (filtro half-band polifásico de 15 taps, fase lineal)
// ============================================================================

/// Coeficientes de fase impar de un filtro half-band FIR de 15 taps (ventana Blackman),
/// normalizados a suma 1.0 para ganancia unitaria en DC.
const HB_C0: f32 = 0.6197704;
const HB_C1: f32 = -0.1558325;
const HB_C2: f32 = 0.0427966;
const HB_C3: f32 = -0.0067345;

#[derive(Clone, Copy)]
struct HalfBand2x {
    up_hist: [f32; 8],
    down_even: [f32; 8],
    down_odd: [f32; 8],
}

impl HalfBand2x {
    const fn new() -> Self {
        Self {
            up_hist: [0.0; 8],
            down_even: [0.0; 8],
            down_odd: [0.0; 8],
        }
    }

    fn clear(&mut self) {
        self.up_hist = [0.0; 8];
        self.down_even = [0.0; 8];
        self.down_odd = [0.0; 8];
    }

    #[inline]
    fn upsample(&mut self, x: f32) -> (f32, f32) {
        self.up_hist.copy_within(0..7, 1);
        self.up_hist[0] = x;
        let y0 = self.up_hist[3];
        let y1 = HB_C0 * (self.up_hist[3] + self.up_hist[4])
            + HB_C1 * (self.up_hist[2] + self.up_hist[5])
            + HB_C2 * (self.up_hist[1] + self.up_hist[6])
            + HB_C3 * (self.up_hist[0] + self.up_hist[7]);
        (y0, y1)
    }

    #[inline]
    fn downsample(&mut self, x0: f32, x1: f32) -> f32 {
        self.down_even.copy_within(0..7, 1);
        self.down_even[0] = x0;
        self.down_odd.copy_within(0..7, 1);
        self.down_odd[0] = x1;
        let odd_filt = HB_C0 * (self.down_odd[3] + self.down_odd[4])
            + HB_C1 * (self.down_odd[2] + self.down_odd[5])
            + HB_C2 * (self.down_odd[1] + self.down_odd[6])
            + HB_C3 * (self.down_odd[0] + self.down_odd[7]);
        0.5 * (self.down_even[3] + odd_filt)
    }
}

/// Waveshaper armónico de orden bajo (2º + 3º armónico, sin término lineal).
/// Al omitir el término lineal, no altera la respuesta en frecuencia a bajo nivel.
#[inline]
fn exciter_shaper(x: f32) -> f32 {
    let xc = x.clamp(-1.0, 1.0);
    let x2 = xc * xc;
    let x3 = x2 * xc;
    // 65% armónico par (cálido) + 35% armónico impar (presencia)
    0.65 * x2 + 0.35 * x3
}

// ============================================================================
// Limitador True-Peak con lookahead (1.5 ms, detección 4× Catmull-Rom, -1 dBTP)
// ============================================================================

const LIMITER_MAX_DELAY: usize = 384; // >= 2.0 ms a 192 kHz
const LIMITER_CEILING: f32 = 0.89125094; // 10^(-1.0 / 20.0) = -1.0 dBTP

struct TruePeakLimiter {
    delay_l: [f32; LIMITER_MAX_DELAY],
    delay_r: [f32; LIMITER_MAX_DELAY],
    gain_ring: [f32; LIMITER_MAX_DELAY],
    write_pos: usize,
    delay_len: usize,
    hist_l: [f32; 4],
    hist_r: [f32; 4],
    gain: f32,
    attack_coeff: f32,
    release_coeff: f32,
}

impl TruePeakLimiter {
    const fn new() -> Self {
        Self {
            delay_l: [0.0; LIMITER_MAX_DELAY],
            delay_r: [0.0; LIMITER_MAX_DELAY],
            gain_ring: [1.0; LIMITER_MAX_DELAY],
            write_pos: 0,
            delay_len: 66,
            hist_l: [0.0; 4],
            hist_r: [0.0; 4],
            gain: 1.0,
            attack_coeff: 0.9,
            release_coeff: 0.999,
        }
    }

    fn reset(&mut self, sample_rate: f32) {
        self.delay_l = [0.0; LIMITER_MAX_DELAY];
        self.delay_r = [0.0; LIMITER_MAX_DELAY];
        self.gain_ring = [1.0; LIMITER_MAX_DELAY];
        self.write_pos = 0;
        let d = (0.0015 * sample_rate).round() as usize;
        self.delay_len = d.clamp(4, LIMITER_MAX_DELAY - 1);
        self.hist_l = [0.0; 4];
        self.hist_r = [0.0; 4];
        self.gain = 1.0;
        // Ataque rápido (~1/3 del lookahead) y release suave (60 ms)
        let att_samples = (self.delay_len as f32 / 3.0).max(1.0);
        self.attack_coeff = (-1.0 / att_samples).exp();
        self.release_coeff = (-1.0 / (0.060 * sample_rate)).exp();
    }

    /// Estima el pico inter-muestra (4×) entre `h[1]` y `h[2]` vía spline Catmull-Rom.
    #[inline]
    fn catmull_rom_peak(h: &[f32; 4]) -> f32 {
        let p0 = h[0];
        let p1 = h[1];
        let p2 = h[2];
        let p3 = h[3];
        let mut peak = p1.abs().max(p2.abs());
        for &t in &[0.25_f32, 0.5_f32, 0.75_f32] {
            let t2 = t * t;
            let t3 = t2 * t;
            let v = 0.5
                * ((2.0 * p1)
                    + (-p0 + p2) * t
                    + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t2
                    + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * t3);
            peak = peak.max(v.abs());
        }
        peak
    }

    #[inline]
    fn process(&mut self, l: f32, r: f32) -> (f32, f32) {
        // Actualizar historial 4-muestras para detección True-Peak
        self.hist_l[0] = self.hist_l[1];
        self.hist_l[1] = self.hist_l[2];
        self.hist_l[2] = self.hist_l[3];
        self.hist_l[3] = l;

        self.hist_r[0] = self.hist_r[1];
        self.hist_r[1] = self.hist_r[2];
        self.hist_r[2] = self.hist_r[3];
        self.hist_r[3] = r;

        let tp = Self::catmull_rom_peak(&self.hist_l).max(Self::catmull_rom_peak(&self.hist_r));
        let req_gain = if tp > LIMITER_CEILING {
            LIMITER_CEILING / tp
        } else {
            1.0
        };

        // Guardar muestra actual y ganancia requerida en los buffers circulares
        let w = self.write_pos;
        self.delay_l[w] = l;
        self.delay_r[w] = r;
        self.gain_ring[w] = req_gain;

        // Mínima ganancia requerida en la ventana de lookahead
        let mut min_g = 1.0_f32;
        for i in 0..self.delay_len {
            let g = self.gain_ring[i];
            if g < min_g {
                min_g = g;
            }
        }

        // Suavizado asimétrico (ataque rápido / release 60 ms)
        if min_g < self.gain {
            self.gain = self.attack_coeff * self.gain + (1.0 - self.attack_coeff) * min_g;
        } else {
            self.gain = self.release_coeff * self.gain + (1.0 - self.release_coeff) * min_g;
        }

        // Leer muestra retardada (lookahead)
        self.write_pos = (w + 1) % self.delay_len;
        let out_l = self.delay_l[self.write_pos] * self.gain;
        let out_r = self.delay_r[self.write_pos] * self.gain;

        // Red de seguridad (nunca supera LIMITER_CEILING)
        (
            out_l.clamp(-LIMITER_CEILING, LIMITER_CEILING),
            out_r.clamp(-LIMITER_CEILING, LIMITER_CEILING),
        )
    }
}

// ============================================================================
// Parámetros
// ============================================================================

/// Parámetros ya resueltos (preset aplicado y valores recortados a rango).
#[derive(Clone, Copy, Debug)]
pub struct Params {
    pub enabled: bool,
    pub bass_db: f32,
    pub bass_freq: f32,
    pub harmonics_pct: f32,
    pub exciter_freq: f32,
    pub width_pct: f32,
    pub drive_pct: f32,
}

impl Params {
    /// Resuelve los parámetros a partir del nombre de preset y de un lector de
    /// valores manuales `(clave, default, min, max) -> valor`.
    pub fn resolve(
        enabled: bool,
        preset: &str,
        mut read_number: impl FnMut(&str, f32, f32, f32) -> f32,
    ) -> Self {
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

        Self {
            enabled,
            bass_db,
            bass_freq,
            harmonics_pct,
            exciter_freq,
            width_pct,
            drive_pct,
        }
    }
}

// ============================================================================
// Motor Enhancer v0.2
// ============================================================================

pub struct Enhancer {
    sample_rate: f32,
    cached_bass_db: f32,
    cached_bass_freq: f32,
    cached_hp_freq: f32,
    cached_rate: f32,

    // 1. DC blocker / HPF subsónico (20 Hz)
    dc_coeffs: BiquadCoeffs,
    dc_l: BiquadState,
    dc_r: BiquadState,

    // 2. Low-shelf (Bass Boost)
    bass_coeffs: BiquadCoeffs,
    bass_l: BiquadState,
    bass_r: BiquadState,

    // 3. Harmonic Exciter (HPF + LPF 12 kHz + 2× OS + post-HPF)
    exc_hp_coeffs: BiquadCoeffs,
    exc_lp_coeffs: BiquadCoeffs,
    exc_hp_l: BiquadState,
    exc_hp_r: BiquadState,
    exc_lp_l: BiquadState,
    exc_lp_r: BiquadState,
    exc_post_l: BiquadState,
    exc_post_r: BiquadState,
    os_l: HalfBand2x,
    os_r: HalfBand2x,

    // 4. Crossover Linkwitz-Riley 4º orden (120 Hz) en canal Side
    side_lp_coeffs: BiquadCoeffs,
    side_hp_coeffs: BiquadCoeffs,
    side_lp1: BiquadState,
    side_lp2: BiquadState,
    side_hp1: BiquadState,
    side_hp2: BiquadState,

    // 5. Transient shaper (doble envolvente)
    env_fast: f32,
    env_slow: f32,

    // 6. Suavizado de parámetros escalares
    smooth_init: bool,
    sm_harm_mix: f32,
    sm_width: f32,
    sm_punch: f32,
    sm_auto_gain: f32,

    // 7. Limitador True-Peak con lookahead
    limiter: TruePeakLimiter,
}

impl Enhancer {
    pub const fn new() -> Self {
        Self {
            sample_rate: 44100.0,
            cached_bass_db: -1.0,
            cached_bass_freq: -1.0,
            cached_hp_freq: -1.0,
            cached_rate: 0.0,
            dc_coeffs: BiquadCoeffs::IDENTITY,
            dc_l: BiquadState::ZERO,
            dc_r: BiquadState::ZERO,
            bass_coeffs: BiquadCoeffs::IDENTITY,
            bass_l: BiquadState::ZERO,
            bass_r: BiquadState::ZERO,
            exc_hp_coeffs: BiquadCoeffs::IDENTITY,
            exc_lp_coeffs: BiquadCoeffs::IDENTITY,
            exc_hp_l: BiquadState::ZERO,
            exc_hp_r: BiquadState::ZERO,
            exc_lp_l: BiquadState::ZERO,
            exc_lp_r: BiquadState::ZERO,
            exc_post_l: BiquadState::ZERO,
            exc_post_r: BiquadState::ZERO,
            os_l: HalfBand2x::new(),
            os_r: HalfBand2x::new(),
            side_lp_coeffs: BiquadCoeffs::IDENTITY,
            side_hp_coeffs: BiquadCoeffs::IDENTITY,
            side_lp1: BiquadState::ZERO,
            side_lp2: BiquadState::ZERO,
            side_hp1: BiquadState::ZERO,
            side_hp2: BiquadState::ZERO,
            env_fast: 0.0,
            env_slow: 0.0,
            smooth_init: false,
            sm_harm_mix: 0.0,
            sm_width: 1.0,
            sm_punch: 0.0,
            sm_auto_gain: 1.0,
            limiter: TruePeakLimiter::new(),
        }
    }

    pub fn reset(&mut self, rate: u32) {
        self.sample_rate = rate.max(8000) as f32;
        self.cached_rate = 0.0;
        self.dc_l.clear();
        self.dc_r.clear();
        self.bass_l.clear();
        self.bass_r.clear();
        self.exc_hp_l.clear();
        self.exc_hp_r.clear();
        self.exc_lp_l.clear();
        self.exc_lp_r.clear();
        self.exc_post_l.clear();
        self.exc_post_r.clear();
        self.os_l.clear();
        self.os_r.clear();
        self.side_lp1.clear();
        self.side_lp2.clear();
        self.side_hp1.clear();
        self.side_hp2.clear();
        self.env_fast = 0.0;
        self.env_slow = 0.0;
        self.smooth_init = false;
        self.limiter.reset(self.sample_rate);
    }

    /// Procesa in-place un bloque de muestras estéreo intercaladas `L, R, L, R…`.
    pub fn process(&mut self, samples: &mut [f32], params: &Params) {
        if !params.enabled {
            return;
        }
        let st = self;

        if (st.sample_rate - st.cached_rate).abs() > 0.5 {
            st.dc_coeffs = BiquadCoeffs::high_pass(st.sample_rate, 10.0, 0.70710678);
            st.exc_lp_coeffs =
                BiquadCoeffs::low_pass(st.sample_rate, (0.22 * st.sample_rate).min(9500.0), 0.70710678);
            st.side_lp_coeffs = BiquadCoeffs::low_pass(st.sample_rate, 120.0, 0.70710678);
            st.side_hp_coeffs = BiquadCoeffs::high_pass(st.sample_rate, 120.0, 0.70710678);
            st.limiter.reset(st.sample_rate);
        }

        if (st.sample_rate - st.cached_rate).abs() > 0.5
            || (params.bass_db - st.cached_bass_db).abs() > 0.01
            || (params.bass_freq - st.cached_bass_freq).abs() > 0.5
            || (params.exciter_freq - st.cached_hp_freq).abs() > 0.5
        {
            st.bass_coeffs =
                BiquadCoeffs::low_shelf(st.sample_rate, params.bass_freq, 0.75, params.bass_db);
            st.exc_hp_coeffs =
                BiquadCoeffs::high_pass(st.sample_rate, params.exciter_freq, 0.70710678);
            st.cached_rate = st.sample_rate;
            st.cached_bass_db = params.bass_db;
            st.cached_bass_freq = params.bass_freq;
            st.cached_hp_freq = params.exciter_freq;
        }

        let target_harm_mix = (params.harmonics_pct / 100.0) * 0.45;
        let target_width = params.width_pct / 100.0;
        let target_punch = (params.drive_pct / 100.0) * 0.55;

        // Compensación analítica de sonoridad para el low-shelf (mantiene ΔLUFS cercano a 0)
        let bass_comp_db = if params.bass_db > 0.01 {
            -0.16 * params.bass_db * (params.bass_freq / 100.0).clamp(0.5, 1.5)
        } else {
            0.0
        };
        let target_auto_gain = 10.0_f32.powf(bass_comp_db / 20.0);

        if !st.smooth_init {
            st.sm_harm_mix = target_harm_mix;
            st.sm_width = target_width;
            st.sm_punch = target_punch;
            st.sm_auto_gain = target_auto_gain;
            st.smooth_init = true;
        }

        let smooth_coeff = (-1.0 / (0.015 * st.sample_rate)).exp();
        let fast_att = (-1.0 / (0.002 * st.sample_rate)).exp();
        let fast_rel = (-1.0 / (0.025 * st.sample_rate)).exp();
        let slow_att = (-1.0 / (0.035 * st.sample_rate)).exp();
        let slow_rel = (-1.0 / (0.150 * st.sample_rate)).exp();

        let dc_c = st.dc_coeffs;
        let bass_c = st.bass_coeffs;
        let exc_hp_c = st.exc_hp_coeffs;
        let exc_lp_c = st.exc_lp_coeffs;
        let side_lp_c = st.side_lp_coeffs;
        let side_hp_c = st.side_hp_coeffs;

        for frame in samples.chunks_exact_mut(2) {
            // 1. Saneamiento de entrada (protección contra NaN / Inf)
            let mut l = if frame[0].is_finite() { frame[0] } else { 0.0 };
            let mut r = if frame[1].is_finite() { frame[1] } else { 0.0 };

            // Suavizado de parámetros (evita zipper noise)
            st.sm_harm_mix = smooth_coeff * st.sm_harm_mix + (1.0 - smooth_coeff) * target_harm_mix;
            st.sm_width = smooth_coeff * st.sm_width + (1.0 - smooth_coeff) * target_width;
            st.sm_punch = smooth_coeff * st.sm_punch + (1.0 - smooth_coeff) * target_punch;
            st.sm_auto_gain =
                smooth_coeff * st.sm_auto_gain + (1.0 - smooth_coeff) * target_auto_gain;

            // HPF subsónico / DC blocker (20 Hz)
            l = st.dc_l.process(l, &dc_c);
            r = st.dc_r.process(r, &dc_c);

            // 2. Low-Shelf (Bass Boost)
            if params.bass_db > 0.01 {
                l = st.bass_l.process(l, &bass_c);
                r = st.bass_r.process(r, &bass_c);
            }

            // 3. Harmonic Exciter (band-limited + 2× oversampling)
            if st.sm_harm_mix > 0.001 {
                let hi_l = st.exc_lp_l.process(st.exc_hp_l.process(l, &exc_hp_c), &exc_lp_c);
                let hi_r = st.exc_lp_r.process(st.exc_hp_r.process(r, &exc_hp_c), &exc_lp_c);

                let (ul0, ul1) = st.os_l.upsample(hi_l);
                let (ur0, ur1) = st.os_r.upsample(hi_r);

                let sl0 = exciter_shaper(ul0);
                let sl1 = exciter_shaper(ul1);
                let sr0 = exciter_shaper(ur0);
                let sr1 = exciter_shaper(ur1);

                // Post-HPF elimina DC generado por el término cuadrático x²
                let harm_l = st.exc_post_l.process(st.os_l.downsample(sl0, sl1), &exc_hp_c);
                let harm_r = st.exc_post_r.process(st.os_r.downsample(sr0, sr1), &exc_hp_c);

                l += harm_l * st.sm_harm_mix;
                r += harm_r * st.sm_harm_mix;
            }

            // 4. Mid/Side Stereo Widener (LR4 a 120 Hz: graves protegidos en mono al ensanchar)
            if (st.sm_width - 1.0).abs() > 0.002 {
                let mid = 0.5 * (l + r);
                let side = 0.5 * (l - r);
                let s_low = st.side_lp2.process(st.side_lp1.process(side, &side_lp_c), &side_lp_c);
                let s_high = st.side_hp2.process(st.side_hp1.process(side, &side_hp_c), &side_hp_c);
                let low_gain = st.sm_width.min(1.0);
                let side_out = s_low * low_gain + s_high * st.sm_width;
                l = mid + side_out;
                r = mid - side_out;
            }

            // 5. Transient Shaper (Punch real)
            if st.sm_punch > 0.001 {
                let peak = l.abs().max(r.abs());
                let cf = if peak > st.env_fast { fast_att } else { fast_rel };
                let cs = if peak > st.env_slow { slow_att } else { slow_rel };
                st.env_fast = cf * st.env_fast + (1.0 - cf) * peak;
                st.env_slow = cs * st.env_slow + (1.0 - cs) * peak;

                let transient = (st.env_fast / (st.env_slow + 1e-4) - 1.06).clamp(0.0, 1.5);
                let boost = 1.0 + st.sm_punch * transient;
                l *= boost;
                r *= boost;
            }

            // 6. Compensación automática de sonoridad
            l *= st.sm_auto_gain;
            r *= st.sm_auto_gain;

            // 7. Limitador True-Peak con lookahead (-1.0 dBTP)
            let (out_l, out_r) = st.limiter.process(l, r);
            frame[0] = out_l;
            frame[1] = out_r;
        }
    }
}

impl Default for Enhancer {
    fn default() -> Self {
        Self::new()
    }
}
