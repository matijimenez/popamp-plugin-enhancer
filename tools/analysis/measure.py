#!/usr/bin/env python3
"""
Banco de medición objetiva para Audio Enhancer DSP.

Procesa señales de prueba con el MISMO núcleo DSP del plugin (src/dsp.rs, vía
tools/analyzer) y calcula métricas estándar de ingeniería de audio:

  T0  Validación del low-shelf frente al diseño teórico RBJ (scipy.freqz)
  T1  Respuesta en frecuencia (función de transferencia H1 con ruido blanco)
  T2  THD / THD+N vs nivel (AES17 / IEC 60268-3, seno coherente)
  T3  Aliasing: componentes espurias inarmónicas (exciter + limitador sin oversampling)
  T4  Intermodulación SMPTE (60 Hz + 7 kHz, 4:1) y CCIF (19 + 20 kHz)
  T5  Limitador: curva estática, sample-peak y true-peak (ITU-R BS.1770-4, 4x)
  T6  Sonoridad integrada LUFS (ITU-R BS.1770-4 / EBU R128) por perfil
  T7  Dinámica: respuesta a tone-burst y factor de cresta / PLR
  T8  Estéreo: correlación inter-canal por bandas y compatibilidad mono
  T9  Robustez: silencio, DC, NaN/Inf, denormales, independencia de bloque, sample rates
  T10 Rendimiento (factor de tiempo real nativo)

Uso:
  python3 tools/analysis/measure.py [--music pista1.flac pista2.mp3 ...]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="mpl"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import signal as sps  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
ANALYZER = ROOT / "tools/analyzer/target/release/enhancer-analyzer"
OUT = ROOT / "tools/analysis/out"
OUT.mkdir(parents=True, exist_ok=True)

FS = 44100
RNG = np.random.default_rng(1234)

PRESETS = ["Manual", "Suave", "Rock / Metal", "Acústico"]
BYPASS = ("Manual", [0, 85, 0, 3500, 100, 0])  # todos los efectos en neutro (solo limitador)

RESULTS: dict = {}


# ----------------------------------------------------------------------------
# Utilidades
# ----------------------------------------------------------------------------
def run(x: np.ndarray, preset: str = "Manual", manual=None, fs: int = FS, block: int = 1024):
    """Procesa x (N,2) float32 con el núcleo DSP. Devuelve (y, info)."""
    x = np.ascontiguousarray(x, dtype="<f4")
    with tempfile.TemporaryDirectory() as td:
        fin, fout = Path(td, "in.f32"), Path(td, "out.f32")
        x.tofile(fin)
        cmd = [str(ANALYZER), str(fin), str(fout), str(fs), str(block), preset]
        if manual is not None:
            cmd += [str(v) for v in manual]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        y = np.fromfile(fout, dtype="<f4").reshape(-1, 2).astype(np.float64)
    return y, json.loads(res.stdout)


def db(x, floor=1e-12):
    return 20 * np.log10(np.maximum(np.abs(x), floor))


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def stereo(m):
    return np.stack([m, m], axis=1)


def coherent_freq(f, n, fs=FS):
    """Frecuencia con número entero (impar) de ciclos en n muestras -> sin fuga espectral."""
    k = int(round(f * n / fs))
    if k % 2 == 0:
        k += 1
    return k * fs / n


def pink_noise(n, rng=RNG):
    X = np.fft.rfft(rng.standard_normal(n))
    f = np.arange(len(X))
    f[0] = 1
    X /= np.sqrt(f)
    p = np.fft.irfft(X, n)
    return p / rms(p)


# ---- ITU-R BS.1770-4 -------------------------------------------------------
def _k_filters(fs):
    # Coeficientes paramétricos (válidos para cualquier fs), igual que pyloudnorm.
    G, Q, fc = 3.99984385397, 0.7071752369554193, 1681.9744509555319
    A = 10 ** (G / 40)
    w0 = 2 * np.pi * fc / fs
    al = np.sin(w0) / (2 * Q)
    c = np.cos(w0)
    b = [A * ((A + 1) + (A - 1) * c + 2 * np.sqrt(A) * al),
         -2 * A * ((A - 1) + (A + 1) * c),
         A * ((A + 1) + (A - 1) * c - 2 * np.sqrt(A) * al)]
    a = [(A + 1) - (A - 1) * c + 2 * np.sqrt(A) * al,
         2 * ((A - 1) - (A + 1) * c),
         (A + 1) - (A - 1) * c - 2 * np.sqrt(A) * al]
    Q2, fc2 = 0.5003270373253953, 38.13547087613982
    w0 = 2 * np.pi * fc2 / fs
    al = np.sin(w0) / (2 * Q2)
    c = np.cos(w0)
    b2 = [(1 + c) / 2, -(1 + c), (1 + c) / 2]
    a2 = [1 + al, -2 * c, 1 - al]
    return (np.array(b) / a[0], np.array(a) / a[0]), (np.array(b2) / a2[0], np.array(a2) / a2[0])


def lufs(x, fs=FS):
    (b1, a1), (b2, a2) = _k_filters(fs)
    y = sps.lfilter(b2, a2, sps.lfilter(b1, a1, x, axis=0), axis=0)
    blk, hop = int(0.4 * fs), int(0.1 * fs)
    if len(y) < blk:
        return -np.inf
    z = np.array([np.mean(y[i:i + blk] ** 2, axis=0).sum() for i in range(0, len(y) - blk + 1, hop)])
    l = -0.691 + 10 * np.log10(np.maximum(z, 1e-20))
    z = z[l > -70]
    if not len(z):
        return -np.inf
    rel = -0.691 + 10 * np.log10(z.mean()) - 10
    l = -0.691 + 10 * np.log10(z)
    return float(-0.691 + 10 * np.log10(z[l > rel].mean()))


def true_peak_db(x):
    up = sps.resample_poly(x, 4, 1, axis=0)
    return float(db(np.max(np.abs(up))))


# ----------------------------------------------------------------------------
# Señal de programa sintética (proxy musical reproducible)
# ----------------------------------------------------------------------------
def program_signal(seconds=20.0, fs=FS, seed=7):
    rng = np.random.default_rng(seed)
    n = int(seconds * fs)
    t = np.arange(n) / fs
    L = np.zeros(n)
    R = np.zeros(n)
    beat = 0.5

    def env(t0, dec):
        e = np.zeros(n)
        i0 = int(t0 * fs)
        m = min(n - i0, int(dec * 8 * fs))
        e[i0:i0 + m] = np.exp(-np.arange(m) / fs / dec)
        return e

    for i, tb in enumerate(np.arange(0, seconds, beat)):
        # Kick
        e = env(tb, 0.18)
        i0 = int(tb * fs)
        tt = np.clip(t - tb, 0, None)
        f = 50 + 70 * np.exp(-tt / 0.03)
        ph = 2 * np.pi * np.cumsum(f) / fs
        k = 0.9 * np.sin(ph) * e
        k[:i0] = 0
        L += k
        R += k
        # Snare en 2 y 4
        if i % 2 == 1:
            e = env(tb, 0.12)
            nz = sps.lfilter(*sps.butter(2, [200, 8000], "band", fs=fs), rng.standard_normal(n))
            s = (0.35 * nz + 0.3 * np.sin(2 * np.pi * 185 * t)) * e
            L += s
            R += 0.9 * s
        # Hi-hats en corcheas
        for off in (0, beat / 2):
            e = env(tb + off, 0.03)
            hh = sps.lfilter(*sps.butter(2, 7000, "high", fs=fs), rng.standard_normal(n)) * e * 0.25
            L += 0.7 * hh
            R += 0.3 * hh
    # Bajo (diente de sierra limitado en banda), notas por compás
    notes = [55.0, 65.41, 73.42, 49.0]
    bass = np.zeros(n)
    for j, f0 in enumerate(notes * int(np.ceil(seconds / 8))):
        a, b = int(j * 2.0 * fs), min(n, int((j + 1) * 2.0 * fs))
        if a >= n:
            break
        tt = t[a:b]
        bass[a:b] = sum(np.sin(2 * np.pi * f0 * h * tt) / h for h in range(1, 12))
    bass = sps.lfilter(*sps.butter(2, 400, fs=fs), bass) * 0.35
    L += bass
    R += bass
    # Pad estéreo (desafinación distinta por canal -> contenido Side)
    for f0 in (220.0, 277.18, 329.63, 440.0):
        L += 0.06 * np.sin(2 * np.pi * f0 * 1.003 * t)
        R += 0.06 * np.sin(2 * np.pi * f0 * 0.997 * t + 1.0)
    # "Voz": diente de sierra con vibrato + formantes, centrada
    vib = 220 * (1 + 0.01 * np.sin(2 * np.pi * 5.5 * t))
    saw = 2 * ((np.cumsum(vib) / fs) % 1.0) - 1
    voc = sum(sps.lfilter(*sps.butter(2, [fc * 0.85, fc * 1.15], "band", fs=fs), saw) * g
              for fc, g in ((700, 1.0), (1200, 0.5), (2600, 0.3)))
    voc *= 0.5 * (0.6 + 0.4 * np.sin(2 * np.pi * 0.25 * t) ** 2)
    L += voc
    R += voc
    x = np.stack([L, R], axis=1)
    return x / np.max(np.abs(x)) * 10 ** (-1 / 20)  # pico -1 dBFS (master "dinámico")


def loud_master(x, target_lufs=-9.0, ceiling_db=-0.3):
    """Simula un master moderno 'loudness war': ganancia + limitación brickwall."""
    ceil = 10 ** (ceiling_db / 20)
    g = 1.0
    for _ in range(12):
        y = np.tanh(x * g / ceil) * ceil
        d = target_lufs - lufs(y)
        if abs(d) < 0.1:
            break
        g *= 10 ** (d / 20)
    return y


# ----------------------------------------------------------------------------
# T0 / T1  Respuesta en frecuencia
# ----------------------------------------------------------------------------
def transfer(x, y, fs=FS, nper=16384):
    f, pxy = sps.csd(x, y, fs=fs, nperseg=nper)
    _, pxx = sps.welch(x, fs=fs, nperseg=nper)
    return f, pxy / pxx


def t1_frequency_response():
    print("T1 respuesta en frecuencia…")
    n = FS * 8
    wn = RNG.standard_normal(n)
    res = {}
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    # (a) perfiles a bajo nivel (-40 dBFS RMS, zona lineal)
    lvl = 10 ** (-40 / 20)
    for p in PRESETS:
        y, info = run(stereo(wn * lvl), p)
        f, H = transfer(wn * lvl, y[:, 0])
        m = db(H)
        axes[0].semilogx(f[1:], m[1:], label=p)
        res[p] = {
            "params": info["params"],
            "gain_db@40Hz": float(np.interp(40, f, m)),
            "gain_db@100Hz": float(np.interp(100, f, m)),
            "gain_db@1kHz": float(np.interp(1000, f, m)),
            "gain_db@5kHz": float(np.interp(5000, f, m)),
            "gain_db@10kHz": float(np.interp(10000, f, m)),
            "gain_db@16kHz": float(np.interp(16000, f, m)),
        }
    # T0: validación del low-shelf aislado frente a teoría
    from math import pi, sin, cos, sqrt
    sr, f0, S, G = FS, 85.0, 0.75, 6.0
    A = 10 ** (G / 40)
    w0 = 2 * pi * f0 / sr
    al = sin(w0) / 2 * sqrt((A + 1 / A) * (1 / S - 1) + 2)
    c = cos(w0)
    b = [A * ((A + 1) - (A - 1) * c + 2 * sqrt(A) * al), 2 * A * ((A - 1) - (A + 1) * c),
         A * ((A + 1) - (A - 1) * c - 2 * sqrt(A) * al)]
    a = [(A + 1) + (A - 1) * c + 2 * sqrt(A) * al, -2 * ((A - 1) + (A + 1) * c),
         (A + 1) + (A - 1) * c - 2 * sqrt(A) * al]
    y, _ = run(stereo(wn * lvl), "Manual", [G, f0, 0, 3500, 100, 0])
    f, H = transfer(wn * lvl, y[:, 0])
    _, Ht = sps.freqz(b, a, worN=f, fs=sr)
    band = (f > 20) & (f < 18000)
    err = np.max(np.abs(db(H[band]) - db(Ht[band])))
    RESULTS["T0_lowshelf_validation"] = {"max_abs_error_db_20Hz_18kHz": float(err), "gain_db": G, "f0": f0}
    axes[0].semilogx(f[1:], db(Ht[1:]), "k--", lw=1, label="Teoría RBJ (6 dB @85 Hz)")
    axes[0].set(title="Respuesta a -40 dBFS (lineal) por perfil", xlabel="Hz", ylabel="dB", xlim=(20, 20000))
    axes[0].grid(True, which="both", alpha=.3)
    axes[0].legend()
    # (b) dependencia del nivel (perfil Manual por defecto)
    for L in (-40, -20, -12, -6):
        y, _ = run(stereo(wn * 10 ** (L / 20)), "Manual")
        f, H = transfer(wn * 10 ** (L / 20), y[:, 0])
        axes[1].semilogx(f[1:], db(H[1:]), label=f"{L} dBFS RMS")
        res.setdefault("Manual_level_dependence", {})[f"{L}dBFS"] = {
            "gain_db@100Hz": float(np.interp(100, f, db(H))),
            "gain_db@1kHz": float(np.interp(1000, f, db(H))),
            "gain_db@10kHz": float(np.interp(10000, f, db(H))),
        }
    axes[1].set(title="Manual (defecto): ganancia vs nivel de entrada", xlabel="Hz", ylabel="dB", xlim=(20, 20000))
    axes[1].grid(True, which="both", alpha=.3)
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(OUT / "t1_frequency_response.png", dpi=110)
    plt.close(fig)
    RESULTS["T1_frequency_response"] = res


# ----------------------------------------------------------------------------
# T2  THD / THD+N
# ----------------------------------------------------------------------------
def thd_metrics(y, f0, fs=FS, nh=10):
    n = len(y)
    w = sps.windows.blackmanharris(n)
    Y = np.abs(np.fft.rfft(y * w)) ** 2
    k0 = int(round(f0 * n / fs))
    span = 6

    def pwr(k):
        return Y[max(k - span, 0):k + span + 1].sum()

    fund = pwr(k0)
    harm = sum(pwr(k0 * h) for h in range(2, nh + 1) if k0 * h + span < len(Y))
    mask = np.ones(len(Y), bool)
    mask[:20] = False  # DC
    mask[max(k0 - span, 0):k0 + span + 1] = False
    total_nf = Y[mask].sum()
    return 10 * np.log10(harm / fund + 1e-30), 10 * np.log10(total_nf / fund + 1e-30)


def t2_thd():
    print("T2 THD vs nivel…")
    n = 1 << 16
    pad = FS // 2
    levels = np.arange(-40, 0.1, 2)
    res = {}
    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    for fi, ftarget in enumerate((100, 1000, 6000)):
        f0 = coherent_freq(ftarget, n)
        t = np.arange(n + pad) / FS
        for label, preset, manual in (("Manual (defecto)", "Manual", None),
                                      ("Rock / Metal", "Rock / Metal", None),
                                      ("Solo limitador", *BYPASS)):
            thd, thdn = [], []
            for L in levels:
                x = 10 ** (L / 20) * np.sin(2 * np.pi * f0 * t)
                y, _ = run(stereo(x), preset, manual)
                a, b = thd_metrics(y[pad:, 0], f0)
                thd.append(a)
                thdn.append(b)
            key = f"{ftarget}Hz/{label}"
            res[key] = {f"{int(L)}dBFS": {"thd_db": round(a, 1), "thdn_db": round(b, 1)}
                        for L, a, b in zip(levels, thd, thdn) if int(L) in (-40, -20, -12, -6, -3, -1, 0)}
            if ftarget in (100, 1000):
                ax[0 if ftarget == 1000 else 1].plot(levels, thdn, label=label)
    for a, title in zip(ax, ("THD+N @ 1 kHz", "THD+N @ 100 Hz")):
        a.axhline(-40, color="r", ls=":", lw=1, label="-40 dB (1 %)")
        a.axhline(-60, color="g", ls=":", lw=1, label="-60 dB (0.1 %)")
        a.set(title=title, xlabel="Nivel de pico de entrada (dBFS)", ylabel="THD+N (dB rel. fundamental)")
        a.grid(alpha=.3)
        a.legend()
    fig.tight_layout()
    fig.savefig(OUT / "t2_thd_vs_level.png", dpi=110)
    plt.close(fig)
    RESULTS["T2_thd"] = res


# ----------------------------------------------------------------------------
# T3  Aliasing
# ----------------------------------------------------------------------------
def spurious_inharmonic(y, f0, fs=FS):
    """Energía fuera de f0 y sus armónicos (bajo Nyquist) -> aliasing + ruido."""
    n = len(y)
    w = sps.windows.blackmanharris(n)
    Y = np.abs(np.fft.rfft(y * w)) ** 2
    k0 = int(round(f0 * n / fs))
    span = 6
    mask = np.ones(len(Y), bool)
    mask[:20] = False
    h = 1
    while k0 * h < len(Y):
        mask[max(k0 * h - span, 0):k0 * h + span + 1] = False
        h += 1
    fund = Y[max(k0 - span, 0):k0 + span + 1].sum()
    worst = np.max(Y[mask]) / fund
    return 10 * np.log10(Y[mask].sum() / fund + 1e-30), 10 * np.log10(worst + 1e-30), Y / fund


def t3_aliasing():
    print("T3 aliasing…")
    n = 1 << 16
    pad = FS // 2
    t = np.arange(n + pad) / FS
    res = {}
    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    freqs = [1000, 2000, 3000, 5000, 7000, 9000, 11000, 13000, 15000]
    for label, preset, manual, L in (("Manual defecto, -6 dBFS", "Manual", None, -6),
                                     ("Harmonics 100 %, -6 dBFS", "Manual", [3, 85, 100, 3500, 110, 20], -6),
                                     ("Solo limitador, -0.5 dBFS", *BYPASS, -0.5)):
        tot = []
        for ft in freqs:
            f0 = coherent_freq(ft, n)
            y, _ = run(stereo(10 ** (L / 20) * np.sin(2 * np.pi * f0 * t)), preset, manual)
            a, worst, _ = spurious_inharmonic(y[pad:, 0], f0)
            tot.append(a)
            res.setdefault(label, {})[f"{ft}Hz"] = {"inharmonic_total_db": round(a, 1), "worst_spur_db": round(worst, 1)}
        ax[1].plot(freqs, tot, "o-", label=label)
    ax[1].set(title="Energía espuria inarmónica (aliasing) vs frecuencia", xlabel="Hz",
              ylabel="dB rel. fundamental")
    ax[1].grid(alpha=.3)
    ax[1].legend()
    # Espectro ejemplo: 9 kHz con harmonics 100 %
    f0 = coherent_freq(9000, n)
    y, _ = run(stereo(10 ** (-6 / 20) * np.sin(2 * np.pi * f0 * t)), "Manual", [3, 85, 100, 3500, 110, 20])
    _, _, Yn = spurious_inharmonic(y[pad:, 0], f0)
    fr = np.fft.rfftfreq(n, 1 / FS)
    ax[0].plot(fr, 10 * np.log10(Yn + 1e-30), lw=.6)
    for h in (3, 5, 7):
        fa = abs(((h * f0 + FS / 2) % FS) - FS / 2)
        ax[0].annotate(f"alias {h}ª", (fa, -40), color="r", fontsize=8)
    ax[0].set(title=f"Espectro: seno {f0:.0f} Hz, -6 dBFS, Harmonics 100 %", xlabel="Hz", ylabel="dB rel. fund.",
              ylim=(-160, 5))
    ax[0].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(OUT / "t3_aliasing.png", dpi=110)
    plt.close(fig)
    RESULTS["T3_aliasing"] = res


# ----------------------------------------------------------------------------
# T4  IMD
# ----------------------------------------------------------------------------
def t4_imd():
    print("T4 IMD…")
    n = 1 << 16
    pad = FS // 2
    t = np.arange(n + pad) / FS
    res = {}
    f1, f2 = coherent_freq(60, n), coherent_freq(7000, n)
    df = f1
    fc1, fc2 = coherent_freq(19000, n), coherent_freq(20000, n)
    for label, preset, manual in (("Manual (defecto)", "Manual", None), ("Rock / Metal", "Rock / Metal", None),
                                  ("Solo limitador", *BYPASS)):
        for L in (-12, -6, -1):
            pk = 10 ** (L / 20)
            x = pk * (0.8 * np.sin(2 * np.pi * f1 * t) + 0.2 * np.sin(2 * np.pi * f2 * t))
            y, _ = run(stereo(x), preset, manual)
            Y = np.abs(np.fft.rfft(y[pad:, 0] * sps.windows.blackmanharris(n))) ** 2
            k = lambda f: int(round(f * n / FS))  # noqa: E731
            p = lambda f: Y[k(f) - 6:k(f) + 7].sum()  # noqa: E731
            side = sum(p(f2 + m * df) + p(f2 - m * df) for m in (1, 2, 3))
            smpte = 10 * np.log10(side / p(f2) + 1e-30)
            x2 = pk * 0.5 * (np.sin(2 * np.pi * fc1 * t) + np.sin(2 * np.pi * fc2 * t))
            y2, _ = run(stereo(x2), preset, manual)
            Y2 = np.abs(np.fft.rfft(y2[pad:, 0] * sps.windows.blackmanharris(n))) ** 2
            p2 = lambda f: Y2[k(f) - 6:k(f) + 7].sum()  # noqa: E731
            ccif = 10 * np.log10(p2(fc2 - fc1) / (p2(fc1) + p2(fc2)) + 1e-30)
            res.setdefault(label, {})[f"{L}dBFS"] = {"smpte_imd_db": round(smpte, 1), "ccif_d2_db": round(ccif, 1)}
    RESULTS["T4_imd"] = res


# ----------------------------------------------------------------------------
# T5 / T6  Limitador, picos y sonoridad
# ----------------------------------------------------------------------------
def t5_t6_loudness(music: dict):
    print("T5/T6 limitador y sonoridad…")
    res5, res6 = {}, {}
    # Curva estática del limitador (seno 1 kHz, sin otros efectos)
    n = FS
    t = np.arange(n) / FS
    lv = np.arange(-12, 6.01, 0.25)
    outpk = []
    for L in lv:
        y, _ = run(stereo(10 ** (L / 20) * np.sin(2 * np.pi * 997 * t)), *BYPASS)
        outpk.append(db(np.max(np.abs(y[FS // 4:, 0]))))
    fig, ax = plt.subplots(1, 3, figsize=(18, 5))
    ax[0].plot(lv, outpk, label="Salida")
    ax[0].plot(lv, lv, "k:", label="Unidad")
    ax[0].axhline(db(0.85), color="r", ls="--", lw=1, label="Umbral 0.85 (-1.41 dBFS)")
    ax[0].set(title="Curva estática del soft limiter", xlabel="Pico entrada (dBFS)", ylabel="Pico salida (dBFS)")
    ax[0].grid(alpha=.3)
    ax[0].legend()

    sources = {
        "Ruido rosa -20 dBFS RMS": stereo(pink_noise(FS * 15) * 0.1) * np.array([1, 1]),
        "Programa dinámico (pico -1 dBFS)": program_signal(),
    }
    sources["Programa master fuerte (-9 LUFS)"] = loud_master(sources["Programa dinámico (pico -1 dBFS)"])
    sources.update(music)
    bars = {}
    for sname, x in sources.items():
        base_l = lufs(x)
        row = {"input_lufs": round(base_l, 2), "input_true_peak_dbtp": round(true_peak_db(x), 2),
               "input_crest_db": round(float(db(np.max(np.abs(x))) - db(rms(x))), 2)}
        for p in PRESETS:
            y, _ = run(x, p)
            ly = lufs(y)
            above = float(np.mean(np.abs(y) > 0.85) * 100)
            row[p] = {
                "delta_lufs": round(ly - base_l, 2),
                "out_true_peak_dbtp": round(true_peak_db(y), 2),
                "out_sample_peak_dbfs": round(float(db(np.max(np.abs(y)))), 2),
                "pct_samples_in_limiter": round(above, 3),
                "crest_db": round(float(db(np.max(np.abs(y))) - db(rms(y))), 2),
                "plr_db": round(true_peak_db(y) - ly, 2),
            }
            bars.setdefault(p, []).append(ly - base_l)
        res6[sname] = row
    names = list(sources)
    w = 0.2
    for i, p in enumerate(PRESETS):
        ax[1].bar(np.arange(len(names)) + i * w, bars[p], w, label=p)
    ax[1].set_xticks(np.arange(len(names)) + 1.5 * w)
    ax[1].set_xticklabels([s[:28] for s in names], rotation=15, fontsize=8)
    ax[1].axhline(0.5, color="r", ls=":", lw=1, label="JND sonoridad ≈ 0.5–1 dB")
    ax[1].set(title="Cambio de sonoridad integrada (ΔLUFS)", ylabel="dB")
    ax[1].grid(alpha=.3, axis="y")
    ax[1].legend(fontsize=8)
    # Distribución de muestras en zona de limitación para master fuerte
    x = sources["Programa master fuerte (-9 LUFS)"]
    y, _ = run(x, "Rock / Metal")
    ax[2].hist(np.abs(x[:, 0]), bins=200, alpha=.5, log=True, label="Entrada")
    ax[2].hist(np.abs(y[:, 0]), bins=200, alpha=.5, log=True, label="Salida Rock / Metal")
    ax[2].axvline(0.85, color="r", ls="--", lw=1)
    ax[2].set(title="Master fuerte: histograma |muestra|", xlabel="|x|")
    ax[2].legend()
    fig.tight_layout()
    fig.savefig(OUT / "t5_t6_limiter_loudness.png", dpi=110)
    plt.close(fig)
    res5["static_curve"] = {f"{L:+.0f}dBFS_in": round(float(o), 2) for L, o in zip(lv, outpk) if L in (-6, -3, -1.5, -1, 0, 3, 6)}
    RESULTS["T5_limiter"] = res5
    RESULTS["T6_loudness"] = res6
    return sources


# ----------------------------------------------------------------------------
# T7  Dinámica (tone burst)
# ----------------------------------------------------------------------------
def t7_dynamics():
    print("T7 dinámica…")
    n = int(FS * 1.5)
    t = np.arange(n) / FS
    a = np.where((t > 0.5) & (t < 1.0), 10 ** (-6 / 20), 10 ** (-26 / 20))
    x = a * np.sin(2 * np.pi * 1000 * t)
    fig, ax = plt.subplots(figsize=(10, 4.5))
    res = {}
    for label, manual in (("Drive 20 %", [0, 85, 0, 3500, 100, 20]), ("Drive 100 %", [0, 85, 0, 3500, 100, 100])):
        y, _ = run(stereo(x), "Manual", manual)
        env_in = np.abs(sps.hilbert(x))
        env_out = np.abs(sps.hilbert(y[:, 0]))
        g = db(env_out / np.maximum(env_in, 1e-9))
        gs = sps.medfilt(g, 101)
        ax.plot(t, gs, label=label)
        res[label] = {"gain_quiet_db": round(float(np.median(g[int(.3 * FS):int(.45 * FS)])), 2),
                      "gain_loud_db": round(float(np.median(g[int(.8 * FS):int(.95 * FS)])), 2),
                      "overshoot_after_attack_db": round(float(np.max(gs[int(.5 * FS):int(.55 * FS)])), 2),
                      "gain_10ms_after_release_db": round(float(gs[int(1.01 * FS)]), 2)}
    ax.set(title="Ganancia aplicada por Punch ante tone-burst 1 kHz (-26 → -6 → -26 dBFS)", xlabel="s",
           ylabel="Ganancia (dB)")
    ax.grid(alpha=.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "t7_punch_burst.png", dpi=110)
    plt.close(fig)
    RESULTS["T7_dynamics"] = res


# ----------------------------------------------------------------------------
# T8  Estéreo
# ----------------------------------------------------------------------------
def band_corr(y, fs=FS):
    edges = [20, 60, 120, 250, 500, 1000, 2000, 4000, 8000, 16000]
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sos = sps.butter(4, [lo, hi], "band", fs=fs, output="sos")
        b = sps.sosfilt(sos, y, axis=0)[fs // 2:]
        out.append(float(np.corrcoef(b[:, 0], b[:, 1])[0, 1]))
    centers = [np.sqrt(a * b) for a, b in zip(edges[:-1], edges[1:])]
    return centers, out


def t8_stereo():
    print("T8 estéreo…")
    n = FS * 10
    a, b, c = pink_noise(n), pink_noise(n), pink_noise(n)
    # Entrada con correlación ~0.6 (típica de mezclas)
    x = 0.1 * np.stack([a + 0.6 * b, a + 0.6 * c], axis=1) / 1.2
    res = {}
    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    cen, cin = band_corr(x)
    ax[0].semilogx(cen, cin, "k--o", label="Entrada")
    for p in PRESETS + ["Width 150 %"]:
        y, _ = run(x, "Manual", [0, 85, 0, 3500, 150, 0]) if p == "Width 150 %" else run(x, p)
        cen, co = band_corr(y)
        ax[0].semilogx(cen, co, "-o", label=p)
        m = 0.5 * (y[:, 0] + y[:, 1])
        s = 0.5 * (y[:, 0] - y[:, 1])
        res[p] = {"corr_broadband": round(float(np.corrcoef(y[FS:, 0], y[FS:, 1])[0, 1]), 3),
                  "corr_20_60Hz": round(co[0], 3), "corr_60_120Hz": round(co[1], 3),
                  "side_to_mid_db": round(float(db(rms(s)) - db(rms(m))), 2),
                  "mono_fold_loss_db": round(float(db(rms(m)) - db(rms(y) )), 2)}
    res["Entrada"] = {"corr_broadband": round(float(np.corrcoef(x[:, 0], x[:, 1])[0, 1]), 3),
                      "side_to_mid_db": round(float(db(rms(0.5 * (x[:, 0] - x[:, 1]))) - db(rms(0.5 * (x[:, 0] + x[:, 1])))), 2)}
    ax[0].set(title="Correlación inter-canal por banda", xlabel="Hz", ylabel="ρ", ylim=(0, 1.05))
    ax[0].grid(alpha=.3, which="both")
    ax[0].legend(fontsize=8)
    # Width vs correlación y pérdida mono
    ws = np.arange(0, 151, 10)
    cs, ml = [], []
    for wv in ws:
        y, _ = run(x, "Manual", [0, 85, 0, 3500, wv, 0])
        cs.append(np.corrcoef(y[:, 0], y[:, 1])[0, 1])
        ml.append(db(rms(0.5 * (y[:, 0] + y[:, 1]))) - db(rms(y)))
    ax[1].plot(ws, cs, "o-", label="ρ banda ancha")
    ax2 = ax[1].twinx()
    ax2.plot(ws, ml, "s-", color="C3", label="Nivel mono − estéreo (dB)")
    ax[1].set(title="Efecto de Stereo Width", xlabel="Width (%)", ylabel="ρ")
    ax2.set_ylabel("dB")
    ax[1].grid(alpha=.3)
    ax[1].legend(loc="lower left")
    ax2.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "t8_stereo.png", dpi=110)
    plt.close(fig)
    RESULTS["T8_stereo"] = res


# ----------------------------------------------------------------------------
# T9  Robustez   /  T10 rendimiento
# ----------------------------------------------------------------------------
def t9_robustness():
    print("T9 robustez…")
    res = {}
    n = FS * 2
    # Silencio
    y, _ = run(np.zeros((n, 2)), "Rock / Metal")
    res["silence_max_abs_out"] = float(np.max(np.abs(y)))
    # DC
    y, _ = run(np.full((n, 2), 0.25), "Manual")
    res["dc_in_0.25_out_dc_final"] = round(float(np.mean(y[-FS // 2:, 0])), 4)
    # NaN / Inf: una muestra inválida seguida de señal limpia
    for bad in ("nan", "inf"):
        x = 0.1 * stereo(np.sin(2 * np.pi * 440 * np.arange(n) / FS))
        x[1000, 0] = float(bad)
        y, _ = run(x, "Manual")
        res[f"{bad}_poisons_output"] = bool(not np.isfinite(y[-FS:, :]).all())
        res[f"{bad}_nonfinite_samples_out"] = int((~np.isfinite(y)).sum())
    # Denormales: rendimiento con señal ~1e-38 vs señal normal
    tiny = np.full((FS * 20, 2), 1e-38)
    _, ti = run(tiny, "Manual")
    norm = 0.1 * RNG.standard_normal((FS * 20, 2))
    _, tn = run(norm, "Manual")
    res["denormal_slowdown_x"] = round(tn["realtime_x"] / ti["realtime_x"], 2)
    # Independencia del tamaño de bloque
    x = program_signal(5)
    y1, _ = run(x, "Rock / Metal", block=64)
    y2, _ = run(x, "Rock / Metal", block=4096)
    res["block_size_max_diff"] = float(np.max(np.abs(y1 - y2)))
    # Consistencia entre sample rates: ganancia @100 Hz y @10 kHz deben coincidir
    sr_res = {}
    for fs in (44100, 48000, 96000, 192000):
        wn = RNG.standard_normal(fs * 4) * 0.01
        y, _ = run(stereo(wn), "Manual", fs=fs)
        f, H = transfer(wn, y[:, 0], fs=fs)
        sr_res[str(fs)] = {k: round(float(np.interp(v, f, db(H))), 2) for k, v in
                           (("100Hz", 100), ("1kHz", 1000), ("10kHz", 10000))}
    res["sample_rate_consistency"] = sr_res
    RESULTS["T9_robustness"] = res
    # T10
    x = 0.3 * RNG.standard_normal((FS * 60, 2))
    _, info = run(x, "Rock / Metal")
    RESULTS["T10_performance"] = {"native_realtime_x": round(info["realtime_x"], 1),
                                  "note": "Nativo (aarch64). En WASM/Extism esperar ~1.5–3x más lento."}


# ----------------------------------------------------------------------------
def load_music(paths):
    music = {}
    for p in paths:
        try:
            raw = subprocess.run(["ffmpeg", "-v", "error", "-i", p, "-f", "f32le", "-ac", "2", "-ar", str(FS), "-"],
                                 capture_output=True, check=True).stdout
            x = np.frombuffer(raw, dtype="<f4").reshape(-1, 2).astype(np.float64)
            music[f"Música: {Path(p).stem[:30]}"] = x
        except Exception as e:  # noqa: BLE001
            print(f"  ! no se pudo decodificar {p}: {e}", file=sys.stderr)
    return music


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--music", nargs="*", default=[])
    ap.add_argument("--only", nargs="*", default=[])
    args = ap.parse_args()
    if not ANALYZER.exists():
        sys.exit("Compila primero: (cd tools/analyzer && cargo build --release)")
    music = load_music(args.music)
    tests = {"t1": t1_frequency_response, "t2": t2_thd, "t3": t3_aliasing, "t4": t4_imd,
             "t5": lambda: t5_t6_loudness(music), "t7": t7_dynamics, "t8": t8_stereo, "t9": t9_robustness}
    for k, fn in tests.items():
        if not args.only or k in args.only:
            fn()
    (OUT / "results.json").write_text(json.dumps(RESULTS, indent=2, ensure_ascii=False))
    print(json.dumps(RESULTS, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
