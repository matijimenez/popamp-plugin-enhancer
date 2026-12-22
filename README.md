# Audio Enhancer DSP — Plugin para Popamp

[![Release](https://github.com/matijimenez/popamp-plugin-enhancer/actions/workflows/release.yml/badge.svg)](https://github.com/matijimenez/popamp-plugin-enhancer/actions/workflows/release.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Plugin DSP para [Popamp](https://github.com/popamp) escrito en **Rust** y compilado a **WebAssembly** (`wasm32-unknown-unknown`) sobre [Extism](https://extism.org/). Aplica un **realce psicoacústico de graves, brillo armónico, amplitud estéreo y limitador** en tiempo real sobre la señal estéreo del reproductor.

| Campo        | Valor                  |
| ------------ | ---------------------- |
| `id`         | `enhancer`             |
| Nombre       | Audio Enhancer DSP     |
| Versión      | `0.2.0`                |
| API Popamp   | `1.3`                  |
| Tipo         | `dsp`                  |

---

## Arquitectura de la cadena DSP

El procesamiento se realiza muestra a muestra sobre frames estéreo intercalados (`L, R`) en `f32`, en el siguiente orden:

```mermaid
flowchart LR
    IN([Entrada L/R]) --> DC["1. Saneamiento +<br/>HPF 10 Hz (DC)"]
    DC --> LS["2. Low-Shelf RBJ<br/>Bass Boost"]
    LS --> EX["3. Harmonic Exciter<br/>2× OS (2º+3º arm.)"]
    EX --> MS["4. Mid/Side<br/>LR4 120 Hz"]
    MS --> PU["5. Transient Shaper<br/>Punch"]
    PU --> AG["6. Auto-Gain<br/>LUFS"]
    AG --> SL["7. True-Peak Limiter<br/>1.5 ms, −1 dBTP"]
    SL --> OUT([Salida L/R])
```

### 1. Saneamiento y HPF subsónico (10 Hz)
Protege la cadena contra muestras `NaN`/`Inf` y elimina componente DC y energía subsónica mediante un filtro paso alto Butterworth de 2.º orden a 10 Hz.

### 2. Low-Shelf (Bass Boost)
Filtro biquad *low-shelf* (fórmulas RBJ Audio EQ Cookbook) con pendiente `S = 0.75`, ganancia `bass` (dB) y frecuencia de corte `bass_freq` (Hz). Se omite si la ganancia es ≤ 0.01 dB.

### 3. Harmonic Exciter (2× Oversampling)
Extrae la banda alta (`exciter_freq` – 9.5 kHz), aplica **oversampling 2×** con filtro polifásico *half-band* de 15 taps y genera armónicos de 2.º (65 %, carácter cálido) y 3.er orden (35 %, presencia) sin término lineal, minimizando el *aliasing* inarmónico y sin alterar la respuesta lineal a bajo nivel.

### 4. Mid/Side Stereo Widener (graves protegidos en mono)
Divide el canal Side con un crossover **Linkwitz-Riley de 4.º orden a 120 Hz**. Al ensanchar (`width > 100 %`), solo amplía las frecuencias por encima de 120 Hz para mantener los sub-graves centrados y compatibles con mono. Al estrechar (`width < 100 %`), estrecha todo el espectro hasta mono en 0 %.

### 5. Transient Shaper (Punch)
Doble seguidor de envolvente (rápido 2/25 ms vs. lento 35/150 ms) con zona muerta para no modular notas sostenidas. Realza únicamente los ataques y transitorios proporcionalmente a `drive`.

### 6. Compensación automática de sonoridad y 7. Limitador True-Peak
- **Auto-Gain:** compensación analítica del *low-shelf* para mantener ΔLUFS cercano a 0 dB y evitar el sesgo de volumen al comparar con bypass.
- **Limitador True-Peak:** *lookahead* de 1.5 ms con detección inter-muestra 4× (spline Catmull-Rom), ataque rápido, *release* suave de 60 ms y techo en **−1.0 dBTP**, eliminando *overs* inter-muestra y distorsión por intermodulación.

Todos los parámetros escalares se suavizan (15 ms) para evitar *zipper noise*, los estados de filtro incluyen protección contra *denormals* y la función `reset` reinicia toda la cadena al cambiar el formato de audio.

---

## Parámetros (Preferencias de Popamp)

| Clave          | Etiqueta en Preferencias   | Tipo     | Rango            | Por defecto |
| -------------- | -------------------------- | -------- | ---------------- | ----------- |
| `enabled`      | Activar procesamiento      | `bool`   | `true` / `false` | `true`      |
| `preset`       | Perfil                     | `choice` | Manual, Suave, Rock / Metal, Acústico | `Manual` |
| `bass`         | Bass Boost (dB)            | `number` | 0.0 – 12.0       | 3.0         |
| `bass_freq`    | Bass Freq (Hz)             | `number` | 40 – 180         | 85          |
| `harmonics`    | Harmonic Exciter (%)       | `number` | 0 – 100          | 25          |
| `exciter_freq` | Exciter Freq (Hz)          | `number` | 2000 – 10000     | 3500        |
| `width`        | Stereo Width (%)           | `number` | 0 – 150          | 110         |
| `drive`        | Punch / Compresión (%)     | `number` | 0 – 100          | 20          |

> Los valores fuera de rango se recortan (*clamp*) automáticamente. Con `enabled = false` el audio pasa sin modificar (*bypass*).

### Perfiles predefinidos

Cuando el **Perfil** es distinto de `Manual`, los valores del preset **sustituyen** a los deslizadores manuales:

| Perfil         | Bass (dB) | Bass Freq (Hz) | Harmonics (%) | Exciter Freq (Hz) | Width (%) | Drive (%) |
| -------------- | --------: | -------------: | ------------: | ----------------: | --------: | --------: |
| **Manual**     | *usuario* | *usuario*      | *usuario*     | *usuario*         | *usuario* | *usuario* |
| **Suave**      | 2.5       | 80             | 20            | 4500              | 108       | 15        |
| **Rock / Metal** | 4.0     | 72             | 30            | 5200              | 115       | 25        |
| **Acústico**   | 2.0       | 95             | 28            | 4000              | 112       | 10        |

---

## Instalación rápida

1. Descarga `plugin.wasm` y `plugin.toml` desde la última versión en
   **[GitHub Releases](https://github.com/matijimenez/popamp-plugin-enhancer/releases/latest)**.
2. Cópialos en la carpeta de plugins de Popamp:

| Sistema | Ruta |
| ------- | ---- |
| macOS   | `~/Library/Application Support/popamp/plugins/enhancer/` |
| Linux   | `~/.local/share/popamp/plugins/enhancer/` |

**macOS**
```bash
DEST="$HOME/Library/Application Support/popamp/plugins/enhancer"
mkdir -p "$DEST"
curl -L -o "$DEST/plugin.wasm" https://github.com/matijimenez/popamp-plugin-enhancer/releases/latest/download/plugin.wasm
curl -L -o "$DEST/plugin.toml" https://github.com/matijimenez/popamp-plugin-enhancer/releases/latest/download/plugin.toml
```

**Linux**
```bash
DEST="$HOME/.local/share/popamp/plugins/enhancer"
mkdir -p "$DEST"
curl -L -o "$DEST/plugin.wasm" https://github.com/matijimenez/popamp-plugin-enhancer/releases/latest/download/plugin.wasm
curl -L -o "$DEST/plugin.toml" https://github.com/matijimenez/popamp-plugin-enhancer/releases/latest/download/plugin.toml
```

3. Reinicia Popamp y activa **Audio Enhancer DSP** en *Preferencias → Plugins*.

---

## Compilación desde el código fuente

Requisitos: [Rust](https://rustup.rs/) estable y el target WebAssembly.

```bash
rustup target add wasm32-unknown-unknown

git clone https://github.com/matijimenez/popamp-plugin-enhancer.git
cd popamp-plugin-enhancer

cargo build --release --target wasm32-unknown-unknown
```

El binario se genera en `target/wasm32-unknown-unknown/release/popamp_plugin_enhancer.wasm`. Instálalo renombrándolo a `plugin.wasm` junto a `plugin.toml`:

```bash
DEST="$HOME/Library/Application Support/popamp/plugins/enhancer"   # Linux: ~/.local/share/popamp/plugins/enhancer
mkdir -p "$DEST"
cp target/wasm32-unknown-unknown/release/popamp_plugin_enhancer.wasm "$DEST/plugin.wasm"
cp plugin.toml "$DEST/plugin.toml"
```

### Releases automáticos

El workflow [`.github/workflows/release.yml`](.github/workflows/release.yml) se dispara al publicar un tag `v*`: compila en `--release` para `wasm32-unknown-unknown`, renombra el binario a `plugin.wasm` y crea un GitHub Release con `plugin.wasm` y `plugin.toml` adjuntos.

```bash
git tag v0.1.0
git push origin v0.1.0
```

---

## Licencia

Distribuido bajo licencia [MIT](LICENSE).
