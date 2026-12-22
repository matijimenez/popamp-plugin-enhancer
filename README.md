# Audio Enhancer DSP — Plugin para Popamp

[![Release](https://github.com/matijimenez/popamp-plugin-enhancer/actions/workflows/release.yml/badge.svg)](https://github.com/matijimenez/popamp-plugin-enhancer/actions/workflows/release.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Plugin DSP para [Popamp](https://github.com/popamp) escrito en **Rust** y compilado a **WebAssembly** (`wasm32-unknown-unknown`) sobre [Extism](https://extism.org/). Aplica un **realce psicoacústico de graves, brillo armónico, amplitud estéreo y limitador** en tiempo real sobre la señal estéreo del reproductor.

| Campo        | Valor                  |
| ------------ | ---------------------- |
| `id`         | `enhancer`             |
| Nombre       | Audio Enhancer DSP     |
| Versión      | `0.1.0`                |
| API Popamp   | `1.3`                  |
| Tipo         | `dsp`                  |

---

## Arquitectura de la cadena DSP

El procesamiento se realiza muestra a muestra sobre frames estéreo intercalados (`L, R`) en `f32`, en el siguiente orden:

```mermaid
flowchart LR
    IN([Entrada L/R]) --> LS["1. Low-Shelf<br/>Bass Boost"]
    LS --> EX["2. Harmonic Exciter<br/>HPF + saturación tanh"]
    EX --> MS["3. Mid/Side<br/>Stereo Widener"]
    MS --> PU["4. Punch<br/>envolvente de picos"]
    PU --> SL["5. Soft Limiter<br/>umbral 0.85"]
    SL --> OUT([Salida L/R])
```

### 1. Low-Shelf (Bass Boost)
Filtro biquad *low-shelf* (fórmulas RBJ Audio EQ Cookbook) con pendiente `S = 0.75`, ganancia `bass` (dB) y frecuencia de corte `bass_freq` (Hz). Se omite si la ganancia es ≤ 0.01 dB.

### 2. Harmonic Exciter
Se extrae la banda alta con un biquad *high-pass* (Q = 0.707) a `exciter_freq`; esa banda se satura con `tanh(x · 2.4)` para generar armónicos y se suma a la señal original con una mezcla de `harmonics% × 0.35` (máx. 35 %).

### 3. Mid/Side Stereo Widener
Codificación M/S: `M = (L+R)/2`, `S = (L−R)/2 · width%/100`, y decodificación `L = M+S`, `R = M−S`. 100 % = neutro, < 100 % estrecha (0 % = mono), > 100 % ensancha (hasta 150 %).

### 4. Punch & 5. Soft Limiter
- **Punch / Compresión:** un seguidor de envolvente de picos (ataque 5 ms, release 80 ms) controla una ganancia `1 + drive% × 0.35 × (1 − env)`: realza el material de menor nivel y los ataques sin empujar los picos ya altos (máx. +35 %).
- **Soft Limiter:** siempre activo a la salida. Lineal hasta `|x| = 0.85`; por encima comprime suavemente con `tanh` hacia 1.0, evitando el *clipping* digital.

Los coeficientes de los biquads se recalculan solo cuando cambian la frecuencia de muestreo o los parámetros relevantes, y los estados de filtro incluyen protección contra *denormals*. La función `reset` reinicia filtros y envolvente al cambiar el formato de audio.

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
