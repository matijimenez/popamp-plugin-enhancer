use extism_pdk::*;
use popamp_plugin_api::{bytes_of, samples_of, Format, VERSION};
use std::sync::Mutex;

pub mod dsp;

use dsp::{Enhancer, Params};

static STATE: Mutex<Enhancer> = Mutex::new(Enhancer::new());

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

    Params::resolve(enabled, &preset, read_number)
}

#[plugin_fn]
pub fn api_version(_: String) -> FnResult<Json<popamp_plugin_api::Version>> {
    Ok(Json(VERSION))
}

#[plugin_fn]
pub fn reset(Json(format): Json<Format>) -> FnResult<()> {
    STATE.lock().unwrap().reset(format.rate as u32);
    Ok(())
}

#[plugin_fn]
pub fn process(block: Vec<u8>) -> FnResult<Vec<u8>> {
    let params = load_params();
    if !params.enabled {
        return Ok(block);
    }

    let mut samples = samples_of(&block);
    STATE.lock().unwrap().process(&mut samples, &params);
    Ok(bytes_of(&samples))
}
