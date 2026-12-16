//! The Subshape plugin for SolidCraft: naval architecture of submerged craft (AUVs, ROVs,
//! submarines). See the Subshape specification and README.md.
//!
//! The WIT bindings and the host layer come from marinekit (crate `marinekit-host`).
//!
//! Entries (phase S0c, the skeleton):
//! - `about`: a design note with the Subshape and marinekit versions. The analysis entries come
//!   in phase S1 (`myring-hull`, `fins`, `sub-role`, `water`, `sub-hydro`, `sub-depth`).

pub use marinekit_host::{craft, exports};
pub use marinekit_host::{frame, host, invalid, units};

use craft::plugin::types::PluginError;
use exports::craft::plugin::entry::Guest;
use serde_json::{Value, json};

/// The first words of the note of `about`.
pub const ABOUT: &str = "Subshape: about";

struct Plugin;

impl Guest for Plugin {
    fn execute(entry: String, params: String) -> Result<String, PluginError> {
        let p: Value = serde_json::from_str(&params).map_err(|e| invalid("params", e))?;
        let result = match entry.as_str() {
            "about" => about(&p)?,
            _ => return Err(invalid("entry", format!("no entry `{entry}`"))),
        };
        Ok(result.to_string())
    }
}

impl exports::craft::plugin::dialog_provider::Guest for Plugin {
    fn update_fields(_entry: String, _values: String) -> Result<String, PluginError> {
        Ok("{}".into())
    }
}

marinekit_host::export!(Plugin with_types_in marinekit_host);

/// The text of the `about` note.
pub fn about_text() -> String {
    format!("{ABOUT}\nSubshape {} (plugin for submerged craft)\nShared code: marinekit (host layer)\n\
             The analyses come in the next releases. See the README of loganrf/subshape.",
            env!("CARGO_PKG_VERSION"))
}

fn about(p: &Value) -> Result<Value, PluginError> {
    let text = about_text();
    if p["note"].as_bool().unwrap_or(true) {
        let notes = host::call("note.list", json!({}))?;
        let old = notes["notes"].as_array().into_iter().flatten()
            .find(|n| n["text"].as_str().is_some_and(|t| t.starts_with(ABOUT)))
            .map(|n| n["id"].clone());
        match old {
            Some(id) => host::call("note.update", json!({"note": id, "text": text, "hidden": false}))?,
            None => host::call("note.add", json!({"anchor": [0.0, 0.0, 0.0], "text": text}))?,
        };
    }
    Ok(json!({"version": env!("CARGO_PKG_VERSION"), "text": text}))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn about_text_names_the_version() {
        assert!(about_text().starts_with(ABOUT));
        assert!(about_text().contains(env!("CARGO_PKG_VERSION")));
    }
}
