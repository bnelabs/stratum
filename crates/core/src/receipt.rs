//! Deterministic provenance: canonical JSON digests and receipts.

use serde_json::{Map, Value};
use sha2::{Digest, Sha256};

pub fn sha256_hex(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    let digest = hasher.finalize();
    let mut out = String::with_capacity(64);
    for byte in digest {
        use std::fmt::Write;
        let _ = write!(out, "{byte:02x}");
    }
    out
}

/// Canonical form: object keys sorted, arrays in order, compact encoding.
pub fn canonical(value: &Value) -> String {
    match value {
        Value::Object(map) => {
            let mut keys: Vec<&String> = map.keys().collect();
            keys.sort();
            let mut out = String::from("{");
            for (i, key) in keys.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                out.push_str(&serde_json::to_string(key).unwrap());
                out.push(':');
                out.push_str(&canonical(&map[*key]));
            }
            out.push('}');
            out
        }
        Value::Array(items) => {
            let mut out = String::from("[");
            for (i, item) in items.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                out.push_str(&canonical(item));
            }
            out.push(']');
            out
        }
        // Floats are quantized to 12 significant digits: shortest-roundtrip
        // text is not unique across encoders (ryu vs repr tie-breaks), and a
        // digest must not depend on which spelling a writer happened to use.
        Value::Number(n) => match n.as_f64() {
            Some(f) if f == f.trunc() && f.abs() < 1e15 => format!("{}", f as i64),
            Some(f) => format!("{:.12e}", f),
            None => n.to_string(),
        },
        other => serde_json::to_string(other).unwrap_or_else(|_| "null".into()),
    }
}

pub fn digest(value: &Value) -> String {
    sha256_hex(canonical(value).as_bytes())
}

/// Stable float formatting for digests and figures (no platform drift).
pub fn fmt(value: f64) -> String {
    format!("{value:.6}")
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug)]
pub struct Receipt {
    pub id: String,
    pub engine: String,
    pub kind: String,
    pub created_utc: String,
    pub inputs_sha256: String,
    pub outputs_sha256: String,
    pub note: String,
}

pub fn make_receipt(
    id: &str,
    engine: &str,
    kind: &str,
    inputs: &Value,
    outputs: &Value,
    note: &str,
) -> Receipt {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    Receipt {
        id: id.into(),
        engine: engine.into(),
        kind: kind.into(),
        created_utc: format!("unix:{stamp}"),
        inputs_sha256: digest(inputs),
        outputs_sha256: digest(outputs),
        note: note.into(),
    }
}

/// Verify a receipt chain: recompute digests from stored payloads.
pub fn verify_receipt(receipt: &Receipt, inputs: &Value, outputs: &Value) -> Result<(), String> {
    let expect_in = digest(inputs);
    let expect_out = digest(outputs);
    if receipt.inputs_sha256 != expect_in {
        return Err(format!(
            "receipt {} inputs digest {} != recomputed {}",
            receipt.id, receipt.inputs_sha256, expect_in
        ));
    }
    if receipt.outputs_sha256 != expect_out {
        return Err(format!(
            "receipt {} outputs digest {} != recomputed {}",
            receipt.id, receipt.outputs_sha256, expect_out
        ));
    }
    Ok(())
}

pub fn sorted_map_entries(map: &Map<String, Value>) -> Vec<(String, Value)> {
    let mut entries: Vec<(String, Value)> = map
        .iter()
        .map(|(k, v)| (k.clone(), v.clone()))
        .collect();
    entries.sort_by(|a, b| a.0.cmp(&b.0));
    entries
}