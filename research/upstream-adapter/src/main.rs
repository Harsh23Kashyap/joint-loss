//! Original adapter: execute pinned PPVM loss/reset APIs without truncation.
use ppvm_pauli_sum::prelude::*;
use serde_json::{Value, json};
use std::{env, fs};

type Lossy = PauliSum<
    config::indexmap::ByteFxHashF64<1, NoStrategy, LossyPauliWord<[u8; 1], fxhash::FxBuildHasher>>,
>;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    let cases: Vec<Value> = serde_json::from_str(&fs::read_to_string(&args[1])?)?;
    let mut output = Vec::with_capacity(cases.len());
    for case in cases {
        let p = std::array::from_fn(|i| case["p"][i].as_f64().unwrap());
        let operations = case["operations"].as_array().unwrap();
        let mut observables = serde_json::Map::new();
        for a in ['I', 'X', 'Y', 'Z', 'L'] {
            for b in ['I', 'X', 'Y', 'Z', 'L'] {
                let word = format!("{a}{b}");
                let mut sum: Lossy = Lossy::builder().n_qubits(2).build();
                sum += (word.as_str(), 1.0);
                for op in operations.iter().rev() {
                    match op.as_str().unwrap() {
                        "loss" => sum.correlated_loss_channel(0, 1, p),
                        "reset0" => sum.reset_loss_channel(0),
                        "reset1" => sum.reset_loss_channel(1),
                        _ => return Err("Unexpected sealed operation".into()),
                    }
                }
                let mut terms: Vec<(String, f64)> =
                    sum.iter().map(|(k, v)| (k.to_string(), *v)).collect();
                terms.sort_by(|a, b| a.0.cmp(&b.0));
                observables.insert(word, json!(terms));
            }
        }
        output.push(json!({"id":case["id"], "observables":observables}));
    }
    fs::write(&args[2], serde_json::to_string(&output)? + "\n")?;
    Ok(())
}
