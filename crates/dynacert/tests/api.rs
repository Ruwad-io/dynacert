//! Single JSON API (src/api.rs): unknown commands and unreadable inputs are refused; one real case (param_range).
//! The binaries (dynacert-degenerate, dynacert-dulac, dynacert-param-range, dynacert-slice) give identical outputs before and after going through api.rs.
mod common;
use serde_json::json;

#[test]
fn unknown_command_refused() {
    assert!(common::call("unknown", &json!({})).is_err());
}

#[test]
fn list_both_cover_commands() {
    for name in ["learning_cover", "poly_cover"] {
        assert_eq!(dynacert::api::COMMANDS.iter().filter(|&&c| c == name).count(), 1);
        assert!(!dynacert::api::call(name, &json!({})).unwrap_err().starts_with("unknown command"));
    }
}

#[test]
fn unreadable_input_refused() {
    assert!(common::call("dulac", &json!({"m": 0})).is_err());
    assert!(common::call("verify", &json!({})).is_err());
}

#[test]
fn real_param_range() {
    let Some(path) = common::data_root("hilbert16-murs-g/cert/entree_c1.json") else { return };
    let d: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let r = common::call("param_range", &d).unwrap();
    assert_eq!(r["ok"], json!(true));
}
