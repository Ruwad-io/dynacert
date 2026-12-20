use dynacert::api;
use serde_json::json;

#[test]
fn asymmetric_chain_and_exact_json() {
    // Relative masses 1:2:4. Crossings from the left take 2 and 3 steps in expectation.
    let d = json!({"forward":["1/2","1/2"],"backward":["1/4","1/4"]});
    assert_eq!(
        api::call("birth_death", &d).unwrap(),
        json!({
            "mean_from_left":"5","mean_from_right":"16","mass_left":"1/7","mass_right":"4/7","monotone":true
        })
    );
    assert!(api::COMMANDS.contains(&"birth_death"));
}

#[test]
fn periodic_is_valid_but_not_monotone() {
    let d = json!({"forward":[1],"backward":[1]});
    let m = api::call("birth_death", &d).unwrap();
    assert_eq!(m["monotone"], false);
    assert_eq!(m["mean_from_right"], "1");
    assert_eq!(m["mass_left"], "1/2");
}

#[test]
fn reject_invalid_or_disconnected_rows() {
    for d in [
        json!({}),
        json!({"forward":[],"backward":[]}),
        json!({"forward":[1,1],"backward":[1]}),
        json!({"forward":[1,"3/4"],"backward":["1/2","1/8"]}),
        json!({"forward":[0],"backward":[1]}),
        json!({"forward":[1],"backward":[-1]}),
        json!({"forward":["2/1"],"backward":[1]}),
        json!({"forward":[1],"backward":["1/0"]}),
        json!({"forward":[0.5],"backward":[1]}),
    ] {
        assert!(api::call("birth_death", &d).is_err(), "{d}");
    }
}
