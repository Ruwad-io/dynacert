use dynacert::api::call;
use serde_json::{json, Value};

fn example() -> Value {
    // a=2+cos t, psi=a sin t. A second ambient frequency is redundant.
    json!({"omega":[[1],[1]],"speed":[[[0,0],2,0],[[1,0],"1/2",0],[[-1,0],"1/2",0]],
      "observable":[[[1,0],0,-1],[[-1,0],0,1],[[2,0],0,"-1/4"],[[-2,0],0,"1/4"]]})
}
fn replay(d: &Value) -> Value {
    let mut input = d.clone();
    let r = call("torus_contact", d).unwrap();
    input["witness"] = r["witness"].clone();
    assert_eq!(r, call("torus_contact", &input).unwrap());
    r
}
#[test]
fn same_speed_opposite_contact_decisions() {
    let mut d = example();
    let r = replay(&d);
    assert_eq!(r["active_rank"], 1);
    assert_eq!(r["flow_rank"], 1);
    assert_eq!(r["status"], "contact");
    assert_eq!(r["value"], "0");
    assert_eq!(r["degree"], "1");
    assert_eq!(r["witness"], json!([[[-1, 0], "0", "-1/2"], [[1, 0], "0", "1/2"]]));
    d["observable"] = json!([[[1, 0], 0, "1/2"], [[-1, 0], 0, "-1/2"]]);
    let r = replay(&d);
    assert_eq!(r["status"], "limit_only");
    assert_eq!(r["obstruction"]["reason"], "nonpositive_leader");
}
#[test]
fn do_not_turn_resonance_into_nonattainment() {
    let mut d = example();
    d["speed"] = json!([[[0, 0], 1, 0]]);
    d["observable"] = json!([[[1, -1], 1, 0], [[-1, 1], 1, 0]]);
    let r = replay(&d);
    assert_eq!(r["status"], "no_constant_residual");
    assert_eq!(r["obstruction"]["reason"], "resonance");
    d["omega"] = json!([[1, 0], [0, 1]]);
    assert_eq!(replay(&d)["status"], "contact");
    d["observable"] = json!([[[0, 0], 7, 0]]);
    let r = replay(&d);
    assert_eq!(r["value"], "7");
    assert_eq!(r["degree"], "0");
}
#[test]
fn negative_certificate_with_forced_pair_and_residual() {
    let mut d = example();
    d["observable"][0][2] = json!(-2);
    d["observable"][1][2] = json!(2);
    let r = replay(&d);
    assert_eq!(r["status"], "limit_only");
    assert_eq!(r["witness"].as_array().unwrap().len(), 2);
    d["witness"] = json!([]);
    assert!(call("torus_contact", &d).is_err());
}
#[test]
fn reject_invalid_speeds_complex_inputs_and_forbidden_witnesses() {
    let mut d = example();
    d["speed"][0][1] = json!(1);
    assert!(call("torus_contact", &d).is_err());
    d = example();
    d["observable"][0][2] = json!(0);
    assert!(call("torus_contact", &d).is_err());
    d = example();
    d["witness"] = json!([[[0, 0], 1, 0]]);
    assert!(call("torus_contact", &d).is_err());
    d["witness"] = json!([[[1, -1], 1, 0], [[-1, 1], 1, 0]]);
    assert!(call("torus_contact", &d).is_err());
}
