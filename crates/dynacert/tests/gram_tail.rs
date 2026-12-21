use dynacert::api::{call, q};
use serde_json::{json, Value};

fn req(d: u32, n: u64) -> Value {
    json!({"task":"search","contract":"attained","twice_power":d,"prefix":n,"scale_squared":1,"tolerance":"1/100"})
}
fn run(d: &Value) -> Result<Value, String> {
    call("gram_tail", d)
}
fn replay(d: &Value) -> Value {
    let r = run(d).unwrap();
    let mut v = d.clone();
    v["task"] = json!("verify");
    v["certificate"] = r["certificate"].clone();
    assert_eq!(run(&v).unwrap(), r);
    r
}
#[test]
fn three_regimes() {
    let a = replay(&req(1, 1000));
    assert_eq!(a["certificate"]["lower"], "1");
    assert_eq!(a["verdict"], "insufficient");
    let critical = replay(&req(2, 0));
    assert_eq!(critical, replay(&req(2, 1 << 50)));
    let c = &critical["certificate"];
    assert!(q(&c["lower"]).unwrap() > q(&json!("62/100")).unwrap());
    assert!(q(&c["upper"]).unwrap() < q(&json!("63/100")).unwrap());
    assert_eq!(replay(&req(3, 10000))["verdict"], "insufficient");
    assert_eq!(replay(&req(3, 1 << 21))["verdict"], "sufficient");
}
#[test]
fn upper_only_and_closed_threshold() {
    let mut d = req(1, 1);
    d["contract"] = json!("dominated");
    assert_eq!(replay(&d)["verdict"], "undetermined");
    d["twice_power"] = json!(3);
    let r = replay(&d);
    assert_eq!(r["certificate"]["lower"], "0");
    d["tolerance"] = r["certificate"]["upper"].clone();
    assert_eq!(replay(&d)["verdict"], "sufficient");
    let mut t = req(3, 128);
    t["tolerance"] = replay(&t)["certificate"]["lower"].clone();
    assert_eq!(replay(&t)["verdict"], "undetermined");
}
#[test]
fn odd_even_and_limits() {
    for d in [3, 4, 7, 32, 127, 128] {
        let mut last = q(&json!(1)).unwrap();
        for n in [0, 1, 16, 1024, 1 << 50] {
            let r = replay(&req(d, n));
            let x = q(&r["certificate"]["upper"]).unwrap();
            assert!(x <= last);
            assert!(q(&r["certificate"]["lower"]).unwrap() <= x);
            last = x;
        }
    }
}
#[test]
fn rejects_bad_inputs_and_claims() {
    for (field, val) in
        [("twice_power", 0), ("twice_power", 129), ("prefix", -1), ("scale_squared", 0), ("tolerance", 2), ("extra", 1)]
    {
        let mut d = req(3, 3);
        d[field] = json!(val);
        assert!(run(&d).is_err());
    }
    for key in ["upper", "lower", "index"] {
        let mut d = req(3, 16);
        let r = run(&d).unwrap();
        d["task"] = json!("verify");
        d["certificate"] = r["certificate"].clone();
        d["certificate"][key] = json!("0");
        assert!(run(&d).is_err());
    }
}
