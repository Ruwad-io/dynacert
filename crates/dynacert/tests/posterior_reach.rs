use dynacert::api::{call, q};
use serde_json::{json, Value};

fn run(d: &Value) -> Result<Value, String> {
    call("posterior_reach", d)
}
fn req(start: Value, caps: Value) -> Value {
    json!({"task":"search","start":start,"target":["1/4",4],"caps":caps})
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
fn order_and_closed_boundaries() {
    let good = replay(&req(json!(2), json!([2, 4])));
    assert_eq!(good["reachable"], true);
    assert_eq!(good["certificate"]["nodes"], json!([[2, "1", 0, 1], [1, "2", 2, 1]]));
    assert_eq!(good["left_weights"], json!(["1/2", "4/9"]));
    let bad = replay(&req(json!(2), json!([4, 2])));
    assert_eq!(bad["reachable"], false);
    assert_eq!(bad["certificate"]["gap"], "NR");
    assert_eq!(bad["distance_lower"], "1/2400");
    assert_eq!(replay(&req(json!("1/2"), json!([4, 2])))["distance_lower"], bad["distance_lower"]);
}
#[test]
fn idle_and_endpoints() {
    for x in [json!("1/4"), json!(4)] {
        assert_eq!(replay(&req(x, json!([])))["reachable"], true);
    }
    for k in [json!([]), json!([1, 1]), json!([1])] {
        assert_eq!(replay(&req(json!(1), k))["distance_lower"], "3/10");
    }
    assert_eq!(replay(&req(json!(2), json!([8])))["reachable"], true);
    assert_eq!(replay(&req(json!(2), json!(["7999/1000"])))["reachable"], false);
}
#[test]
fn reject_tampering() {
    for (caps, cert) in [
        (json!([2, 4]), json!({"gap":"RN"})),
        (json!([4, 2]), json!({"gap":"NL"})),
        (json!([4, 2]), json!({"nodes":[[1,"2",0,1]],"root":2})),
        (json!([2, 4]), json!({"nodes":[[2,"1",0,1],[2,"2",2,1]],"root":3})),
        (json!([2, 4]), json!({"nodes":[[2,"1",0,1]],"root":2})),
        (json!([2, 4]), json!({"nodes":[[1,"2",2,1]],"root":2})),
    ] {
        let mut d = req(json!(2), caps);
        d["task"] = json!("verify");
        d["certificate"] = cert;
        assert!(run(&d).is_err());
    }
    assert!(run(&req(json!(0), json!([]))).is_err());
    assert!(run(&req(json!(1), json!(["1/2"]))).is_err());
}
#[test]
fn uniform_two_steps_and_one_step_threshold() {
    for denominator in 1..=16 {
        for numerator in denominator..=4 * denominator {
            let x = json!(format!("{numerator}/{denominator}"));
            let two = replay(&req(x.clone(), json!([4, 4])));
            assert_eq!(two["reachable"], true);
            for k in [2, 4, 6, 8, 16] {
                let r = replay(&req(x.clone(), json!([k])));
                let yes = numerator == 4 * denominator || k * denominator >= 4 * numerator;
                assert_eq!(r["reachable"], yes);
                assert_eq!(q(&r["distance_lower"]).unwrap() > 0, !yes);
            }
        }
    }
}
