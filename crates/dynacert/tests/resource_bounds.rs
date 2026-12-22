use dynacert::api::call;
use serde_json::{json, Value};

fn replay(cmd: &str, mut d: Value) -> Value {
    let r = call(cmd, &d).unwrap();
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(call(cmd, &d).unwrap(), r);
    r
}
fn bus(ps: &[usize]) -> Value {
    let sites = ps
        .iter()
        .map(|p| json!({"growth":1,"drift":1,"actuation":1,"error":1,"radius":format!("{}/2",2*p+3)}))
        .collect::<Vec<_>>();
    json!({"task":"search","sites":sites})
}
#[test]
fn deadlines_and_rejected_proofs() {
    let yes = bus(&[2, 4, 4]);
    let r = replay("bus_guard", yes.clone());
    assert_eq!(r["sufficient_bits"], json!([3, 4, 4]));
    for word in [json!([0, 1]), json!([0, 1, 2]), json!([0, 1, 0, 2, 1])] {
        let mut bad = yes.clone();
        bad["task"] = json!("verify");
        bad["certificate"] = json!({"cycle":word});
        assert!(call("bus_guard", &bad).is_err());
    }
    let mut no = bus(&[2, 3, 7]);
    let r = replay("bus_guard", no.clone());
    assert_eq!(r["verdict"], "impossible");
    no["task"] = json!("verify");
    no["certificate"] = r["certificate"].clone();
    no["certificate"]["ranks"][0][1] = json!(0);
    assert!(call("bus_guard", &no).is_err());
}
#[test]
fn exact_contact_and_growth() {
    let mut d = bus(&[2]);
    d["sites"][0]["radius"] = json!(2);
    assert_eq!(replay("bus_guard", d.clone())["deadlines"], json!([0]));
    d["sites"][0] = json!({"growth":2,"drift":1,"actuation":8,"error":1,"radius":20});
    let r = replay("bus_guard", d);
    assert_eq!(r["deadlines"], json!([1]));
    assert_eq!(r["sufficient_bits"], json!([2]));
}
fn mix() -> Value {
    json!({"task":"search","radii":[1,1,1,1],"bits":[1,1,0,0],"cap":[0,0,"27/40","27/40"],
        "prices":[1,1,1,1],"noise":["1/10","1/10",0,0],"drift":[1,1,"7/40","7/40"],
        "matrix":[[0,0,0,0],[0,0,0,0],[1,"1/2",0,0],[1,"-1/2",0,0]]})
}
#[test]
fn information_saves_energy() {
    let mut d = mix();
    let r = replay("box_power", d.clone());
    assert_eq!(r["lower_power"], "81/160");
    assert_eq!(r["verdict"], "exact");
    d["bits"][1] = json!(2);
    let r = replay("box_power", d.clone());
    assert_eq!(r["lower_power"], "729/1600");
    assert_eq!(r["verdict"], "exact");
    d["bits"][0] = json!(0);
    assert_eq!(replay("box_power", d)["cause"], "precision");
    let mut bad = mix();
    bad["cap"][2] = json!(0);
    assert_eq!(replay("box_power", bad)["cause"], "actuator");
}
#[test]
fn signed_cycle_and_forgery() {
    let mut d = json!({"task":"search","radii":[1,1,1],"bits":[1,1,1],"noise":["1/5","1/5","1/5"],
         "drift":["2/5","2/5","2/5"],"prices":[1,1,1],"cap":[1,1,1],
         "matrix":[["1/2","-1/2",0],[0,"1/2","-1/2"],["-1/2",0,"1/2"]]});
    let r = replay("box_power", d.clone());
    assert_eq!(r["upper_power"], "8/25");
    assert_eq!(r["verdict"], "exact");
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    d["certificate"]["tables"][0][0] = json!("0");
    assert!(call("box_power", &d).is_err());
}

#[test]
fn prescribed_packets_at_contact() {
    let mut d = bus(&[2, 4, 4]);
    d["packet_bits"] = json!(3);
    assert_eq!(replay("bus_guard", d.clone())["verdict"], "impossible");
    d["packet_bits"] = json!(4);
    let r = replay("bus_guard", d.clone());
    assert_eq!(r["verdict"], "feasible");
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    d["certificate"]["start"][0] = json!(0);
    assert!(call("bus_guard", &d).is_err());
    let mut e = bus(&[1]);
    e["sites"][0]["radius"] = json!(3);
    e["packet_bits"] = json!(1);
    assert_eq!(replay("bus_guard", e.clone())["certificate"]["start"], json!([1]));
    e["packet_bits"] = json!(0);
    assert_eq!(replay("bus_guard", e.clone())["verdict"], "impossible");
    e["packet_bits"] = json!(u64::MAX);
    assert_eq!(replay("bus_guard", e.clone())["verdict"], "feasible");
    e["sites"][0]["growth"] = json!(2);
    assert!(call("bus_guard", &e).is_err());
}
