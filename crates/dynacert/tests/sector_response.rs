use dynacert::api::call;
use serde_json::{json, Value};

fn test(mut d: Value, outcome: &str) {
    let r = call("sector_response", &d).unwrap();
    assert_eq!(r["verdict"], outcome, "{r}");
    d["certificate"] = r["certificate"].clone();
    d["task"] = json!("verify");
    assert_eq!(call("sector_response", &d).unwrap(), r);
    d["certificate"]["ratio"] = json!(-1);
    assert!(call("sector_response", &d).is_err());
}
#[test]
fn bracket() {
    let mut d = json!({"task":"search","original":"76/1000","added":"62/1000","coupling":"37/1000","force_squared":"557/1000","radius":"968503/100000"});
    test(d.clone(), "below");
    d["radius"] = json!("968502/100000");
    test(d.clone(), "above");
    d["coupling"] = json!(1);
    assert!(call("sector_response", &d).is_err());
}
#[test]
fn three_real_roots_and_exact_contact() {
    let mut d = json!({"task":"search","original":1,"added":9,"coupling":1,"force_squared":1,"radius":2});
    test(d.clone(), "below");
    // t=1 is optimal for a=2,b=4,c=1. J^2=32 makes R=1.
    d["original"] = json!(2);
    d["added"] = json!(4);
    d["radius"] = json!(1);
    d["force_squared"] = json!(32);
    test(d, "inconclusive");
}
