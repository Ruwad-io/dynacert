use dynacert::api;
use serde_json::{json, Value};

fn check(mut d: Value, n: usize) {
    let r = api::call("sofic_mme", &d).unwrap();
    assert_eq!(r["ergodic_mme_count"], n);
    assert_eq!(r["unique"], n == 1);
    d["task"] = json!("verify");
    d["certificate"] = r["certificate"].clone();
    assert_eq!(api::call("sofic_mme", &d).unwrap(), r);
    d["certificate"]["maximal_image_classes"] = json!([]);
    assert!(api::call("sofic_mme", &d).is_err());
}
#[test]
fn full_orbit_and_identification() {
    let mut d = json!({"task":"search","vertices":2,"relation_vertices":1,
    "source":[[0,0,0],[0,1,1],[1,1,1]],"relation":[[0,0,0,0],[0,0,1,1]]});
    check(d.clone(), 2);
    d["relation"] = json!([[0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 0, 1, 1]]);
    check(d.clone(), 1);
    d["source"] = json!([[0, 1, 0]]);
    assert!(api::call("sofic_mme", &d).is_err());
}
#[test]
fn maximal_images_and_parallel_presentations() {
    let mut d = json!({"task":"search","vertices":2,"relation_vertices":1,
        "source":[[0,0,0],[0,0,1],[1,1,2],[1,1,2]],
        "relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[0,0,3,3]]});
    check(d.clone(), 1);
    d["source"][3][2] = json!(3);
    check(d.clone(), 2);
    d["source"][2][2] = json!(0);
    d["source"][3][2] = json!(1);
    check(d, 1);
}
#[test]
fn equal_irrational_radii() {
    check(
        json!({"task":"search","vertices":4,"relation_vertices":1,
      "source":[[0,0,0],[0,1,1],[1,0,0],[2,2,2],[2,3,3],[3,2,2]],
      "relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[0,0,3,3]]}),
        2,
    );
}
#[test]
fn non_usc_with_unique_mme() {
    let d = json!({"task":"search","vertices":1,"relation_vertices":2,
        "source":[[0,0,0],[0,0,1],[0,0,2]],
        "relation":[[0,0,0,0],[0,0,1,1],[0,0,2,2],[1,1,0,0],[1,1,0,1],[1,1,1,0],[1,1,1,1]]});
    assert_eq!(api::call("sofic_usc", &d).unwrap()["upper_semicontinuous"], false);
    check(d, 1);
}
