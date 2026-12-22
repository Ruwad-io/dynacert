//! An unobserved three-state system and one certificate covering every readout.
use dynacert::api;
use rug::Rational as Q;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("orbit_envelope", v)
}
fn checked(v: &Value) -> Value {
    let mut r = run(v).unwrap();
    let mut d = v.clone();
    d["certificate"] = r["certificate"].clone();
    let check = run(&d).unwrap();
    r.as_object_mut().unwrap().remove("search").unwrap();
    assert_eq!(r, check);
    r
}
fn decay() -> Value {
    json!({"prior":[1,0,0],"letters":[[["1/2","1/2",0],[0,1,0],[0,0,1]]],
            "tolerance":"1/1000","readouts":[[0,1,0],[0,0,1],[-1,2,-3]]})
}
#[test]
fn the_supremum_need_not_be_attained() {
    let v = decay();
    let direct = run(&v).unwrap();
    assert!(direct["search"]["linear_programs"].as_u64().unwrap() > 0);
    let r = checked(&v);
    assert_eq!(r["verdict"], "within_tolerance", "{r}");
    let gap = api::q(&r["gap"]).unwrap();
    assert!(gap > 0 && gap <= Q::from((1, 1000)));
    let a = &r["answers"];
    assert_eq!(a[0]["upper"], "1");
    assert!(api::q(&a[0]["lower"]).unwrap() < 1);
    assert_eq!(a[1]["lower"], "0");
    assert!(api::q(&a[1]["upper"]).unwrap() <= gap);
    assert_eq!(a[2]["upper"], "2");
    let l = a[0]["word"].as_array().unwrap().len();
    assert_eq!(api::q(&a[0]["lower"]).unwrap(), Q::from(1) - (Q::from(1) >> l));
}

#[test]
fn permutations_and_ties_require_no_oscillation_loss() {
    let d = json!({"prior":["1/6","1/3","1/2"],"letters":[
        [[0,1,0],[1,0,0],[0,0,1]],[[0,1,0],[0,0,1],[1,0,0]]],
        "tolerance":0,"readouts":[[0,1,0],[0,0,1],[1,1,0],[-1,-1,-1],[2,1,-1]]});
    let r = checked(&d);
    assert_eq!(r["verdict"], "exact");
    assert_eq!(r["gap"], "0");
    assert_eq!(r["certificate"]["words"].as_array().unwrap().len(), 6);
    for (a, value) in r["answers"].as_array().unwrap().iter().zip(["1/2", "1/2", "5/6", "-1", "7/6"]) {
        assert_eq!(a["lower"], value);
        assert_eq!(a["upper"], value);
    }
}

#[test]
fn exact_switching_and_an_interior_breakpoint() {
    // The initial law and the two reset laws expose non-axis facets.
    let x = json!(["1/2", "1/2", 0]);
    let y = json!([0, "1/4", "3/4"]);
    let mut d = json!({"prior":["2/3",0,"1/3"],"letters":[[x,x,x],[y,y,y]],"tolerance":0});
    let r = checked(&d);
    assert_eq!(r["verdict"], "exact");
    assert!(r["certificate"]["grid"].as_array().unwrap().len() > 2);
    assert_eq!(r["answers"], json!([]));
    d["certificate"] = r["certificate"].clone();
    d["readouts"] = json!([[1, 0, 0], [0, 1, 0], [0, 0, 1], [2, 4, 0], [0, 0, 0]]);
    let replay = run(&d).unwrap();
    for (a, value) in replay["answers"].as_array().unwrap().iter().zip(["2/3", "1/2", "3/4", "3", "0"]) {
        assert_eq!(a["upper"], value);
        assert_eq!(a["lower"], value);
    }
    // A changed transition must be checked too.
    d["letters"][0][0] = json!([0, 1, 0]);
    assert!(run(&d).is_err());
}

#[test]
fn the_midpoint_may_be_the_only_worst_case() {
    // The orbit has only two points. Its axis-aligned outer table is
    // strictly wider at an interior switch of the two lower words.
    let l = json!(["1/2", 0, "1/2"]);
    let d = json!({"prior":[0,1,0],"letters":[[l,l,l]],"tolerance":"1/3",
        "certificate":{"words":[[],[0]],"grid":[0,1],"heights":["1/2",1,"1/2",1,1,1]},
        "readouts":[[0,"1/2",1]]});
    let r = run(&d).unwrap();
    assert_eq!(r["gap"], "1/4", "{r}");
    assert_eq!(r["gap_witness"]["middle"], "1/2");
    assert_eq!(r["answers"][0]["width"], "1/4");
    assert_eq!(r["verdict"], "within_tolerance");
}

#[test]
fn incomplete_witnesses_remain_bounds_instead_of_exact_answers() {
    let mut d = decay();
    d["certificate"] = json!({"words":[[]],"grid":[0,1],"heights":[1,1,1,1,1,1]});
    let r = run(&d).unwrap();
    assert_eq!(r["verdict"], "bounded");
    assert_eq!(r["gap"], "1");
    assert_eq!(r["answers"][0]["lower"], "0");
    d["certificate"]["heights"][1] = json!("99999999999999999/100000000000000000");
    assert!(run(&d).is_err());
    d["certificate"]["heights"][1] = json!(1);
    d["certificate"]["heights"][0] = json!("1/2");
    assert!(run(&d).is_err());
}

#[test]
fn malformed_certificates_are_rejected() {
    let mut d = decay();
    let r = run(&d).unwrap();
    for (key, value) in [
        ("words", json!([])),
        ("words", json!([[1]])),
        ("heights", json!([])),
        ("grid", json!([0, "1/2", "1/2", 1])),
        ("grid", json!([0, "1/4"])),
        ("grid", json!([0, 2, 1])),
        ("grid", json!([])),
        ("search", json!(true)),
    ] {
        d["certificate"] = r["certificate"].clone();
        d["certificate"][key] = value;
        assert!(run(&d).is_err());
    }
    d = decay();
    d["letters"][0][1] = json!([0, 2, -1]);
    assert!(run(&d).is_err());
    d = decay();
    d["letters"][0][0] = json!(["1/2", 0, 0]);
    assert!(run(&d).is_err());
    d = decay();
    d["readouts"] = json!([[1, 2]]);
    assert!(run(&d).is_err());
}

#[test]
fn no_letters_and_signed_queries() {
    let d = json!({"prior":["3/4",0,"1/4"],"letters":[],"tolerance":0,
      "readouts":[[-1,-4,-1],[0,1,"-1/3"]]});
    let r = checked(&d);
    assert_eq!(r["gap"], "0");
    assert_eq!(r["answers"][0]["lower"], "-1");
    assert_eq!(r["answers"][1]["upper"], "-1/12");
}

#[test]
fn all_pairs_of_deterministic_letters_agree_with_explicit_closure() {
    // All laws have integer numerators with denominator six. This reference
    // calculation keeps the entire orbit, including interior points.
    let functions: Vec<[usize; 3]> = (0..27).map(|k| [k % 3, k / 3 % 3, k / 9]).collect();
    let f = [[2, -3, 5], [2, 1, 0], [1, 2, 2], [-2, 4, -1], [1, 3, 7], [5, 0, 3]];
    for (i, a) in functions.iter().enumerate() {
        for b in &functions[i..] {
            let mut laws = vec![[1, 2, 3]];
            let mut cursor = 0;
            while cursor < laws.len() {
                for action in [a, b] {
                    let mut q = [0; 3];
                    for j in 0..3 {
                        q[action[j]] += laws[cursor][j];
                    }
                    if !laws.contains(&q) {
                        laws.push(q)
                    }
                }
                cursor += 1;
            }
            let mat = |m: &[usize; 3]| m.map(|i| [[1, 0, 0], [0, 1, 0], [0, 0, 1]][i]);
            let d = json!({"prior":["1/6","1/3","1/2"],"letters":[mat(a),mat(b)],"tolerance":0,"readouts":f});
            let r = run(&d).unwrap();
            assert_eq!(r["verdict"], "exact", "{d} -> {r}");
            assert_eq!(r["search"]["linear_programs"], 0);
            for (v, ans) in f.iter().zip(r["answers"].as_array().unwrap()) {
                let score = laws.iter().map(|p| p.iter().zip(v).map(|(x, y)| x * y).sum::<i32>()).max().unwrap();
                assert_eq!(api::q(&ans["lower"]).unwrap(), Q::from((score, 6)));
                assert_eq!(ans["lower"], ans["upper"]);
            }
        }
    }
}
