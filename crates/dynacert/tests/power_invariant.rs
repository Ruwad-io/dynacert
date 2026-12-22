//! Signed membership, autonomous reduction and transport by exact products.
use dynacert::api;
use rug::{ops::Pow, Rational as Q};
use serde_json::{json, Value};

#[path = "common/power.rs"]
mod power;
use power::{base, lift, mixture, point};

fn run(v: &Value) -> Result<Value, String> {
    api::call("power_invariant", v)
}
fn checked(v: &Value) -> Value {
    let r = run(v).unwrap();
    let mut d = v.clone();
    if d["task"] == "member" {
        d["ticket"] = r["ticket"].clone();
    } else {
        d["task"] = json!("check");
        d.as_object_mut().unwrap().remove("lemma");
        d["certificate"] = r["certificate"].clone();
    }
    assert_eq!(r, run(&d).unwrap());
    r
}
fn rule() -> Value {
    json!({"threshold":"1/4","exponent":26})
}
fn member(x: Value) -> Value {
    json!({"task":"member","lemma":rule(),"point":x})
}

#[test]
fn learns_hidden_fibres_and_parameters_from_the_actions() {
    let a = checked(&base());
    assert_eq!(a["verdict"], "exact");
    assert_eq!(a["certificate"]["lemma"], rule());
    assert_eq!(a["forces_integers_at_3_4"], true);
    let s = [2, 2, 3, 1, 3, 0, 0, 3, 3, 1];
    let mut v = lift(&base(), &s);
    v["letters"].as_array_mut().unwrap().reverse();
    let b = checked(&v);
    assert_eq!(b["verdict"], "exact");
    assert_eq!(b["certificate"]["lemma"], a["certificate"]["lemma"]);
    assert_eq!(b["certificate"]["labels"], json!(s));
    // One row now sends mass to a different physical class.
    v["letters"][0][1].as_array_mut().unwrap().swap(1, 5);
    assert_eq!(run(&v).unwrap()["verdict"], "unknown");
    v["task"] = json!("check");
    v["certificate"] = b["certificate"].clone();
    assert!(run(&v).is_err());
}

#[test]
fn transfer_can_keep_or_lose_the_lower_bound() {
    let mut v = base();
    let x = v["letters"].as_array_mut().unwrap().remove(2);
    assert_eq!(run(&v).unwrap()["verdict"], "unknown");
    v["task"] = json!("reuse");
    v["lemma"] = rule();
    let exact = checked(&v);
    assert_eq!(exact["verdict"], "exact");
    assert_eq!(exact["forces_integers_at_3_4"], false);
    // Mix X and Y, independently of the current hidden state.
    let y = v["letters"].as_array_mut().unwrap().pop().unwrap();
    let mix = mixture(&x, &y);
    v["letters"].as_array_mut().unwrap().push(mix);
    let r = checked(&v);
    assert_eq!(r["verdict"], "bounded");
    assert_eq!(r["upper"], "1/4");
    assert!(["1/3", "2/3"].contains(&r["certificate"]["actions"][2]["weight"].as_str().unwrap()));
    v.as_object_mut().unwrap().remove("lemma");
    v["task"] = json!("check");
    v["certificate"] = r["certificate"].clone();
    v["certificate"]["actions"][2]["weight"] = json!("1/2");
    assert!(run(&v).is_err());
    v["certificate"] = r["certificate"].clone();
    v["letters"][2][3] = x[3].clone();
    assert!(run(&v).is_err(), "a state-dependent mixture must not pass");
}

#[test]
fn agrees_with_the_boundary_and_rejection_examples_in_lean() {
    let z = Q::new();
    let v = Q::from((3, 1u64 << 53));
    let w = Q::from((3, 1u64 << 27));
    let u = Q::from((1, 1u64 << 26));
    let t = Q::from((1, 4));
    let cases = [
        (json!([0, 0, 0, 1]), true, [0, 0, 0]),
        (json!([0, 0, 0, 0]), false, [0, 0, 0]),
        (point(t.clone(), z.clone(), z.clone()), false, [0, 0, 0]),
        (point(z.clone(), z.clone(), u.clone() / 4), true, [1, 0, 0]),
        (point(Q::from((1, 1024)), z.clone(), Q::from((1, 512))), true, [0, 0, 1]),
        (point(Q::from((1, 1024)), t.clone() - Q::from((1, 512)), Q::from((1, 512))), false, [0, 0, 1]),
        (point((Q::from(1) - &v) / 1024, z.clone(), (Q::from(1) - &w) / 1024), true, [0, 0, 0]),
        (point((Q::from(1) - &v) / 16, v.clone() / 16, z.clone()), true, [1, 1, 0]),
        (point(t.clone() - v.clone() / 32u32, v.clone() / 32, u * 3u32 / 16), true, [1, 2, 0]),
        (point(t - v.clone() / 32u32, v / 32, z), false, [1, 2, 0]),
    ];
    for (x, inside, ticket) in cases {
        let mut d = member(x);
        let r = checked(&d);
        assert_eq!(r["ticket"], json!(ticket));
        assert_eq!(r["verdict"], if inside { "inside" } else { "outside" });
        for i in 0..3 {
            d["ticket"] = r["ticket"].clone();
            d["ticket"][i] = json!(ticket[i] + 1);
            assert!(run(&d).is_err());
        }
    }
}

#[test]
fn unbounded_family_and_large_indices_without_subdivision() {
    for n in [2u32, 3, 4, 7, 9, 16, 19, 32, 55, 120] {
        let c = Q::from((1, 1u64 << 26)).pow(n) / 4u32;
        let y = point(Q::new(), Q::new(), c);
        let v = checked(&member(y));
        assert_eq!(v["ticket"][0], n);
        assert_eq!(v["verdict"], "inside");
    }
    let mut bad = member(json!([0, 0, 0, 1]));
    bad["ticket"] = json!([0, 0, u32::MAX]);
    assert!(run(&bad).is_err());
    bad.as_object_mut().unwrap().remove("ticket");
    for n in [0, 25, 1025] {
        bad["lemma"]["exponent"] = json!(n);
        assert!(run(&bad).is_err());
    }
    bad["lemma"] = json!({"exponent":28,"threshold":"1/8"});
    assert!(run(&bad).is_err(), "the normalized bound must be checked too");
    bad["lemma"]["exponent"] = json!(30);
    assert_eq!(checked(&bad)["verdict"], "inside");
}

#[test]
fn malformed_statements_and_proofs_are_rejected() {
    let mut d = base();
    let r = checked(&d);
    d["task"] = json!("check");
    d["certificate"] = r["certificate"].clone();
    for (path, val) in [
        ("/certificate/labels/1", json!(0)),
        ("/certificate/labels/0", json!(4)),
        ("/certificate/actions/0/left", json!("Y")),
        ("/certificate/actions/0/right", json!("a")),
        ("/certificate/actions/0/weight", json!("-1/1000")),
        ("/certificate/ticket/0", json!(1)),
        ("/certificate/lemma/threshold", json!("3/8")),
        ("/certificate/lemma/exponent", json!(27)),
        ("/accepting", json!([0, 0])),
        ("/prior", json!([0, 1, 0, 0])),
        ("/letters/1/1", json!([0, 1, 1, 0])),
    ] {
        let mut bad = d.clone();
        *bad.pointer_mut(path).unwrap() = val;
        assert!(run(&bad).is_err(), "accepted mutation at {path}");
    }
}

#[test]
fn export_is_a_statement_and_never_uses_unparsed_expressions() {
    let mut d = base();
    d["lean"] = json!(true);
    let r = checked(&d);
    let s = r["lean"].as_str().unwrap();
    for needle in ["import PowerExport", "decide +kernel", "theorem exact_result", "theorem forced"] {
        assert!(s.contains(needle));
    }
    for needle in ["sorry", "native_decide", "axiom ", "admit"] {
        assert!(!s.contains(needle));
    }
    d["lean"] = json!("true");
    assert!(run(&d).is_err());
    d["lean"] = json!(true);
    d["task"] = json!("check");
    d["certificate"] = r["certificate"].clone();
    d["certificate"]["actions"][0]["weight"] = json!("0\n#eval 0");
    assert!(run(&d).is_err());
    let mut bad = member(json!([0, 0, 0, 0]));
    bad["lean"] = json!(true);
    assert!(checked(&bad)["lean"].as_str().unwrap().contains("∉ Exact.certified"));
    bad["point"][0] = json!("0 + 0");
    assert!(run(&bad).is_err());
}
