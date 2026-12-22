use dynacert::api;
use serde_json::{json, Value};

fn checked(value: &Value) -> Value {
    let report = api::call("moment_contact", value).unwrap();
    let mut again = value.clone();
    again["certificate"] = report["certificate"].clone();
    assert_eq!(report, api::call("moment_contact", &again).unwrap());
    report
}

#[test]
fn the_same_real_contact_can_be_impossible_at_a_given_mass() {
    let mut p = json!({"vectors":[[2],[-3]]});
    assert_eq!(checked(&p)["outcome"], "contact");
    p["total"] = json!(4);
    let no = checked(&p);
    assert_eq!(no["verdict"], "false");
    assert_eq!(no["outcome"], "congruence");
    assert_eq!(no["certificate"], json!({"weights":["1"],"modulus":"5"}));
    p["total"] = json!("5");
    let yes = checked(&p);
    assert_eq!(
        yes,
        json!({"verdict":"proved","outcome":"integer_contact","total":"5",
           "support_bound":7,"support":2,"within_bound":true,
           "certificate":{"counts":[[0,"3"],[1,"2"]]}})
    );
    p["total"] = json!("50000000000000000000000000000000000000000");
    assert_eq!(checked(&p)["certificate"]["counts"][1][1], "20000000000000000000000000000000000000000");
}

#[test]
fn exact_replay_even_when_the_proposer_cannot_conclude() {
    let mut p = json!({"vectors":[[-2],[1],[2]],"total":3});
    assert_eq!(api::call("moment_contact", &p).unwrap()["verdict"], "not_concluded");
    p["certificate"] = json!({"counts":[[0,1],[1,2]]});
    assert_eq!(checked(&p)["outcome"], "integer_contact");

    // Neither individual column is constant mod 2. Their sum is.
    let p = json!({"vectors":[[-1,0],[1,0],[0,1],[0,-1]],"total":7,
            "certificate":{"weights":[1,1],"modulus":2}});
    assert_eq!(checked(&p)["outcome"], "congruence");
    let p = json!({"vectors":[[1,-1],[2,1]],"total":7,"certificate":{"weights":["1/3",0]}});
    assert_eq!(checked(&p)["outcome"], "separated");

    // Dense certificates are legal. The bound is on the existence of
    // a shorter certificate, not on all possible representations.
    let p = json!({"vectors":[[0],[0],[0],[0]],"total":4,
        "certificate":{"counts":[[0,1],[1,1],[2,1],[3,1]]}});
    let dense = checked(&p);
    assert_eq!(dense["within_bound"], false);
    assert_eq!(dense["support_bound"], 3);
    let p = json!({"vectors":[[],[],[],[]],"total":4});
    assert_eq!(checked(&p)["within_bound"], true);
}

#[test]
fn real_margin_and_integer_replay_are_distinct() {
    let p = json!({"vectors":[[1,0],[0,2],[-3,-4]],"total":6});
    assert_eq!(checked(&p)["certificate"], json!({"counts":[[0,"3"],[1,"2"],[2,"1"]]}));
    let p = json!({"vectors":[[1,1],[2,-1]],"total":6});
    assert_eq!(checked(&p)["outcome"], "separated");
    let p = json!({"vectors":[[1],["99999999999999999999999999999999999999"]],"total":1,
                 "certificate":{"weights":[1]}});
    assert_eq!(checked(&p)["support_bound"], 1);
}

#[test]
fn invalid_inputs_and_witnesses_are_refused() {
    for p in [
        json!({"vectors":[["1/2"]],"total":1}),
        json!({"vectors":[[1]],"total":0}),
        json!({"vectors":[[1]],"total":"-1"}),
        json!({"vectors":[[1]],"total":null}),
        json!({"vectors":[[1]],"total":"1/2"}),
        json!({"vectors":[[1]],"total":1,"other":true}),
    ] {
        assert!(api::call("moment_contact", &p).is_err());
    }
    let mut p = json!({"vectors":[[2],[-3]],"total":5});
    for c in [
        Value::Null,
        json!({"law":[1,0],"weights":[0]}),
        json!({"counts":[]}),
        json!({"counts":[[0,1],[1,4]]}),
        json!({"counts":[[0,6],[1,4]]}),
        json!({"counts":[[1,2],[0,3]]}),
        json!({"counts":[[0,2],[0,3]]}),
        json!({"counts":[[0,0],[1,2]]}),
        json!({"counts":[[0,"1/2"]]}),
        json!({"counts":[[0,3],[2,2]]}),
        json!({"counts":[[0,3],[1,2]],"weights":[0]}),
        json!({"weights":[0]}),
        json!({"weights":[1]}),
        json!({"weights":[-1]}),
        json!({"weights":[1],"modulus":5}),
        json!({"weights":[1],"modulus":3}),
        json!({"weights":[1],"modulus":1}),
        json!({"weights":["1/3"],"modulus":2}),
    ] {
        p["certificate"] = c;
        assert!(api::call("moment_contact", &p).is_err(), "{p}");
    }
}

#[test]
fn all_small_pairs_and_positive_masses() {
    for a in -8..=8 {
        for b in -8..=8 {
            for n in 1..=24 {
                let p = json!({"vectors":[[a],[b]],"total":n});
                let r = checked(&p);
                let exists = (0..=n).any(|x| a * x + b * (n - x) == 0);
                assert_eq!(r["verdict"], if exists { "proved" } else { "false" }, "{p}");
                if exists {
                    assert_eq!(r["within_bound"], true);
                }
            }
        }
    }
}
