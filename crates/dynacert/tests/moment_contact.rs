use dynacert::api;
use rug::Rational as Q;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("moment_contact", v)
}

fn replay(mut x: Value, defect: &str) -> Value {
    let a = run(&x).unwrap();
    assert_eq!(a["verdict"], "proved", "{x}");
    assert_eq!(a["defect"], defect, "{x}");
    assert_eq!(a["outcome"], if defect == "0" { "contact" } else { "separated" });
    x["certificate"] = a["certificate"].clone();
    assert_eq!(run(&x).unwrap(), a);
    a
}

#[test]
fn norm_and_separator_are_both_attained() {
    let ans = replay(json!({"vectors":[[1,1],[2,-1]]}), "3/2");
    assert_eq!(ans["moments"], json!(["3/2", "0"]));
    assert_eq!(ans["certificate"], json!({"law":["1/2","1/2"],"weights":["1","1/2"]}));
    replay(json!({"vectors":[[1,1],[2,-1],[5,1],["7/2",0]]}), "3/2");
    replay(json!({"vectors":[["-3/7",1,3]]}), "31/7");
    replay(json!({"vectors":[[],[],[]]}), "0");
    replay(json!({"vectors":[[0,0],[1,-1]]}), "0");
}

#[test]
fn common_law_can_require_every_row() {
    let x = json!({"vectors":[[1,0],[0,2],[-3,-4]]});
    let ans = replay(x, "0");
    assert_eq!(ans["certificate"]["law"], json!(["1/2", "1/3", "1/6"]));
    assert_eq!(ans["moments"], json!(["0", "0"]));
}

#[test]
fn affine_recovery_beyond_rounding_denominators() {
    // The unique barycentric coordinates have denominators > 2^40.
    let ans = replay(json!({"vectors":[[1,0],[0,1],["-10000000000000001/10000000000000000",-1]]}), "0");
    assert_eq!(ans["certificate"]["law"][0], "10000000000000001/30000000000000001");
    let ans = replay(
        json!({"vectors":[[1,1],["20000000000000001/10000000000000000",-1],[5,0]]}),
        "30000000000000001/20000000000000000",
    );
    assert_eq!(ans["certificate"]["weights"][1], "10000000000000001/20000000000000000");
}

#[test]
fn subnormal_gaps_survive_exact_replay() {
    let tiny = format!("1/1{}", "0".repeat(500));
    replay(json!({"vectors":[[1],[tiny],["1/3"]]}), &tiny);
    replay(json!({"vectors":[[-1],["-1/3"],[format!("-{tiny}")]]}), &tiny);
    replay(json!({"vectors":[[-1],[tiny],[2]]}), "0");
    replay(json!({"vectors":[[-1,tiny],[1,tiny]]}), &tiny);
    replay(
        json!({"vectors":[[-1,tiny],[1,tiny],[0,1]],
        "certificate":{"weights":[0,1],"law":["1/2","1/2",0]}}),
        &tiny,
    );
    let lie = json!({"vectors":[[-1,tiny],[1,tiny]],"certificate":{"weights":[0,0],"law":["1/2","1/2"]}});
    assert!(run(&lie).is_err());
}

fn brute(a: &[i32], b: &[i32]) -> Q {
    let mut trial = vec![Q::new(), 1.into()];
    for (&x, &y) in a.iter().zip(b) {
        if x * y < 0 {
            trial.push(Q::from((x, x - y)));
        }
    }
    trial
        .into_iter()
        .map(|t| a.iter().zip(b).map(|(&x, &y)| (t.clone() * (y - x) + x).abs()).fold(Q::new(), |s, q| s + q))
        .min()
        .unwrap()
}

#[test]
fn every_small_segment_agrees_with_breakpoint_enumeration() {
    for (d, r) in [(2, 2), (3, 1)] {
        let base: i32 = 2 * r + 1;
        for mut i in 0..base.pow(2 * d) {
            let mut row = || {
                (0..d)
                    .map(|_| {
                        let x = i % base - r;
                        i /= base;
                        x
                    })
                    .collect::<Vec<i32>>()
            };
            let a = row();
            let b = row();
            replay(json!({"vectors":[a,b]}), &brute(&a, &b).to_string());
        }
    }
}

#[test]
fn all_two_by_two_signs_with_visible_or_hidden_labels() {
    for mask in 0..16 {
        let table: Vec<String> =
            (0..2).map(|i| (0..2).map(|j| if mask >> (2 * i + j) & 1 == 1 { '-' } else { '+' }).collect()).collect();
        let hidden = json!({"signs":table,"left":[[1],[1]],"right":[[1],[1]]});
        replay(hidden, if mask == 0 || mask == 15 { "1" } else { "0" });
        let visible = json!({"signs":table,"left":[[1,0],[0,1]],"right":[[1,0],[0,1]]});
        replay(visible, "1");
    }
}

#[test]
fn products_match_explicit_vectors_in_row_major_order() {
    let x = json!({"signs":["+-","--"], "left":[["1/2",2],[1,0]],"right":[[1,2],[-1,0]]});
    let z = json!({"vectors":[["1/2",1,2,4],["1/2",0,2,0],[-1,-2,0,0],[1,0,0,0]]});
    let ans = run(&x).unwrap();
    assert_eq!(ans["verdict"], "proved");
    let mut replay_on_rows = z;
    replay_on_rows["certificate"] = ans["certificate"].clone();
    assert_eq!(run(&replay_on_rows).unwrap(), ans);
    replay(json!({"signs":["+-"],"left":[[]],"right":[[1],[2]]}), "0");
}

#[test]
fn optimality_tensorizes_and_adds() {
    // All four products of the two rows in the first test.
    replay(json!({"vectors":[[1,1,1,1],[2,-1,2,-1],[2,2,-1,-1],[4,-2,-2,1]]}), "9/4");
    replay(json!({"vectors":[[1,1,1,1],[1,1,2,-1],[2,-1,1,1],[2,-1,2,-1]]}), "3");
    replay(json!({"vectors":[[1,1],[-1,-1],[2,-1],[-2,1]]}), "0");
}

#[test]
fn bounds_or_bad_inputs_never_count_as_an_optimum() {
    for x in [
        json!({}),
        json!({"vectors":[]}),
        json!({"vectors":[[1],[1,2]]}),
        json!({"vectors":[[1.2]]}),
        json!({"vectors":[["1/0"]]}),
        json!({"vectors":[[1]],"field":"unused"}),
        json!({"vectors":[[1]],"signs":["+"]}),
        json!({"signs":["+x"],"left":[[1]],"right":[[1],[1]]}),
        json!({"signs":["+","++"],"left":[[1],[2]],"right":[[1]]}),
        json!({"signs":["+"],"left":[[1],[2]],"right":[[1]]}),
        json!({"signs":["+"],"left":[[1]],"right":[[1],[2]]}),
        json!({"vectors":[[1]],"certificate":null}),
    ] {
        assert!(run(&x).is_err(), "{x}");
    }
    for c in [
        json!({"law":[1,0],"weights":[1,0]}),
        json!({"law":[-1,2],"weights":[1,0]}),
        json!({"law":[1,1],"weights":[1,0]}),
        json!({"law":[1],"weights":[1,0]}),
        json!({"law":[1,0],"weights":[2,0]}),
        json!({"law":[1,0],"weights":[1]}),
        json!({"law":["1/2","1/2"],"weights":[1,"1/2"],"gap":0}),
        json!({"law":["1/2","1/2"],"weights":[1,"-1/2"]}),
    ] {
        assert!(run(&json!({"vectors":[[1,1],[2,-1]],"certificate":c})).is_err(), "{c}");
    }
}
