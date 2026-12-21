use dynacert::api;
use rug::Integer;
use serde_json::{json, Value};

fn run(data: &Value) -> Result<Value, String> {
    api::call("stack_trace", data)
}

fn movement(from: usize, to: usize, stack: usize, pop: usize, push: &[usize]) -> Value {
    json!({"from":from,"to":to,"stack":stack,"pop":pop,"push":push})
}

fn join(rows: &mut Vec<Value>, a: usize, b: usize) -> usize {
    rows.push(json!([a, b]));
    rows.len() - 1
}

// Generate (10)^(2^k) 1 on stack 1 by recursively expanding stack 0.
// The drain reads 1 (01)^(2^k), deliberately using a different parse.
// With corruption, just the first 0 of the second half becomes a 1.
fn example(k: usize, corrupt: bool) -> Value {
    assert!(k >= 2);
    let mut moves = vec![movement(0, 1, 0, 0, &[]), movement(1, 0, 1, 1, &[1, 0, 1])];
    let mut rows = vec![json!(0), json!(1)];
    let mut gen = join(&mut rows, 0, 1);
    for i in 1..=k {
        rows.push(json!(moves.len()));
        moves.push(movement(0, 0, 0, i, &[i - 1, i - 1]));
        let leaf = rows.len() - 1;
        let both = join(&mut rows, gen, gen);
        gen = join(&mut rows, leaf, both);
    }
    let switch = rows.len();
    rows.push(json!(moves.len()));
    moves.push(movement(0, 2, 0, k + 1, &[]));
    let build = join(&mut rows, gen, switch);
    let zero = rows.len();
    rows.push(json!(moves.len()));
    moves.push(movement(2, 2, 1, 0, &[]));
    let one = rows.len();
    rows.push(json!(moves.len()));
    moves.push(movement(2, 2, 1, 1, &[]));
    let mut drain = vec![join(&mut rows, zero, one)];
    for i in 0..k - 1 {
        drain.push(join(&mut rows, drain[i], drain[i]));
    }
    let mut second = drain[k - 1];
    if corrupt {
        second = join(&mut rows, one, one);
        for &piece in &drain[..k - 1] {
            second = join(&mut rows, second, piece);
        }
    }
    let pairs = join(&mut rows, drain[k - 1], second);
    let read = join(&mut rows, one, pairs);
    join(&mut rows, build, read);
    let steps = (Integer::from(5) << k) + 1_u32;
    let alphabet: Vec<_> = (0..k + 2).map(|i| i.to_string()).collect();
    json!({"states":["expand","write","drain","bad"],"initial":0,"bad":3,"alphabet":alphabet,
        "stacks":[[k,k+1],[1]],"moves":moves,"horizon":steps.to_string(),"certificate":rows})
}

#[test]
fn exponential_two_stack_run_and_one_incorrect_read() {
    assert!(api::COMMANDS.contains(&"stack_trace"));
    for k in [2, 3, 7, 23, 100, 257] {
        let mut d = example(k, false);
        let out = run(&d).unwrap();
        assert_eq!(out["verdict"], "proved");
        assert_eq!(out["heights"], json!(["0", "0"]));
        assert_eq!(out["state"], 2);
        assert_eq!(out["steps"], d["horizon"]);
        d["certificate"] = out["certificate"].clone();
        assert_eq!(run(&d).unwrap(), out);
        assert!(run(&example(k, true)).unwrap_err().contains("different symbol"));
    }
}

fn small() -> Value {
    json!({"states":["s","bad"],"alphabet":["a","z"],"initial":0,"bad":1,
        "stacks":[[0,1]],"moves":[movement(0,0,0,0,&[]),movement(0,1,0,1,&[])],
        "horizon":3,"certificate":[0]})
}

#[test]
fn prefix_safety_and_early_alarm() {
    let mut d = small();
    assert_eq!(run(&d).unwrap()["verdict"], "not concluded");
    d["horizon"] = json!(1);
    assert_eq!(run(&d).unwrap()["verdict"], "proved");
    d["certificate"] = json!([0, 1, [0, 1]]);
    assert!(run(&d).is_err());
    d["horizon"] = json!(99);
    let out = run(&d).unwrap();
    assert_eq!(out["verdict"], "false");
    assert_eq!(out["steps"], "2");
    d["certificate"] = json!([]);
    d["horizon"] = json!(0);
    assert_eq!(run(&d).unwrap()["verdict"], "proved");
    d["initial"] = json!(1);
    assert_eq!(run(&d).unwrap()["verdict"], "false");
}

#[test]
fn refuse_malformed_or_ambiguous_machines_and_traces() {
    for (field, v) in [
        ("initial", json!(2)),
        ("bad", json!(-1)),
        ("states", json!(["a", "a"])),
        ("horizon", json!("-1")),
        ("horizon", json!(" 7")),
        ("horizon", Value::Null),
        ("stacks", json!([])),
        ("stacks", json!([[]])),
        ("stacks", json!([[2]])),
        ("moves", json!([movement(0, 0, 0, 0, &[]), movement(0, 1, 0, 0, &[0])])),
        ("moves", json!([movement(0, 0, 0, 1, &[2])])),
        ("moves", json!([movement(1, 0, 0, 0, &[])])),
        ("certificate", json!([0, [0, 1]])),
        ("certificate", json!([0, [0, 0, 0]])),
        ("certificate", json!([0, 0])),
        ("certificate", json!([0, 1, [1, 0]])),
        ("certificate", json!([1])),
        ("certificate", json!([2])),
        ("extra", json!(true)),
    ] {
        let mut d = small();
        d[field] = v;
        assert!(run(&d).is_err(), "{d}");
    }
    let mut d = small();
    d["stacks"] = json!([[0, 1], [1]]);
    d["moves"][1]["stack"] = json!(1);
    assert!(run(&d).is_err());
}

fn all_words(max: usize) -> Vec<Vec<usize>> {
    (0..=max).flat_map(|len| (0..1 << len).map(move |bits| (0..len).map(|i| (bits >> i) & 1).collect())).collect()
}

fn search_replay(d: &Value) -> Value {
    let result = run(d).unwrap();
    let mut again = d.clone();
    again.as_object_mut().unwrap().remove("max_phrases");
    again["certificate"] = result["certificate"].clone();
    let mut prefix = result.clone();
    prefix.as_object_mut().unwrap().remove("search");
    assert_eq!(run(&again).unwrap(), prefix);
    result
}

#[test]
fn automatic_growth_and_alternation() {
    let t = (Integer::from(1) << 257u32) + 71u32;
    let mut d = json!({"states":["a","b","bad"],"initial":0,"bad":2,"alphabet":["z"],
        "stacks":[[0],[0]],"moves":[movement(0,1,0,0,&[0,0]),movement(1,0,1,0,&[0,0])],
        "horizon":t.to_string()});
    let out = search_replay(&d);
    assert_eq!(out["verdict"], "proved");
    assert_eq!(out["steps"], d["horizon"]);
    assert_eq!(out["state"], 1);
    assert_eq!(out["search"]["phrases"], 3);
    assert!(out["certificate"].as_array().unwrap().len() < 300);
    d["max_phrases"] = json!(2);
    assert_eq!(search_replay(&d)["steps"], "2");
    d["max_phrases"] = json!(0);
    assert_eq!(search_replay(&d)["verdict"], "not concluded");
    d["max_phrases"] = json!(-1);
    assert!(run(&d).is_err());
}

#[test]
fn find_alarm_or_stop_before_a_missing_move() {
    let mut d = small();
    d["max_phrases"] = json!(2);
    assert!(run(&d).is_err());
    d.as_object_mut().unwrap().remove("certificate");
    assert_eq!(search_replay(&d)["verdict"], "false");
    d["moves"].as_array_mut().unwrap().pop();
    assert_eq!(search_replay(&d)["verdict"], "not concluded");
    d["horizon"] = json!(0);
    assert_eq!(search_replay(&d)["verdict"], "proved");
    d["moves"] = json!([]);
    d["initial"] = json!(1);
    assert_eq!(search_replay(&d)["verdict"], "false");
}

#[test]
fn reconstruct_nested_example_without_its_grammar() {
    for k in [2, 3, 5, 7] {
        let mut d = example(k, false);
        d.as_object_mut().unwrap().remove("certificate");
        d["max_phrases"] = json!(64);
        let out = search_replay(&d);
        assert_eq!(out["verdict"], "proved");
        assert_eq!(out["heights"], json!(["0", "0"]));
        assert_eq!(out["steps"], d["horizon"]);
    }
}

#[test]
fn explicit_execution_for_all_small_prefix_replacements() {
    let options = all_words(2);
    let traces = all_words(4);
    for a in &options {
        for b in &options {
            for init in &options {
                let mut d = small();
                d["moves"] = json!([movement(0, 0, 0, 0, a), movement(0, 0, 0, 1, b)]);
                d["stacks"] = json!([init]);
                for trace in &traces {
                    let mut literal = init.clone();
                    let mut valid = true;
                    let mut rows = Vec::new();
                    for &step in trace {
                        if literal.first() != Some(&step) {
                            valid = false;
                        } else {
                            let next = if step == 0 { a } else { b };
                            literal.splice(..1, next.iter().copied());
                        }
                        let i = rows.len();
                        rows.push(json!(step));
                        if i > 0 {
                            join(&mut rows, i - 1, i);
                        }
                    }
                    d["certificate"] = json!(rows);
                    d["horizon"] = json!(trace.len());
                    let answer = run(&d);
                    assert_eq!(answer.is_ok(), valid, "{d}");
                    if valid {
                        let out = answer.unwrap();
                        assert_eq!(out["verdict"], "proved");
                        assert_eq!(out["heights"], json!([literal.len().to_string()]));
                    }
                }
            }
        }
    }
}
