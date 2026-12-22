use dynacert::api::{call, COMMANDS};
use serde_json::{json, Value};

fn checked(value: &Value) -> Value {
    let result = call("gate_span", value).unwrap();
    let mut again = value.clone();
    again["certificate"] = result["certificate"].clone();
    assert_eq!(result, call("gate_span", &again).unwrap());
    result
}

fn example() -> Value {
    json!({"gates":[
        {"parents":[],"table":"1","form":"010"},
        {"parents":[],"table":"0","form":"001"},
        {"parents":[0,1],"table":"0110","form":"011"}]})
}

#[test]
fn explicit_parameters_and_two_distinct_conflicts() {
    assert!(COMMANDS.contains(&"gate_span"));
    let mut p = example();
    let yes = json!({"verdict":"proved","parameters":2,"certificate":{"coefficients":"10"}});
    assert_eq!(checked(&p), yes);
    p["target"] = json!({"gate":2,"bit":1});
    assert_eq!(checked(&p), yes);
    p["target"]["bit"] = json!(0);
    assert_eq!(
        checked(&p),
        json!({"verdict":"false","parameters":2,
        "certificate":{"conflict":[0,1,3]},"forced_bit":0,"rule_bit":1})
    );
    p["target"]["bit"] = json!(1);
    p["gates"][2]["form"] = json!("111");
    assert_eq!(
        checked(&p),
        json!({"verdict":"false","parameters":2,
        "certificate":{"conflict":[0,1,2]},"forced_bit":0,"rule_bit":1})
    );
}

#[test]
fn alternative_basis_and_packing() {
    let mut p = json!({"gates":[
        {"parents":[],"table":"0","form":"010"},
        {"parents":[],"table":"0","form":"010"},
        {"parents":[1],"table":"10","form":"010"}]});
    assert_eq!(checked(&p)["certificate"]["conflict"], json!([0, 2]));
    p["certificate"] = json!({"conflict":[1,2]});
    assert_eq!(call("gate_span", &p).unwrap()["verdict"], "false");

    let mut p = json!({"gates":[{"parents":[],"table":"1","form":"1"}]});
    assert_eq!(checked(&p)["certificate"]["coefficients"], "");
    p["gates"][0]["form"] = json!("0");
    assert_eq!(checked(&p)["certificate"]["conflict"], json!([0]));

    let wide = format!("01{}1", "0".repeat(127));
    let low = format!("0{}1", "0".repeat(128));
    let p = json!({"gates":[{"parents":[],"table":"0","form":wide},{"parents":[],"table":"1","form":low}]});
    assert_eq!(checked(&p)["certificate"]["coefficients"], format!("1{}1", "0".repeat(127)));
    let p = json!({"gates":[{"parents":[],"table":"0","form":"00001"}]});
    assert_eq!(checked(&p)["certificate"]["coefficients"], "0000");
}

#[test]
fn refuse_bad_circuits_and_bad_proofs() {
    for p in [
        json!({"gates":[]}),
        json!({"gates":[{"parents":[],"table":"1","form":""}]}),
        json!({"gates":[{"parents":[],"table":"11","form":"0"}]}),
        json!({"gates":[{"parents":[],"table":"?","form":"0"}]}),
        json!({"gates":[{"parents":[],"table":"1","form":"+"}]}),
        json!({"gates":[{"parents":[0],"table":"01","form":"00"}]}),
        json!({"gates":[{"parents":[],"table":"0","form":"0"},{"parents":[],"table":"0","form":"01"}]}),
        json!({"gates":[{"parents":[],"table":"1","form":"0","x":1}]}),
    ] {
        assert!(call("gate_span", &p).is_err());
    }
    let mut p = example();
    for target in [Value::Null, json!({"gate":3,"bit":0}), json!({"gate":2,"bit":2})] {
        p["target"] = target;
        assert!(call("gate_span", &p).is_err());
    }
    p["target"] = json!({"gate":2,"bit":0});
    for cert in [
        json!({"coefficients":"10"}),
        json!({"coefficients":"1"}),
        json!({"coefficients":"1-"}),
        json!({"coefficients":"10","conflict":[0,1,3]}),
        json!({"conflict":[]}),
        json!({"conflict":[0]}),
        json!({"conflict":[0,1,2]}),
        json!({"conflict":[0,0,3]}),
        json!({"conflict":[1,0,3]}),
        json!({"conflict":[0,1,4]}),
        json!({"conflict":[3]}),
        json!({"conflict":[0,1,2,3]}),
        Value::Null,
    ] {
        p["certificate"] = cert;
        assert!(call("gate_span", &p).is_err());
    }
}

#[test]
fn all_two_bit_descriptions_of_one_binary_gate() {
    let value = |form: usize, x: usize| (form >> 2) ^ ((form & x).count_ones() as usize & 1);
    for seed in 0..4usize {
        for bits in 0..16usize {
            let rule = |i: usize| (bits >> (3 - i)) & 1;
            for rows in 0..512usize {
                let f = [rows & 7, (rows >> 3) & 7, rows >> 6];
                let eval = |j: usize, x: usize| value(f[j], x);
                let mut p = json!({"gates":[
                    {"parents":[],"table":(seed>>1).to_string(),"form":format!("{:03b}",f[0])},
                    {"parents":[],"table":(seed&1).to_string(),"form":format!("{:03b}",f[1])},
                    {"parents":[0,1],"table":format!("{bits:04b}"),"form":format!("{:03b}",f[2])}]});
                for target in [None, Some(0usize), Some(1)] {
                    if let Some(bit) = target {
                        p["target"] = json!({"gate":2,"bit":bit});
                    }
                    let r = checked(&p);
                    let exact = |x: usize| {
                        2 * eval(0, x) + eval(1, x) == seed
                            && eval(2, x) == rule(seed)
                            && target.is_none_or(|t| t == eval(2, x))
                    };
                    if (0..4).any(exact) {
                        assert_eq!(r["verdict"], "proved");
                        let x = usize::from_str_radix(r["certificate"]["coefficients"].as_str().unwrap(), 2).unwrap();
                        assert!(exact(x));
                    } else {
                        assert_eq!(r["verdict"], "false");
                        let ids = r["certificate"]["conflict"].as_array().unwrap();
                        assert!(ids.len() <= 3);
                        // Check the subset itself, without any elimination.
                        for x in 0..4 {
                            assert!(ids.iter().any(|id| match id.as_u64().unwrap() {
                                0 => eval(0, x) != seed >> 1,
                                1 => eval(1, x) != seed & 1,
                                2 => eval(2, x) != rule(2 * eval(0, x) + eval(1, x)),
                                3 => eval(2, x) != target.unwrap(),
                                _ => unreachable!(),
                            }));
                        }
                    }
                }
            }
        }
    }
}
