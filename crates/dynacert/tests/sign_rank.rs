use dynacert::api;
use rug::Integer;
use serde_json::{json, Value};

fn run(v: &Value) -> Result<Value, String> {
    api::call("sign_rank", v)
}

fn replay(mut x: Value) -> Value {
    let a = run(&x).unwrap();
    assert_eq!(a["verdict"], "proved");
    x["certificate"] = a["certificate"].clone();
    assert_eq!(run(&x).unwrap(), a);
    a
}

fn table(r: usize, c: usize, bits: usize) -> Value {
    let rows: Vec<String> =
        (0..r).map(|i| (0..c).map(|j| if bits >> (i * c + j) & 1 == 1 { '-' } else { '+' }).collect()).collect();
    json!({"rows":rows})
}

fn negative_literal(r: usize, c: usize, bits: usize) -> usize {
    let mut count = 0;
    for i in 0..r {
        for j in 0..r {
            for a in 0..c {
                for b in 0..c {
                    count +=
                        ((bits >> (i * c + a)) ^ (bits >> (i * c + b)) ^ (bits >> (j * c + a)) ^ (bits >> (j * c + b)))
                            & 1;
                }
            }
        }
    }
    count
}

#[test]
fn dense_against_every_ordered_rectangle() {
    for (r, c) in [(1, 1), (1, 5), (2, 3), (3, 2), (4, 3), (3, 4), (4, 4)] {
        for bits in 0..1 << (r * c) {
            let ans = replay(table(r, c, bits));
            let bad = negative_literal(r, c, bits);
            let area = r * c;
            let fourth = area * area - 2 * bad;
            assert_eq!(ans["fourth_moment"], fourth.to_string());
            assert_eq!(ans["rank_one"], bad == 0);
            let (m, n) = (r.max(c), r.min(c));
            let mut k = 1;
            while k * k < n && (area - m * k * k).pow(2) * n > k * k * k * k * (n - 1) * (fourth - area * m) {
                k += 1;
            }
            assert_eq!(ans["sign_rank_lower"], k.to_string());
            assert_eq!(k == 1, bad == 0);
        }
    }
}

fn letter(x: usize, i: usize) -> char {
    if x >> i & 1 == 0 {
        'x'
    } else {
        'y'
    }
}

#[test]
fn all_two_state_machines_and_short_read_orders() {
    for mask in 0..16 {
        let edges = [[mask & 1, (mask >> 1) & 1], [(mask >> 2) & 1, (mask >> 3) & 1]];
        for k in 0..4 {
            let labels = [k & 1, (k >> 1) & 1];
            for len in 0..=5 {
                for word in 0..1 << len {
                    let order: String = (0..len).map(|i| letter(word, i)).collect();
                    let stream = json!({"order":order,"automaton":{"initial":1,"next":edges,"labels":labels}});
                    let nx = order.bytes().filter(|&b| b == b'x').count();
                    let (r, c) = (1usize << nx, 1usize << (len - nx));
                    let mut rows = Vec::new();
                    for i in 0..r {
                        let mut row = String::new();
                        for j in 0..c {
                            let (mut x, mut y, mut state) = (i, j, 1);
                            for t in order.bytes() {
                                let b = if t == b'x' {
                                    let v = x & 1;
                                    x >>= 1;
                                    v
                                } else {
                                    let v = y & 1;
                                    y >>= 1;
                                    v
                                };
                                state = edges[state][b];
                            }
                            row.push(if labels[state] == 0 { '+' } else { '-' });
                        }
                        rows.push(row);
                    }
                    assert_eq!(replay(stream), replay(json!({"rows":rows})));
                }
            }
        }
    }
}

fn parity(n: usize) -> Value {
    json!({"order":"xy".repeat(n),"automaton":{
        "initial":0,
        "next":[[2,3],[4,5],[0,0],[0,1],[1,1],[1,0]],
        "labels":[0,1,0,0,0,0]
    }})
}

#[test]
fn large_implicit_orthogonal_table() {
    for n in [0usize, 1, 2, 3, 7, 10, 128, 1024] {
        let a = replay(parity(n));
        let m = Integer::from(1) << n;
        let mut ceil = m.clone().sqrt();
        if ceil.clone().square() < m {
            ceil += 1;
        }
        assert_eq!(a["dimensions"], json!([m.to_string(), m.to_string()]));
        assert_eq!(a["fourth_moment"], (Integer::from(1) << (3 * n)).to_string());
        assert_eq!(a["sign_rank_lower"], ceil.to_string());
        assert_eq!(a["rank_one"], n == 0);
    }
}

#[test]
fn reject_tampering_and_malformed_requests() {
    for mut x in [parity(8), json!({"rows":["-+","--"]})] {
        let c = run(&x).unwrap()["certificate"].clone();
        for (f, v) in
            [("lower", json!("1")), ("lower", json!(1000)), ("negative_rectangles", json!(0)), ("extra", json!(false))]
        {
            x["certificate"] = c.clone();
            x["certificate"][f] = v;
            assert!(run(&x).is_err());
        }
    }
    for x in [
        json!({}),
        json!({"rows":[]}),
        json!({"rows":[""]}),
        json!({"rows":["+","+-"]}),
        json!({"rows":["+0"]}),
        json!({"rows":["-"],"order":""}),
        json!({"rows":["-"],"automaton":{}}),
        json!({"order":"xz","automaton":{"initial":0,"labels":[0],"next":[[0,0]]}}),
        json!({"order":"xy","automaton":{"initial":0,"labels":[2],"next":[[0,0]]}}),
        json!({"order":"xy","automaton":{"initial":0,"labels":[0],"next":[[1,0]]}}),
    ] {
        assert!(run(&x).is_err(), "{x}");
    }
}
