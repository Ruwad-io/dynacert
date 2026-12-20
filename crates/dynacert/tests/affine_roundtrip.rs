use dynacert::api::call;
use serde_json::json;

#[test]
fn paired_loops() {
    let d = json!({"forward":[[2,1,3],[0,1,-1]],"reverse":[["1/2","-1/2",-2],[0,1,1]]});
    assert_eq!(
        call("affine_roundtrip", &d).unwrap(),
        json!({"verdict":"proved","dimension":2,"iterations":"all_nonnegative"})
    );
    let scalar = json!({"forward":[[2,0]],"reverse":[["1/2",0]]});
    assert_eq!(call("affine_roundtrip", &scalar).unwrap()["verdict"], "proved");
}

#[test]
fn check_translation_before_linear_part() {
    let mut d = json!({"forward":[[2,0]],"reverse":[["1/3",1]]});
    assert_eq!(
        call("affine_roundtrip", &d).unwrap(),
        json!({"verdict":"false","iterations":1,"input":[0],"rational_output":["1"]})
    );
    d["reverse"][0][1] = json!(0);
    assert_eq!(
        call("affine_roundtrip", &d).unwrap(),
        json!({"verdict":"false","iterations":1,"input":[1],"rational_output":["2/3"]})
    );
}

#[test]
fn reject_malformed_and_unsupported_domains() {
    for d in [
        json!({"forward":[],"reverse":[]}),
        json!({"forward":[["1/2",0]],"reverse":[[2,0]]}),
        json!({"forward":[[2,0]],"reverse":[["1/2"]]}),
        json!({"forward":[[2,0]],"reverse":[["1/2",0]],"guard":false}),
    ] {
        assert!(call("affine_roundtrip", &d).is_err());
    }
}
