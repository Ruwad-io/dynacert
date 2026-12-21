//! Standalone rational replay of the finite inequalities in ks.md.
//! rustc --edition 2021 --test ks-check.rs
//! d returns ten times each weight. beta returns four times beta[k/2].
fn d(i: u128) -> u128 {
    match i {
        1..=4 => 1500,
        5 => 470,
        6 => 1170,
        7 => 2270,
        _ => i.pow(4),
    }
}
fn p(k: u128) -> u128 {
    if (8..=13).contains(&k) {
        4
    } else {
        1
    }
}
fn scale(i: i64) -> i64 {
    match i {
        5 | 6 => 10,
        9.. => 1,
        _ => 3,
    }
}
fn beta(k: i64) -> i64 {
    match k {
        2 => 9,
        4 => 13,
        6 => 4,
        _ => 0,
    }
}
#[test]
fn background_rows() {
    for i in 1..=14i64 {
        let r = scale(i);
        let v: i64 = (1..=i + 6)
            .map(|j| if j == i { -beta(i + j) * r } else { (beta((i - j).abs()) - beta(i + j)).abs() * scale(j) })
            .sum();
        let n = r * (303 * i.pow(4) - 2500 * i * i + 2500 * (if i < 5 { 163 } else { -1 }))
            - 625 * v
            - 250 * r * d(i as u128) as i64;
        assert!(n >= 0, "row {i}");
        assert!(4 * d(i as u128) >= 3 * (i as u128).pow(4));
    }
    assert!(53 * 15_i64.pow(4) > 2500 * (15 * 15 + 14));
}
#[test]
fn schur_rows() {
    let s = 1_000_000_000u128;
    for l in [1u128, 5] {
        let mut vals = vec![];
        for k in 1..=47u128 {
            let mut sum = 0;
            for i in l..k {
                let j = k - i;
                if j < l {
                    continue;
                }
                let t = i.abs_diff(j);
                sum += (s * 1225 * k * (k * p(k) + t * p(t))).div_ceil(p(k) * d(i) * d(j));
            }
            for i in l..=20 {
                let j = k + i;
                let t = i + j;
                sum += (s * 2450 * k * (k * p(k) + t * p(t))).div_ceil(p(k) * d(i) * d(j));
            }
            vals.push((sum, k));
        }

        let (partial, mass_num, mass_den, upper, root) =
            if l == 1 { (944870898, 3, 40, 946, 98) } else { (579125542, 9, 200, 580, 77) };
        assert_eq!(vals.iter().max(), Some(&(partial, 10)));
        assert!(4900 * 47 * s < 600_000 * 6 * 20_u128.pow(6));
        assert!(partial + 600_000 < upper * s / 1_000);
        // Inverse-weight sum, including the integral bound on the tail.
        let den = 150 * 47 * 117 * 227 * 3 * 7_u128.pow(3);
        let head = if l == 1 { 4 * (den / 150) } else { 0 };
        let mass = head + den / 47 + den / 117 + den / 227 + 10 * (den / (3 * 7_u128.pow(3)));
        assert!(mass * mass_den < den * mass_num);
        assert!(20090 * mass_num * 1_000 < 48 * 48 * mass_den * upper);
        assert!(upper * 10 < root * root);
    }
}
#[test]
fn rank_obstruction() {
    // Upper viscosity. Matrix entries in hundredths.
    let a = |i: i64, j: i64| -> i64 {
        let diagonal = if i == j { 14 * i.pow(4) - 100 * (i * i + 1) } else { 0 };
        diagonal - 25 * (beta((i - j).abs()) - beta(i + j))
    };
    for i in [1i64, 2] {
        let j = i + 2;
        let lo = 300 - a(i, i);
        let hi = 300 + if j == 4 { 1700 } else { 0 } - a(j, j);
        assert!(lo > 0 && lo * hi > a(i, j).pow(2));
    }
    let sum: i64 = (1..=3i64).map(|k| (12 / (2 * k)).pow(2)).sum();
    assert_eq!(sum, 49);
    // 784 s² + 36 (1-s)² - (3 + 17s)².
    let x = 784 + 36 - 17_i64.pow(2);
    let y = 2 * (36 + 3_i64 * 17);
    let z = 36 - 3_i64.pow(2);
    assert!(x > 0 && y * y < 4 * x * z);
}
