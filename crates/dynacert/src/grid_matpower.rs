//! Classical multi-machine model of a MATPOWER case, Kron-reduced to the generator internal nodes, as input of
//! `grid_transient` (research note THEORIE-RESEAUX-ELECTRIQUES §8: data of the application).
//!
//! Standard construction (Anderson–Fouad, Pai): solved power flow (Vm, Va of the case), loads as constant
//! admittances, each in-service generator behind its transient reactance x'_d with internal voltage
//! E = V + j x'_d I_g; bus nodes eliminated (Kron), giving Y_red. Lossless reduction: B_ij = |E_i||E_j| Im Y_red,ij,
//! transfer conductances dropped (the usual hypothesis of energy methods) and P_i chosen so that the solved operating
//! point (internal angles arg E_i) stays an equilibrium of the lossless model; P is the same in every scenario.
//! Faults: three-phase fault at a bus (the bus is grounded during the fault: its row and column are deleted before
//! the reduction), cleared by tripping branches (permanent) or by nothing (temporary fault). Each scenario is a
//! full reduction.
//!
//! Input: {"case": "<text of the .m file>", "frequency": 60, "damping": 0.2 (ratio D_i / M_i in 1/s, uniform: the
//!         centre-of-inertia frame is then the rotating frame of GR-1),
//!         "machines": [{"bus": 30, "H": 42.0, "xd": 0.031}, …] (system base; optional),
//!         "default_machine": {"H": 5.0, "xd": 0.3} (machine base, rating = Pmax, else mBase),
//!         "faults": [{"name": …, "bus": 16, "trip": [branch rows, 1-based]}]}.
//! These are model data (stated in the output), not internal settings.
//! Written on 2026-12-20.
use nalgebra::{Complex, DMatrix};
use serde_json::{json, Value};

type C = Complex<f64>;

fn matrix(text: &str, name: &str) -> Result<Vec<Vec<f64>>, String> {
    let key = format!("mpc.{} = [", name);
    let start = text.find(&key).ok_or(format!("matrix mpc.{} missing", name))? + key.len();
    let end = start + text[start..].find("];").ok_or(format!("mpc.{}: no closing ];", name))?;
    let mut rows = vec![];
    for line in text[start..end].lines() {
        let line = line.split('%').next().unwrap_or("");
        for chunk in line.split(';') {
            let v: Vec<f64> = chunk.split_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect();
            if !v.is_empty() {
                rows.push(v);
            }
        }
    }
    Ok(rows)
}

fn scalar(text: &str, name: &str) -> Result<f64, String> {
    let key = format!("mpc.{} =", name);
    let s = text.find(&key).ok_or(format!("mpc.{} missing", name))? + key.len();
    text[s..].split(';').next().and_then(|t| t.trim().parse().ok()).ok_or(format!("mpc.{} unreadable", name))
}

struct Case {
    base: f64,
    bus_id: Vec<usize>,
    v: Vec<C>,
    yload: Vec<C>,
    /// (from, to, series y, shunt b, tap complex), in-service branches (row index kept, 1-based)
    branches: Vec<(usize, usize, usize, C, f64, C)>,
    /// (bus index, Pg, Qg (pu), rating MVA)
    gens: Vec<(usize, f64, f64, f64)>,
}

fn read_case(text: &str) -> Result<Case, String> {
    let base = scalar(text, "baseMVA")?;
    let bus = matrix(text, "bus")?;
    let gen = matrix(text, "gen")?;
    let br = matrix(text, "branch")?;
    let idx =
        |id: f64, bus_id: &[usize]| bus_id.iter().position(|&b| b as f64 == id).ok_or(format!("bus {} unknown", id));
    let bus_id: Vec<usize> = bus.iter().map(|r| r[0] as usize).collect();
    let deg = std::f64::consts::PI / 180.0;
    let v: Vec<C> = bus.iter().map(|r| C::from_polar(r[7], r[8] * deg)).collect();
    let yload: Vec<C> = bus
        .iter()
        .zip(&v)
        .map(|(r, vi)| C::new(r[2], -r[3]) / base / vi.norm_sqr() + C::new(r[4], r[5]) / base)
        .collect();
    let mut branches = vec![];
    for (k, r) in br.iter().enumerate() {
        if r.len() > 10 && r[10] == 0.0 {
            continue;
        }
        let tap = if r[8] == 0.0 { 1.0 } else { r[8] };
        branches.push((
            k + 1,
            idx(r[0], &bus_id)?,
            idx(r[1], &bus_id)?,
            C::new(1.0, 0.0) / C::new(r[2], r[3]),
            r[4],
            C::from_polar(tap, r[9] * deg),
        ));
    }
    let mut gens = vec![];
    for r in &gen {
        if r.len() > 7 && r[7] <= 0.0 {
            continue;
        }
        let rating = if r.len() > 8 && r[8] > 0.0 {
            r[8]
        } else if r.len() > 6 && r[6] > 0.0 {
            r[6]
        } else {
            base
        };
        gens.push((idx(r[0], &bus_id)?, r[1] / base, r[2] / base, rating));
    }
    Ok(Case { base, bus_id, v, yload, branches, gens })
}

/// Reduced admittance seen from the internal nodes, with the given grounded buses and tripped branch rows.
fn reduce(c: &Case, xd: &[f64], grounded: &[usize], tripped: &[usize]) -> Option<DMatrix<C>> {
    let nb = c.v.len();
    let keep: Vec<usize> = (0..nb).filter(|b| !grounded.contains(b)).collect();
    let pos = |b: usize| keep.iter().position(|&k| k == b);
    let nk = keep.len();
    let ng = c.gens.len();
    let mut ybb = DMatrix::from_element(nk, nk, C::new(0.0, 0.0));
    for (a, &b) in keep.iter().enumerate() {
        ybb[(a, a)] += c.yload[b];
    }
    for &(row, f, t, y, bsh, tap) in &c.branches {
        if tripped.contains(&row) {
            continue;
        }
        let ytt = y + C::new(0.0, bsh / 2.0);
        let yff = ytt / tap.norm_sqr();
        let yft = -y / tap.conj();
        let ytf = -y / tap;
        if let Some(pf) = pos(f) {
            ybb[(pf, pf)] += yff;
        }
        if let Some(pt) = pos(t) {
            ybb[(pt, pt)] += ytt;
        }
        if let (Some(pf), Some(pt)) = (pos(f), pos(t)) {
            ybb[(pf, pt)] += yft;
            ybb[(pt, pf)] += ytf;
        }
    }
    let mut ybg = DMatrix::from_element(nk, ng, C::new(0.0, 0.0));
    for (g, &(b, ..)) in c.gens.iter().enumerate() {
        let yg = C::new(1.0, 0.0) / C::new(0.0, xd[g]);
        if let Some(pb) = pos(b) {
            ybb[(pb, pb)] += yg;
            ybg[(pb, g)] -= yg;
        }
    }
    let mut ygg = DMatrix::from_element(ng, ng, C::new(0.0, 0.0));
    for g in 0..ng {
        ygg[(g, g)] = C::new(1.0, 0.0) / C::new(0.0, xd[g]);
    }
    let x = ybb.lu().solve(&ybg)?;
    Some(ygg - ybg.transpose() * x)
}

pub fn call_json(d: &Value) -> Result<Value, String> {
    let text = d["case"].as_str().ok_or("field case (text of the MATPOWER file) missing")?;
    let c = read_case(text)?;
    let freq = d.get("frequency").and_then(|x| x.as_f64()).unwrap_or(60.0);
    let damp = d.get("damping").and_then(|x| x.as_f64()).unwrap_or(0.2);
    let w0 = 2.0 * std::f64::consts::PI * freq;
    let dm = &d["default_machine"];
    let (h_def, xd_def) = (dm["H"].as_f64().unwrap_or(5.0), dm["xd"].as_f64().unwrap_or(0.3));
    let ng = c.gens.len();
    let mut h = vec![0.0; ng];
    let mut xd = vec![0.0; ng];
    let mut given = 0;
    for (g, &(b, _, _, rating)) in c.gens.iter().enumerate() {
        let spec =
            d["machines"].as_array().and_then(|ms| ms.iter().find(|m| m["bus"].as_u64() == Some(c.bus_id[b] as u64)));
        if let Some(m) = spec {
            h[g] = m["H"].as_f64().ok_or("machine H")?;
            xd[g] = m["xd"].as_f64().ok_or("machine xd")?;
            given += 1;
        } else {
            h[g] = h_def * rating / c.base;
            xd[g] = xd_def * c.base / rating;
        }
    }
    // internal voltages
    let e: Vec<C> = c
        .gens
        .iter()
        .enumerate()
        .map(|(g, &(b, pg, qg, _))| {
            let vb = c.v[b];
            let i = (C::new(pg, qg) / vb).conj();
            vb + C::new(0.0, xd[g]) * i
        })
        .collect();
    let pm: Vec<f64> = c.gens.iter().map(|g| g.1).collect();
    let pairs: Vec<(usize, usize)> = (0..ng).flat_map(|i| (i + 1..ng).map(move |j| (i, j))).collect();
    let _ = &pm;
    let scen = |grounded: &[usize], tripped: &[usize]| -> Result<Vec<f64>, String> {
        let y = reduce(&c, &xd, grounded, tripped).ok_or("singular reduction")?;
        Ok(pairs.iter().map(|&(i, j)| (e[i].norm() * e[j].norm() * y[(i, j)].im).max(0.0)).collect())
    };
    let b0 = scen(&[], &[])?;
    // lossless injections that keep the solved operating point an equilibrium (internal angles of E); the
    // mechanical power is constant, so the same P serves before, during and after the fault
    let mut p0 = vec![0.0; ng];
    for (k, &(i, j)) in pairs.iter().enumerate() {
        let s = b0[k] * (e[i].arg() - e[j].arg()).sin();
        p0[i] += s;
        p0[j] -= s;
    }
    let nodes: Vec<Value> =
        (0..ng).map(|g| json!({"M": 2.0 * h[g] / w0, "D": damp * 2.0 * h[g] / w0, "P": p0[g]})).collect();
    let edges: Vec<Value> = pairs.iter().zip(&b0).map(|(&(i, j), &bb)| json!({"from": i, "to": j, "B": bb})).collect();
    let mut faults = vec![];
    for f in d["faults"].as_array().into_iter().flatten() {
        let name = f["name"].as_str().unwrap_or("fault").to_string();
        let bus = f["bus"].as_u64().ok_or(format!("{}: bus", name))? as usize;
        let bi = c.bus_id.iter().position(|&x| x == bus).ok_or(format!("{}: bus {} unknown", name, bus))?;
        let trip: Vec<usize> =
            f["trip"].as_array().into_iter().flatten().filter_map(|x| x.as_u64().map(|y| y as usize)).collect();
        let bf = scen(&[bi], &[])?;
        let ba = scen(&[], &trip)?;
        faults.push(json!({"name": name, "bus": bus, "trip": trip, "during": {"B": bf}, "after": {"B": ba}}));
    }
    Ok(json!({
        "nodes": nodes, "edges": edges, "faults": faults,
        "model": {"kind": "classical, Kron-reduced to generator internal nodes, transfer conductances dropped",
                  "generators": ng, "buses": c.v.len(), "branches_in_service": c.branches.len(),
                  "frequency": freq, "damping_over_inertia": damp, "machines_given": given,
                  "default_machine": {"H": h_def, "xd": xd_def},
                  "gen_buses": c.gens.iter().map(|g| c.bus_id[g.0]).collect::<Vec<_>>(),
                  "E": e.iter().map(|x| x.norm()).collect::<Vec<_>>(),
                  "sum_P": p0.iter().sum::<f64>()},
    }))
}
