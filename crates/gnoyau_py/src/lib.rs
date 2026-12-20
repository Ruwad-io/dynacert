//! Python module `gnoyau_py`. Each function takes and returns JSON (same format as the binaries gverif, gtranche,
//! ggraphe) and releases the GIL during the computation. A refused input raises ValueError (never an acceptance).
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use serde_json::Value;

fn lire(s: &str) -> PyResult<Value> {
    serde_json::from_str(s).map_err(|e| PyValueError::new_err(format!("JSON illisible : {e}")))
}

/// Verification on simplices (verif_rs format). mode: "exact" or "intervalle".
#[pyfunction]
fn verifier_simplexes(py: Python<'_>, entree: &str, mode: &str) -> PyResult<String> {
    let d = lire(entree)?;
    let mode = mode.to_string();
    py.allow_threads(move || gnoyau::simplexe::executer(&d, &mode))
        .map(|v| v.to_string())
        .map_err(|e| PyValueError::new_err(format!("ENTREE REFUSEE : {e}")))
}

/// Tube graph (ggraphe format). Returns the JSON report.
#[pyfunction]
#[pyo3(signature = (entree, prof=10, prof_exact=4))]
fn verifier_graphe(py: Python<'_>, entree: &str, prof: usize, prof_exact: usize) -> PyResult<String> {
    let d = lire(entree)?;
    let g = gnoyau::entree::graphe(&d).map_err(|e| PyValueError::new_err(format!("ENTREE REFUSEE : {e}")))?;
    let r = py.allow_threads(move || gnoyau::graphe::verifier_graphe(&g, prof, prof_exact));
    Ok(gnoyau::graphe::rapport_json(&r).to_string())
}

/// Single entry point: `appeler(name, input_json)` for every command of `gnoyau::api` (see `commandes()`).
/// Same input and same output as the binary g<name>.
#[pyfunction]
fn appeler(py: Python<'_>, nom: &str, entree: &str) -> PyResult<String> {
    let d = lire(entree)?;
    let nom = nom.to_string();
    py.allow_threads(move || gnoyau::api::appeler(&nom, &d))
        .map(|v| v.to_string())
        .map_err(|e| PyValueError::new_err(format!("ENTREE REFUSEE : {e}")))
}

/// List of the commands accepted by `appeler`.
#[pyfunction]
fn commandes() -> Vec<&'static str> {
    gnoyau::api::COMMANDES.to_vec()
}

#[pymodule]
fn gnoyau_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(verifier_simplexes, m)?)?;
    m.add_function(wrap_pyfunction!(verifier_graphe, m)?)?;
    m.add_function(wrap_pyfunction!(appeler, m)?)?;
    m.add_function(wrap_pyfunction!(commandes, m)?)?;
    Ok(())
}
