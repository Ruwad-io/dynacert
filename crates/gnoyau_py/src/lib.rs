//! Module Python `gnoyau_py`. Chaque fonction prend et rend du JSON (même format que les binaires gverif, gtranche,
//! ggraphe) et relâche le GIL pendant le calcul. Une entrée refusée lève ValueError (jamais une acceptation).
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use serde_json::Value;

fn lire(s: &str) -> PyResult<Value> {
    serde_json::from_str(s).map_err(|e| PyValueError::new_err(format!("JSON illisible : {e}")))
}

/// Vérification sur simplexes (format de perf/verif_rs). mode : "exact" ou "intervalle".
#[pyfunction]
fn verifier_simplexes(py: Python<'_>, entree: &str, mode: &str) -> PyResult<String> {
    let d = lire(entree)?;
    let mode = mode.to_string();
    py.allow_threads(move || gnoyau::simplexe::executer(&d, &mode))
        .map(|v| v.to_string())
        .map_err(|e| PyValueError::new_err(format!("ENTREE REFUSEE : {e}")))
}

/// Graphe de tubes (format de ggraphe). Rend le rapport JSON.
#[pyfunction]
#[pyo3(signature = (entree, prof=10, prof_exact=4))]
fn verifier_graphe(py: Python<'_>, entree: &str, prof: usize, prof_exact: usize) -> PyResult<String> {
    let d = lire(entree)?;
    let g = gnoyau::entree::graphe(&d).map_err(|e| PyValueError::new_err(format!("ENTREE REFUSEE : {e}")))?;
    let r = py.allow_threads(move || gnoyau::graphe::verifier_graphe(&g, prof, prof_exact));
    Ok(gnoyau::graphe::rapport_json(&r).to_string())
}

/// Point d'entrée unique : `appeler(nom, entree_json)` pour toute commande de `gnoyau::api` (verif, tranche, graphe,
/// plage, dulac, escalier, degenere). Même entrée et même sortie que le binaire g<nom>.
#[pyfunction]
fn appeler(py: Python<'_>, nom: &str, entree: &str) -> PyResult<String> {
    let d = lire(entree)?;
    let nom = nom.to_string();
    py.allow_threads(move || gnoyau::api::appeler(&nom, &d))
        .map(|v| v.to_string())
        .map_err(|e| PyValueError::new_err(format!("ENTREE REFUSEE : {e}")))
}

/// Liste des commandes de `appeler`.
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
