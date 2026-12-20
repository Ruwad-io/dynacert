//! Python module `dynacert_py`. Each function takes and returns JSON (same format as the binaries dynacert-verify, dynacert-slice,
//! dynacert-graph) and releases the GIL during the computation. A refused input raises ValueError (never an acceptance).
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use serde_json::Value;

fn read(s: &str) -> PyResult<Value> {
    serde_json::from_str(s).map_err(|e| PyValueError::new_err(format!("unreadable JSON: {e}")))
}

/// Verification on simplices (verif_rs format). mode: "exact" or "interval".
#[pyfunction]
fn verify_simplices(py: Python<'_>, input: &str, mode: &str) -> PyResult<String> {
    let d = dynacert::legacy::normalize(&read(input)?);
    let mode = mode.to_string();
    py.allow_threads(move || dynacert::simplex::run_check(&d, &mode))
        .map(|v| v.to_string())
        .map_err(|e| PyValueError::new_err(format!("INPUT REFUSED: {e}")))
}

/// Tube graph (dynacert-graph format). Returns the JSON report.
#[pyfunction]
#[pyo3(signature = (input, depth=10, exact_depth=4))]
fn verify_graph(py: Python<'_>, input: &str, depth: usize, exact_depth: usize) -> PyResult<String> {
    let d = dynacert::legacy::normalize(&read(input)?);
    let g = dynacert::input::graph(&d).map_err(|e| PyValueError::new_err(format!("INPUT REFUSED: {e}")))?;
    let r = py.allow_threads(move || dynacert::graph::verify_graph(&g, depth, exact_depth));
    Ok(dynacert::graph::report_json(&r).to_string())
}

/// Single entry point: `call(name, input_json)` for every command of `dynacert::api` (see `commands()`).
/// Same input and same output as the binary g<name>.
#[pyfunction]
fn call(py: Python<'_>, name: &str, input: &str) -> PyResult<String> {
    let d = read(input)?;
    let name = name.to_string();
    py.allow_threads(move || dynacert::api::call(&name, &d))
        .map(|v| v.to_string())
        .map_err(|e| PyValueError::new_err(format!("INPUT REFUSED: {e}")))
}

/// List of the commands accepted by `call`.
#[pyfunction]
fn commands() -> Vec<&'static str> {
    dynacert::api::COMMANDS.to_vec()
}

#[pymodule]
#[pyo3(name = "dynacert")]
fn dynacert_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(verify_simplices, m)?)?;
    m.add_function(wrap_pyfunction!(verify_graph, m)?)?;
    m.add_function(wrap_pyfunction!(call, m)?)?;
    m.add_function(wrap_pyfunction!(commands, m)?)?;
    Ok(())
}
