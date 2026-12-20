//! Python module `dynacert_py`. Commands accept dictionaries or JSON text (same format as the binaries dynacert-verify, dynacert-slice,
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

// Match the JSON nesting limit and reject cyclic Python containers before stack exhaustion.
const MAX_DEPTH: usize = 127;

fn from_python(obj: &Bound<'_, PyAny>, depth: usize) -> PyResult<Value> {
    use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString, PyTuple};
    if depth > MAX_DEPTH {
        return Err(PyValueError::new_err("cyclic or deeply nested input"));
    }
    if obj.is_none() {
        Ok(Value::Null)
    } else if obj.is_instance_of::<PyBool>() {
        Ok(Value::Bool(obj.extract()?))
    } else if obj.is_instance_of::<PyInt>() {
        obj.extract::<i64>()
            .map(Value::from)
            .or_else(|_| obj.extract::<u64>().map(Value::from))
            .map_err(|_| PyValueError::new_err("integer outside JSON range, use a rational string"))
    } else if obj.is_instance_of::<PyFloat>() {
        serde_json::Number::from_f64(obj.extract()?)
            .map(Value::Number)
            .ok_or_else(|| PyValueError::new_err("non-finite input"))
    } else if obj.is_instance_of::<PyString>() {
        Ok(Value::String(obj.extract()?))
    } else if let Ok(dict) = obj.downcast::<PyDict>() {
        let mut map = serde_json::Map::new();
        for (k, v) in dict {
            let key = k.extract::<String>().map_err(|_| PyValueError::new_err("object keys must be strings"))?;
            map.insert(key, from_python(&v, depth + 1)?);
        }
        Ok(Value::Object(map))
    } else if obj.is_instance_of::<PyList>() || obj.is_instance_of::<PyTuple>() {
        obj.try_iter()?.map(|v| from_python(&v?, depth + 1)).collect::<PyResult<_>>().map(Value::Array)
    } else {
        Err(PyValueError::new_err("expected a JSON-compatible value"))
    }
}

fn to_python(py: Python<'_>, value: Value) -> PyResult<PyObject> {
    use pyo3::types::{PyDict, PyList};
    use pyo3::IntoPyObjectExt;
    match value {
        Value::Null => Ok(py.None()),
        Value::Bool(v) => v.into_py_any(py),
        Value::String(v) => v.into_py_any(py),
        Value::Number(v) => {
            if let Some(n) = v.as_i64() {
                n.into_py_any(py)
            } else if let Some(n) = v.as_u64() {
                n.into_py_any(py)
            } else {
                v.as_f64().ok_or_else(|| PyValueError::new_err("invalid JSON number"))?.into_py_any(py)
            }
        }
        Value::Array(values) => {
            let out = PyList::empty(py);
            for item in values {
                out.append(to_python(py, item)?)?;
            }
            Ok(out.into_any().unbind())
        }
        Value::Object(values) => {
            let out = PyDict::new(py);
            for (key, item) in values {
                out.set_item(key, to_python(py, item)?)?;
            }
            Ok(out.into_any().unbind())
        }
    }
}

/// Run a Rust command. A dict returns Python data. A JSON string returns JSON text.
/// Use rational strings for exact input. The computation runs without the GIL.
#[pyfunction]
fn call(py: Python<'_>, name: &str, input: &Bound<'_, PyAny>) -> PyResult<PyObject> {
    use pyo3::IntoPyObjectExt;
    let text = input.is_instance_of::<pyo3::types::PyString>();
    let data = if text {
        read(&input.extract::<String>()?)?
    } else if input.is_instance_of::<pyo3::types::PyDict>() {
        from_python(input, 0)?
    } else {
        return Err(PyValueError::new_err("expected a dict or JSON text"));
    };
    let name = name.to_owned();
    let result = py
        .allow_threads(move || dynacert::api::call(&name, &data))
        .map_err(|e| PyValueError::new_err(format!("INPUT REFUSED: {e}")))?;
    if text {
        result.to_string().into_py_any(py)
    } else {
        to_python(py, result)
    }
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
