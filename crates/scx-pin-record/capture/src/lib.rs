// Written for solidcorex. Apache-2.0.
//! The pin's `solidcore-ops` with its op entries wrapped, so its own test files, built
//! unchanged as this package's tests, leave each op call they make as a recorded pin case
//! (the parity table's source 2: what solidcore's own tests claim it handles).
//!
//! Everything of `solidcore-ops` is re-exported; the wrapped entries shadow it. A wrapper
//! takes the call's input body before the op runs (a copy, written with the pin's
//! `Body::to_record`, so the test's own body is untouched), maps the call's native edge and
//! vertex indices to the record's, and writes a case in the rig's case format: the record as
//! `bodies/<hash>.bodies.json.gz` (shared by every case on the same body) and the case as
//! `pt-<hash>.json`, the hash of its op, params and record, so a call two tests make is one
//! case naming both tests in `from_pin_test`. Then it makes the pin's call unchanged. Nothing
//! is written unless `SCX_CAPTURE_DIR` names the output directory. With capture enabled,
//! a storage or decode error fails the test with the path and cause. A case is published
//! only after its complete body is available.
//!
//! A call the case format cannot state exactly (open corners, a contract or chamfer corner
//! other than the default, a repeated edge, a body the record cannot carry) is not written as
//! a case; it is a line of `skipped.tsv` with the reason, so the inventory counts it.
//!
//! Run: `SCX_CAPTURE_DIR=<dir> cargo test --manifest-path crates/scx-pin-record/capture/Cargo.toml --test ops -- <filter>`.
//! A test target that is a file of its own (`boolean`, ...) names its tests without the
//! file, so it runs with `SCX_CAPTURE_FILE=<file stem>` too. Some tests read their data from
//! `CARGO_MANIFEST_DIR`, which is this package's directory: before a run, link `tests` here
//! to the pin's `solidcore-ops/tests` and `../solidcore` (beside this directory) to the pin's
//! `solidcore` crate, as the pin's own layout has them. Calls made on threads a test spawns
//! carry no test name and are left out of the corpus.
//!
//! Give each output directory one writer process at a time. The lock on the files holds within
//! one process only, so run the tests with `cargo test`, not with `cargo nextest`, which starts
//! a process for each test. This holds for `skipped.tsv` too.

#![allow(missing_docs, clippy::too_many_arguments)]

pub use real_ops::*;

use output::Case;
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::path::PathBuf;

/// `solidcore_ops::blend`, with the wrapped entries in place of the pin's.
pub mod blend {
    pub use crate::{blend, blend_ordered, blend_with};
    pub use real_ops::blend::*;
}

/// `solidcore_ops::boolean`, with the wrapped entries in place of the pin's.
pub mod boolean {
    pub use crate::booleans::{boolean, boolean_with, union_all, union_all_with};
    pub use real_ops::boolean::*;
}

mod booleans;
mod output;

const SOURCE: &str = "solidcore pin b30d8bc706 tests";

/// The running test, as libtest names its thread (`<file>::<test>` in the one-binary layout).
fn test_name() -> String {
    std::thread::current()
        .name()
        .map_or_else(|| "unknown".to_owned(), str::to_owned)
}

/// The running test as `solidcore-ops/tests/<file>.rs::<test>`: in the one-binary layout the
/// thread's name starts with the file's module; a test target of its own names its file in
/// `SCX_CAPTURE_FILE`.
fn pin_test() -> String {
    let t = test_name();
    match std::env::var("SCX_CAPTURE_FILE") {
        Ok(f) => format!("solidcore-ops/tests/{f}.rs::{t}"),
        Err(_) => match t.split_once("::") {
            Some((f, rest)) => format!("solidcore-ops/tests/{f}.rs::{rest}"),
            None => format!("solidcore-ops/tests/{t}"),
        },
    }
}

fn capture_call(op: &str, prepare: impl FnOnce() -> std::result::Result<Case, String>) {
    let dir = std::env::var_os("SCX_CAPTURE_DIR").map(PathBuf::from);
    output::capture(dir.as_deref(), pin_test, op, prepare);
}

/// The input body as the record, and the record index of each of the body's native edges and
/// vertices (`None` for one the record does not hold).
pub(crate) struct Snap {
    pub(crate) record: Value,
    edges: Vec<Option<usize>>,
    vertices: Vec<Option<usize>>,
    own: Order,
}

pub(crate) fn snap(body: &Body) -> std::result::Result<Snap, String> {
    let own = body.own_order();
    let (copy, at) = body
        .copy_with_order(&own)
        .map_err(|e| format!("copy: {e}"))?;
    let (record, rec) = copy.to_record().map_err(|e| format!("to_record: {e}"))?;
    let edges = at
        .edges
        .iter()
        .map(|e| rec.edges.iter().position(|r| r == e))
        .collect();
    let vertices = at
        .vertices
        .iter()
        .map(|v| rec.vertices.iter().position(|r| r == v))
        .collect();
    let record = serde_json::to_value(&record).map_err(|e| format!("record json: {e}"))?;
    Ok(Snap {
        record,
        edges,
        vertices,
        own,
    })
}

fn picks(map: &[Option<usize>], native: &[usize]) -> std::result::Result<Value, String> {
    let mut out = Vec::new();
    for &n in native {
        let i = map
            .get(n)
            .copied()
            .flatten()
            .ok_or_else(|| format!("index {n} not in the record"))?;
        out.push(json!({ "index": i }));
    }
    Ok(json!({ "kind": "edge", "picked": out }))
}

fn kind_word(k: Blend) -> &'static str {
    match k {
        Blend::Round => "round",
        Blend::Curvature => "curvature",
        Blend::Chord => "chord",
        Blend::Chamfer => "chamfer",
    }
}

fn turn_word(t: Turn) -> &'static str {
    match t {
        Turn::Mitre => "mitre",
        Turn::Swept => "swept",
        Turn::Auto => "auto",
        Turn::MitreFirst => "mitre-first",
    }
}

/// The case for a blend call with native `edges` and setback vertices, or why it has none.
fn blend_case(
    body: &Body,
    order: Option<&Order>,
    kind: Blend,
    edges: &[usize],
    sizes: &[f64],
    setbacks: &[SetBack],
    corners: Corners,
    options: BlendOptions,
) -> std::result::Result<Case, String> {
    if corners != Corners::Filled {
        return Err("corners open".into());
    }
    if options.contract != Contract::default() {
        return Err(format!("contract {:?}", options.contract));
    }
    if options.chamfer_corner != ChamferCorner::default() {
        return Err(format!("chamfer corner {:?}", options.chamfer_corner));
    }
    let mut seen = BTreeSet::new();
    if !edges.iter().all(|e| seen.insert(*e)) {
        return Err("a repeated edge".into());
    }
    let s = snap(body)?;
    // an ordered call's indices name `order`'s kernel entities: take them to the native lists
    let (edges, verts): (Vec<usize>, Vec<usize>) = match order {
        None => (edges.to_vec(), setbacks.iter().map(|b| b.vertex).collect()),
        Some(o) => {
            let e = edges
                .iter()
                .map(|&i| {
                    let id = o.edges.get(i).ok_or("edge past the order")?;
                    s.own
                        .edges
                        .iter()
                        .position(|x| x == id)
                        .ok_or("edge not in the body")
                })
                .collect::<std::result::Result<Vec<_>, &str>>()?;
            let v = setbacks
                .iter()
                .map(|b| {
                    let id = o.vertices.get(b.vertex).ok_or("vertex past the order")?;
                    s.own
                        .vertices
                        .iter()
                        .position(|x| x == id)
                        .ok_or("vertex not in the body")
                })
                .collect::<std::result::Result<Vec<_>, &str>>()?;
            (e, v)
        }
    };
    let sel = picks(&s.edges, &edges)?;
    let (op, params) = if setbacks.is_empty() {
        let params = json!({
            "edges": sel,
            "kind": kind_word(kind),
            "sizes": sizes,
            "turn": turn_word(options.turn),
        });
        ("blend_dropping", params)
    } else {
        if options.turn != Turn::Mitre {
            return Err(format!("setbacks with turn {:?}", options.turn));
        }
        let mut cs = Vec::new();
        for &v in &verts {
            let i = s
                .vertices
                .get(v)
                .copied()
                .flatten()
                .ok_or_else(|| format!("vertex {v} not in the record"))?;
            cs.push(json!({ "index": i }));
        }
        let params = json!({
            "edges": sel,
            "kind": kind_word(kind),
            "sizes": sizes,
            "setbacks": setbacks.iter().map(|b| b.distance).collect::<Vec<_>>(),
            "corners": { "kind": "vertex", "picked": cs },
        });
        ("blend_setback", params)
    };
    Ok(Case {
        area: "fillets",
        source: SOURCE,
        op,
        params,
        records: vec![s.record],
    })
}

fn capture_blend(
    body: &Body,
    order: Option<&Order>,
    kind: Blend,
    edges: &[usize],
    sizes: &[f64],
    setbacks: &[SetBack],
    corners: Corners,
    options: BlendOptions,
) {
    capture_call("blend", || {
        blend_case(body, order, kind, edges, sizes, setbacks, corners, options)
    });
}

/// The pin's `blend`, captured.
pub fn blend(
    body: &Body,
    kind: Blend,
    edges: &[usize],
    sizes: &[f64],
    setbacks: &[SetBack],
    corners: Corners,
) -> Result<Blended> {
    capture_blend(
        body,
        None,
        kind,
        edges,
        sizes,
        setbacks,
        corners,
        BlendOptions::default(),
    );
    real_ops::blend(body, kind, edges, sizes, setbacks, corners)
}

/// The pin's `blend_with`, captured.
pub fn blend_with(
    body: &Body,
    kind: Blend,
    edges: &[usize],
    sizes: &[f64],
    setbacks: &[SetBack],
    corners: Corners,
    options: BlendOptions,
) -> Result<Blended> {
    capture_blend(body, None, kind, edges, sizes, setbacks, corners, options);
    real_ops::blend_with(body, kind, edges, sizes, setbacks, corners, options)
}

/// The pin's `blend_ordered`, captured.
pub fn blend_ordered(
    body: &Body,
    order: &Order,
    kind: Blend,
    edges: &[usize],
    sizes: &[f64],
    setbacks: &[SetBack],
    corners: Corners,
    options: BlendOptions,
) -> Result<Blended> {
    capture_blend(
        body,
        Some(order),
        kind,
        edges,
        sizes,
        setbacks,
        corners,
        options,
    );
    real_ops::blend_ordered(body, order, kind, edges, sizes, setbacks, corners, options)
}
