// Written for solidcorex. Apache-2.0.
//! The Boolean entries, captured as `booleans` cases (see the crate docs).

use crate::{capture_call, output::Case, snap};
use real_ops::boolean::BooleanOp;
use real_ops::{Body, Contract, Result};
use serde_json::{Value, json};

fn op_word(op: BooleanOp) -> &'static str {
    match op {
        BooleanOp::Union => "union",
        BooleanOp::Subtract => "subtract",
        BooleanOp::Intersect => "intersect",
    }
}

fn capture(op: &'static str, params: Value, bodies: &[&Body], contract: Contract) {
    capture_call(op, || {
        if contract != Contract::default() {
            return Err(format!("contract {contract:?}"));
        }
        let records = bodies
            .iter()
            .map(|body| snap(body).map(|s| s.record))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        Ok(Case {
            area: "booleans",
            source: crate::SOURCE,
            op,
            params,
            records,
        })
    });
}

/// The pin's `boolean`, captured.
pub fn boolean(a: Body, b: Body, op: BooleanOp) -> Result<Option<Body>> {
    capture(
        "boolean",
        json!({ "op": op_word(op) }),
        &[&a, &b],
        Contract::default(),
    );
    real_ops::boolean::boolean(a, b, op)
}

/// The pin's `boolean_with`, captured.
pub fn boolean_with(a: Body, b: Body, op: BooleanOp, contract: Contract) -> Result<Option<Body>> {
    capture("boolean", json!({ "op": op_word(op) }), &[&a, &b], contract);
    real_ops::boolean::boolean_with(a, b, op, contract)
}

/// The pin's `union_all`, captured.
pub fn union_all(bodies: Vec<Body>) -> Result<Body> {
    let refs: Vec<&Body> = bodies.iter().collect();
    capture("union_all", json!({}), &refs, Contract::default());
    real_ops::boolean::union_all(bodies)
}

/// The pin's `union_all_with`, captured.
pub fn union_all_with(bodies: Vec<Body>, contract: Contract) -> Result<Body> {
    let refs: Vec<&Body> = bodies.iter().collect();
    capture("union_all", json!({}), &refs, contract);
    real_ops::boolean::union_all_with(bodies, contract)
}
