// Written for solidcorex. Apache-2.0.
//! How two shapes stand to each other ([`scx_lab::apart`], PF9590) on the pin: its own bracket
//! of their distance, and the query SolidCraft asks for each answer: the interiors for two bodies
//! clear of each other (its interference check), the depth for two that overlap (its motion study).

use scx_lab::apart::{Seen, Stand};
use solidcore_ops as ops;
use solidcore_ops::Body;

/// The contact tolerance the depth is asked at (mm): SolidCraft's bracket is refined until it
/// is all under it, or above it and an eighth of it wide.
const DEPTH: f64 = 1e-3;

/// What the pin says of `a` and `b`, asked as finely as `want` needs.
///
/// `boundary_distance` may miss the width asked and say `ContactUndecided`. The bracket it
/// returns with that is as certified as any, so the whole of it is judged: a distance is met where
/// it lies within the script's allowance, wider than the width asked or not. The distance says
/// nothing of the insides there; `interiors_disjoint`, a query of its own, has to settle them.
/// For an overlap the least depth `penetration` proves is enough by itself, where it is above 0.
#[must_use]
pub fn seen(a: &Body, b: &Body, want: &Stand) -> Seen {
    let mut errors = Vec::new();
    // the pin's width is a share of the distance above 1 mm
    let width = match want {
        Stand::Clear { distance, .. } => want.width() / distance.max(1.0),
        Stand::Overlap => want.width(),
    };
    let mut work = usize::MAX;
    let distance = match a.boundary_distance(b, width) {
        Ok(gap) => Some([gap.lower, gap.upper]),
        Err(e) => {
            errors.push(e.to_string());
            match e {
                ops::Error::ContactUndecided { lower, upper, .. } => Some([lower, upper]),
                _ => None,
            }
        }
    };
    let overlap = match want {
        Stand::Clear { .. } => a.interiors_disjoint(b).map(|d| d.map(|disjoint| !disjoint)),
        // a point of one boundary proved this deep in the other body; the kernel bounds its work
        Stand::Overlap => a
            .penetration(b, DEPTH, &mut work)
            .map(|depth| depth.and_then(|(lower, _)| (lower > 0.0).then_some(true))),
    }
    .unwrap_or_else(|e| {
        errors.push(e.to_string());
        None
    });
    Seen {
        distance,
        overlap,
        error: (!errors.is_empty()).then(|| errors.join("; ")),
    }
}
