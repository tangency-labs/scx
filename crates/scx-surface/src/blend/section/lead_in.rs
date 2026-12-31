// Written for solidcorex. Apache-2.0.
//! The lead-in section ([`Fullness::LeadIn`](crate::blend::Fullness::LeadIn)): a Gⁿ section that
//! starts further out than the circular round it stands in for and passes through that round's
//! middle.
//!
//! # The weight
//!
//! Let `r` be the radius of the circle to touch, `L` the length of the lead-in and
//! `λ = 1 + 0.91 L` its [`reach`]. The ball whose feet are the rails has the radius `λ r`, so
//! between two planes the section starts `λ` times as far from the edge as the circle does. Let
//! `2 u` be the angle between the ball's radii and `x = cos 2u` its cosine, the product of the
//! supports' unit normals towards the ball. With the edge at the origin and the feet at `e_1` and
//! `e_2`, each `λ r tan u` long, the section of order `n` ([`super::form`]) is
//!
//! ```text
//! S(t) = f (1 - p_1) e_1 + (1 - f) p_2 e_2.
//! ```
//!
//! At `t = 1/2`, whatever the order, `f = 1/2` and `1 - p_1 = p_2 = (1 - w) / (2 - w)`, so the
//! middle lies on the bisector at `λ r tan u sin u (1 - w) / (2 - w)` from the edge: `e_1` and
//! `e_2` stand `90° - u` off it. The circle's middle lies at `r / cos u - r`. They are one point
//! where
//!
//! ```text
//! (1 - w) / (2 - w) = (1 - cos u) / (λ sin^2 u) = 1 / (λ (1 + cos u)),
//! w = 1 - 1 / (λ (1 + cos u) - 1),     cos u = sqrt((1 + x) / 2).
//! ```
//!
//! `λ > 1`, so the weight is below 1 at every wedge, in closed form: its interval is the formula's
//! on intervals, with no root to prove.
//!
//! # The crossing
//!
//! `f = a / (a + b)` goes from 1 at one foot to 0 at the other. With `a = (1 - t)^(n+1)` a short
//! lead-in has too little room: its curvature runs past the circle's beside each support and sags
//! in the middle. With `a = (1 - t)^(n+1) (1 - t + e t)` the section leaves the supports `e` times
//! as fast ([`Crossing::Soft`]), one degree higher, and meets them to the same order. [`crossing`]
//! gives the `e` of a length: just above the least at which the G2 section on a square edge climbs
//! to one peak. That least, found by sampling the curvature, is 1 from `λ = 1.547` up, and below
//! it 1.15 at 1.5, 1.64 at 1.4, 2.59 at 1.3 and 5.60 at 1.2. `e` depends on the length alone, so
//! the sections along an edge whose angle changes are of one form.
//!
//! On an edge that is nearly flat the curvature has two faint peaks: between planes that meet at
//! 150 degrees the middle's is 0.97 of the peak's at `L = 1`, and 0.89 at `L = 0.5`.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::ring::Ring;

use super::area::WeightFailure;
use super::form::Crossing;
use super::tay::{self, Tay};

/// The lead-in a length of 1 stands for: the share of the circular round's setback that the
/// section starts further out. On a square edge the G2 section with the least integral of the
/// curvature's square has 0.914, and the one whose curvature changes least 0.950.
const USUAL: f64 = 0.91;

/// How many times as far from the edge the section starts as the circular round, for the lead-in
/// `length`: `λ` (module docs).
pub(crate) fn reach(length: f64) -> f64 {
    1.0 + USUAL * length
}

/// How the section of the lead-in `length` crosses between its supports (module docs): `1 / e` is
/// `2.1 (λ - 1) - 0.25`, a line just under the reciprocals of the least `e` that keep one peak.
pub(crate) fn crossing(length: f64) -> Crossing {
    let flat = 2.1 * (reach(length) - 1.0) - 0.25;
    if flat < 1.0 {
        Crossing::Soft(1.0 / flat)
    } else {
        Crossing::Plain
    }
}

/// The weight from `cos u` (module docs), read once.
fn weight_of<Z: Ring>(length: f64, cos_u: Z) -> Z {
    let one = Z::lift(1.0);
    one - one / (Z::lift(reach(length)) * (one + cos_u) - one)
}

/// The weight of the lead-in `length` where the supports' unit normals have the cosine `x` in
/// `(-1, 1)`, and the interval proved to hold the exact one.
pub(crate) fn lead_in_weight(length: f64, x: f64) -> Result<(f64, Ivl), WeightFailure> {
    if !(x > -1.0 && x < 1.0) {
        return Err(WeightFailure::NoWedge);
    }
    let half = |x: Ivl| (Ivl::from(0.5) * (Ivl::from(1.0) + x)).sqrt();
    let w = weight_of(length, scx_num::vector3d::sqrt(0.5 * (1.0 + x)));
    let proved = weight_of(length, half(Ivl::from(x)));
    if !(w.is_finite() && proved.is_finite() && proved.lo <= w && w <= proved.hi) {
        return Err(WeightFailure::Undecided);
    }
    Ok((w, proved))
}

/// The series of the weight along the spine from the series `x` of the cosine, every coefficient
/// enclosed; `None` where the cosine leaves `(-1, 1)` or a coefficient is not finite.
pub(crate) fn weight_series<const K: usize>(length: f64, x: [Ivl; K]) -> Option<[Ivl; K]> {
    let x0 = x.first()?;
    if !(x0.lo > -1.0 && x0.hi < 1.0) {
        return None;
    }
    let half: Tay<Ivl, K> = Tay::lift(0.5) * (Tay::lift(1.0) + Tay { c: x });
    let ws = weight_of(length, tay::tay_sqrt(&half));
    ws.c.iter().all(|c| c.is_finite()).then_some(ws.c)
}
