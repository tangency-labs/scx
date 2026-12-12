// Written for solidcorex. Apache-2.0.
//! The shape of each edge's NURBS curve in space (row `PF1882`): the pin's curve check
//! (`BSplineCurve::assert_valid_on_edge`, `nurbs::b_spline_curve::p3`), which its body check
//! runs on every edge's curve (`topology::brep::validation::assert_valid::edge`,
//! `edge_curve_check`). [`run`] runs [`ShapeCheck`] under [`Scope::Full`](crate::Scope::Full)
//! on each edge whose curve is a NURBS curve, on the curve's whole spans over the edge's
//! interval ([`NurbsCurve::trimmed`](scx_nurbs::NurbsCurve::trimmed) at knots, the curve itself
//! where they are all of it).
//!
//! **Whole spans, not the whole curve.** The pin checks the edge's whole curve. Here edges may
//! share one curve and each run over an interval of it (a profile's closed rim, one edge per
//! side): the corners between the sides are knots of the shared curve outside each edge, and
//! reading them would fail an edge for a turn it does not have (test 8 on a square rim's
//! sides). Nor is the piece cut at the interval itself: an interval that ends a rounding off a
//! knot (a sweep's or a boolean's edge on a traced curve) would leave a sliver span whose
//! control points coincide, failing tests 3, 4 or 15 for a cut the check made. The piece is
//! the smallest run of the curve's own spans holding the interval: no knot added.
//!
//! **Tangent ends.** The pin's `edge_ends` tells the check which ends of the curve are
//! vertices of its edge at which the edge's faces are tangent (WR-668): an end of the piece is
//! a tangent end where it is the edge's end and [`faces_tangent`] holds there. Solidcore after
//! tangency-labs/solidcraft#26442 adds an edge that bounds a plane ([`bounds_plane`]: a
//! letter's outline whose cubic's handle is collapsed on its end point), on an exact rule
//! ([`EndSupport::BoundsPlane`]). Only there does [`ShapeCheck`] pass over a zero-speed end's
//! coincident control points and its radius stretch.
//!
//! **Answers.** A proved failure is a [`Finding::CurveShape`] with the pin's test; a test the
//! enclosures cannot settle, a search the curve refuses or a spent share is an
//! [`Undecided::CurveShape`]. The searches are certified; the one floating-point reading is
//! a tangent end's stretch ([`zero_speed_stretch`](scx_curve::zero_speed_stretch), owed
//! [`Owed::TrimShape`](scx_num::cert::Owed::TrimShape) as the trims' is), which only passes
//! readings over, never fails one.
//!
//! **Work.** The edges share what is left of the budget as the gaps do (74 R6): one unit per
//! piece a property search looks at. Only NURBS edges are read, so a body of lines, arcs and
//! procedural curves costs what it did.

use std::sync::Arc;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape};
use scx_curve::{Curve, EndSupport, PropertyError, ShapeCheck, ShapeTest, ShapeVerdict};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::NurbsCurve;

use crate::error::CheckError;
use crate::findings::{Finding, ShapeOpen, Undecided};
use crate::gaps::Found;
use crate::knee::{self, Knee};
use crate::trims::{bounds_plane, faces_tangent};

/// The shape answers of the body's NURBS edge curves, by edge order, the edges sharing what
/// is left of `budget`.
/// Each test 14 failure passed over as a true knee is pushed to `knees` ([`crate::knee`]).
pub(crate) fn run(
    body: &Brep,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    run_on(body, None, false, knees, budget, stop)
}

/// [`run`] on the edges `only` (all where `None`); with `every`, each proved failure is a
/// finding ([`ShapeCheck::failures`]: one per run for tests 12 and 14), not only the first
/// (`crate::shapes`, the cusp heal's reading).
pub(crate) fn run_on(
    body: &Brep,
    only: Option<&[EdgeId]>,
    every: bool,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let res = body.resolution();
    let mut out = Found::default();
    let edges: Vec<(Edge<'_>, &Arc<NurbsCurve<3>>, Extent1d)> = body
        .edges()
        .filter(|e| only.is_none_or(|o| o.contains(&e.id())))
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                interval,
            } => Some((e, c, *interval)),
            _ => None,
        })
        .collect();
    let n = edges.len();
    for (i, (edge, curve, interval)) in edges.into_iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        let id = edge.id();
        let (lo, hi) = spans_over(curve, interval);
        let piece = match Extent1d::new(lo, hi) {
            Some(over) if over != curve.domain() => curve.trimmed(over).map(Arc::new),
            _ => Ok(Arc::clone(curve)),
        };
        let piece = match piece {
            Ok(c) => c,
            Err(cause) => {
                out.undecided.push(Undecided::CurveShape {
                    edge: id,
                    open: ShapeOpen::Piece(cause),
                });
                continue;
            }
        };
        let plane = bounds_plane(edge);
        let check = ShapeCheck {
            curve: piece,
            ends: [(lo, interval.min()), (hi, interval.max())].map(|(end, t)| {
                if end != t {
                    EndSupport::Free
                } else if faces_tangent(edge, t) {
                    EndSupport::FacesTangent
                } else if plane {
                    EndSupport::BoundsPlane
                } else {
                    EndSupport::Free
                }
            }),
            res,
        };
        if every {
            match check.failures(&mut sub, stop) {
                Ok(all) => {
                    for (test, at) in all {
                        match knee_at(edge, test, at) {
                            Some(k) => knees.push(k),
                            None => out.list.push(Finding::CurveShape { edge: id, test, at }),
                        }
                    }
                }
                Err(PropertyError::Stopped) => return Err(CheckError::Cancelled),
                Err(PropertyError::Exhausted(_)) => out.undecided.push(Undecided::CurveShape {
                    edge: id,
                    open: ShapeOpen::Exhausted,
                }),
                Err(cause) => out.undecided.push(Undecided::CurveShape {
                    edge: id,
                    open: ShapeOpen::Refused(cause),
                }),
            }
            let _ = budget.charge(sub.used().min(share));
            continue;
        }
        // a test 14 failure the edge's certificate and its faces' closed forms prove to be the
        // crossing's own knee is passed over (PF2147); asked only of a failure
        let mut passed = Vec::new();
        let mut pass = |test: ShapeTest, at: f64| match knee_at(edge, test, at) {
            Some(k) => {
                passed.push(k);
                true
            }
            None => false,
        };
        let verdict = check.run_passing(&mut pass, &mut sub, stop);
        if matches!(verdict, Ok(ShapeVerdict::Passes)) {
            knees.extend(passed);
        }
        match verdict {
            Ok(ShapeVerdict::Passes) => {}
            Ok(ShapeVerdict::Fails { test, at }) => {
                out.list.push(Finding::CurveShape { edge: id, test, at });
            }
            Ok(ShapeVerdict::Undecided { test, why }) => {
                out.undecided.push(Undecided::CurveShape {
                    edge: id,
                    open: ShapeOpen::Test { test, why },
                });
            }
            Err(PropertyError::Stopped) => return Err(CheckError::Cancelled),
            Err(PropertyError::Exhausted(_)) => out.undecided.push(Undecided::CurveShape {
                edge: id,
                open: ShapeOpen::Exhausted,
            }),
            Err(cause) => out.undecided.push(Undecided::CurveShape {
                edge: id,
                open: ShapeOpen::Refused(cause),
            }),
        }
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(out)
}

/// The true knee ([`crate::knee`]) a test 14 failure of `edge`'s curve at `at` is, if it is
/// one; `None` for any other test.
fn knee_at(edge: Edge<'_>, test: ShapeTest, at: f64) -> Option<Knee> {
    if test != ShapeTest::Radius {
        return None;
    }
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return None;
    };
    let (reading, at) = knee::least_radius(curve, at)?;
    let radius = knee::true_knee(edge, at, reading)?;
    Some(Knee {
        edge: edge.id(),
        face: None,
        at,
        reading,
        radius,
    })
}

/// The ends of the smallest run of whole spans of `curve` that holds `interval`: the greatest
/// knot at or below its start and the least at or above its end (the domain's ends past
/// them). The piece over them adds no knot, so an interval a rounding off a knot leaves no
/// sliver span.
fn spans_over(curve: &NurbsCurve<3>, interval: Extent1d) -> (f64, f64) {
    let domain = curve.domain();
    let knots = curve.knots();
    let lo = knots
        .iter()
        .copied()
        .filter(|&k| k <= interval.min())
        .fold(domain.min(), f64::max);
    let hi = knots
        .iter()
        .copied()
        .filter(|&k| k >= interval.max())
        .fold(domain.max(), f64::min);
    (lo, hi)
}
