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
//! the smallest run of the curve's own spans holding the interval: no knot added. A radius below
//! test 14's tolerance on such a span but past the edge's end is not the edge's: the part of the
//! piece past that end is passed over, and the test reads on up to the end (row PF13658: two rounds
//! at a degree to each other cross in a lobe about 140 mm long that turns on about 0.009 mm at its far
//! tip; the crease is the first 22 mm of it). The tolerance stays the whole piece's. The repair
//! reading ([`run_on`] without `sections`) lists it still.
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
//! **The memo** (row PF4571, the pin's `check_memo::edge_clean`). A scan is kept in the
//! caller's scratch under the bytes of everything it reads but the knees' answers: the curve's
//! record, the piece's ends, what the edge says of them, the resolution and the proofs. A kept
//! scan is read only within the edge's share (it might run out in a smaller one) and only when
//! each knee it asked, asked again of this edge, answers as it did; its recorded work is
//! charged and its sampled mark replays, so a warm check's answer and spending are a cold
//! one's. The `every` reading (the cusp heal's) is not kept, nor is a scan that asked at a cost
//! after a crease (`crate::crease_turn`): that answer hangs on both faces.
//!
//! **Work.** The edges share what is left of the budget as the gaps do (74 R6): one unit per
//! piece a property search looks at. In the full check, analytic ellipses and regular
//! rational quadratic arcs have their own radius test on the used interval (issue #743).
//! The latter still undergo all other shape tests on the enclosing spans. The repair
//! reading and the other curves retain PF4510.

pub(crate) mod conic;
pub(crate) mod section;

use core::convert::Infallible;
use std::sync::Arc;

use scx_brep::op::{Cx, Memo, Scratch, Weigh, bits_key};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape};
use scx_curve::{Curve, EndSupport, Pass, PropertyError, ShapeCheck, ShapeTest, ShapeVerdict};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Mark, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_nurbs::{Approach, NurbsCurve};
use scx_record::{Record, Writer};

use crate::crease_turn::kink::{self, Turned};
use crate::crease_turn::{self, Reading};
use crate::error::CheckError;
use crate::findings::{Finding, ShapeOpen, Undecided};
use crate::gaps::Found;
use crate::knee::{self, Knee};
use crate::trims::{BLOCK, bounds_plane, faces_tangent, pay};

fn record_radius(out: &mut Found, edge: EdgeId, radius: conic::Radius) {
    match radius {
        conic::Radius::Clear => {}
        conic::Radius::Below { at, .. } => out.list.push(Finding::CurveShape {
            edge,
            test: ShapeTest::Radius,
            at,
        }),
        conic::Radius::Open(open) => out.undecided.push(Undecided::CurveShape { edge, open }),
    }
}

/// `radius`, or `None` where the size-based test 14 stays in charge of a conic below the
/// resolution: it passes over a proved knee of the crossing (PF2147) and a corner on a crease
/// (PF11407).
pub(crate) fn as_before(
    edge: Edge<'_>,
    radius: conic::Radius,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<conic::Radius>, CheckError> {
    let conic::Radius::Below { at, .. } = radius else {
        return Ok(Some(radius));
    };
    Ok(
        // the conic's test reads the edge's own interval alone
        match passed_at(edge, None, ShapeTest::Radius, at, zone, budget, stop) {
            Ok(None) => Some(radius),
            Ok(Some(_)) => None,
            Err(PropertyError::Stopped) => return Err(CheckError::Cancelled),
            Err(PropertyError::Exhausted(_)) => Some(conic::Radius::Open(ShapeOpen::Exhausted)),
            Err(cause) => Some(conic::Radius::Open(ShapeOpen::Refused(cause))),
        },
    )
}

/// The shape answers of the body's NURBS edge curves, by edge order, the edges sharing what
/// is left of `budget`.
/// Each test 14 failure passed over as a true knee is pushed to `knees` ([`crate::knee`]).
/// Under [`Proofs::Sample`] tests 12 and 14 are the pin's sampled reading
/// ([`ShapeCheck::run_passing_in`], row PF4439): each edge so read is listed in
/// [`Found::unchecked`] owing `Owed::SampledCurveMinimum`.
pub(crate) fn run(
    body: &Brep,
    scratch: &mut Scratch,
    sections: &mut section::Sections<'_>,
    proofs: Proofs,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = run_on(
        body,
        scratch,
        None,
        Some(sections),
        proofs,
        knees,
        budget,
        stop,
    )?;
    // one unit an edge, an ellipse or not, before anything is read of it; with none left each
    // ellipse is open
    for edge in body.edges() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let paid = budget.remaining() > 0 && budget.charge(1).is_ok();
        if let EdgeShape::Curve {
            curve: Curve::Ellipse(e),
            interval,
        } = edge.shape()
        {
            let radius = if paid {
                conic::ellipse(e, *interval, body.resolution().zone().mm())
            } else {
                conic::Radius::Open(ShapeOpen::Exhausted)
            };
            let radius = sections.edge_radius(edge, radius, budget, stop)?;
            record_radius(&mut out, edge.id(), radius);
        }
    }
    Ok(out)
}

/// [`run`] on the edges `only` (all where `None`); without `sections`, each proved failure is a
/// finding ([`ShapeCheck::failures_in`]: one per run for tests 12 and 14, one a test under
/// [`Proofs::Sample`]), not only the first
/// (`crate::shapes`, the cusp heal's reading).
#[expect(clippy::too_many_arguments, reason = "the check's inputs, each read")]
pub(crate) fn run_on(
    body: &Brep,
    scratch: &mut Scratch,
    only: Option<&[EdgeId]>,
    sections: Option<&mut section::Sections<'_>>,
    proofs: Proofs,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let edges = body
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
    let res = body.resolution();
    read(edges, res, scratch, sections, proofs, knees, budget, stop)
}

/// What the check finds of the shape of `edge`'s curve over `over`, its interval or a stretch within
/// it, with the edge's own faces and its own ends where `over` has them: the first failure not passed
/// over, as [`run`] reads it for a whole edge. `None` where it passes, is left open, or cannot be paid.
///
/// # Errors
///
/// [`CheckError::Cancelled`].
pub(crate) fn fails_over(
    edge: Edge<'_>,
    over: Extent1d,
    res: Resolution,
    sections: &mut section::Sections<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<(ShapeTest, f64)>, CheckError> {
    let first = |found: Found| {
        found.list.iter().find_map(|f| match *f {
            Finding::CurveShape { test, at, .. } => Some((test, at)),
            _ => None,
        })
    };
    let stop = cx.stop;
    let found = match edge.shape() {
        EdgeShape::Curve {
            curve: Curve::Ellipse(e),
            ..
        } => {
            let mut out = Found::default();
            let radius = conic::ellipse(e, over, res.zone().mm());
            let radius = sections.edge_radius(edge, radius, budget, stop)?;
            record_radius(&mut out, edge.id(), radius);
            Ok(out)
        }
        EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            ..
        } => read(
            vec![(edge, c, over)],
            res,
            cx.scratch,
            Some(sections),
            cx.settings.proofs,
            &mut Vec::new(),
            budget,
            stop,
        ),
        _ => return Ok(None),
    };
    match found {
        Ok(found) => Ok(first(found)),
        Err(CheckError::Exhausted { .. }) => Ok(None),
        Err(e) => Err(e),
    }
}

/// [`run_on`] of the edges given, each over the stretch given.
#[expect(clippy::too_many_arguments, reason = "the check's inputs, each read")]
fn read(
    edges: Vec<(Edge<'_>, &Arc<NurbsCurve<3>>, Extent1d)>,
    res: Resolution,
    scratch: &mut Scratch,
    mut sections: Option<&mut section::Sections<'_>>,
    proofs: Proofs,
    knees: &mut Vec<Knee>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let n = edges.len();
    for (i, (edge, curve, interval)) in edges.into_iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        let id = edge.id();
        let (lo, hi) = spans_over(curve, interval);
        let piece = match Extent1d::new(lo, hi) {
            Some(over) if over != curve.domain() => whole_piece(curve, over).map(Arc::new),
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
        // a stretch within the edge has no face support where the edge runs on
        let own = match edge.shape() {
            EdgeShape::Curve { interval, .. } => [interval.min(), interval.max()],
            EdgeShape::Collapsed => [lo, hi],
        };
        let check = ShapeCheck {
            curve: piece,
            ends: [(lo, interval.min(), own[0]), (hi, interval.max(), own[1])].map(
                |(end, t, own)| {
                    if end != t || t != own {
                        EndSupport::Free
                    } else if faces_tangent(edge, t) {
                        EndSupport::FacesTangent
                    } else if plane {
                        EndSupport::BoundsPlane
                    } else {
                        EndSupport::Free
                    }
                },
            ),
            res,
        };
        let Some(sections) = sections.as_deref_mut() else {
            let all = check
                .failures_in(proofs, &mut sub, stop)
                .settle_with(|m| out.unchecked.push((id, m.site().owed())));
            match all {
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
            budget.record(sub.used().min(share));
            continue;
        };
        // a test 14 failure the edge's certificate and its faces' closed forms prove to be the
        // crossing's own knee is passed over (PF2147), and one of test 8 or 14 where the crossing
        // turns a corner on a crease (PF11407), test 14 then read on on both sides of it; asked only of a failure, and the knees
        // kept are those of the failures the check passed over (it may ask of a run's reading
        // first, row PF4158). The scan reads nothing of the edge but the curve, its ends, the
        // resolution, the proofs and these answers, so a kept scan whose answers are asked
        // again and match is the scan (module docs, the memo).
        let zone = res.zone().mm();
        // The conic decision reads the original homogeneous data and the exact
        // interval. Keep it out of the memo keyed by enclosing knot spans, which holds the
        // other tests' scan under a key of its own.
        let radius = match conic::spatial(curve, interval, zone, &mut sub, stop)? {
            Some(radius) => {
                let radius = sections.edge_radius(edge, radius, &mut sub, stop)?;
                as_before(edge, radius, zone, &mut sub, stop)?
            }
            None => None,
        };
        let conic = radius.is_some();
        // the scan has what the radius left, and its own work alone is kept with it: the radius
        // reads the exact interval, which the key does not hold
        let (before, left) = (sub.used(), sub.remaining());
        let mut key = kept_bits(curve, [lo, hi], check.ends, zone, proofs);
        if let Some(radius) = radius {
            record_radius(&mut out, id, radius);
            if let Some(bits) = &mut key {
                bits.push(1);
            }
        }
        let mut miss = None;
        let mut kept = None;
        if let Some(bits) = key {
            match scratch.memo::<Vec<u8>, Scan>(bits_key(&bits), bits) {
                // a kept scan within what is left is the scan here; past it the scan
                // may run out here, so it is run
                Memo::Hit(hit) if hit.work() <= left => {
                    let work = hit.work();
                    let Ok(scan) = hit.charge(|_| Ok::<(), Infallible>(()));
                    // a kept scan was asked nothing that costs work: with none to spend, an answer
                    // that now would is no answer of the kept one's
                    let mut none = Budget::new(0);
                    if scan.asks.iter().all(|&(test, at, k)| {
                        passed_at(edge, Some(interval), test, at, zone, &mut none, stop)
                            .is_ok_and(|now| same(now, k))
                    }) {
                        kept = Some((scan, work));
                    }
                }
                Memo::Hit(_) => {}
                Memo::Miss(m) => miss = Some(m),
            }
        }
        let mut open_corner = None;
        let (verdict, asked) = if let Some((scan, work)) = kept {
            if let Some(m) = scan.mark {
                out.unchecked.push((id, m.site().owed()));
            }
            sub.record(work);
            let asked: Vec<(ShapeTest, f64, Knee)> = scan
                .asks
                .iter()
                .filter_map(|&(test, at, k)| {
                    Some((
                        test,
                        at,
                        Knee {
                            edge: id,
                            ..k?.knee()?
                        },
                    ))
                })
                .collect();
            (Ok((scan.verdict, scan.passed)), asked)
        } else {
            let (mut asks, mut paid) = (Vec::new(), false);
            let mut pass = |test: ShapeTest, at: f64, budget: &mut Budget| {
                if test == ShapeTest::Kink {
                    // paid for whatever it answers, so the scan is not kept
                    paid = true;
                    let turned = kink::turned_by_faces(edge, at, zone, budget, stop)
                        .map_err(crease_turn::cut_off)?;
                    return Ok(match turned {
                        Turned::Not => Pass::No,
                        Turned::Faces => {
                            asks.push((test, at, Some(Passed::Knee(corner_at(edge, at, 0.0)))));
                            Pass::Run
                        }
                        Turned::Open => {
                            open_corner.get_or_insert(at);
                            Pass::Run
                        }
                    });
                }
                let before = budget.used();
                let k = passed_at(edge, Some(interval), test, at, zone, budget, stop);
                paid |= k.is_err() || budget.used() != before;
                let k = k?;
                asks.push((test, at, k));
                Ok(match k {
                    None => Pass::No,
                    Some(Passed::Knee(_)) => Pass::Run,
                    Some(Passed::Corner(_, over) | Passed::Outside(over)) => Pass::Stretch(over),
                })
            };
            let decision = if conic {
                check.run_except_radius_in(proofs, &mut pass, &mut sub, stop)
            } else {
                check.run_passing_in(proofs, &mut pass, &mut sub, stop)
            };
            let mark = decision.mark();
            let scanned = decision.settle_with(|m| out.unchecked.push((id, m.site().owed())));
            // what a crease was asked for hangs on both faces, and is asked again at its cost
            let miss = miss.filter(|_| !paid);
            if let (Some(miss), Ok((verdict, passed))) = (miss, &scanned) {
                let scan = Scan {
                    verdict: *verdict,
                    passed: passed.clone(),
                    mark,
                    asks: asks.clone(),
                };
                miss.keep(scratch, scan, sub.used().saturating_sub(before));
            }
            let asked = asks
                .into_iter()
                .filter_map(|(test, at, k)| Some((test, at, k?.knee()?)))
                .collect();
            (scanned, asked)
        };
        let verdict = verdict.map(|(verdict, passed)| {
            if verdict == ShapeVerdict::Passes {
                knees.extend(passed.iter().filter_map(|&(test, at)| {
                    asked
                        .iter()
                        .find(|&&(t, a, _)| (t, a) == (test, at))
                        .map(|&(_, _, k)| k)
                }));
            }
            verdict
        });
        match verdict {
            Ok(ShapeVerdict::Passes) => {
                if let Some(at) = open_corner {
                    out.undecided.push(Undecided::CurveShape {
                        edge: id,
                        open: ShapeOpen::Corner { at },
                    });
                }
            }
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
        budget.record(sub.used().min(share));
    }
    Ok(out)
}

/// A kept scan of one edge's curve (module docs, the memo): the verdict, the failures passed
/// over, the sampled arm's mark if it ran, and each knee asked with its answer.
#[derive(Clone)]
struct Scan {
    verdict: ShapeVerdict,
    passed: Vec<(ShapeTest, f64)>,
    mark: Option<Mark>,
    asks: Vec<(ShapeTest, f64, Option<Passed>)>,
}

impl Weigh for Scan {
    fn heap_bytes(&self) -> usize {
        self.passed.capacity() * size_of::<(ShapeTest, f64)>()
            + self.asks.capacity() * size_of::<(ShapeTest, f64, Option<Passed>)>()
    }
}

/// Everything a scan reads but the knees' answers: the curve's record, the piece's ends, what
/// the edge says of them, the resolution and the proofs. `None` when the curve has no record.
fn kept_bits(
    curve: &NurbsCurve<3>,
    piece: [f64; 2],
    ends: [EndSupport; 2],
    res: f64,
    proofs: Proofs,
) -> Option<Vec<u8>> {
    let mut w = Writer::new();
    curve.put(&mut w).ok()?;
    let mut bits = w.finish();
    for x in [piece[0], piece[1], res] {
        bits.extend(x.to_bits().to_le_bytes());
    }
    bits.extend(ends.map(|e| match e {
        EndSupport::Free => 0u8,
        EndSupport::FacesTangent => 1,
        EndSupport::BoundsPlane => 2,
    }));
    // the mode as its place in `Proofs::ALL`: the key only tells the modes apart, so the scan
    // keeps asking its own forks which arm runs (site-lint L3)
    let mode = Proofs::ALL.iter().position(|&p| p == proofs);
    bits.push(mode.and_then(|i| u8::try_from(i).ok()).unwrap_or(u8::MAX));
    Some(bits)
}

/// Whether a failure asked again is passed over as the kept one was (the edge's id aside).
fn same(now: Option<Passed>, kept: Option<Passed>) -> bool {
    match (now, kept) {
        (None, None) => true,
        (Some(now), Some(kept)) => {
            let read = |k: Knee| (k.face, k.at, k.reading, k.radius);
            now.stretch() == kept.stretch() && now.knee().map(read) == kept.knee().map(read)
        }
        _ => false,
    }
}

/// What a failure is passed over for ([`passed_at`]).
#[derive(Clone, Copy)]
enum Passed {
    /// A true knee: its whole run is passed over.
    Knee(Knee),
    /// The corner of a crease, and the stretch it stands for.
    Corner(Knee, [f64; 2]),
    /// The part of the piece past an end of the edge.
    Outside([f64; 2]),
}

impl Passed {
    /// The turn it is of the edge's own, if it is one.
    const fn knee(self) -> Option<Knee> {
        match self {
            Self::Knee(k) | Self::Corner(k, _) => Some(k),
            Self::Outside(_) => None,
        }
    }

    /// The stretch it stands for; test 14 reads on beside it.
    const fn stretch(self) -> Option<[f64; 2]> {
        match self {
            Self::Knee(_) => None,
            Self::Corner(_, over) | Self::Outside(over) => Some(over),
        }
    }
}

/// What a failure of `edge`'s curve at `at` is passed over for, on a body of resolution `res`:
/// a true knee ([`knee_at`]), or the corner the crossing of the edge's faces turns on a crease of
/// one (`crate::crease_turn`, test 14), whose work is charged to `budget`. A corner of the curve
/// itself (test 8) is asked of `crate::crease_turn::kink`, whose answer has a third side. Else a
/// radius read outside `interval`, the stretch of the curve that is asked about, is not the edge's:
/// the piece's part past that end is passed over, and test 14 reads on within (row PF13658).
fn passed_at(
    edge: Edge<'_>,
    interval: Option<Extent1d>,
    test: ShapeTest,
    at: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Passed>, PropertyError> {
    if let Some(k) = knee_at(edge, test, at) {
        return Ok(Some(Passed::Knee(k)));
    }
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    if test != ShapeTest::Radius {
        return Ok(None);
    }
    let [[below, turn], [above, on]] =
        [Approach::Below, Approach::Above].map(|side| curve.jet::<2>(at, side).d);
    let reading = knee::radius3(below, turn).min(knee::radius3(above, on));
    let read = Reading {
        at,
        place: curve.point(at),
        trim: None,
        slack: 0.0,
    };
    let Some(round) =
        crease_turn::round(edge, &read, res, budget, stop).map_err(crease_turn::cut_off)?
    else {
        let outside = interval.filter(|_| test == ShapeTest::Radius);
        return Ok(outside.and_then(|i| outside_of(curve, i, at)));
    };
    Ok(Some(Passed::Corner(
        corner_at(edge, at, reading),
        round.over,
    )))
}

/// The corner of `edge`'s curve at `at`, read as `reading`, that its faces turn, as a knee of no radius.
fn corner_at(edge: Edge<'_>, at: f64, reading: f64) -> Knee {
    Knee {
        edge: edge.id(),
        face: None,
        at,
        reading,
        radius: 0.0,
    }
}

/// The part of the piece the check reads of `curve` ([`spans_over`]) that holds `at` and lies past an
/// end of `interval`; `None` where `at` is within it, its ends included.
fn outside_of(curve: &Curve, interval: Extent1d, at: f64) -> Option<Passed> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    let (lo, hi) = spans_over(c, interval);
    if at < interval.min() {
        Some(Passed::Outside([lo, interval.min()]))
    } else if at > interval.max() {
        Some(Passed::Outside([interval.max(), hi]))
    } else {
        None
    }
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

/// Whether the certified test 14 passes `curve` over `interval`, read on the piece the check reads
/// ([`spans_over`]) with nothing granted at its ends, where `passes(t)` may pass over a failure at
/// `t`. The other tests' failures are passed over; one left undecided is `false`.
pub(crate) fn radius_pass(
    curve: &Arc<NurbsCurve<3>>,
    interval: Extent1d,
    res: Resolution,
    mut passes: impl FnMut(f64) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    let (lo, hi) = spans_over(curve, interval);
    let piece = match Extent1d::new(lo, hi) {
        Some(over) if over != curve.domain() => {
            // the piece's copy of the curve; the tests pay for their own walks
            pay((curve.points().len() / BLOCK) as u64, budget, stop)?;
            match whole_piece(curve, over) {
                Ok(p) => Arc::new(p),
                Err(_) => return Ok(false),
            }
        }
        _ => Arc::clone(curve),
    };
    let check = ShapeCheck {
        curve: piece,
        ends: [EndSupport::Free; 2],
        res,
    };
    let mut pass = |test, at| test != ShapeTest::Radius || passes(at);
    match check.run_passing(&mut pass, budget, stop) {
        Ok((verdict, _)) => Ok(verdict == ShapeVerdict::Passes),
        Err(PropertyError::Stopped) => Err(CheckError::Cancelled),
        Err(PropertyError::Exhausted(e)) => Err(CheckError::Exhausted { limit: e.limit }),
        Err(_) => Ok(false),
    }
}

/// The inner ends of test 14's runs on `edge`'s NURBS curve, strictly inside its interval,
/// at which the run before ends below the check's tolerance
/// ([`ShapeCheck::radius_run_ends`], on the piece of the curve the check reads: its whole
/// spans over the interval). The cusp heal cuts there too (row PF5700). None for an edge
/// that is not a NURBS curve.
#[must_use]
pub fn radius_run_ends(body: &Brep, edge: EdgeId) -> Vec<f64> {
    let Some(EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        interval,
    }) = body.edge(edge).map(Edge::shape)
    else {
        return Vec::new();
    };
    let (lo, hi) = spans_over(c, *interval);
    let piece = match Extent1d::new(lo, hi) {
        Some(over) if over != c.domain() => match c.trimmed(over) {
            Ok(p) => Arc::new(p),
            Err(_) => return Vec::new(),
        },
        _ => Arc::clone(c),
    };
    let check = ShapeCheck {
        curve: piece,
        ends: [EndSupport::Free; 2],
        res: body.resolution(),
    };
    check
        .radius_run_ends()
        .into_iter()
        .filter(|&k| k > interval.min() && k < interval.max())
        .collect()
}

/// Whether an edge on `curve` over `over` is proved to pass every shape test this check reads of it,
/// whatever its faces: on the piece the check reads, its ends free, a conic's radius read as the check
/// reads it. For a constructor that may store either of two curves for one edge and would not store one
/// the check then fails. `false` too where a test is left undecided or the piece is refused.
///
/// # Errors
///
/// [`CheckError::Exhausted`]: the budget, charged a unit for each 64 knots before they are read and one for
/// each piece of the curve a test looks at. [`CheckError::Cancelled`]: `stop`.
pub fn passes_as_an_edge(
    curve: &Arc<NurbsCurve<3>>,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    budget
        .charge(curve.knots().len().div_ceil(64) as u64)
        .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
    let (lo, hi) = spans_over(curve, over);
    let piece = match Extent1d::new(lo, hi) {
        Some(over) if over != curve.domain() => match whole_piece(curve, over) {
            Ok(p) => Arc::new(p),
            Err(_) => return Ok(false),
        },
        _ => Arc::clone(curve),
    };
    let check = ShapeCheck {
        curve: piece,
        ends: [EndSupport::Free; 2],
        res,
    };
    let mut pass = |_: ShapeTest, _: f64, _: &mut Budget| Ok(Pass::No);
    let scanned = match conic::spatial(curve, over, res.zone().mm(), budget, stop)? {
        Some(conic::Radius::Clear) => {
            let read = check.run_except_radius_in(Proofs::Prove, &mut pass, budget, stop);
            read.settle_with(|_| ())
        }
        Some(conic::Radius::Open(ShapeOpen::Exhausted)) => {
            return Err(CheckError::Exhausted {
                limit: budget.limit(),
            });
        }
        Some(_) => return Ok(false),
        None => {
            let read = check.run_passing_in(Proofs::Prove, &mut pass, budget, stop);
            read.settle_with(|_| ())
        }
    };
    match scanned {
        Ok((verdict, _)) => Ok(verdict == ShapeVerdict::Passes),
        Err(PropertyError::Stopped) => Err(CheckError::Cancelled),
        Err(PropertyError::Exhausted(e)) => Err(CheckError::Exhausted { limit: e.limit }),
        Err(_) => Ok(false),
    }
}

/// The ends of the smallest run of whole spans of `curve` that holds `interval`: the greatest
/// knot at or below its start and the least at or above its end (the domain's ends past
/// them). The piece over them adds no knot, so an interval a rounding off a knot leaves no
/// sliver span. The UV trims are read on the same piece ([`crate::trims`], row PF5004).
pub(crate) fn spans_over<const D: usize>(curve: &NurbsCurve<D>, interval: Extent1d) -> (f64, f64) {
    let domain = curve.domain();
    let knots = curve.knots();
    let before = knots.partition_point(|&k| k <= interval.min());
    let past = knots.partition_point(|&k| k < interval.max());
    let lo = before.checked_sub(1).and_then(|i| knots.get(i));
    let hi = knots.get(past);
    (
        lo.map_or_else(|| domain.min(), |&k| k.max(domain.min())),
        hi.map_or_else(|| domain.max(), |&k| k.min(domain.max())),
    )
}

mod slice;
#[cfg(test)]
mod tests;
pub(crate) fn whole_piece<const D: usize>(
    c: &NurbsCurve<D>,
    over: Extent1d,
) -> Result<NurbsCurve<D>, scx_nurbs::NurbsError> {
    slice::restrict(c, over).map_or_else(|| c.trimmed(over), Ok)
}
