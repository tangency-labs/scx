// Written for solidcorex. Apache-2.0.
//! Whether a point of a rail proves the rail another edge than a curve beside it (row PF6410).

use scx_brep::{Brep, Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, GapError, Short, point_curve_gap};

use crate::insert::{InsertError, spend, vertex_reach};
use crate::trace::Run;

/// An edge of the draft as written: its curve, its run of it, and what says where it stands.
pub(crate) struct Beside<'a> {
    curve: &'a Curve,
    over: Extent1d,
    known: Known<'a>,
}

enum Known<'a> {
    /// Written from rail `usize` of a traced run. The run's stations say how far each point
    /// of the written curve is off; nothing bounds the whole of it, since the run's bound is its
    /// stored trace's, not the net row's, the copy's or the continuation's that was written.
    Rail(&'a Run, usize),
    /// An edge of the body on its own curve, how far it may stand from where the edge is, and
    /// what that record owes.
    Kept(f64, Option<Owed>),
}

impl<'a> Beside<'a> {
    /// The edge written on `curve` over `over` from rail `rail` of `run`.
    pub(crate) const fn rail(curve: &'a Curve, over: Extent1d, run: &'a Run, rail: usize) -> Self {
        let known = Known::Rail(run, rail);
        Self { curve, over, known }
    }

    /// The edge on `curve` over `over` that `was`, or a piece of it, is now. `None` where the
    /// curve is another, or runs past the edge's own ends: the accuracy recorded holds between
    /// them only.
    pub(crate) fn kept(
        curve: &'a Curve,
        over: Extent1d,
        body: &Brep,
        was: Edge<'_>,
    ) -> Option<Self> {
        let EdgeShape::Curve { curve: c, interval } = was.shape() else {
            return None;
        };
        let covered = interval.min() <= over.min() && over.max() <= interval.max();
        (c == curve && covered).then(|| {
            let owes = was.accuracy().and_then(|r| r.basis.owes());
            let known = Known::Kept(crate::chain::accuracy(body, was), owes);
            Self { curve, over, known }
        })
    }
}

/// Whether one of the pair is a traced rail and the other an edge of the body, and the rail
/// is proved another edge at one of its run's stations: it stands off the edge's curve there by
/// more than the plan's tolerance and what both may be off by allow ([`stands_off`]), whatever
/// the insert's whole reach, which the loosest span of any run sets. A chamfer's rail that
/// touches a rim at both its ends and runs 6.7e-4 under it between them bounds a strip of wall.
///
/// The rail is charged its error at the station, measured from the curve written
/// ([`Run::bound_solved`]), and the edge its accuracy. `None` where nothing proves it: no
/// such pair (two rails are not told apart: neither written curve is bounded all along it),
/// no part of the rail within its run's spans, or no station far enough.
///
/// `Some` holds what the evidence owes: the run's sampled trace, on which alone its stations
/// are the traced branch's, and the edge's record.
pub(crate) fn told_apart(
    pair: [&Beside<'_>; 2],
    [tol, reach]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Option<Owed>; 2]>, InsertError> {
    let ((rail, run, j), (edge, theirs, owes)) = match pair {
        [
            r @ Beside {
                known: Known::Rail(run, j),
                ..
            },
            k @ Beside {
                known: Known::Kept(off, owes),
                ..
            },
        ]
        | [
            k @ Beside {
                known: Known::Kept(off, owes),
                ..
            },
            r @ Beside {
                known: Known::Rail(run, j),
                ..
            },
        ] => ((r, *run, *j), (k, *off, *owes)),
        _ => return Ok(None),
    };
    let ends = [edge.over.min(), edge.over.max()].map(|t| edge.curve.point(t));
    for s in run.spans() {
        // each span's middle: the ends of the edge are its vertices, which are shared
        let [a, b] = s.t();
        let (a, b) = (a.max(rail.over.min()), b.min(rail.over.max()));
        if a >= b {
            continue;
        }
        spend(budget, stop)?;
        let t = 0.5 * (a + b);
        let at = rail.curve.point(t);
        let Some(off) = run.bound_solved(j, t, at) else {
            continue;
        };
        let allowed = vertex_reach(tol, off + theirs);
        // the edge may stop short of the rail by the reach its end was joined within: near an
        // end the gap is read along the curve, and proves nothing
        if ends.iter().any(|e| at.distance(*e) <= reach + allowed) {
            continue;
        }
        if stands_off(at, edge.curve, &edge.over, allowed, budget, stop)? {
            return Ok(Some([run.sampled(), owes]));
        }
    }
    Ok(None)
}

/// Whether `at` is proved farther than `allowed` from every point of `other` over `along`: a
/// lower bound on the distance past it. A gap within a thousandth of `allowed`
/// ([`Aim::near`]), or one not decided for its precision, proves nothing: `false`.
///
/// `at` is the evaluated point the caller's error was measured from, so its own rounding is in
/// that error; the curve's is in the gap's bracket.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`], from the search.
pub(crate) fn stands_off(
    at: Point3,
    other: &Curve,
    along: &Extent1d,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    match point_curve_gap(at, other, along, Aim::near(allowed), budget, stop) {
        Ok(gap) => Ok(gap.exceeds(allowed) == Some(true)),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(InsertError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeId};
    use scx_curve::Circle;
    use scx_num::cert::Proofs;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Vec3;
    use scx_planar::{Region, Segment};
    use scx_surface::blend::Section;

    use super::*;

    const TOL: f64 = 5e-6;

    /// Half the circle of radius `r` about the origin.
    fn arc(r: f64) -> (Curve, Extent1d) {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        (c, Extent1d::new(0.0, core::f64::consts::PI).unwrap())
    }

    fn off(p: &Curve, q: &(Curve, Extent1d), allowed: f64) -> bool {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stands_off(p.point(1.3), &q.0, &q.1, allowed, &mut budget, &stop).unwrap()
    }

    /// Two rails of one circle of radius 1, one within 1e-7 of it and one 5e-5 off it: neither
    /// is told from the other, asked either way. Charged the tight rail's error alone, the gap
    /// passes the allowance.
    #[test]
    fn two_rails_of_one_curve_with_unequal_errors_are_not_told_apart() {
        let (tight, loose) = (arc(1.0 + 1e-7), arc(1.0 - 5e-5));
        let [et, el] = [1e-7, 5e-5];
        let both = vertex_reach(TOL, et + el);
        assert!(!off(&tight.0, &loose, both));
        assert!(!off(&loose.0, &tight, both));
        assert!(off(&tight.0, &loose, vertex_reach(TOL, et)));
    }

    /// A rail moved off the curve by a hundredth more than the allowance is another edge, by a
    /// hundredth less is not, and by the allowance itself is not proved to be.
    #[test]
    fn a_rail_moved_past_the_allowance_is_another_edge() {
        let allowed = vertex_reach(TOL, 1e-7 + 1e-5);
        let rim = arc(1.0);
        for (by, apart) in [(1.01, true), (0.99, false), (1.0, false)] {
            assert_eq!(
                off(&arc(1.0 - by * allowed).0, &rim, allowed),
                apart,
                "{by}"
            );
        }
    }

    /// The distance is to the piece asked about: the point across the circle is past the half's
    /// ends, not on the curve.
    #[test]
    fn a_point_past_the_piece_is_off_it() {
        let rim = arc(1.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let across = rim.0.point(-1.0);
        assert!(stands_off(across, &rim.0, &rim.1, 0.5, &mut budget, &stop).unwrap());
    }

    /// A stop is passed on, not read as no evidence.
    #[test]
    fn a_stop_is_passed_on() {
        let rim = arc(1.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let got = stands_off(rim.0.point(1.0), &rim.0, &rim.1, 1e-5, &mut budget, &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// So is a spent budget.
    #[test]
    fn a_spent_budget_is_passed_on() {
        let rim = arc(1.0);
        let (mut budget, stop) = (Budget::new(0), Stop::new());
        let got = stands_off(rim.0.point(1.0), &rim.0, &rim.1, 1e-5, &mut budget, &stop);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
    }

    // ---- rails as written (t2 1221zzYM) ----

    const HIGH: f64 = 20.0;
    const SIZE: f64 = 1.0;
    const REACH: f64 = 1e-3;

    /// An elliptic post, semi-axes 10 and 6, its outline split at the major axis's ends, and
    /// the half of its top edge on `y > 0`.
    fn post() -> (Brep, EdgeId) {
        let doc = Document::default();
        let (e, w) = (Point2::new(10.0, 0.0), Point2::new(-10.0, 0.0));
        let half = |ends| {
            let major = Vec2::new(10.0, 0.0);
            Segment::ellipse(Point2::new(0.0, 0.0), major, 0.6, ends, Sense::Forward)
        };
        let region = Region::new(vec![half([e, w]), half([w, e])], vec![], doc.resolution());
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(HIGH));
        let body = scx_make::extrude(
            &region.unwrap(),
            &Frame::WORLD,
            span,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let top = body.edges().find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (p.z - HIGH).abs() < 1e-9 && p.y > 1.0
        });
        let top = top.unwrap().id();
        (body, top)
    }

    /// The post's top chamfered by [`SIZE`], traced under `proofs`.
    fn plan(body: &Brep, edge: EdgeId, proofs: Proofs) -> crate::Plan {
        let ask = crate::BlendAsk {
            edges: vec![edge],
            size: crate::Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(SIZE))),
            section: Section::Chord,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let tol = Length::from_mm(TOL);
        crate::plan::plan_under(body, &[ask], tol, &mut budget, &stop, proofs.into()).unwrap()
    }

    /// The run of `plan` along `edge`.
    fn run_of(plan: &crate::Plan, edge: EdgeId) -> &Run {
        let runs = plan.chains()[0].trace().unwrap().runs();
        runs.iter().find(|r| r.covers(edge)).unwrap()
    }

    /// The top edge's curve moved to height `z`, and its interval. At `HIGH - SIZE` it is where
    /// the chamfer's rail on the wall is: the ball's centre is `SIZE` off the wall, its foot
    /// straight across from it.
    fn at_height(body: &Brep, e: EdgeId, z: f64) -> (Curve, Extent1d) {
        let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
            panic!("a collapsed edge");
        };
        let down = Affine::translation(Vec3::new(0.0, 0.0, z - HIGH));
        (curve.transformed(&down).unwrap().0, *interval)
    }

    /// Which rail of `run` is the wall's.
    fn on_the_wall(run: &Run, rail: &(Curve, Extent1d)) -> usize {
        let t = run.spans()[0].t();
        let t = 0.5 * (t[0] + t[1]);
        let off = |j| run.bound_solved(j, t, rail.0.point(t)).unwrap();
        usize::from(off(1) < off(0))
    }

    /// The pair told apart, asked in both orders, which must agree.
    fn told(p: &Beside<'_>, q: &Beside<'_>) -> Option<[Option<Owed>; 2]> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut ask = |pair| told_apart(pair, [TOL, REACH], &mut budget, &stop).unwrap();
        let (a, b) = (ask([p, q]), ask([q, p]));
        assert_eq!(a, b);
        a
    }

    fn kept(q: &(Curve, Extent1d), off: f64) -> Beside<'_> {
        Beside {
            curve: &q.0,
            over: q.1,
            known: Known::Kept(off, None),
        }
    }

    /// A rail written `SLIP` off its trace (a fitted row) beside an edge of the body, one where
    /// the trace is: not told apart, though the gap is ten times what either the trace or the
    /// edge states. An edge past the allowance is, by a hundredth, and one inside it is not.
    #[test]
    fn a_rail_written_off_its_trace_is_charged_for_it() {
        const SLIP: f64 = 2e-4;
        const OFF: f64 = 1e-5;
        let (body, edge) = post();
        let plan = plan(&body, edge, Proofs::Prove);
        let run = run_of(&plan, edge);
        let place = |by: f64| at_height(&body, edge, HIGH - SIZE + by);
        let truth = place(0.0);
        let j = on_the_wall(run, &truth);
        for slip in [SLIP, -SLIP] {
            let written = place(slip);
            let rail = Beside::rail(&written.0, written.1, run, j);
            assert_eq!(told(&rail, &kept(&truth, OFF)), None, "{slip}");
            // the edge on the rail's far side from the trace, and past it: both `slip` apart
            // from the rail, plus what is allowed
            let allowed = vertex_reach(TOL, SLIP + OFF);
            for (by, apart) in [(0.99, false), (1.01, true)] {
                let edge = place(slip + by * allowed * slip.signum());
                assert_eq!(
                    told(&rail, &kept(&edge, OFF)).is_some(),
                    apart,
                    "{slip} {by}"
                );
            }
        }
    }

    /// Two rails, 1e-2 apart: neither written curve is bounded all along it, so neither is told
    /// from the other. Nor are two edges of the body, which no trace places.
    #[test]
    fn a_pair_with_no_rail_or_two_is_not_told_apart() {
        let (body, edge) = post();
        let plan = plan(&body, edge, Proofs::Prove);
        let run = run_of(&plan, edge);
        let [p, q] = [0.0, 1e-2].map(|by| at_height(&body, edge, HIGH - SIZE + by));
        let j = on_the_wall(run, &p);
        let rail = |c: &(Curve, Extent1d)| {
            told(
                &Beside::rail(&p.0, p.1, run, j),
                &Beside::rail(&c.0, c.1, run, j),
            )
        };
        assert_eq!(rail(&q), None);
        assert_eq!(told(&kept(&p, 1e-9), &kept(&q, 1e-9)), None);
        assert!(told(&Beside::rail(&p.0, p.1, run, j), &kept(&q, 1e-9)).is_some());
    }

    /// The part of a rail past its run's spans has no station: a piece wholly there proves
    /// nothing, however far the edge stands.
    #[test]
    fn a_piece_past_the_trace_proves_nothing() {
        let (body, edge) = post();
        let plan = plan(&body, edge, Proofs::Prove);
        let run = run_of(&plan, edge);
        let (p, q) = (
            at_height(&body, edge, HIGH - SIZE),
            at_height(&body, edge, HIGH - SIZE + 0.1),
        );
        let j = on_the_wall(run, &p);
        let last = run.spans().iter().map(|s| s.t()[1]).fold(0.0, f64::max);
        let past = Extent1d::new(last, last + 0.5).unwrap();
        assert_eq!(
            told(&Beside::rail(&p.0, past, run, j), &kept(&q, 1e-9)),
            None
        );
    }

    /// An edge of the body answers for its own curve between its own ends: not for a piece run
    /// on past them, nor for another curve.
    #[test]
    fn only_a_covered_piece_of_an_unchanged_edge_is_known() {
        let (body, edge) = post();
        let was = || body.edge(edge).unwrap();
        let (_, over) = at_height(&body, edge, HIGH);
        let EdgeShape::Curve { curve, .. } = was().shape() else {
            panic!("a collapsed edge");
        };
        let mid = Extent1d::new(over.min() + 0.5, over.max()).unwrap();
        let long = Extent1d::new(over.min(), over.max() + 0.1).unwrap();
        for (o, known) in [(over, true), (mid, true), (long, false)] {
            assert_eq!(
                Beside::kept(curve, o, &body, was()).is_some(),
                known,
                "{o:?}"
            );
        }
        let moved = at_height(&body, edge, HIGH - 1.0).0;
        assert!(Beside::kept(&moved, over, &body, was()).is_none());
    }

    /// The proof owes what its evidence does: a sampled trace's kind, the edge's record's, both
    /// or neither.
    #[test]
    fn what_the_evidence_owes_is_carried() {
        let (body, edge) = post();
        for (proofs, traced) in [
            // held along the faces' sections, on a wall that is no plane (row PF1992)
            (Proofs::Prove, Some(Owed::ChamferAlong)),
            (Proofs::Sample, Some(Owed::SampledTrace)),
        ] {
            let plan = plan(&body, edge, proofs);
            let run = run_of(&plan, edge);
            assert_eq!(run.sampled(), traced);
            let p = at_height(&body, edge, HIGH - SIZE);
            let q = at_height(&body, edge, HIGH - SIZE + 0.1);
            let rail = Beside::rail(&p.0, p.1, run, on_the_wall(run, &p));
            for owes in [None, Some(Owed::RailEnd)] {
                let mut edge = kept(&q, 1e-9);
                edge.known = Known::Kept(1e-9, owes);
                assert_eq!(told(&rail, &edge), Some([traced, owes]), "{proofs:?}");
            }
        }
    }
}
