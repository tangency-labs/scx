// Written for solidcorex. Apache-2.0.
//! A sliding junction's proof on what the closure moves, the run its ridge meets first, and the
//! errors of a closure's search, which [`enter`] puts in its place.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, PoisonError};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

use super::super::{Candidate, Distances, Held, NewEdge, Plan, Run, planning};
use super::{Handed, Slid, Slide, Work, in_one, one_curve};
use crate::delete::DeleteUnsupported;
use crate::error::{LocalDefect, LocalError};

/// Where a test's error stands in for a search's own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in crate::delete) enum Step {
    /// The closure's search, with a junction slid or not.
    Closure,
    /// The places a slid junction could go to where the closure failed.
    Place,
    /// The carried seams run on to the new edge.
    Lift,
    /// The spokes' trims with a junction moved to a point, by its bits.
    Moved(VertexId, [u64; 3]),
    /// A walk of an interrupted rim, about to pay for its next step with so much work done
    /// ([`super::super::interrupted::pay`]): the caller asks it to stop there.
    Paid(u64),
    /// [`super::super::pay`] about to charge with so much work done: the caller asks it to stop there.
    Charged(u64),
}

/// The errors a call (its stop, by address) is given: the tests beside it read as they are.
type Forced = (usize, Vec<(Step, LocalError)>);
static FORCED: Mutex<Vec<Forced>> = Mutex::new(Vec::new());

fn key(stop: &Stop) -> usize {
    std::ptr::from_ref(stop) as usize
}

/// The error the test asks for at `step`, if any.
pub(in crate::delete) fn enter(stop: &Stop, step: Step) -> Option<LocalError> {
    let all = FORCED.lock().unwrap_or_else(PoisonError::into_inner);
    let (_, mine) = all.iter().find(|(k, _)| *k == key(stop))?;
    mine.iter()
        .find(|(s, _)| *s == step)
        .map(|(_, e)| e.clone())
}

/// What `f` answers where the calls under `stop` are given `errors`.
pub(in crate::delete) fn with_errors<T>(
    stop: &Stop,
    errors: Vec<(Step, LocalError)>,
    f: impl FnOnce() -> T,
) -> T {
    let all = || FORCED.lock().unwrap_or_else(PoisonError::into_inner);
    all().push((key(stop), errors));
    let out = f();
    all().retain(|(k, _)| *k != key(stop));
    out
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A curve through or by `pts`, told from `v` in the plane z.
fn net(degree: usize, knots: &[f64], pts: &[[f64; 2]], v: Point3) -> Curve {
    let pts = pts.iter().map(|q| [v.x + q[0], v.y + q[1], v.z]).collect();
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

/// Work on a block 10 wide, four of its faces as runs from one of its vertices.
fn on_a_block(f: impl FnOnce(&mut Work<'_, '_>, &[Run], Point3)) {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let up = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
    let body = scx_make::block(&up, [mm(10.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let of = (res, res.xsect().mm());
    let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
    let j = body.vertices().next().unwrap();
    let runs: Vec<Run> = body
        .faces()
        .take(4)
        .map(|f| Run {
            face: f.id(),
            bounds: vec![],
            junction: j.id(),
        })
        .collect();
    f(&mut work, &runs, j.point());
}

fn along(c: &Curve, was: f64, goes: f64, grows: bool, tol: f64) -> Handed {
    let (curve, over, to) = in_one(c, (was, goes), tol).unwrap();
    Handed {
        curve,
        over,
        to,
        grows,
        edge: EdgeId::from_raw(0),
    }
}

/// Two edges that agree at both ends and at every sixteenth of the way, half a tolerance apart in
/// all, one with a bow of two tolerances between: not one curve. Without the bow they are, and as
/// they are one as far as thirty tolerances, a bow there is seen too.
#[test]
fn a_bow_between_two_near_ends_is_seen() {
    on_a_block(|work, _, v| {
        let t = work.tol;
        for long in [0.5, 30.0] {
            for high in [2.0, 0.0] {
                let bow = net(
                    1,
                    &[0., 0., 0.4, 0.41, 0.42, 1., 1.],
                    &[
                        [0., 0.],
                        [0.4 * long * t, 0.],
                        [0.41 * long * t, high * t],
                        [0.42 * long * t, 0.],
                        [long * t, 0.],
                    ],
                    v,
                );
                let line = net(1, &[0., 0., 1., 1.], &[[0., 0.], [long * t, 0.]], v);
                let to = Point3::new(v.x + long * t, v.y, v.z);
                let pair = [
                    along(&bow, 0.0, 1.0, false, t),
                    along(&line, 0.0, 1.0, true, t),
                ];
                let said = one_curve(work, pair, (v, to)).unwrap();
                match (said, high > 0.0) {
                    (Slide::Parts, true) => {}
                    (Slide::One(up), false) => assert_eq!(up.is_some(), long > 1.0),
                    (said, _) => panic!("{long} long, {high} high: {said:?}"),
                }
            }
        }
    });
}

/// A closed curve given up through its cut, the bow on the short piece before it: the stretch is
/// one piece of the curve started again elsewhere, and all of it is read. Two edges that would
/// both grow over it are not one curve cut in two.
#[test]
fn a_stretch_through_a_cut_is_read_whole() {
    on_a_block(|work, _, v| {
        let t = work.tol;
        for high in [2.0, 0.0] {
            let round = net(
                1,
                &[0., 0., 10., 20., 30., 40., 40.4, 40.41, 40.42, 41., 41.],
                &[
                    [0., 0.],
                    [1., 0.],
                    [1., 1.],
                    [-1., 1.],
                    [-0.5 * t, 0.],
                    [-0.3 * t, 0.],
                    [-0.295 * t, high * t],
                    [-0.29 * t, 0.],
                    [0., 0.],
                ],
                v,
            );
            let line = net(1, &[0., 0., 2., 2.], &[[-1., 0.], [1., 0.]], v);
            let was = Point3::new(v.x - 0.5 * t, v.y, v.z);
            let to = Point3::new(v.x + 0.5, v.y, v.z);
            for both in [false, true] {
                let a = along(&round, 40.0, 46.0, both, t);
                assert!((a.over.length() - 6.0).abs() < 1e-9, "{a:?}");
                assert!(a.curve.point(a.to).distance(to) < 1e-9, "{a:?}");
                let b = along(&line, 1.0 - 0.5 * t, 1.5, true, t);
                let said = one_curve(work, [a, b], (was, to)).unwrap();
                let one = matches!(said, Slide::One(Some(_)));
                assert_eq!(one, high == 0.0 && !both, "{high} {both}: {said:?}");
            }
            // a whole turn is no stretch
            assert!(in_one(&round, (3.0, 44.0), t).is_none());
        }
    });
}

/// The fourth run is asked for on the stretch given up alone: met half way along a parabola,
/// farther off in space than its end; not where it stands behind the junction. Met at the end
/// itself, or run along, the order is not decided and the slide is not taken.
#[test]
fn the_first_run_met_is_found_along_the_way() {
    let curved = |v| {
        net(
            2,
            &[0., 0., 0., 1., 1., 1.],
            &[[0., 0.], [1., 4.], [2., 0.]],
            v,
        )
    };
    let straight = |v| net(1, &[0., 0., 3., 3.], &[[-1., 0.], [2., 0.]], v);
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let z = Vec3::new(0.0, 0.0, 1.0);
    // the fourth run's plane: its offset from the junction and its normal
    for (bent, at, normal, meets) in [
        (true, 1.0, x, true),
        (true, 2.5, x, false),
        (false, -0.1, x, false),
        (false, 1.0, x, true),
        (false, 2.0, x, true),
        (false, 0.0, y, true),
    ] {
        on_a_block(|work, runs, v| {
            let t = work.tol;
            let given = if bent {
                along(&curved(v), 0.0, 1.0, false, t)
            } else {
                along(&straight(v), 1.0, 3.0, false, t)
            };
            let on = Frame::new(Point3::new(v.x + at, v.y, v.z), normal, z).unwrap();
            work.wide
                .insert(runs[3].face, Surface::Plane(Plane::new(on)));
            let j = runs[0].junction;
            let to = Point3::new(v.x + 2.0, v.y, v.z);
            let cand = Candidate {
                survivor: BTreeMap::from([(j, j)]),
                places: BTreeMap::from([(j, to)]),
                spokes: BTreeMap::new(),
                edges: vec![NewEdge {
                    curve: given.curve.clone(),
                    cuts: vec![],
                    runs: [0, 2],
                }],
            };
            let slid = Slid {
                run: 0,
                spoke: 0,
                rider: 0,
            };
            let corners = work.work_box(&BTreeSet::new()).unwrap();
            let said = slid
                .passes_a_nearer(work, runs, &given, &cand, &corners)
                .unwrap();
            assert_eq!(said, meets, "bent {bent}, at {at}");
        });
    }
}

/// A stretch that reaches outside an open curve's domain is not answered for, at either end; the
/// whole domain is, the search past its end going no further than the curve (t2 1329P).
#[test]
fn a_stretch_outside_an_open_curve_is_not_clear() {
    on_a_block(|work, _, v| {
        let c = net(1, &[0., 0., 3., 3.], &[[-1., 0.], [2., 0.]], v);
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let far = Frame::new(Point3::new(v.x, v.y + 1.0, v.z), y, x).unwrap();
        let s = Surface::Plane(Plane::new(far));
        let corners = work.work_box(&BTreeSet::new()).unwrap();
        for (lo, hi, clear) in [(0.0, 3.0, true), (1.0, 3.25, false), (-0.25, 2.0, false)] {
            for to in [lo, hi] {
                let over = Extent1d::new(lo, hi).unwrap();
                let said = work.clear_of(&c, (over, to), &s, &corners).unwrap();
                assert_eq!(said, clear, "[{lo}, {hi}] to {to}");
            }
        }
    });
}

/// A block whose wall stands on a prism's crease, turned about the corner at x = 95 by `k`, its
/// upright edge there cut off; and the cut's face.
fn cut_block(k: f64, doc: Document) -> (Brep, FaceId) {
    let prism = |f: &Frame, at: &[[f64; 2]], span: [f64; 2]| {
        let q = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
        let sides = (0..at.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(span[0]), mm(span[1]));
        scx_make::extrude(&region, f, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let o = Point3::new(0.0, 0.0, 0.0);
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let along = Frame::new(o, x, y).unwrap();
    let ramp = [[0., -5.], [20., -5.], [20., 0.], [10., 0.], [0., 10.]];
    let up = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let block = [
        [0., 0.],
        [100., 0.],
        [100., 5.],
        [95., 10.],
        [0., 10. + 95. * k],
    ];
    let body = boolean(
        &prism(&along, &ramp, [0., 105.]),
        &prism(&up, &block, [-2., 40.]),
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = body
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = u.edge();
                [e.start().point(), e.end().point()]
                    .iter()
                    .all(|p| (p.x + p.y - 105.0).abs() < 1e-3)
            })
        })
        .unwrap()
        .id();
    (body, cut)
}

/// What the closure of the cut's gap comes to with `forced` in place of the searches' answers.
fn closed_with(
    k: f64,
    forced: impl Fn(EdgeId) -> Vec<(Step, LocalError)>,
) -> Result<(), LocalError> {
    let doc = Document::default();
    let (body, cut) = cut_block(k, doc);
    let forced = forced(body.edges().next().unwrap().id());
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let of = (res, res.xsect().mm());
    let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
    work.held = Held::of(&body, &[cut]);
    let gone = BTreeSet::from([cut]);
    let cycles = super::super::cycles(&super::super::bounds(&work, &gone).unwrap().0).unwrap();
    let mut plan = Plan::default();
    let reach = BTreeMap::new();
    let given = (&reach, true);
    with_errors(&stop, forced, || {
        super::super::collapse(&mut work, &[cut], &cycles[0], given, &mut plan).map(|_| ())
    })
}

/// A closure that fails with the corner slid is asked for again with it kept only where the edges
/// themselves are found to part. A defect of any search is the answer, as is the first refusal
/// where the edges are one curve or there is no place to hold them to.
#[test]
fn only_the_geometry_asks_for_a_second_closure() {
    let refused = |edge| LocalError::from(DeleteUnsupported::TangentMeet { edge });
    let defect = || LocalError::from(LocalDefect::NoBox);
    let is_refused = |r: &Result<(), LocalError>| format!("{r:?}").contains("TangentMeet");
    let is_defect =
        |r: &Result<(), LocalError>| matches!(r, Err(LocalError::Defect(LocalDefect::NoBox)));
    let (flat, turned) = (0.0, 19e-6);
    for k in [flat, turned] {
        let made = closed_with(k, |_| vec![]);
        assert!(made.is_ok(), "{k}: {made:?}");
        let made = closed_with(k, |_| vec![(Step::Closure, defect())]);
        assert!(is_defect(&made), "{k}: {made:?}");
        // no place to hold the edges to
        let made = closed_with(k, |e| {
            let place = DeleteUnsupported::NonManifold { edge: e }.into();
            vec![(Step::Closure, refused(e)), (Step::Place, place)]
        });
        assert!(is_refused(&made), "{k}: {made:?}");
        let made = closed_with(k, |e| {
            vec![(Step::Closure, refused(e)), (Step::Place, defect())]
        });
        assert!(is_defect(&made), "{k}: {made:?}");
    }
    let one = closed_with(flat, |e| vec![(Step::Closure, refused(e))]);
    assert!(is_refused(&one), "{one:?}");
    let parted = closed_with(turned, |e| vec![(Step::Closure, refused(e))]);
    assert!(parted.is_ok(), "{parted:?}");
}
