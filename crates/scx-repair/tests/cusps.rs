// Written for solidcorex. Apache-2.0.
//! Curve cusps (PF2083, the pin's `heal_curve_cusps` tests, research 88), on one-face planar
//! sheets whose first edge is a cubic NURBS curve. The truths are constructions:
//!
//! - **A compressed domain.** The pin's
//!   `heal_curve_cusps_reparameterizes_compressed_domain_curve_and_trim`: a quarter circle of
//!   radius `0.05` as a cubic over `[0, 8e-5]`. Its tolerance (a ten-thousandth of its
//!   control box over its parameter length) is above its radius, so test 14 fails though the
//!   curve is smooth. Spread over `[0, 1]` (its length is below 1) the tolerance is far
//!   below the radius: the heal reparametrizes the edge and its trim, the check passes on
//!   both, and no accuracy grew.
//! - **A hairpin.** A cubic Bezier `(0,0) (0.7,h) (0.3,h) (1,0)` on `[0, 1]`, its tip's
//!   radius below the tolerance. At `h = 200` spreading it over its length clears it; at
//!   `h = 2000` no edit does: the heal refuses it, `Skip` lists it and leaves the body as
//!   it was.
//! - **The pin's 3D cusp.** A bump at the middle of an edge along `x`: within tolerance it
//!   heals, far outside it is refused.
//! - **The pin's foldback hook.** A hook at an edge's end: its curve heals, then its
//!   pcurve's sharp turn (the 2D trim path).
//! - **A refit at an import's accuracy** (PF2258): a narrow bump within the zone; the refit's
//!   trim sync gives the use the candidate's exact pcurve. The foldback hook at that accuracy
//!   is refused.
//! - **A drifted pcurve.** The foldback hook with its pcurve's stem `0.02` off the curve (past
//!   the edge's tolerance, within the use's bound): the refit's trim sync rebuilds it.
//! - **The pin's 2D spike.** A pcurve with a hairpin on a straight edge: the pcurve is rebuilt
//!   from its trace.
//! - **The pin's collapsed pole.** A pcurve with a hairpin on an iso-curve edge of a Bezier
//!   patch whose row `v = -1` is one point: rebuilt without a dog-leg at the pole.
//! - **An interior cusp.** A line with 400 fine wiggles (no refit within 128 control points)
//!   and a kink at the middle: a G1 bridge replaces the kink, the rest is kept.
//! - **Two kinks on a rational curve.** No refit within a distance (rational), every bridge
//!   leaves the other kink: the least-squares cubic on 8 even spans heals it.
//! - **A sharp end.** A Bezier turning sharply at its end: the edge is split and every piece
//!   passes (`split_sharp_ends`).
//! - **A trim leaving a bounded side.** A pcurve along a flat patch's side `v = 0` that leaves
//!   it, with the pin's 2D spike: its rebuilt fits ring past the side and are clamped into
//!   the patch's box (`UvBox::boxed`, the pin's `UvClamp`).
//! - **A vertical control pair** over close knots (PF2407): the shape tests decide it.
//! - **Nothing to heal** and **cancelled**: a smooth sheet is left unchanged; a set stop is
//!   `Cancelled`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::TrimFault;
use scx_check::{Finding, Findings};
use scx_curve::{Curve, Curve2, Line, ShapeTest};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_repair::{CuspCause, OnItemFailure, RepairError, heal_cusps, heal_cusps_found};
use scx_surface::{Plane, Surface, pcurve_of};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn cubic(points: [[f64; 3]; 4], t_max: f64) -> Curve {
    let knots = KnotVector::new(3, vec![0., 0., 0., 0., t_max, t_max, t_max, t_max]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ))
}

/// A sheet in `z = 0`: the face bounded counter-clockwise by `first` (from `corners[0]` to
/// `corners[1]`, over `interval`) and straight edges through the other corners back to the
/// first; every vertex, edge and use of accuracy `acc`.
fn sheet(first: Curve, interval: Extent1d, corners: &[Point3], acc: f64) -> Brep {
    sheet_with(first, None, interval, corners, acc)
}

/// [`sheet`] with the first edge's pcurve given (`None`: the curve projected onto the plane,
/// which on `z = 0` is the curve's own `x` and `y`).
fn sheet_with(
    first: Curve,
    first_pc: Option<Curve2>,
    interval: Extent1d,
    corners: &[Point3],
    acc: f64,
) -> Brep {
    sheet_bound(first, first_pc, interval, corners, acc, acc)
}

/// [`sheet_with`] with the first edge's use bounded by `bound` (the rest `acc`).
fn sheet_bound(
    first: Curve,
    first_pc: Option<Curve2>,
    interval: Extent1d,
    corners: &[Point3],
    acc: f64,
    bound: f64,
) -> Brep {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<VertexId> = corners
        .iter()
        .map(|&p| {
            let mut r = VertexRecord::new(p);
            r.accuracy = recorded(acc);
            d.add_vertex(r).unwrap()
        })
        .collect();
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0., 0., 1.), Vec3::new(1., 0., 0.)).unwrap();
    let surface = Surface::Plane(Plane::new(frame));
    let res = Document::default().resolution();
    let n = corners.len();
    let mut uses = Vec::new();
    for k in 0..n {
        let (a, b) = (k, (k + 1) % n);
        let (curve, over) = if k == 0 {
            (first.clone(), interval)
        } else {
            let line = Line::new(corners[a], corners[b] - corners[a]).unwrap();
            (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            [vs[a], vs[b]],
        );
        g.accuracy = recorded(acc);
        let e = d.add_edge(g).unwrap();
        let c2 = match (&first_pc, k) {
            (Some(pc), 0) => pc.clone(),
            _ => pcurve_of(&curve, &surface, over, res).unwrap(),
        };
        let mut u = EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: c2,
                interval: over,
            },
        );
        u.bound = recorded(if k == 0 { bound } else { acc });
        uses.push(u);
    }
    d.add_face(FaceRecord::new(
        surface,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

const R: f64 = 0.05;
const K: f64 = 0.552_284_749_8;

/// The pin's quarter circle of radius `R` over `[0, t_max]`, closed by two lines.
fn arc_sheet(t_max: f64) -> Brep {
    let arc = cubic(
        [
            [0.0, 0.0, 0.0],
            [R * K, 0.0, 0.0],
            [R, R * (1.0 - K), 0.0],
            [R, R, 0.0],
        ],
        t_max,
    );
    sheet(
        arc,
        Extent1d::new(0.0, t_max).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(R, R, 0.0),
            Point3::new(0.0, R, 0.0),
        ],
        4e-4,
    )
}

fn run<T>(b: &Brep, stop: &Stop, f: impl FnOnce(&Brep, &mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    f(b, &mut cx)
}

fn shapes(b: &Brep) -> Findings {
    run(b, &Stop::new(), |b, cx| scx_check::shapes(b, &[], cx)).unwrap()
}

fn radius_fails(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| {
            matches!(
                x,
                Finding::CurveShape {
                    test: ShapeTest::Radius,
                    ..
                }
            )
        })
        .count()
}

/// Every vertex and edge kept has its accuracy as before; one the heal made (a split's) has
/// none above the largest before.
fn no_accuracy_grew(before: &Brep, after: &Brep) {
    let mm = |r: Option<&Recorded>| r.map(|r| r.acc.length().mm());
    let most = before
        .vertices()
        .map(|v| mm(v.accuracy()))
        .chain(before.edges().map(|e| mm(e.accuracy())))
        .flatten()
        .fold(0.0, f64::max);
    let check = |now: Option<f64>, was: Option<Option<f64>>, id: String| match was {
        Some(was) => assert_eq!(now, was, "{id}"),
        None => assert!(now.is_none_or(|a| a <= most), "{id}: {now:?} > {most}"),
    };
    for v in after.vertices() {
        let was = before.vertex(v.id()).map(|w| mm(w.accuracy()));
        check(mm(v.accuracy()), was, v.id().to_string());
    }
    for e in after.edges() {
        let was = before.edge(e.id()).map(|w| mm(w.accuracy()));
        check(mm(e.accuracy()), was, e.id().to_string());
    }
}

/// The pin's compressed-domain case: test 14 fails on the arc over `[0, 8e-5]`; healed, the
/// arc runs over `[0, 1]` (its length is below 1), the same points, and the check's shape
/// tests and trim tests pass on every edge.
#[test]
fn a_compressed_domain_is_reparametrized() {
    let b = arc_sheet(8e-5);
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    no_accuracy_grew(&b, &done.body);
    assert_eq!(done.body.edges().len(), b.edges().len());
    let e = b.edges().next().unwrap().id();
    let EdgeShape::Curve { curve, interval } = done.body.edge(e).unwrap().shape() else {
        panic!()
    };
    assert_eq!(*interval, Extent1d::new(0.0, 1.0).unwrap());
    // the same points at the corresponding parameters
    let was = b.edge(e).unwrap();
    let EdgeShape::Curve { curve: old, .. } = was.shape() else {
        panic!()
    };
    for k in 0..=8 {
        let s = f64::from(k) / 8.0;
        let p = curve.point(s);
        let q = old.point(s * 8e-5);
        assert!((p - q).length() < 1e-12, "{s}: {p:?} {q:?}");
    }
}

/// The same arc over `[0, 1]` passes the check; the heal changes nothing.
#[test]
fn a_smooth_sheet_is_left_alone() {
    let b = arc_sheet(1.0);
    assert!(shapes(&b).is_clean());
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.changes.is_empty() && done.report.skipped.is_empty());
}

/// A hairpin of height `h` on `[0, 1]`: the cubic Bezier `(0,0) (0.7,h) (0.3,h) (1,0)`,
/// its speed never zero, its tip's radius `|C'|^2 / |C''| = 0.45^2 / 6h`, closed by the
/// line back along `x`.
fn hairpin(h: f64) -> Brep {
    let c = cubic(
        [
            [0.0, 0.0, 0.0],
            [0.7, h, 0.0],
            [0.3, h, 0.0],
            [1.0, 0.0, 0.0],
        ],
        1.0,
    );
    sheet(
        c,
        Extent1d::new(0.0, 1.0).unwrap(),
        &[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        1e-6,
    )
}

/// `h = 200`: the tip's radius (`1.7e-4`) is below the tolerance on `[0, 1]` (about
/// `200 / 1e4`) but far above it once spread over the curve's length (about 400): the heal
/// reparametrizes and the check passes.
#[test]
fn a_hairpin_on_a_short_domain_is_reparametrized() {
    let b = hairpin(200.0);
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    assert!(shapes(&done.body).is_clean());
    no_accuracy_grew(&b, &done.body);
}

/// `h = 2000`: the tip's radius (`1.7e-5`) is below the tolerance even over the curve's
/// length; no edit clears it (a refit, bridge or least-squares fit within half the edge's
/// tolerance cannot round a tip `2000` high). `Skip` lists it and leaves the body as it was;
/// `Stop` refuses with the cause.
#[test]
fn a_sharp_hairpin_is_refused() {
    let b = hairpin(2000.0);
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Skip, cx)
    })
    .unwrap();
    assert_eq!(done.report.skipped.len(), 1, "{:?}", done.report.skipped);
    assert!(done.changes.is_empty());
    assert_eq!(radius_fails(&shapes(&done.body)), radius_fails(&before));
    let e = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    assert!(matches!(e, RepairError::Cause(_)), "{e:?}");
}

/// A set stop is `Cancelled`; the input is never written.
#[test]
fn a_cancelled_heal_returns_cancelled() {
    let b = arc_sheet(8e-5);
    let stop = Stop::new();
    stop.set();
    let e = run(&b, &stop, |b, cx| heal_cusps(b, OnItemFailure::Stop, cx)).unwrap_err();
    assert_eq!(e, RepairError::Cancelled);
}

/// A spline curve of degree 3 on `knots` through `points` (in `z = 0`).
fn spline(knots: Vec<f64>, points: Vec<[f64; 3]>) -> Curve {
    let kv = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
}

/// The pin's 3D cusp (`heal_curve_cusps_heals_3d_cusp_and_refuses_out_of_tolerance_cusp`):
/// the edge from `(0, 0, 0)` to `(10, 0, 0)` a cubic on `[0, s]` with a bump of height
/// `amplitude` at its middle over a cluster of knots, in the sheet's plane (towards the
/// face; the pin's is off its bottom face, so here no face gap comes with it), its pcurve
/// the straight line as the pin's, every accuracy `acc`.
fn bump_sheet(amplitude: f64, acc: f64, s: f64) -> Brep {
    let lerp = |t: f64| [10.0 * t, 0.0, 0.0];
    let bump = |t: f64, dy: f64| [10.0 * t, dy, 0.0];
    let knots: Vec<f64> = [
        0.0, 0.0, 0.0, 0.0, 0.25, 0.4999, 0.49995, 0.5, 0.50005, 0.5001, 0.75, 1.0, 1.0, 1.0, 1.0,
    ]
    .iter()
    .map(|k| k * s)
    .collect();
    let points = vec![
        lerp(0.0),
        lerp(0.08),
        lerp(0.20),
        lerp(0.35),
        bump(0.4999, 0.3 * amplitude),
        bump(0.5, amplitude),
        bump(0.5001, 0.3 * amplitude),
        lerp(0.65),
        lerp(0.80),
        lerp(0.92),
        lerp(1.0),
    ];
    sheet_with(
        spline(knots, points),
        None,
        Extent1d::new(0.0, s).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
        acc,
    )
}

fn gaps(b: &Brep) -> Findings {
    run(b, &Stop::new(), |b, cx| scx_check::edge_gaps(b, &[], cx)).unwrap()
}

/// The pin's foldback hook (`heal_curve_cusps_bridges_near_endpoint_foldback_hook_and_syncs_trim`):
/// the unit edge along `x` a cubic on `[-0.1, 0]` whose stem reaches `x = 0.996`, turns
/// sharply at `x = 1.0035` and comes back to `(1, 0, 0)`, in the sheet's plane (the pin's is
/// off its bottom face), accuracy `1e-2`.
fn hook_sheet() -> Brep {
    let (knots, points) = hook();
    sheet(
        spline(knots, points),
        Extent1d::new(-0.1, 0.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        1e-2,
    )
}

/// The foldback hook's knots and control points.
fn hook() -> (Vec<f64>, Vec<[f64; 3]>) {
    let at = |s: f64, dy: f64| [s, dy, 0.0];
    let knots = vec![
        -0.1, -0.1, -0.1, -0.1, -0.02, -0.02, -0.004, -0.004, -0.002, -0.002, 0.0, 0.0, 0.0, 0.0,
    ];
    let points = vec![
        at(0.0, 0.0),
        at(0.28, 0.0),
        at(0.62, 0.0),
        at(0.95, 0.0),
        at(0.985, 0.0),
        at(0.998, 0.0005),
        at(1.0035, 0.0009),
        at(1.0025, 0.0006),
        at(1.001, 0.0002),
        at(1.0, 0.0),
    ];
    (knots, points)
}

/// The foldback hook with its pcurve off the curve: the stem's inner control points moved
/// `0.02` in `v`, so the pcurve's lift stands about `0.02` off the edge, past the edge's
/// tolerance (`1e-2`) but within the use's own bound (`5e-2`).
fn drifted_hook_sheet() -> Brep {
    let (knots, points) = hook();
    let pc: Vec<[f64; 2]> = points
        .iter()
        .enumerate()
        .map(|(i, p)| [p[0], p[1] + if (1..=4).contains(&i) { 0.02 } else { 0.0 }])
        .collect();
    let kv = KnotVector::new(3, knots.clone()).unwrap();
    let pc = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, pc, None).unwrap()));
    sheet_bound(
        spline(knots, points),
        Some(pc),
        Extent1d::new(-0.1, 0.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        1e-2,
        5e-2,
    )
}

/// The first edge's pcurve's lift against its curve, certified to a tenth of `about`.
fn first_lift(b: &Brep, about: f64) -> scx_surface::Bracket {
    let e = b.edges().next().unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!()
    };
    let u = e.uses().next().unwrap();
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        panic!()
    };
    scx_surface::pcurve_edge_gap(
        u.face().surface(),
        pc,
        curve,
        interval,
        scx_surface::Aim::near(about),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The pin's trim sync on a drifted pcurve (`sync_trims_for_replaced_3d_curve`): the hook's
/// pcurve stands about `0.02` off the edge, past its tolerance. The curve's refit leaves it
/// off; the sync rebuilds it against the new curve, so the heal leaves a pcurve certified
/// within the edge's tolerance, every shape test passing and no accuracy grown.
#[test]
fn a_drifted_pcurve_follows_the_refit() {
    let b = drifted_hook_sheet();
    assert!(radius_fails(&shapes(&b)) >= 1);
    let off = first_lift(&b, 1e-2);
    assert_eq!(off.exceeds(1e-2), Some(true), "{off:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    let on = first_lift(&done.body, 1e-2);
    assert_eq!(on.exceeds(1e-2), Some(false), "{on:?}");
    assert_eq!(done.body.edges().len(), b.edges().len());
    no_accuracy_grew(&b, &done.body);
}

/// A cubic Bezier `(0,0) (5,0) (10,0) (10,0.01)` on `[0, 1]`: it runs along `x` and turns up
/// over its last hundredth, slowing to `|C'(1)| = 0.03` there, its radius at the end
/// `|C'|^3 / |C' x C''| = 3e-5`, below the whole curve's tolerance (about `1e-3`) but not
/// below a short end piece's.
fn sharp_end_sheet() -> Brep {
    let c = cubic(
        [
            [0.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.01, 0.0],
        ],
        1.0,
    );
    sheet(
        c,
        Extent1d::new(0.0, 1.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.01, 0.0),
            Point3::new(0.0, 5.0, 0.0),
        ],
        1e-6,
    )
}

/// The pin's 3D cusp heals: a bump of `1.5e-3` on `[0, 1]` at accuracy `5e-3` fails test 14
/// (its radius at the bump is below the tolerance over `[0, 1]`); healed, every edge passes the
/// shape tests and no gap opened, no accuracy grew.
#[test]
fn a_3d_cusp_within_tolerance_heals() {
    let b = bump_sheet(1.5e-3, 5e-3, 1.0);
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    assert!(shapes(&done.body).is_clean(), "{:?}", shapes(&done.body));
    assert!(gaps(&done.body).is_clean());
    no_accuracy_grew(&b, &done.body);
}

/// The pin's foldback hook, the test-gaps case of a test 14 failure with a trim fault on the
/// same edge: the curve's hook at its end is bridged or refitted within the edge's tolerance
/// (test 14 passes after, no gap opened, the edge count and interval kept, a later edit
/// owing the pin's retry); then the pcurve's own sharp turn is rebuilt by the 2D path (the
/// pin's trim sync): every shape test passes.
#[test]
fn a_foldback_hook_heals_its_curve_and_trim() {
    let b = hook_sheet();
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    let sharp = |f: &Findings| {
        f.list
            .iter()
            .filter(|x| {
                matches!(
                    x,
                    Finding::TrimShape {
                        fault: TrimFault::Sharp,
                        ..
                    }
                )
            })
            .count()
    };
    assert_eq!(sharp(&before), 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Skip, cx)
    })
    .unwrap();
    let after = shapes(&done.body);
    assert_eq!(radius_fails(&after), 0, "{after:?}");
    assert_eq!(sharp(&after), 0, "{after:?}");
    assert!(after.is_clean(), "{after:?}");
    assert!(gaps(&done.body).is_clean());
    assert_eq!(done.body.edges().len(), b.edges().len());
    let e = b.edges().next().unwrap().id();
    let EdgeShape::Curve { interval, .. } = done.body.edge(e).unwrap().shape() else {
        panic!()
    };
    assert_eq!(*interval, Extent1d::new(-0.1, 0.0).unwrap());
    no_accuracy_grew(&b, &done.body);
}

/// The test-gaps case of a split that certifies: the sharp end of
/// [`sharp_end_sheet`] fails test 14 against the whole curve; the heal cuts the edge (here
/// into three: the check's failure place, then the end piece `split_sharp_ends` cuts off),
/// and every piece passes, no gap opened, no accuracy grew.
#[test]
fn a_sharp_end_is_split_off() {
    let b = sharp_end_sheet();
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.body.edges().len() > b.edges().len());
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    assert!(gaps(&done.body).is_clean());
    no_accuracy_grew(&b, &done.body);
}

/// The pin's 3D cusp refused: a bump of `0.05` at accuracy `1e-4` is far outside what any
/// edit may move the curve by; `Skip` lists it and leaves the body as it was. Its pcurve
/// (the curve's own `x` and `y`) has the bump's sharp turn too, which the 2D path (slice 3)
/// reads as a second item and refuses as well (`TrimFails`): two skips, both on the edge.
/// The 3D path's last candidate is refused in its trim sync (`TrimFails`): every fit of the
/// pcurve against it within the tolerance has the bump's sharp turn, which the sync refuses
/// before the certify (the pin's `validate_2d_uv_trim_candidate` order, repair-cusps-5; it was
/// `StillFails` from the certify of a candidate whose sharp fit the sync took).
/// The refusal of the bump (60-95 s before PF2407: the check on the split's pieces, whose
/// derivative enclosures over short pieces of the knot cluster were loose) now runs in a
/// few seconds, so it runs in CI again.
#[test]
fn a_3d_cusp_beyond_tolerance_is_refused() {
    let b = bump_sheet(0.05, 1e-4, 1.0);
    let first = b.edges().next().unwrap().id();
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Skip, cx)
    })
    .unwrap();
    let causes: Vec<CuspCause> = done
        .report
        .skipped
        .iter()
        .map(|s| s.cause.clone())
        .collect();
    assert_eq!(
        causes,
        [
            CuspCause::TrimFails { edge: first },
            CuspCause::TrimFails { edge: first }
        ],
        "{:?}",
        done.report.skipped
    );
    assert!(done.changes.is_empty());
}

/// PF2407: the edge from `(0, 0, 0)` to `(10, 0, 0)` an 11-point cubic over `[0, 1]` with a
/// vertical control pair at `x = 10 (1/2 - 1e-6)` (and its mirror), over knots `1e-6` and
/// `2e-7` apart about `1/2`, rising `1e-3` and back; accuracy `1e-3`. Its radius falls below
/// the curve check's tolerance (`1e-3`) at `t = 0.49937` (the hodographs' closed forms). The
/// shape tests ran for over 40 minutes on it (the radius search halving a stretch at the
/// floats' resolution, its second derivative's enclosure 900 wide over a piece one float
/// wide); now they decide it, test 14 failing on that edge alone.
#[test]
fn a_vertical_control_pair_is_decided() {
    let (a, b) = (0.5 - 1e-6, 0.5 + 1e-6);
    let knots = vec![
        0.,
        0.,
        0.,
        0.,
        0.25,
        a,
        0.5 - 2e-7,
        0.5,
        0.5 + 2e-7,
        b,
        0.75,
        1.,
        1.,
        1.,
        1.,
    ];
    let points = vec![
        [0., 0., 0.],
        [0.1, 0., 0.],
        [2.5, 0., 0.],
        [10. * a, 0., 0.],
        [10. * a, 3e-4, 0.],
        [5., 1e-3, 0.],
        [10. * b, 3e-4, 0.],
        [10. * b, 0., 0.],
        [7.5, 0., 0.],
        [9., 0., 0.],
        [10., 0., 0.],
    ];
    let sheet = sheet_with(
        spline(knots, points),
        None,
        Extent1d::new(0.0, 1.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
        1e-3,
    );
    let first = sheet.edges().next().unwrap().id();
    let f = shapes(&sheet);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    let at: Vec<f64> = f
        .list
        .iter()
        .filter_map(|x| match x {
            Finding::CurveShape {
                edge,
                test: ShapeTest::Radius,
                at,
            } if *edge == first => Some(*at),
            _ => None,
        })
        .collect();
    assert_eq!(at.len(), 1, "{f:?}");
    assert!((at[0] - 0.499_37).abs() < 1e-5, "{at:?}");
}

/// The pin's 2D spike (`heal_curve_cusps_rebuilds_2d_uv_trim_spike_on_box_and_pole_surface`,
/// its box face): the edge from `(0, 0, 0)` to `(10, 0, 0)` a cubic over `[0, 1]` on a
/// cluster of knots at `t = 0.5`; its pcurve the same cubic in `(u, v) = (x, y)` but for a
/// hairpin of height `2e-3` at the cluster, every accuracy `5e-3` (the spike within it, so
/// no gap fails, but its radius fails the trim test). The pin's edge is the line, its pcurve
/// not on the same parameter; here the edge is the pcurve's own image less the spike. With
/// `s` the domain is `[0, s]` and the cluster `w` times as wide.
fn spike_sheet(s: f64, w: f64) -> Brep {
    let knots: Vec<f64> = [
        0.0,
        0.0,
        0.0,
        0.0,
        0.25,
        0.5 - 1e-4 * w,
        0.5 - 2e-5 * w,
        0.5,
        0.5 + 2e-5 * w,
        0.5 + 1e-4 * w,
        0.75,
        1.0,
        1.0,
        1.0,
        1.0,
    ]
    .iter()
    .map(|k| k * s)
    .collect();
    let xs = [
        0.0,
        0.08,
        0.20,
        0.35,
        0.5 - 1e-4 * w,
        0.5,
        0.5 + 1e-4 * w,
        0.65,
        0.80,
        0.92,
        1.0,
    ];
    let points: Vec<[f64; 2]> = xs
        .iter()
        .enumerate()
        .map(|(i, &x)| [10.0 * x, if i == 5 { 2e-3 } else { 0.0 }])
        .collect();
    let edge: Vec<[f64; 3]> = xs.iter().map(|&x| [10.0 * x, 0.0, 0.0]).collect();
    let kv = KnotVector::new(3, knots.clone()).unwrap();
    let pc = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
    let a = Point3::new(0.0, 0.0, 0.0);
    let b = Point3::new(10.0, 0.0, 0.0);
    sheet_with(
        spline(knots, edge),
        Some(pc),
        Extent1d::new(0.0, s).unwrap(),
        &[
            a,
            b,
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
        5e-3,
    )
}

fn sharp_trims(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| {
            matches!(
                x,
                Finding::TrimShape {
                    fault: TrimFault::Sharp,
                    ..
                }
            )
        })
        .count()
}

/// The pin's 2D spike heals: the trim test 13 fails before; healed (on `[0, 1]`, by the
/// reparametrization onto the edge's length, as the pin's first try), every shape test
/// passes, no gap opened, no accuracy grew, the edge count kept.
#[test]
fn a_2d_trim_spike_heals() {
    let b = spike_sheet(1.0, 1.0);
    heals_the_spike(&b);
}

/// The spike on `[0, 10]` (no reparametrization applies), ten times narrower so that test 13
/// still fails: the pcurve is rebuilt from its trace (a least-squares cubic), on the same
/// interval, and every shape test passes.
#[test]
fn a_2d_trim_spike_is_rebuilt() {
    let b = spike_sheet(10.0, 0.1);
    let done = heals_the_spike(&b);
    let e = b.edges().next().unwrap().id();
    let EdgeShape::Curve { interval, .. } = done.body.edge(e).unwrap().shape() else {
        panic!()
    };
    assert_eq!(*interval, Extent1d::new(0.0, 10.0).unwrap());
}

fn heals_the_spike(b: &Brep) -> scx_brep::op::Done<CuspCause> {
    let before = shapes(b);
    assert_eq!(sharp_trims(&before), 1, "{before:?}");
    let done = run(b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    assert!(gaps(&done.body).is_clean());
    assert_eq!(done.body.edges().len(), b.edges().len());
    no_accuracy_grew(b, &done.body);
    done
}

/// A caller that ran the full check itself hands its findings to `heal_cusps_found` (PF2127:
/// the same heal without a second reading): on the foldback hook, the full check's test 14
/// and trim findings heal as `heal_cusps`'s own reading does: the full check lists no shape
/// finding after (its other findings, the sheet's edges wide for its size, stay).
#[test]
fn a_callers_full_check_findings_heal() {
    let b = hook_sheet();
    let full = run(&b, &Stop::new(), |b, cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    })
    .unwrap();
    assert!(radius_fails(&full) >= 1, "{full:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps_found(b, &full, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    let after = run(&done.body, &Stop::new(), |b, cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    })
    .unwrap();
    assert!(
        !after
            .list
            .iter()
            .any(|f| matches!(f, Finding::CurveShape { .. } | Finding::TrimShape { .. })),
        "{after:?}"
    );
    assert_eq!(after.list.len(), full.list.len() - 2, "{full:?}\n{after:?}");
    // findings with nothing to heal leave the body as it is
    let clean = arc_sheet(1.0);
    let none = run(&clean, &Stop::new(), |b, cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    })
    .unwrap();
    let done = run(&clean, &Stop::new(), |b, cx| {
        heal_cusps_found(b, &none, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.changes.is_empty());
}

/// The pin's collapsed-pole sheet
/// (`heal_curve_cusps_heals_2d_uv_trim_near_collapsed_pole_without_dog_leg`): one face on a
/// bicubic Bezier patch over `[0, 1] x [-1, 0]` whose `v = -1` row is one point, the pole;
/// three edges round it, `u = 1` up from the pole, `v = 0` back along `u` and `u = 0` down to
/// the pole, each its exact iso-curve, the loop's pcurves jumping along the pole's row from
/// `(0, -1)` to `(1, -1)` as the pin's record. The last edge's pcurve is its line `(0, -t)`
/// but for a hairpin in `u` at `t = 0.5` over a cluster of knots, which fails the trim radius
/// test (test 13). Every accuracy as the pin's: `1e-3` at the vertices, `5e-3` on the edges.
/// Against the pin's: the pcurve's control points are at its knots' Greville abscissae (so
/// that it runs on the edge's parameter, as scx's finish asks) and the hairpin's control
/// point is `0.015` out, not `0.03` (the pin's stands `7.4e-3` off its edge, past the
/// edge's `5e-3`, which scx's finish refuses), and the pole is a collapsed edge used along
/// the row from `(0, -1)` to `(1, -1)`, where the pin's loop jumps: a loop is closed in uv,
/// so scx's finish refuses the jump (PF2813).
fn pole_sheet() -> Brep {
    use scx_num::fmath::{cos, sin};
    use scx_num::vector2d::Point2;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let row = |u: f64| {
        let a = 0.4 * u;
        [
            [0.0, 0.0, 0.0],
            [0.3 * sin(a), 0.3 * cos(a), 0.05],
            [sin(a), cos(a), 0.1],
            [2.0 * sin(a), 2.0 * cos(a), 0.1],
        ]
    };
    let ctrl: Vec<[[f64; 3]; 4]> = (0..4).map(|i| row(f64::from(i) / 3.0)).collect();
    let net = Net::new(4, 4, ctrl.iter().flatten().copied().collect()).unwrap();
    let bez = |a: f64, b: f64| KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap();
    let patch = NurbsSurface::new(bez(0.0, 1.0), bez(-1.0, 0.0), net, None).unwrap();
    let surface = Surface::Nurbs(Arc::new(patch));
    let at = |u: f64, v: f64| surface.point(Point2::new(u, v));
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vertex = |d: &mut Draft, p: Point3| {
        let mut r = VertexRecord::new(p);
        r.accuracy = recorded(1e-3);
        d.add_vertex(r).unwrap()
    };
    let pole = vertex(&mut d, at(0.0, -1.0));
    let v1 = vertex(&mut d, at(1.0, 0.0));
    let v2 = vertex(&mut d, at(0.0, 0.0));
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let line2 = |a: [f64; 2], b: [f64; 2]| {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, vec![a, b], None).unwrap()))
    };
    let pc2_knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.25, 0.4999, 0.49998, 0.5, 0.50002, 0.5001, 0.75, 1.0, 1.0, 1.0, 1.0,
    ];
    let pc2_points: Vec<[f64; 2]> = (0..11)
        .map(|i| {
            let t = (pc2_knots[i + 1] + pc2_knots[i + 2] + pc2_knots[i + 3]) / 3.0;
            [if i == 5 { 0.015 } else { 0.0 }, -t]
        })
        .collect();
    let pc2 = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, pc2_knots).unwrap(), pc2_points, None).unwrap(),
    ));
    let edges: [(Curve, [VertexId; 2], Curve2); 3] = [
        (
            cubic([ctrl[3][0], ctrl[3][1], ctrl[3][2], ctrl[3][3]], 1.0),
            [pole, v1],
            line2([1.0, -1.0], [1.0, 0.0]),
        ),
        (
            cubic([ctrl[3][3], ctrl[2][3], ctrl[1][3], ctrl[0][3]], 1.0),
            [v1, v2],
            line2([1.0, 0.0], [0.0, 0.0]),
        ),
        (
            cubic([ctrl[0][3], ctrl[0][2], ctrl[0][1], ctrl[0][0]], 1.0),
            [v2, pole],
            pc2,
        ),
    ];
    let mut uses = Vec::new();
    for (curve, ends, pc) in edges {
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: unit,
            },
            ends,
        );
        g.accuracy = recorded(5e-3);
        let e = d.add_edge(g).unwrap();
        let mut u = EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: pc,
                interval: unit,
            },
        );
        u.bound = recorded(5e-3);
        uses.push(u);
    }
    // the pole: a collapsed edge used along the row, where the pin's loop jumps (PF2813)
    let e = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [pole, pole]))
        .unwrap();
    uses.push(EdgeUse::new(
        e,
        Sense::Forward,
        UseGeom::Pcurve {
            curve: line2([0.0, -1.0], [1.0, -1.0]),
            interval: unit,
        },
    ));
    d.add_face(FaceRecord::new(
        surface,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The pin's collapsed-pole case: the full check lists the pcurve's sharp turn (test 13)
/// and nothing else; healed (the pcurve rebuilt from its trace, the fit in the patch's box),
/// the full check lists nothing (no dog-leg at the pole, no gap), the edge count kept and no
/// accuracy grew.
#[test]
fn a_2d_trim_spike_near_a_collapsed_pole_heals_without_dog_leg() {
    let b = pole_sheet();
    let full = |b: &Brep| {
        run(b, &Stop::new(), |b, cx| {
            scx_check::check(b, cx, scx_check::Scope::Full)
        })
        .unwrap()
    };
    let before = full(&b);
    assert_eq!(before.list.len(), 1, "{before:?}");
    assert_eq!(sharp_trims(&before), 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    let after = full(&done.body);
    assert!(after.is_clean(), "{after:?}");
    assert_eq!(done.body.edges().len(), b.edges().len());
    no_accuracy_grew(&b, &done.body);
}

/// A straight edge from `(0, 0, 0)` to `(10, 0, 0)` on `[0, 1]` with `n` in-plane wiggles
/// (control points alternating `±c` off the line on even knots) and, at the middle, a kink
/// of height `amp` over a cluster of knots `1e-6` wide; accuracy `acc`.
fn wiggle_sheet(n: usize, c: f64, amp: f64, acc: f64) -> Brep {
    wiggles_kinked(n, c, amp, acc, &[0.5], None)
}

/// [`wiggle_sheet`] with a kink at each of `kinks`.
fn wiggles_kinked(
    n: usize,
    c: f64,
    amp: f64,
    acc: f64,
    kinks: &[f64],
    mid_weight: Option<f64>,
) -> Brep {
    let w = 1e-6;
    let step = 1.0 / n as f64;
    let near = |t: f64| {
        kinks
            .iter()
            .map(|&k| (t - k).abs())
            .fold(f64::INFINITY, f64::min)
    };
    let nearest = |t: f64| {
        kinks
            .iter()
            .copied()
            .min_by(|a, b| (t - a).abs().total_cmp(&(t - b).abs()))
            .unwrap()
    };
    let mut ts: Vec<f64> = (1..n)
        .map(|i| i as f64 * step)
        .filter(|&t| near(t) > 2.0 * step)
        .collect();
    for &k in kinks {
        ts.extend([k - w, k - w / 5.0, k, k + w / 5.0, k + w]);
    }
    ts.sort_by(f64::total_cmp);
    let mut knots = vec![0.0; 4];
    knots.extend(ts.iter().copied());
    knots.extend([1.0; 4]);
    let m = knots.len() - 4;
    let mut points = Vec::with_capacity(m);
    for i in 0..m {
        let g = (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
        let y = if i == 0 || i == m - 1 {
            0.0
        } else if near(g) < 3.0 * w {
            amp * (1.0 - (g - nearest(g)).abs() / (3.0 * w))
        } else if i % 2 == 0 {
            c
        } else {
            -c
        };
        points.push([10.0 * g, y, 0.0]);
    }
    let weights = mid_weight.map(|w| {
        let mid = m / 2;
        (0..m)
            .map(|i| if i == mid { w } else { 1.0 })
            .collect::<Vec<f64>>()
    });
    let kv = KnotVector::new(3, knots).unwrap();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, weights).unwrap()));
    sheet_with(
        curve,
        None,
        Extent1d::new(0.0, 1.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
        acc,
    )
}

/// The refit's interior bridge (the interior case of the pin's `try_bridge_3d_cusp_hooks`):
/// 400 wiggles too fine for a refit within 128 control points, and a kink at the middle.
/// The heal keeps the curve outside the bridged span (the same points), replaces the kink,
/// and the check passes.
#[test]
fn an_interior_cusp_is_bridged() {
    let b = wiggle_sheet(400, 6e-3, 1.5e-3, 5e-3);
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    assert!(gaps(&done.body).is_clean());
    assert_eq!(done.body.edges().len(), b.edges().len());
    no_accuracy_grew(&b, &done.body);
    let e = b.edges().next().unwrap().id();
    let curve_of = |body: &Brep| {
        let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
            panic!()
        };
        assert_eq!(*interval, Extent1d::new(0.0, 1.0).unwrap());
        let Curve::Nurbs(c) = curve else { panic!() };
        (curve.clone(), c.points().len())
    };
    let ((old, was), (new, now)) = (curve_of(&b), curve_of(&done.body));
    // a bridge, not a refit: past the widest bridged span the curve is kept
    assert!(now < was && now > 128, "{was} -> {now}");
    for k in 0..=40 {
        let t = f64::from(k) / 40.0;
        if (t - 0.5).abs() <= 0.1 {
            continue;
        }
        let (p, q) = (new.point(t), old.point(t));
        assert!((p - q).length() < 1e-9, "{t}: {p:?} {q:?}");
    }
}

/// The refit's least-squares stage (the pin's fallback in `try_refit_3d_cusp_edge`): a
/// straight edge from `(0, 0, 0)` to `(10, 0, 0)` on 400 even knots, rational (its middle
/// control point, on the line, of weight `1.05`, so the refit within a distance, asked of
/// non-rational curves only, makes no candidate), with kinks of height `2e-3` at `0.3` and
/// `0.7` over knot clusters `1e-6` wide; accuracy `5e-3`. A bridge over one kink leaves the
/// other, so every bridge is refused; the cubic on 8 even spans closest to the curve's
/// samples is within half the tolerance of it at the same parameters and smooth. Healed: the
/// edge's curve is that cubic (8 even spans), every shape test passes, no gap opened, the
/// edge count is kept and no accuracy grew.
#[test]
fn a_rational_curve_with_two_kinks_heals_by_least_squares() {
    let b = wiggles_kinked(400, 0.0, 2e-3, 5e-3, &[0.3, 0.7], Some(1.05));
    let e = b.edges().next().unwrap().id();
    let curve_of = |body: &Brep| {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } = body.edge(e).unwrap().shape()
        else {
            panic!()
        };
        assert_eq!(*interval, Extent1d::new(0.0, 1.0).unwrap());
        Arc::clone(c)
    };
    assert!(curve_of(&b).is_rational());
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    assert!(gaps(&done.body).is_clean());
    assert_eq!(done.body.edges().len(), b.edges().len());
    no_accuracy_grew(&b, &done.body);
    let (old, new) = (curve_of(&b), curve_of(&done.body));
    let even: Vec<f64> = [0.0; 4]
        .into_iter()
        .chain((1..8).map(|j| f64::from(j) / 8.0))
        .chain([1.0; 4])
        .collect();
    assert_eq!(new.knots(), even.as_slice());
    assert_eq!(new.points().len(), 11);
    for k in 0..=80 {
        let t = f64::from(k) / 80.0;
        let (p, q) = (
            new.point(t, scx_nurbs::Approach::Above).unwrap(),
            old.point(t, scx_nurbs::Approach::Above).unwrap(),
        );
        let d = (0..3)
            .map(|k| (p[k] - q[k]) * (p[k] - q[k]))
            .sum::<f64>()
            .sqrt();
        assert!(d <= 2.5e-3, "{t}: {d}");
    }
}

/// A sheet on a flat bounded patch (`x = 10 u`, `y = 10 v` over `[0, 1]^2`, `z = 0`) whose
/// first edge runs along the patch's side `v = 0` and leaves it: a cubic on `[0, 10]` with
/// `y` exactly `0` up to `t = 4.5` and rising to `2` after (control points `0.3`, `1`, `2`
/// past the knot `4.5`), its pcurve the same spline in `(u, v)` but for the pin's 2D spike
/// (one control point `2e-4` into the patch over a cluster of knots `2e-4` wide about
/// `t = 2.5`), which fails the trim radius test (test 13). Lines close it through `(10, 10)`
/// and `(0, 10)`; every accuracy `5e-3`.
fn side_sheet() -> Brep {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots: Vec<f64> = [
        0.0, 0.0, 0.0, 0.0, 1.25, 2.499, 2.4998, 2.5, 2.5002, 2.501, 3.75, 4.5, 6.0, 8.0, 10.0,
        10.0, 10.0, 10.0,
    ]
    .to_vec();
    let n = knots.len() - 4;
    let greville = |i: usize| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
    let ys = |i: usize| match i {
        11 => 0.3,
        12 => 1.0,
        13 => 2.0,
        _ => 0.0,
    };
    let edge: Vec<[f64; 3]> = (0..n).map(|i| [greville(i), ys(i), 0.0]).collect();
    let pc: Vec<[f64; 2]> = (0..n)
        .map(|i| [greville(i) / 10.0, if i == 5 { 2e-4 } else { ys(i) / 10.0 }])
        .collect();
    let first = spline(knots.clone(), edge);
    let first_pc = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pc, None).unwrap(),
    ));
    let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
        ],
    )
    .unwrap();
    let surface = Surface::Nurbs(Arc::new(
        NurbsSurface::new(lin(), lin(), net, None).unwrap(),
    ));
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 2.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<VertexId> = corners
        .iter()
        .map(|&p| {
            let mut r = VertexRecord::new(p);
            r.accuracy = recorded(5e-3);
            d.add_vertex(r).unwrap()
        })
        .collect();
    let mut uses = Vec::new();
    for k in 0..4 {
        let (a, b) = (k, (k + 1) % 4);
        let (curve, over, c2) = if k == 0 {
            (
                first.clone(),
                Extent1d::new(0.0, 10.0).unwrap(),
                first_pc.clone(),
            )
        } else {
            let (p, q) = (corners[a], corners[b]);
            let line = Line::new(p, q - p).unwrap();
            let uv = |p: Point3| [p.x / 10.0, p.y / 10.0];
            let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let c2 = Curve2::Nurbs(Arc::new(
                NurbsCurve::new(kv, vec![uv(p), uv(q)], None).unwrap(),
            ));
            (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), c2)
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: over,
            },
            [vs[a], vs[b]],
        );
        g.accuracy = recorded(5e-3);
        let e = d.add_edge(g).unwrap();
        let mut u = EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: c2,
                interval: over,
            },
        );
        u.bound = recorded(5e-3);
        uses.push(u);
    }
    d.add_face(FaceRecord::new(
        surface,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The surface's box on a rebuilt trim (the pin's `UvClamp` in `validate_2d_uv_trim_candidate`):
/// [`side_sheet`]'s first pcurve runs along the patch's side `v = 0` and then leaves it, so
/// the least-squares fits of its trace ring past the side where it leaves; each fit's inner
/// control points are clamped into the patch's box before it is offered. Healed, the full
/// check lists nothing, every control point of the rebuilt pcurve is in `[0, 1]^2` and an
/// inner one stands on the side exactly (clamped there), the edge count is kept and no
/// accuracy grew.
#[test]
fn a_trim_fit_past_a_bounded_side_is_clamped_into_the_box() {
    let b = side_sheet();
    let full = |b: &Brep| {
        run(b, &Stop::new(), |b, cx| {
            scx_check::check(b, cx, scx_check::Scope::Full)
        })
        .unwrap()
    };
    let before = full(&b);
    assert_eq!(sharp_trims(&before), 1, "{before:?}");
    assert_eq!(before.list.len(), 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    let after = full(&done.body);
    assert!(after.is_clean(), "{after:?}");
    let e = b.edges().next().unwrap().id();
    let u = done.body.edge(e).unwrap().uses().next().unwrap();
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(pc),
        ..
    } = u.geom()
    else {
        panic!()
    };
    let pts = pc.points();
    assert!(
        pts.iter()
            .all(|p| (0.0..=1.0).contains(&p[0]) && (0.0..=1.0).contains(&p[1])),
        "{pts:?}"
    );
    assert!(pts[1..pts.len() - 1].iter().any(|p| p[1] == 0.0), "{pts:?}");
    assert_eq!(done.body.edges().len(), b.edges().len());
    no_accuracy_grew(&b, &done.body);
}

/// A bump of `a` in `y` at the middle of the edge from `(0, 0, 0)` to `(10, 0, 0)`, a cubic
/// on `[0, 1]` over a cluster of knots `w` apart about `1/2`, in the sheet's plane, its
/// pcurve the plane's image of it (so the trim has the bump too), every accuracy `acc`.
fn narrow_bump_sheet(a: f64, w: f64, acc: f64) -> Brep {
    let lerp = |t: f64| [10.0 * t, 0.0, 0.0];
    let bump = |t: f64, dy: f64| [10.0 * t, dy, 0.0];
    let knots = vec![
        0.0,
        0.0,
        0.0,
        0.0,
        0.25,
        0.5 - 2.0 * w,
        0.5 - w,
        0.5,
        0.5 + w,
        0.5 + 2.0 * w,
        0.75,
        1.0,
        1.0,
        1.0,
        1.0,
    ];
    let points = vec![
        lerp(0.0),
        lerp(0.08),
        lerp(0.20),
        lerp(0.35),
        bump(0.5 - w, 0.3 * a),
        bump(0.5, a),
        bump(0.5 + w, 0.3 * a),
        lerp(0.65),
        lerp(0.80),
        lerp(0.92),
        lerp(1.0),
    ];
    sheet(
        spline(knots, points),
        Extent1d::new(0.0, 1.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
        acc,
    )
}

/// PF2258, a refit at an import's accuracy: every accuracy below the zone (`1e-5`), so the
/// edge's tolerance is the zone. A bump of `2e-6` over knots `1e-6` apart fails test 14 (its
/// radius about `2.5e-5`, the tolerance about `1e-3`) and its trim test 13. The refit within
/// a quarter of the zone takes the bump out, and its parameter crowds into the old knot
/// cluster: no fit of the pin's traces follows it within the zone, so the trim sync gives
/// the use the candidate's own pcurve (the plane's image of it). Healed with the edge kept,
/// every shape test passes, no gap opened, the lift is exact and no accuracy grew. Refused
/// on main (`TrimFails`).
#[test]
fn a_refit_at_import_accuracy_takes_its_exact_trim() {
    let b = narrow_bump_sheet(2e-6, 1e-6, 1e-9);
    assert_eq!(b.resolution().zone().mm(), 1e-5);
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    assert_eq!(sharp_trims(&before), 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    assert!(gaps(&done.body).is_clean());
    assert_eq!(done.body.edges().len(), b.edges().len());
    let lift = first_lift(&done.body, 1e-9);
    assert_eq!(lift.exceeds(1e-9), Some(false), "{lift:?}");
    no_accuracy_grew(&b, &done.body);
}

/// The pin's foldback hook at an import's accuracy (the zone, `1e-5`): the hook stands
/// `3.5e-3` past the edge's end, far past the tolerance, so no edit within it mends it (each
/// refit keeps the hook, each bridge leaves the curve by more), nor its trim's sharp turn:
/// both skipped, the body as it was.
#[test]
fn a_foldback_hook_past_import_accuracy_is_refused() {
    let (knots, points) = hook();
    let b = sheet(
        spline(knots, points),
        Extent1d::new(-0.1, 0.0).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        1e-9,
    );
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Skip, cx)
    })
    .unwrap();
    // the curve's item, then its sharp trim's (the 2D path)
    assert_eq!(done.report.skipped.len(), 2, "{:?}", done.report.skipped);
    assert!(done.changes.is_empty());
}
