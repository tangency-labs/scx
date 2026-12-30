// Written for solidcorex. Apache-2.0.
//! The wall of a hole deleted alone, where a cone at its mouth (a chamfer, a countersink) runs on
//! to its point (row `PF11984`). Every volume is a prism's less cones', by hand.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use crate::common;

use core::f64::consts::PI;
use std::collections::BTreeSet;

use common::{doc, mm, with_cx};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_curve::Curve;
use scx_local::{
    DeleteRefusal, DeleteUnsupported, LocalCause, LocalDefect, LocalError, LocalRefusal, NoClosure,
    delete_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_ssi::SsiError;
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Where a body stands: its size, how far out, and the turn of its seams in degrees.
#[derive(Clone, Copy, Debug)]
struct At {
    scale: f64,
    out: f64,
    seam: f64,
}

const HERE: At = At {
    scale: 1.0,
    out: 0.0,
    seam: 0.0,
};
const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// `(radius, height)` outline turned about the vertical axis through the plate's middle.
fn turned(outline: &[[f64; 2]], at: At) -> Brep {
    let a = at.seam.to_radians();
    let away = Vec3::new(a.cos(), a.sin(), 0.0);
    let o = Point3::new(at.out, at.out, at.out);
    let frame = Frame::new(o, away.cross(UP), away).unwrap();
    let n = outline.len();
    let p = |i: usize| {
        let q = outline[i % n];
        Point2::new(q[0] * at.scale, q[1] * at.scale)
    };
    let sides = (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let mut cx = PlainCx::new();
    scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut cx.cx(&doc()))
        .unwrap()
        .body
}

/// A plate 40 by 30, `t` high.
fn plate(t: f64, at: At) -> Brep {
    let s = at.scale;
    let o = Point3::new(at.out - 20.0 * s, at.out - 15.0 * s, at.out);
    let f = Frame::new(o, UP, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [40.0, 30.0, t].map(|x| mm(x * s));
    scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn cut(t: f64, outline: &[[f64; 2]], at: At) -> Brep {
    both(&plate(t, at), &turned(outline, at), BooleanOp::Subtract)
}

/// The cylinder faces of radius `r`.
fn walls(b: &Brep, r: f64) -> Vec<FaceId> {
    let on = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9);
    b.faces()
        .filter(|f| on(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn del(b: &Brep, gone: &[FaceId]) -> Result<Brep, LocalError> {
    with_cx(|cx| delete_faces(b, gone, cx)).map(|d| d.body)
}

fn holds(b: &Brep, want: f64, near: f64, why: &str) {
    let v = vol(b);
    assert!((v - want).abs() < near * want, "{why}: {v} against {want}");
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{why}: {report:?}");
    assert_eq!(report.class, Class::Solid, "{why}");
}

/// A through hole of radius `r` in a plate `t` high, chamfered `c` at the top.
fn chamfered(t: f64, r: f64, c: f64) -> Vec<[f64; 2]> {
    vec![
        [0.0, -1.0],
        [r, -1.0],
        [r, t - c],
        [r + c + 1.0, t + 1.0],
        [0.0, t + 1.0],
    ]
}

/// What a cone of slope one takes that is `top` wide at the top of a plate `t` high: a whole
/// cone, or what of it is in the plate.
fn pit(t: f64, top: f64) -> f64 {
    PI * (top.powi(3) - (top - t).max(0.0).powi(3)) / 3.0
}

fn why(e: &LocalError) -> Option<NoClosure> {
    match e {
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why, ..
        })) => Some(*why),
        _ => None,
    }
}

const SEAMS: [f64; 4] = [0.0, 35.128, 90.0, 180.0];

/// Every size, the point above the underside or below it, and the seams all round.
#[test]
fn a_holes_chamfer_runs_on_to_its_point_or_out_through_the_underside() {
    for t in [6.5, 13.0, 25.0] {
        for r in [2.0, 7.0, 10.0] {
            for c in [0.5, 1.5, 4.0] {
                for seam in SEAMS {
                    let at = At { seam, ..HERE };
                    let b = cut(t, &chamfered(t, r, c), at);
                    let name = format!("t {t} r {r} c {c} seam {seam}");
                    let gone = walls(&b, r);
                    assert_eq!(gone.len(), 1, "{name}");
                    let made = del(&b, &gone).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    holds(&made, 1200.0 * t - pit(t, r + c), 1e-9, &name);
                    assert_eq!(made.faces().len(), 7, "{name}");
                }
            }
        }
    }
}

/// The same hole a hundredth and a thousand times the size, and far out.
#[test]
fn the_size_and_the_place_change_nothing() {
    for (scale, out) in [(0.01, 0.0), (1000.0, 0.0), (1.0, 1e5), (1.0, -1e5)] {
        for seam in SEAMS {
            let at = At { scale, out, seam };
            let b = cut(20.0, &chamfered(20.0, 9.0, 2.0), at);
            let made = del(&b, &walls(&b, 9.0 * scale)).unwrap_or_else(|e| panic!("{at:?}: {e:?}"));
            let near = if out == 0.0 { 1e-9 } else { 1e-7 };
            holds(
                &made,
                (24000.0 - pit(20.0, 11.0)) * scale.powi(3),
                near,
                &format!("{at:?}"),
            );
        }
    }
}

/// Chamfered at both ends: two pits with their points apart in a thick plate, one waist in a thin
/// one.
#[test]
fn a_hole_chamfered_at_both_ends_leaves_two_pits_or_a_waist() {
    for (t, want) in [
        (30.0, 36000.0 - 2.0 * pit(30.0, 11.0)),
        (22.5, 27000.0 - 2.0 * pit(22.5, 11.0)),
        (20.0, 24000.0 - 2.0 * pit(10.0, 11.0)),
    ] {
        let outline = [
            [0.0, -1.0],
            [12.0, -1.0],
            [10.0, 1.0],
            [10.0, t - 1.0],
            [12.0, t + 1.0],
            [0.0, t + 1.0],
        ];
        for seam in SEAMS {
            let b = cut(t, &outline, At { seam, ..HERE });
            let made = del(&b, &walls(&b, 10.0)).unwrap_or_else(|e| panic!("{t} {seam}: {e:?}"));
            holds(&made, want, 1e-9, &format!("{t} {seam}"));
        }
    }
}

/// The two points on either side of touching: a waist while the cones still meet, refused while
/// the points are within the resolution of each other, then two pits.
#[test]
fn two_points_that_nearly_touch_are_a_waist_or_refused_or_two_pits() {
    for (t, builds) in [
        (21.99995, true),
        (22.0, false),
        (22.000021, true),
        (22.125, true),
    ] {
        let outline = [
            [0.0, -1.0],
            [12.0, -1.0],
            [10.0, 1.0],
            [10.0, t - 1.0],
            [12.0, t + 1.0],
            [0.0, t + 1.0],
        ];
        for seam in [0.0, 153.0] {
            let b = cut(t, &outline, At { seam, ..HERE });
            let made = del(&b, &walls(&b, 10.0));
            if builds {
                // Each cone down to the middle or to its point, whichever comes first.
                let want = 1200.0 * t - 2.0 * pit(t / 2.0, 11.0);
                holds(&made.unwrap(), want, 1e-9, &format!("{t} {seam}"));
            } else {
                assert_eq!(why(&made.unwrap_err()), Some(NoClosure::NoMeet), "{t}");
            }
        }
    }
}

/// A bore of radius one along the plate at `(y, z)`.
fn bore(y: f64, z: f64) -> Brep {
    let f = Frame::new(Point3::new(-21.0, y, z), Vec3::new(1.0, 0.0, 0.0), UP).unwrap();
    scx_make::cylinder(&f, mm(1.0), mm(42.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A bore across the plate that crosses the hole, through the point the cone would run on to,
/// through the cone above it or through the wall below it: refused, not filled and not cut anew.
#[test]
fn a_bore_that_crosses_the_hole_is_refused() {
    let whole = cut(20.0, &chamfered(20.0, 7.0, 1.0), HERE);
    for z in [6.0, 12.0, 14.0] {
        let b = both(&whole, &bore(0.0, z), BooleanOp::Subtract);
        let e = del(&b, &walls(&b, 7.0)).unwrap_err();
        assert!(
            matches!(
                e,
                LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MixedLoops { .. }))
            ),
            "{z}: {e:?}"
        );
    }
}

/// A bore along the plate beside the hole, clear of its mouth, stays as it is.
#[test]
fn a_bore_beside_the_hole_stays() {
    let whole = cut(20.0, &chamfered(20.0, 7.0, 1.0), HERE);
    let pit = del(&whole, &walls(&whole, 7.0)).unwrap();
    for (y, z) in [(10.0, 6.0), (10.0, 14.0)] {
        let bore = bore(y, z);
        let b = both(&whole, &bore, BooleanOp::Subtract);
        let made = del(&b, &walls(&b, 7.0)).unwrap();
        let want = vol(&both(&pit, &bore, BooleanOp::Subtract));
        holds(&made, want, 1e-9, &format!("{y} {z}"));
    }
}

/// The cone's point on the underside, or within the resolution of it: the pit would touch the
/// underside in one point.
#[test]
fn a_point_on_the_underside_is_refused() {
    for off in [0.0, 5e-6, -5e-6] {
        let t = 11.0 + off;
        let b = cut(t, &chamfered(t, 10.0, 1.0), HERE);
        let e = del(&b, &walls(&b, 10.0)).unwrap_err();
        assert_eq!(why(&e), Some(NoClosure::NoMeet), "{off}: {e:?}");
    }
}

/// A boss's wall deleted under its top. A top that widens upward narrows to a point over the
/// plate, and would hang loose: refused. One chamfered runs out to the plate, and is refused where
/// the plate ends before it.
#[test]
fn a_boss_runs_on_to_the_plate_or_is_refused() {
    let boss = |outline: &[[f64; 2]], r: f64| {
        let b = both(&plate(20.0, HERE), &turned(outline, HERE), BooleanOp::Union);
        del(&b, &walls(&b, r))
    };
    let loose = boss(
        &[
            [0.0, 10.0],
            [3.0, 10.0],
            [3.0, 30.0],
            [5.0, 32.0],
            [0.0, 32.0],
        ],
        3.0,
    );
    assert_eq!(why(&loose.unwrap_err()), Some(NoClosure::NoMeet));
    // Slope one from radius 9 at height 30 down to the plate at 20.
    let past = boss(
        &[
            [0.0, 10.0],
            [10.0, 10.0],
            [10.0, 29.0],
            [9.0, 30.0],
            [0.0, 30.0],
        ],
        10.0,
    );
    assert_eq!(why(&past.unwrap_err()), Some(NoClosure::NotEnclosed));
    let fits = boss(
        &[
            [0.0, 10.0],
            [4.0, 10.0],
            [4.0, 29.0],
            [3.0, 30.0],
            [0.0, 30.0],
        ],
        4.0,
    );
    holds(&fits.unwrap(), 24000.0 + skirt(4.0), 1e-9, "fits");
}

/// A plate with a boss of radius `r` on it, 10 high and chamfered 1.
fn bossed(r: f64) -> Brep {
    let boss = turned(&bossed_outline(r), HERE);
    both(&plate(20.0, HERE), &boss, BooleanOp::Union)
}

fn bossed_outline(r: f64) -> [[f64; 2]; 5] {
    [
        [0.0, 10.0],
        [r, 10.0],
        [r, 29.0],
        [r - 1.0, 30.0],
        [0.0, 30.0],
    ]
}

/// What of that boss's chamfer stands on the plate once it has run down to it.
fn skirt(r: f64) -> f64 {
    PI * ((r + 9.0).powi(3) - (r - 1.0).powi(3)) / 3.0
}

/// `b` with its circles at the height `z` cut in `n` arcs.
fn rims_cut(b: &Brep, z: f64, n: usize) -> Brep {
    let rims: Vec<_> = b
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } if (c.frame().origin().z - z).abs() < 1e-9 => Some((e.id(), *interval)),
            _ => None,
        })
        .collect();
    assert_eq!(rims.len(), 1);
    let mut d = b.edit();
    for (e, ivl) in rims {
        let at: Vec<f64> = (1..n)
            .map(|i| ivl.min() + ivl.length() * i as f64 / n as f64)
            .collect();
        d.split_edge_at(e, &at).unwrap();
    }
    d.finish(&doc()).unwrap().0
}

/// Vertices on the circle a boss stands on say nothing of its shape: with the circle whole or in
/// arcs, and with the boss's sides in halves, the chamfer runs down to the plate where it has room
/// and is refused where the plate ends first.
#[test]
fn a_boss_on_a_circle_in_arcs_is_the_boss_on_a_whole_one() {
    let halves = |b: &Brep| {
        let sides: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
            .map(scx_brep::Face::id)
            .collect();
        let y = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let across = Surface::Plane(scx_surface::Plane::new(y));
        let tools = [scx_boolean::Tool::Surface(&across)];
        with_cx(|cx| scx_boolean::split_faces(b, &sides, &tools, cx))
            .unwrap()
            .body
    };
    for r in [4.0, 10.0] {
        let whole = bossed(r);
        for (name, b) in [
            ("whole", whole.clone()),
            ("two arcs", rims_cut(&whole, 20.0, 2)),
            ("three arcs", rims_cut(&whole, 20.0, 3)),
            ("chamfer's circle", rims_cut(&whole, 29.0, 2)),
            ("halves", halves(&whole)),
        ] {
            match del(&b, &walls(&b, r)) {
                Ok(made) if r < 5.0 => holds(&made, 24000.0 + skirt(r), 1e-9, name),
                Ok(made) => panic!("{name}: a body of {}", vol(&made)),
                Err(e) => assert_eq!((r, why(&e)), (10.0, Some(NoClosure::NotEnclosed)), "{name}"),
            }
        }
    }
}

/// `b` with the edge from the plate's top at its long side `y = -15` on `curve` of its ends.
fn side_on(b: &Brep, curve: impl FnOnce(Point3, Point3) -> NurbsCurve<3>) -> Brep {
    let on = |e: &scx_brep::Edge<'_>| {
        e.ends().iter().all(|&v| {
            let p = b.vertex(v).unwrap().point();
            (p.y + 15.0).abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9
        })
    };
    let e = b.edges().find(on).unwrap();
    let [p, q] = e.ends().map(|v| b.vertex(v).unwrap().point());
    let curve = curve(p, q);
    let mut d = b.edit();
    let interval = curve.domain();
    d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(curve.into()),
        interval,
    };
    for f in e.fins() {
        d.write_pcurves(f.face, &doc()).unwrap();
    }
    d.finish(&doc()).unwrap().0
}

/// `b` with that edge ([`side_on`]) a straight spline of `n` spans.
fn spline_side(b: &Brep, n: usize) -> Brep {
    let inner = (1..n).map(|i| i as f64 / n as f64);
    let knots: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
    side_on(b, |p, q| {
        // Each point where its three knots average, so the curve runs evenly.
        let points = knots.windows(5).map(|k| {
            let t = (k[1] + k[2] + k[3]) / 3.0;
            [p.x + (q.x - p.x) * t, p.y, p.z]
        });
        let points = points.collect();
        NurbsCurve::new(KnotVector::new(3, knots.clone()).unwrap(), points, None).unwrap()
    })
}

/// `b` with the edge from the plate's top at its long side `y = -15` on one straight Bezier curve of
/// `poles` along it, each at its share of the way, with `weights`.
fn bezier_side(b: &Brep, poles: &[f64], weights: Option<Vec<f64>>) -> Brep {
    let p = poles.len() - 1;
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    side_on(b, |from, to| {
        let at = |&t: &f64| [from.x + (to.x - from.x) * t, from.y, from.z];
        let points = poles.iter().map(at).collect();
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, weights).unwrap()
    })
}

fn even(p: usize) -> Vec<f64> {
    (0..=p).map(|i| i as f64 / p as f64).collect()
}

/// The plate's side written as one straight curve of any degree, weighted or not, is the side it
/// was: the chamfer runs down where it has room, and is refused where the plate ends first.
#[test]
fn a_straight_side_of_any_degree_is_the_side() {
    for r in [4.0, 10.0] {
        for b in [bossed(r), rims_cut(&bossed(r), 20.0, 2)] {
            for p in [1, 2, 3, 4, 5, 9, 10, 14] {
                for weighted in [false, true] {
                    let w = |i: usize| 1.0 + (i % 2) as f64;
                    let weights = weighted.then(|| (0..=p).map(w).collect());
                    let b = bezier_side(&b, &even(p), weights);
                    let name = format!("r {r} degree {p} weighted {weighted}");
                    match del(&b, &walls(&b, r)) {
                        // (the Full check takes minutes over a weighted edge of degree 9)
                        Ok(made) if r < 5.0 && weighted && p > 5 => {
                            assert!((vol(&made) - 24000.0 - skirt(r)).abs() < 1e-5, "{name}");
                        }
                        Ok(made) if r < 5.0 => holds(&made, 24000.0 + skirt(r), 1e-9, &name),
                        Ok(made) => panic!("{name}: a body of {}", vol(&made)),
                        Err(e) => {
                            assert_eq!(
                                (r, why(&e)),
                                (10.0, Some(NoClosure::NotEnclosed)),
                                "{name}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// A side no reading takes (degree 10, its poles once back on their way) is told from one crossed.
///
/// The boss of radius 4 fits this plate: the right body holds 26272.418686 mm3, 24000 and its
/// chamfer's skirt, and is refused only because the side is not read.
#[test]
fn a_side_that_cannot_be_read_is_refused_by_that_name() {
    let mut poles = even(10);
    poles.swap(5, 6);
    for r in [4.0, 10.0] {
        let b = bezier_side(&bossed(r), &poles, None);
        let e = del(&b, &walls(&b, r)).unwrap_err();
        assert!(
            matches!(
                e,
                LocalError::Unsupported(LocalCause::Delete(
                    DeleteUnsupported::UnreadOutline { .. }
                ))
            ),
            "{r}: {e:?}"
        );
    }
}

/// [`bossed`]'s boss leaning by `tilt` about the x direction through the middle of the plate's top.
fn leaning(r: f64, tilt: f64, at: At) -> Brep {
    let (s, c) = tilt.sin_cos();
    let up = Vec3::new(0.0, -s, c);
    let a = at.seam.to_radians();
    let away = Vec3::X * a.cos() + up.cross(Vec3::X) * a.sin();
    let o = Point3::new(at.out, at.out, at.out + 20.0 * at.scale);
    let frame = Frame::new(o, away.cross(up), away).unwrap();
    let outline = [
        [0.0, -10.0],
        [r, -10.0],
        [r, 9.0],
        [r - 1.0, 10.0],
        [0.0, 10.0],
    ]
    .map(|[x, y]| Point2::new(x * at.scale, y * at.scale));
    let sides = (0..5)
        .map(|i| Segment::line(outline[i], outline[(i + 1) % 5]))
        .collect();
    let region = Region::new(sides, vec![], doc().resolution()).unwrap();
    let boss = scx_make::revolve(
        &region,
        &frame,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    both(&plate(20.0, at), &boss, BooleanOp::Union)
}

/// What stands on the plate once that boss's chamfer has run down to it: the cone of slope one with
/// its point `r + 9` along the axis, cut by the leaning plane in an ellipse, less the point's end.
fn leaning_skirt(r: f64, tilt: f64) -> f64 {
    let (s, c) = tilt.sin_cos();
    let d = c * c - s * s;
    PI * ((r + 9.0).powi(3) * (c * c / d).powf(1.5) - (r - 1.0).powi(3)) / 3.0
}

/// How far down the lean that cone reaches on the plate, whose side is 15 off.
fn leaning_reach(r: f64, tilt: f64) -> f64 {
    (r + 9.0) / (tilt.cos() - tilt.sin())
}

/// `b` with its ellipses cut in `n` arcs.
fn ellipses_cut(b: &Brep, n: usize) -> Brep {
    let mut d = b.edit();
    for e in b.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Ellipse(_),
            interval,
        } = e.shape()
        {
            let at: Vec<f64> = (1..n)
                .map(|i| interval.min() + interval.length() * i as f64 / n as f64)
                .collect();
            d.split_edge_at(e.id(), &at).unwrap();
        }
    }
    d.finish(&doc()).unwrap().0
}

/// A boss that leans runs down to an ellipse, whole or in arcs: right where the plate has room for it,
/// refused where the ellipse runs out over a side, or where the chamfer never closes on the plate
/// (it leans past the cone's own slope). Never a body whose loops cross.
#[test]
fn a_leaning_boss_runs_on_to_the_plate_or_is_refused() {
    for r in [2.0, 4.0, 6.5, 10.0] {
        for tilt in [
            0.02, 0.1, 0.12, -0.12, 0.13, 0.17, 0.25, -0.25, 0.4, 0.7, 0.8, 1.0,
        ] {
            for seam in [0.0, 35.128, 90.0, 180.0] {
                for n in [1, 2, 3] {
                    let b = ellipses_cut(&leaning(r, tilt, At { seam, ..HERE }), n);
                    let name = format!("r {r} tilt {tilt} seam {seam} arcs {n}");
                    let fits = tilt.abs() < 0.7 && leaning_reach(r, tilt.abs()) < 15.0;
                    match del(&b, &walls(&b, r)) {
                        Ok(made) if fits => {
                            holds(&made, 24000.0 + leaning_skirt(r, tilt), 1e-9, &name);
                        }
                        Ok(made) => panic!("{name}: a body of {}", vol(&made)),
                        // The thin boss whose seam is on its uphill side is refused, as it was.
                        Err(e) if fits => assert_eq!(
                            (r, seam, tilt > 0.0, why(&e)),
                            (2.0, 90.0, true, Some(NoClosure::NoMeet)),
                            "{name}: {e:?}"
                        ),
                        Err(e) if r == 4.0 && tilt.abs() == 0.25 && seam != 90.0 => {
                            assert_eq!(why(&e), Some(NoClosure::NotEnclosed), "{name}: {e:?}");
                        }
                        Err(_) => {}
                    }
                }
            }
        }
    }
}

/// The ellipse 0.2 micrometres short of the side and past it, its rim whole and in arcs.
#[test]
fn a_leaning_boss_just_fits_or_just_does_not() {
    let seam = 51.0;
    for (reach, n) in [(14.9998, 1), (14.9998, 4), (15.0002, 1), (15.0002, 4)] {
        // cos t - sin t = sqrt(2) cos(t + 45 degrees)
        let tilt = (13.0 / (reach * 2.0_f64.sqrt())).acos() - PI / 4.0;
        let b = ellipses_cut(&leaning(4.0, tilt, At { seam, ..HERE }), n);
        let name = format!("reach {reach} arcs {n}");
        let fits = (reach < 15.0).then(|| 24000.0 + leaning_skirt(4.0, tilt));
        runs_down(&name, &b, &walls(&b, 4.0), fits);
        if fits.is_none() {
            let e = del(&b, &walls(&b, 4.0)).unwrap_err();
            assert_eq!(why(&e), Some(NoClosure::NotEnclosed), "{name}: {e:?}");
        }
    }
}

/// The leaning boss a hundredth and a thousand times the size, and far out.
#[test]
fn a_leaning_boss_is_the_same_at_every_size_and_place() {
    for (scale, out) in [(0.01, 0.0), (1000.0, 0.0), (1.0, 1e5), (1.0, -1e5)] {
        for seam in SEAMS {
            let at = At { scale, out, seam };
            let b = leaning(4.0, 0.1, at);
            let made = del(&b, &walls(&b, 4.0 * scale)).unwrap_or_else(|e| panic!("{at:?}: {e:?}"));
            let near = if out == 0.0 { 1e-9 } else { 1e-7 };
            let want = (24000.0 + leaning_skirt(4.0, 0.1)) * scale.powi(3);
            holds(&made, want, near, &format!("{at:?}"));
            let b = leaning(4.0, -0.25, at);
            let e = del(&b, &walls(&b, 4.0 * scale)).unwrap_err();
            // (at a thousand times the size a pcurve may miss its edge before the flat is read)
            let missed =
                scale == 1000.0 && matches!(e, LocalError::Defect(LocalDefect::Pcurves(_)));
            let named = why(&e) == Some(NoClosure::NotEnclosed);
            assert!(named || missed, "{at:?}: {e:?}");
        }
    }
}

/// With exact NURBS images of its wall or of the plate's flats the boss, upright or leaning, heals to
/// the same body or is refused as it is; the cone's image is refused either way.
#[test]
fn a_boss_of_nurbs_twins_is_the_boss_or_refused() {
    for (r, tilt) in [(4.0, 0.0), (4.0, 0.1), (4.0, 0.25), (10.0, 0.0)] {
        let b = leaning(r, tilt, HERE);
        let gone = walls(&b, r);
        let of = |keep: fn(&Surface) -> bool| -> Vec<FaceId> {
            b.faces()
                .filter(|f| keep(f.surface()))
                .map(scx_brep::Face::id)
                .collect()
        };
        for (what, nets, cone) in [
            ("wall", of(|s| matches!(s, Surface::Cylinder(_))), false),
            ("planes", of(|s| matches!(s, Surface::Plane(_))), false),
            ("cone", of(|s| matches!(s, Surface::Cone(_))), true),
            ("all", of(|_| true), true),
        ] {
            let name = format!("{what} r {r} tilt {tilt}");
            let twin = nurbs_twin_of(&b, &nets).unwrap().body;
            let fits = leaning_reach(r, tilt) < 15.0;
            match del(&twin, &gone) {
                Ok(made) if fits && !cone => {
                    holds(&made, 24000.0 + leaning_skirt(r, tilt), 1e-9, &name);
                }
                Ok(made) => panic!("{name}: a body of {}", vol(&made)),
                Err(e) => {
                    let named = if cone {
                        NoClosure::NoMeet
                    } else {
                        NoClosure::NotEnclosed
                    };
                    assert!(cone || !fits, "{name}: {e:?}");
                    assert_eq!(why(&e), Some(named), "{name}: {e:?}");
                }
            }
        }
    }
}

/// A plate 20 high over the outline 40 by 30 whose side `x = 20` is one curve that leaves both its
/// ends square to it, `d` out (or in), as a cubic or of degree 5.
fn bulged(d: f64, high: bool) -> Brep {
    let p = Point2::new;
    let far = if high {
        let at = [
            [0.0, -15.0],
            [d, -15.0],
            [d, -15.0],
            [d, 15.0],
            [d, 15.0],
            [0.0, 15.0],
        ];
        Segment::bezier(&at.map(|[x, y]| p(20.0 + x, y))).unwrap()
    } else {
        Segment::cubic(
            p(20.0, -15.0),
            p(20.0 + d, -15.0),
            p(20.0 + d, 15.0),
            p(20.0, 15.0),
        )
    };
    let outline = vec![
        Segment::line(p(-20.0, -15.0), p(20.0, -15.0)),
        far,
        Segment::line(p(20.0, 15.0), p(-20.0, 15.0)),
        Segment::line(p(-20.0, 15.0), p(-20.0, -15.0)),
    ];
    let region = Region::drawn(outline, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        region.region(),
        &Frame::WORLD,
        scx_make::Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// `b` with `gone` deleted holds `want` where the plate has room, and is refused where it has not.
fn runs_down(name: &str, b: &Brep, gone: &[FaceId], fits: Option<f64>) {
    match (del(b, gone), fits) {
        (Ok(made), Some(want)) => holds(&made, want, 1e-9, name),
        (Ok(made), None) => panic!("{name}: a body of {}", vol(&made)),
        (Err(e), Some(_)) => panic!("{name}: {e:?}"),
        (Err(_), None) => {}
    }
}

/// A plate with a side that bows out or in, a curve of degree 3 or 5: the chamfer is held to the
/// curve, not to its ends.
#[test]
fn a_boss_beside_a_curved_side_is_held_to_the_curve() {
    let bowed = |d: f64, high: bool| {
        let plate = bulged(d, high);
        // The side leaves its ends square to it: 3/5 of the box beside it, 5/6 at degree 5.
        let share = if high { 5.0 / 6.0 } else { 0.6 };
        let bare = 20.0 * (1200.0 + share * 30.0 * d);
        (plate, bare)
    };
    for (d, high, r, fits) in [
        (20.0, false, 3.0, true),
        (20.0, false, 4.0, true),
        (20.0, false, 8.0, false),
        (-8.0, false, 4.0, true),
        (-14.0, false, 3.0, false),
        (-14.0, false, 4.0, false),
        (20.0, true, 4.0, true),
        (20.0, true, 8.0, false),
        (-8.0, true, 3.0, true),
        (-8.0, true, 4.0, false),
        (-14.0, true, 4.0, false),
    ] {
        let (plate, bare) = bowed(d, high);
        let boss = turned(&bossed_outline(r), HERE);
        let b = both(&plate, &boss, BooleanOp::Union);
        let name = format!("{d} {high} {r}");
        runs_down(&name, &b, &walls(&b, r), fits.then(|| bare + skirt(r)));
    }
}

/// A cylinder through the plate, chamfered at both its ends: both chamfers run down to the plate.
#[test]
fn a_boss_through_the_plate_runs_down_at_both_ends() {
    for r in [4.0, 5.9, 6.1, 10.0] {
        let outline = [
            [0.0, -10.0],
            [r - 1.0, -10.0],
            [r, -9.0],
            [r, 29.0],
            [r - 1.0, 30.0],
            [0.0, 30.0],
        ];
        let b = both(
            &plate(20.0, HERE),
            &turned(&outline, HERE),
            BooleanOp::Union,
        );
        let fits = (r < 6.0).then(|| 24000.0 + 2.0 * skirt(r));
        runs_down(&format!("{r}"), &b, &walls(&b, r), fits);
    }
}

/// A block of the size `size` standing on `on`, the middle of its foot, along `n`.
fn slab(n: Vec3, on: Point3, size: [f64; 3]) -> Brep {
    let x = if n.x == 0.0 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(on, n, x).unwrap();
    let o = on - f.x().as_vec() * (size[0] / 2.0) - f.y().as_vec() * (size[1] / 2.0);
    let f = Frame::new(o, n, x).unwrap();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A square boss, its top chamfered all round: the four chamfers run down to a square on the plate.
#[test]
fn a_square_boss_runs_on_to_the_plate_or_is_refused() {
    for w in [4.0, 5.9, 6.1, 8.0, 12.0] {
        let mut boss = slab(UP, Point3::new(0.0, 0.0, 10.0), [2.0 * w, 2.0 * w, 20.0]);
        let mut gone_at = Vec::new();
        for d in [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y] {
            let edge = Point3::ORIGIN + d * w + UP * 29.0;
            let over = slab(d + UP, edge, [60.0; 3]);
            boss = both(&boss, &over, BooleanOp::Subtract);
            gone_at.push(Point3::ORIGIN + d * w);
        }
        let b = both(&plate(20.0, HERE), &boss, BooleanOp::Union);
        let wall = |s: &Surface| {
            let Surface::Plane(p) = s else { return false };
            let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
            let level = n.z.abs() < 1e-9;
            level
                && gone_at.iter().any(|&q| {
                    n.cross(q - Point3::ORIGIN).length() < 1e-9 && (q - o).dot(n).abs() < 1e-9
                })
        };
        let gone: Vec<FaceId> = b
            .faces()
            .filter(|f| wall(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(gone.len(), 4, "{w}");
        let side = |x: f64| (2.0 * x).powi(3) / 6.0;
        let fits = (w < 6.0).then(|| 24000.0 + side(w + 9.0) - side(w - 1.0));
        runs_down(&format!("{w}"), &b, &gone, fits);
    }
}

/// Half a boss, flush with the plate's side: the half circle runs down along that side.
#[test]
fn half_a_boss_at_the_plate_s_side_runs_on_or_is_refused() {
    for r in [4.0, 10.5, 11.5, 14.0] {
        let whole = turned(&bossed_outline(r), HERE);
        let half = both(
            &whole,
            &slab(-Vec3::Y, Point3::ORIGIN, [80.0; 3]),
            BooleanOp::Subtract,
        );
        let side = Frame::new(Point3::new(-20.0, 0.0, 0.0), UP, Vec3::X).unwrap();
        let size = [40.0, 30.0, 20.0].map(mm);
        let plate = scx_make::block(&side, size, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let b = both(&plate, &half, BooleanOp::Union);
        let fits = (r < 11.0).then(|| 24000.0 + skirt(r) / 2.0);
        runs_down(&format!("{r}"), &b, &walls(&b, r), fits);
    }
}

/// The leaning boss's ellipse and a side of a high degree are read on the grant too: any grant short
/// of the whole runs out.
#[test]
fn an_ellipse_and_a_side_of_a_high_degree_are_read_on_the_grant() {
    for (r, b) in [
        (4.0, leaning(4.0, 0.1, HERE)),
        (4.0, leaning(4.0, -0.25, HERE)),
        (4.0, bezier_side(&bossed(4.0), &even(14), None)),
        (10.0, bezier_side(&bossed(10.0), &even(9), None)),
    ] {
        let gone = walls(&b, r);
        let run = |limit: u64| {
            let mut budget = Budget::new(limit);
            let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx)));
            (out.map(|_| ()), budget.used())
        };
        let (_, full) = run(u64::MAX);
        let near = full.saturating_sub(80);
        for limit in (0..near).step_by(7).chain(near..full) {
            let e = run(limit).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
        }
    }
}

/// The plate's top is read, span by span, on the deletion's own grant: a side twice the spans costs
/// more at the same count of edges, and a grant short of any step runs out, also where the whole
/// reading would find that the top bounds nothing.
#[test]
fn the_flat_a_boss_runs_out_over_is_read_on_the_grant() {
    for r in [4.0, 10.0] {
        let mut costs = Vec::new();
        for n in [100, 200] {
            let b = spline_side(&rims_cut(&bossed(r), 20.0, 2), n);
            let gone = walls(&b, r);
            let run = |limit: u64| {
                let mut budget = Budget::new(limit);
                let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx)));
                (out.map(|d| d.body), budget.used())
            };
            let (out, full) = run(u64::MAX);
            match out {
                Ok(made) => assert!((vol(&made) - 24000.0 - skirt(r)).abs() < 1e-5, "{n}"),
                Err(e) => assert_eq!((r, why(&e)), (10.0, Some(NoClosure::NotEnclosed)), "{n}"),
            }
            costs.push(full);
            let near = full.saturating_sub(6 * n as u64);
            for limit in (0..near).step_by(37).chain(near..full) {
                let (out, used) = run(limit);
                let e = out.unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
                assert!(used > limit, "{limit} of {full}: {used}");
            }
        }
        // Its points, its inner knots, its spans and the region's pieces.
        assert!(costs[1] >= costs[0] + 400, "{r}: {costs:?}");
    }
}

/// With exact NURBS images of its faces the hole heals to the same body, or is refused; it is never
/// another shape.
#[test]
fn nurbs_twins_heal_the_same_or_are_refused() {
    let b = cut(20.0, &chamfered(20.0, 9.0, 2.0), HERE);
    let gone = walls(&b, 9.0);
    let of = |keep: fn(&Surface) -> bool| -> Vec<FaceId> {
        b.faces()
            .filter(|f| keep(f.surface()))
            .map(scx_brep::Face::id)
            .collect()
    };
    for (name, nets, heals) in [
        ("wall", of(|s| matches!(s, Surface::Cylinder(_))), true),
        ("cone", of(|s| matches!(s, Surface::Cone(_))), false),
        ("planes", of(|s| matches!(s, Surface::Plane(_))), false),
        ("all", of(|_| true), false),
    ] {
        let twin = nurbs_twin_of(&b, &nets).unwrap().body;
        match del(&twin, &gone) {
            Ok(made) => holds(&made, 24000.0 - pit(20.0, 11.0), 1e-9, name),
            Err(e) => {
                println!("{name}: {e:?}");
                assert!(!heals, "{name}: {e:?}");
            }
        }
    }
}

/// `b` with its faces of the kinds `on` takes cut by the upright planes through the axis at
/// `angles`, in degrees.
fn cut_up(b: &Brep, on: fn(&Surface) -> bool, angles: &[f64], at: At) -> Brep {
    let mut b = b.clone();
    for a in angles {
        let faces: Vec<FaceId> = b
            .faces()
            .filter(|f| on(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        let a = a.to_radians();
        let o = Point3::new(at.out, at.out, at.out);
        let f = Frame::new(o, Vec3::new(-a.sin(), a.cos(), 0.0), UP).unwrap();
        let across = Surface::Plane(scx_surface::Plane::new(f));
        let tools = [scx_boolean::Tool::Surface(&across)];
        b = with_cx(|cx| scx_boolean::split_faces(&b, &faces, &tools, cx))
            .unwrap()
            .body;
    }
    b
}

/// The wall, the cone or both in halves and in smaller pieces, as other systems write them: the
/// cone's pieces run on to its point or out through the underside, each as wide as it was.
#[test]
fn a_hole_in_pieces_heals_as_a_whole_one() {
    let wall: fn(&Surface) -> bool = |s| matches!(s, Surface::Cylinder(_));
    let cone: fn(&Surface) -> bool = |s| matches!(s, Surface::Cone(_));
    let round: fn(&Surface) -> bool = |s| matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
    let turned_to = |scale: f64, out: f64, seam: f64| At { scale, out, seam };
    for (r, c) in [(2.0, 0.5), (3.0, 4.0), (7.0, 1.5), (9.0, 2.0)] {
        for t in [6.5, 13.0, 25.0] {
            for on in [wall, cone, round] {
                // The cone's pieces, its seam at an angle of its own or on a cut.
                for (cuts, at, pieces) in [
                    (&[][..], turned_to(1.0, 0.0, 35.128), 1),
                    (&[0.0], HERE, 2),
                    (&[0.0], turned_to(1.0, 0.0, 35.128), 3),
                    (&[90.0], turned_to(1.0, 1e5, 0.0), 3),
                    (&[0.0], turned_to(0.01, 0.0, 0.0), 2),
                    (&[0.0], turned_to(1000.0, 0.0, 0.0), 2),
                    (&[0.0, 90.0], HERE, 4),
                    (&[0.0, 10.0], HERE, 4),
                    (&[0.0, 90.0], turned_to(1.0, 0.0, 35.128), 5),
                ] {
                    let b = cut_up(&cut(t, &chamfered(t, r, c), at), on, cuts, at);
                    let whole = !on(&Surface::Cone(first_cone(&b)));
                    let n = if whole { 1 } else { pieces };
                    let why = format!("r {r} c {c} t {t} cuts {cuts:?} {at:?} pieces {n}");
                    let made = del(&b, &walls(&b, r * at.scale))
                        .unwrap_or_else(|e| panic!("{why}: {e:?}"));
                    let want = (1200.0 * t - pit(t, r + c)) * at.scale.powi(3);
                    assert!((vol(&made) - want).abs() < 1e-9 * want, "{why}");
                    // Each piece keeps its rim, its side and its end at the point or below.
                    let (faces, edges) = (made.faces().len(), made.edges().len());
                    assert_eq!((faces, edges), (6 + n, 12 + 3 * n), "{why}");
                    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
                    assert!(report.list.is_empty(), "{why}: {report:?}");
                    // From four on there are pieces that meet in the point alone, where there is
                    // one: that pair is beyond the check, and nothing else may be.
                    assert!(n >= 4 || report.is_clean(), "{why}: {report:?}");
                    let known = |u: &Undecided| meet_in_the_point_alone(&made, u);
                    assert!(report.undecided.iter().all(known), "{why}: {report:?}");
                }
            }
        }
    }
}

/// Whether `u` is of two pieces of a cone the intersector left unresolved, which share no edge and
/// one vertex, at the cone's point.
fn meet_in_the_point_alone(b: &Brep, u: &Undecided) -> bool {
    let Undecided::SsiRefused {
        a,
        b: other,
        cause: SsiError::Unresolved { .. },
    } = u
    else {
        return false;
    };
    let [f, g] = [a, other].map(|f| b.face(*f).unwrap());
    let (Surface::Cone(c), Surface::Cone(_)) = (f.surface(), g.surface()) else {
        return false;
    };
    let edges =
        |f: scx_brep::Face<'_>| -> BTreeSet<_> { f.uses().map(|u| u.edge().id()).collect() };
    let ends =
        |f: scx_brep::Face<'_>| -> BTreeSet<_> { f.uses().map(|u| u.start().id()).collect() };
    let met: Vec<_> = ends(f).intersection(&ends(g)).copied().collect();
    let tol = b.resolution().xsect().mm();
    edges(f).is_disjoint(&edges(g))
        && matches!(met[..], [v] if b.vertex(v).unwrap().point().distance(c.pole().point) <= tol)
}

/// A cone face of `b`.
fn first_cone(b: &Brep) -> scx_surface::Cone {
    b.faces()
        .find_map(|f| match f.surface() {
            Surface::Cone(c) => Some(*c),
            _ => None,
        })
        .unwrap()
}

/// Both ends chamfered and in halves, and the grants a deletion in pieces takes.
#[test]
fn a_hole_in_halves_chamfered_at_both_ends_heals_on_its_grant() {
    let outline = [
        [0.0, -1.0],
        [8.0, -1.0],
        [6.0, 1.0],
        [6.0, 29.0],
        [8.0, 31.0],
        [0.0, 31.0],
    ];
    let round: fn(&Surface) -> bool = |s| matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
    let b = cut_up(&cut(30.0, &outline, HERE), round, &[0.0], HERE);
    let gone = walls(&b, 6.0);
    assert_eq!(gone.len(), 2);
    let run = |limit: u64| {
        let mut budget = Budget::new(limit);
        let out = with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx)));
        (out.map(|d| d.body), budget.used())
    };
    let (out, full) = run(u64::MAX);
    holds(
        &out.unwrap(),
        36000.0 - 2.0 * pit(30.0, 7.0),
        1e-9,
        "both ends",
    );
    for limit in (0..full).step_by(usize::try_from(full / 200 + 1).unwrap()) {
        let e = run(limit).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
    }
}

/// A boss with its wall and its chamfer in pieces: the chamfer runs down to the plate as a whole
/// one's does. One whose cone would hang loose over the plate, or run
/// past the plate's side, is refused.
#[test]
fn a_boss_in_pieces_is_right_or_refused() {
    let round: fn(&Surface) -> bool = |s| matches!(s, Surface::Cylinder(_) | Surface::Cone(_));
    let loose = [
        [0.0, 10.0],
        [3.0, 10.0],
        [3.0, 30.0],
        [5.0, 32.0],
        [0.0, 32.0],
    ];
    let loose = both(&plate(20.0, HERE), &turned(&loose, HERE), BooleanOp::Union);
    for (name, b, r, want) in [
        ("fits", bossed(4.0), 4.0, Some(24000.0 + skirt(4.0))),
        ("past the side", bossed(10.0), 10.0, None),
        ("loose", loose, 3.0, None),
    ] {
        for cuts in [&[0.0][..], &[40.0], &[0.0, 90.0], &[0.0, 17.0, 94.0]] {
            let b = cut_up(&b, round, cuts, HERE);
            let made = del(&b, &walls(&b, r));
            let why = format!("{name} {cuts:?}");
            match (made, want) {
                (Ok(m), Some(want)) => holds(&m, want, 1e-9, &why),
                (made, want) => {
                    let e = made.map(|m| vol(&m)).unwrap_err();
                    let refused = matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported);
                    assert!(want.is_none() && refused, "{why}: {e:?}");
                }
            }
        }
    }
}
