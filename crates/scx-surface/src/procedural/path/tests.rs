// Written for solidcorex. Apache-2.0.
//! The path sweep against closed forms: the cylinder, the torus, the tube about any path
//! (`MK7a`'s stations, checked against their own closed forms in `scx-make`), the twist and
//! the end scale; the net within its bound; the edits; the refusals.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::rational::scale_by_pow2;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use super::{Carry, PathMotion};
use crate::frames::{Path, Piece, Rotation, Stop, frames};
use crate::procedural::{Definition, Motion, NetProof, Procedural, ProceduralError, Sweep};
use crate::{Surface, SurfaceError, approximate::Ended, one_sweep};

const RADIUS: f64 = 0.75;

/// The tests' resolution: an aim of `1e-2` keeps the debug build's fits short (a torus at
/// `1e-3` is about 0.2 s in release, 77 "`FT7c` as built").
/// The definition's truths are checked to rounding whatever the aim, the net within its
/// certified bound.
fn res() -> Resolution {
    Resolution::new(Length::from_mm(2e-2)).unwrap()
}
const ABOVE: [Approach; 2] = [Approach::Above; 2];

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

/// The arc about `c` from `a` to `b`, a right-handed turn of less than a half turn.
fn arc(c: Point3, a: Point3, b: Point3) -> Piece {
    let (x, y) = (a - c, b - c);
    let axis = x.cross(y).normalized().unwrap();
    let angle = scx_num::fmath::atan2(x.cross(y).length(), x.dot(y));
    Piece::Arc {
        centre: c,
        axis,
        start: a,
        angle,
    }
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, res()).unwrap()
}

/// The circle of `RADIUS` about the path's start, square to its tangent.
fn ring(path: &Path) -> Curve {
    let s = frames(path, &[Stop::At(0.0)]).unwrap()[0];
    let t = s.tangent.as_vec();
    let hint = if t.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(s.at, t, hint).unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap())
}

fn sweep_of(path: Path, profile: &Curve, twist: f64, scale: f64) -> Procedural {
    let m = PathMotion::new(path, twist, scale, res()).unwrap();
    let s = Sweep::new(profile, Extent1d::new(0.0, TAU).unwrap(), m).unwrap();
    Procedural::new(s).unwrap()
}

fn tube(pieces: &[Piece]) -> Procedural {
    let pa = path(pieces);
    let c = ring(&pa);
    sweep_of(pa, &c, 0.0, 1.0)
}

fn motion(s: &Procedural) -> &PathMotion {
    let Definition::Sweep(sw) = s.definition() else {
        unreachable!()
    };
    let Motion::Path(m) = sw.motion() else {
        unreachable!()
    };
    m
}

/// `n x m` parameters strictly inside the domain, off the joints.
fn grid(s: &Procedural, n: u32, m: u32) -> Vec<Point2> {
    let e = s.net().domain();
    let (lo, hi) = (e.min(), e.max());
    let mut out = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let fu = (f64::from(i) + 0.37) / f64::from(n);
            let fv = (f64::from(j) + 0.41) / f64::from(m);
            out.push(Point2::new(
                lo.x + (hi.x - lo.x) * fu,
                lo.y + (hi.y - lo.y) * fv,
            ));
        }
    }
    out
}

fn profile_at(s: &Procedural, v: f64) -> Point3 {
    // the profile is the surface at u = 0 (the start), where the frame is the identity
    s.point(Point2::new(s.net().domain().min().x, v))
}

/// The scale of the coordinates, for roundings.
fn size(s: &Procedural) -> f64 {
    let e = s.net().domain();
    let corner = s.point(e.min()).to_vec().length();
    corner.max(1.0) + motion(s).path().length()
}

/// Every net point at the samples within the bound of the definition, and the largest gap.
fn net_within(s: &Procedural, n: u32, m: u32) -> f64 {
    let round = 64.0 * f64::EPSILON * size(s);
    let mut seen = 0.0_f64;
    for uv in grid(s, n, m) {
        let q = Point3::from_array(s.net().point(uv.to_array(), ABOVE).unwrap());
        let gap = (q - s.point(uv)).length();
        assert!(gap <= s.bound() + round, "{uv:?} {gap} {}", s.bound());
        seen = seen.max(gap);
    }
    seen
}

#[test]
fn a_circle_along_a_line_is_the_exact_cylinder() {
    let (a, b) = (p(1.0, 2.0, 3.0), p(4.0, 6.0, 15.0));
    let s = tube(&[line(a, b)]);
    let d = (b - a).normalized().unwrap().as_vec();
    let len = a.distance(b);
    let tol = 1e-12 * size(&s);
    for uv in grid(&s, 23, 31) {
        let q = s.point(uv);
        let w = q - a;
        let along = w.dot(d);
        assert!((along - uv.x).abs() <= tol, "{along} {}", uv.x);
        assert!((0.0..=len).contains(&along));
        assert!(((w - d * along).length() - RADIUS).abs() <= tol);
        // a translation: the profile point moved along the line by the arc length
        let c = profile_at(&s, uv.y);
        assert!((q - (c + d * uv.x)).length() <= tol);
    }
    assert!(matches!(s.proof(), NetProof::Certified { .. }));
    let seen = net_within(&s, 40, 40);
    assert!(s.bound() <= res().net_goal().mm());
    assert!(seen <= s.bound());
}

#[test]
fn a_circle_along_an_arc_is_the_exact_torus() {
    let big = 10.0;
    let s = tube(&[arc(p(0.0, 0.0, 0.0), p(big, 0.0, 0.0), p(0.0, big, 0.0))]);
    let tol = 1e-12 * size(&s);
    let m = motion(&s);
    assert!((m.path().length() - big * FRAC_PI_2).abs() <= 1e-12 * big);
    for uv in grid(&s, 29, 31) {
        let q = s.point(uv);
        let rho = hypot(q.x, q.y);
        let minor = hypot(rho - big, q.z);
        assert!((minor - RADIUS).abs() <= tol, "{minor}");
        // a rotation about the axis by the angle run
        let c = profile_at(&s, uv.y);
        let r = Rotation::about(UnitVec3::Z, uv.x / big);
        let want = r.apply(c.to_vec()).to_point();
        assert!((q - want).length() <= tol, "{uv:?}");
    }
    assert!(matches!(s.proof(), NetProof::Certified { .. }));
    net_within(&s, 40, 40);
}

/// The battery wire of the pin's pipe test: straights and 2 mm rounds.
fn wire() -> Vec<Piece> {
    vec![
        line(p(128.855, 22.2, 63.309), p(135.1, 22.2, 63.309)),
        arc(
            p(135.1, 22.2, 61.309),
            p(135.1, 22.2, 63.309),
            p(137.1, 22.2, 61.309),
        ),
        line(p(137.1, 22.2, 61.309), p(137.1, 22.2, 59.1)),
        arc(
            p(137.1, 20.2, 59.1),
            p(137.1, 22.2, 59.1),
            p(137.1, 20.2, 57.1),
        ),
        line(p(137.1, 20.2, 57.1), p(137.1, -35.9, 57.1)),
        arc(
            p(137.1, -35.9, 55.1),
            p(137.1, -35.9, 57.1),
            p(137.1, -37.9, 55.1),
        ),
        line(p(137.1, -37.9, 55.1), p(137.1, -37.9, 52.55)),
    ]
}

/// A helix of radius 3 and rise 0.4 per radian, half a turn, after a line along its
/// start tangent.
fn coil() -> Vec<Piece> {
    let (a, b) = (3.0, 0.4);
    let start = p(a, 0.0, 0.0);
    let t = Vec3::new(0.0, a, b) / hypot(a, b);
    vec![
        line(start - t * 5.0, start),
        Piece::Helix {
            centre: p(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start,
            angle: PI,
            rise: b,
        },
    ]
}

/// The definition is `MK7a`'s station carrying the profile: `at + R k Rot(t0, twist f)
/// (C(v) - P0)`, and for a ring, a tube of its radius square to the tangent.
fn follows_the_stations(pieces: &[Piece], twist: f64, scale: f64) {
    let pa = path(pieces);
    let c = ring(&pa);
    let s = sweep_of(pa.clone(), &c, twist, scale);
    let len = pa.length();
    let s0 = frames(&pa, &[Stop::At(0.0)]).unwrap()[0];
    let tol = 1e-11 * size(&s);
    for uv in grid(&s, 61, 13) {
        let f = uv.x / len;
        let st = frames(&pa, &[Stop::At(f)]).unwrap()[0];
        let k = 1.0 + (scale - 1.0) * f;
        let w = profile_at(&s, uv.y) - s0.at;
        let w = Rotation::about(s0.tangent, twist * f).apply(w);
        // scaled square to the start's tangent, its part along it kept (PF5849)
        let t0 = s0.tangent.as_vec();
        let w = t0 * t0.dot(w) + (w - t0 * t0.dot(w)) * k;
        let want = st.at + st.turn.apply(w);
        let q = s.point(uv);
        assert!((q - want).length() <= tol, "{uv:?} {}", (q - want).length());
        let r = q - st.at;
        assert!((r.length() - k * RADIUS).abs() <= tol);
        assert!(r.dot(st.tangent.as_vec()).abs() <= tol);
    }
    assert!(
        matches!(s.proof(), NetProof::Certified { .. }),
        "{:?}",
        s.proof()
    );
    net_within(&s, 50, 20);
}

#[test]
fn a_circle_sweeps_along_a_wire_of_straights_and_rounds() {
    follows_the_stations(&wire(), 0.0, 1.0);
}

#[test]
fn a_circle_along_a_line_then_a_helix_is_the_tube() {
    follows_the_stations(&coil(), 0.0, 1.0);
}

#[test]
fn the_twist_and_end_scale_are_the_laws() {
    follows_the_stations(&[line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 20.0))], 1.3, 1.0);
    follows_the_stations(&[line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 20.0))], 0.0, 2.5);
    follows_the_stations(&wire()[..3], -0.7, 0.6);
    // a twisted line is the helicoid's ruling turn: the point at v = 0 turns by the twist
    let (a, b) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, 20.0));
    let pa = path(&[line(a, b)]);
    let c = ring(&pa);
    let s = sweep_of(pa, &c, FRAC_PI_2, 1.0);
    let (q0, q1) = (
        s.point(Point2::new(0.0, 0.0)),
        s.point(Point2::new(20.0, 0.0)),
    );
    let (w0, w1) = (q0 - a, q1 - b);
    assert!(w0.dot(w1).abs() <= 1e-12, "a quarter turn");
    assert!((w0.cross(w1).normalized().unwrap().as_vec() - Vec3::Z).length() <= 1e-12);
}

/// PF5849: the end scale sizes a profile tilted from the start's tangent square to that
/// tangent only, keeping each point's part along it (the stations' law and the pin's
/// `controlled_stations`): a circle of radius 1 tilted 20 degrees off square to a line of
/// 10 up z, scaled to a half by the end, has its point `w` (from the path's start) at `(k
/// w_x, k w_y, u + w_z)`, `k = 1 - u / 20`. Its highest point, `sin 20` above the start,
/// ends `sin 20` above the path's end (scaling the whole offset put it at half that).
#[test]
fn the_end_scale_keeps_a_tilted_profile_s_lean() {
    let (a, b) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, 10.0));
    let pa = path(&[line(a, b)]);
    let g = 20f64.to_radians();
    let f = Frame::new(
        a,
        Vec3::new(0.0, -scx_num::fmath::sin(g), scx_num::fmath::cos(g)),
        Vec3::X,
    )
    .unwrap();
    let c = Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let s = sweep_of(pa, &c, 0.0, 0.5);
    let tol = 1e-11 * size(&s);
    for uv in grid(&s, 21, 13) {
        let k = 1.0 - 0.5 * uv.x / 10.0;
        let w = profile_at(&s, uv.y) - a;
        let want = p(k * w.x, k * w.y, uv.x + w.z);
        let q = s.point(uv);
        assert!((q - want).length() <= tol, "{uv:?} {}", (q - want).length());
    }
    // the circle's highest point, sampled every half degree round the end
    let top = (0..720)
        .map(|j| s.point(Point2::new(10.0, f64::from(j) * TAU / 720.0)).z)
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (top - (10.0 + scx_num::fmath::sin(g))).abs() <= 1e-4,
        "{top}"
    );
    assert!(
        matches!(s.proof(), NetProof::Certified { .. }),
        "{:?}",
        s.proof()
    );
    net_within(&s, 50, 20);
}

/// SD141: a line swept up a line and round a quarter bend, scaled. Its `u` lines turn at
/// another rate past the joint, so the net is cut there, continuous across it (the knot
/// `p` times), and each side fitted on its own: the line's side, where the surface is affine
/// in `u`, is one span, and the generator, a line, is of degree 1 across (the surface is
/// affine in `v`). Each within the bound of the definition, which holds at the joint from
/// either side.
#[test]
fn a_net_is_cut_at_a_joint_and_a_line_is_one_span_of_degree_one() {
    let pieces = [
        line(p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)),
        arc(p(5.0, 10.0, 0.0), p(0.0, 10.0, 0.0), p(5.0, 15.0, 0.0)),
    ];
    let pa = path(&pieces);
    let m = PathMotion::new(pa, 0.0, 1.5, res()).unwrap();
    let g = Curve::Line(Line::new(p(-1.0, 0.0, -1.0), Vec3::new(2.0, 0.0, 2.0)).unwrap());
    let s = Procedural::new(Sweep::new(&g, Extent1d::new(0.0, 1.0).unwrap(), m).unwrap()).unwrap();
    assert!(
        matches!(s.proof(), NetProof::Certified { .. }),
        "{:?}",
        s.proof()
    );
    let net = s.net();
    let ku = net.knots(ParamAxis::U);
    let at = |t: f64| ku.iter().filter(|&&k| k == t).count();
    assert_eq!(at(10.0), net.degree(ParamAxis::U), "{ku:?}");
    assert!(!ku.iter().any(|&k| 0.0 < k && k < 10.0), "{ku:?}");
    assert_eq!(net.degree(ParamAxis::V), 1);
    assert_eq!(net.knots(ParamAxis::V), &[0.0, 0.0, 1.0, 1.0]);
    net_within(&s, 23, 5);
    for v in [0.0, 0.3, 1.0] {
        for side in [Approach::Below, Approach::Above] {
            let q = Point3::from_array(net.point([10.0, v], [side, Approach::Above]).unwrap());
            let gap = (q - s.point(Point2::new(10.0, v))).length();
            assert!(
                gap <= s.bound() + 64.0 * f64::EPSILON * size(&s),
                "{v} {side:?} {gap}"
            );
        }
    }
}

#[test]
fn the_surface_is_continuous_across_joints_and_its_jet_is_right_sided() {
    let s = tube(&wire());
    let m = motion(&s);
    let tol = 1e-12 * size(&s);
    for u in m.joints() {
        for j in 0..7 {
            let v = 0.3 + f64::from(j);
            let below = s.jet::<1>(Point2::new(u, v), [Approach::Below, Approach::Above]);
            let above = s.jet::<1>(Point2::new(u, v), ABOVE);
            let (pb, pa) = (below.get(0, 0).unwrap(), above.get(0, 0).unwrap());
            assert!((pb - pa).length() <= tol, "{u}");
            // G1 joints: the u lines' tangents are parallel (their lengths differ off the
            // path, by the curvature that starts or stops) and the v lines' are equal, so the
            // tangent plane is continuous
            let (db, da) = (below.get(1, 0).unwrap(), above.get(1, 0).unwrap());
            assert!(
                db.cross(da).length() <= 1e-9 * db.length() * da.length(),
                "{u}"
            );
            assert!(db.dot(da) > 0.0, "{u}");
            let (vb, va) = (below.get(0, 1).unwrap(), above.get(0, 1).unwrap());
            assert!((vb - va).length() <= tol, "{u} {vb:?} {va:?}");
        }
        // the right side's second partial is the next piece's, not the last one's
        let h = 1e-4;
        let v = 0.9;
        let right = s.jet::<2>(Point2::new(u, v), ABOVE).get(2, 0).unwrap();
        let next = |x: f64| s.point(Point2::new(x, v)).to_vec();
        let fd = (next(u + 2.0 * h) - next(u + h) * 2.0 + next(u)) / (h * h);
        assert!(
            (right - fd).length() <= 1e-3 * (1.0 + right.length()),
            "{u}"
        );
    }
}

#[test]
fn the_jet_is_the_derivative_of_the_point() {
    for (pieces, twist, scale) in [(coil(), 0.4, 1.5), (wire(), 0.0, 1.0)] {
        let pa = path(&pieces);
        let c = ring(&pa);
        let s = sweep_of(pa, &c, twist, scale);
        let h = 1e-5;
        for uv in grid(&s, 7, 5) {
            if let Definition::Sweep(Sweep {
                profile,
                motion: Motion::Path(m),
            }) = &s.def
            {
                let at = crate::procedural::PathAt {
                    m,
                    profile,
                    near: uv.y,
                    side: Approach::Above,
                };
                crate::procedural::series::assert_sized_like_default(&at, uv);
            }
            let j = s.jet::<2>(uv, ABOVE);
            let at = |du: f64, dv: f64| s.point(Point2::new(uv.x + du, uv.y + dv)).to_vec();
            let su = (at(h, 0.0) - at(-h, 0.0)) / (2.0 * h);
            let sv = (at(0.0, h) - at(0.0, -h)) / (2.0 * h);
            let suv = (at(h, h) - at(h, -h) - at(-h, h) + at(-h, -h)) / (4.0 * h * h);
            let near = |a: Vec3, b: Vec3, tol: f64| (a - b).length() <= tol * (1.0 + a.length());
            assert!(near(j.get(1, 0).unwrap(), su, 1e-6), "{uv:?}");
            assert!(near(j.get(0, 1).unwrap(), sv, 1e-6), "{uv:?}");
            assert!(near(j.get(1, 1).unwrap(), suv, 1e-4), "{uv:?}");
            assert!((j.get(0, 0).unwrap() - s.point(uv).to_vec()).length() <= 1e-12 * size(&s));
        }
    }
}

/// Sweeps of one cubic in five spans: along a coil and a wire, twisted, scaled, run back, mirrored
/// and placed.
fn cubic_walls() -> Vec<Procedural> {
    let points = [
        [0.6, 0.1, 0.0],
        [0.9, 0.4, 0.2],
        [0.2, 0.9, 0.1],
        [-0.7, 0.6, -0.1],
        [-0.9, -0.5, 0.0],
        [0.1, -1.1, 0.3],
        [0.7, -0.6, 0.1],
        [1.0, 0.2, 0.0],
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.5, 3.0, 4.2, TAU, TAU, TAU, TAU];
    let kv = KnotVector::new(3, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(kv, points.to_vec(), None).unwrap(),
    ));
    let to = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 2.0),
        p(1.0, -3.0, 7.0),
    );
    let mut out = Vec::new();
    // and a chain of cubics with a corner, each knot held three times
    let mut chained = points.to_vec();
    chained.extend([[1.2, 0.5, 0.0], [0.9, 0.9, 0.1]]);
    let knots = [0.0, 1.0, 2.5, TAU].map(|k| [k; 3]).concat();
    let knots = [&[0.0][..], &knots, &[TAU]].concat();
    let chain = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(KnotVector::new(3, knots).unwrap(), chained, None).unwrap(),
    ));
    let post = || vec![line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 9.0))];
    for (pieces, c, twist, scale) in [
        (coil(), &c, 0.4, 1.5),
        (wire(), &c, 0.0, 1.0),
        (wire(), &c, -1.1, 0.7),
        (wire(), &chain, 0.8, 1.0),
        (post(), &chain, 1.05, 1.0),
        (post(), &c, -0.6, 1.0),
    ] {
        let s = sweep_of(path(&pieces), c, twist, scale);
        out.push(s.reversed(ParamAxis::U).0);
        out.push(s.reversed(ParamAxis::V).0);
        out.push(s.transformed(&to).unwrap().0);
        out.push(s);
    }
    out
}

/// A cubic's sweep read to the first order in a dual is bit for bit what the series give, at a joint
/// and at a knot from either side too.
#[test]
fn a_first_order_jet_is_the_series_bit_for_bit() {
    for s in cubic_walls() {
        let Definition::Sweep(Sweep {
            profile,
            motion: Motion::Path(m),
        }) = &s.def
        else {
            unreachable!()
        };
        assert!(profile.is_plain());
        let mut all = grid(&s, 9, 11);
        let mid = all.get(50).copied().unwrap();
        all.extend(m.joints().into_iter().map(|u| Point2::new(u, mid.y)));
        all.extend([1.0, 2.5, 3.0, 4.2].map(|v| Point2::new(mid.x, v)));
        for uv in all {
            for side in [Approach::Below, Approach::Above] {
                let near = if side == Approach::Below {
                    uv.y.next_down()
                } else {
                    uv.y
                };
                let at = crate::procedural::PathAt {
                    m,
                    profile,
                    near,
                    side,
                };
                let bits = |v: Vec3| [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()];
                let (a, b) = (
                    s.jet::<1>(uv, [side; 2]),
                    crate::procedural::series::jet::<1>(&at, uv),
                );
                for (i, j) in [(0, 0), (1, 0), (0, 1)] {
                    let (a, b) = (a.get(i, j).unwrap(), b.get(i, j).unwrap());
                    assert_eq!(bits(a), bits(b), "{uv:?} {side:?} {i}{j}: {a:?} {b:?}");
                }
                let (a, b) = (s.jet::<0>(uv, [side; 2]), a.get(0, 0).unwrap());
                assert_eq!(bits(a.get(0, 0).unwrap()), bits(b), "{uv:?} {side:?}");
            }
        }
    }
}

/// The partials along two vectors over a box hold the jet's at every place in it, and are no wider
/// than their change over it by much; a box over a joint or a knot has none.
#[test]
fn slopes_over_a_box_hold_the_jets() {
    let along = [Vec3::new(0.3, -0.8, 0.5), Vec3::new(-0.6, 0.1, 0.9)];
    let mut read = 0;
    for s in cubic_walls() {
        let Definition::Sweep(sweep) = &s.def else {
            unreachable!()
        };
        let round = 1e-12 * size(&s);
        for at in grid(&s, 9, 7) {
            for half in [1e-3, 0.05] {
                let [u, v] = [at.x, at.y].map(|x| Ivl::new(x - half, x + half));
                let mid = 0.5 * (u.lo + u.hi);
                let Some(got) = sweep.slopes_over([u, v], mid, along.map(|w| w.map(Ivl::from)))
                else {
                    continue;
                };
                read += 1;
                let mut seen = [Ivl::new(f64::INFINITY, f64::NEG_INFINITY); 4];
                for i in 0..=8 {
                    for j in 0..=8 {
                        let by = |x: Ivl, k: i32| x.lo + (x.hi - x.lo) * f64::from(k) / 8.0;
                        let jet = s.jet::<1>(Point2::new(by(u, i), by(v, j)), ABOVE);
                        let (su, sv) = (jet.get(1, 0).unwrap(), jet.get(0, 1).unwrap());
                        let [d, e] = along;
                        let real = [su.dot(d), sv.dot(d), su.dot(e), sv.dot(e)];
                        for ((x, held), seen) in real.into_iter().zip(got).zip(&mut seen) {
                            assert!(
                                held.lo - round <= x && x <= held.hi + round,
                                "{at:?} {half}: {x} {held:?}"
                            );
                            *seen = Ivl {
                                lo: seen.lo.min(x),
                                hi: seen.hi.max(x),
                            };
                        }
                    }
                }
                for (held, seen) in got.into_iter().zip(seen) {
                    let (held, seen) = (held.hi - held.lo, seen.hi - seen.lo);
                    assert!(
                        held <= seen + 40.0 * half * half + round + 9.0 * half,
                        "{at:?} {half}: {held} {seen}"
                    );
                }
            }
        }
        let over = |u: Ivl, v: Ivl| {
            let mid = 0.5 * (u.lo + u.hi);
            sweep.slopes_over([u, v], mid, along.map(|w| w.map(Ivl::from)))
        };
        let e = s.net().domain();
        let inside = Ivl::new(e.min().x + 0.01, e.min().x + 0.02);
        let k = if e.min().y < -1.0 { -1.0 } else { 1.0 };
        assert!(over(inside, Ivl::new(k - 0.1, k + 0.1)).is_none());
        for u in motion(&s).joints() {
            if e.min().x < u && u < e.max().x {
                assert!(over(Ivl::new(u - 0.1, u + 0.1), Ivl::new(k + 0.1, k + 0.2)).is_none());
            }
        }
    }
    assert!(read > 1000, "{read}");
}

#[test]
fn boxes_hold_the_definition() {
    let s = tube(&wire());
    let e = s.net().domain();
    let (lo, hi) = (e.min(), e.max());
    // boxes across joints and across the whole path
    for (u0, u1) in [(0.0, 9.0), (5.0, 12.0), (lo.x, hi.x), (60.0, 61.0)] {
        let (v0, v1) = (0.2, 1.4);
        let (bu, bv) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
        let near = Point2::new(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let b = s.eval(bu, bv, near);
        for i in 0..=20 {
            for j in 0..=6 {
                let u = u0 + (u1 - u0) * f64::from(i) / 20.0;
                let v = v0 + (v1 - v0) * f64::from(j) / 6.0;
                let q = s.point(Point2::new(u, v));
                let holds = |i: Ivl, x: f64| i.lo <= x && x <= i.hi;
                assert!(holds(b.x, q.x) && holds(b.y, q.y) && holds(b.z, q.z));
            }
        }
    }
}

#[test]
fn reversal_and_transform_map_every_point() {
    let pa = path(&coil());
    let c = ring(&pa);
    let s = sweep_of(pa, &c, 0.5, 1.2);
    let (r, _) = s.reversed(ParamAxis::U);
    let (rv, _) = s.reversed(ParamAxis::V);
    let a = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -2.0),
        p(1.0, -3.0, 7.0),
    );
    let (t, _) = s.transformed(&a).unwrap();
    let shear = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.5, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::ORIGIN,
    );
    let (sh, _) = s.transformed(&shear).unwrap();
    let tol = 1e-12 * size(&s);
    for uv in grid(&s, 17, 9) {
        let q = s.point(uv);
        assert!((r.point(Point2::new(-uv.x, uv.y)) - q).length() <= tol);
        assert!((rv.point(Point2::new(uv.x, -uv.y)) - q).length() <= tol);
        assert!((t.point(uv) - a.apply(q)).length() <= 4.0 * tol);
        assert!((sh.point(uv) - shear.apply(q)).length() <= 4.0 * tol);
    }
    assert_eq!(r.bound(), s.bound());
    assert!(t.bound() >= 2.0 * s.bound());
    assert_eq!(t.proof(), NetProof::Certified { bound: t.bound() });
    for e in [&r, &rv, &t, &sh] {
        net_within(e, 30, 10);
    }
    // the reversal's domain is negated, and reversing twice is the original
    assert_eq!(r.domain().u, s.reversed(ParamAxis::U).0.domain().u);
    let (back, _) = r.reversed(ParamAxis::U);
    assert_eq!(back.definition(), s.definition());
}

#[test]
fn inversion_finds_points_on_the_surface() {
    let s = tube(&wire());
    for uv in grid(&s, 5, 3) {
        let q = s.point(uv);
        let mut budget = scx_num::budget::Budget::unlimited();
        let inv = s
            .invert(q, None, None, &mut budget, &scx_num::budget::Stop::new())
            .unwrap();
        let foot = inv.foot();
        assert!((s.point(foot.at) - q).length() <= 1e-9, "{uv:?}");
    }
}

#[test]
fn a_path_sweep_has_no_exact_nurbs() {
    let s = tube(&wire()[..2]);
    let e = s.net().domain();
    assert!(matches!(
        s.to_nurbs(&e),
        Err(SurfaceError::Procedural(ProceduralError::Inexact { .. }))
    ));
}

#[test]
fn an_aim_under_the_rounding_is_unproven_with_its_bound() {
    let pa = path(&wire()[..2]);
    let c = ring(&pa);
    let fine = Resolution::new(Length::from_mm(1e-300)).unwrap();
    let m = PathMotion::new(pa, 0.0, 1.0, fine).unwrap();
    let s = Procedural::new(Sweep::new(&c, Extent1d::new(0.0, TAU).unwrap(), m).unwrap()).unwrap();
    let NetProof::Unproven { bound, ended } = s.proof() else {
        panic!("{:?}", s.proof());
    };
    assert!(matches!(ended, Ended::Floor | Ended::Cap | Ended::NoRoom));
    assert_eq!(bound, s.bound());
    assert!(bound > 1e-300);
    net_within(&s, 30, 10);
}

#[test]
fn refusals_are_typed() {
    let pa = path(&wire()[..3]);
    let res = res();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = PathMotion::new(pa.clone(), 0.0, bad, res).unwrap_err();
        assert!(matches!(e, ProceduralError::EndScale { .. }), "{bad} {e:?}");
        assert_eq!(e.name(), "procedural_end_scale");
    }
    assert_eq!(
        PathMotion::new(pa.clone(), f64::NAN, 1.0, res).unwrap_err(),
        ProceduralError::NotFinite
    );
    let corner = path(&[
        line(p(0.0, 0.0, 0.0), p(5.0, 0.0, 0.0)),
        line(p(5.0, 0.0, 0.0), p(5.0, 5.0, 0.0)),
    ]);
    let e = PathMotion::new(corner, 0.0, 1.0, res).unwrap_err();
    assert_eq!(e, ProceduralError::Corner { fraction: 0.5 });
    assert_eq!(e.name(), "procedural_path_corner");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
}

/// The tangent's reach along a direction in closed form: a quarter arc of radius 30 about z
/// from `(30, 0, 0)` has `t = (-sin a, cos a, 0)`, so `t . x` runs from 0 down to -1 at its
/// end and `t . y` from 1 down to 0; a helix's rise adds its constant share along the axis.
#[test]
fn the_tangent_along_a_direction_is_read_at_its_ends_and_turning_points() {
    let quarter = path(&[arc(p(0.0, 0.0, 0.0), p(30.0, 0.0, 0.0), p(0.0, 30.0, 0.0))]);
    let m = PathMotion::new(quarter.clone(), 0.0, 1.0, res()).unwrap();
    let l = quarter.length();
    let [(lo, a_lo), (hi, a_hi)] = m.tangent_along(Vec3::X);
    assert!(
        (lo + 1.0).abs() < 1e-12 && (a_lo - l).abs() < 1e-9,
        "{lo} {a_lo}"
    );
    assert!(hi.abs() < 1e-12 && a_hi.abs() < 1e-12, "{hi} {a_hi}");
    // a half turn passes its turning point inside: t . (1, 1, 0)/sqrt2 is -1 at a = 3 pi / 4
    let half = path(&[Piece::Arc {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(30.0, 0.0, 0.0),
        angle: PI,
    }]);
    let m = PathMotion::new(half, 0.0, 1.0, res()).unwrap();
    let d = Vec3::new(1.0, 1.0, 0.0) * core::f64::consts::FRAC_1_SQRT_2;
    let [(lo, a_lo), _] = m.tangent_along(d);
    assert!((lo + 1.0).abs() < 1e-12, "{lo}");
    assert!((a_lo - 30.0 * 3.0 * PI / 4.0).abs() < 1e-9, "{a_lo}");
    // a helix of radius 3 rising 4 per radian: t . z = 4 / 5 everywhere
    let helix = path(&[Piece::Helix {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(3.0, 0.0, 0.0),
        angle: 3.0 * TAU,
        rise: 4.0,
    }]);
    let m = PathMotion::new(helix, 0.0, 1.0, res()).unwrap();
    let [(lo, _), (hi, _)] = m.tangent_along(Vec3::Z);
    assert!(
        (lo - 0.8).abs() < 1e-12 && (hi - 0.8).abs() < 1e-12,
        "{lo} {hi}"
    );
}

/// t2 zzJQ: a helix about the tilted axis `(1, 1, 0)` through `(C, C, 0)` from `(0, 0, 1)`,
/// a quarter turn rising 1 a radian, is one helix for every `C`; its `t . x` is `(1 + cos
/// phi) / 2`, least 1/2 at its end. The start's radial keeps a rounded part along the axis
/// that grows with `C`; the read stands within it, at or under 1/2 for every `C`.
#[test]
fn the_tangent_along_holds_on_a_tilted_axis_however_far_its_centre() {
    for c in [0.0, 16.0, 1000.0, 1e6, 1e9] {
        let helix = path(&[Piece::Helix {
            centre: p(c, c, 0.0),
            axis: Vec3::new(1.0, 1.0, 0.0).normalized().unwrap(),
            start: p(0.0, 0.0, 1.0),
            angle: FRAC_PI_2,
            rise: 1.0,
        }]);
        let m = PathMotion::new(helix, 0.0, 1.0, res()).unwrap();
        let [(lo, _), (hi, _)] = m.tangent_along(Vec3::X);
        assert!((0.5 - 1e-6..=0.5).contains(&lo), "{c}: {lo}");
        assert!((1.0 - 1e-12..=1.0 + 1e-6).contains(&hi), "{c}: {hi}");
    }
}

/// t2 zzKF: the same quarter turn read along `z`, square to its axis, where the widening by
/// the radial's part along the axis is none. Its `t . z` is `-r sin phi / hypot(r, rise)`
/// (the rise runs square to `z`), least at the end: `-1` on the arcs, `-1 / sqrt 2` on the
/// helices rising 1 or -1 a radian. At `C = 1e9` the arc read -0.9999999999999858 and the
/// helix -0.7071067811865425, above the end; the read now stands at or under the end's
/// tangent (`Piece::tangents`) for every centre and radius; an upright frame held to `z` is refused (the
/// tangent reaches `-z`) however far the centre, at a resolution of `1e-5`.
#[test]
fn the_tangent_along_holds_square_to_a_tilted_axis_however_far_its_centre() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let axis = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap();
    for (c, r, rise) in [
        (0.0, 1.0, 0.0),
        (1e9, 1.0, 0.0),
        (1e6, 0.001, 0.0),
        (0.0, 1.0, 1.0),
        (1e9, 1.0, 1.0),
        (1e9, 1.0, -1.0),
    ] {
        let piece = if rise == 0.0 {
            Piece::Arc {
                centre: p(c, c, 0.0),
                axis,
                start: p(0.0, 0.0, r),
                angle: FRAC_PI_2,
            }
        } else {
            Piece::Helix {
                centre: p(c, c, 0.0),
                axis,
                start: p(0.0, 0.0, r),
                angle: FRAC_PI_2,
                rise,
            }
        };
        let end = -r / hypot(r, rise);
        let pa = Path::new(&[piece], res).unwrap();
        let m = PathMotion::new(pa.clone(), 0.0, 1.0, res).unwrap();
        let [(lo, _), _] = m.tangent_along(Vec3::Z);
        assert!(
            lo <= end && lo >= end - 1e-6,
            "{c} {r} {rise}: {lo} vs {end}"
        );
        let at_end = piece.tangents().unwrap().1.as_vec().z;
        assert!(lo <= at_end, "{c} {r} {rise}: {lo} vs {at_end}");
        if rise == 0.0 {
            let up = PathMotion::carried(pa, Carry::Upright { along: UnitVec3::Z }, 0.0, 1.0, res);
            assert!(
                matches!(up, Err(ProceduralError::Law)),
                "{c} {r}: {:?}",
                up.map(|_| ())
            );
        }
    }
}

/// A line from `(r, -l, 0)` to `(r, 0, 0)`, then the arc about `+z` through the origin
/// turning `angle` from its end, at a resolution of `1e-5`.
fn line_then_arc(l: f64, r: f64, angle: f64) -> Path {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let pieces = [
        line(p(r, -l, 0.0), p(r, 0.0, 0.0)),
        Piece::Arc {
            centre: p(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start: p(r, 0.0, 0.0),
            angle,
        },
    ];
    Path::new(&pieces, res).unwrap()
}

/// t2 zzKR: the definition reaches its arc's angle `(station - start) / c`, the next
/// station the rounded sum `start + length`, which may run past `length / c`. A line of
/// `2^24` then an arc of radius `400000 2^-28 / (pi / 2)` turning `pi / 2 - 3e-7` reaches
/// `pi / 2` at the path's end, where its tangent is `-x`: the bound read -0.9999999999999577
/// along `x`, an upright frame held to `x` was let through and its point there was NaN. The
/// bound now reads the angle reached and the frame is refused.
#[test]
fn the_tangent_along_holds_to_the_angle_the_stations_reach() {
    let l = scale_by_pow2(1.0, 24);
    let r = 400_000.0 * scale_by_pow2(1.0, -28) / FRAC_PI_2;
    let pa = line_then_arc(l, r, FRAC_PI_2 - 3e-7);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = PathMotion::new(pa.clone(), 0.0, 1.0, res).unwrap();
    let [(lo, _), _] = m.tangent_along(Vec3::X);
    assert!(lo <= -1.0, "{lo}");
    let up = PathMotion::carried(pa, Carry::Upright { along: UnitVec3::X }, 0.0, 1.0, res);
    assert!(
        matches!(up, Err(ProceduralError::Law)),
        "{:?}",
        up.map(|_| ())
    );
}

/// t2 zzKR: a line of 5000 then a unit arc turning 1.3 reaches the angle
/// `1.300000000000182`, where `t . y` is 0.26749882862441215, under the bound's
/// 0.2674988286245847 (a least crossing of `pi / 2 - 1.3 - 1e-13`, sine 0.267498828624491,
/// fell between). The bound now stands at or under the angle reached.
#[test]
fn the_tangent_along_holds_to_the_angle_the_stations_reach_parallel() {
    let pa = line_then_arc(5000.0, 1.0, 1.3);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = PathMotion::new(pa, 0.0, 1.0, res).unwrap();
    let [(lo, _), _] = m.tangent_along(Vec3::Y);
    let reached = ((5000.0 + 1.3) - 5000.0) / 1.0;
    assert!(lo <= scx_num::fmath::cos(reached), "{lo} vs {reached}");
    assert!(lo <= 0.267_498_828_624_412_15, "{lo}");
    assert!(lo >= scx_num::fmath::cos(1.3) - 1e-9, "{lo}");
}

/// The carried definitions to rounding: a parallel profile point only moves with the path
/// (and twists about the start tangent, whatever the plane's normal: PF5873, so along a
/// line it is the minimising carry, a tilted plane's too); an upright one along a line
/// keeps the frame the direction fixes at the start; an upright direction the tangent
/// reaches is refused.
#[test]
fn parallel_and_upright_carries_place_points_by_their_laws() {
    let quarter = path(&[arc(p(0.0, 0.0, 0.0), p(30.0, 0.0, 0.0), p(0.0, 30.0, 0.0))]);
    let par = PathMotion::carried(
        quarter.clone(),
        Carry::Parallel {
            normal: UnitVec3::Y,
        },
        FRAC_PI_2,
        1.0,
        res(),
    )
    .unwrap();
    let l = quarter.length();
    // the point 1 along x from the start, at the end: moved by (-30, 30, 0) and turned a
    // quarter about y (right-handed, x to -z)
    let q = par.eval(l, p(31.0, 0.0, 0.0), Approach::Below);
    assert!(q.distance(p(0.0, 30.0, -1.0)) < 1e-12, "{q:?}");
    let up = path(&[line(p(0.0, 0.0, 0.0), p(0.0, 0.0, 10.0))]);
    let tilted = Vec3::new(0.0, -0.3, 1.0).normalized().unwrap();
    let par = PathMotion::carried(
        up.clone(),
        Carry::Parallel { normal: tilted },
        FRAC_PI_2,
        0.5,
        res(),
    )
    .unwrap();
    let minimising = PathMotion::new(up.clone(), FRAC_PI_2, 0.5, res()).unwrap();
    // the corner (1, 1, 0.3) at the end: (0.5, 0.5) turned a quarter about z, its 0.3 kept
    let q = par.eval(10.0, p(1.0, 1.0, 0.3), Approach::Below);
    assert!(q.distance(p(-0.5, 0.5, 10.3)) < 1e-12, "{q:?}");
    assert!(q.distance(minimising.eval(10.0, p(1.0, 1.0, 0.3), Approach::Below)) < 1e-12);
    let along = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap();
    let upr = PathMotion::carried(up.clone(), Carry::Upright { along }, 0.0, 1.0, res()).unwrap();
    let q = upr.eval(5.0, p(1.0, 2.0, 0.0), Approach::Above);
    assert!(q.distance(p(1.0, 2.0, 5.0)) < 1e-12, "{q:?}");
    let e = PathMotion::carried(up, Carry::Upright { along: UnitVec3::Z }, 0.0, 1.0, res())
        .unwrap_err();
    assert_eq!(e, ProceduralError::Law);
}

/// A rigid carry moves a point along lines and circles (`PathMotion::rail`): along a line,
/// a quarter bend of radius 30 and a line again, a point off the path follows a line, a
/// circle about the bend's axis and a line, each matching the definition at its `u` to
/// rounding, for the minimising, parallel and upright (to the bend's axis) carries; a
/// twist, an end scale and an upright direction off the axis have no such path.
#[test]
fn a_rigid_carry_moves_a_point_on_lines_and_circles() {
    let bent = path(&[
        line(p(0.0, -10.0, 0.0), p(30.0, -10.0, 0.0)),
        arc(p(30.0, 20.0, 0.0), p(30.0, -10.0, 0.0), p(60.0, 20.0, 0.0)),
        line(p(60.0, 20.0, 0.0), p(60.0, 50.0, 0.0)),
    ]);
    let g = p(0.0, -14.0, 3.0);
    for carry in [
        Carry::Minimising,
        Carry::Parallel {
            normal: UnitVec3::X,
        },
        Carry::Upright { along: UnitVec3::Z },
    ] {
        let m = PathMotion::carried(bent.clone(), carry, 0.0, 1.0, res()).unwrap();
        let rail = m.rail(g).unwrap();
        assert_eq!(rail.len(), 3, "{carry:?}");
        assert!(matches!(rail[0].curve, Curve::Line(_)), "{carry:?}");
        assert!(matches!(rail[1].curve, Curve::Circle(_)), "{carry:?}");
        assert!(matches!(rail[2].curve, Curve::Line(_)), "{carry:?}");
        for piece in &rail {
            for k in 0..=8 {
                let t =
                    piece.over.min() + (piece.over.max() - piece.over.min()) * f64::from(k) / 8.0;
                let u = piece.u0 + piece.per * (t - piece.over.min());
                let want = m.eval(u, g, Approach::Above);
                let got = piece.curve.point(t);
                assert!(
                    got.distance(want) < 1e-12,
                    "{carry:?} {u}: {got:?} {want:?}"
                );
            }
        }
    }
    let twisted = PathMotion::carried(bent.clone(), Carry::Minimising, 0.5, 1.0, res()).unwrap();
    assert!(twisted.rail(g).is_none());
    let scaled = PathMotion::carried(bent.clone(), Carry::Minimising, 0.0, 2.0, res()).unwrap();
    assert!(scaled.rail(g).is_none());
    let along = Vec3::new(0.0, 1.0, 1.0).normalized().unwrap();
    let leaning = PathMotion::carried(bent, Carry::Upright { along }, 0.0, 1.0, res()).unwrap();
    assert!(leaning.rail(g).is_none());
}

/// The upright carry's identities (`super::upright`): round a circle of tangents, kept off a
/// direction leaning out of the circle's plane, the carried offset is the frame `[t, r, t x r]`
/// built by normalising `d - t (t . d)` times the start frame's transpose, to rounding, and
/// over box jets the enclosure holds every point's value.
#[test]
fn the_upright_frame_s_identities_hold_the_normalised_frame() {
    use crate::approximate::BoxJet;
    use scx_num::ring::Ring;
    use scx_num::trig::Trig;
    let d = Vec3::new(0.0, 1.0, 1.0).normalized().unwrap();
    let w = Vec3::new(0.3, -1.7, 2.2);
    let tangent = |phi: f64| {
        let (s, c) = scx_num::fmath::sin_cos(phi);
        Vec3::new(-s, c, 0.0)
    };
    let f0 = super::upright_frame(tangent(0.0), d.as_vec());
    for k in 0..=16 {
        let phi = FRAC_PI_2 * f64::from(k) / 16.0;
        let t = tangent(phi);
        let across = d.as_vec() - t * t.dot(d.as_vec());
        let r = across / across.length();
        let want = t * f0[0].dot(w) + r * f0[1].dot(w) + t.cross(r) * f0[2].dot(w);
        let got = super::upright(&f0, t, d, w);
        assert!((got - want).length() <= 1e-13, "{phi}: {got:?} vs {want:?}");
    }
    // over a box of angles, as the certified fit reads it
    let (lo, hi) = (0.4, 0.5);
    let phi = BoxJet::<4>::variable(Ivl::new(lo, hi), 0);
    let (s, c) = phi.sin_cos();
    let t = Vec3::new(-s, c, BoxJet::lift(0.0));
    let wj = w.map(BoxJet::lift);
    let over = super::upright(&f0, t, d, wj);
    let parts = BoxJet::<4>::partials::<3, 0>(&[over.x, over.y, over.z]);
    let value = parts.get(0, 0).unwrap();
    for k in 0..=8 {
        let p = lo + (hi - lo) * f64::from(k) / 8.0;
        let at = super::upright(&f0, tangent(p), d, w);
        for (e, x) in value.iter().zip([at.x, at.y, at.z]) {
            assert!(e.lo <= x && x <= e.hi, "{p}: {x} not in {e:?}");
        }
    }
}

/// SD25: a box that takes the path's deep jet at once reads its cheaper enclosures from it
/// (`SurfaceFn::deep_serves_partials`). Lowered, the deep jet over a box and the order-3 jet
/// at its centre enclose the same partials as `partials_over` and `partials_at`: every pair
/// overlaps, the deep value over the box meets the definition's points at its centre and
/// corners, and both hold the centre's first partials by one-sided differences of the
/// definition's points from each side. (They differ in rounding: the deeper jet carries its
/// series' remainders one order further.) One-sided, because the last box's centre `v = 2.25`
/// is the circle profile's quarter-arc break `0.25` (range `[0, 1]`, closed): the profile is
/// `C1` there and its second derivative steps (`z`: `+9.94` above, `-9.94` below), so a
/// central difference misses `F_v` by `h` times a quarter of the step (`5e-5` at `h = 1e-5`).
/// The order-3 jet at a break is the side above's.
#[test]
fn the_deep_jet_holds_the_cheaper_ones() {
    use crate::approximate::SurfaceFn;
    let overlap =
        |a: [Ivl; 3], b: [Ivl; 3]| a.iter().zip(&b).all(|(x, y)| x.lo <= y.hi && y.lo <= x.hi);
    let wired = tube(&wire());
    let pa = path(&wire());
    let c = ring(&pa);
    let twisted = sweep_of(pa, &c, 0.7, 1.3);
    for s in [&wired, &twisted] {
        let Definition::Sweep(sw) = s.definition() else {
            unreachable!()
        };
        let src = super::Source::new(&sw.profile, &sw.motion, s.net().domain());
        assert!(src.deep_serves_partials());
        // boxes across joints, on one piece, and the point at a box's centre
        for (u0, u1, v0, v1) in [
            (0.0, 9.0, 0.2, 1.4),
            (5.0, 12.0, 0.0, TAU),
            (60.0, 61.0, 2.0, 2.5),
        ] {
            let (u, v) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
            let deep = src.partials_over_deep(u, v).unwrap();
            let over = src.partials_over(u, v);
            let (mu, mv) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let at3 = src.partials_over(Ivl::from(mu), Ivl::from(mv));
            let at2 = src.partials_at(mu, mv);
            for i in 0..=3 {
                for j in 0..=3 - i {
                    let (a, b) = (deep.get(i, j).unwrap(), over.get(i, j).unwrap());
                    assert!(overlap(a, b), "over ({i}, {j}) on {u0}..{u1}");
                    if i + j <= 2 {
                        let (a, b) = (at3.get(i, j).unwrap(), at2.get(i, j).unwrap());
                        assert!(overlap(a, b), "at ({i}, {j}) on {u0}..{u1}");
                    }
                }
            }
            // the definition's points at the centre and the corners meet the deep jet's value
            // over the box, and the centre's the order-3 jet's at it
            let pt = |a: f64, b: f64| src.eval(Ivl::from(a), Ivl::from(b));
            let value = deep.get(0, 0).unwrap();
            for (a, b) in [(mu, mv), (u0, v0), (u0, v1), (u1, v0), (u1, v1)] {
                assert!(overlap(value, pt(a, b)), "({a}, {b}) on {u0}..{u1}");
            }
            assert!(
                overlap(at3.get(0, 0).unwrap(), pt(mu, mv)),
                "centre on {u0}..{u1}"
            );
            // the centre's first partials by second-order one-sided differences from each
            // side, which hold across a C1 break as well as on a smooth stretch
            let x = |a: f64, b: f64| src.eval(Ivl::from(a), Ivl::from(b)).map(Ivl::mid);
            let h = 1e-4;
            for (i, j) in [(1, 0), (0, 1)] {
                let at = |k: f64| {
                    let (du, dv) = if i == 1 { (k * h, 0.0) } else { (0.0, k * h) };
                    x(mu + du, mv + dv)
                };
                let (p0, p1, p2, m1, m2) = (at(0.0), at(1.0), at(2.0), at(-1.0), at(-2.0));
                let above: [f64; 3] =
                    std::array::from_fn(|k| (4.0 * p1[k] - 3.0 * p0[k] - p2[k]) / (2.0 * h));
                let below: [f64; 3] =
                    std::array::from_fn(|k| (3.0 * p0[k] - 4.0 * m1[k] + m2[k]) / (2.0 * h));
                for want in [above, below] {
                    for got in [deep.get(i, j).unwrap(), at3.get(i, j).unwrap()] {
                        for (g, w) in got.iter().zip(want) {
                            let slack = 1e-6 * (1.0 + w.abs());
                            assert!(
                                g.lo - slack <= w && w <= g.hi + slack,
                                "({i}, {j}) on {u0}..{u1}: {w} not in {g:?}"
                            );
                        }
                    }
                }
            }
        }
        // the last centre is the profile's break: F_vv steps there, and the order-3 jet at it
        // takes the side above's
        let breaks = super::profile_breaks(&sw.profile);
        assert!(breaks.contains(&2.25_f64.rem_euclid(1.0)), "{breaks:?}");
        let x = |b: f64| src.eval(Ivl::from(60.5), Ivl::from(b)).map(Ivl::mid);
        let h = 1e-5;
        let second = |d: f64| -> [f64; 3] {
            let (a, b, c) = (x(2.25), x(2.25 + d), x(2.25 + 2.0 * d));
            std::array::from_fn(|k| (a[k] - 2.0 * b[k] + c[k]) / (h * h))
        };
        let (up, down) = (second(h), second(-h));
        let step = hypot(hypot(up[0] - down[0], up[1] - down[1]), up[2] - down[2]);
        assert!(step > 1.0, "{up:?} {down:?}");
        let at = src.partials_over(Ivl::from(60.5), Ivl::from(2.25));
        for (g, w) in at.get(0, 2).unwrap().iter().zip(up) {
            assert!((g.mid() - w).abs() < 1e-2, "{g:?} {w}");
        }
    }
}

/// What a record's proof knows from how a surface was made (row PF4165) gives the answer a
/// build from nothing gives: a fitted sweep, it moved, mirrored, moved twice and read back
/// as a record reads a placed sweep are known; a reversed one, and anything made from it, is
/// not; and a placed sweep holding another net is refused with its base kept as without it.
#[test]
fn a_known_rebuild_answers_as_a_fresh_build() {
    use std::sync::Arc;

    use crate::procedural::Rebuilt;

    let pa = path(&coil());
    let c = ring(&pa);
    let s = sweep_of(pa, &c, 0.5, 1.2);
    let a = Affine::from_axes(
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -2.0),
        p(1.0, -3.0, 7.0),
    );
    let mirror = Affine::reflection(p(0.0, 0.0, 1.0), Vec3::Z).unwrap();
    let (t, _) = s.transformed(&a).unwrap();
    let (m, _) = s.transformed(&mirror).unwrap();
    let (tm, _) = t.transformed(&mirror).unwrap();
    let (r, _) = s.reversed(ParamAxis::U);
    let (rm, _) = r.transformed(&mirror).unwrap();
    let Definition::Sweep(sw) = t.definition() else {
        unreachable!()
    };
    let (unplaced, place) = sw.unplaced().unwrap();
    let read = Procedural::placed_path(unplaced, place, t.net().clone(), t.bound()).unwrap();
    let other = Procedural {
        net: Arc::clone(&m.net),
        ..t.clone()
    };
    let forgotten = |q: &Procedural| Procedural {
        rebuilt: Rebuilt::Unknown,
        ..q.clone()
    };
    for (name, q, known, rebuilds) in [
        ("fitted", &s, true, Some(true)),
        ("moved", &t, true, Some(true)),
        ("mirrored", &m, true, Some(true)),
        ("moved twice", &tm, true, None),
        ("read", &read, true, Some(true)),
        ("reversed", &r, false, None),
        ("reversed, mirrored", &rm, false, None),
        ("another net", &other, true, Some(false)),
    ] {
        assert_eq!(!matches!(q.rebuilt, Rebuilt::Unknown), known, "{name}");
        let fresh = forgotten(q).rebuilds_exactly();
        assert_eq!(q.rebuilds_exactly(), fresh, "{name}");
        if let Some(want) = rebuilds {
            assert_eq!(fresh, want, "{name}");
        }
    }
    // What is known is not part of the value.
    assert_eq!(forgotten(&t), t);
    assert_eq!(format!("{:?}", forgotten(&t)), format!("{t:?}"));
}

/// `s` carried over `[u0, u1]` in `u` (its profile within its own range, a whole turn), by
/// [`Procedural::extended`].
fn carried(s: &Procedural, u0: f64, u1: f64) -> Result<Procedural, SurfaceError> {
    let to = Extent2d::from_bounds(u0, 1.0, u1, 2.0).unwrap();
    s.extended(to).map(|x| x.unwrap().0)
}

/// Row PF5521's controls (review 1218zz38): a path sweep carried past its path is the same
/// surface on the path's range, and its first leg, a line, runs on as the line: with no twist
/// and no scale, the profile at `u = -1` is the profile at the start moved back along the
/// line's tangent by 1. Reversed in `u`, the sweep carried over the reversed range is the
/// carried sweep reversed, point for point, past both ends.
#[test]
fn a_path_sweep_carried_past_its_ends_and_reversed_is_its_definition_run_on() {
    let s = tube(&coil());
    let l = motion(&s).path().length();
    let x = carried(&s, -1.0, l + 1.0).unwrap();
    let tol = 1e-12 * size(&x);
    for uv in grid(&s, 9, 7) {
        assert!((x.point(uv) - s.point(uv)).length() <= tol, "{uv:?}");
    }
    let (a, b) = (3.0, 0.4);
    let t = Vec3::new(0.0, a, b) / hypot(a, b);
    for j in 0..8 {
        let v = TAU * (f64::from(j) + 0.3) / 8.0;
        let want = profile_at(&s, v) - t;
        let got = x.point(Point2::new(-1.0, v));
        assert!((got - want).length() <= tol, "{v}: {got:?} vs {want:?}");
    }
    let twisted = sweep_of(path(&coil()), &ring(&path(&coil())), 0.5, 1.2);
    let r = twisted.reversed(ParamAxis::U).0;
    let xt = carried(&twisted, -1.0, l + 1.0).unwrap();
    let xr = carried(&r, -l - 1.0, 1.0).unwrap();
    let tol = 1e-12 * size(&xt);
    for i in 0..=12 {
        let u = -1.0 + (l + 2.0) * f64::from(i) / 12.0;
        for j in 0..5 {
            let v = TAU * (f64::from(j) + 0.3) / 5.0;
            let (q, w) = (xt.point(Point2::new(u, v)), xr.point(Point2::new(-u, v)));
            assert!((q - w).length() <= tol, "{u} {v}: {q:?} vs {w:?}");
        }
    }
}

/// Row PF5521's controls: the end scale's law `k(a) = 1 + (k_end - 1) a / L` run on past the
/// end reaches nought at `a = L / (1 - k_end)`, `1.25 L` for `k_end = 0.2`: carried to
/// `1.1 L` the profile is scaled by `k = 0.12`, carried to `1.3 L` it would shrink through a
/// point and is refused, typed. An upright carry run on along a helix leg is refused (its
/// frame is not proved defined there), along its first leg, a line, it carries on.
#[test]
fn a_carry_past_its_ends_is_refused_where_its_laws_do_not_run_on() {
    let pa = path(&coil());
    let l = pa.length();
    let shrinking = sweep_of(pa.clone(), &ring(&pa), 0.0, 0.2);
    let x = carried(&shrinking, 0.0, 1.1 * l).unwrap();
    assert!(x.bound().is_finite());
    let e = carried(&shrinking, 0.0, 1.3 * l).unwrap_err();
    assert!(
        matches!(
            e,
            SurfaceError::Procedural(ProceduralError::EndScale { scale }) if scale < 0.0
        ),
        "{e:?}"
    );
    let up = PathMotion::carried(
        pa.clone(),
        Carry::Upright { along: UnitVec3::Z },
        0.0,
        1.0,
        res(),
    )
    .unwrap();
    let s = Procedural::new(Sweep::new(&ring(&pa), Extent1d::new(0.0, TAU).unwrap(), up).unwrap())
        .unwrap();
    assert!(carried(&s, -1.0, l).is_ok());
    assert_eq!(
        carried(&s, 0.0, l + 1.0).unwrap_err(),
        SurfaceError::Procedural(ProceduralError::Law)
    );
}

/// A net stated under what its proof comes to goes to the larger bound and is certified with it:
/// it is within the sweep's aim, which is all a certificate says.
#[test]
fn a_net_stated_under_its_proof_is_read_certified_within_its_aim() {
    // a flat wall: a line 12 long, square to the plane of the arc it is carried along
    let fine = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (c, a) = (p(40.0, 0.0, 0.0), p(0.0, 0.0, 0.0));
    let (sin, cos) = scx_num::fmath::sin_cos(0.7);
    let b = p(40.0 - 40.0 * cos, 0.0, 40.0 * sin);
    let along = Path::new(&[arc(c, a, b)], fine).unwrap();
    let m = PathMotion::new(along, 0.0, 1.0, fine).unwrap();
    let edge = Curve::Line(Line::new(p(5.0, -6.0, 0.0), Vec3::new(0.0, 12.0, 0.0)).unwrap());
    let sweep = Sweep::new(&edge, Extent1d::new(0.0, 1.0).unwrap(), m).unwrap();
    let s = Procedural::new(sweep.clone()).unwrap();
    let proved = |within: f64| {
        super::net_bound(&sweep.profile, &sweep.motion, motion(&s), s.net(), within)
            .unwrap()
            .bound
    };
    // the proof cuts finer for a smaller stated bound: down to one it cannot come within
    let mut stated = s.bound();
    while proved(stated) <= stated {
        stated *= 0.95;
    }
    let (bound, aim) = (proved(stated), motion(&s).aim());
    assert!(
        stated < bound && bound <= aim,
        "{stated:e} {bound:e} {aim:e}"
    );
    let net = s.net().clone();
    let read =
        Procedural::path_written(&sweep, Affine::IDENTITY, net, stated, Ended::Within).unwrap();
    assert_eq!(read.proof(), NetProof::Certified { bound });
}

/// A path sweep run on over a wider range, either way round, is one sweep with it, whatever its
/// generator; the sweep of another generator or by another motion is not.
#[test]
fn a_sweep_run_on_is_one_sweep_with_itself() {
    let bent = path(&[arc(
        p(0.0, -9.0, 0.0),
        Point3::ORIGIN,
        p(0.0, -3.0, 45.0_f64.sqrt()),
    )]);
    let moved = |twist: f64| PathMotion::new(bent.clone(), twist, 1.0, res()).unwrap();
    let wall = |c: &Curve, over: [f64; 2], twist: f64| {
        let over = Extent1d::new(over[0], over[1]).unwrap();
        let s = Sweep::new(c, over, moved(twist)).unwrap();
        Surface::from(Procedural::new(Definition::Sweep(s)).unwrap())
    };
    let straight = Curve::Line(Line::through(p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0)).unwrap());
    let round = ring(&bent);
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 2.0, 0.0]];
    let free = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
    for (c, over) in [
        (&straight, [0.0, 2.0]),
        (&round, [0.3, 1.1]),
        (&free, [0.0, 1.0]),
    ] {
        let own = wall(c, over, 0.0);
        let Surface::Procedural(s) = &own else {
            panic!()
        };
        let d = s.net().domain();
        let on = |past: [f64; 4]| {
            let to = Extent2d::from_bounds(
                d.x_min() - past[0],
                d.y_min() - past[1],
                d.x_max() + past[2],
                d.y_max() + past[3],
            )
            .unwrap();
            crate::extend(&own, to).unwrap().surface
        };
        let (low, high) = (on([0.5, 0.05, 0.0, 0.0]), on([0.0, 0.0, 0.5, 0.05]));
        assert!(low != own && high != own && low != high);
        assert!(one_sweep(&own, &low) && one_sweep(&high, &own));
        assert!(!one_sweep(&own, &wall(c, over, 0.25)));
    }
    assert!(!one_sweep(
        &wall(&straight, [0.0, 2.0], 0.0),
        &wall(&round, [0.3, 1.1], 0.0)
    ));
}

/// A range of `u` reads the legs it meets and no others: it is the join of its parts between the
/// joints, whichever way the motion runs, and past the path's ends the end legs run on.
#[test]
fn a_range_reads_the_legs_it_meets() {
    let legs: Vec<Piece> = (0..40)
        .map(|i| Piece::Line {
            from: p(0.0, 0.0, f64::from(i)),
            to: p(0.0, 0.0, f64::from(i + 1)),
        })
        .collect();
    let forth = PathMotion::new(Path::new(&legs, res()).unwrap(), 0.9, 1.5, res()).unwrap();
    let back = forth.reversed();
    let g = p(1.0, 2.0, 0.0).map(Ivl::from);
    for (m, sign) in [(&forth, 1.0), (&back, -1.0)] {
        for (lo, hi, met) in [
            (3.25, 3.5, 1),
            (3.0, 4.0, 1),
            (2.5, 4.0, 2),
            (3.0, 7.5, 5),
            (-2.0, 0.0, 1),
            (-2.0, 1.5, 2),
            (38.5, 44.0, 2),
            (40.0, 44.0, 1),
            (-1.0, 41.0, 40),
            (7.0, 7.0, 1),
        ] {
            let ends =
                |a: f64, b: f64| Ivl::new((sign * a).min(sign * b), (sign * a).max(sign * b));
            let u = ends(lo, hi);
            assert_eq!(m.legs_over(u.lo, u.hi), met, "{lo} {hi}");
            let mut cuts = vec![lo];
            cuts.extend((1..40).map(f64::from).filter(|&c| lo < c && c < hi));
            cuts.push(hi);
            let parts = (cuts.windows(2)).map(|w| m.eval(ends(w[0], w[1]), g, Approach::Above));
            let whole = parts
                .reduce(|a, b| Point3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z)))
                .unwrap();
            assert_eq!(m.eval(u, g, Approach::Above), whole, "{lo} {hi}");
        }
    }
}
