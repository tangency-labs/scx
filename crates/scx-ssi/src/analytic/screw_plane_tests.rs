// Written for solidcorex. Apache-2.0.
//! The plane sections of a screw-swept line wall ([`super::screw_plane`], PF1572, PF1577),
//! checked against the definition: a point lies on the screw of the line `x = 12, z = -1`
//! about `z` at pitch 6 where turning it back by the angle its height gives lands it on the
//! line (`x cos theta + y sin theta = 12`).

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Plane, Procedural, Screw, Surface, Sweep};

use super::screw_plane::Ruled;
use super::{Intersection, IntersectionCurve, intersect};

const PITCH: f64 = 6.0;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    [a, a]
}

/// The bar end's wall: the edge `x = 12, z = -1`, `y` from `-8` to `8`, screwed about `z`
/// at pitch 6 through `turns` whole turns.
fn wall(turns: f64) -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, turns * TAU).unwrap();
    let m = Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        PITCH,
        turn,
        None,
        res(),
    )
    .unwrap();
    let edge = Line::new(Point3::new(12.0, -8.0, -1.0), Vec3::new(0.0, 16.0, 0.0)).unwrap();
    let sweep = Sweep::new(&Curve::Line(edge), Extent1d::new(0.0, 1.0).unwrap(), m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (
        w,
        Extent2d::from_bounds(0.0, 0.0, turns * TAU, 1.0).unwrap(),
    )
}

/// How far a point of the wall's net may stand from the definition: the net's bound, and
/// the rounding (the `1e-9` the exact checks here allow).
fn net_reach(w: &Surface) -> f64 {
    let Surface::Procedural(p) = w else {
        panic!("{w:?}");
    };
    p.bound() + 1e-9
}

fn plane(o: [f64; 3], z: Vec3, x: Vec3, h: f64) -> (Surface, Extent2d) {
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let e = Extent2d::from_bounds(-h, -h, h, h).unwrap();
    (Surface::Plane(Plane::new(f)), e)
}

fn curves(r: &Closed<Intersection>) -> Vec<IntersectionCurve> {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, .. }) => curves.clone(),
        other => panic!("{other:?}"),
    }
}

/// How far `p` is from the definition's wall: turned back by `theta` the point is
/// `(x', y', z)` against the edge's `(12, *, -1 + 6 theta / 2 pi)` (the edge free along `y`),
/// least over `theta` near the angle its height gives (golden section, to rounding).
fn off_wall(p: Point3) -> f64 {
    let gap = |theta: f64| {
        let (s, c) = fmath::sin_cos(theta);
        let x = p.x * c + p.y * s - 12.0;
        let z = p.z + 1.0 - PITCH * theta / TAU;
        fmath::hypot(x, z)
    };
    let mid = (p.z + 1.0) * TAU / PITCH;
    let (mut a, mut b) = (mid - 0.01, mid + 0.01);
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..200 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if gap(c) < gap(d) {
            b = d;
        } else {
            a = c;
        }
    }
    gap(0.5 * (a + b))
}

fn samples(c: &IntersectionCurve) -> impl Iterator<Item = Point3> + '_ {
    (0..=64).map(|i| {
        c.curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0)
    })
}

/// The bar's end plane `x = 12` against its wall over one and a half turns: the end ruling
/// at the start and the ruling a whole turn on (both in the plane, each one piece: the
/// branch point `y = 0` lies on them, the wall's normal there the plane's), and the
/// rational quartics between, every point on the plane to rounding and on the definition
/// within the net's bound. The rulings are the net's: exact at the start, within the net's
/// bound ([`net_reach`]) of their heights a turn on, where the net has a station only by
/// chance (row PF3083).
#[test]
fn the_end_plane_meets_a_screwed_edge_along_rulings_and_quartics() {
    let (w, we) = wall(1.5);
    let (p, pe) = plane([12.0, 0.0, 0.0], Vec3::X, Vec3::Y, 50.0);
    let r = intersect(&w, &we, &p, &pe, acc(), res());
    let x = curves(&r);
    let lines: Vec<_> = x
        .iter()
        .filter(|c| matches!(c.curve, Curve::Line(_)))
        .collect();
    let mut heights: Vec<f64> = lines.iter().map(|c| samples(c).next().unwrap().z).collect();
    heights.sort_by(f64::total_cmp);
    heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    assert_eq!(heights.len(), 2, "{x:?}");
    assert!((heights[0] + 1.0).abs() < 1e-9 && (heights[1] - 5.0).abs() <= net_reach(&w));
    assert!(
        x.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))),
        "{x:?}"
    );
    for c in &x {
        for q in samples(c) {
            assert!((q.x - 12.0).abs() < 1e-9, "off the plane: {q:?}");
            assert!(off_wall(q) < 1e-5, "off the wall by {}: {q:?}", off_wall(q));
            assert!(
                q.z >= -1.0 - 1e-9 && q.z <= -1.0 + 1.5 * PITCH + 1e-9,
                "{q:?}"
            );
        }
    }
}

/// The plane first: the same curves run the other way (along `n_plane x n_wall`).
#[test]
fn the_plane_first_runs_each_curve_the_other_way() {
    let (w, we) = wall(1.5);
    let (p, pe) = plane([12.0, 0.0, 0.0], Vec3::X, Vec3::Y, 50.0);
    let ab = curves(&intersect(&w, &we, &p, &pe, acc(), res()));
    let ba = curves(&intersect(&p, &pe, &w, &we, acc(), res()));
    assert_eq!(ab.len(), ba.len());
    for c in &ab {
        let mid = c.span.min() + 0.5 * c.span.length();
        let (q, h) = (c.curve.point(mid), 1e-6 * c.span.length());
        let ahead = c.curve.point(mid + h) - q;
        let twin = ba
            .iter()
            .find_map(|d| {
                let (lo, hi) = (d.span.min(), d.span.max());
                (0..=256).find_map(|i| {
                    let s = lo + (hi - lo) * f64::from(i) / 256.0;
                    ((d.curve.point(s) - q).length() < 1e-3 * c.span.length())
                        .then(|| d.curve.point((s + h).min(hi)) - d.curve.point((s - h).max(lo)))
                })
            })
            .unwrap_or_else(|| panic!("no twin for {c:?}"));
        assert!(ahead.dot(twin) < 0.0, "{c:?}");
    }
}

/// A plane square to the axis at a height the edge reaches half a turn on: the whole ruling
/// there, nothing else (the wall's other rulings stand at other heights). The ruling is the
/// net's: its height within the net's bound ([`net_reach`]) of the definition's, so its turn
/// within that over `PITCH / TAU`, and its end 8 mm out within that turn of `x = -12`
/// (row PF3083: exact only where the net has a station half a turn on).
#[test]
fn a_plane_square_to_the_axis_meets_the_wall_along_one_ruling() {
    let (w, we) = wall(1.5);
    let (p, pe) = plane([0.0, 0.0, 2.0], Vec3::Z, Vec3::X, 50.0);
    let x = curves(&intersect(&w, &we, &p, &pe, acc(), res()));
    assert!(!x.is_empty());
    for c in &x {
        assert!(matches!(c.curve, Curve::Line(_)), "{c:?}");
        for q in samples(c) {
            assert!((q.z - 2.0).abs() < 1e-9 && off_wall(q) < 1e-5, "{q:?}");
            // half a turn on: the edge turned to x = -12
            assert!(
                (q.x + 12.0).abs() <= 8.0 * TAU / PITCH * net_reach(&w),
                "{q:?}"
            );
        }
    }
    let length: f64 = x
        .iter()
        .map(|c| {
            c.span.length() * {
                let Curve::Line(l) = &c.curve else {
                    unreachable!()
                };
                l.direction().length()
            }
        })
        .sum();
    assert!((length - 16.0).abs() < 1e-9, "{length}");
}

/// A plane past the wall's reach (its farthest point is `sqrt(12^2 + 8^2)` from the axis):
/// empty, read from the rows' Bernstein coefficients.
#[test]
fn a_plane_past_the_wall_meets_it_nowhere() {
    let (w, we) = wall(1.5);
    let (p, pe) = plane([20.0, 0.0, 0.0], Vec3::X, Vec3::Y, 50.0);
    let r = intersect(&w, &we, &p, &pe, acc(), res());
    assert!(matches!(r.as_solved(), Some(Intersection::Empty)), "{r:?}");
}

/// A plane along the axis crossing the wall away from any ruling: one quartic a turn,
/// every point on both.
#[test]
fn a_plane_through_the_axis_cuts_quartics_only() {
    let (w, we) = wall(1.5);
    let (p, pe) = plane(
        [0.0, 0.0, 0.0],
        Vec3::new(1.0, -1.0, 0.0).normalized().unwrap().as_vec(),
        Vec3::Z,
        50.0,
    );
    let x = curves(&intersect(&w, &we, &p, &pe, acc(), res()));
    assert!(!x.is_empty());
    for c in &x {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{c:?}");
        for q in samples(c) {
            assert!((q.x - q.y).abs() < 1e-9, "off the plane: {q:?}");
            assert!(off_wall(q) < 1e-5, "off the wall by {}: {q:?}", off_wall(q));
        }
    }
}

/// Every piece of the end plane's section ends on the wall's boundary (its end rulings or
/// boundary rows) or at a reported `Tangent` point, never inside both patches: a Boolean
/// cuts the pieces only at the faces' points, so an end anywhere else is a loose end (the
/// net's span ends and the rulings' branch points are no such ends). The branch points
/// are where the rulings in the plane meet the quartics, `y = 0` on each ruling, on the net:
/// within its bound ([`net_reach`]) of the definition's (row PF3083).
#[test]
fn the_end_plane_sections_end_only_on_the_boundary_or_at_branch_points() {
    let turns = 1.5;
    let (w, we) = wall(turns);
    let (p, pe) = plane([12.0, 0.0, 0.0], Vec3::X, Vec3::Y, 50.0);
    for r in [
        intersect(&w, &we, &p, &pe, acc(), res()),
        intersect(&p, &pe, &w, &we, acc(), res()),
    ] {
        let Some(Intersection::Pieces { curves, points }) = r.as_solved() else {
            panic!("{r:?}");
        };
        let branches: Vec<Point3> = points
            .iter()
            .filter(|q| q.contact == super::Contact::Tangent)
            .map(|q| q.point)
            .collect();
        for z in [-1.0, -1.0 + PITCH] {
            assert!(
                branches
                    .iter()
                    .any(|b| (*b - Point3::new(12.0, 0.0, z)).length() <= net_reach(&w)),
                "no branch point at height {z}: {points:?}"
            );
        }
        // On the net, within its bound of the definition: an end ruling's height, or a
        // boundary row's distance from the axis (`|(12, +-8)|`; a row point turns about the
        // axis, and every other point of a ruling stands nearer).
        let on_boundary = |q: Point3| {
            (q.z + 1.0).abs() < 1e-5
                || (q.z + 1.0 - turns * PITCH).abs() < 1e-5
                || (fmath::hypot(q.x, q.y) - fmath::hypot(12.0, 8.0)).abs() < 1e-5
        };
        for c in curves {
            for t in [c.span.min(), c.span.max()] {
                let q = c.curve.point(t);
                assert!(
                    on_boundary(q) || branches.iter().any(|b| (*b - q).length() < 1e-9),
                    "a loose end at {q:?} of {c:?}"
                );
            }
        }
    }
}

/// A thread's flat wall (the edge `x` from 5 to 6 on `y = z = 0`, screwed about `y` at
/// pitch 2 over half a turn) against a block's face `x = 5`, `y, z` in `[0, 1]`, standing on
/// the wall's start corner: the plane's section leaves the corner away from the face (to
/// `z < 0`), so it meets the face at the corner alone. The tolerance past the face's side
/// holds a piece of it about a tolerance long, which is no section of the faces: no curve
/// (the corner is the faces' own vertex).
#[test]
fn a_section_inside_the_face_only_by_the_tolerance_is_no_curve() {
    let m = Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Y,
        2.0,
        Extent1d::new(0.0, TAU / 2.0).unwrap(),
        None,
        res(),
    )
    .unwrap();
    let edge = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::X).unwrap();
    let sweep = Sweep::new(&Curve::Line(edge), Extent1d::new(0.0, 1.0).unwrap(), m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let we = Extent2d::from_bounds(0.0, 0.0, TAU / 2.0, 1.0).unwrap();
    let f = Frame::new(Point3::new(5.0, 1.0, 0.0), -Vec3::X, -Vec3::Y).unwrap();
    let pe = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let p = Surface::Plane(Plane::new(f));
    for r in [
        intersect(&w, &we, &p, &pe, acc(), res()),
        intersect(&p, &pe, &w, &we, acc(), res()),
    ] {
        if let Some(Intersection::Pieces { curves, .. }) = r.as_solved() {
            assert!(curves.is_empty(), "{curves:?}");
        }
    }
}

/// Each quartic carries its exact pcurves, in the order the pair was asked (PF1577): on the
/// wall `(t, v(t))`, whose point is the quartic's (the net's, so within the net's bound of
/// the wall's point), and on the plane the affine image, its point the quartic's to rounding;
/// both on the curve's own parameter. A ruling carries none.
#[test]
fn the_quartics_carry_their_pcurves_on_both_surfaces() {
    let (w, we) = wall(1.5);
    let Surface::Procedural(q) = &w else {
        unreachable!()
    };
    let bound = q.bound();
    for (o, z, x) in [
        ([12.0, 0.0, 0.0], Vec3::X, Vec3::Y),
        (
            [0.0, 0.0, 0.0],
            Vec3::new(1.0, -1.0, 0.0).normalized().unwrap().as_vec(),
            Vec3::Z,
        ),
    ] {
        let (p, pe) = plane(o, z, x, 50.0);
        for wall_first in [true, false] {
            let r = if wall_first {
                intersect(&w, &we, &p, &pe, acc(), res())
            } else {
                intersect(&p, &pe, &w, &we, acc(), res())
            };
            let x = curves(&r);
            assert!(x.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))));
            for c in &x {
                let Curve::Nurbs(_) = c.curve else {
                    assert_eq!(c.pcurves, [None, None], "{c:?}");
                    continue;
                };
                let [Some(a), Some(b)] = &c.pcurves else {
                    panic!("no pcurves: {c:?}");
                };
                let (on_wall, on_plane) = if wall_first { (a, b) } else { (b, a) };
                assert!(on_wall.gap.mm() >= bound && on_wall.gap.mm() < 1e-9 + bound);
                let (on_wall, on_plane) = (&on_wall.curve, &on_plane.curve);
                for i in 0..=64 {
                    let s = c.span.min() + c.span.length() * f64::from(i) / 64.0;
                    let at = c.curve.point(s);
                    let uv = |n: &scx_nurbs::NurbsCurve<2>| {
                        let [u, v] = n.point(s, scx_nurbs::Approach::Above).unwrap();
                        scx_num::vector2d::Point2::new(u, v)
                    };
                    let dw = w.point(uv(on_wall)).distance(at);
                    let dp = p.point(uv(on_plane)).distance(at);
                    assert!(dw <= bound + 1e-12, "wall pcurve off by {dw}: {at:?}");
                    assert!(dp < 1e-9, "plane pcurve off by {dp}: {at:?}");
                }
            }
        }
    }
}

/// The bar's end face `x = 12` (`|y| <= 8`, `|z| <= 1`) against the wall of its top edge
/// `z = 1`, screwed upward (PF1577, the bar cases): the edge itself is the ruling at the
/// start, on the face's top side, and the quartics leave it at `y = 0` and at the edge's ends
/// rising out of the face at a shallow angle, within the tolerance of the side for several
/// tolerances along. Each crosses the side (its distance from the side grows all the way), so
/// it meets the face at the side alone: the closed form answers, with no curve past the face.
#[test]
fn a_quartic_crossing_a_side_at_a_shallow_angle_is_cut_back_to_it() {
    let turn = Extent1d::new(0.0, 1.5 * TAU).unwrap();
    let m = Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
        PITCH,
        turn,
        None,
        res(),
    )
    .unwrap();
    let edge = Line::new(Point3::new(12.0, -8.0, 1.0), Vec3::new(0.0, 16.0, 0.0)).unwrap();
    let sweep = Sweep::new(&Curve::Line(edge), Extent1d::new(0.0, 1.0).unwrap(), m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let we = Extent2d::from_bounds(0.0, 0.0, 1.5 * TAU, 1.0).unwrap();
    let f = Frame::new(Point3::new(12.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let pe = Extent2d::from_bounds(-8.0, -1.0, 8.0, 1.0).unwrap();
    let p = Surface::Plane(Plane::new(f));
    for r in [
        intersect(&w, &we, &p, &pe, acc(), res()),
        intersect(&p, &pe, &w, &we, acc(), res()),
    ] {
        let x = curves(&r);
        assert!(
            x.iter().any(|c| matches!(c.curve, Curve::Line(_))
                && samples(c).all(|q| (q.z - 1.0).abs() < 1e-9)),
            "{x:?}"
        );
        for c in &x {
            for q in samples(c) {
                assert!(
                    q.y.abs() <= 8.0 + 1e-9 && q.z.abs() <= 1.0 + 1e-9,
                    "past the face: {q:?}"
                );
            }
        }
    }
}

/// The half disc of radius 1 about r 10 square to `z` (the 23570 ramp's upper wall: pitch
/// 0.5, the disc's centre at azimuth 220 degrees and height `5 / 18`, 0.78 turns), as a
/// meridian wall.
fn meridian_wall() -> (Surface, Extent2d) {
    let e = Vec3::new(-0.766_044_443_118_977_9, -0.642_787_609_686_539_5, 0.0);
    let f = Vec3::Z.cross(e);
    let centre = (e * 10.0).to_point() + Vec3::new(0.0, 0.0, DISC_HEIGHT);
    let angles = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
    let (_, _, source) = scx_surface::Generator::conic_arc(centre, e, f, angles).unwrap();
    let turn = Extent1d::new(0.0, TAU * 0.777_777_777_777_777_8).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, DISC_PITCH, turn, None, res()).unwrap();
    let sweep = Sweep::meridian(
        &source,
        source.domain(),
        e.normalized().unwrap(),
        2.5e-6,
        0.0,
        m,
    )
    .unwrap();
    let p = Procedural::new(sweep).unwrap();
    let we = p.net().domain();
    (Surface::Procedural(Arc::new(p)), we)
}

const DISC_PITCH: f64 = 0.5;
const DISC_HEIGHT: f64 = 0.305_555_555_555_555_6;

/// How far `q`, in the half-plane at its azimuth, is from the screwed disc's rim there: the
/// rim point at the angle `phi` on the disc (from its centre direction) stands at the radius
/// `|(10 + cos phi, sin phi)|`, turned `a = atan2(sin phi, 10 + cos phi)` about the axis,
/// so in the half-plane at the turn `theta` (`q`'s azimuth from the centre direction) at the
/// height `DISC_HEIGHT + lambda (theta - a)`; least over `phi` (samples, then golden section).
fn off_rim(q: Point3) -> f64 {
    let centre_azimuth = fmath::atan2(-0.642_787_609_686_539_5, -0.766_044_443_118_977_9);
    let r = fmath::hypot(q.x, q.y);
    let theta = (fmath::atan2(q.y, q.x) - centre_azimuth).rem_euclid(TAU);
    let lambda = DISC_PITCH / TAU;
    let gap = |phi: f64| {
        let (s, c) = fmath::sin_cos(phi);
        let (x, y) = (10.0 + c, s);
        let z = DISC_HEIGHT + lambda * (theta - fmath::atan2(y, x));
        fmath::hypot(r - fmath::hypot(x, y), q.z - z)
    };
    let n = 20_000;
    let step = TAU / f64::from(n);
    let best = (0..n)
        .map(|i| f64::from(i) * step)
        .min_by(|&a, &b| gap(a).total_cmp(&gap(b)))
        .unwrap();
    let (mut a, mut b) = (best - step, best + step);
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..200 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if gap(c) < gap(d) {
            b = d;
        } else {
            a = c;
        }
    }
    gap(0.5 * (a + b))
}

/// A plane through the axis cuts a meridian wall along its section placed at the plane's
/// turns, on the definition: at azimuth -60 degrees the section runs from the r 11 tip at
/// height `5 / 12` (the disc's centre height lifted by 80 degrees of turn); every point is on
/// the plane to rounding and on the screwed rim within its stated distance, and the wall's
/// pcurve lands on the definition within its gap.
#[test]
fn a_plane_through_the_axis_cuts_a_meridian_wall_along_its_placed_section() {
    let (w, we) = meridian_wall();
    let d = Vec3::new(0.5, -0.866_025_403_784_438_6, 0.0);
    let (p, pe) = plane([0.0, 0.0, 0.0], Vec3::Z.cross(d), d, 15.0);
    let r = intersect(&w, &we, &p, &pe, acc(), res());
    let x = curves(&r);
    let n = Vec3::Z.cross(d).normalized().unwrap().as_vec();
    let Surface::Procedural(wall) = &w else {
        unreachable!()
    };
    let mut tip = false;
    for c in &x {
        assert!(c.near.mm() > 0.0 && c.near.mm() < 1e-5, "{:?}", c.near);
        let on_wall = c.pcurves[0].as_ref().unwrap();
        for i in 0..=64 {
            let t = c.span.min() + c.span.length() * f64::from(i) / 64.0;
            let q = c.curve.point(t);
            assert!(q.to_vec().dot(n).abs() < 1e-12, "off the plane: {q:?}");
            assert!(
                off_rim(q) <= c.near.mm(),
                "off the rim by {}: {q:?}",
                off_rim(q)
            );
            let uv = on_wall.curve.point(t, scx_nurbs::Approach::Above).unwrap();
            let s = wall.point(scx_num::vector2d::Point2::new(uv[0], uv[1]));
            assert!(
                s.distance(q) <= on_wall.gap.mm(),
                "{} past {:?}",
                s.distance(q),
                on_wall.gap
            );
        }
        for end in [c.span.min(), c.span.max()] {
            let q = c.curve.point(end);
            tip |= (fmath::hypot(q.x, q.y) - 11.0).abs() < 1e-9 && (q.z - 5.0 / 12.0).abs() < 1e-9;
        }
    }
    assert!(tip, "{x:?}");
}

/// The rows a section reads are the net's first and last columns to the bit, with the line's
/// origin a long way down it, an axis far off and many turns: so how far they are off for that is
/// in the wall's own bound. The window's ends are read between them.
#[test]
fn the_rows_are_the_nets_own_edges() {
    let turn = Extent1d::new(0.3, 40.0 * TAU).unwrap();
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let m = Screw::new(Point3::new(-1e4, 2e3, 7.0), axis, PITCH, turn, None, res()).unwrap();
    let (o, d) = (Point3::new(5.1, -3e5, 0.2), Vec3::new(0.1, 0.9, -0.3));
    let range = Extent1d::new(333_333.3, 333_337.7).unwrap();
    let line = Curve::Line(Line::new(o, d).unwrap());
    let wall = Procedural::new(Sweep::new(&line, range, m.clone()).unwrap()).unwrap();
    let ruled = Ruled::new(o, d, range);
    let rows = ruled.rows(&m).unwrap();
    let (points, weights) = (wall.net().points(), wall.net().weights().unwrap());
    for (k, row) in rows.iter().enumerate() {
        let column: Vec<[f64; 3]> = points.rows().map(|r| r[k]).collect();
        let heavy: Vec<f64> = weights.rows().map(|r| r[k]).collect();
        assert_eq!(row.points(), column);
        assert_eq!(row.weights().unwrap(), heavy);
    }
    assert_eq!(
        (ruled.place(range.min()), ruled.place(range.max())),
        (0.0, 1.0)
    );
}
