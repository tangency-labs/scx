// Written for solidcorex. Apache-2.0.
//! A screw-swept flank cut by a cone on the screw's axis ([`super::screw_plane`], "A cone on
//! the screw's axis", row PF2616), checked against the definitions: the flank is the line
//! `(5 + v, 0, v / 2)`, `v` in `[0, 1]`, screwed about `z` at pitch 2 through two turns, so a
//! point lies on it where turned back by the angle `theta` its height and radius give it lands
//! on the line; the cone is `rho = 7 - h` about `z`. They meet where
//! `5 + v = 7 - v / 2 - theta / pi`: one curve, from `(v, theta) = (1, pi / 2)` to
//! `(0, 2 pi)`.

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cone, Procedural, Screw, Surface, Sweep};

use super::{Intersection, IntersectionCurve, intersect};

const PITCH: f64 = 2.0;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    [a, a]
}

/// The flank `(5 + v, 0, v / 2)` screwed about `z` at pitch 2 through two turns.
fn flank() -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, PITCH, turn, None, res()).unwrap();
    let line = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.5)).unwrap();
    let sweep = Sweep::new(&Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (w, Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap())
}

/// The flank's window over `x - 5` in `[0, 1]`, on a wall that runs over `x - 5` in `whole`, its
/// line stated from the point at `from`: the line `(5 + x, off, x / 2)`.
fn part_of_flank(from: f64, whole: [f64; 2], off: f64) -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, PITCH, turn, None, res()).unwrap();
    let d = Vec3::new(1.0, 0.0, 0.5);
    let line = Line::new(Point3::new(5.0, off, 0.0) + d * from, d).unwrap();
    let range = Extent1d::new(whole[0] - from, whole[1] - from).unwrap();
    let sweep = Sweep::new(&Curve::Line(line), range, m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let over = Extent2d::from_bounds(0.0, -from, 2.0 * TAU, 1.0 - from).unwrap();
    (w, over)
}

/// The cone of radius `r` at `o` on the axis `z`, narrowing at 45 degrees as `h` grows, a
/// whole turn over the heights `[0, 3]`.
fn cone(o: [f64; 3], z: Vec3, r: f64) -> (Surface, Extent2d) {
    let x = if z.cross(Vec3::X).length() > 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let c = Cone::new(f, Length::from_mm(r), -PI / 4.0, Sense::Forward).unwrap();
    (
        Surface::Cone(c),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 3.0).unwrap(),
    )
}

fn curves(r: &Closed<Intersection>) -> Vec<IntersectionCurve> {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, .. }) => curves.clone(),
        other => panic!("{other:?}"),
    }
}

/// How far `p` is from the definition's flank: turned back by `theta`, the point against the
/// line's point at the same radius lifted `theta / pi`, least over `theta` near each turn of
/// its own angle (golden section, to rounding).
fn off_flank(p: Point3) -> f64 {
    off_flank_beside(p, 0.0)
}

/// As [`off_flank`], of the line `off` beside the half plane through the axis.
fn off_flank_beside(p: Point3, off: f64) -> f64 {
    let gap = |theta: f64| {
        let (s, c) = fmath::sin_cos(theta);
        let (x, y) = (p.x * c + p.y * s, p.y * c - p.x * s);
        let v = x - 5.0;
        fmath::hypot(y - off, p.z - v / 2.0 - PITCH * theta / TAU)
    };
    let own = fmath::atan2(p.y, p.x) - off / 5.5;
    (-1..=3)
        .map(|k| {
            let mid = own + TAU * f64::from(k);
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
        })
        .fold(f64::INFINITY, f64::min)
}

/// How far `p` is from the cone `rho = 7 - h` about `z`, in its half plane (its distance).
fn off_cone(p: Point3) -> f64 {
    (fmath::hypot(p.x, p.y) - (7.0 - p.z)).abs() / 2.0_f64.sqrt()
}

fn samples(c: &IntersectionCurve) -> impl Iterator<Item = Point3> + '_ {
    (0..=64).map(|i| {
        c.curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0)
    })
}

/// One curve from the flank's outer row to its inner one (radius 6 at height 1, radius 5 at
/// height 2, three quarters of a turn on), every point on the cone to rounding and on the
/// flank's definition within the net's bound.
#[test]
fn a_cone_on_the_axis_meets_a_screwed_flank_along_one_curve() {
    let (w, we) = flank();
    let (c, ce) = cone([0.0; 3], Vec3::Z, 7.0);
    let r = intersect(&w, &we, &c, &ce, acc(), res());
    let x = curves(&r);
    assert_eq!(x.len(), 1, "{x:?}");
    let pts: Vec<Point3> = samples(&x[0]).collect();
    for &q in &pts {
        assert!(off_cone(q) < 1e-9, "off the cone by {}: {q:?}", off_cone(q));
        assert!(
            off_flank(q) < 1e-5,
            "off the flank by {}: {q:?}",
            off_flank(q)
        );
    }
    let mut ends = [pts[0], pts[pts.len() - 1]];
    ends.sort_by(|a, b| a.z.total_cmp(&b.z));
    let rho = |p: Point3| fmath::hypot(p.x, p.y);
    assert!((rho(ends[0]) - 6.0).abs() < 1e-9 && (ends[0].z - 1.0).abs() < 1e-9);
    assert!((rho(ends[1]) - 5.0).abs() < 1e-9 && (ends[1].z - 2.0).abs() < 1e-9);
}

/// The cone first: the same curve run the other way (along `n_cone x n_flank`).
#[test]
fn the_cone_first_runs_the_curve_the_other_way() {
    let (w, we) = flank();
    let (c, ce) = cone([0.0; 3], Vec3::Z, 7.0);
    let ab = curves(&intersect(&w, &we, &c, &ce, acc(), res()));
    let ba = curves(&intersect(&c, &ce, &w, &we, acc(), res()));
    assert_eq!((ab.len(), ba.len()), (1, 1));
    let start = |c: &IntersectionCurve| c.curve.point(c.span.min());
    let end = |c: &IntersectionCurve| c.curve.point(c.span.max());
    assert!(start(&ab[0]).distance(end(&ba[0])) < 1e-9);
    assert!(end(&ab[0]).distance(start(&ba[0])) < 1e-9);
}

/// The flank's window on a wall over `whole`, stated from `from`, is cut by the cone
/// `rho = 6.93 - h` as the same wall given over the window alone, for both orders of the pair:
/// one curve, at every point within `near` of the cone and on the flank's definition within the
/// net's bound.
fn cut_as_the_window_alone(from: f64, whole: [f64; 2], off: f64, near: f64) {
    let (c, ce) = cone([0.0; 3], Vec3::Z, 6.93);
    let both = |(w, we): (Surface, Extent2d)| {
        [
            intersect(&w, &we, &c, &ce, acc(), res()),
            intersect(&c, &ce, &w, &we, acc(), res()),
        ]
        .map(|r| curves(&r))
    };
    let alone = both(part_of_flank(0.0, [0.0, 1.0], off));
    let part = both(part_of_flank(from, whole, off));
    for (x, y) in part.iter().zip(&alone) {
        assert_eq!((x.len(), y.len()), (1, 1), "{x:?} {y:?}");
        for (p, q) in samples(&x[0]).zip(samples(&y[0])) {
            assert!(p.distance(q) < 1e-9, "{p:?} against {q:?}");
            let cone = (fmath::hypot(p.x, p.y) - (6.93 - p.z)).abs() / 2.0_f64.sqrt();
            let flank = off_flank_beside(p, off);
            assert!(
                cone < near && flank < 1e-5,
                "{cone:e} off the cone, {flank:e} off the flank: {p:?}"
            );
        }
    }
}

/// The wall's range starts on the screw's axis, five millimetres before the window.
#[test]
fn a_window_of_a_flank_that_starts_on_the_axis_is_cut_as_the_window_alone() {
    cut_as_the_window_alone(0.0, [-5.0, 1.0], 0.0, 1e-9);
}

/// The wall's range starts beyond the axis and passes through it before the window.
#[test]
fn a_window_of_a_flank_that_starts_beyond_the_axis_is_cut_as_the_window_alone() {
    cut_as_the_window_alone(0.0, [-6.5, 1.0], 0.0, 1e-9);
}

/// The line is stated from its point on the axis, the wall is the window alone.
#[test]
fn a_flank_stated_from_the_axis_is_cut_as_one_stated_from_its_end() {
    cut_as_the_window_alone(-5.0, [0.0, 1.0], 0.0, 1e-9);
}

/// The line is stated from its point on the axis and the wall starts there.
#[test]
fn a_window_of_a_flank_stated_from_the_axis_on_is_cut_as_the_window_alone() {
    cut_as_the_window_alone(-5.0, [-5.0, 1.0], 0.0, 1e-9);
}

/// A line beside the half plane through the axis, which it passes at a twentieth of a millimetre:
/// its distance from the axis bends by up to `(1/2 * 0.05 / 5.5)^2 / (2 * 5)` over the window, and
/// the curve stands no farther than that from the cone.
#[test]
fn a_window_of_a_flank_that_passes_the_axis_closely_is_cut_within_its_bend() {
    cut_as_the_window_alone(0.0, [-6.5, 1.0], 0.05, 2.1e-6);
}

/// A cone wide of the flank (radius at least 15.5 over its heights, the flank's at most 6
/// below height 4.5) meets it nowhere, decided from the rows.
#[test]
fn a_cone_wide_of_the_flank_meets_it_nowhere() {
    let (w, we) = flank();
    let (c, ce) = cone([0.0; 3], Vec3::Z, 20.0);
    let r = intersect(&w, &we, &c, &ce, acc(), res());
    assert!(matches!(r.as_solved(), Some(Intersection::Empty)), "{r:?}");
}

/// A cone whose axis is not the screw's is not this closed form's: the general way.
#[test]
fn a_cone_off_the_axis_goes_the_general_way() {
    let (w, we) = flank();
    let (c, ce) = cone([0.01, 0.0, 0.0], Vec3::Z, 7.0);
    let r = intersect(&w, &we, &c, &ce, acc(), res());
    assert!(r.as_solved().is_none(), "{r:?}");
}

/// The curve on a wedge of the cone, its uv `u` over `[u0, u1]`: one curve, every point on
/// both definitions and within the wedge's angles (STEP's `u`, to rounding), its ends at the
/// wedge's ends or, past them, the whole curve's own (the turns `ends`, `None` for the
/// wedge's). An end of the curve's own lies on the net, which leads or lags the definition's
/// turn there by up to its bound over the flank's lift: within a hundred-thousandth of a turn.
fn on_wedge([u0, u1]: [f64; 2], ends: [Option<f64>; 2]) {
    let (w, we) = flank();
    let (c, _) = cone([0.0; 3], Vec3::Z, 7.0);
    let Surface::Cone(k) = &c else { unreachable!() };
    let angle = |u: f64| k.to_step(Point2::new(u, 0.0)).x / TAU;
    let [a0, a1] = [angle(u0), angle(u1)];
    let ce = Extent2d::from_bounds(u0, 0.0, u1, 3.0).unwrap();
    let x = curves(&intersect(&w, &we, &c, &ce, acc(), res()));
    assert_eq!(x.len(), 1, "{x:?}");
    let pts: Vec<Point3> = samples(&x[0]).collect();
    // The angle from the cone's `x` (the frame's `x` is `X`), in `[0, 1)` turns.
    let turn = |p: Point3| fmath::atan2(p.y, p.x).rem_euclid(TAU) / TAU;
    for &q in &pts {
        assert!(off_cone(q) < 1e-9 && off_flank(q) < 1e-5, "{q:?}");
        let t = turn(q);
        assert!(
            t >= a0 - 1e-9 && t <= a1 + 1e-9,
            "{t} past [{a0}, {a1}]: {q:?}"
        );
    }
    let mut got = [turn(pts[0]), turn(pts[pts.len() - 1])];
    got.sort_by(f64::total_cmp);
    for (g, (want, wedge)) in got.iter().zip(ends.iter().zip([a0, a1])) {
        let (want, within) = want.map_or((wedge, 1e-9), |t| (t, 1e-5));
        assert!((g - want).abs() < within, "{got:?} against [{a0}, {a1}]");
    }
}

/// A wedge of less than half a turn (both its half planes clip): the curve between its ends.
#[test]
fn a_narrow_wedge_of_the_cone_holds_the_curve_between_its_ends() {
    on_wedge([0.3, 0.45], [None, None]);
}

/// A wedge of three quarters of a turn (either half plane holds): the curve from its own
/// end at a quarter turn to the wedge's end.
#[test]
fn a_wide_wedge_of_the_cone_holds_the_curve_to_its_end() {
    on_wedge([0.0, 0.75], [Some(0.25), None]);
}
