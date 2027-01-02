// Written for solidcorex. Apache-2.0.
//! A screw-swept flank whose line is stated far from where the wall lies: by a direction of
//! almost no length, or by an origin far down the line. It is the same flank,
//! `(5 + x, 0, x / 2)` for `x` from 0 to 1, screwed about `z` at pitch 2 through two turns, so
//! each section ([`super::screw_plane`], [`super::screw_cross`]) has as many curves as that
//! flank's stated over `[0, 1]`, all of them on it and on what cuts it, with the wall's own
//! parameters along them.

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
use scx_nurbs::Approach;
use scx_surface::{Cone, Cylinder, Definition, Motion, Plane, Procedural, Screw, Surface, Sweep};

use super::{Intersection, IntersectionCurve, intersect};

const TOL: f64 = 1e-5;
const PITCH: f64 = 2.0;

/// The flank with its line stated as `per` mm of `x` to one of `v`, `x = 0` at `v = from`.
#[derive(Clone, Copy, Debug)]
struct Stated {
    per: f64,
    from: f64,
}

const PLAIN: Stated = Stated {
    per: 1.0,
    from: 0.0,
};

/// The stated lines: a direction of almost no length, and an origin a kilometre away, either way.
const FAR: [Stated; 3] = [
    Stated {
        per: 1e-11,
        from: 0.0,
    },
    Stated {
        per: 1.0,
        from: 1_234_567.89,
    },
    Stated {
        per: 1.0,
        from: -1e6,
    },
];

/// What cuts the flank, with how far a point is from it.
struct Cut {
    name: &'static str,
    surface: Surface,
    over: Extent2d,
    off: fn(Point3) -> f64,
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(TOL)).unwrap()
}

/// The wall over `x` in `[lo, hi]`, of one that runs over `x` in `whole`.
fn flank(s: Stated, whole: [f64; 2], [lo, hi]: [f64; 2]) -> (Arc<Procedural>, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, PITCH, turn, None, res()).unwrap();
    let d = Vec3::new(1.0, 0.0, 0.5) * s.per;
    let line = Line::new(Point3::new(5.0, 0.0, 0.0) - d * s.from, d).unwrap();
    let v = |x: f64| s.from + x / s.per;
    let range = Extent1d::new(v(whole[0]), v(whole[1])).unwrap();
    let wall = Procedural::new(Sweep::new(&Curve::Line(line), range, m).unwrap()).unwrap();
    let over = Extent2d::from_bounds(0.0, v(lo), 2.0 * TAU, v(hi)).unwrap();
    (Arc::new(wall), over)
}

/// A cylinder crossing the axis, a plane beside it, one through it (whole rulings) and a cone
/// on it.
fn cuts() -> [Cut; 4] {
    let plane = |y: f64| {
        let f = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Y, Vec3::X).unwrap();
        Surface::Plane(Plane::new(f))
    };
    let whole = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
    let f = Frame::new(Point3::new(-10.0, 0.0, -17.75), Vec3::X, Vec3::Y).unwrap();
    let cylinder = Cylinder::new(f, Length::from_mm(20.0), Sense::Forward).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cone = Cone::new(f, Length::from_mm(7.0), -PI / 4.0, Sense::Forward).unwrap();
    [
        Cut {
            name: "cylinder",
            surface: Surface::Cylinder(cylinder),
            over: Extent2d::from_bounds(0.0, 0.0, TAU * 20.0, 20.0).unwrap(),
            off: |p| (fmath::hypot(p.y, p.z + 17.75) - 20.0).abs(),
        },
        Cut {
            name: "plane",
            surface: plane(2.0),
            over: whole,
            off: |p| (p.y - 2.0).abs(),
        },
        Cut {
            name: "plane through the axis",
            surface: plane(0.0),
            over: whole,
            off: |p| p.y.abs(),
        },
        Cut {
            name: "cone",
            surface: Surface::Cone(cone),
            over: Extent2d::from_bounds(0.0, 0.0, 1.0, 3.0).unwrap(),
            off: |p| (fmath::hypot(p.x, p.y) + p.z - 7.0).abs() / 2.0_f64.sqrt(),
        },
    ]
}

/// How far `p` is from the exact flank, whatever its line is stated by: turned back by
/// `theta`, the point against the line's point at the same radius lifted `theta / pi`, least
/// over `theta` near each turn of its own angle (golden section, to rounding).
fn off_flank(p: Point3) -> f64 {
    let gap = |theta: f64| {
        let (s, c) = fmath::sin_cos(theta);
        let (x, y) = (p.x * c + p.y * s, p.y * c - p.x * s);
        fmath::hypot(y, p.z - (x - 5.0) / 2.0 - PITCH * theta / TAU)
    };
    let own = fmath::atan2(p.y, p.x);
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

/// At least how far `p`, 4.9 mm and more from the axis, is from the exact flank: the height over
/// it, by the most that height changes in a millimetre there, `sqrt(1 + 1/4 + 1 / (4.9 pi)^2)`.
fn off_flank_at_least(p: Point3) -> f64 {
    let rise = p.z - (fmath::hypot(p.x, p.y) - 5.0) / 2.0 - fmath::atan2(p.y, p.x) / PI;
    (rise - PITCH * (rise / PITCH).round()).abs() / 1.13
}

/// The curve states one distance, from the two surfaces alone, and that holds both.
fn states_both(c: &IntersectionCurve, cut: &Cut) {
    let near = c.near.mm();
    assert_eq!(c.on_surfaces, Some(c.near), "{}", cut.name);
    assert!(near > 0.0 && near <= TOL, "{}: {near:e}", cut.name);
    for i in 0..=128 {
        let t = c.span.min() + c.span.length() * f64::from(i) / 128.0;
        let p = c.curve.point(t);
        let (flank, other) = (off_flank_at_least(p), (cut.off)(p));
        assert!(
            flank <= near && other <= near,
            "{}: {flank:e} off the flank, {other:e} off the cut, {near:e} stated",
            cut.name
        );
    }
}

/// The section of the flank stated by `s`, over `x` in `over`, by `cut`: how many curves, each
/// checked against the exact faces.
fn checked(s: Stated, over: [f64; 2], cut: &Cut) -> usize {
    checked_part(s, [0.0, 1.0], over, cut)
}

/// As [`checked`], of a wall that runs over `x` in `whole`.
fn checked_part(s: Stated, whole: [f64; 2], over: [f64; 2], cut: &Cut) -> usize {
    let (wall, we) = flank(s, whole, over);
    let a = Accuracy::new(Length::from_mm(TOL)).unwrap();
    let w = Surface::Procedural(wall.clone());
    let got = intersect(&w, &we, &cut.surface, &cut.over, [a, a], res());
    let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
        panic!("{s:?} {over:?} {}: {got:?}", cut.name);
    };
    let turned = intersect(&cut.surface, &cut.over, &w, &we, [a, a], res());
    let Some(Intersection::Pieces { curves: other, .. }) = turned.as_solved() else {
        panic!("{s:?} {over:?} {}, wall second: {turned:?}", cut.name);
    };
    assert_eq!(curves.len(), other.len(), "{s:?} {over:?} {}", cut.name);
    for c in curves.iter().chain(other) {
        states_both(c, cut);
    }
    for c in curves {
        for i in 0..=64 {
            let t = c.span.min() + c.span.length() * f64::from(i) / 64.0;
            let p = c.curve.point(t);
            let (flank, other) = (off_flank(p), (cut.off)(p));
            assert!(
                flank < TOL && other < TOL,
                "{s:?} {over:?} {}: {flank:e} off the flank, {other:e} off the cut",
                cut.name
            );
            // what it states as its place on the wall is the wall's own `v`
            if let Some(on) = &c.pcurves[0] {
                let uv = on.curve.point(t, Approach::Above).unwrap();
                let off = wall.point(Point2::new(uv[0], uv[1])).distance(p);
                assert!(
                    off < TOL,
                    "{s:?} {over:?} {}: {off:e} off its place {uv:?}",
                    cut.name
                );
            }
        }
    }
    curves.len()
}

fn as_the_plain_one(stated: &[Stated]) {
    for cut in &cuts() {
        for over in [[0.0, 1.0], [0.25, 0.75]] {
            let plain = checked(PLAIN, over, cut);
            assert!(plain > 0);
            for &s in stated {
                assert_eq!(checked(s, over, cut), plain, "{s:?} {over:?} {}", cut.name);
            }
        }
    }
}

#[test]
fn a_flank_whose_line_has_almost_no_length_is_cut_where_it_lies() {
    as_the_plain_one(&FAR[..1]);
}

#[test]
fn a_flank_whose_line_starts_far_away_is_cut_where_it_lies() {
    as_the_plain_one(&FAR[1..]);
}

/// A millimetre of a wall a hundred metres long: what the cylinder's section allows for the
/// rounding goes by the part asked for, not by the square of the wall's length.
#[test]
fn a_short_part_of_a_long_flank_is_cut_by_a_cylinder_as_the_part_alone() {
    let [cylinder, ..] = cuts();
    for whole in [[-3e4, 1.0], [-1e5, 1.0]] {
        for over in [[0.0, 1.0], [0.25, 0.75]] {
            let alone = checked(PLAIN, over, &cylinder);
            assert!(alone > 0);
            let part = checked_part(PLAIN, whole, over, &cylinder);
            assert_eq!(part, alone, "{whole:?} {over:?}");
        }
    }
}

/// The same millimetre, cut by the cylinder stated 40 m long: how far that runs on says nothing
/// about the rounding beside the flank, and the section stays.
#[test]
fn a_short_part_of_a_long_flank_is_cut_by_a_long_cylinder_alike() {
    let [short, ..] = cuts();
    let f = Frame::new(Point3::new(-2e4, 0.0, -17.75), Vec3::X, Vec3::Y).unwrap();
    let long = Cut {
        name: "long cylinder",
        surface: Surface::Cylinder(
            Cylinder::new(f, Length::from_mm(20.0), Sense::Forward).unwrap(),
        ),
        over: Extent2d::from_bounds(0.0, 0.0, TAU * 20.0, 4e4).unwrap(),
        off: short.off,
    };
    for whole in [[0.0, 1.0], [-3e4, 1.0], [-1e5, 1.0]] {
        for over in [[0.0, 1.0], [0.25, 0.75]] {
            let alone = checked(PLAIN, over, &short);
            let part = checked_part(PLAIN, whole, over, &long);
            assert_eq!(part, alone, "{whole:?} {over:?}");
        }
    }
}

/// A line that passes the axis at a small distance: its profile bends off the straight one the
/// cone's section is made with, by up to `0.0085^2 / 10` mm of radius over the millimetre, and the curve
/// says so, from either side.
#[test]
fn a_bent_flanks_cut_by_a_cone_states_how_far_off_the_cone_it_is() {
    let [.., cone] = cuts();
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, PITCH, turn, None, res()).unwrap();
    let line = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.017, 0.5)).unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let wall = Procedural::new(Sweep::new(&Curve::Line(line), range, m).unwrap()).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap();
    let w = Surface::Procedural(Arc::new(wall));
    let a = Accuracy::new(Length::from_mm(TOL)).unwrap();
    for got in [
        intersect(&w, &over, &cone.surface, &cone.over, [a, a], res()),
        intersect(&cone.surface, &cone.over, &w, &over, [a, a], res()),
    ] {
        let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
            panic!("{got:?}");
        };
        assert_eq!(curves.len(), 1);
        for c in curves {
            assert_eq!(c.on_surfaces, Some(c.near));
            let most = (0..=512)
                .map(|i| c.span.min() + c.span.length() * f64::from(i) / 512.0)
                .map(|t| (cone.off)(c.curve.point(t)))
                .fold(0.0, f64::max);
            assert!(
                most > 4e-6 && most <= c.near.mm() && c.near.mm() <= TOL,
                "{most:e} off the cone, {:?} stated",
                c.near
            );
        }
    }
}

/// Planes nearly through the axis come near a ruling of the flank, where the section's weight
/// is small and its rounding grows: each pcurve stays within the gap it states, whichever side is
/// asked first.
#[test]
fn a_plane_beside_a_ruling_states_its_pcurves_gaps() {
    let a = Accuracy::new(Length::from_mm(TOL)).unwrap();
    for (stated, turns) in [(PLAIN, 24), (FAR[0], 24)] {
        let (wall, we) = flank(stated, [0.0, 1.0], [0.0, 1.0]);
        let w = Surface::Procedural(wall.clone());
        let angles = (0..turns).map(|i| 0.1 + f64::from(i) * TAU / f64::from(turns));
        for angle in [2.43428].into_iter().chain(angles) {
            for off in [7e-5, 1e-3, -2e-2] {
                let (s, c) = fmath::sin_cos(angle);
                let n = Vec3::new(-s, c, 0.0);
                let f = Frame::new(Point3::ORIGIN + n * off, n, Vec3::new(c, s, 0.0)).unwrap();
                let plane = Surface::Plane(Plane::new(f));
                let pe = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
                for wall_first in [true, false] {
                    let got = if wall_first {
                        intersect(&w, &we, &plane, &pe, [a, a], res())
                    } else {
                        intersect(&plane, &pe, &w, &we, [a, a], res())
                    };
                    let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                        assert!(angle != 2.43428 || off != 7e-5, "{stated:?}: {got:?}");
                        continue;
                    };
                    for k in curves {
                        assert_eq!(k.on_surfaces, Some(k.near));
                        let sides = [(&w, 0), (&plane, 1)];
                        for (surface, i) in sides {
                            let i = if wall_first { i } else { 1 - i };
                            let on = k.pcurves[i].as_ref().unwrap();
                            for j in 0..=128 {
                                let t = k.span.min() + k.span.length() * f64::from(j) / 128.0;
                                let p = k.curve.point(t);
                                let uv = on.curve.point(t, Approach::Above).unwrap();
                                let gap = surface.point(Point2::new(uv[0], uv[1])).distance(p);
                                assert!(
                                    gap <= on.gap.mm() && on.gap <= k.near,
                                    "{stated:?} {angle} {off:e} side {i}: {gap:e}, {:?} stated",
                                    on.gap
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

/// A plane's section says how far the true one is: on each ruling the true section is where the
/// exact wall's ruling at the same turn meets the plane. Level, leaning, and beside the axis.
#[test]
fn a_planes_cut_states_how_far_the_true_section_is() {
    let a = Accuracy::new(Length::from_mm(TOL)).unwrap();
    for stated in [PLAIN, FAR[0]] {
        let (wall, we) = flank(stated, [0.0, 1.0], [0.0, 1.0]);
        let Definition::Sweep(sweep) = wall.definition() else {
            panic!("no sweep");
        };
        let Motion::Screw(m) = sweep.motion() else {
            panic!("no screw");
        };
        let w = Surface::Procedural(wall.clone());
        let whole = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
        // the plane's lean off level; the most its distance to the true section must come to,
        // against the distance to the surfaces
        for (lean, farther) in [(0.0, 1.5), (0.1, 1.5), (-0.3, 1.5), (0.5, 0.0), (1.4, 0.0)] {
            let (s, c) = fmath::sin_cos(lean);
            let n = Vec3::new(0.0, s, c);
            let at = Point3::new(0.0, 0.0, 2.25);
            let plane = Plane::new(Frame::new(at, n, Vec3::X).unwrap());
            let cutter = Surface::Plane(plane);
            for first in [true, false] {
                let got = if first {
                    intersect(&w, &we, &cutter, &whole, [a, a], res())
                } else {
                    intersect(&cutter, &whole, &w, &we, [a, a], res())
                };
                let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                    panic!("{lean}: {got:?}");
                };
                assert!(!curves.is_empty());
                let (mut most, mut told) = (0.0_f64, 0);
                for curve in curves {
                    let on = curve.pcurves[usize::from(!first)].as_ref().unwrap();
                    let Some(stated) = curve.to_branch else {
                        continue;
                    };
                    told += 1;
                    for i in 0..=256 {
                        let t = curve.span.min() + curve.span.length() * f64::from(i) / 256.0;
                        let p = curve.curve.point(t);
                        let u = on.curve.point(t, Approach::Above).unwrap()[0];
                        let theta = m.turn_at(u);
                        let (s, c) = fmath::sin_cos(theta);
                        let ruling = |x: f64| {
                            Point3::new((5.0 + x) * c, (5.0 + x) * s, 0.5 * x + theta / PI)
                        };
                        let (q0, q1) = ((ruling(0.0) - at).dot(n), (ruling(1.0) - at).dot(n));
                        let off = ruling(q0 / (q0 - q1)).distance(p);
                        assert!(
                            off <= stated.mm(),
                            "{lean}: {off:e} off the true section, {stated:?} stated"
                        );
                        most = most.max(off / curve.near.mm());
                    }
                }
                assert!(told > 0, "{lean}: no curve states it");
                assert!(most >= farther, "{lean}: {most} of the surfaces' distance");
            }
        }
    }
}
