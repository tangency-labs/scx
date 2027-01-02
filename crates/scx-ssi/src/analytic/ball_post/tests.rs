// Written for solidcorex. Apache-2.0.
//! A ball and a post a hair off touching inside it, against the two walls' plain distances.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_curve::Circle;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Sphere, Surface};

use super::beside;
use super::turns_openly;
use crate::analytic::{Intersection, IntersectionCurve, intersect, seam_crossings};

const TOL: f64 = 1e-5;

/// The ball of radius `big` about `o`, and the post of radius `r` along `z` that stands `gap`
/// past touching it from inside, `turn` round the ball, its seam `seam` round itself.
fn pair(
    o: Point3,
    z: Vec3,
    [big, r, gap]: [f64; 3],
    [turn, seam]: [f64; 2],
) -> [(Surface, Extent2d); 2] {
    let side = if z.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let place = Frame::new(o, z, side).unwrap();
    let around = |a: f64| {
        let (s, c) = fmath::sin_cos(a);
        *place.x() * c + *place.y() * s
    };
    let ball = Sphere::new(place, Length::from_mm(big), Sense::Forward).unwrap();
    let foot = o + around(turn) * (big - r + gap);
    let post = Cylinder::new(
        Frame::new(foot, z, around(seam)).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let (lo, hi) = (
        post.from_step(Point2::new(0.0, -1.5 * big)),
        post.from_step(Point2::new(TAU, 1.5 * big)),
    );
    let h = core::f64::consts::FRAC_PI_2;
    let (from, to) = (
        ball.from_step(Point2::new(0.0, -h)),
        ball.from_step(Point2::new(TAU, h)),
    );
    let whole = Extent2d::from_bounds(from.x, from.y, to.x, to.y).unwrap();
    [
        (Surface::Sphere(ball), whole),
        (
            Surface::Cylinder(post),
            Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
        ),
    ]
}

fn curves(tag: &str, [(a, ae), (b, be)]: &[(Surface, Extent2d); 2]) -> Vec<IntersectionCurve> {
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    match intersect(a, ae, b, be, [Accuracy::ZERO; 2], res) {
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty(), "{tag}: {points:?}");
            curves
        }
        other => panic!("{tag}: {other:?}"),
    }
}

/// How far `p` is from the walls' section: least steps to both walls until they end.
fn from_section([(a, _), (b, _)]: &[(Surface, Extent2d); 2], p: Point3) -> f64 {
    let (Surface::Sphere(a), Surface::Cylinder(b)) = (a, b) else {
        panic!("a ball and a post")
    };
    let mut q = p;
    for _ in 0..12 {
        let u = q - a.frame().origin();
        let (fa, na) = (u.length() - a.radius().mm(), u / u.length());
        let (z, v) = (*b.frame().z(), q - b.frame().origin());
        let v = v - z * v.dot(z);
        let (fb, nb) = (v.length() - b.radius().mm(), v / v.length());
        let (m, l) = ((na + nb) * 0.5, (na - nb) * 0.5);
        let (mm, ll, ml) = (m.dot(m), l.dot(l), m.dot(l));
        let (fm, fl) = ((fa + fb) * 0.5, (fa - fb) * 0.5);
        let det = mm * ll - ml * ml;
        q = q - m * ((fm * ll - fl * ml) / det) - l * ((fl * mm - fm * ml) / det);
    }
    p.distance(q)
}

/// The ball's outward normal across the post's at `p`.
fn across([(a, _), (b, _)]: &[(Surface, Extent2d); 2], p: Point3) -> Vec3 {
    let (Surface::Sphere(a), Surface::Cylinder(b)) = (a, b) else {
        panic!("a ball and a post")
    };
    let (z, v) = (*b.frame().z(), p - b.frame().origin());
    (p - a.frame().origin()).cross(v - z * v.dot(z))
}

/// Two loops where the post stands inside the touch and one where it is through the wall, at any
/// seam, size and place, each within what it states of the true section, along `n_a x n_b`.
#[test]
fn a_ball_and_a_post_a_hair_off_touching_have_their_own_branches() {
    let far = Point3::new(300.0, -200.0, 100.0);
    let lean = Vec3::new(0.48, 0.6, 0.64);
    for (o, z) in [(Point3::ORIGIN, Vec3::Z), (far, lean)] {
        for (big, r) in [
            (10.0, 5.0),
            (10.0, 2.0),
            (10.0, 8.0),
            (0.1, 0.05),
            (1e4, 5e3),
        ] {
            for gap in [-1e-5, -1e-6, 1e-6, 1e-5] {
                for seam in [0.0, 0.6131, 2.5, 5.5] {
                    let tag = format!("R {big} r {r} gap {gap:e} seam {seam} at {o:?}");
                    let walls = pair(o, z, [big, r, gap], [0.7, seam]);
                    let found = curves(&tag, &walls);
                    assert_eq!(found.len(), if gap < 0.0 { 2 } else { 1 }, "{tag}");
                    for c in &found {
                        let (t0, t1) = (c.span.min(), c.span.max());
                        let ends = c.curve.point(t0).distance(c.curve.point(t1));
                        assert_eq!(ends, 0.0, "{tag}: open");
                        assert!(c.near.mm() <= TOL / 16.0, "{tag}: {:?}", c.near);
                        // A quarter of the way round, well off the touch.
                        let t = t0 + 0.2 * (t1 - t0);
                        let step = 1e-4 * (t1 - t0);
                        let (p, on) = (c.curve.point(t), c.curve.point(t + step));
                        assert!(across(&walls, p).dot(on - p) > 0.0, "{tag}: backwards");
                        for i in 0..=2000 {
                            let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 2000.0);
                            let off = from_section(&walls, p);
                            assert!(off <= c.near.mm() * 1.001 + 1e-15 * big, "{tag}: {off:e}");
                        }
                    }
                }
            }
        }
    }
}

/// Both sides of the ruling that touches are entered: the branches pass it at the distance the
/// two walls themselves give, `sqrt(-g (R + d + r))` along the post or across it.
#[test]
fn the_branches_pass_the_touch_where_the_walls_say() {
    let (big, r) = (10.0, 5.0);
    for gap in [-1e-5, 1e-5] {
        let walls = pair(Point3::ORIGIN, Vec3::Z, [big, r, gap], [0.0, 1.0]);
        let node = Point3::new(big + gap, 0.0, 0.0);
        let least = curves("pass", &walls)
            .iter()
            .flat_map(|c| {
                let (t0, t1) = (c.span.min(), c.span.max());
                (0..=400_000).map(move |i: i32| {
                    let t = t0 + (t1 - t0) * f64::from(i) / 400_000.0;
                    c.curve.point(t).distance(node)
                })
            })
            .fold(f64::INFINITY, f64::min);
        // `F = -g (R + d + r)`, over `d / r` = 1 across the post: `d` is `r` to the gap here.
        let want = (gap.abs() * (2.0 * big + gap)).sqrt();
        assert!(
            (least - want).abs() < 1e-4 * want,
            "{gap:e}: {least:e} {want:e}"
        );
    }
}

/// A great circle through the touch crosses the post at the two places the walls give, whichever
/// way it leans from the post, where the section crosses it; and nowhere else beside the touch.
#[test]
fn a_seam_through_the_touch_is_cut_where_the_section_crosses_it() {
    for (big, r) in [(10.0, 5.0), (10.0, 3.0), (0.1, 0.05), (1e4, 5e3)] {
        for gap in [-1e-5_f64, 1e-5] {
            let d = big - r + gap;
            let ball = Sphere::new(Frame::WORLD, Length::from_mm(big), Sense::Forward).unwrap();
            let post = Cylinder::new(
                Frame::new(Point3::new(d, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
                Length::from_mm(r),
                Sense::Forward,
            )
            .unwrap();
            for lean in [0.0, 0.3, 1.2, 0.5 * PI] {
                let (sin, cos) = fmath::sin_cos(lean);
                // The circle starts opposite the touch and passes it half a turn on.
                let normal = Vec3::new(0.0, cos, -sin);
                let frame = Frame::new(Point3::ORIGIN, normal, -Vec3::X).unwrap();
                let c = Circle::new(frame, Length::from_mm(big), Sense::Forward).unwrap();
                let whole = Extent1d::new(0.0, 2.0 * PI).unwrap();
                let found = seam_crossings((&ball, &post), &c, whole, PI, TOL);
                // `(z / s)^2 - k (y / s)^2` along it, of the sign of `F` where it crosses.
                let form = cos * cos - d / r * sin * sin;
                let level = -gap * (big + d + r);
                let tag = format!("R {big} r {r} gap {gap:e} lean {lean}");
                if form * level <= 0.0 {
                    assert_eq!(found, None, "{tag}");
                    continue;
                }
                let want = (level / form).sqrt();
                for t in found.unwrap_or_else(|| panic!("{tag}: none")) {
                    let far = c.point(t).distance(Point3::new(big, 0.0, 0.0));
                    assert!((far - want).abs() < TOL, "{tag}: {far:e} {want:e}");
                }
                let short = Extent1d::new(0.0, PI).unwrap();
                assert_eq!(seam_crossings((&ball, &post), &c, short, PI, TOL), None);
            }
        }
    }
}

/// A pair a rounding off touching has branches that turn within a hair at the node, tighter than a
/// curve may: none are given for a ball of 100, 3e-12 off, nor is its seam cut there. A gap that a
/// design may hold is far from it, at every size.
#[test]
fn branches_that_turn_too_tightly_are_not_given() {
    let openly = |big: f64, r: f64, gap: f64| {
        let d = big - r + gap;
        turns_openly(-gap * (big + d + r), d / r, big)
    };
    for (big, gap) in [(100.0, 3e-12), (100.0, -3e-12), (10.0, 1e-11)] {
        assert!(!openly(big, 0.5 * big, gap), "{big} {gap:e}");
    }
    for big in [0.1, 1.0, 10.0, 100.0, 1e4] {
        for r in [0.2, 0.5, 0.8] {
            for gap in [-1e-5, -1e-6, 1e-6, 1e-5] {
                assert!(openly(big, r * big, gap), "{big} {r} {gap:e}");
            }
        }
    }
}

/// A circle's arc whole turns on is the same arc, its parameters held more coarsely. Each place is
/// proved at a neighbour that is no farther from it than allowed, as stored: from some turn on
/// there is none, and the arc has no answer rather than one proved at places farther off.
#[test]
fn an_arc_far_along_its_circle_is_cut_only_where_its_parameters_hold_the_places() {
    let [(ball, _), (post, _)] = pair(Point3::ORIGIN, Vec3::Z, [10.0, 5.0, -1e-6], [0.0, 0.0]);
    let (Surface::Sphere(ball), Surface::Cylinder(post)) = (ball, post) else {
        panic!("a ball and a post");
    };
    let at = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let c = Circle::new(at, Length::from_mm(10.0), Sense::Forward).unwrap();
    let asked = |turns: f64| {
        let t = turns * TAU;
        let whole = Extent1d::new(t - 1.0, t + 1.0).unwrap();
        seam_crossings((&ball, &post), &c, whole, t, TOL)
    };
    let near = asked(0.0).unwrap();
    // The allowance is 5e-7 of a radian: half a step of the parameters past 2^32 is under it, and
    // the step they are stored to is not.
    let far = asked(1e6).unwrap();
    for (a, b) in near.into_iter().zip(far) {
        assert!((a - (b - 1e6 * TAU)).abs() < 1e-6, "{a} {b}");
    }
    assert_eq!(asked(1e9), None);
    let t = 6e9;
    assert_ne!(t + 5e-7, t);
    assert!((t + 5e-7) - t > 5e-7);
    assert_eq!(beside(t, 5e-7), None);
    assert_eq!(beside(1.0, 0.5), Some(1.5));
}

/// Issue #3734: a ball centred on the post's wall, or a hair to either side, its axis along the
/// post's or leant with a pole on the wall. The section runs through its poles, and is stated as
/// closely and along `n_a x n_b` as beside a touch, in a few hundred points at every seam.
#[test]
fn a_section_through_a_pole_of_the_ball_is_given_at_every_seam() {
    let far = Point3::new(300.0, -200.0, 100.0);
    let slant = Vec3::new(0.48, 0.6, 0.64);
    for (o, z) in [(Point3::ORIGIN, Vec3::Z), (far, slant)] {
        for (big, r) in [
            (5.0, 40.0),
            (1.0, 8.0),
            (10.0, 80.0),
            (6.0, 10.0),
            (14.0, 5.0),
        ] {
            for (off, lean) in [
                (0.0, 0.0),
                (1e-7, 0.0),
                (-1e-7, 0.0),
                (1.9e-5, 0.0),
                (-1.9e-5, 0.0),
                (0.0, 0.4),
                (1e-5, -0.4),
            ] {
                for seam in [0.0, 0.6131, 2.5, 5.5] {
                    let tag = format!("R {big} r {r} off {off:e} lean {lean} seam {seam} at {o:?}");
                    // The upper pole stands `off` outside the wall.
                    let d = r + off + big * fmath::sin(lean);
                    let mut walls = pair(o, z, [big, r, d - (big - r)], [0.7, seam]);
                    let (Surface::Sphere(ball), Surface::Cylinder(post)) =
                        (&walls[0].0, &walls[1].0)
                    else {
                        panic!("a ball and a post")
                    };
                    let up = *post.frame().z();
                    let away = post.frame().origin() - o;
                    let away = away / away.length();
                    let axis = up * fmath::cos(lean) + away * fmath::sin(lean);
                    let place = Frame::new(o, axis, up.cross(away)).unwrap();
                    let ball = Sphere::new(place, ball.radius(), Sense::Forward).unwrap();
                    walls[0].0 = Surface::Sphere(ball);
                    let found = curves(&tag, &walls);
                    assert!(!found.is_empty(), "{tag}");
                    let mut ends = Vec::new();
                    let mut points = 0;
                    for c in &found {
                        assert!(c.near.mm() <= TOL / 16.0, "{tag}: {:?}", c.near);
                        if let scx_curve::Curve::Nurbs(n) = &c.curve {
                            points += n.points().len();
                        }
                        let (t0, t1) = (c.span.min(), c.span.max());
                        ends.push((c.curve.point(t0), c.curve.point(t1)));
                        let t = t0 + 0.4 * (t1 - t0);
                        let (p, on) = (c.curve.point(t), c.curve.point(t + 1e-4 * (t1 - t0)));
                        assert!(across(&walls, p).dot(on - p) > 0.0, "{tag}: backwards");
                        for i in 0..=1000 {
                            let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 1000.0);
                            let off = from_section(&walls, p);
                            assert!(
                                off <= c.near.mm() * 1.001 + 1e-15 * (big + 400.0),
                                "{tag}: {off:e}"
                            );
                        }
                    }
                    assert!(points < 2500, "{tag}: {points} points");
                    // Every piece goes on where another ends.
                    for (_, end) in &ends {
                        let on = ends.iter().any(|(start, _)| start.distance(*end) <= TOL);
                        assert!(on, "{tag}: open at {end:?}");
                    }
                }
            }
        }
    }
}
