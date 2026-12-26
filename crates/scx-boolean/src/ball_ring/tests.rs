// Written for solidcorex. Apache-2.0.
//! What makes two balls cross in a circle, wherever the pair stands, and what is clear of it.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_curve::Circle;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Sphere, Surface, Torus};

use super::{Ring, SeamAtPlane, dip_clears, on_edge, passes_by, seam_at_plane, short_arc};

const ZONE: f64 = 1e-5;

/// The ball of radius 5 at `(x, y, 0)`, its poles along x.
fn ball(x: f64, y: f64) -> Sphere {
    let at = Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    Sphere::new(at, Length::from_mm(5.0), Sense::Forward).unwrap()
}

/// The circle of the pair `deep` in each other at height `y`, read at the reach a body out
/// there has, and that reach.
fn pair(deep: f64, y: f64) -> (Option<Ring>, f64) {
    let reach = ZONE + rounding_of_copies(y.abs() + 15.0).mm();
    (
        Ring::of(&ball(0.0, y), &ball(10.0 - deep, y), reach, ZONE),
        reach,
    )
}

/// Moving both balls a long way square to the line of their centres changes nothing: the pair's
/// depth is the same to the last digit. At 4e9 the reach itself is 2.4 zones.
#[test]
fn the_circle_does_not_depend_on_where_the_pair_stands() {
    for y in [0.0, 1e8, -1e8, 4e9] {
        for deep in [-1.0, -1e-6, 0.0, 1e-9, 9.9e-6, 0.999_999 * ZONE] {
            assert!(pair(deep, y).0.is_none(), "{deep:e} at {y:e}");
        }
        for deep in [ZONE, 1.01e-5, 2e-5, 1e-3, 1.0] {
            let (ring, reach) = pair(deep, y);
            let ring = ring.unwrap();
            // the two facing poles, a point of the circle, and one just past the reach of it
            let half = (deep * (20.0 - deep)).sqrt() / 2.0;
            let mid = 5.0 - 0.5 * deep;
            assert!(ring.clear_of(Point3::new(5.0, y, 0.0), reach));
            assert!(ring.clear_of(Point3::new(5.0 - deep, y, 0.0), reach));
            assert!(!ring.clear_of(Point3::new(mid, y, half), reach));
            assert!(!ring.clear_of(Point3::new(mid, y, half + 0.9 * reach), reach));
            assert!(ring.clear_of(Point3::new(mid, y, half + 1.1 * reach), reach));
        }
    }
}

/// A ball nearly inside another: the crescent is the thin part.
#[test]
fn a_thin_crescent_is_read_as_a_thin_lens_is() {
    let small = |x: f64| {
        let at = Frame::new(
            Point3::new(x, 1e8, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Sphere::new(at, Length::from_mm(3.0), Sense::Forward).unwrap()
    };
    let big = ball(0.0, 1e8);
    let ring = |out: f64| Ring::of(&big, &small(2.0 + out), 1.1e-5, ZONE).is_some();
    assert!(!ring(-1e-6) && !ring(0.0) && !ring(9.9e-6));
    assert!(ring(ZONE) && ring(1.1e-5) && ring(1.0));
}

/// Balls so large that their depth is lost in rounding: the pair's section may be taken as a circle,
/// but none is proved, so nothing is clear of it.
#[test]
fn a_circle_not_proved_real_excludes_nothing() {
    let huge = |x: f64| {
        let at = Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Sphere::new(at, Length::from_mm(1e12), Sense::Forward).unwrap()
    };
    let (a, b) = (huge(0.0), huge(2e12));
    assert!(Ring::of(&a, &b, ZONE, ZONE).is_none());
}

/// A crossing at an edge's own vertex whose parameter comes out past the end is the end; one farther off
/// is no crossing of the edge. The parameter is read in the edge's own turn.
#[test]
fn a_crossing_at_an_end_is_kept() {
    let edge = Extent1d::new(1.0, 2.5).unwrap();
    let on = |t| on_edge(t, edge, 2e-6);
    let turn = TAU;
    assert_eq!(on(1.0 - 1e-12), Some(1.0));
    assert_eq!(on(2.5 + 1.9e-6), Some(2.5));
    assert_eq!(on(1.0 - 3e-6), None);
    assert_eq!(on(2.5 + 3e-6), None);
    assert_eq!(on(1.5), Some(1.5));
    assert!((on(1.5 - turn).unwrap() - 1.5).abs() < 1e-12);
    assert_eq!(on(2.5 + turn + 1e-9), Some(2.5));
}

/// The side of the circle on which a ball's surface runs into the other, against the distance of
/// a point a little to that side from the other's centre: a lens and a crescent, near the origin
/// and far from it, the circle run either way.
#[test]
fn the_left_of_the_circle_is_told_from_the_other_ball() {
    for y in [0.0, 1e4, 1e8] {
        for (d, r) in [
            (10.0 - ZONE, 5.0),
            (9.0, 5.0),
            (2.0 + ZONE, 3.0),
            (7.0, 3.0),
        ] {
            let at = *ball(d, y).frame();
            let (k, s) = (
                ball(0.0, y),
                Sphere::new(at, Length::from_mm(r), Sense::Forward).unwrap(),
            );
            let ring = Ring::of(&k, &s, 1.1e-5, ZONE).unwrap();
            let x = (d * d + 25.0 - r * r) / (2.0 * d);
            let h = ((5.0 - x) * (5.0 + x)).sqrt();
            // at the circle's top, seen from outside the ball: along +y the left is +x
            let p = Point3::new(x, y, h);
            let along = Vec3::new(0.0, 1.0, 0.0);
            let left = (p - k.frame().origin()).cross(along);
            // a step along the ball to its left, past the circle's plane
            let more = x + left.x.signum() * 1e-3;
            let gap = (more - d) * (more - d) + (25.0 - more * more) - r * r;
            assert_eq!(ring.left_is_in(p, along), Some(gap < 0.0), "{d} {r} {y:e}");
            assert_eq!(ring.left_is_in(p, along * -1.0), Some(gap >= 0.0));
        }
    }
}

/// The ball of radius 11, and a plane `0.02` round from its seam's far point that stands `up` over
/// the height of that point: the plane, read against the seam's circle of radius `11 + grown`.
fn against_seam(up: f64, grown: f64, off: f64, gap: f64) -> Option<SeamAtPlane> {
    about(0.0, up, grown, off, gap)
}

/// [`against_seam`] in the turn about the parameter `near`.
fn about(near: f64, up: f64, grown: f64, off: f64, gap: f64) -> Option<SeamAtPlane> {
    let mm = Length::from_mm;
    let ball = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = Sphere::new(ball, mm(11.0), Sense::Forward).unwrap();
    // in the plane y = 0, run from +x
    let seam = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let seam = Circle::new(seam, mm(11.0 + grown), Sense::Forward).unwrap();
    let (sin, cos) = scx_num::fmath::sin_cos(0.02);
    let n = Vec3::new(cos, sin, 0.0);
    let at = Point3::ORIGIN + n * (11.0 * cos + up);
    let plane = Plane::new(Frame::new(at, n, Vec3::Z).unwrap());
    seam_at_plane(
        (&Surface::Sphere(ball), off),
        &seam,
        (&plane, gap),
        near,
        1.1e-5,
    )
}

/// The ball's section passes its seam by 2e-5 where the plane is 4e-7 under the seam's far point,
/// and stops as far short of it where it is 4e-7 over. The stored seam 1e-6 inside the ball does
/// not reach the first plane at all, and 1e-6 outside it cuts the second twice: neither is told.
#[test]
fn a_stored_seam_off_its_ball_is_asked_where_it_meets_the_plane() {
    let Some(SeamAtPlane::Crosses([s, t])) = against_seam(-4e-7, 0.0, 0.0, 0.0) else {
        panic!("the seam on its ball crosses");
    };
    assert!(11.0 * (t - s) > 5e-3 && (s + t).abs() < 1e-9, "{s} {t}");
    assert_eq!(against_seam(4e-7, 0.0, 0.0, 0.0), Some(SeamAtPlane::Apart));
    assert_eq!(against_seam(-4e-7, -1e-6, 0.0, 0.0), None);
    assert_eq!(against_seam(4e-7, 1e-6, 0.0, 0.0), None);
}

/// A plane 0.02 off the ball's tangent plane turns a bound of the ball or of the plane into fifty
/// times that along the ball: 3e-7 is 1.5e-5 there, and leaves nothing told.
#[test]
fn a_bound_on_the_ball_or_the_plane_counts_as_wide_as_the_cut_makes_it() {
    for up in [-4e-7, 4e-7] {
        for (off, gap) in [(1e-9, 0.0), (0.0, 1e-9)] {
            assert!(
                against_seam(up, 0.0, off, gap).is_some(),
                "{up} {off} {gap}"
            );
        }
        for (off, gap) in [(3e-7, 0.0), (0.0, 3e-7)] {
            assert_eq!(against_seam(up, 0.0, off, gap), None, "{up} {off} {gap}");
        }
    }
}

/// A few turns on the seam has the same two places. 2^43 on, where parameters are 0.002 apart, the
/// two 0.0005 apart came out as one, given twice as a crossing: nothing is told there, either way
/// round (review 1275G). The same for a seam against a ball.
#[test]
fn two_places_that_a_far_turn_cannot_hold_are_not_told() {
    let Some(SeamAtPlane::Crosses(first)) = about(0.0, -4e-7, 0.0, 0.0, 0.0) else {
        panic!("the seam crosses");
    };
    let far = (8_796_093_022_208.0 / TAU).round() * TAU;
    for way in [1.0, -1.0] {
        for turns in [1.0, 3.0, 1000.0] {
            let turn = way * turns * TAU;
            let Some(SeamAtPlane::Crosses(at)) = about(turn, -4e-7, 0.0, 0.0, 0.0) else {
                panic!("the seam crosses {turn}");
            };
            for (p, q) in at.into_iter().zip(first) {
                assert!((p - turn - q).abs() < 1e-11, "{p} {q} {turn}");
            }
        }
        assert_eq!(about(way * far, -4e-7, 0.0, 0.0, 0.0), None);

        // a ball of radius 5 with another 1e-3 deep in it, on its seam
        let mm = Length::from_mm;
        let seam = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let seam = Circle::new(seam, mm(5.0), Sense::Forward).unwrap();
        let other = ball(10.0 - 1e-3, 0.0);
        let dip = |near| short_arc(&seam, &other, near, 1.1e-5);
        let [s, t] = dip(way * TAU).unwrap();
        assert!(t - s > 0.01 && (s + t - 2.0 * way * TAU).abs() < 1e-11);
        assert_eq!(dip(way * far), None);
    }
}

/// The ring 8/3, turned and moved, and a plane that leans `lean` from the surface's normal across
/// one of its seams at the place `at`, along the seam there, and whose section passes the seam by
/// `past` at its farthest: read against that seam.
fn ring_seam(round: bool, at: f64, lean: f64, past: f64) -> Option<SeamAtPlane> {
    use scx_num::fmath::{cos, sin};
    let mm = Length::from_mm;
    let z = Vec3::new(0.3, -0.5, 0.8);
    let f = Frame::new(Point3::new(300.0, -200.0, 100.0), z, Vec3::X).unwrap();
    let ring = Torus::new(f, mm(8.0), mm(3.0), Sense::Forward).unwrap();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    // the section's far point: on the surface, `past` from the seam on the side it leans to
    let off = -past * (sin(lean) * cos(lean)).signum();
    let (u, v) = if round {
        (at, off / 3.0)
    } else {
        (off / (8.0 + 3.0 * cos(at)), at)
    };
    let (out, on) = (x * cos(u) + y * sin(u), y * cos(u) - x * sin(u));
    let (normal, up) = (out * cos(v) + z * sin(v), z * cos(v) - out * sin(v));
    let across = if round { up } else { on };
    let n = normal * cos(lean) + across * sin(lean);
    let far = f.origin() + out * (8.0 + 3.0 * cos(v)) + z * (3.0 * sin(v));
    let plane = Plane::new(Frame::new(far, n, z.cross(n)).unwrap());
    let seam = if round {
        Circle::new(f, mm(11.0), Sense::Forward)
    } else {
        Circle::new(
            Frame::new(f.origin() + x * 8.0, -y, x).unwrap(),
            mm(3.0),
            Sense::Forward,
        )
    };
    seam_at_plane(
        (&Surface::Torus(ring), 0.0),
        &seam.unwrap(),
        (&plane, 0.0),
        at,
        1e-5,
    )
}

/// Each seam of a ring, wherever along it the plane comes near and however it leans: two crossings
/// about the place where the section passes by more than the reach, none where it stops short by
/// more, and nothing told between, nor where the plane only touches the ring.
#[test]
fn a_ring_s_seam_meets_a_plane_where_the_ring_s_section_does() {
    for round in [false, true] {
        for at in [0.0, 0.7, 2.0, 3.5] {
            for lean in [0.5, -0.5, 1.2, -1.2, 2.2] {
                let of = format!("round {round} at {at} lean {lean}");
                for past in [1.02e-5, 1.5e-5, 4e-5] {
                    let Some(SeamAtPlane::Crosses([s, t])) = ring_seam(round, at, lean, past)
                    else {
                        panic!("{of} past {past}: crosses");
                    };
                    assert!(
                        t - s > 1e-3 && ((s + t) / 2.0 - at).abs() < 1e-3,
                        "{of} {s} {t}"
                    );
                    let short = ring_seam(round, at, lean, -past);
                    assert_eq!(short, Some(SeamAtPlane::Apart), "{of} short {past}");
                }
                for past in [-0.98e-5, -5e-6, 0.0, 5e-6, 0.98e-5] {
                    assert_eq!(ring_seam(round, at, lean, past), None, "{of} past {past}");
                }
            }
            assert_eq!(
                ring_seam(round, at, 1e-4, 1.5e-5),
                None,
                "a touch {round} {at}"
            );
        }
    }
}

/// The place on the ring's seam is asked of the surface there alone (PF8672): where the seam crosses
/// the plane the place is on it, though a step along the seam the plane is well clear of both sides
/// of the seam's top; and beside the place where the section passes the seam by most, the seam may be
/// told and the place still be within the reach.
#[test]
fn a_place_on_a_ring_s_seam_is_clear_of_a_plane_by_the_surface_there() {
    use scx_num::fmath::{acos, cos, sin};
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = Surface::Torus(Torus::new(f, mm(8.0), mm(3.0), Sense::Forward).unwrap());
    let over = Point3::new(10.99, 0.0, 0.0);
    let plane = Plane::new(Frame::new(over, Vec3::X + Vec3::Z, Vec3::Y).unwrap());
    let half = acos(10.99 / 11.0);
    let at = |t: f64| Point3::new(11.0 * cos(t), 11.0 * sin(t), 0.0);
    let clear = |t: f64| passes_by((&ring, 0.0), at(t), &plane, 1e-5);
    for t in [half, -half, half + 1e-6, half - 1e-6] {
        assert!(!clear(t), "{t}");
    }
    for t in [0.0, half / 2.0, half + 1e-3, half - 1e-3, 1.0] {
        assert!(clear(t), "{t}");
    }
}

/// A plane that a point of the ring within the reach is on is never told clear, by however little a
/// step along the ring is shorter than one along its tangent (PF8672, review 1286O): a ring 0.08/0.03
/// under a plane square to its axis, `(a/r)^2 / 4` of the reach `a` nearer than the reach.
#[test]
fn a_small_ring_that_bends_to_a_plane_within_the_reach_is_not_clear_of_it() {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let (r, a) = (0.03, 1e-5_f64);
    let ring = Surface::Torus(Torus::new(f, mm(0.08), mm(r), Sense::Forward).unwrap());
    let p = Point3::new(0.11, 0.0, 0.0);
    let clear = |h: f64| {
        let at = Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
        passes_by((&ring, 0.0), p, &Plane::new(at), a)
    };
    let h = a * (1.0 - (a / r) * (a / r) / 4.0);
    let on = Point3::new(0.08 + (r * r - h * h).sqrt(), 0.0, h);
    assert!(on.distance(p) < a);
    assert!(!clear(h) && !clear(-h));
    assert!(clear(a * (1.0 + 1e-6)) && clear(-a * (1.0 + 1e-6)));
}

/// The bound against the ring itself: planes of every lean through the nearest of the ring's points at
/// the reach from a place, found by a fine turn round it. A plane a little nearer the place is never
/// told clear, one farther by a third of the bend over the reach is.
#[test]
fn a_ring_s_reach_towards_a_plane_is_bounded_on_the_safe_side() {
    use scx_num::fmath::{asin, cos, sin};
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let (major, r, a) = (0.08, 0.03, 1e-3);
    let ring = Surface::Torus(Torus::new(f, mm(major), mm(r), Sense::Forward).unwrap());
    let at = |u: f64, v: f64| {
        let rho = major + r * cos(v);
        Point3::new(rho * cos(u), rho * sin(u), r * sin(v))
    };
    for v in [0.0, 0.8, 2.0, 3.1, 4.4] {
        let p = at(0.0, v);
        let rho = major + r * cos(v);
        for i in 0..12 {
            for tip in [0.3, 1.0, 1.5] {
                let turn = TAU * f64::from(i) / 12.0;
                let own = Vec3::new(cos(v), 0.0, sin(v));
                let along = Vec3::new(-sin(v), 0.0, cos(v)) * cos(turn) + Vec3::Y * sin(turn);
                let n = own * cos(tip) + along * sin(tip);
                // the lowest of the ring's points at the reach and within it
                let mut low = 0.0_f64;
                for j in 0..20_000 {
                    let w = TAU * f64::from(j) / 20_000.0;
                    for part in [0.9, 0.99, 1.0] {
                        let y = 2.0 * asin(part * a * cos(w) / (2.0 * r));
                        let next = major + r * cos(v + y);
                        let x = part * a * sin(w) / (2.0 * (rho * next).sqrt());
                        low = low.min((at(2.0 * asin(x), v + y) - p).dot(n));
                    }
                }
                let clear = |h: f64| {
                    let o = p - n * h;
                    let plane = Plane::new(Frame::new(o, n, n.cross(along)).unwrap());
                    passes_by((&ring, 0.0), p, &plane, a)
                };
                let of = format!("v {v} turn {turn} tip {tip} low {low}");
                assert!(!clear(-low * (1.0 - 1e-9)), "{of}");
                assert!(clear(-low + 0.3 * a * a / r), "{of}");
            }
        }
    }
}

/// A seam's arc over a plane has a curve on the plane beside it only where that curve is nearer the plane
/// than the arc is but at the arc's ends (PF8672, review 1286O): a curve within `1e-9` mm of the plane
/// is clear, and one as far off as the arc rises, which may cross it, is not.
#[test]
fn a_dipping_seam_is_clear_of_a_curve_only_as_near_the_plane_as_it_is_bounded() {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, mm(11.0), Sense::Forward).unwrap();
    // the circle rises 1e-3 over the plane x = 10.999, between these two crossings
    let at = Point3::new(10.999, 0.0, 0.0);
    let plane = Plane::new(Frame::new(at, Vec3::X, Vec3::Y).unwrap());
    let half = scx_num::fmath::acos(10.999 / 11.0);
    let arc = Extent1d::new(0.0, half).unwrap();
    let clear = |off: f64| {
        let to = Frame::new(Point3::new(10.999 + off, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let q = scx_curve::Curve::Circle(Circle::new(to, mm(0.2), Sense::Forward).unwrap());
        dip_clears((&c, arc), [-half, half], &plane, &q, 1e-5)
    };
    assert!(clear(0.0) && clear(1e-9) && clear(-1e-9));
    for off in [1e-6, 5e-4, 1.0e-3, 2e-3, -5e-4] {
        assert!(!clear(off), "{off}");
    }
}

/// A straight curve of degree 1 between two points, with weights where they are given.
fn chord(ends: [[f64; 3]; 2], weights: Option<[f64; 2]>) -> scx_curve::Curve {
    let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let curve = scx_nurbs::NurbsCurve::new(knots, ends.to_vec(), weights.map(|w| w.to_vec()));
    scx_curve::Curve::Nurbs(std::sync::Arc::new(curve.unwrap()))
}

/// Many turns on, the middle between the crossings is known no nearer than the turns' own rounding, and
/// that is not the zone's to spend (PF8672, review 1288Q): the arc meets the chord `1.003e-5` from
/// its end, and read by the middle as if it were exact, `9.96e-6`.
#[test]
fn a_dipping_seam_many_turns_on_is_charged_the_lift_of_its_crossings() {
    use scx_num::fmath::{cos, sin};
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = Surface::Sphere(Sphere::new(f, mm(1.0), Sense::Forward).unwrap());
    let c = Circle::new(f, mm(1.0), Sense::Forward).unwrap();
    let n = Vec3::new(0.1, 0.0, 0.99_f64.sqrt());
    let at = Point3::new(cos(0.1), 0.0, 0.0);
    let plane = Plane::new(Frame::new(at, n, Vec3::Y).unwrap());
    let clear = |mid: f64, b: f64| {
        let arc = Extent1d::new(mid - 0.1, mid + 0.1).unwrap();
        let told = seam_at_plane((&ball, 0.0), &c, (&plane, 0.0), mid, 1e-5);
        let Some(SeamAtPlane::Crosses(dip)) = told else {
            panic!("{mid}: {told:?}");
        };
        let q = chord([-0.1, 0.1].map(|y| [cos(b), sin(y), 0.0]), None);
        dip_clears((&c, arc), dip, &plane, &q, 1e-5)
    };
    let far = TAU * f64::from(1_u32 << 28);
    assert!(!clear(far, 0.099_989_94));
    // at home the same bound decides a chord whose crossing is well within the zone
    assert!(clear(0.0, 0.099_995));
}

/// A rational curve is bounded by what its evaluation reads (PF8672, review 1288Q): with weights so
/// small that the stored products lose their digits, both points on the plane, its middle is `9e-6` off
/// it and on the seam.
#[test]
fn a_rational_curve_beside_a_dipping_seam_is_bounded_by_its_stored_products() {
    let mm = Length::from_mm;
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, mm(1.0), Sense::Forward).unwrap();
    let x = (1.0_f64 - 0.006 * 0.006).sqrt();
    let n = Vec3::new(0.5, 0.0, 0.75_f64.sqrt());
    let plane = Plane::new(Frame::new(Point3::new(x, 0.0, 0.0), n, Vec3::Y).unwrap());
    let half = scx_num::fmath::acos(x);
    let arc = Extent1d::new(-half, half).unwrap();
    let clear = |weights: Option<[f64; 2]>| {
        let q = chord([-0.006, 0.006].map(|y| [x, y, 0.0]), weights);
        dip_clears((&c, arc), [-half, half], &plane, &q, 1e-5)
    };
    assert!(!clear(Some([f64::from_bits(10_000); 2])));
    assert!(clear(None) && clear(Some([1.0, 3.0])) && clear(Some([1e-9, 1e-9])));
}
