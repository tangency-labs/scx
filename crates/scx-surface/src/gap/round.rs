// Written for solidcorex. Apache-2.0.
//! A circle against its image round a surface of revolution, in closed form (PF13126).
//!
//! The image of an angle line whose other coordinate is fixed is itself a circle: a parallel of a
//! cylinder, cone, ball or torus, or a torus's tube circle, gone round at the edge's own rate. So the
//! step from the edge to its image is `P + A cos t + B sin t`, and four quarter turns give `P`, `A`
//! and `B`. Its square is at most `|P|^2 + 2 hypot(P.A, P.B) + m`, `m` the greater eigenvalue of
//! the products of `A` and `B`: for two circles about one axis `P` is square to both and `A` and `B` are
//! alike, and that is the distance itself, at every `t`.
//!
//! Searched, such a constant distance has a bracket as wide as the aim asks and no reason to be any
//! narrower: an imported rim 0.005 off its wall was recorded a 64th of the zone past its gap.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::round_up;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::{Aim, Bracket, arcs_of, curve_surface_gap};
use crate::pcurve::{rounding_covers_radius, standing_rounding};
use crate::surface::Surface;

/// The points read: four quarter turns, and the ends and the middle of the range.
const POINTS: u64 = 7;

/// The largest angle whose rounding is counted (as the writer's exact forms are, two turns and a half).
const MOST_ANGLE: f64 = 16.0;

/// The width a curve's own distance from a surface is read to where it is searched, in mm.
const CLOSE: f64 = 1e-9;

/// The step from a circle to its image as `P + A cos t + B sin t`.
struct Round {
    parts: [Vec3; 3],
    /// The rounding of one point's step, and what the angle adds to it.
    one: f64,
    phase: f64,
}

impl Round {
    /// The step's parts, read at four quarter turns, and what they are off by; `None` for other shapes,
    /// angles far from zero and a radius lost in rounding.
    fn read(
        surface: &Surface,
        pcurve: &Curve2,
        curve: &Curve,
        (lo, hi): (f64, f64),
    ) -> Option<Self> {
        let (Curve::Circle(_), Curve2::AngleLine(l)) = (curve, pcurve) else {
            return None;
        };
        let (u, v) = arcs_of(surface);
        let own = match (l.axis(), surface) {
            (AngleAxis::U, _) => u,
            (AngleAxis::V, Surface::Torus(_)) => v,
            // a ball's meridian is half a circle, and its other half another's
            (AngleAxis::V, _) => None,
        };
        if own != Some(l.arcs()) || l.arcs().is_mobius() || l.rate() != 0.0 {
            return None;
        }
        let angle = [lo, hi, l.angle(lo), l.angle(hi)]
            .into_iter()
            .fold(0.0, |m: f64, a| m.max(a.abs()));
        if angle > MOST_ANGLE {
            return None;
        }
        // where the radius itself is lost in the points' rounding (a cone all but flat, a thick ring's
        // inside), that is not all the rounding there is
        let one = standing_rounding(curve, surface, Extent1d::new(0.0, TAU)?);
        rounding_covers_radius(surface, one).then(|| Self {
            parts: parts(|t| surface.point(pcurve.point(t)) - curve.point(t)),
            one,
            phase: angle / 4.0 * one,
        })
    }
}

/// `P`, `A` and `B` of `P + A cos t + B sin t`, from its values at four quarter turns.
fn parts(f: impl Fn(f64) -> Vec3) -> [Vec3; 3] {
    let [e, n, w, s] = [0.0, 1.0, 2.0, -1.0].map(|k| f(k * FRAC_PI_2));
    [(e + n + w + s) * 0.25, (e - w) * 0.5, (n - s) * 0.5]
}

/// The bracket of the largest distance of `pcurve`'s image on `surface` from `curve` over the range:
/// from the largest at its ends and middle to the closed form's bound for the whole turn, rounding
/// counted in both. `None` for what [`Round::read`] does not take, a stop and a budget without the
/// seven units it charges; the search that follows tells the last two.
pub(super) fn gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    (lo, hi): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Bracket> {
    if stop.check().is_err() || budget.remaining() < POINTS {
        return None;
    }
    let round = Round::read(surface, pcurve, curve, (lo, hi))?;
    budget.charge(POINTS).ok()?;
    let ([p, a, b], one, phase) = (round.parts, round.one, round.phase);
    let step = |t: f64| surface.point(pcurve.point(t)) - curve.point(t);
    // a point's step is read to one rounding, so the three vectors are, and the angle adds its own
    let upper = round_up(longest(p, a, b) + 4.0 * one + phase);
    let seen = [lo, lo + (hi - lo) / 2.0, hi].map(|t| step(t).length());
    let lower = (seen[0].max(seen[1]).max(seen[2]) - 2.0 * one - phase).max(0.0);
    Bracket::new(lower, upper).filter(|b| b.upper().is_finite())
}

/// The largest distance of `pcurve`'s image on `surface` from `curve` over `over`, bounded by the
/// curve's own distance from the surface ([`curve_surface_gap`]): all but the same where the image is of
/// the curve's feet. `None` where it is not shown to be, or for a shape the closed form does not take.
///
/// The step from the image to the curve is `s` along the surface's normal there and `q` across it. A
/// surface that no ball of radius `r` at that point enters is at least `s - q^2 / r` from the curve for
/// an `s` under a quarter of `r`, and the image at most `s + q^2 / 2s`. The normal along the image is
/// `N + C cos t + S sin t` as the step is, so `q` is bounded over the whole turn, rounding counted: some
/// 1e-13 for a rim, whose square is less than the last digit of the distance. A search or the step's
/// own closed form counts that rounding once, and ends past the distance by it. From a plane, where `s` is
/// the distance itself, a line's image and a circle's are read so too.
#[must_use]
pub fn image_of_feet_gap(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    if stop.check().is_err() || budget.remaining() < POINTS {
        return None;
    }
    let (lo, hi) = (over.min(), over.max());
    if let Surface::Plane(_) = surface {
        budget.charge(POINTS).ok()?;
        let q = across_a_plane(surface, pcurve, curve, over)?;
        return with_across(surface, curve, over, q, |own| 0.5 / own, (budget, stop));
    }
    let round = Round::read(surface, pcurve, curve, (lo, hi))?;
    budget.charge(POINTS).ok()?;
    let normal = |t: f64| surface.normal(pcurve.point(t), [Approach::Above; 2]);
    if (-1..=2).any(|k| normal(f64::from(k) * FRAC_PI_2).is_none()) {
        return None;
    }
    let along = parts(|t| normal(t).map_or(Vec3::ZERO, |n| *n));
    let s = round
        .parts
        .iter()
        .zip(&along)
        .map(|(x, n)| x.dot(*n))
        .sum::<f64>()
        / along.iter().map(|n| n.dot(*n)).sum::<f64>();
    let [p, a, b] = [0, 1, 2].map(|k| {
        let part = |v: &[Vec3; 3]| v.get(k).copied().unwrap_or(Vec3::ZERO);
        part(&round.parts) - part(&along) * s
    });
    // the step's rounding, as in [`gap`], and the normal's, which `s` scales
    let q = longest(p, a, b) + 4.0 * round.one + round.phase + s.abs() * gamma(64);
    // the ball that fits on either side
    let r = match surface {
        Surface::Cylinder(c) => c.radius().mm(),
        Surface::Sphere(c) => c.radius().mm(),
        Surface::Cone(c) => c.radius().mm() + c.slope() * pcurve.point(lo).y,
        Surface::Torus(c) => c.minor().mm().min(c.major().mm() - c.minor().mm()),
        _ => return None,
    };
    let far = s.abs() - q;
    if !(far > 0.0 && 4.0 * (s.abs() + q) <= r) {
        return None;
    }
    with_across(
        surface,
        curve,
        over,
        q,
        |_| 0.5 / far + 1.0 / r,
        (budget, stop),
    )
}

/// The curve's own distance from `surface` with what a step `q` across the normal adds: `q^2` times what
/// `share` gives of that distance.
fn with_across(
    surface: &Surface,
    curve: &Curve,
    over: &Extent1d,
    q: f64,
    share: impl Fn(f64) -> f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Option<f64> {
    // the same calculation as an edge's own gap; where it is a search, one far closer than its record
    let aim = Aim::Width(CLOSE);
    let own = curve_surface_gap(curve, over, surface, aim, budget, stop).ok()?;
    let more = q * q * share(own.upper()) * (1.0 + gamma(16));
    Some(round_up(own.upper() + more)).filter(|b| b.is_finite())
}

/// How far the step from `curve` to its image on a plane goes along the plane at most, rounding counted:
/// a line's from its image line, at an end; a circle's from its image conic, as [`Round`]'s.
fn across_a_plane(
    surface: &Surface,
    pcurve: &Curve2,
    curve: &Curve,
    over: &Extent1d,
) -> Option<f64> {
    let (lo, hi) = (over.min(), over.max());
    let normal = surface.normal(pcurve.point(lo), [Approach::Above; 2])?;
    let across = |t: f64| {
        let step = surface.point(pcurve.point(t)) - curve.point(t);
        step - *normal * step.dot(*normal)
    };
    let one = standing_rounding(curve, surface, *over);
    match (curve, pcurve) {
        (Curve::Line(_), Curve2::Line(_)) => {
            Some(across(lo).length().max(across(hi).length()) + 2.0 * one)
        }
        (Curve::Circle(_), Curve2::Circle(_) | Curve2::Ellipse(_)) => {
            let angle = lo.abs().max(hi.abs());
            let [p, a, b] = parts(across);
            (angle <= MOST_ANGLE).then(|| longest(p, a, b) + (4.0 + angle / 4.0) * one)
        }
        _ => None,
    }
}

/// No `p + a cos t + b sin t` is longer.
fn longest(p: Vec3, a: Vec3, b: Vec3) -> f64 {
    let (aa, bb, ab) = (a.dot(a), b.dot(b), a.dot(b));
    let most = (aa + bb) / 2.0 + fmath::hypot((aa - bb) / 2.0, ab);
    (p.dot(p) + 2.0 * fmath::hypot(p.dot(a), p.dot(b)) + most).sqrt()
}

#[cfg(test)]
mod tests {
    use scx_curve::{AngleLine2, Circle, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::Point3;

    use super::super::pcurve_edge_gap;
    use super::*;
    use crate::pcurve::{near_form, pcurve_of_projection};
    use crate::{Cone, Cylinder, Plane, Sphere, Torus};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn circle(at: Point3, z: Vec3, x: Vec3, r: f64) -> Curve {
        let f = Frame::new(at, z, x).unwrap();
        Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap())
    }

    fn walls() -> [Surface; 4] {
        let f = Frame::WORLD;
        [
            Surface::Cylinder(Cylinder::new(f, mm(5.0), Sense::Forward).unwrap()),
            Surface::Cone(Cone::new(f, mm(5.0), 0.5, Sense::Reversed).unwrap()),
            Surface::Sphere(Sphere::new(f, mm(5.0), Sense::Forward).unwrap()),
            Surface::Torus(Torus::new(f, mm(4.0), mm(1.0), Sense::Forward).unwrap()),
        ]
    }

    /// Circles about the walls' axis: their one distance, to rounding, wherever they begin, whichever
    /// way they go and over any part of the turn, for a budget of seven and not of six.
    #[test]
    fn a_circle_about_the_axis_has_its_one_distance() {
        for wall in walls() {
            for (turned, z) in [(0.0, Vec3::Z), (0.6131, Vec3::Z), (2.2, -Vec3::Z)] {
                let x = Vec3::new(fmath::cos(turned), fmath::sin(turned), 0.0);
                let c = circle(Point3::new(0.0, 0.0, 0.3), z, x, 5.005);
                for (lo, hi) in [(0.0, TAU), (0.4, 0.5), (-3.0, 1.0)] {
                    let over = Extent1d::new(lo, hi).unwrap();
                    let pc = near_form(&c, &wall, over, mm(0.6)).unwrap();
                    let truth = (wall.point(pc.point(lo)) - c.point(lo)).length();
                    let mut budget = Budget::new(POINTS);
                    let stop = Stop::new();
                    let b = gap(&wall, &pc, &c, (lo, hi), &mut budget, &stop).unwrap();
                    assert_eq!(budget.remaining(), 0);
                    assert!(b.lower() <= truth && truth <= b.upper(), "{b:?} {truth}");
                    assert!(b.width() < 1e-12, "{b:?}");
                    let mut short = Budget::new(POINTS - 1);
                    assert!(gap(&wall, &pc, &c, (lo, hi), &mut short, &stop).is_none());
                    assert_eq!(short.remaining(), POINTS - 1);
                    stop.set();
                    let mut full = Budget::new(POINTS);
                    assert!(gap(&wall, &pc, &c, (lo, hi), &mut full, &stop).is_none());
                    assert_eq!(full.remaining(), POINTS);
                }
            }
        }
    }

    /// A circle moved and tilted off the axis: no place of a fine walk is past the bound, and the
    /// bound is no more than the true largest by what the products may add.
    #[test]
    fn a_circle_off_the_axis_is_never_past_the_bound() {
        let over = Extent1d::new(0.0, TAU).unwrap();
        for wall in walls() {
            for (at, z) in [
                (Point3::new(0.004, -0.003, 0.3), Vec3::Z),
                (Point3::new(0.0, 0.0, 0.3), Vec3::new(0.001, 0.002, 1.0)),
                (Point3::new(0.004, 0.001, 0.3), Vec3::new(0.001, 0.0, 1.0)),
            ] {
                let c = circle(at, z, Vec3::X, 5.0);
                let pc = near_form(&c, &wall, over, mm(0.6)).unwrap();
                let (mut budget, stop) = (Budget::new(POINTS), Stop::new());
                let b = gap(&wall, &pc, &c, (0.0, TAU), &mut budget, &stop).unwrap();
                let seen = (0..=1000)
                    .map(|k| TAU * f64::from(k) / 1000.0)
                    .map(|t| (wall.point(pc.point(t)) - c.point(t)).length())
                    .fold(0.0, f64::max);
                assert!(b.lower() <= seen && seen <= b.upper(), "{b:?} {seen}");
                assert!(b.upper() < 1.5 * seen, "{b:?} {seen}");
            }
        }
    }

    /// A tube circle of a ring, off it by its radius.
    #[test]
    fn a_tube_circle_has_its_one_distance() {
        let ring = Torus::new(Frame::WORLD, mm(10.0), mm(2.0), Sense::Forward).unwrap();
        let wall = Surface::Torus(ring);
        let c = circle(Point3::new(10.0, 0.0, 0.0), Vec3::Y, Vec3::X, 2.005);
        let over = Extent1d::new(0.0, TAU).unwrap();
        let pc = near_form(&c, &wall, over, mm(0.01)).unwrap();
        let (mut budget, stop) = (Budget::new(1 << 12), Stop::new());
        let aim = Aim::Width(1e-12);
        let b = pcurve_edge_gap(&wall, &pc, &c, &over, aim, &mut budget, &stop).unwrap();
        assert!(b.lower() <= 0.005 && 0.005 <= b.upper(), "{b:?}");
        assert!(b.width() < 1e-12, "{b:?}");
    }

    /// A rim's image at its feet is as far from it as the wall is, to the last digits, on every wall;
    /// one beside its feet by a tenth of the gap is not.
    #[test]
    fn an_image_of_the_feet_is_as_far_as_the_wall() {
        let over = Extent1d::new(0.0, TAU).unwrap();
        for wall in walls() {
            for off in [2e-5, 0.005, 0.2] {
                let c = circle(Point3::ORIGIN, Vec3::Z, Vec3::X, 5.0 + off);
                let pc = near_form(&c, &wall, over, mm(0.6)).unwrap();
                let stop = Stop::new();
                let read = |pc: &Curve2| {
                    image_of_feet_gap(&wall, pc, &c, &over, &mut Budget::new(1 << 12), &stop)
                };
                let mut budget = Budget::new(1 << 12);
                let aim = Aim::Width(1e-9);
                let own = curve_surface_gap(&c, &over, &wall, aim, &mut budget, &stop).unwrap();
                let got = read(&pc).unwrap();
                assert!(
                    got <= round_up(round_up(own.upper())),
                    "{off}: {got} {own:?}"
                );
                assert!(got >= own.lower(), "{off}: {got} {own:?}");
                let Curve2::AngleLine(l) = pc else {
                    panic!("{pc:?}")
                };
                let v = l.other() + 0.1 * off;
                let beside = AngleLine2::new(l.arcs(), l.axis(), l.start(), l.sense(), v, 0.0);
                let beside = Curve2::AngleLine(beside.unwrap());
                let beside = read(&beside);
                assert!(
                    beside.is_none_or(|b| b > own.upper() * 1.001),
                    "{off}: {beside:?}"
                );
            }
        }
    }

    /// A line and a circle over a plane, level with it or leaning: their images straight below are as far
    /// from them as the plane is, to the last digits, and images half the gap aside are not. The leaning
    /// circle's image is a circle too, `5 (1 - cos lean)` or 2.5e-6 aside of straight below: that counts.
    #[test]
    fn an_image_straight_below_is_as_far_as_the_plane() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let (over, stop) = (Extent1d::new(0.0, 6.0).unwrap(), Stop::new());
        for off in [2e-5, 0.005, 0.2] {
            for (lean, round) in [(0.0, true), (0.001, true), (0.0, false), (0.001, false)] {
                let made = |x: f64| {
                    let at = Point3::new(x, 1.0, 10.0 * lean + off);
                    if round {
                        circle(at, Vec3::new(0.0, -lean, 1.0), Vec3::X, 5.0)
                    } else {
                        Curve::Line(Line::new(at, Vec3::new(0.8, 0.6, 0.6 * lean)).unwrap())
                    }
                };
                let (c, res) = (made(3.0), Resolution::default());
                let below = pcurve_of_projection(&c, &plane, over, res, mm(1.0)).unwrap();
                let read = |c: &Curve| {
                    let mut budget = Budget::new(1 << 12);
                    image_of_feet_gap(&plane, &below, c, &over, &mut budget, &stop)
                };
                let (mut budget, aim) = (Budget::new(1 << 12), Aim::Width(1e-9));
                let own = curve_surface_gap(&c, &over, &plane, aim, &mut budget, &stop).unwrap();
                let got = read(&c).unwrap();
                let beside = if round { 2.5 * lean * lean } else { 0.0 };
                let more = 0.51 * beside * beside / own.upper();
                let last = round_up(round_up(own.upper())) + more;
                assert!(got <= last && got >= own.lower(), "{off}: {got} {own:?}");
                // a leaning one's gap changes as it moves; the level one's does not
                if lean == 0.0 {
                    let aside = read(&made(3.0 + 0.5 * off)).unwrap();
                    assert!(aside > own.upper() * 1.001, "{off}: {aside}");
                }
            }
        }
    }
}
