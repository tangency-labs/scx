// Written for solidcorex. Apache-2.0.
//! Round faces and the point of a piece nearest another point (the pin's
//! `form_clearance::round`, #32523).
//!
//! **Round faces.** A sphere's, cylinder's, cone's or torus's face lies in the convex hull of the
//! whole round, whose support along any direction is known in closed form ([`Round::reach`]). Seen
//! from outside a convex face that bound is exact however large the face is, where the hull of
//! its control points is off by the face's bend. Either bound is valid on its own, so the caller
//! takes the lower one.
//!
//! **The nearest point of a piece** ([`nearest`]), or of a trim curve on it ([`nearest_on`]), guides
//! a search: a Newton iteration on the piece's own rational polynomial, and a search along the
//! curve. They prove nothing.

use scx_num::certified::{above, gamma};
use scx_num::line::nearest_on_segment_2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// The convex hull of a round face's whole surface (a cone's or cylinder's between the heights
/// the face has), about an origin.
#[derive(Clone, Copy, Debug)]
pub enum Round {
    /// A sphere.
    Sphere {
        /// Its centre.
        centre: Vec3,
        /// Its radius.
        radius: f64,
    },
    /// Two circles about one axis.
    Frustum {
        /// The unit axis.
        axis: Vec3,
        /// Each end's centre and radius.
        ends: [(Vec3, f64); 2],
    },
    /// A whole torus.
    Torus {
        /// Its centre.
        centre: Vec3,
        /// Its unit axis.
        axis: Vec3,
        /// The radius of its middle circle.
        major: f64,
        /// The radius of its tube.
        minor: f64,
    },
}

impl Round {
    /// The round of `surface` about `origin`; `points` enclose the face, each coordinate within
    /// `by`. `None` for a surface that is not one (a plane, a NURBS or procedural surface; a
    /// cylinder is the pin's cone of no slope).
    #[must_use]
    pub fn of(surface: &Surface, origin: Point3, points: &[Vec3], by: f64) -> Option<Self> {
        let made = match surface {
            Surface::Sphere(s) => Self::Sphere {
                centre: s.frame().origin() - origin,
                radius: s.radius().mm().abs(),
            },
            Surface::Torus(t) => Self::Torus {
                centre: t.frame().origin() - origin,
                axis: t.frame().z().as_vec(),
                major: t.major().mm().abs(),
                minor: t.minor().mm().abs(),
            },
            Surface::Cylinder(c) => {
                Self::frustum(c.frame(), c.radius().mm(), 0.0, origin, points, by)
            }
            Surface::Cone(c) => {
                Self::frustum(c.frame(), c.radius().mm(), c.slope(), origin, points, by)
            }
            _ => return None,
        };
        let finite = match made {
            Self::Sphere { centre, radius } => centre.is_finite() && radius.is_finite(),
            Self::Frustum { ends, .. } => ends.iter().all(|e| e.0.is_finite() && e.1.is_finite()),
            Self::Torus {
                centre,
                major,
                minor,
                ..
            } => centre.is_finite() && major.is_finite() && minor.is_finite(),
        };
        finite.then_some(made)
    }

    /// A cone's or cylinder's round between the heights of `points` (radius `radius + tan_angle
    /// h` at height `h` along the frame's axis from its origin).
    fn frustum(
        frame: &scx_num::frame::Frame,
        radius: f64,
        tan_angle: f64,
        origin: Point3,
        points: &[Vec3],
        by: f64,
    ) -> Self {
        let axis = frame.z().as_vec();
        let base = frame.origin() - origin;
        let heights = points.iter().map(|&p| (p - base).dot(axis));
        let (low, high) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), x| {
            (l.min(x), h.max(x))
        });
        // A height is a difference with the base and an end's centre a sum with it: where
        // the base is far from the face both round by the base's size, not the face's.
        // The ends go that much further out and are that much wider.
        let far = points.iter().fold(0.0_f64, |m, p| m.max(p.length()));
        let lost = gamma(16) * (base.length() + far);
        let end = |h: f64| {
            let parts = radius.abs() + (tan_angle * h).abs();
            (
                base + axis * h,
                (radius + tan_angle * h).abs() + gamma(16) * parts + lost,
            )
        };
        Self::Frustum {
            axis,
            ends: [end(low - 2.0 * by - lost), end(high + 2.0 * by + lost)],
        }
    }

    /// At least `u . x` for every point `x` of the round, its rounding included.
    #[must_use]
    pub fn reach(&self, u: Vec3) -> f64 {
        let length = u.length();
        let up = 1.0 + gamma(32);
        // (a large round's centre can be far away: the products with it round by its size)
        let far = match *self {
            Self::Sphere { centre, .. } | Self::Torus { centre, .. } => centre.length(),
            Self::Frustum { ends, .. } => ends[0].0.length().max(ends[1].0.length()),
        };
        let rounding = gamma(16) * far * length;
        rounding
            + match *self {
                Self::Sphere { centre, radius } => centre.dot(u) + radius * length * up,
                Self::Frustum { axis, ends } => {
                    let across = axis.cross(u).length() * up + gamma(32) * length;
                    ends.iter()
                        .map(|&(centre, radius)| centre.dot(u) + radius * across * up)
                        .fold(f64::NEG_INFINITY, f64::max)
                }
                Self::Torus {
                    centre,
                    axis,
                    major,
                    minor,
                } => {
                    let across = axis.cross(u).length() * up + gamma(32) * length;
                    centre.dot(u) + (major * across + minor * length) * up
                }
            }
    }

    /// The point of the round nearest `x`, seen from outside it, and whether it is on the round's
    /// own surface (a cone's end disc or a torus's middle closes the hull and is none of it);
    /// `None` when `x` is in the round.
    #[must_use]
    pub fn nearest(&self, x: Vec3) -> Option<(Vec3, bool)> {
        match *self {
            Self::Sphere { centre, radius } => {
                let off = x - centre;
                let distance = off.length();
                (distance > radius).then(|| (centre + off * (radius / distance), true))
            }
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let off = x - centre;
                let up = off.dot(axis);
                let out = off - axis * up;
                let across = out.length();
                if across > major {
                    let ring = centre + out * (major / across);
                    let by = x - ring;
                    let distance = by.length();
                    (distance > minor).then(|| (ring + by * (minor / distance), true))
                } else {
                    (up.abs() > minor).then(|| (x - axis * (up - minor.copysign(up)), false))
                }
            }
            Self::Frustum { axis, ends } => frustum_nearest(axis, ends, x),
        }
    }
}

/// [`Round::nearest`] of a frustum.
fn frustum_nearest(
    axis: Vec3,
    [(a, ra), (b, rb)]: [(Vec3, f64); 2],
    x: Vec3,
) -> Option<(Vec3, bool)> {
    let long = (b - a).dot(axis);
    let up = (x - a).dot(axis);
    let out = x - a - axis * up;
    let across = out.length();
    let radial = if across > 0.0 {
        out / across
    } else {
        Vec3::ZERO
    };
    let inside = up >= 0.0 && up <= long && long > 0.0 && across <= ra + (rb - ra) * (up / long);
    if inside {
        return None;
    }
    // in the half plane of x: (height, radius), the profile's side and its two ends
    let on = |from: [f64; 2], to: [f64; 2]| -> [f64; 2] {
        let [at, from, to] = [[up, across], from, to].map(Point2::from_array);
        nearest_on_segment_2d(at, from, to).0.to_array()
    };
    let apart = |q: [f64; 2]| (up - q[0]) * (up - q[0]) + (across - q[1]) * (across - q[1]);
    let side = on([0.0, ra], [long, rb]);
    let end = [on([0.0, 0.0], [0.0, ra]), on([long, 0.0], [long, rb])]
        .into_iter()
        .min_by(|&p, &q| apart(p).total_cmp(&apart(q)))
        .unwrap_or(side);
    // (at the rim the two meet, to a rounding: the pin's 1e-9)
    let of_side = apart(side) <= apart(end) * (1.0 + 1e-9);
    let [h, r] = if of_side { side } else { end };
    Some((a + axis * h + radial * r, of_side))
}

/// A point of a patch, its parameters in the unit square and its derivatives along both.
#[derive(Clone, Copy, Debug)]
pub struct Foot {
    /// The point.
    pub at: Vec3,
    /// Its parameters in the unit square.
    pub uv: [f64; 2],
    /// The derivatives along `u` and `v`.
    pub along: [Vec3; 2],
}

/// The side of a knot a parameter of the unit square is evaluated from.
fn side(t: f64) -> Approach {
    if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The point and the first and second derivatives of `patch` at `uv`: `[S, S_u, S_v, S_uu,
/// S_vv, S_uv]`; `None` where it does not evaluate.
fn jet(patch: &NurbsSurface<3>, uv: [f64; 2]) -> Option<[Vec3; 6]> {
    let jet = patch.jet::<2>(uv, uv.map(side)).ok()?;
    let at = |i: usize, j: usize| jet.get(i, j).map(Vec3::from_array);
    Some([
        at(0, 0)?,
        at(1, 0)?,
        at(0, 1)?,
        at(2, 0)?,
        at(0, 2)?,
        at(1, 1)?,
    ])
}

impl Foot {
    /// The point of a patch at `uv`, from its jet there.
    const fn of(jet: &[Vec3; 6], uv: [f64; 2]) -> Self {
        Self {
            at: jet[0],
            uv,
            along: [jet[1], jet[2]],
        }
    }
}

/// The Bézier patch with homogeneous `controls` (V fastest) and `degrees` over the unit square,
/// for [`nearest`] and [`nearest_on`]; `None` for controls the surface refuses (a weight not
/// positive, a value not finite). Where the pin's evaluator takes degrees 1 to 16 only, this
/// one takes any.
#[must_use]
pub fn patch(controls: &[[f64; 4]], [du, dv]: [usize; 2]) -> Option<NurbsSurface<3>> {
    let knots = |degree: usize| {
        let ends = [0.0, 1.0].into_iter();
        let all = ends
            .flat_map(|t| std::iter::repeat_n(t, degree + 1))
            .collect();
        KnotVector::new(degree, all).ok()
    };
    let points = controls
        .iter()
        .map(|&[x, y, z, w]| [x / w, y / w, z / w])
        .collect();
    let weights = controls.iter().map(|c| c[3]).collect();
    let points = Net::new(du + 1, dv + 1, points).ok()?;
    let weights = Net::new(du + 1, dv + 1, weights).ok()?;
    NurbsSurface::new(knots(du)?, knots(dv)?, points, Some(weights)).ok()
}

/// The point nearest `x` of a short curve on the patch, given by its place in the unit square at
/// `t` in `0..=1`: the lowest point of the parabola through three squared distances, again and
/// again with them closer. On a straight curve that is the first one's.
pub fn nearest_on(
    patch: &NurbsSurface<3>,
    x: Vec3,
    curve: impl Fn(f64) -> [f64; 2],
) -> Option<Foot> {
    let mut best: Option<(f64, Foot)> = None;
    let mut look = |t: f64| {
        let uv = curve(t);
        let jet = jet(patch, uv)?;
        let squared = (jet[0] - x).length_squared();
        if best.is_none_or(|(d, _)| squared < d) {
            best = Some((squared, Foot::of(&jet, uv)));
        }
        Some(squared)
    };
    let (mut t, mut step) = (0.5_f64, 0.5_f64);
    for _ in 0..STEPS {
        let (low, here, high) = (look(t - step)?, look(t)?, look(t + step)?);
        let bend = low - 2.0 * here + high;
        let by = if bend > 0.0 {
            (0.5 * (low - high) / bend).clamp(-1.0, 1.0)
        } else {
            f64::from(high < low) * 2.0 - 1.0
        };
        let next = t + by * step;
        // it stands still, or at an end (the pin's 1e-9)
        if (next - t).abs() < 1e-9 || step < 0.2 && !(1e-9..=1.0 - 1e-9).contains(&next) {
            break;
        }
        step *= 0.5;
        t = next.max(step).min(1.0 - step);
    }
    best.map(|(_, foot)| foot)
}

/// The most steps one nearest point takes (the pin's `STEPS`).
const STEPS: usize = 16;

/// The point of the patch nearest `x`, looked for from its middle within the unit square; `None`
/// for a patch that does not evaluate there.
#[must_use]
pub fn nearest(patch: &NurbsSurface<3>, x: Vec3) -> Option<Foot> {
    let mut uv = [0.5, 0.5];
    let mut best: Option<(f64, Foot)> = None;
    for _ in 0..STEPS {
        let Some(jet) = jet(patch, uv) else {
            break;
        };
        let [point, su, sv, suu, svv, suv] = jet;
        let off = point - x;
        let distance = off.length();
        if !distance.is_finite() {
            break;
        }
        if best.is_none_or(|(d, _)| distance < d) {
            best = Some((distance, Foot::of(&jet, uv)));
        }
        // a parameter on its end that wants past it stays there
        let g = [off.dot(su), off.dot(sv)];
        let free = [
            !(uv[0] <= 0.0 && g[0] > 0.0 || uv[0] >= 1.0 && g[0] < 0.0),
            !(uv[1] <= 0.0 && g[1] > 0.0 || uv[1] >= 1.0 && g[1] < 0.0),
        ];
        let (guu, gvv, guv) = (su.dot(su), sv.dot(sv), su.dot(sv));
        let full = [guu + off.dot(suu), gvv + off.dot(svv), guv + off.dot(suv)];
        // Newton's matrix where it has a minimum, else the first-order one, which always has
        // (the pin's 0.1 and 0.01 shares)
        let [a, c, b] = if full[0] > 0.1 * guu
            && full[1] > 0.1 * gvv
            && full[0] * full[1] - full[2] * full[2] > 0.01 * guu * gvv
        {
            full
        } else {
            [guu, gvv, guv]
        };
        let step = match free {
            [true, true] => {
                let det = a * c - b * b;
                if det > 1e-14 * (a * c) && det > 0.0 {
                    [(b * g[1] - c * g[0]) / det, (b * g[0] - a * g[1]) / det]
                } else if a >= c && a > 0.0 {
                    [-g[0] / a, 0.0]
                } else if c > 0.0 {
                    [0.0, -g[1] / c]
                } else {
                    [0.0; 2]
                }
            }
            [true, false] if a > 0.0 => [-g[0] / a, 0.0],
            [false, true] if c > 0.0 => [0.0, -g[1] / c],
            _ => [0.0; 2],
        };
        let next = [
            (uv[0] + step[0]).clamp(0.0, 1.0),
            (uv[1] + step[1]).clamp(0.0, 1.0),
        ];
        let moved = (next[0] - uv[0]).abs().max((next[1] - uv[1]).abs());
        uv = next;
        if !above(moved, 1e-12) {
            break;
        }
    }
    best.map(|b| b.1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath::{atan, cos, sin};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Torus};

    /// The directions with coordinates -1, 0 and 1.
    fn directions() -> impl Iterator<Item = Vec3> {
        (1..27).filter(|&i| i != 13).map(|i| {
            Vec3::new(
                f64::from(i / 9 - 1),
                f64::from(i / 3 % 3 - 1),
                f64::from(i % 3 - 1),
            )
        })
    }

    #[test]
    fn a_rounds_reach_is_its_closed_form() {
        let centre = Vec3::new(1.0, 2.0, 3.0);
        for u in directions() {
            let ball = Round::Sphere {
                centre,
                radius: 4.0,
            };
            assert!((ball.reach(u) - (centre.dot(u) + 4.0 * u.length())).abs() < 1e-12);
            // radius 2 at z = 3, radius 5 at z = 10, and a ring of radius 6 and 1
            let across = (u.x * u.x + u.y * u.y).sqrt();
            let cup = Round::Frustum {
                axis: Vec3::Z,
                ends: [(centre, 2.0), (centre + Vec3::Z * 7.0, 5.0)],
            };
            let by_hand = centre.dot(u) + (2.0 * across).max(7.0 * u.z + 5.0 * across);
            assert!((cup.reach(u) - by_hand).abs() < 1e-12, "{u:?}");
            let ring = Round::Torus {
                centre,
                axis: Vec3::Z,
                major: 6.0,
                minor: 1.0,
            };
            let by_hand = centre.dot(u) + 6.0 * across + u.length();
            assert!((ring.reach(u) - by_hand).abs() < 1e-12, "{u:?}");
            // from outside, the direction a point is seen in has the round's distance as its gap
            for round in [ball, cup, ring] {
                let x = centre + u * 20.0;
                let (foot, _) = round.nearest(x).unwrap();
                let unit = (x - foot).normalized().unwrap().as_vec();
                let gap = x.dot(unit) - round.reach(unit);
                assert!(
                    (gap - (x - foot).length()).abs() < 1e-9,
                    "{round:?} {u:?}: {gap}"
                );
                assert!(round.nearest(centre + Vec3::Z * 0.5).is_none());
            }
        }
        // (2, 2, 13) is over the cup's upper end, 3 mm up and not on its side; (7, 2, 14) is past
        // the rim of that end: (6, 2, 10) is, and the way to it is (1, 0, 4)
        let cup = Round::Frustum {
            axis: Vec3::Z,
            ends: [(centre, 2.0), (centre + Vec3::Z * 7.0, 5.0)],
        };
        let (foot, side) = cup.nearest(Vec3::new(2.0, 2.0, 13.0)).unwrap();
        assert!((foot - Vec3::new(2.0, 2.0, 10.0)).length() < 1e-12 && !side);
        let (foot, side) = cup.nearest(Vec3::new(7.0, 2.0, 14.0)).unwrap();
        assert!((foot - Vec3::new(6.0, 2.0, 10.0)).length() < 1e-12 && side);
    }

    /// A point of the circle of `radius` about the z axis at height `z`, at `turn` of 20.
    fn on_circle(radius: f64, z: f64, turn: i32) -> Point3 {
        let a = std::f64::consts::TAU * f64::from(turn) / 20.0;
        Point3::new(radius * cos(a), radius * sin(a), z)
    }

    /// The pin's cylinder (radius 3, 8 high), cone (radius 3 to 1 over 8) and torus (6, 1.5), the
    /// points of their faces by their closed forms.
    #[test]
    fn the_rounds_of_kernel_surfaces_enclose_them() {
        let origin = Point3::new(0.5, -0.25, 2.0);
        let mm = Length::from_mm;
        let cylinder =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(3.0), Sense::Forward).unwrap());
        let cone = Surface::Cone(
            Cone::new(Frame::WORLD, mm(3.0), atan(-2.0 / 8.0), Sense::Forward).unwrap(),
        );
        let torus =
            Surface::Torus(Torus::new(Frame::WORLD, mm(6.0), mm(1.5), Sense::Forward).unwrap());
        let grid = || (0..=20).flat_map(|i| (0..=20).map(move |j| (i, j)));
        let at = |t: i32| f64::from(t) / 20.0;
        let faces: [(Surface, Vec<Point3>); 3] = [
            (
                cylinder,
                grid()
                    .map(|(i, j)| on_circle(3.0, 8.0 * at(j), i))
                    .collect(),
            ),
            (
                cone,
                grid()
                    .map(|(i, j)| on_circle(3.0 - 2.0 * at(j), 8.0 * at(j), i))
                    .collect(),
            ),
            (
                torus,
                grid()
                    .map(|(i, j)| {
                        let b = std::f64::consts::TAU * at(j);
                        on_circle(6.0 + 1.5 * cos(b), 1.5 * sin(b), i)
                    })
                    .collect(),
            ),
        ];
        for (surface, points) in faces {
            let points: Vec<Vec3> = points.into_iter().map(|p| p - origin).collect();
            let round = Round::of(&surface, origin, &points, 0.0).unwrap();
            for u in directions() {
                let most = points
                    .iter()
                    .map(|p| p.dot(u))
                    .fold(f64::NEG_INFINITY, f64::max);
                let reach = round.reach(u);
                assert!(
                    reach >= most - 1e-9 && reach <= most + 0.2,
                    "{round:?} {u:?}: {reach} {most}"
                );
            }
        }
    }

    /// A cylinder of radius 3 whose base is 2^40 mm down its axis from the part of it a face
    /// has, between z = -5 and z = 0.001. Up there a height is a multiple of 2^-12, so the end at
    /// 0.001 is made at 0.0009765625: the round must reach the face's 0.001 all the same, and
    /// not much further.
    #[test]
    fn a_round_whose_base_is_far_from_its_face_still_encloses_the_face() {
        let far = f64::from(1u32 << 20) * f64::from(1u32 << 20);
        let frame = Frame::new(Point3::new(0.0, 0.0, -far), Vec3::Z, Vec3::X).unwrap();
        let cylinder =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(3.0), Sense::Forward).unwrap());
        let points = [Vec3::new(3.0, 0.0, 0.001), Vec3::new(-3.0, 0.0, -5.0)];
        let round = Round::of(&cylinder, Point3::ORIGIN, &points, 0.0).unwrap();
        for (u, most) in [(Vec3::Z, 0.001), (-Vec3::Z, 5.0), (Vec3::X, 3.0)] {
            let reach = round.reach(u);
            assert!(reach >= most && reach <= most + 0.02, "{u:?}: {reach}");
        }
    }

    #[test]
    fn the_nearest_point_of_a_patch_is_found() {
        // A quarter of a cylinder of radius 2, 3 high: (angle by a rational quadratic, height)
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let mut controls = Vec::new();
        for (x, y, w) in [(2.0, 0.0, 1.0), (2.0, 2.0, w), (0.0, 2.0, 1.0)] {
            for z in [0.0, 3.0] {
                controls.push([x * w, y * w, z * w, w]);
            }
        }
        let arc = patch(&controls, [2, 1]).unwrap();
        let found = |x: Vec3| nearest(&arc, x).unwrap();
        let foot = found(Vec3::new(3.0, 4.0, 1.0));
        assert!(
            (foot.at - Vec3::new(1.2, 1.6, 1.0)).length() < 1e-9,
            "{foot:?}"
        );
        assert!(foot.along[0].dot(foot.at - Vec3::new(3.0, 4.0, 1.0)).abs() < 1e-8);
        // past its ends it stops at them
        let foot = found(Vec3::new(3.0, -1.0, 5.0));
        assert!(
            (foot.at - Vec3::new(2.0, 0.0, 3.0)).length() < 1e-9,
            "{foot:?}"
        );
        // and along its lower edge, the arc in z = 0
        let x = Vec3::new(3.0, 4.0, 1.0);
        let foot = nearest_on(&arc, x, |t| [t, 0.0]).unwrap();
        assert!(
            (foot.at - Vec3::new(1.2, 1.6, 0.0)).length() < 1e-5,
            "{foot:?}"
        );
        let foot = found(Vec3::new(0.5, 0.5, 1.5));
        assert!(
            (foot.at - Vec3::new(w * 2.0, w * 2.0, 1.5)).length() < 1e-7,
            "{foot:?}"
        );
        // of controls the surface does not take (a weight of nothing) there is no patch; the
        // pin's evaluator also refuses degrees past 16, scx's takes them
        assert!(patch(&[[1.0, 1.0, 1.0, 0.0]; 4], [1, 1]).is_none());
        let steep = patch(&[[1.0; 4]; 36], [17, 1]).unwrap();
        assert!((nearest(&steep, x).unwrap().at - Vec3::new(1.0, 1.0, 1.0)).length() < 1e-12);
    }
}
