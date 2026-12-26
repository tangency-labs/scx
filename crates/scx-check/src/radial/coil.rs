// Written for solidcorex. Apache-2.0.
//! A tie between a screw wall and a cylinder on the screw's axis, along the helix the wall's
//! profile touches the cylinder at (row PF7888, not the pin's: the pin reads every edge's order
//! at one point).
//!
//! **Why.** A coil that touches a rod meets it along a helix where both walls are tangent, so
//! their leaving directions tell no order, and neither wall's section square to the helix is one
//! [`super::sections`] or [`super::sides`] reads. The distance from the axis tells it: the
//! cylinder stands at its radius `R` everywhere, and the screw carries the wall onto itself, so
//! the wall stands as far from the axis as its profile does, all along the edge.
//!
//! **The certificate.** The edge runs along a row of the wall, within an enclosure of its profile
//! parameter. On the side of it the wall leaves by, `f = w^2 (d^2 - R^2)`, `d` the profile's
//! distance from the axis and `w` its weight, is held in Bernstein form in intervals
//! ([`NurbsCurve::radial_gap`](scx_nurbs::NurbsCurve::radial_gap)) over all the profile runs
//! through from the near end of that enclosure, a knot in it parting it in two. The wall is on one
//! side of the cylinder, `sigma`, where
//! - over the last piece `f`'s second differences all have the sign `sigma` (it bends to that side
//!   all the way),
//! - over every piece `d` stands past the radius the other way by no more than the contact tolerance
//!   less `off`, and
//! - at the far end `d` is past the radius to `sigma` by more than the contact tolerance and `off`,
//!
//! `off` being how far the two axes stand apart where the piece is carried to over the edge: the
//! wall's distance from the cylinder's own axis is `d` to within that, so it comes off what is
//! allowed the wrong way and is added to what is asked the right way. The wall is read from its
//! definition, not its net, so the net's bound is no part of it. The faces then meet only within the
//! contact tolerance beside the edge, and part to `sigma` past it, as [`super::sides`] asks of a
//! plane's two sides. The far end is the first knot past the enclosure, halved toward it until a
//! stretch shows it. Closed form, nothing sampled.

use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Cylinder, Definition, Motion, Procedural, Surface};

use super::{Edgewise, Leg};

/// The most halvings of the stretch.
const HALVINGS: usize = 40;

/// How far, relative to its size, the row's profile parameter may move along the edge: the
/// rounding of the enclosure of a row's pcurve. What the wall does over so little of its parameter
/// is read like the rest of it: a knot span may be as short and hold any shape.
const ROW: f64 = 1e-12;

/// The roundings of [`axes_apart`]'s few sums, generously.
const ROUNDINGS: f64 = 16.0;

/// The angles of `w`'s pairs round the edge, each tied pair a screw wall and a cylinder on its
/// axis (module doc), the others' at the middle: `None` keeps the tie undecided. `contact` is
/// the body's contact tolerance.
pub(super) fn tie_angles(w: &Edgewise<'_>, contact: Length) -> Option<Vec<f64>> {
    let count = w.pairs.len();
    // A tie among three or more fins in one direction: two sides cannot order it.
    let tied = |k: usize| w.pairs.get(k).is_some_and(|q| q.tied());
    if (0..count).any(|k| tied(k) && tied((k + 1) % count)) {
        return None;
    }
    let s = 0.5 * (w.lo + w.hi);
    let p = w.curve.point(s);
    let tan = w.curve.tangent_dir(s, Approach::Above)?.as_vec();
    w.pairs
        .iter()
        .map(|q| {
            if !q.tied() {
                return Some(w.untied_theta(q));
            }
            let (la, lb) = (w.legs.get(q.a)?, w.legs.get(q.b)?);
            // `apart`: which of the two stands farther out, `a` where positive.
            let (wall, screw, rod, apart) = match (la.surface, lb.surface) {
                (Surface::Procedural(m), Surface::Cylinder(c)) => (la, m, c, 1.0),
                (Surface::Cylinder(c), Surface::Procedural(m)) => (lb, m, c, -1.0),
                _ => return None,
            };
            let side = side(w, wall, screw, rod, tan, contact.mm())?;
            let z = rod.frame().z().as_vec();
            let r = p - rod.frame().origin();
            let r = r - z * r.dot(z);
            let out = (r - tan * r.dot(tan)).normalized()?.as_vec();
            let d = leaving(la, s, tan)?;
            // `a` leaves at `d + e out` where it stands farther out, `b` at `d - e out`: the angle
            // from `a` to `b` about the edge has the sign of `-(d x out) . t`.
            let turn = -(d.cross(out).dot(tan)).signum() * side * apart;
            Some(turn * q.spread)
        })
        .collect()
}

/// The unit way the face of `leg` leaves the edge at `s`, whose tangent is `tan`.
fn leaving(leg: &Leg<'_>, s: f64, tan: Vec3) -> Option<Vec3> {
    let n = leg.surface.normal(leg.pc.point(s), [Approach::Above; 2])?;
    Some(
        (n.as_vec().cross(tan) * leg.sense.lo)
            .normalized()?
            .as_vec(),
    )
}

/// The side of the cylinder `rod` the wall `screw` of the fin `leg` stands on beside the edge,
/// `1` outside and `-1` inside (module doc).
fn side(
    w: &Edgewise<'_>,
    leg: &Leg<'_>,
    screw: &Procedural,
    rod: &Cylinder,
    tan: Vec3,
    contact: f64,
) -> Option<f64> {
    let Definition::Sweep(sweep) = screw.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    if m.law().is_some() || leg.stalled {
        return None;
    }
    let profile = sweep.generator_nurbs()?;
    // The row the edge runs along.
    let row = leg.pc.enclose_over(w.lo, w.hi).y;
    let slack = ROW * (1.0 + row.mag());
    if !row.is_finite() || row.hi - row.lo > slack {
        return None;
    }
    // Which way along the profile the wall leaves.
    let s = 0.5 * (w.lo + w.hi);
    let uv = leg.pc.point(s);
    let along = screw_rate(leg.surface, uv)?.dot(leaving(leg, s, tan)?);
    if along == 0.0 {
        return None;
    }
    let range = sweep.range();
    let period = leg.surface.domain().v.period();
    let row = in_range(row, along > 0.0, (range, period), slack)?;
    let knots = || profile.knot_vector().breakpoints().map(|(k, _)| k);
    // The profile from the near end of the row's enclosure on, to the first knot past it. It is
    // started a rounding before that end: a row a unit in the last place short of a knot leaves a
    // piece no parameter parts, which has no coefficients.
    let (start, end) = if along > 0.0 {
        let past = row.hi + slack;
        let end = knots().find(|&k| k > past)?;
        ((row.lo - slack).max(range.min()), end.min(range.max()))
    } else {
        let past = row.lo - slack;
        let end = knots().filter(|&k| k < past).last()?;
        ((row.hi + slack).min(range.max()), end.max(range.min()))
    };
    let (o, k) = (m.origin(), m.axis().as_vec());
    let radius = rod.radius().mm().abs();
    let off = axes_apart(w, (o, k), rod, &profile, contact)?;
    leaves_to(
        &profile,
        ((o, k), radius),
        [start, end],
        [contact - off, contact + off],
    )
}

/// The row `row` of a wall at the profile's own parameters: a wall whose profile closes may have its
/// pcurve any whole number of periods off them. At the profile's own seam it is the end the wall
/// leaves from, the first where `forward`. `None` for a row that is off the profile by more than
/// `slack`.
fn in_range(
    row: Ivl,
    forward: bool,
    (range, period): (Extent1d, Option<f64>),
    slack: f64,
) -> Option<Ivl> {
    let (min, max) = (range.min(), range.max());
    let row = period.map_or(row, |p| {
        let n = if forward {
            ((row.mid() - min + slack) / p).floor()
        } else {
            ((row.mid() - max - slack) / p).ceil()
        };
        row - Ivl::from(n) * Ivl::from(p)
    });
    (row.lo >= min - slack && row.hi <= max + slack).then_some(row)
}

/// The side of the radius about the axis through `o` along `k` that `profile` parts to, run from
/// `start` toward `end`, past every knot between but the last: by no more than `allowed` the other
/// way, and past `asked` (module doc).
fn leaves_to(
    profile: &NurbsCurve<3>,
    ((o, k), radius): ((Point3, Vec3), f64),
    [start, end]: [f64; 2],
    [allowed, asked]: [f64; 2],
) -> Option<f64> {
    if !(allowed > 0.0 && asked < radius) {
        return None;
    }
    let forward = start < end;
    let x = k.normalized()?.any_perp().as_vec();
    let y = k.cross(x);
    let reads = |a: f64, b: f64| {
        let [lo, hi] = [a.min(b), a.max(b)];
        let (gap, weight) = profile.radial_gap(lo, hi, o, x, y, radius)?;
        Some(Stretch {
            gap,
            weight,
            radius,
        })
    };
    // The knots on the way, in the order the wall meets them: what it runs through up to the last
    // of them is read too, not taken as nothing for its length in the parameter.
    let knots = profile.knot_vector().breakpoints().map(|(k, _)| k);
    let mut met: Vec<f64> = knots
        .filter(|&k| k > start.min(end) && k < start.max(end))
        .collect();
    if !forward {
        met.reverse();
    }
    let mut near = Vec::with_capacity(met.len());
    let mut from = start;
    for k in met {
        near.push(reads(from, k)?);
        from = k;
    }
    let mut far = end;
    for _ in 0..=HALVINGS {
        if from == far {
            return None;
        }
        let last = reads(from, far)?;
        if let Some(side) = last.parts(forward, [allowed, asked])
            && near.iter().all(|s| s.holds(side, allowed))
        {
            return Some(side);
        }
        far = 0.5 * (from + far);
    }
    None
}

/// How far at most the axis of `rod` stands off the screw's, through `o` along the unit `k`, where
/// the wall of `profile` is carried to over the edge: at `q` the two distances from an axis differ
/// by at most how far the axes stand apart at `o` and the sine between them times `|q - o|`.
///
/// The screw's motion keeps lengths, so a place of the profile carried over the edge is no farther
/// from the edge's own there than the two stand apart on the profile, which its control points
/// bound (its weights are positive, or [`NurbsCurve::radial_gap`](scx_nurbs::NurbsCurve::radial_gap)
/// gives nothing); and the edge is within `contact` of the wall's row and within its own enclosure.
fn axes_apart(
    w: &Edgewise<'_>,
    (o, k): (Point3, Vec3),
    rod: &Cylinder,
    profile: &NurbsCurve<3>,
    contact: f64,
) -> Option<f64> {
    let over = w.curve.enclose_over(w.lo, w.hi);
    let edge = [(over.x, o.x), (over.y, o.y), (over.z, o.z)]
        .into_iter()
        .map(|(x, o)| (x - Ivl::from(o)).square())
        .fold(Ivl::from(0.0), |s, t| s + t)
        .sqrt()
        .hi;
    let mut points = profile.points().iter().map(|&p| Point3::from_array(p));
    let first = points.next()?;
    // Twice the farthest of them from one: more than any two stand apart.
    let wide = 2.0 * points.map(|p| p.distance(first)).fold(0.0, f64::max);
    let reach = edge + wide + contact;
    let z = rod.frame().z().as_vec();
    let at = rod.frame().origin();
    let rel = o - at;
    let size = Vec3::new(o.x, o.y, o.z).length() + Vec3::new(at.x, at.y, at.z).length();
    let rounding = ROUNDINGS * f64::EPSILON * (reach + size);
    let off = (rel - z * rel.dot(z)).length() + z.cross(k).length() * reach + rounding;
    off.is_finite().then_some(off)
}

/// The wall's rate along its profile at `uv`.
fn screw_rate(surface: &Surface, uv: Point2) -> Option<Vec3> {
    surface.jet::<1>(uv, [Approach::Above; 2]).get(0, 1)
}

/// `f` over a stretch of the profile within one knot span (module doc): its Bernstein coefficients
/// and the weight's, against the cylinder's radius.
struct Stretch {
    gap: Vec<Ivl>,
    weight: Vec<Ivl>,
    radius: f64,
}

impl Stretch {
    /// Whether the profile stands past the radius away from `side` by no more than `allowed`
    /// anywhere in it.
    fn holds(&self, side: f64, allowed: f64) -> bool {
        // `d` is within `c` of the radius where `|f| <= (2 R c - c^2) w^2`.
        let (r, c) = (Ivl::from(self.radius), Ivl::from(allowed));
        let least = self.weight.iter().map(|w| w.lo);
        let least = least.fold(f64::INFINITY, f64::min);
        let within = ((Ivl::from(2.0) * r * c - c * c) * Ivl::from(least).square()).lo;
        let toward = |x: &Ivl| if side > 0.0 { x.lo } else { -x.hi };
        self.gap.iter().map(toward).all(|x| x >= -within)
    }

    /// The sign it parts to, from its start where `forward` and from its end where not, by no more
    /// than `allowed` the other way and by more than `asked` at its far end (module doc); `None`
    /// where it does not show it.
    fn parts(&self, forward: bool, [allowed, asked]: [f64; 2]) -> Option<f64> {
        let bends = self.gap.windows(3).map(|c| match c {
            &[a, b, c] => (c - b) - (b - a),
            _ => Ivl::whole(),
        });
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for x in bends {
            (lo, hi) = (lo.min(x.lo), hi.max(x.hi));
        }
        let side = if lo > 0.0 && lo <= hi {
            1.0
        } else if hi < 0.0 && lo <= hi {
            -1.0
        } else {
            return None;
        };
        let (end, w_end) = if forward {
            (self.gap.last()?, self.weight.last()?)
        } else {
            (self.gap.first()?, self.weight.first()?)
        };
        // `d` is past the radius by more than `c`, to either side, where
        // `|f| > (2 R c + c^2) w^2`.
        let (r, c) = (Ivl::from(self.radius), Ivl::from(asked));
        let past = ((Ivl::from(2.0) * r * c + c * c) * w_end.square()).hi;
        let far = if side > 0.0 { end.lo } else { -end.hi };
        (self.holds(side, allowed) && far > past).then_some(side)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{Approach, Extent1d, Ivl, NurbsCurve, Point3, Vec3, in_range, leaves_to};
    use scx_num::fmath::powi;
    use scx_nurbs::KnotVector;

    /// Two quartic pieces against the radius 5 about z: over `v` in `[0, 2^-42]` the first leaves
    /// inward by `16 h^2 (1 - h)^2` times `dip` and comes back, the second bends out as `h^2`.
    fn two_pieces(dip: f64) -> NurbsCurve<3> {
        let k = powi(2.0, -42);
        let knots = [vec![0.0; 5], vec![k; 4], vec![1.0; 5]].concat();
        // The coefficients of `h^2 (1 - h)^2` and of `h^2`.
        let first = [0.0, 0.0, 1.0 / 6.0, 0.0, 0.0].map(|c| 5.0 - 16.0 * dip * c);
        let second = [0.0, 1.0 / 6.0, 0.5, 1.0].map(|c| 5.0 + c);
        let points = first.into_iter().chain(second).enumerate();
        let points = points.map(|(i, x)| [x, 0.0, i as f64 / 16.0]).collect();
        NurbsCurve::new(KnotVector::new(4, knots).unwrap(), points, None).unwrap()
    }

    /// A closed profile's row is read where the profile is, not at its nearest end: a quarter before
    /// its start is a quarter before its end, and its seam the end the wall leaves from.
    #[test]
    fn a_row_a_period_off_its_profile_is_read_on_it() {
        let range = Extent1d::new(0.0, 1.0).unwrap();
        let at = |v: f64, forward, period| {
            in_range(Ivl::from(v), forward, (range, period), 1e-12).map(Ivl::mid)
        };
        for (v, forward, want) in [
            (-0.25, true, 0.75),
            (-0.25, false, 0.75),
            (2.75, true, 0.75),
            (1.0, true, 0.0),
            (0.0, true, 0.0),
            (0.0, false, 1.0),
            (1.0, false, 1.0),
        ] {
            assert_eq!(at(v, forward, Some(1.0)), Some(want), "{v} {forward}");
        }
        assert_eq!(at(-0.25, true, None), None);
        assert_eq!(at(0.25, true, None), Some(0.25));
    }

    /// A knot span as short as the rounding of a parameter still has a shape: where the wall runs
    /// a millimetre inward in it the order is not told by the span past it, and where it stays within
    /// what is allowed it is.
    #[test]
    fn a_wall_that_dips_in_a_span_shorter_than_rounding_is_not_ordered_past_it() {
        let (axis, bands) = (((Point3::ORIGIN, Vec3::Z), 5.0), [1e-5; 2]);
        for (dip, want) in [(1.0, None), (0.5e-5, Some(1.0))] {
            let there = two_pieces(dip);
            assert_eq!(leaves_to(&there, axis, [0.0, 1.0], bands), want, "{dip}");
            // The same wall run the other way.
            let back = there.reversed();
            let [lo, hi] = [back.domain().min(), back.domain().max()];
            assert_eq!(leaves_to(&back, axis, [hi, lo], bands), want, "{dip}");
        }
        let p = two_pieces(1.0).point(powi(2.0, -43), Approach::Above);
        assert!((p.unwrap()[0] - 4.0).abs() < 1e-9);
    }

    /// The far end is past the radius by the contact tolerance and the axes' distance together:
    /// `x = 5 + 1.4 c h^2`, `c` the tolerance, is past `c` and, with the axes `0.75 c` apart toward it,
    /// still inside the cylinder's own reach.
    #[test]
    fn a_wall_is_past_the_cylinder_only_by_more_than_the_axes_stand_apart() {
        let (axis, c) = (((Point3::ORIGIN, Vec3::Z), 5.0), 1e-5);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        for (tip, want) in [(1.4, None), (1.8, Some(1.0))] {
            let points = [0.0, 0.0, tip * c].map(|x| [5.0 + x, 0.0, x / c]).to_vec();
            let wall = NurbsCurve::new(knots.clone(), points, None).unwrap();
            let bands = [0.25 * c, 1.75 * c];
            assert_eq!(leaves_to(&wall, axis, [0.0, 1.0], bands), want, "{tip}");
        }
    }
}
