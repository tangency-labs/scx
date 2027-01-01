// Written for solidcorex. Apache-2.0.
//! The check of a stated [`Fact::TangentAlong`](crate::Fact::TangentAlong) in stage 4 where the
//! support is a cone (row PF6586): the round a ball leaves rolling inside a cone meets that cone
//! only along its rail. [`crate::tangent_along`] is the same check against a plane, read from
//! the round's net alone; no control row of the net lies on a cone, so this one reads the
//! round's definition.
//!
//! # The proof
//!
//! The round is a [`Blend`] of a circular section and a constant radius `r`, one of its supports
//! the very cone the other face lies on (the surface the ball rolls on, not one it stands for),
//! its ball on the cone's inner side. Each point of its
//! surface lies on the ball of radius `r` about a centre `c` standing `r` off the cone at the
//! rail's point `f` there ([`Blend`]'s definition of a station). Write `h` for the distance
//! inside the cone's surface, of the nappe `f` is on, `a` for the cone's half-angle and `R` for
//! the distance of `f` from the axis.
//!
//! - The inward normal at `f` runs through `c` and meets the axis at `q`, `R / cos a` from `f`.
//!   The ball about `q` of that radius `P` lies in the cone, tangent to it along `f`'s circle.
//!   It holds the round's ball where `r < P`, the two tangent at `f`.
//! - A point `p` of the round's ball at the angle `x` from `f` about `c` has
//!   `|p - q|² = P² - 2 r (P - r) (1 - cos x)`, so `h(p) >= P - |p - q| >= k r (1 - cos x)`,
//!   `k = 1 - r / P`. Nor does the cone's other nappe meet `p`: it is outside this one.
//! - So `h = 0` only at `x = 0`, the rail: the surfaces meet nowhere else, at whatever
//!   section, and the round stands past the cone nowhere.
//! - The net read for the round is within `e` of the definition, `e` the net's bound and the
//!   distance between the face's cone and the support's ([`apart`]: one cone, its frame turned
//!   about the axis or placed elsewhere along it), with what the check against a plane counts
//!   too: how far a point of the round's face may lie from the net's points over its domain
//!   ([`NetRead::strayed`], row PF6977), and how far each cone's own points stand off the cone
//!   about its stored axis, whose frame is square only up to rounding ([`leaning`], as row
//!   PF6987 has it for a plane). So the net stands past the cone by no more
//!   than `e`, and a point it shares with the cone has `k r (1 - cos x) <= e`: it is along the
//!   rail, in a strip where the two are within `e / k + e` of each other (the tangent plane at
//!   `f` is outside the cone).
//! - For `k` at least a half (`P >= 2 r`) they are within `2 e`. A shared point's own `p` has
//!   `h <= e`, and `h` grows with `x` along a section up to it, so no point of the definition
//!   nearer the rail is deeper. It grows: `h` is the least distance to the cone's tangent
//!   planes. For the plane that is least at `p`, let `y` be its normal's angle from the one at
//!   `f` and `b` the part of that turn against the section's direction (`b <= 1`). The plane
//!   stands at least `P` from `q`, so `P - (P - r) cos y` from `c`, and is no farther from `p`
//!   than the one at `f`, so `tan(y / 2) (P / r - 1 + cos x) <= b sin x`. With `P / r >= 2` that
//!   is `y <= x`, and `h` changes along the section by `r (sin x cos y - b cos x sin y) >= 0`.
//! - That distance, `2 e` or `e / k + e`, rounded up, at most the pair's coincidence: where the
//!   net does cross the cone in the strip it is on it by the pair's own reading, and the rail,
//!   which stage 2's edge-face test answers, is the one place they meet. No crossing outside the
//!   strip is left to search for.
//!
//! `R` is bounded below over the whole rail, from the control points of the net's two end rows
//! (one of them is the rail within `e`) span by span: a rational curve of positive weights lies
//! in their hull, so its distance from the axis is at least theirs along any one direction
//! square to the axis. That it is positive also keeps the rail on one nappe, off the apex, so
//! the side read at one of its points is the side everywhere.
//!
//! **The net's bound.** Certified, the check proves. Where the net is a sampled fit, or its
//! certificate stopped at its rounding floor (a round of this size on a cone does), the check
//! holds as far as the net's estimate does and is no proof ([`Contact::Estimated`]): the pair,
//! and with it the result, owes [`scx_num::cert::Owed::TangentContact`], the contact line's
//! distance from both surfaces, in every proof mode. The debt is the contact's own, not read off
//! the round's rail: a Boolean the round has been through keeps its net and writes the rail's
//! records anew, so that the rail of a region cut out of a body names no debt of the net, or
//! another one.

use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Section, Size, Support};
use scx_surface::{Cone, Definition, NetProof, Surface};

use crate::tangent_along::NetRead;

/// What the check of a round against its cone found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Contact {
    /// The two meet only along the rail.
    Proved,
    /// They do as far as the net's sampled distance holds, not a bound: the pair owes
    /// [`Owed::TangentContact`](scx_num::cert::Owed::TangentContact).
    Estimated,
    /// Not this case, or not proved. It refutes nothing.
    NoProof,
}

/// Whether `round`, its face read as `read`, and `cone` meet only along the round's rail on the
/// cone, `reach` the pair's coincidence (module docs).
pub(crate) fn meets_along(cone: &Cone, round: &Surface, read: &NetRead<'_>, reach: f64) -> Contact {
    let Surface::Procedural(p) = round else {
        return Contact::NoProof;
    };
    let Definition::Blend(b) = p.definition() else {
        return Contact::NoProof;
    };
    let base = b.base();
    let blend = base.blend();
    // The definition as built: a placed one's supports are not where the face is, and one cut
    // or run on across the section ends on no rail.
    // So does one held on an edge, which is tangent to one of them.
    if *b.place() != Affine::IDENTITY || b.across().is_some() || !blend.two_sided() {
        return Contact::NoProof;
    }
    let (Section::Circle, Size::Constant(r)) = (blend.section(), blend.size()) else {
        return Contact::NoProof;
    };
    let r = r.mm();
    let t = base.along().min();
    let Some(between) = blend
        .supports()
        .iter()
        .filter(|s| s.leads().is_empty())
        .find_map(|s| stands_inside(cone, s, t, base.net()))
    else {
        return Contact::NoProof;
    };
    let (bound, found) = if let NetProof::Certified { bound } = p.proof() {
        (bound, Contact::Proved)
    } else {
        // no bound: the estimate of a net built deferred or by the sampled fit, or that of one
        // whose certificate stopped at its rounding floor, every span there sampled
        let estimate = base
            .deferred()
            .map(|(most, _)| most)
            .or_else(|| base.sampled())
            .or_else(|| base.floor_sampled_over(base.along(), false, 0.5 * reach));
        let Some(most) = estimate else {
            return Contact::NoProof;
        };
        (most, Contact::Estimated)
    };
    let Some(strayed) = read.strayed() else {
        return Contact::NoProof;
    };
    let e = (Ivl::from(bound) + Ivl::from(between) + Ivl::from(strayed)).hi;
    let Some(least) = least_radius(cone, base.net()) else {
        return Contact::NoProof;
    };
    let slope = Ivl::from(cone.slope());
    // 1 / cos a
    let sec = (Ivl::from(1.0) + slope * slope).sqrt();
    let to_axis = (Ivl::from(least) - Ivl::from(e)) * sec;
    if !(e.is_finite() && to_axis.lo > r) {
        return Contact::NoProof;
    }
    if strip(e, r, to_axis).is_some_and(|wide| wide <= reach) {
        found
    } else {
        Contact::NoProof
    }
}

/// How far apart the net and the cone may stand between the rail and a point they share, rounded
/// up (module docs): `2 e` where `k = 1 - r / to_axis` is at least a half, else `e / k + e`.
/// `None` where `k` is not proved positive, or the strip not under a quarter turn of the ball.
fn strip(e: f64, r: f64, to_axis: Ivl) -> Option<f64> {
    let k = Ivl::from(1.0) - Ivl::from(r) / to_axis;
    let across = Ivl::from(e) / k;
    let e = Ivl::from(e);
    let wide = if k.lo >= 0.5 { e + e } else { across + e }.hi;
    (k.lo > 0.0 && across.hi < r && wide.is_finite()).then_some(wide)
}

/// The row of `round`'s surface that is its rail on `cone`, by its second parameter: a section
/// runs from the ball's foot on the first support, at 0, to that on the second, at 1
/// ([`scx_surface::blend::SectionCurve`]), and the face's surface takes that parameter negated
/// where it is flipped. Of the whole definition, whatever part of it a face holds: a face trimmed
/// short of the row holds none of the rail. `None` where neither support is the cone, or both.
pub(crate) fn rail_row(cone: &Cone, round: &Surface) -> Option<f64> {
    let Surface::Procedural(p) = round else {
        return None;
    };
    let Definition::Blend(b) = p.definition() else {
        return None;
    };
    let base = b.base();
    if b.across().is_some() || !base.blend().two_sided() {
        return None;
    }
    let t = base.along().min();
    let [first, second] = base
        .blend()
        .supports()
        .each_ref()
        .map(|s| s.leads().is_empty() && stands_inside(cone, s, t, base.net()).is_some());
    let foot = match (first, second) {
        (true, false) => 0.0,
        (false, true) => 1.0,
        _ => return None,
    };
    let [_, flipped] = b.flip();
    Some(if flipped { -foot } else { foot })
}

/// Where `s` is `cone` with the ball on its inner side, read at the rail's `t`: how far the two
/// cones may stand apart over `net`.
///
/// The support's own surface only, not the cone it may stand for ([`Support::analytic`]): the ball
/// is tangent to the surface it rolls on, and the rail is in that surface's parameters. A stand-in
/// is proved within a distance and to the same side, which bounds neither the angle at the foot
/// nor where the cone's parameters are.
fn stands_inside(cone: &Cone, s: &Support, t: f64, net: &NurbsSurface<3>) -> Option<f64> {
    let Surface::Cone(of) = s.surface() else {
        return None;
    };
    let between = apart(cone, of, net)?;
    let uv = s.rail().point(t);
    let n = of.normal(uv)?;
    let v = of.point(uv) - of.frame().origin();
    let z = *of.frame().z();
    let out = v - z * v.dot(z);
    (Vec3::from(n).dot(out) * s.side().sign() < 0.0).then_some(between)
}

/// An upper bound of the distance from a point of `of` to `cone`, over the ball about `of`'s
/// origin that holds `net`: at a height `h` up `of`'s axis the point's height and its distance
/// from the axis differ between the two frames by no more than the axes' offset and `L` times
/// the angle between them, and the two radii there by the difference at the origin and `L`
/// times that of the slopes. What the points of each stray from the cone about its axis comes on
/// top ([`leaning`]). `None` where a bound is not finite.
fn apart(cone: &Cone, of: &Cone, net: &NurbsSurface<3>) -> Option<f64> {
    let v3 = |x: f64, y: f64, z: f64| [Ivl::from(x), Ivl::from(y), Ivl::from(z)];
    let less = |a: [Ivl; 3], b: [Ivl; 3]| {
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        [ax - bx, ay - by, az - bz]
    };
    let dot = |a: [Ivl; 3], b: [Ivl; 3]| {
        let ([ax, ay, az], [bx, by, bz]) = (a, b);
        ax * bx + ay * by + az * bz
    };
    let len = |a: [Ivl; 3]| dot(a, a).sqrt();
    let (o, p) = (cone.frame().origin(), of.frame().origin());
    let (z, w) = (*cone.frame().z(), *of.frame().z());
    let (z, w) = (v3(z.x, z.y, z.z), v3(w.x, w.y, w.z));
    let p = v3(p.x, p.y, p.z);
    let mut reach = Ivl::from(0.0);
    for q in net.points().points() {
        let l = len(less(v3(q[0], q[1], q[2]), p));
        if l.hi.is_nan() {
            return None;
        }
        if l.hi > reach.hi {
            reach = Ivl::from(l.hi);
        }
    }
    let from = less(p, v3(o.x, o.y, o.z));
    let up = dot(from, z);
    let [zx, zy, zz] = z;
    let side = len(less(from, [zx * up, zy * up, zz * up]));
    let (sc, so) = (Ivl::from(cone.slope()), Ivl::from(of.slope()));
    let wide = Ivl::from(cone.radius().mm()) + sc * up - Ivl::from(of.radius().mm());
    let most = |x: Ivl| Ivl::from(x.lo.abs().max(x.hi.abs()));
    let lean = len(less(z, w));
    let stray = reach * leaning(of.frame()) + (reach + len(from)) * leaning(cone.frame());
    let gap = side
        + most(wide)
        + reach * most(sc - so)
        + reach * lean * (Ivl::from(1.0) + most(sc))
        + stray;
    gap.hi.is_finite().then_some(gap.hi)
}

/// How far a point of a cone (or cylinder) placed by `frame` may stand off the cone about its stored axis `Z` with its radius and
/// slope, for each unit of the point's distance from the origin. The point is
/// `o + rho (X cos u + Y sin u) + v Z`: with the axes unit and square to the bit it is on that
/// cone. `X cos u + Y sin u` rises along `Z` by at most `|X.Z| + |Y.Z|` and its length is off one
/// by at most `||X|² - 1| + ||Y|² - 1| + |X.Y|`, `v Z` is off `v` by `||Z|² - 1|`, and `rho` and
/// `|v|` are each under twice the distance, the axes square within a small tolerance.
pub(crate) fn leaning(frame: &Frame) -> Ivl {
    let [x, y, z] = [*frame.x(), *frame.y(), *frame.z()];
    let dot = |a: Vec3, b: Vec3| {
        Ivl::from(a.x) * Ivl::from(b.x)
            + Ivl::from(a.y) * Ivl::from(b.y)
            + Ivl::from(a.z) * Ivl::from(b.z)
    };
    let one = Ivl::from(1.0);
    let off = [
        dot(x, z),
        dot(y, z),
        dot(x, y),
        dot(x, x) - one,
        dot(y, y) - one,
        dot(z, z) - one,
    ];
    let sum = off
        .into_iter()
        .fold(Ivl::from(0.0), |s, d| s + Ivl::from(d.mag()));
    Ivl::from(2.0) * sum
}

/// A lower bound of the distance from `cone`'s axis to the net's two end rows, `v` at its least
/// and greatest: `None` where a span of them is not proved off the axis.
fn least_radius(cone: &Cone, net: &NurbsSurface<3>) -> Option<f64> {
    let (o, z) = (cone.frame().origin(), *cone.frame().z());
    let along = net.knot_vector(ParamAxis::U);
    let (nu, nv) = (
        along.point_count(),
        net.knot_vector(ParamAxis::V).point_count(),
    );
    let points = net.points().points();
    if let Some(w) = net.weights()
        && !w.points().iter().all(|w| *w > 0.0)
    {
        return None;
    }
    let p = along.degree();
    let mut least = f64::INFINITY;
    for j in [0, nv.checked_sub(1)?] {
        // every run of `p + 1` control points: each span's are one of them
        for first in 0..nu.checked_sub(p)? {
            let mut from = Vec::with_capacity(p + 1);
            for i in first..=first + p {
                let q = points.get(i * nv + j)?;
                from.push([
                    Ivl::from(q[0]) - Ivl::from(o.x),
                    Ivl::from(q[1]) - Ivl::from(o.y),
                    Ivl::from(q[2]) - Ivl::from(o.z),
                ]);
            }
            // their mean direction square to the axis; any would do
            let mean = from.iter().fold(Vec3::ZERO, |m, q| {
                let [x, y, z] = q.map(Ivl::mid);
                m + Vec3::new(x, y, z)
            });
            let d = mean - z * mean.dot(z);
            // square to the axis and of unit length but for rounding, which the bound pays
            let dot = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| a * x + b * y + c * z;
            let axis = [z.x, z.y, z.z].map(Ivl::from);
            let [dx, dy, dz] = [d.x, d.y, d.z].map(Ivl::from);
            let up = dot([dx, dy, dz], axis) / dot(axis, axis);
            let [ax, ay, az] = axis;
            let d = [dx - ax * up, dy - ay * up, dz - az * up];
            let len = dot(d, d).sqrt();
            for q in &from {
                let x = dot(*q, d) / len;
                // NaN is no bound either
                if x.lo.is_nan() || x.lo <= 0.0 {
                    return None;
                }
                least = least.min(x.lo);
            }
        }
    }
    least.is_finite().then_some(least)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;

    /// A ball less than half the size of the one that touches the cone all round: `2 e`. A larger
    /// one, `k` two fifths: `e / k + e`, past the reach though `e` is under half of it. At one half
    /// itself, which rounding leaves open, the wider one.
    #[test]
    fn the_strip_counts_the_nets_own_distance_too() {
        // each a bound, rounded up
        for (e, r, want) in [(0.45, 4.9, 0.9), (0.45, 5.0, 1.35), (0.35, 6.0, 1.225)] {
            let wide = strip(e, r, Ivl::from(10.0)).unwrap_or(f64::NAN);
            assert!((want..want + 1e-12).contains(&wide), "{e} {r}: {wide}");
        }
        assert_eq!(strip(0.1, 10.0, Ivl::from(10.0)), None);
    }

    /// A cone's points stand off the cone about its stored axis by no more than [`leaning`] says,
    /// where its frame is square only up to rounding: `X` leans `1e-15` along `Z`, and a point
    /// `1e10` out is `1e-5` up from where a square frame has it.
    #[test]
    fn a_leaning_frame_is_counted() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector3d::Point3;
        let on = |lean: f64| {
            let x = Vec3::new(1.0, 0.0, lean);
            let Ok(frame) = Frame::from_axes(Point3::ORIGIN, x, Vec3::Z) else {
                unreachable!("a frame")
            };
            let Ok(cone) = Cone::new(frame, Length::from_mm(1e10), -0.5, Sense::Forward) else {
                unreachable!("a cone")
            };
            cone
        };
        let leans = on(1e-15);
        let up = leans.point(scx_num::vector2d::Point2::new(0.0, 0.0)).z;
        assert!(up > 0.99e-5, "{up}");
        assert!((leaning(leans.frame()) * Ivl::from(1e10)).lo >= up);
        // a square frame pays the rounding of the sums alone
        assert!(leaning(on(0.0).frame()).hi < 1e-14);
    }

    /// A support that is the cone is read; one that is the cone's image and stands for it, proved,
    /// is not, by the contact or by its line: its rail is in the image's own parameters.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_support_that_only_stands_for_the_cone_is_not_read() {
        use scx_curve::{Curve2, Line2};
        use scx_num::budget::{Budget, Stop};
        use scx_num::extent2d::Extent2d;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::{Accuracy, Length};
        use scx_num::vector2d::Vec2;
        use scx_surface::StandIn;
        use scx_surface::blend::Side;
        use std::sync::Arc;

        let Ok(cone) = Cone::new(Frame::WORLD, Length::from_mm(100.0), -0.5, Sense::Forward) else {
            unreachable!("a cone")
        };
        let over = Extent2d::from_bounds(0.2, 10.0, 1.2, 90.0).unwrap();
        let of = Surface::Cone(cone);
        let net = of.to_nurbs(&over).unwrap();
        let image = Surface::Nurbs(Arc::new(net.clone()));
        let within = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let claim = StandIn::proved(
            &image,
            of.clone(),
            net.domain(),
            within,
            within,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // up the middle of the cone, in the parameters of either
        let rail = |e: Extent2d| Curve2::Line(Line2::new(e.mid(), Vec2::new(0.0, 1.0)).unwrap());
        let (own, others) = (rail(over), rail(net.domain()));
        let real = Support::new(Arc::new(of), Side::Back, own);
        let stands = Support::standing_for(Arc::new(image), Side::Back, others, claim);
        assert!(stands.analytic().is_some());
        assert!(stands_inside(&cone, &real, 0.0, &net).is_some());
        assert_eq!(stands_inside(&cone, &stands, 0.0, &net), None);
    }

    /// The depth inside the cone grows along every section from the rail, as the module's proof
    /// has it for `P >= 2 r`: a cone of slope -1/2 at 50 from its axis, `r` just under `P / 2`.
    #[test]
    fn the_depth_grows_along_a_section() {
        let (big, slope) = (50.0_f64, -0.5_f64);
        let sec = (1.0 + slope * slope).sqrt();
        let r = 0.499 * big * sec;
        // the inward normal at (big, 0, 0) and two directions square to it
        let n = Vec3::new(-1.0, 0.0, slope) * (1.0 / sec);
        let (up, round) = (
            Vec3::new(slope, 0.0, 1.0) * (1.0 / sec),
            Vec3::new(0.0, 1.0, 0.0),
        );
        for k in 0..64 {
            let turn = f64::from(k) * std::f64::consts::TAU / 64.0;
            let u = up * fmath::cos(turn) + round * fmath::sin(turn);
            let mut last = 0.0;
            for i in 1..=100 {
                let x = f64::from(i) * 0.01;
                let p = u * (r * fmath::sin(x)) + n * (r * (1.0 - fmath::cos(x)));
                let wide = ((big + p.x) * (big + p.x) + p.y * p.y).sqrt();
                let deep = (big + slope * p.z - wide) / sec;
                assert!(deep > last, "{turn} {x}: {deep} after {last}");
                last = deep;
            }
        }
    }
}
