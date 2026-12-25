// Written for solidcorex. Apache-2.0.

//! The closed-form run of a round over a mitre seam between two cylinders of one radius whose
//! axes meet (pin #26424, row `PF1862`; ruled 12-07).
//!
//! The ball of radius `R` between two such cylinders of radius `r` (both rounds convex, the
//! ball inside both) has its centre on the seam's ellipse scaled about the axes' meeting point
//! `O` by `k = 1 - R / r` ([`crate::trace`]'s `centre::mitre`, the run's spine). Its foot on
//! each cylinder is the centre moved radially out from that cylinder's axis by the factor
//! `1 / k`: with `w = c - O` and `z` the axis,
//!
//! `foot - O = B(w) = w + (1/k - 1) (w - (w . z) z)`,
//!
//! an affine map of the spine's point. So each rail is an ellipse, the image of the spine's
//! (centred at `O` on the axis, on the spine's own parameter), and its pcurve on the cylinder
//! is the closed form of an oblique section ([`scx_surface::pcurve_of`]). The seam's minor axis
//! is square to both axes, so `B` keeps the spine's two axes square: the rail's axes are the
//! images of the spine's. Nothing is marched: the pin traces the round on the supports'
//! offsets, whose meeting is the spine, and closes it with its tangent end piece; here the
//! round's rails are exact.
//!
//! Row `PF2221`: where the seam is kept as a rational quadratic arc of its ellipse (the pin's
//! own bodies), the spine is that arc scaled about `O` and each rail its image under the
//! affine map `O + B(c - O)`, a rational quadratic on the same parameter; its pcurve is the
//! curve through the cylinder's chart ([`scx_surface::pcurve_of`], an `OnChart`), and the
//! closing knot's bound reads that pcurve's second derivative, enclosed near the tip.
//!
//! The rails meet where the spine's point is square to both axes, the end of the seam where
//! the two cylinders touch: there the round vanishes
//! ([`TraceEnd::Vanishes`](crate::TraceEnd::Vanishes)), as the lune's tip ([`super::still`]).
//! The run is taken where one end of the edge is that tip and the other is joined, as the
//! lune is. At the tip the station system is singular (the feet meet), so the round's net is
//! certified up to a knot short of it and closed there by the pin's tangent piece
//! ([`close`]), the knot placed from the closed form. The bound is the closed form's at the rounding level (the module docs of
//! [`super`]): the largest distance, at the run's ends and middle and between, from a rail's
//! point to the exact foot of the centre on its cylinder, and how far that foot is off `R`.

use core::f64::consts::FRAC_PI_2;
use scx_brep::UvSide;
use scx_curve::{Curve, Curve2, Ellipse, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Section, Size, TangentClose};
use scx_surface::{Cylinder, Surface};

use super::still::{Turned, on_rim};
use super::{Ask, Rail3, Shape, foot_on, rounding, up};
use crate::TraceError;
use crate::chain::curve_of;

/// The points the bound is read at along the run, ends included.
const READS: usize = 9;

/// The mitre seam's closed-form run (module docs) with the end its round vanishes at, or
/// `None` where `ask` is no such run: its spine neither an ellipse nor a NURBS curve, its
/// supports not two cylinders of one radius whose axes pass through the spine's centre (an
/// ellipse's own, a NURBS spine's the axes' meeting point, [`axes_meet`]), the spine not the
/// centres of the ball of its size on them, no end the tip with the other joined, a rail's
/// middle not inside its face or its joined end not on its face's rim there.
///
/// Row `PF2221`: the pin's own bodies keep the seam as a rational quadratic arc of its
/// ellipse, so the spine ([`crate::trace`]'s `centre::mitre`, the seam scaled about `O`) is
/// one too, on the seam's parameter. Each rail is then the spine's image under the affine
/// map `c -> O + B(c - O)` ([`Curve::transformed`]: control points mapped, weights and knots
/// kept), a rational quadratic on the same parameter, exact as the ellipse rails are.
pub(super) fn seam(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Turned, usize)>, TraceError> {
    let (Section::Circle, Size::Constant(radius)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    let ball = radius.mm();
    let Some(spine) = ask.blend.spine().single() else {
        return Ok(None);
    };
    if !matches!(spine, Curve::Ellipse(_) | Curve::Nurbs(_)) {
        return Ok(None);
    }
    // the run is the edge's own interval (the asked limits reach past an unjoined end)
    let (_, lims) = curve_of(ask.body, ask.edge)?;
    let tm = 0.5 * (lims[0] + lims[1]);
    let supports = ask.blend.supports();
    let cylinders = supports.each_ref().map(|s| match s.surface() {
        Surface::Cylinder(c) => Some(*c),
        _ => None,
    });
    let [Some(c0), Some(c1)] = cylinders else {
        return Ok(None);
    };
    let r = c0.radius().mm();
    if !((r - c1.radius().mm()).abs() <= ask.tol && ball < r) {
        return Ok(None);
    }
    let o = match spine {
        Curve::Ellipse(e) => e.frame().origin(),
        _ => match axes_meet(&c0, &c1, ask.tol) {
            Some(o) => o,
            None => return Ok(None),
        },
    };
    let axes = [c0, c1].map(|c| c.frame().z().as_vec());
    for (c, z) in [c0, c1].iter().zip(axes) {
        let w = o - c.frame().origin();
        if !((w - z * w.dot(z)).length() <= ask.tol) {
            return Ok(None);
        }
    }
    // the spine holds the centres: at its middle, `r - R` off each axis
    let k = 1.0 - ball / r;
    let mid = spine.point(tm) - o;
    for z in axes {
        if !(((mid - z * mid.dot(z)).length() - k * r).abs() <= ask.tol) {
            return Ok(None);
        }
    }
    // each rail: the spine through the radial map out from its axis
    let out = 1.0 / k - 1.0;
    let rails = match spine {
        Curve::Ellipse(e) => ellipse_rails(e, axes, out),
        _ => image_rails(spine, o, axes, out),
    };
    let Some(rails) = rails else {
        return Ok(None);
    };
    let [rail0, rail1] = &rails;

    // the tip: the edge's end where the rails meet; the other end joined
    let Some(edge) = ask.body.edge(ask.edge) else {
        return Ok(None);
    };
    let vs = [edge.start(), edge.end()];
    let meets = |end: usize| {
        let (Some(&t), Some(v)) = (lims.get(end), vs.get(end)) else {
            return false;
        };
        (rail0.point(t) - rail1.point(t)).length() <= ask.tol
            && (rail0.point(t) - v.point()).length() <= ask.tol
    };
    let tip = match (meets(0), meets(1)) {
        (true, false) => 0,
        (false, true) => 1,
        _ => return Ok(None),
    };
    let joined = 1 - tip;
    let joins = |end: usize| ask.joins.get(end).copied().flatten();
    let (Some(v_joined), Some(&t_joined)) = (vs.get(joined), lims.get(joined)) else {
        return Ok(None);
    };
    if joins(joined).is_none() || joins(tip).is_some() {
        return Ok(None);
    }

    // the bound, closed form: each rail against the exact foot of the centre along the run
    let [lo, hi] = lims;
    let mut bound = 0.0_f64;
    let mut scale = o.to_vec().length() + r;
    for (j, (s, rail)) in supports.iter().zip(&rails).enumerate() {
        for i in 0..READS {
            let t = lo + (hi - lo) * (i as f64) / ((READS - 1) as f64);
            let c = spine.point(t);
            let p = rail.point(t);
            let Some(foot) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            let off = ((foot.1 - c).length() - ball).abs();
            bound = bound.max((p - foot.1).length()).max(off);
            scale = scale.max(p.to_vec().length());
        }
        let near = ask.seeds.get(j).copied();
        let Some(at) = foot_on(s.surface(), rail.point(tm), near, budget, stop)? else {
            return Ok(None);
        };
        if side(j, at.0)? != UvSide::Inside {
            return Ok(None);
        }
        if !on_rim(ask, j, v_joined.id(), rail.point(t_joined), budget, stop)? {
            return Ok(None);
        }
    }
    let shape = Shape {
        rails: rails.into_iter().map(Rail3::Curve).collect(),
        bound: up(2.0 * bound + rounding(scale)),
        scale,
        round: None,
        pole: None,
        rim: Vec::new(),
    };
    Ok(Some((
        Turned {
            centre: None,
            blend: ask.blend.clone(),
            lims,
            tm,
            shape,
            sampled: None,
        },
        tip,
    )))
}

/// The rails of an ellipse spine: each the spine's ellipse through the radial map out from its
/// axis by `1 + out` ([`seam`]). The seam's minor axis is square to both axes, so the map
/// keeps the spine's two axes square: the rail's axes are their images, on the spine's own
/// angle parameter.
fn ellipse_rails(spine: &Ellipse, axes: [Vec3; 2], out: f64) -> Option<[Curve; 2]> {
    let f = spine.frame();
    let o = f.origin();
    let sign = spine.sense().sign();
    let semi = [
        f.x().as_vec() * spine.semi_x().mm(),
        f.y().as_vec() * (spine.semi_y().mm() * sign),
    ];
    let rail = |z: Vec3| {
        let [x, y] = semi.map(|v| v + (v - z * v.dot(z)) * out);
        let (xu, zu) = (x.normalized()?, x.cross(y).normalized()?);
        let frame = Frame::new(o, zu.as_vec(), xu.as_vec())?;
        Ellipse::new(
            frame,
            Length::from_mm(x.length()),
            Length::from_mm(y.length()),
            Sense::Forward,
        )
        .ok()
        .map(Curve::Ellipse)
    };
    let [z0, z1] = axes;
    Some([rail(z0)?, rail(z1)?])
}

/// The rails of a NURBS spine (row `PF2221`): each the spine's image under
/// `c -> o + B(c - o)`, `B(w) = w + out (w - (w . z) z)` the radial map out from the axis
/// `z` through `o`, on the spine's own parameter (an affine map moves a NURBS curve's
/// control points and keeps its weights and knots). `None` where the map moves the
/// parameter.
fn image_rails(spine: &Curve, o: Point3, axes: [Vec3; 2], out: f64) -> Option<[Curve; 2]> {
    let rail = |z: Vec3| {
        let b = |w: Vec3| w + (w - z * w.dot(z)) * out;
        let [bx, by, bz] = [Vec3::X, Vec3::Y, Vec3::Z].map(b);
        let w = o.to_vec();
        let origin = o - (bx * w.x + by * w.y + bz * w.z);
        let map = Affine::from_axes(bx, by, bz, origin);
        match spine.transformed(&map) {
            Ok((rail, shift)) if shift == ParamShift::NONE => Some(rail),
            _ => None,
        }
    };
    let [z0, z1] = axes;
    Some([rail(z0)?, rail(z1)?])
}

/// Where the axes of the cylinders `a` and `b` meet: the middle of their nearest points, where
/// those are within `tol` of each other. `None` for parallel axes (no one nearest pair).
pub(crate) fn axes_meet(a: &Cylinder, b: &Cylinder, tol: f64) -> Option<Point3> {
    let (p, u) = (a.frame().origin(), a.frame().z().as_vec());
    let (q, v) = (b.frame().origin(), b.frame().z().as_vec());
    let w = p - q;
    let c = u.dot(v);
    let square = 1.0 - c * c;
    let s = (c * v.dot(w) - u.dot(w)) / square;
    let t = (v.dot(w) - c * u.dot(w)) / square;
    let (x, y) = (p + u * s, q + v * t);
    ((x - y).length() <= tol && x.is_finite() && y.is_finite()).then(|| x + (y - x) * 0.5)
}

/// The seam's closing piece at the tip (ruled 12-07, option (a)): the pin's tangent close
/// ([`Blend::tangent_close`]) from a knot `dt` short of the tip, the rails exact up to it.
///
/// The knot is placed up front from the closed form. Each rail runs on its cylinder at the
/// angle `phi = +-t + c` (its radial part is the cylinder's circle, so the ellipse's two
/// semi-axes' radial parts are square and of length `r`), its height `h(t)` along the axis
/// a sinusoid of amplitude `A = |(X . z, Y . z)|`. A straight piece parts from the rail by
/// at most `max|u''| dt^2 / 8` in `u` (`u(phi)` the arcs map, `C^1` across its breaks, its
/// second derivative enclosed over one arc, [`Arcs::parameter_jet`]), which is at most
/// `r * rates_most[0]` per unit of `u` on the cylinder, and by at most `A dt^2 / 8` in `v`,
/// the axial length: `reach` is the largest `dt` whose sum stays within `room`, what the
/// run's tolerance leaves past its bound (the rails are certified within the tolerance,
/// [`crate::Run`]); never more than half the run. A knot closer to the tip is not certified
/// on the near-radius seams (45 degrees, `R = 1.995`: `Undecided` at `dt = 2e-4`, certified
/// from `1e-3` out; row `PF5268`: the knot at `t = 0.99967`).
///
/// The piece is the parabola from the knot's feet along their derivative to the tip's (row
/// `PF5223`). Per coordinate its error `e` (rail less parabola) is naught at both ends with a
/// naught derivative at the knot, and `e''` is the rail's second derivative less the
/// parabola's, a weighted mean of the rail's over the piece (`2 (f(h) - f(0) - f'(0) h) /
/// h^2`, weights `2 (h - s) / h^2`); so `|e''|` is at most the spread of the rail's second
/// derivative over the piece, and `|e| <= spread dt^2 / 8`. The spread is that of the
/// pcurve's second derivative enclosed over the `reach` next to the tip, `r * rates_most[0]`
/// times its `u` part's plus its `v` part's, and `dt` the largest within `room` by it, never
/// past `reach` (where it was enclosed). Near the tip the second derivative barely moves, so
/// `dt` is `reach`; bounding by twice its size instead halved the room and put the knot
/// where its station is not certified (row `PF5268`). Returned with the gap it adds to the
/// run's bound, with the parabola's lean off the rail's own derivative (the knot's enclosure
/// of it, `dt / 4` times its radius).
///
/// A NURBS spine's rail (row `PF2221`) is read the same way, with `max|u''|` and `max|v''|`
/// of its pcurve (the curve through the cylinder's chart) enclosed over the half of the run
/// next to the tip, where the knot lies, through the rail's control hulls, and its spread
/// over the reach through them too.
///
/// `None` where a rail is not an ellipse, or a NURBS curve with a chart pcurve, on a cylinder
/// (not this module's run), its enclosure is not finite, or no room is left.
///
/// # Errors
///
/// [`TraceError::Station`] where the knot's station is not certified, [`TraceError::Rail`]
/// where its rail knot or the closing piece is not; the budget's.
pub(super) fn close(
    ask: &Ask<'_, '_>,
    blend: &Blend,
    rails: &[Rail3],
    (tip, far): (f64, f64),
    room: f64,
) -> Result<Option<(TangentClose, f64)>, TraceError> {
    if !(room > 0.0) {
        return Ok(None);
    }
    let edge = ask.edge;
    let run = (tip - far).abs();
    // the closing piece's knot lies within half the run of the tip
    let near = if tip > far {
        Ivl::new(tip - 0.5 * run, tip)
    } else {
        Ivl::new(tip, tip + 0.5 * run)
    };
    let mut most = 0.0_f64;
    // `|S_u|` per unit `u`, per support
    let mut per_us = [0.0_f64; 2];
    for ((s, rail), per_u_k) in blend.supports().iter().zip(rails).zip(&mut per_us) {
        let (Surface::Cylinder(c), Rail3::Curve(rail)) = (s.surface(), rail) else {
            return Ok(None);
        };
        // `|S_u|` per unit `u`
        let arcs = c.arcs();
        let per_u = c.radius().mm() * arcs.rates_most()[0];
        *per_u_k = per_u;
        match (rail, s.rail()) {
            (Curve::Ellipse(e), _) => {
                // `|u''(phi)|` over one arc (the turn's arcs are copies)
                let (_, [_, d2]) =
                    arcs.parameter_jet::<Ivl, 2>(Ivl::new(0.0, FRAC_PI_2), Approach::Above);
                let z = c.frame().z().as_vec();
                let f = e.frame();
                let amp = fmath::hypot(
                    f.x().as_vec().dot(z) * e.semi_x().mm(),
                    f.y().as_vec().dot(z) * e.semi_y().mm(),
                );
                most = most.max(per_u * d2.mag() + amp);
            }
            // a NURBS spine's rail (row `PF2221`): its pcurve through the cylinder's chart,
            // whose second derivative is enclosed over the near half of the run through the
            // rail's control hulls ([`Curve::enclose_derivs_over`])
            (Curve::Nurbs(_), Curve2::OnChart(pc)) => {
                let j = pc.jet_through::<Ivl, 2>(near, Approach::Above, |t| {
                    rail.enclose_derivs_over::<2>(t)
                });
                let [_, d2] = j.d;
                let bend = per_u * d2.x.mag() + d2.y.mag();
                if !bend.is_finite() {
                    return Ok(None);
                }
                most = most.max(bend);
            }
            _ => return Ok(None),
        }
    }
    // a straight piece's knot: within `most reach^2 / 8` of the rail
    let reach = (8.0 * room / most).sqrt().min(0.5 * run);
    if !(reach > 0.0) {
        return Ok(None);
    }
    let over = if tip > far {
        Ivl::new(tip - reach, tip)
    } else {
        Ivl::new(tip, tip + reach)
    };
    // the parabola parts from the rail by at most `spread dt^2 / 8` (the docs)
    let mut spread = 0.0_f64;
    for ((s, rail), per_u) in blend.supports().iter().zip(rails).zip(per_us) {
        let d2 = match (rail, s.rail()) {
            (Rail3::Curve(rail @ Curve::Nurbs(_)), Curve2::OnChart(pc)) => {
                let [_, d2] = pc
                    .jet_through::<Ivl, 2>(over, Approach::Above, |t| {
                        rail.enclose_derivs_over::<2>(t)
                    })
                    .d;
                d2
            }
            (_, pc) => {
                let [_, d2] = pc.jet_over::<Ivl, 2>(over, Approach::Above).d;
                d2
            }
        };
        spread = spread.max(up(per_u * width(d2.x) + width(d2.y)));
    }
    if !spread.is_finite() {
        return Ok(None);
    }
    let dt = (8.0 * room / spread).sqrt().min(reach);
    let gap = up(spread * dt * dt / 8.0);
    let t = if tip > far { tip - dt } else { tip + dt };
    let [s0, s1] = blend.supports();
    let at = |t: f64| [s0.rail().point(t), s1.rail().point(t)];
    let st = blend
        .station_from(t, at(t))
        .map_err(|cause| TraceError::Station { edge, cause })?;
    // the knot ends the net's run toward the tip
    let side = if tip > far {
        Approach::Below
    } else {
        Approach::Above
    };
    let knot = blend
        .rail_knot_at_end(&st, side)
        .map_err(|cause| TraceError::Rail { edge, cause })?;
    let piece = blend
        .tangent_close(&knot, tip, at(tip), ask.tol)
        .map_err(|cause| TraceError::Rail { edge, cause })?;
    // the parabola leaves the knot along its stored derivative, not the rail's own: its
    // middle control `dt / 2` along it, so its points move by at most `dt / 4` times the
    // derivative's distance from the rail's, within the knot's enclosure of it
    let off = |i: usize| {
        let (v, e) = (knot.velocity(), knot.velocity_enclosure());
        match (v.get(i), e.get(i)) {
            (Some(&v), Some(e)) => (Ivl::from(v) - Ivl::from(e.lo))
                .hi
                .max((Ivl::from(e.hi) - Ivl::from(v)).hi),
            _ => f64::INFINITY,
        }
    };
    let lean = per_us
        .iter()
        .enumerate()
        .map(|(k, per_u)| up(per_u * off(2 * k) + off(2 * k + 1)))
        .fold(0.0_f64, f64::max);
    let gap = up(gap + up(0.25 * dt * lean));
    if !gap.is_finite() {
        return Ok(None);
    }
    Ok(Some((piece, gap)))
}

/// The width of `x`, rounded up.
fn width(x: Ivl) -> f64 {
    (Ivl::from(x.hi) - Ivl::from(x.lo)).hi
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

    use super::width;
    use crate::closed::REACH_SHARE;
    use crate::insert::vertex_reach;
    use crate::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with, plan};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId};
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath::{cos, sin};
    use scx_num::interval::Ivl;
    use scx_num::trig::Trig;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;

    /// The edges of `b` whose curve and end points `take` takes.
    fn edges(b: &Brep, take: impl Fn(&Curve, [Point3; 2]) -> bool) -> Vec<EdgeId> {
        b.edges()
            .filter(|e| {
                let (curve, _) = crate::chain::curve_of(b, e.id()).unwrap();
                take(curve, [e.start().point(), e.end().point()])
            })
            .map(scx_brep::Edge::id)
            .collect()
    }

    /// Row PF7476 (review 1240P): a mitre seam's round is closed by a tangent piece whose
    /// fitting gap is added to the run's bound after [`crate::closed::most_bound`] was asked. It
    /// is geometry, not rounding, so the reach within which its rails' points are one keeps all
    /// of it, over the whole run and at either end, while the rest of the bound adds no more
    /// than its share, at the origin and 1e5 mm out, where that rest is nearly all rounding.
    ///
    /// A right-kite prism 10 high, 45 degrees at its apex: its two top legs are rounded 2 with
    /// the mitre turn, then the upright apex edge and the seam `r`.
    #[test]
    fn a_closing_piece_s_gap_stays_in_the_reach_of_its_run() {
        let (l, h) = (40.0, 10.0);
        let theta = 22.5_f64.to_radians();
        let plan_of = [
            [0.0, 0.0],
            [l * cos(theta), -l * sin(theta)],
            [l / cos(theta), 0.0],
            [l * cos(theta), l * sin(theta)],
        ];
        for x in [0.0, 1e5] {
            let corners: Vec<Point3> = [0.0, h]
                .iter()
                .flat_map(|&z| plan_of.iter().map(move |q| Point3::new(x + q[0], q[1], z)))
                .collect();
            let rings: [&[usize]; 6] = [
                &[0, 3, 2, 1],
                &[4, 5, 6, 7],
                &[0, 1, 5, 4],
                &[1, 2, 6, 5],
                &[2, 3, 7, 6],
                &[3, 0, 4, 7],
            ];
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let kite = scx_make::polyhedron(&corners, &rings, &mut plain.cx(&doc))
                .unwrap()
                .body;
            let ask = |edges, r| {
                [BlendAsk {
                    edges,
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                }]
            };
            let apex = Point3::new(x, 0.0, h);
            let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
            let legs = edges(&kite, |_, ends| {
                ends.iter().any(|&p| near(p, apex)) && ends.iter().all(|p| p.z > 0.5 * h)
            });
            assert_eq!(legs.len(), 2);
            let mitre = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            let legs_rounded = blend_with(&kite, &ask(legs, 2.0), &mitre, &mut plain.cx(&doc))
                .unwrap()
                .done
                .body;
            let on_axis = |p: Point3| scx_num::fmath::hypot(p.x - x, p.y) < 1e-6;
            let mut chain = edges(&legs_rounded, |_, ends| ends.into_iter().all(on_axis));
            chain.extend(edges(&legs_rounded, |c, _| matches!(c, Curve::Ellipse(_))));
            assert_eq!(chain.len(), 2);

            let tolerance = Length::from_mm(5e-6);
            let tol = tolerance.mm();
            for r in [0.5, 1.0, 1.5, 1.8, 1.95] {
                let made = plan(
                    &legs_rounded,
                    &ask(chain.clone(), r),
                    tolerance,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let runs = made.chains()[0].trace().unwrap().runs();
                let mut fits = 0;
                for run in runs {
                    let what = format!("x {x}, r {r}, {:?}", run.pieces());
                    let closed = run.closed().expect(&what);
                    let (fit, cap) = (closed.fit, REACH_SHARE * tol);
                    let closes = run.closes().iter().any(Option::is_some);
                    assert_eq!(closes, fit > 0.0, "{what}");
                    if closes {
                        fits += 1;
                        assert!(fit > 2.0 * cap, "{what}: the gap {fit:e} is no test");
                    }
                    // the whole run's reach, and its ends'
                    let whole = run.one_point(tol);
                    let [lo, hi] = run.rails()[0];
                    let ends = [lo, hi].map(|t| run.reaching(tol, run.bound_held(t).unwrap()));
                    for reach in ends
                        .map(|b| vertex_reach(tol, b))
                        .into_iter()
                        .chain([whole])
                    {
                        let past = reach - 4.0 * tol;
                        // to the rounding of the reach's own sum
                        let ulp = 1e-19;
                        assert!(past >= fit - ulp, "{what}: {past:e} drops the gap {fit:e}");
                        assert!(
                            past <= fit + cap + ulp,
                            "{what}: {past:e} past {fit:e} and its share"
                        );
                    }
                    if x > 0.0 {
                        assert!(run.bound() > fit + 10.0 * cap, "{what}: {:e}", run.bound());
                    }
                }
                assert_eq!(fits, 1, "x {x}, r {r}");
            }
        }
    }

    /// Row PF5268: the closing parabola (knot value and derivative, tip value) of the
    /// sinusoid `cos t` (an ellipse rail's height on its cylinder) stays within the spread
    /// of `f''` over the piece times `h^2 / 8`, the bound `close` places its knot by; the
    /// old bound, twice `max |f''|`, is over a hundred times that near a crest.
    #[test]
    fn the_closing_parabola_stays_within_its_second_derivative_s_spread() {
        let (t0, h) = (1e-3_f64, 2e-3_f64);
        let t1 = t0 + h;
        let (a, v, b) = (cos(t0), -sin(t0), cos(t1));
        let c = (b - a - v * h) / (h * h);
        let d2 = -Ivl::new(t0, t1).sin_cos().1;
        let bound = width(d2) * h * h / 8.0;
        let worst = (0..=1000)
            .map(|i| {
                let s = h * f64::from(i) / 1000.0;
                (cos(t0 + s) - (a + v * s + c * s * s)).abs()
            })
            .fold(0.0_f64, f64::max);
        assert!(worst <= bound, "{worst:e} past {bound:e}");
        let old = 2.0 * d2.mag() * h * h / 8.0;
        assert!(old > 100.0 * bound, "{old:e} against {bound:e}");
    }
}
