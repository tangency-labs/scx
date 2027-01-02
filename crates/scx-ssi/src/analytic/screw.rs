// Written for solidcorex. Apache-2.0.
//! A screw-swept wall cut by a cylinder on the screw's axis, in closed form (row `PF19-a4`;
//! research 88, `PF19-a4` as built): the pin's `procedural_sweep::cylinder_section` (#23611)
//! in scx's shape.
//!
//! The wall's net turns every profile point on an exact rational quadratic arc about the
//! axis, and at one net parameter `u` every row turns by the same angle and lifts by the same
//! amount, so the net's point at `(u, v)` stands as far from the axis as the profile's point
//! `P(v)`. A cylinder of radius `R` on the axis therefore meets the wall where
//! `|P(v)|_axis = R`: at each such `v0` the net's whole row through `P(v0)`
//! ([`Screw::path`](scx_surface::Screw::path), the same curve the screw build gives a profile vertex's edge) lies on
//! the cylinder exactly, and on the wall within the net's bound of its definition. The
//! answer is those rows, each a helix of radius `R` and the screw's pitch, clipped to the
//! wall's turn and to the cylinder's heights.
//!
//! The cases taken: a screw sweep with no radial law (a law moves the profile off its radius
//! as it turns), a profile of straight spans (a line, or a degree-1 NURBS curve with unit
//! weights) crossing the radius inside them at more than a thousandth of a radian, a
//! cylinder whose axis is the screw's within a thousandth of the tolerance over its reach.
//! A cylinder face short of a whole turn (PF1572) keeps each helix's stretches within its
//! angles: the net's row turns its point by exactly the definition's angle `turn_at(t)`, so
//! the angle about the axis along the helix is known in closed form and monotone, and each
//! end is found by bisection, as the heights' are. Every other pair is `None`, and the
//! general intersector answers.
//!
//! | pin | here |
//! |---|---|
//! | `line_crossings` (roots of `\|a + d s\|^2 = R^2` per span, cancellation-free; tangent, grazing, end and count refusals) | [`crossings`], the same |
//! | the net's iso curve at `w0` | [`Screw::path`](scx_surface::Screw::path) of `P(v0)`: the net's row through it, the same control data |
//! | a circle or other conic profile (or any curved span) goes the general way | [`quadratic_crossings`]: a conic's exact arcs, or a degree-2 NURBS profile, cut in closed form per Bezier span (a quadratic in Bernstein form), the same grazing, end and count refusals, and a span on the radius in the window (a band of contact) or near it uncrossed the general way per span (PF5345), beyond the pin (row PF5320) |
//! | `on_cylinder` (each Bezier span an exact arc of radius `R`, to `ARC_SLACK`) | [`on_cylinder`], the same |
//! | `clip`: 256 samples to check the height runs one way, bisection for the face's heights | [`clip`]: the control points' heights strictly monotone (with positive weights the curve's height then is, by variation diminishing), certified; bisection the same |
//! | `seam_cuts`: the helix cut at the cylinder face's seam | not needed: the seam edge meets the wall at a point, and the boolean cuts each curve at its points |
//! | a cylinder face short of a whole turn goes the general way | taken: the helix cut at the face's angles ([`Turning`]), beyond the pin |
//! | a wall of less than a whole turn goes the general way (to keep saved names' face order) | taken: the order is the app's, and a part turn's helix is as exact |
//! | `touch`, asked for by `ContactReading::Exact` and given up where the caller's check fails | [`super::screw_touch`]: a touch told from a strip and a crossing by the profile alone (row PF7888) |
//! | the wall's uv line as its pcurve | the curve only, as every closed form here (63 §4.2): the writer's [`scx_surface::pcurve_of`] gives each helix the row's uv line on the wall (its procedural iso branch, PF1135), certified within the wall's bound: the pin's wall is the net, scx's the definition the net follows (row `PF1578`) |
//! | the deviation `residual + off radius + 2 ARC_SLACK R + misaligned + rounding` | the same, with the net's bound, within the tolerance or `None` |

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::cell::OnceCell;
use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Definition, Generator, Motion, Procedural, Surface};

use super::coaxial::{Form, Revolution};
use super::screw_ends::{Beside, Way, with_ends};
use super::screw_touch::{Profile, crosses_once, touches};
use super::{Contact, GivenPcurve, Intersection, IntersectionCurve};

/// How far a crossing read off a net may move by the net's rounding ([`Root::stray`]), as a fraction of
/// the tolerance: little beside the tolerance the heights are let out by.
const STEADY: f64 = 0.1;

/// Bisection steps per crossing of a height: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// How far, relative to the radius, a span may be from the conditions of an exact arc
/// ([`on_cylinder`]): the rounding of the net's construction.
pub(super) const ARC_SLACK: f64 = 1e-11;

/// The most crossings taken; a profile that crosses the radius more often goes the general
/// way.
pub(super) const MAX_ROOTS: usize = 8;

/// The least sine of the angle between the profile and the radius at a crossing: a grazing
/// crossing goes the general way.
pub(super) const MIN_SINE: f64 = 1e-3;

/// The most whole turns of a helix cut by a face short of a whole turn: a longer helix goes
/// the general way.
pub(super) const MAX_TURNS: f64 = 4096.0;

/// How far the revolution `rev`'s axis stands off the screw `m`'s over the reach, and the
/// reach, where it is on the screw's axis: a thousandth of the tolerance `tol` over the reach,
/// and that much added to each curve's deviation ([`screw_cylinder`]). `None` for an axis off
/// the screw's, which `screw_cross` cuts: the two routes are chosen up front by this test.
pub(super) fn on_axis(m: &scx_surface::Screw, rev: &Revolution, tol: f64) -> Option<(f64, f64)> {
    let (o, k) = (m.origin(), m.axis().as_vec());
    let w = o - rev.axes.o;
    let reach = rev.reach + w.length();
    let off = (w - rev.axes.z * w.dot(rev.axes.z)).length();
    let tilt = rev.axes.z.cross(k).length();
    (off <= 1e-3 * tol && tilt * reach <= 1e-3 * tol).then_some((off + tilt * reach, reach))
}

/// The wall `wall` over `we` cut by the cylinder `cyl` (the surface `c`) over `ce`, within
/// `tol` mm (module docs): `Some` pieces when the module's cases hold and a helix lies inside
/// both extents; `None` otherwise (the general intersector answers). Each curve runs along
/// `n_first x n_second`, the wall first when `wall_first`; on the surface `on` names.
pub(super) fn screw_cylinder(
    wall: &Procedural,
    we: &Extent2d,
    (c, cyl): (&Surface, &Cylinder),
    ce: &Extent2d,
    (tol, wall_first, on): (f64, bool, On<'_>),
) -> Option<Intersection> {
    let Definition::Sweep(sweep) = wall.definition() else {
        return None;
    };
    // The profile alone tells a touch, or a profile clear of the radius, from a crossing
    // (row PF7888). A net's caller asks for crossings (the face replacement's rails).
    let profile = match on {
        On::Definition => sweep.generator_nurbs(),
        On::Net | On::Read(..) => None,
    };
    helices(wall, we, (c, cyl), ce, (tol, wall_first, on), |g, at| {
        // perf: every wall about a coaxial cylinder is asked: a few halvings per crossing.
        if let Some(found) = profile.as_ref().and_then(|n| touches(n, at)) {
            return Some(found);
        }
        // The span kind chooses the closed form up front: a conic's (or a degree-2 NURBS
        // profile's) rational quadratic spans by [`quadratic_crossings`] (row PF5320).
        let Some(spans) = straight_spans(g, at.range) else {
            return quadratic_crossings(at);
        };
        straight_crossings(&spans, at, tol)
    })
}

/// The net `n` over `we`, where it is read as a screw's sweep, cut by the cylinder `cyl` (the surface `c`)
/// over `ce` on the screw's axis (row `PF11534`): a thread's flank moved off is a face on such a net. The
/// rows of `n` through the crossings of its profile ([`crosses_once`]), within `tol` mm of the cylinder,
/// or no meeting. The net's rounding moves the true crossing off that row, along a steep profile much
/// farther than the rounding itself ([`Root::stray`]): `None` where that could change what the limits of
/// the faces leave of it, or moves it by more than [`STEADY`] of `tol`. `None` for any other pair (the general intersector answers), and for a profile of
/// straight lines, a thread's own flank on a net: a Boolean of two such threads proves the traced curve
/// along the other's edge, and reads a row of the net along it only at samples.
///
/// perf: a look at the degree, weights and knots of each net beside a cylinder; for one laid out as a
/// screw's sweep that sweep is built and compared with it, a pass over its points.
pub(super) fn net_cylinder(
    n: &NurbsSurface<3>,
    we: &Extent2d,
    (c, cyl): (&Surface, &Cylinder),
    ce: &Extent2d,
    (tol, wall_first): (f64, bool),
) -> Option<Intersection> {
    let read = scx_surface::net_screw(n)?;
    let Surface::Procedural(wall) = &read.surface else {
        return None;
    };
    // What the net itself may stand from the net of the sweep read: a face moved off carries the
    // rounding of its move, more than a row's arcs are asked to keep to. `gap` is the rounded sum of
    // the two, so what is left has the rounding of the sum and of the difference besides.
    let off = (read.gap - wall.bound()).max(0.0) + 2.0 * f64::EPSILON * read.gap;
    let on = (tol, wall_first, On::Read(n, off));
    helices(wall, we, (c, cyl), ce, on, |g, at| match g {
        Generator::Nurbs(profile) if profile.degree() > 1 => crosses_once(profile, at),
        _ => None,
    })
}

/// Where a profile is asked for its crossings of a cylinder's radius ([`helices`]): the
/// screw's axis through `o` along the unit `k`, the radius, the generator's range and the
/// window of it inside the wall's extent, and how far from the radius a profile with no
/// crossing must stand everywhere in the window.
pub(super) struct Asked {
    pub(super) o: Point3,
    pub(super) k: Vec3,
    pub(super) radius: f64,
    pub(super) range: Extent1d,
    pub(super) window: [f64; 2],
    pub(super) clear: f64,
    /// How far the wall and the cylinder may stand from what is read here, their rounding included.
    pub(super) surfaces: f64,
    /// [`Self::clear`] without the net's distance from the definition, which the profile is part of:
    /// farther from the radius the profile does not reach it within the tolerance.
    pub(super) told: f64,
    /// A conic generator's exact rational quadratic arcs in its own parameter, or a NURBS
    /// generator of degree 2 ([`quadratic_crossings`]); `None` for any other.
    pub(super) quadratic: Option<NurbsCurve<3>>,
}

/// Which surface a [`helices`] answer is on: the wall's definition (a procedural face), or its
/// net (the face of a caller that holds the definition a net follows).
#[derive(Clone, Copy)]
pub(super) enum On<'a> {
    /// The definition: each helix is the screw's path of the crossing, on the definition
    /// within the net's bound of it.
    Definition,
    /// The net: each helix is the net's own row through the crossing (its iso curve in `u`),
    /// on the net to rounding. Every row of a screw net stands as far from the axis as its
    /// point on the profile (module docs), so the net's distance from the definition does not
    /// enter.
    Net,
    /// This net, which the wall's definition was read back from ([`net_cylinder`]): each helix is its
    /// own row, within so many mm of the row of the wall's net.
    Read(&'a NurbsSurface<3>, f64),
}

/// [`screw_cylinder`] with the profile's crossings of the radius found by `roots`: `None`
/// for the general way, no root for a profile clear of the radius by [`Asked::clear`]
/// everywhere in the window (the surfaces do not meet), else each crossing, whose row is a
/// helix of the answer (module docs).
pub(super) fn helices(
    wall: &Procedural,
    we: &Extent2d,
    (c, cyl): (&Surface, &Cylinder),
    ce: &Extent2d,
    (tol, wall_first, on): (f64, bool, On<'_>),
    roots: impl FnOnce(&Generator, &Asked) -> Option<Vec<Root>>,
) -> Option<Intersection> {
    let Definition::Sweep(sweep) = wall.definition() else {
        return None;
    };
    let Motion::Screw(m) = sweep.motion() else {
        return None;
    };
    if m.law().is_some() || !(tol > 0.0) {
        return None;
    }
    let rev = Revolution::of(c, ce)?;
    let Form::Cylinder { r: radius } = rev.form else {
        return None;
    };
    let [a0, a1] = rev.around;
    let whole = a1 - a0 >= TAU - 1e-12 * (1.0 + a0.abs().max(a1.abs()));
    if !(radius > 0.0 && a1 > a0) {
        return None;
    }
    let (o, k) = (m.origin(), m.axis().as_vec());
    let (misaligned, reach) = on_axis(m, &rev, tol)?;
    let range = sweep.range();
    let lo = we.min().y.max(range.min());
    let hi = we.max().y.min(range.max());
    let turn = m.turn();
    let u = [we.min().x.max(turn.min()), we.max().x.min(turn.max())];
    let [h_lo, h_hi] = rev.heights;
    let rounding = 64.0 * f64::EPSILON * (reach + h_lo.abs().max(h_hi.abs()));
    let sense = cyl.sense().sign();
    // How far the answer's surface is from the definition.
    let bound = match on {
        On::Definition => wall.bound(),
        On::Net => 0.0,
        On::Read(_, off) => off,
    };
    let surfaces = 2.0 * ARC_SLACK * radius + misaligned + rounding;
    let generator = sweep.generator();
    // perf: a conic's arcs are built once a pair (a few control points).
    let quadratic = match &generator {
        Generator::Conic { .. } => sweep.generator_nurbs(),
        Generator::Nurbs(n) if n.degree() == 2 => Some(NurbsCurve::clone(n)),
        _ => None,
    };
    let asked = Asked {
        o,
        k,
        radius,
        range,
        window: [lo, hi],
        clear: tol + surfaces + bound,
        surfaces: surfaces + bound,
        told: tol + surfaces,
        quadratic,
    };
    let roots = roots(&generator, &asked)?;
    if roots.is_empty() {
        return Some(Intersection::Empty);
    }
    let mut curves = Vec::new();
    for Root {
        v: v0,
        at: p,
        side,
        touch,
        stray,
    } in roots
    {
        let q = p - o;
        // The row is a chain of arcs at the point's own distance from the axis, which is
        // within `residual` of the radius.
        let rho = (q - k * q.dot(k)).length();
        let residual = (rho - radius).abs();
        let path = match on {
            On::Definition => m.path(p).ok()?,
            On::Net => wall.net().iso(ParamAxis::V, v0).ok()?,
            On::Read(net, _) => net.iso(ParamAxis::V, v0).ok()?,
        };
        let off_radius = match on {
            On::Definition | On::Net => on_cylinder(&path, o, k, rho)?,
            // `bound` takes this row to the one read.
            On::Read(..) => on_cylinder(&wall.net().iso(ParamAxis::V, v0).ok()?, o, k, rho)?,
        };
        let deviation = residual + off_radius + 2.0 * ARC_SLACK * radius + misaligned + rounding;
        if !(deviation + bound <= tol) {
            return None;
        }
        let height = |t: f64| {
            path.point(t, Approach::Above)
                .map_or(f64::NAN, |x| rev.axes.local(Point3::from_array(x))[2])
        };
        // The row's stretches within the heights let out by `rise`, and for a face short of a whole
        // turn within its angles let out by `turn`.
        let within = |rise: f64, turn: f64| -> Option<Vec<[f64; 2]>> {
            let Clipped::Span([t0, t1]) =
                clip(&path, &height, u, [h_lo - rise, h_hi + rise], &rev.axes.z)?
            else {
                return Some(Vec::new());
            };
            if whole {
                return Some(vec![[t0, t1]]);
            }
            let at0 = rev
                .axes
                .local(Point3::from_array(path.point(t0, Approach::Above).ok()?));
            let turning = Turning {
                screw: m,
                t_ref: t0,
                phi_ref: scx_num::fmath::atan2(at0[1], at0[0]),
                sense: k.dot(rev.axes.x.cross(rev.axes.y)).signum(),
            };
            turning.within([t0, t1], [a0 - turn, a1 + turn])
        };
        let pieces = within(tol, 0.0)?;
        if stray > 0.0 {
            // The true crossing is within `stray` of the row at each `u`: the same pieces are left of
            // both, whatever it is, where the limits let out and taken in by that leave as many (each
            // window only grows with its limits). A point `stray` off at the distance `radius` from
            // the axis is less than `2 stray / radius` round it for a `stray` below half of that.
            if !(stray < 0.25 * radius) {
                return None;
            }
            let turn = 2.0 * stray / radius;
            let (most, least) = (within(tol + stray, turn)?, within(tol - stray, -turn)?);
            if most.len() != least.len() || !(most.is_empty() || stray <= STEADY * tol) {
                return None;
            }
        }
        if pieces.is_empty() {
            continue;
        }
        // The direction `n_first x n_second` at the middle, against the helix's own tangent
        // there (the turn grows with the net's `u`): `k x r` round the axis and the lift.
        // The screw carries the wall and the cylinder into themselves along the helix, so the
        // direction found at one point holds along it.
        let mid = 0.5 * (pieces.first()?[0] + pieces.last()?[1]);
        let at = Point3::from_array(path.point(mid, Approach::Above).ok()?);
        let r = at - o;
        let r = r - k * r.dot(k);
        let tangent = k.cross(r) + k * (m.pitch() / TAU);
        let n_wall = wall
            .normal(Point2::new(mid, v0), [Approach::Above, side])?
            .as_vec();
        let n_cyl = r * (sense / r.length());
        let along = if wall_first {
            n_wall.cross(n_cyl)
        } else {
            n_cyl.cross(n_wall)
        };
        // Where they are tangent no direction is told: the turn's own.
        let forward = if touch { 1.0 } else { tangent.dot(along) };
        if !(forward.abs() > 0.0) {
            return None;
        }
        let path = if forward > 0.0 { path } else { path.reversed() };
        // The curve is the net's row through the crossing at `v0`, on the net's `u` (run back
        // where reversed), so its pcurve on the wall is that row, `u = +-t` at `v0`, and its
        // image is the definition's point there, within the net's bound of the curve and the
        // crossing's rounding (PF1730: the Boolean then proves a run of it along a row of a
        // wall of the same helix from the definitions).
        let on_wall = {
            let d = path.domain();
            let (d0, d1) = (d.min(), d.max());
            let su = forward.signum();
            GivenPcurve {
                curve: NurbsCurve::new(
                    KnotVector::new(1, vec![d0, d0, d1, d1]).ok()?,
                    vec![[su * d0, v0], [su * d1, v0]],
                    None,
                )
                .ok()?,
                gap: Length::from_mm(bound + rounding),
            }
        };
        let curve = Curve::Nurbs(path.into());
        let pcurves = if wall_first {
            [Some(on_wall), None]
        } else {
            [None, Some(on_wall)]
        };
        for [s0, s1] in pieces {
            let span = if forward > 0.0 {
                Extent1d::new(s0, s1)?
            } else {
                Extent1d::new(-s1, -s0)?
            };
            let (contact, near) = if touch {
                (Contact::Tangent, Length::from_mm(residual))
            } else {
                (Contact::Transversal, Length::ZERO)
            };
            curves.push(IntersectionCurve {
                pcurves: pcurves.clone(),
                near,
                ..IntersectionCurve::new(curve.clone(), span, contact)
            });
        }
    }
    // Nothing inside the extents: every crossing of the profile with the radius over the
    // wall's `v` gave its helix, and each was clipped to the turn, the heights (with the
    // tolerance) and the angles, so the surfaces do not meet within them (PF2651: a trimmed
    // flank against a piece of a bore, which the general way cannot read on a procedural
    // face).
    if curves.is_empty() {
        return Some(Intersection::Empty);
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}

/// One straight span of the profile: its ends and their parameters.
pub(super) struct Span {
    a: Point3,
    b: Point3,
    v: [f64; 2],
}

/// The profile's straight spans over `range`: a line's one, a degree-1 NURBS curve's with
/// unit weights one per knot span; `None` for any other generator.
pub(super) fn straight_spans(g: &Generator, range: Extent1d) -> Option<Vec<Span>> {
    match g {
        Generator::Line { origin, direction } => {
            let (v0, v1) = (range.min(), range.max());
            Some(vec![Span {
                a: *origin + *direction * v0,
                b: *origin + *direction * v1,
                v: [v0, v1],
            }])
        }
        Generator::Nurbs(n) => {
            if n.degree() != 1 || n.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
                return None;
            }
            let (pts, knots) = (n.points(), n.knots());
            let mut out = Vec::new();
            for (i, pair) in pts.windows(2).enumerate() {
                let (&[a, b], Some(&k0), Some(&k1)) = (pair, knots.get(i + 1), knots.get(i + 2))
                else {
                    return None;
                };
                if k1 > k0 {
                    out.push(Span {
                        a: Point3::from_array(a),
                        b: Point3::from_array(b),
                        v: [k0, k1],
                    });
                }
            }
            Some(out)
        }
        // A conic, or a kind added later: the general way.
        _ => None,
    }
}

/// The profile parameters in the window where a rational quadratic profile
/// ([`Asked::quadratic`]: a conic's exact arcs, a circle the coil's section) crosses the
/// cylinder of [`Asked::radius`], in closed form (row PF5320; the pin's `cylinder_section`
/// takes straight spans only, and a circle goes its general way, beyond the pin). The
/// profile lies in one half-plane of the axis (every control point within [`ARC_SLACK`] of
/// the radius `e`'s half-plane, every weight positive), so its distance from the axis is
/// `e . (P - o)`, and on a Bezier span with homogeneous controls `(w_i P_i, w_i)` the
/// crossings are the roots in `[0, 1]` of the quadratic
/// `sum (e . w_i P_i - w_i (e . o + radius)) B_i(s)`.
///
/// A root at a break between spans is one crossing where the distance runs the same way on
/// both sides; opposite (a touch at a crease) goes the general way, and so does a break near the
/// radius with no crossing close by. Two roots are one crossing only where they are one place of
/// the profile ([`Profile::one`]), however near their parameters are, and a root whose own place in
/// its span is not told by its parameter, a rounded number, goes the general way ([`Profile::held`]). An end of the window within
/// [`Asked::clear`] of the radius is read by [`with_ends`]. No root only where every
/// span reaching into the window keeps its control points farther than [`Asked::clear`] from
/// the radius, on one side (the hull); `None` (the general way) for a profile off a
/// half-plane, a grazing crossing ([`MIN_SINE`]), a near-root the hull does not part, or more
/// than [`MAX_ROOTS`] crossings.
///
/// Applicability is decided per span, over the part of it inside the window (the hull of that
/// part, by blossoming): a span lying within [`Asked::clear`] of the radius there (on the
/// cylinder: a band of contact, not a helix) goes the general way, and so does a span near
/// the radius with no crossing of its own, even where other spans cross (row PF5345).
pub(super) fn quadratic_crossings(at: &Asked) -> Option<Vec<Root>> {
    let n = at.quadratic.as_ref()?;
    let [lo, hi] = at.window;
    if !(lo < hi) || n.degree() != 2 {
        return None;
    }
    if n.weights().is_some_and(|w| w.iter().any(|&x| !(x > 0.0))) {
        return None;
    }
    let radial = |v: Vec3| v - at.k * v.dot(at.k);
    let rel = |p: &[f64; 3]| radial(Point3::from_array(*p) - at.o);
    let far = n
        .points()
        .iter()
        .map(rel)
        .max_by(|p, q| p.length().total_cmp(&q.length()))?;
    let e = far.normalized()?.as_vec();
    let across = at.k.cross(e);
    let slack = ARC_SLACK * at.radius;
    if !n
        .points()
        .iter()
        .map(rel)
        .all(|r| r.dot(across).abs() <= slack && r.dot(e) >= -slack)
    {
        return None;
    }
    let spans = scx_nurbs::bezier::bezier_spans(n)?;
    let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(t, _)| t).collect();
    if breaks.len() != spans.len() + 1 {
        return None;
    }
    let eo = e.dot(at.o - Point3::ORIGIN);
    let dot = |p: &[f64; 3]| e.x * p[0] + e.y * p[1] + e.z * p[2];
    let point = |v: f64| n.point(v, Approach::Above).ok().map(Point3::from_array);
    let profile = Profile { n, at };
    let places = profile.places();
    // Each root in order: its parameter, point and the sign of the distance's slope there.
    let mut roots: Vec<(Root, f64)> = Vec::new();
    // Each span near the radius in the window with no crossing of its own: its number in the
    // window, whether each of its ends is near the radius, and the distance's sign inside.
    let mut uncrossed: Vec<(usize, [bool; 2], f64)> = Vec::new();
    let mut in_window = 0..;
    let edge = 1e-12;
    for (span, w) in spans.iter().zip(breaks.windows(2)) {
        let (&[(q0, w0), (q1, w1), (q2, w2)], &[k0, k1]) = (span.as_slice(), w) else {
            return None;
        };
        if k1 <= lo || k0 >= hi {
            continue;
        }
        let number = in_window.next()?;
        // The distance less the radius, times the weight, at each control point.
        let c = [(q0, w0), (q1, w1), (q2, w2)].map(|(q, w)| dot(&q) - w * (eo + at.radius));
        // The hull of the span's part in the window: the blossom of its homogeneous
        // distance and weight at the part's ends `[s0, s1]` (weights stay positive).
        let [s0, s1] = [lo, hi].map(|t| ((t - k0) / (k1 - k0)).clamp(0.0, 1.0));
        let blossom = |x: [f64; 3], u: f64, v: f64| {
            (1.0 - u) * (1.0 - v) * x[0] + ((1.0 - u) * v + u * (1.0 - v)) * x[1] + u * v * x[2]
        };
        let (d, ws) = ([q0, q1, q2].map(|q| dot(&q)), [w0, w1, w2]);
        let rho = [(s0, s0), (s0, s1), (s1, s1)]
            .map(|(u, v)| blossom(d, u, v) / blossom(ws, u, v) - eo - at.radius);
        // On the radius (to within the clearance) over the whole part: a band of contact,
        // or one the tolerance cannot tell from it.
        if rho.iter().all(|d| d.abs() <= at.clear) || rho.iter().any(|d| !d.is_finite()) {
            return None;
        }
        let near = rho.iter().all(|&d| d > at.clear) || rho.iter().all(|&d| d < -at.clear);
        let mut own: Vec<(Root, f64)> = Vec::new();
        let (qa, qb, qc) = (c[0] - 2.0 * c[1] + c[2], 2.0 * (c[1] - c[0]), c[0]);
        let mut found: Vec<f64> = Vec::new();
        if qa == 0.0 {
            if qb != 0.0 {
                found.push(-qc / qb);
            }
        } else {
            let disc = qb * qb - 4.0 * qa * qc;
            if !disc.is_finite() {
                return None;
            }
            if disc >= 0.0 {
                // The two roots without cancellation.
                let q = -0.5 * (qb + qb.signum() * disc.sqrt());
                found.push(q / qa);
                if q != 0.0 {
                    found.push(qc / q);
                }
            }
        }
        // The span by itself, in its own coordinate, which is finer than the profile's parameter.
        let alone = if found.is_empty() {
            None
        } else {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
            let points = [(q0, w0), (q1, w1), (q2, w2)].map(|(q, w)| q.map(|x| x / w));
            Some(NurbsCurve::new(knots, points.to_vec(), Some(ws.to_vec())).ok()?)
        };
        for s in found {
            // A root a rounding past the span is at its end, where that is on the radius too.
            if !(s >= -edge && s <= 1.0 + edge) {
                continue;
            }
            let past = !(0.0..=1.0).contains(&s);
            let s = s.clamp(0.0, 1.0);
            // The break itself at the span's end, and never beyond it.
            let v = if s == 1.0 {
                k1
            } else {
                (k0 + (k1 - k0) * s).clamp(k0, k1)
            };
            let from = if s == 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            if past && !(profile.off(v, from)?.abs() <= at.told) {
                continue;
            }
            // The slope of the distance along the profile, and its sine against the
            // profile's own direction: `P' = (A' W - A W') / W^2`.
            let b = [(1.0 - s) * (1.0 - s), 2.0 * s * (1.0 - s), s * s];
            let db = [-2.0 * (1.0 - s), 2.0 - 4.0 * s, 2.0 * s];
            let (mut hv, mut hd, mut wv, mut wd) = (Vec3::ZERO, Vec3::ZERO, 0.0, 0.0);
            for (((q, w), bi), di) in [(q0, w0), (q1, w1), (q2, w2)].iter().zip(b).zip(db) {
                let q = Vec3::new(q[0], q[1], q[2]);
                (hv, hd, wv, wd) = (hv + q * bi, hd + q * di, wv + w * bi, wd + w * di);
            }
            let tangent = (hd * wv - hv * wd) / (wv * wv);
            let slope = e.dot(tangent);
            let sine = slope / tangent.length();
            if !(sine.abs() > MIN_SINE) {
                return None;
            }
            let alone = Profile {
                n: alone.as_ref()?,
                at,
            };
            if !alone.held(s, ((v - k0) / (k1 - k0)).clamp(0.0, 1.0)) {
                return None;
            }
            let mut root = Root {
                v,
                at: point(v)?,
                side: Approach::Above,
                touch: false,
                stray: 0.0,
            };
            // A rounding past the window's end is at it, farther on is no crossing of the window's:
            // the end is then read by itself.
            if v < lo || v > hi {
                let end = if v < lo { lo } else { hi };
                if !profile.one(&[], &root, end) {
                    // Outside by its own coordinate too, not by the parameter's rounding alone.
                    let beyond = (end - k0) / (k1 - k0);
                    if (v < lo && s < beyond) || (v > hi && s > beyond) {
                        continue;
                    }
                    return None;
                }
                (root.v, root.at) = (end, point(end)?);
            }
            if root.v >= hi {
                root.side = Approach::Below;
            }
            own.push((root, slope));
        }
        own.sort_by(|(x, _), (y, _)| x.v.total_cmp(&y.v));
        let crossed = !own.is_empty();
        for (root, slope) in own {
            // The same crossing seen from the span on the break's other side.
            if let Some((_, other)) = roots
                .last()
                .filter(|(r, _)| profile.one(&places, r, root.v))
            {
                if other.signum() != slope.signum() {
                    return None;
                }
                continue;
            }
            roots.push((root, slope));
            // One more than are taken, for a closed profile's at both its ends.
            if roots.len() > MAX_ROOTS + 1 {
                return None;
            }
        }
        if !near && !crossed {
            // The distance's sign inside the span's part in the window, which has no root there.
            let s = 0.5 * (s0 + s1);
            let by = |d: f64| d.abs() <= at.clear;
            uncrossed.push((number, [by(rho[0]), by(rho[2])], blossom(c, s, s)));
        }
    }
    // A span near the radius with no crossing is the general way's, unless a crossing at each of
    // its ends that is near (found from the span on the other side, or close beyond) is what
    // brings it there. That is the next crossing on the end's outer side, with the profile by the
    // radius all the way ([`Profile::beside`]). It must go through, the distance on this span's
    // side having the crossing's sign after it and the opposite before (else a touch at a crease).
    // So does the window's end, where the profile heads for the radius.
    let closed = point(lo)?.distance(point(hi)?) <= at.clear;
    let (roots, ends) = with_ends(&profile, &places, roots)?;
    let beside = |band: f64| profile.beside(&places, &roots, band, closed);
    // perf: walked only where a break or such an end is near the radius, once for each band.
    let (told, clear) = (OnceCell::new(), OnceCell::new());
    // The slope of the crossing next to a place on one side, where it is the place's own.
    let next = |place: usize, way: Way, sine: f64| -> Option<f64> {
        let k = *places.get(place)?;
        let band = profile.band(profile.off(k, Approach::Above)?);
        let of: &Beside = if band <= at.told {
            told.get_or_init(|| beside(band))
        } else {
            clear.get_or_init(|| beside(band))
        };
        let (r, slope) = roots.get(of.next(place, way)?)?;
        profile.leads((point(k)?, sine), r).then_some(*slope)
    };
    let through = |&(number, near, inside): &(usize, [bool; 2], f64)| {
        let last = number + 2 == places.len();
        let sides = [
            (number, Way::Back, inside, ends[0].filter(|_| number == 0)),
            (number + 1, Way::On, -inside, ends[1].filter(|_| last)),
        ];
        let goes = |(place, way, after, end): (usize, Way, f64, Option<f64>)| {
            let same = |slope: f64| slope.signum() == after.signum();
            end.is_some_and(same) || next(place, way, 0.0).is_some_and(same)
        };
        inside != 0.0
            && near.contains(&true)
            && near
                .iter()
                .zip(sides)
                .all(|(&near, side)| !near || goes(side))
    };
    if !uncrossed.iter().all(through) || (roots.is_empty() && !uncrossed.is_empty()) {
        return None;
    }
    // A break near the radius needs its crossing close by, also between spans that cross it
    // elsewhere: without one the profile touches the radius there at a crease, or turns back.
    // Past [`Asked::told`] it does neither, however near the wall's net comes.
    for (i, &k) in places.iter().enumerate() {
        let near = profile.off(k, Approach::Above)?.abs() <= at.told;
        if !near || k <= lo || k >= hi {
            continue;
        }
        let back = profile.sine(k, Approach::Below)?;
        let on = profile.sine(k, Approach::Above)?;
        next(i, Way::Back, back).or_else(|| next(i, Way::On, on))?;
    }
    if roots.len() > MAX_ROOTS {
        return None;
    }
    Some(roots.into_iter().map(|(r, _)| r).collect())
}

/// A crossing of the radius by the profile, at the parameter `v` and the point `at`.
pub(super) struct Root {
    pub(super) v: f64,
    pub(super) at: Point3,
    /// The side of `v` the wall's normal is read from: into the window at its top.
    pub(super) side: Approach,
    /// The profile only touches the radius there ([`super::screw_touch`]): the surfaces are
    /// tangent along the helix.
    pub(super) touch: bool,
    /// How far from this row, at the same `u`, a crossing of the surfaces themselves may stand, where
    /// that is asked for ([`super::screw_touch::crosses_once`]); 0 where it is not.
    pub(super) stray: f64,
}

/// The profile parameters in `[lo, hi]` where the straight spans cross the cylinder of
/// `radius` about the axis through `o` along the unit `k`, in closed form: on a span from
/// `A` to `B`, with `a`, `d` the radial parts of `A - o` and `B - A`, the crossings of
/// `|a + d s| = radius` are the roots of `|d|^2 s^2 + 2 a.d s + |a|^2 - radius^2 = 0` in `s`
/// in `[0, 1]`.
///
/// A root within `tol` of a span's end is the vertex there (PF1572), taken when the radial
/// distance's slope along the spans on its two sides inside the window (the sign of `r . d`,
/// `r` the vertex's radial part) is the same, a crossing; opposite (a touch at the wall's
/// crease) goes the general way. A root within `tol` of `[lo, hi]`'s ends is that end's
/// helix, the wall's side there. `None` (the general way) for a span along the axis
/// on the radius, one whose foot from the axis is within `tol` of the radius (a tangent
/// contact), a grazing crossing or vertex side ([`MIN_SINE`]), or more than [`MAX_ROOTS`]
/// crossings.
pub(super) fn crossings(
    spans: &[Span],
    o: Point3,
    k: Vec3,
    radius: f64,
    [lo, hi]: [f64; 2],
    tol: f64,
) -> Option<Vec<Root>> {
    if !(lo < hi) {
        return None;
    }
    let radial = |v: Vec3| v - k * v.dot(k);
    // The slope's sign of the radial distance along span `i` at the radial point `r`; `None`
    // when the span grazes the radius there.
    let slope = |i: usize, r: Vec3| -> Option<f64> {
        let sp = spans.get(i)?;
        let d = radial(sp.b - sp.a);
        let sine = r.dot(d) / (r.length() * d.length());
        (sine.abs() > MIN_SINE).then_some(sine.signum())
    };
    // Whether span `i` reaches inside the window.
    let inside = |i: usize| spans.get(i).is_some_and(|sp| sp.v[1] > lo && sp.v[0] < hi);
    let mut roots: Vec<Root> = Vec::new();
    for (i, sp) in spans.iter().enumerate() {
        let [k0, k1] = sp.v;
        let a = radial(sp.a - o);
        let d = radial(sp.b - sp.a);
        let (qa, qb, qc) = (d.dot(d), 2.0 * a.dot(d), a.dot(a) - radius * radius);
        let length = d.length();
        if !(qa > 0.0) {
            // A span along the axis: on the radius everywhere or nowhere.
            if (a.length() - radius).abs() <= tol {
                return None;
            }
            continue;
        }
        let disc = qb * qb - 4.0 * qa * qc;
        if !disc.is_finite() {
            return None;
        }
        // Tangent or nearly: the span's foot from the axis within the tolerance of the radius.
        let closest = (a - d * (a.dot(d) / qa)).length();
        if (closest - radius).abs() <= tol {
            return None;
        }
        if disc <= 0.0 {
            continue;
        }
        // The two roots without cancellation.
        let q = -0.5 * (qb + qb.signum() * disc.sqrt());
        for s in [q / qa, qc / q] {
            if !s.is_finite() {
                continue;
            }
            let reach = tol / length;
            if s < -reach || s > 1.0 + reach {
                continue;
            }
            // A root at a span's end is its vertex, the spans on its two sides read there.
            let (s, vertex) = if s <= reach {
                (0.0, Some((i.checked_sub(1), Some(i))))
            } else if s >= 1.0 - reach {
                (
                    1.0,
                    Some((Some(i), Some(i + 1).filter(|&j| j < spans.len()))),
                )
            } else {
                (s, None)
            };
            let v = k0 + (k1 - k0) * s;
            if v < lo - tol || v > hi + tol {
                continue;
            }
            let at = match vertex {
                Some(_) if s == 0.0 => sp.a,
                Some(_) => sp.b,
                None => sp.a + (sp.b - sp.a) * s,
            };
            if roots.iter().any(|r| r.at == at) {
                continue;
            }
            let r = radial(at - o);
            let bottom = v <= lo + tol;
            let top = v >= hi - tol;
            match vertex {
                Some((before, after)) if !(bottom || top) => {
                    let sides = [before, after].map(|j| j.filter(|&j| inside(j)));
                    match sides {
                        [Some(x), Some(y)] => {
                            // A touch at a crease of the wall goes the general way.
                            if slope(x, r)? != slope(y, r)? {
                                return None;
                            }
                        }
                        [Some(x), None] | [None, Some(x)] => {
                            slope(x, r)?;
                        }
                        [None, None] => return None,
                    }
                }
                // At the window's end: the span inside it crosses there.
                Some((before, after)) => {
                    let j = [before, after].into_iter().flatten().find(|&j| inside(j))?;
                    slope(j, r)?;
                }
                None => {
                    slope(i, r)?;
                }
            }
            roots.push(Root {
                v,
                at,
                side: if top {
                    Approach::Below
                } else {
                    Approach::Above
                },
                touch: false,
                stray: 0.0,
            });
        }
    }
    if roots.len() > MAX_ROOTS {
        return None;
    }
    roots.sort_by(|x, y| x.v.total_cmp(&y.v));
    Some(roots)
}

/// The crossings of the radius by a profile of the straight `spans`, for [`helices`]: none
/// only for a profile clear of the radius, else `None` (the general way).
pub(super) fn straight_crossings(spans: &[Span], at: &Asked, tol: f64) -> Option<Vec<Root>> {
    let roots = crossings(spans, at.o, at.k, at.radius, at.window, tol)?;
    // No crossing, and the profile clear of the radius by more than the tolerance over
    // the window: the wall stands that far from the cylinder everywhere (PF1572).
    // perf: pairs that were refused at once are now answered, and the check scores their
    // helices (+3.4% instructions over the scx-make screw filters, ssi39 slice report).
    (!roots.is_empty() || clear_of(spans, at.o, at.k, at.radius, at.window, at.clear))
        .then_some(roots)
}

/// Whether the profile over `[lo, hi]` stands farther than `clear` from the radius
/// everywhere, in closed form: on each straight span's stretch inside the window the
/// distance from the axis `|a + d s|` is convex in `s`, least at the foot (held to the
/// stretch) and greatest at an end, so it lies in that range exactly.
pub(super) fn clear_of(
    spans: &[Span],
    o: Point3,
    k: Vec3,
    radius: f64,
    [lo, hi]: [f64; 2],
    clear: f64,
) -> bool {
    let radial = |v: Vec3| v - k * v.dot(k);
    spans.iter().all(|sp| {
        let [k0, k1] = sp.v;
        if !(k1 > k0) || k1 <= lo || k0 >= hi {
            return true;
        }
        let s0 = ((lo - k0) / (k1 - k0)).max(0.0);
        let s1 = ((hi - k0) / (k1 - k0)).min(1.0);
        let a = radial(sp.a - o);
        let d = radial(sp.b - sp.a);
        let qa = d.dot(d);
        let foot = if qa > 0.0 { -a.dot(d) / qa } else { s0 };
        let near = (a + d * foot.clamp(s0, s1)).length();
        let far = (a + d * s0).length().max((a + d * s1).length());
        near - radius > clear || radius - far > clear
    })
}
/// How far `curve` lies from the cylinder of `radius` about the axis through `o` along the
/// unit `k`, when its projection square to the axis is a chain of exact circular arcs about
/// the axis: degree 2, each Bezier span `(q0, q1, q2)` with weights `(w0, w1, w2)` having its
/// ends at `radius`, its middle point where the end tangents meet and
/// `w1^2 / (w0 w2) = (1 + cos theta) / 2`, `theta` the arc's angle (the conditions of a
/// rational quadratic circle), each to [`ARC_SLACK`] of the radius. The answer is the largest
/// end's distance from the radius; `None` for a curve of another form.
pub(super) fn on_cylinder(curve: &NurbsCurve<3>, o: Point3, k: Vec3, radius: f64) -> Option<f64> {
    let pts = curve.points();
    let n = pts.len();
    let kv = curve.knot_vector();
    let inner_double = kv
        .breakpoints()
        .filter(|&(t, _)| t > kv.domain().min() && t < kv.domain().max())
        .all(|(_, m)| m >= 2);
    if curve.degree() != 2 || n < 3 || n % 2 == 0 || !inner_double {
        return None;
    }
    let weight = |i: usize| curve.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let radial = |i: usize| {
        let q = Point3::from_array(*pts.get(i)?) - o;
        Some(q - k * q.dot(k))
    };
    let slack = ARC_SLACK * radius;
    let mut worst = 0.0_f64;
    for s in 0..(n - 1) / 2 {
        let (q0, q1, q2) = (radial(2 * s)?, radial(2 * s + 1)?, radial(2 * s + 2)?);
        let (w0, w1, w2) = (weight(2 * s)?, weight(2 * s + 1)?, weight(2 * s + 2)?);
        let ends = (q0.length() - radius)
            .abs()
            .max((q2.length() - radius).abs());
        let tangents = (q0.dot(q1 - q0).abs() / radius).max(q2.dot(q1 - q2).abs() / radius);
        let cos = q0.dot(q2) / (radius * radius);
        let weights = (w1 * w1 / (w0 * w2) - 0.5 * (1.0 + cos)).abs() * radius;
        let arc = ends <= slack
            && tangents <= slack
            && weights <= slack
            && w0 > 0.0
            && w1 > 0.0
            && w2 > 0.0
            && cos > 0.0;
        if !arc {
            return None;
        }
        worst = worst.max(ends);
    }
    Some(worst)
}

/// The angle about a cylinder's axis of a helix along a screw's net (its row through one
/// profile point): the net's row turns its point by exactly the definition's angle
/// [`Screw::turn_at`](scx_surface::Screw::turn_at) at every parameter, so the angle is
/// `phi_ref + sense (turn_at(t) - turn_at(t_ref))`, unwrapped and monotone in `t`.
struct Turning<'a> {
    screw: &'a scx_surface::Screw,
    t_ref: f64,
    /// The angle at `t_ref`, from the cylinder's `x` to its `y`.
    phi_ref: f64,
    /// `+1` when the screw turns from the cylinder's `x` to its `y`, else `-1`.
    sense: f64,
}

impl Turning<'_> {
    fn angle(&self, t: f64) -> f64 {
        self.phi_ref + self.sense * (self.screw.turn_at(t) - self.screw.turn_at(self.t_ref))
    }

    /// The stretches of `[t0, t1]` whose angle lies within `[a0, a1]` modulo whole turns,
    /// in order, each with length (a helix's end only touching the face's side is a point,
    /// left out); each end inside found by bisection on the monotone angle. `None` when the
    /// angle does not move (a screw with no turn).
    fn within(&self, [t0, t1]: [f64; 2], [a0, a1]: [f64; 2]) -> Option<Vec<[f64; 2]>> {
        let (f0, f1) = (self.angle(t0), self.angle(t1));
        if !(f0.is_finite() && f1.is_finite() && f0 != f1) {
            return None;
        }
        let rising = f1 > f0;
        let (lo, hi) = if rising { (f0, f1) } else { (f1, f0) };
        // The parameter where the angle reaches `phi`, by bisection.
        let reach = |phi: f64| {
            let (mut a, mut b) = (t0, t1);
            for _ in 0..BISECTIONS {
                let mid = 0.5 * (a + b);
                if !(a < mid && mid < b) {
                    break;
                }
                if (self.angle(mid) < phi) == rising {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            0.5 * (a + b)
        };
        let first = ((lo - a1) / TAU).floor();
        let last = ((hi - a0) / TAU).ceil();
        if !(first.is_finite() && last.is_finite() && last - first <= MAX_TURNS) {
            return None;
        }
        let mut out = Vec::new();
        let mut n = first;
        while n <= last {
            let (w0, w1) = (a0 + TAU * n, a1 + TAU * n);
            n += 1.0;
            let (p0, p1) = (w0.max(lo), w1.min(hi));
            if !(p0 < p1) {
                continue;
            }
            let ends = [
                if p0 > lo {
                    reach(p0)
                } else if rising {
                    t0
                } else {
                    t1
                },
                if p1 < hi {
                    reach(p1)
                } else if rising {
                    t1
                } else {
                    t0
                },
            ];
            let [s0, s1] = if rising { ends } else { [ends[1], ends[0]] };
            if s0 < s1 {
                out.push([s0, s1]);
            }
        }
        out.sort_by(|x, y| x[0].total_cmp(&y[0]));
        Some(out)
    }
}

/// What [`clip`] keeps of a helix.
enum Clipped {
    /// No part lies within the heights.
    Empty,
    /// The parameters of the part within them.
    Span([f64; 2]),
}

/// The stretch of `[u0, u1]` where `height` lies within `[h_lo, h_hi]`: `Clipped::Empty` when
/// none does, `None` when the height is not certified to run one way. The certificate is the
/// control points' heights along `z`, strictly monotone with positive weights: a rational
/// curve crosses a plane no more often than its control polygon (variation diminishing), so
/// each height level is met once. Each end inside is found by bisection.
fn clip(
    curve: &NurbsCurve<3>,
    height: &dyn Fn(f64) -> f64,
    [u0, u1]: [f64; 2],
    [h_lo, h_hi]: [f64; 2],
    z: &Vec3,
) -> Option<Clipped> {
    if !(u0 < u1) {
        return Some(Clipped::Empty);
    }
    if curve
        .weights()
        .is_some_and(|w| w.iter().any(|&w| !(w > 0.0)))
    {
        return None;
    }
    let hs: Vec<f64> = curve
        .points()
        .iter()
        .map(|&p| Vec3::from_array(p).dot(*z))
        .collect();
    let rising = hs.windows(2).all(|w| matches!(w, [a, b] if a < b));
    let falling = hs.windows(2).all(|w| matches!(w, [a, b] if a > b));
    if !(rising || falling) {
        return None;
    }
    let (f0, f1) = (height(u0), height(u1));
    if !(f0.is_finite() && f1.is_finite()) {
        return None;
    }
    let (lowest, highest) = if rising { (f0, f1) } else { (f1, f0) };
    if highest <= h_lo || lowest >= h_hi {
        return Some(Clipped::Empty);
    }
    // The parameter where the height reaches `h`, by bisection.
    let reach = |h: f64| {
        let (mut a, mut b) = (u0, u1);
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (a + b);
            if !(a < mid && mid < b) {
                break;
            }
            if (height(mid) < h) == rising {
                a = mid;
            } else {
                b = mid;
            }
        }
        0.5 * (a + b)
    };
    let start = (lowest < h_lo).then(|| reach(h_lo));
    let end = (highest > h_hi).then(|| reach(h_hi));
    let (t0, t1) = if rising {
        (start.unwrap_or(u0), end.unwrap_or(u1))
    } else {
        (end.unwrap_or(u0), start.unwrap_or(u1))
    };
    Some(if t0 < t1 {
        Clipped::Span([t0, t1])
    } else {
        Clipped::Empty
    })
}
