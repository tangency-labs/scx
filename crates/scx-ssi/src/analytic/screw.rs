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
//! | `on_cylinder` (each Bezier span an exact arc of radius `R`, to `ARC_SLACK`) | [`on_cylinder`], the same |
//! | `clip`: 256 samples to check the height runs one way, bisection for the face's heights | [`clip`]: the control points' heights strictly monotone (with positive weights the curve's height then is, by variation diminishing), certified; bisection the same |
//! | `seam_cuts`: the helix cut at the cylinder face's seam | not needed: the seam edge meets the wall at a point, and the boolean cuts each curve at its points |
//! | a cylinder face short of a whole turn goes the general way | taken: the helix cut at the face's angles ([`Turning`]), beyond the pin |
//! | a wall of less than a whole turn goes the general way (to keep saved names' face order) | taken: the order is the app's, and a part turn's helix is as exact |
//! | the wall's uv line as its pcurve | the curve only, as every closed form here (63 §4.2): the writer's [`scx_surface::pcurve_of`] gives each helix the row's uv line on the wall (its procedural iso branch, PF1135), certified within the wall's bound: the pin's wall is the net, scx's the definition the net follows (row `PF1578`) |
//! | the deviation `residual + off radius + 2 ARC_SLACK R + misaligned + rounding` | the same, with the net's bound, within the tolerance or `None` |

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Definition, Generator, Motion, Procedural, Surface};

use super::coaxial::{Form, Revolution};
use super::{Contact, GivenPcurve, Intersection, IntersectionCurve};

/// Bisection steps per crossing of a height: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// How far, relative to the radius, a span may be from the conditions of an exact arc
/// ([`on_cylinder`]): the rounding of the net's construction.
pub(super) const ARC_SLACK: f64 = 1e-11;

/// The most crossings taken; a profile that crosses the radius more often goes the general
/// way.
const MAX_ROOTS: usize = 8;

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
/// `n_first x n_second`, the wall first when `wall_first`.
pub(super) fn screw_cylinder(
    wall: &Procedural,
    we: &Extent2d,
    (c, cyl): (&Surface, &Cylinder),
    ce: &Extent2d,
    tol: f64,
    wall_first: bool,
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
    let spans = straight_spans(&sweep.generator(), range)?;
    let roots = crossings(&spans, o, k, radius, [lo, hi], tol)?;
    let turn = m.turn();
    let u = [we.min().x.max(turn.min()), we.max().x.min(turn.max())];
    let [h_lo, h_hi] = rev.heights;
    let rounding = 64.0 * f64::EPSILON * (reach + h_lo.abs().max(h_hi.abs()));
    let sense = cyl.sense().sign();
    let surfaces = 2.0 * ARC_SLACK * radius + misaligned + rounding + wall.bound();
    // No crossing, and the profile clear of the radius by more than the tolerance over the
    // window: the wall stands that far from the cylinder everywhere (PF1572).
    // perf: pairs that were refused at once are now answered, and the check scores their
    // helices (+3.4% instructions over the scx-make screw filters, ssi39 slice report).
    if roots.is_empty() {
        return clear_of(&spans, o, k, radius, [lo, hi], tol + surfaces)
            .then_some(Intersection::Empty);
    }
    let mut curves = Vec::new();
    for Root { v: v0, at: p, side } in roots {
        let q = p - o;
        // The row is a chain of arcs at the point's own distance from the axis, which is
        // within `residual` of the radius.
        let rho = (q - k * q.dot(k)).length();
        let residual = (rho - radius).abs();
        let path = m.path(p).ok()?;
        let off_radius = on_cylinder(&path, o, k, rho)?;
        let deviation = residual + off_radius + 2.0 * ARC_SLACK * radius + misaligned + rounding;
        if !(deviation + wall.bound() <= tol) {
            return None;
        }
        let height = |t: f64| {
            path.point(t, Approach::Above)
                .map_or(f64::NAN, |x| rev.axes.local(Point3::from_array(x))[2])
        };
        let Clipped::Span([t0, t1]) =
            clip(&path, &height, u, [h_lo - tol, h_hi + tol], &rev.axes.z)?
        else {
            continue;
        };
        // A face short of a whole turn: the helix's stretches within its angles.
        let pieces = if whole {
            vec![[t0, t1]]
        } else {
            let at0 = rev
                .axes
                .local(Point3::from_array(path.point(t0, Approach::Above).ok()?));
            let turning = Turning {
                screw: m,
                t_ref: t0,
                phi_ref: scx_num::fmath::atan2(at0[1], at0[0]),
                sense: k.dot(rev.axes.x.cross(rev.axes.y)).signum(),
            };
            turning.within([t0, t1], [a0, a1])?
        };
        if pieces.is_empty() {
            continue;
        }
        // The direction `n_first x n_second` at the middle, against the helix's own tangent
        // there (the turn grows with the net's `u`): `k x r` round the axis and the lift.
        // The screw carries the wall and the cylinder into themselves along the helix, so the
        // direction found at one point holds along it.
        let mid = 0.5 * (t0 + t1);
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
        let forward = tangent.dot(along);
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
                gap: Length::from_mm(wall.bound() + rounding),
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
            curves.push(IntersectionCurve {
                pcurves: pcurves.clone(),
                ..IntersectionCurve::new(curve.clone(), span, Contact::Transversal)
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

/// A crossing of the radius by the profile, at the parameter `v` and the point `at`.
pub(super) struct Root {
    pub(super) v: f64,
    pub(super) at: Point3,
    /// The side of `v` the wall's normal is read from: into the window at its top.
    pub(super) side: Approach,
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
            });
        }
    }
    if roots.len() > MAX_ROOTS {
        return None;
    }
    roots.sort_by(|x, y| x.v.total_cmp(&y.v));
    Some(roots)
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
