// Written for solidcorex. Apache-2.0.
//! A blend about a circle's axis between two supports whose meridian sections are lines (a
//! plane square to the axis, a coaxial cylinder or cone), read in the meridian half-plane in
//! closed form (#2546, the pin's `fillet_exact` `rail_below_resolution` with
//! its `meridian_line`, `meet` and `foot_on`).
//!
//! In the half-plane through a point of the circle each support is a line, and its offset by
//! the centre's distance off it is the parallel line that far along the normal toward the
//! centre. The centre is where the two offset lines meet, and each foot the centre's foot
//! on its support's line. Turned about the axis these are the swept point's circle and the
//! rails' circles, so one section is the whole run, at the rounding level.
//!
//! The section serves two callers:
//!
//! - **The chord's feet ([`crate::closed`]).** A chamfer's swept point about a circle spine
//!   is this meet; read from the station, its certified box widens as the rail nears the
//!   axis (the offset cylinder's curvature grows), so the closed form's bound left a
//!   chamfer nearly as wide as its round to the general march, which stalls.
//! - **A rail below the resolution ([`rail_below_resolution`]).** Each rail is an arc
//!   similar to the edge, of radius `r_i` where the edge's is `R_e`, so its ends are
//!   `C_e |r_i| / R_e` apart for the edge's chord `C_e`. A rail whose ends come within the
//!   resolution `res` without closing to a point cannot be represented, and is refused
//!   naming the size that builds. The resolution is two of the part's zones, the least
//!   reach the check judges a rail's pcurve at a pole by (its edge's reach and its
//!   pcurve's, each at least the zone, `scx_brep`'s pole rule): a cone chamfer's rail
//!   within it of the apex runs along the apex's line (a dog-leg, row `PF1834`). It is no
//!   less than the insert's reach for two new vertices of a closed-form run
//!   ([`crate::insert::vertex_reach`]), so a rail it passes keeps two ends (row `PF3396`). The pin
//!   takes two of its solver's approximation tolerances (`2 approx_tol_3d`, four times
//!   its B-rep's tolerance on its rounds' edges), which is wider than its own check.
//!   Both points move linearly with the size `t`, so `r_i(t) = R_e + t (r_i - R_e) / d`
//!   for the asked offset `d`: the rail closes to a point at `t0 = -R_e / g` (`g` that
//!   slope) and leaves the resolution at `r_i(t) = res R_e / C_e`. A rail at a point to
//!   rounding ([`point_zero`]: the centre on the axis, a chamfer as wide as
//!   the round it runs round, an equal round meeting a cylinder whose radius carries the
//!   rounding of coordinates far from the origin, row PF7476) builds as the cone's apex. A rail on the far side of the axis
//!   (`r_i < 0`) is no blend of the edge whatever its length, named with `t0`, the largest
//!   size that keeps it on the edge's side.

#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::Brep;
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Blend, Size as DefSize};

use crate::TraceError;
use crate::link_edge::LinkEdge;

/// How square an axis must be to the spine's to count as it (a sine).
const ON_AXIS: f64 = 1e-9;

/// The least sine between the two supports' lines at which their offsets meet.
const LEAST_SINE: f64 = 1e-6;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// Whether surface `s` is turned about the axis `(o, a)` (a plane square to it, or a
/// coaxial cylinder or cone, an origin within `tol` of the axis): its meridian section is
/// a line.
pub(crate) fn coaxial(s: &Surface, o: Point3, a: Vec3, tol: f64) -> bool {
    let on_axis = |fr: &Frame| {
        let z: Vec3 = fr.z().into();
        let d = fr.origin() - o;
        z.cross(a).length() <= ON_AXIS && (d - a * d.dot(a)).length() <= tol
    };
    match s {
        Surface::Plane(p) => Vec3::from(p.frame().z()).cross(a).length() <= ON_AXIS,
        Surface::Cylinder(c) => on_axis(c.frame()),
        Surface::Cone(c) => on_axis(c.frame()),
        _ => false,
    }
}

/// A line in the meridian half-plane: a point `(ρ, h)` (distance from the axis, height
/// along it) and the unit normal toward the centre.
#[derive(Debug, Clone, Copy)]
struct Line2 {
    p: [f64; 2],
    n: [f64; 2],
}

/// The section of a blend about a circle spine in the meridian half-plane through the
/// spine's point at `t`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Section {
    /// The swept point (the ball's centre).
    pub(crate) centre: Point3,
    /// The feet on the two supports.
    pub(crate) feet: [Point3; 2],
    /// Each foot's signed distance from the axis, positive on the edge's side.
    pub(crate) rho: [f64; 2],
    /// How far the centre stands off each support.
    pub(crate) offsets: [f64; 2],
}

/// The blend's section at spine parameter `t` in closed form (module docs), where its spine
/// is a circle, both supports' meridians are lines about its axis, and its size gives the
/// offsets (a constant radius, constant offsets, or setbacks held across the wedge); `None`
/// otherwise, or where the offset lines do not meet.
///
/// # Errors
///
/// The inversions' budget and stop.
pub(crate) fn section(
    blend: &Blend,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Section>, TraceError> {
    let Some(Curve::Circle(circle)) = blend.spine().single() else {
        return Ok(None);
    };
    let f = circle.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let at = blend.spine().point(t);
    let w = at - o;
    let Some(e) = (w - z * w.dot(z)).normalized().map(UnitVec3::as_vec) else {
        return Ok(None);
    };
    let mut lines = [Line2 {
        p: [0.0; 2],
        n: [0.0; 2],
    }; 2];
    for (s, slot) in blend.supports().iter().zip(&mut lines) {
        let surface = s.surface();
        if !coaxial(surface, o, z, tol) {
            return Ok(None);
        }
        budget.charge(1)?;
        let inv = match surface.invert(at, None, None, budget, stop) {
            Ok(inv) => inv,
            Err(e) => return crate::closed::surface_err(e).map_or(Ok(None), Err),
        };
        let uv = inv.foot().at;
        let p = surface.point(uv);
        let Some(n) = surface.normal(uv, ABOVE) else {
            return Ok(None);
        };
        let n = n.as_vec() * s.side().sign();
        // the point turned into the half-plane: its own radial way is `e`'s about the axis
        let q = p - o;
        let h = q.dot(z);
        let flat = q - z * h;
        let rho = flat.length();
        let Some(radial) = flat.normalized().map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        *slot = Line2 {
            p: [rho, h],
            n: [n.dot(radial), n.dot(z)],
        };
    }
    let [a, b] = lines;
    let offsets = match blend.size() {
        DefSize::Constant(r) => [r.mm(), r.mm()],
        DefSize::Offsets([r1, r2]) => [r1.mm(), r2.mm()],
        // on lines a chamfer held from the spine is held from where the lines meet, the same
        DefSize::Setbacks([d1, d2]) | DefSize::Chords([d1, d2]) => {
            // the offsets across the wedge (`scx_surface::blend::Size::Setbacks`)
            let q = a.n[0] * b.n[0] + a.n[1] * b.n[1];
            let s = (1.0 - q * q).max(0.0).sqrt();
            if !(s > LEAST_SINE) {
                return Ok(None);
            }
            let (d1, d2) = (d1.mm(), d2.mm());
            [(d2 + d1 * q) / s, (d1 + d2 * q) / s]
        }
        // a distance and angle, on lines one pair of distances: the other `d sin a / sin(w + a)`
        // across the wedge `w`, `cos w = -q`
        DefSize::Angled {
            distance,
            angle,
            on,
        } => {
            let q = a.n[0] * b.n[0] + a.n[1] * b.n[1];
            let s = (1.0 - q * q).max(0.0).sqrt();
            let (sin, cos) = scx_num::fmath::sin_cos(*angle);
            let room = s * cos - q * sin;
            if !(s > LEAST_SINE && room > LEAST_SINE) {
                return Ok(None);
            }
            let near = distance.mm();
            let far = near * sin / room;
            let (d1, d2) = if *on == 0 { (near, far) } else { (far, near) };
            [(d2 + d1 * q) / s, (d1 + d2 * q) / s]
        }
        _ => return Ok(None),
    };
    // the centre: n_j . x = n_j . p_j + r_j for both lines
    let det = a.n[0] * b.n[1] - a.n[1] * b.n[0];
    if !(det.abs() > LEAST_SINE) {
        return Ok(None);
    }
    let [ra, rb] = offsets;
    let ca = a.n[0] * a.p[0] + a.n[1] * a.p[1] + ra;
    let cb = b.n[0] * b.p[0] + b.n[1] * b.p[1] + rb;
    let x = [
        (ca * b.n[1] - cb * a.n[1]) / det,
        (a.n[0] * cb - b.n[0] * ca) / det,
    ];
    let to3 = |v: [f64; 2]| o + e * v[0] + z * v[1];
    let foot = |l: &Line2, r: f64| [x[0] - r * l.n[0], x[1] - r * l.n[1]];
    let (fa, fb) = (foot(&a, ra), foot(&b, rb));
    Ok(Some(Section {
        centre: to3(x),
        feet: [to3(fa), to3(fb)],
        rho: [fa[0], fb[0]],
        offsets,
    }))
}

/// How near the axis of the circle `c` a rail of `blend` is a point on it: the one rule for a
/// rail that is a point ([`rail_below_resolution`], the pole of `closed::dome` and
/// `closed::apex`) and one that is a circle (`closed::chord`). It is the rounding the round's
/// class is decided to ([`Blend::rounding`]), so a rail is a point exactly where the round is
/// the sphere or cone with its tip there; it goes with the coordinates' size, as a face's
/// radius read back from its points does (the pin's `PLACEMENT_ROUNDING_ULPS`, #35336, is a
/// quarter of it). Where there is no class, the same share of the circle's own size.
///
/// Never past the tolerance (from about 5e6 mm out): a rail the part resolves is longer than
/// four of them, so more than two from the axis, and is never read as a point.
pub(crate) fn point_zero(blend: &Blend, c: &Circle, tol: f64) -> f64 {
    let radius = c.radius().mm();
    let rounding = blend.rounding().map_or_else(
        || EFF_ZERO * (c.frame().origin().max_dimension() + radius),
        Length::mm,
    );
    rounding.max(EFF_ZERO * (1.0 + radius)).min(tol)
}

/// A rail that the part cannot resolve, or that lies past the axis (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RailBelow {
    /// The distance between the rail's ends.
    pub(crate) chord: f64,
    /// The resolution: two of the part's zones (module docs).
    pub(crate) resolution: f64,
    /// The largest size on this side of the collapse whose rail is longer than the
    /// resolution (an open bound); past the axis, the size at which the rail closes.
    pub(crate) fits: f64,
    /// The size at which the rail closes to a point on the axis.
    pub(crate) point_size: f64,
    /// The rail lies on the far side of the axis from the edge.
    pub(crate) past_axis: bool,
}

/// The rail of `blend` along `edge` that the part cannot resolve, or that lies past the
/// axis, with the least fit where both rails are (module docs); `None` for a closed edge, a
/// section not in closed form ([`section`]), and rails on the edge's side longer than the
/// resolution or at a point to rounding.
///
/// # Errors
///
/// The inversions' budget and stop.
pub(crate) fn rail_below_resolution(
    body: &Brep,
    edge: &LinkEdge<'_>,
    blend: &Blend,
    t: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RailBelow>, TraceError> {
    let Ok([start, end]) = edge.ends(body) else {
        return Ok(None);
    };
    if start == end {
        return Ok(None);
    }
    let Ok((curve, [lo, hi])) = edge.curve(body) else {
        return Ok(None);
    };
    let Some(Curve::Circle(circle)) = blend.spine().single() else {
        return Ok(None);
    };
    let Some(sec) = section(blend, t, tol, budget, stop)? else {
        return Ok(None);
    };
    let d = sec.offsets[0].abs();
    if !(d > tol) {
        return Ok(None);
    }
    let f = circle.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let across = |v: Vec3| v - z * v.dot(z);
    let edge_radius = across(curve.point(0.5 * (lo + hi)) - o).length();
    let edge_chord = across(curve.point(hi) - curve.point(lo)).length();
    if !(edge_radius > tol && edge_chord > tol) {
        return Ok(None);
    }
    // two zones: the check's least pole reach, the rail edge's and its pcurve's (row PF1834);
    // and no less than the reach within which the insert holds two of a closed-form run's
    // new vertices as one ([`crate::insert::vertex_reach`]): else a rail just past two zones
    // builds with its two ends one vertex, its corner not manifold (row PF3396). No closed-form
    // run's bound adds more than half of this share to that reach, at any size, angle and
    // distance from the origin ([`crate::Run::reaching`], row PF7476), so the limit and the
    // size named from it need no estimate of a run not yet made
    let resolution = scx_brep::least_pole_reach(body.resolution())
        .max(crate::insert::vertex_reach(tol, crate::closed::SHARE * tol));
    let zero = point_zero(blend, circle, tol);
    let mut worst: Option<RailBelow> = None;
    for r in sec.rho {
        let chord = edge_chord * r.abs() / edge_radius;
        let past_axis = r < 0.0;
        if r.abs() <= zero || (!past_axis && chord > resolution) {
            continue;
        }
        let slope = (r - edge_radius) / d;
        if slope.abs() <= EFF_ZERO {
            continue;
        }
        let point_size = -edge_radius / slope;
        // on the edge's side: where the rail's ends come to the resolution, short of t0
        let fits = if past_axis {
            point_size
        } else {
            (resolution * edge_radius / edge_chord - edge_radius) / slope
        };
        let rail = RailBelow {
            chord,
            resolution,
            fits: fits.max(0.0),
            point_size,
            past_axis,
        };
        if worst.is_none_or(|w| rail.fits < w.fits) {
            worst = Some(rail);
        }
    }
    Ok(worst)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use core::f64::consts::SQRT_2;
    use scx_brep::{Document, EdgeId, EdgeShape, op::PlainCx};
    use scx_curve::Line2;
    use scx_make::{Turn, revolve};
    use scx_num::fmath;
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_planar::{Region, Segment};
    use scx_surface::blend::{Section, Side, Support};
    use std::sync::Arc;

    /// The edge's turn (radians) and radius.
    const TURN: f64 = 1.5;
    const R: f64 = 3.0;

    /// A cone flaring at 45 degrees from a flat disc of radius 3 (the section
    /// `(0, 0), (3, 0), (6, 3), (6, 6), (0, 6)` turned `TURN` about z), and its edge, the
    /// arc of radius 3 on the plane `z = 0`.
    fn flare(turn: Turn) -> (Brep, EdgeId) {
        let doc = Document::default();
        let pts = [[0.0, 0.0], [R, 0.0], [6.0, 3.0], [6.0, 6.0], [0.0, 6.0]]
            .map(|p| Point2::new(p[0], p[1]));
        let sides = (0..pts.len())
            .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
            .collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let axis = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let body = revolve(&region, &axis, turn, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let edge = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let p = curve.point(interval.mid());
                    (fmath::hypot(p.x, p.y) - R).abs() < 1e-9 && p.z.abs() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id();
        (body, edge)
    }

    /// The face of `body` that `edge` borders on the plane `z = 0` or on the cone.
    fn support_of(body: &Brep, edge: EdgeId, plane: bool) -> Support {
        let face = body
            .edge(edge)
            .unwrap()
            .fins()
            .map(|f| body.face(f.face).unwrap())
            .find(|f| matches!(f.surface(), Surface::Plane(_)) == plane)
            .unwrap();
        let surface = Arc::new(face.surface().clone());
        // the ball is inside the solid: the side whose normal points at a point inside it
        let inside = Point3::new(1.5 * fmath::cos(0.75), 1.5 * fmath::sin(0.75), 3.0);
        let at = Point3::new(R * fmath::cos(0.75), R * fmath::sin(0.75), 0.0);
        let uv = surface
            .invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .foot()
            .at;
        let n = surface.normal(uv, ABOVE).unwrap().as_vec();
        let side = if n.dot(inside - at) > 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
        Support::new(surface, side, scx_curve::Curve2::Line(rail))
    }

    /// The rail check of the chamfer whose centre stands `a` off the plane and `b` off the
    /// cone, at the edge's middle.
    fn check(turn: Turn, a: f64, b: f64) -> Option<RailBelow> {
        let (body, edge) = flare(turn);
        below(&body, &edge.into(), &chamfer(&body, edge, a, b))
    }

    /// The chamfer of [`flare`]'s `edge` by `a` along the plane and `b` along the cone.
    fn chamfer(body: &Brep, edge: EdgeId, a: f64, b: f64) -> Blend {
        Blend::new(
            [support_of(body, edge, true), support_of(body, edge, false)],
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap()),
            DefSize::Offsets([Length::from_mm(a), Length::from_mm(b)]),
            Section::Chord,
        )
        .unwrap()
    }

    fn below(body: &Brep, edge: &LinkEdge<'_>, blend: &Blend) -> Option<RailBelow> {
        rail_below_resolution(
            body,
            edge,
            blend,
            0.75,
            1e-4,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// Row `PF7118`: a pair a seam parts is read from its outer ends, and from the middle
    /// between them, not as its first edge. The reader takes the edge and the blend apart, so
    /// the pair of another body stands under the chamfer here.
    #[test]
    fn a_pair_a_seam_parts_is_read_over_both_its_edges() {
        let (flared, edge) = flare(Turn::Partial {
            from: 0.0,
            to: TURN,
        });
        let (a, b) = (1.0, 5.0);
        let blend = chamfer(&flared, edge, a, b);
        let body = crate::link_edge::tests::rods(90.0);
        let pair = crate::link_edge::tests::a_pair(&body);
        let flat = |p: Point3| Vec3::new(p.x, p.y, 0.0);
        let want = |curve: &Curve, [lo, hi]: [f64; 2]| {
            let chord = (flat(curve.point(hi)) - flat(curve.point(lo))).length();
            chord * plane_rho(a, b).abs() / flat(curve.point(0.5 * (lo + hi))).length()
        };
        let [first, last] = pair.edges();
        let mut chords = Vec::new();
        for link in [pair, first.into(), last.into()] {
            let (curve, over) = link.curve(&body).unwrap();
            let rail = below(&body, &link, &blend).unwrap();
            assert!((rail.chord - want(curve, over)).abs() < 1e-9, "{rail:?}");
            chords.push(rail.chord);
        }
        assert!(
            chords.iter().skip(1).all(|c| (c - chords[0]).abs() > 1e-3),
            "{chords:?}"
        );
    }

    /// The plane rail's radius: the centre stands `a` above the plane and `b` off the
    /// 45 degree cone from the corner at `(3, 0)`, so `rho = 3 + a - b sqrt 2` (the cone's
    /// inward normal is `(-1, 1) / sqrt 2`).
    fn plane_rho(a: f64, b: f64) -> f64 {
        R + a - b * SQRT_2
    }

    /// #2546 `RailPastAxis`: a chamfer on the edge of a plane square to the axis and a
    /// coaxial cone opening away, wider along the plane than the plane's arc reaches (the
    /// plane rail's radius `3 + a - b sqrt 2` below zero) has its plane rail on the far side
    /// of the axis. It is no blend of the edge whatever the chord, naming the size at which
    /// the rail closes to a point: the radius is linear in the size, zero at
    /// `3 a / (3 - rho)` for the asked offsets scaled by it. Past the axis by one micron the
    /// rail is still past it, though its ends are nine hundred times closer than the
    /// resolution. (Through  or  no such body gets here: the cone's ball
    /// regularity (), the plane's room () or the feet leaving the faces
    /// () refuse first, so the check is read directly.)
    #[test]
    fn a_rail_on_the_far_side_of_the_axis_is_named_with_the_size_that_closes_it() {
        let chord_of = |rho: f64| 2.0 * R * fmath::sin(TURN / 2.0) * rho.abs() / R;
        for (a, b) in [(1.0, 5.0), (2.0, 6.0), (1.0, (4.0 + 1e-5) / SQRT_2)] {
            let rho = plane_rho(a, b);
            assert!(rho < 0.0, "{a} {b}: {rho}");
            let want = a * R / (R - rho);
            let rail = check(
                Turn::Partial {
                    from: 0.0,
                    to: TURN,
                },
                a,
                b,
            )
            .unwrap();
            assert!(rail.past_axis, "{a} {b}: {rail:?}");
            assert!(
                (rail.fits - want).abs() < 1e-9,
                "{a} {b}: {rail:?} vs {want}"
            );
            assert_eq!(rail.point_size, rail.fits, "{a} {b}");
            assert!(
                (rail.chord - chord_of(rho)).abs() < 1e-9,
                "{a} {b}: {rail:?}"
            );
            // the insert's vertex reach at the tolerance 1e-4, past two zones (row PF3396)
            assert_eq!(
                rail.resolution,
                crate::insert::vertex_reach(1e-4, crate::closed::SHARE * 1e-4)
            );
            // at the size it names the plane's rail has closed to a point
            let rho_at = R + (want / a) * (rho - R);
            assert!(rho_at.abs() < 1e-12, "{a} {b}: {rho_at}");
        }
    }

    /// With both rails past the axis the least fit is named: the cone rail (radius
    /// `rho_p + b / sqrt 2`, its slope per `a`) closes later than the plane's here, so the
    /// plane rail's size is the one.
    #[test]
    fn with_both_rails_past_the_axis_the_least_size_is_named() {
        let (a, b) = (1.0, 12.0);
        let rho_p = plane_rho(a, b);
        let rho_c = rho_p + b / SQRT_2;
        assert!(rho_p < 0.0 && rho_c < 0.0);
        let (fit_p, fit_c) = (a * R / (R - rho_p), a * R / (R - rho_c));
        assert!(fit_p < fit_c);
        let rail = check(
            Turn::Partial {
                from: 0.0,
                to: TURN,
            },
            a,
            b,
        )
        .unwrap();
        assert!(rail.past_axis);
        assert!((rail.fits - fit_p).abs() < 1e-9, "{rail:?} vs {fit_p}");
    }

    /// A chamfer whose rails both stay on the edge's side and longer than the resolution,
    /// or whose plane rail closes exactly on the axis (the apex), is not this check's; nor
    /// is a whole circle (a closed edge has no chord).
    #[test]
    fn rails_on_the_edges_side_or_at_the_apex_are_not_past_the_axis() {
        let turn = Turn::Partial {
            from: 0.0,
            to: TURN,
        };
        assert!(check(turn, 1.0, 1.0).is_none());
        assert!(check(turn, 2.0, 2.0).is_none());
        // the plane rail at radius 0: a = 1, b = 4 / sqrt 2
        assert!(plane_rho(1.0, 4.0 / SQRT_2).abs() < 1e-12);
        assert!(check(turn, 1.0, 4.0 / SQRT_2).is_none());
        assert!(check(Turn::Full, 1.0, 5.0).is_none());
    }
}
