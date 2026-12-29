// Written for solidcorex. Apache-2.0. Ported in idea from solidcore's `query/flush_contact.rs`
// and the ops layer's `flush_contact_points` and `meets_each`; the method is new (research 74
// §6, §48b, §48c).
//! [`flush_contact`]: where two bodies lie face to face.
//!
//! Two faces are flush where their surfaces are one surface turned over (the outward
//! normals opposite) within the coincidence, and their regions overlap with area. The query
//! answers every such overlap, not a sample of points:
//!
//! 1. **Candidates.** The two face trees are walked together ([`faces_within`], on BW3's
//!    bounds) for the pairs of faces whose certified boxes come within the coincidence.
//! 2. **One surface.** Each candidate pair is tested in closed form: two planes by
//!    [`plane_bound`] with the second turned over; two cylinders by their axes' distance and
//!    tilt and their radii; two spheres by their centres and radii; two cones by their
//!    apexes, axes and half-angles; two tori by their centres, axes and radii. One convex
//!    and one concave is required of round faces (a peg in a hole, a ball in a seat, a
//!    frustum in a countersink, a ring in a groove); two convex faces of one surface cannot
//!    both be boundary there.
//! 3. **Overlap.** Both faces are drawn in a chart of the first face's surface: its plane's
//!    frame; `(r phi, h)` about a cylinder's axis; `(r phi, r lat)` on a sphere; `(s phi, l)`
//!    on a cone, `l` the distance from the apex; `(R phi, r theta)` on a torus, all in
//!    millimetres. A round face's loops must be made of uses whose pcurves run along one uv
//!    direction (circles about the axis, rulings, meridians, poles, apexes), which the chart
//!    takes to straight lines. The second face is repeated a turn either way where its
//!    angles could meet the first's (round the tube too on a torus), and the regions are
//!    intersected by `scx_planar::boolean` at the coarser of the bodies' resolutions.
//! 4. **Area.** A plane's and a cylinder's charts keep area; on the others the area is
//!    Green's integral of `P dx` round the overlap's loops, `P` an antiderivative of the
//!    area element in `y` (§48b, §48c).
//!
//! A pair the closed forms do not reach (NURBS, a slanted pcurve on a round face, an
//! overlay the certified crossings cannot settle) is answered as [`Unsettled`], never
//! guessed, unless the two faces are proved farther apart than the coincidence
//! ([`faces_contact`]): boxes that meet say nothing of the faces in them.

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Loop, Region, RegionBooleanError, RegionOp, Segment, boolean};
use scx_surface::{Aim, CREASE, Cone, Plane, Short, Surface, plane_bound};

use crate::contact::{ContactError, faces_contact, faces_within};
use crate::error::{BodyqDefect, BodyqError};
use crate::geom::coincidence;
use crate::reads::outward_normal;

/// Where two bodies lie face to face.
#[derive(Debug, Clone, Default)]
pub struct FlushContact {
    /// The flush pairs, in order of face ids.
    pub flush: Vec<Flush>,
    /// The pairs that may be flush but the closed forms cannot settle, in order of face ids.
    pub unsettled: Vec<Unsettled>,
}

/// Two faces flush over an overlap.
#[derive(Debug, Clone)]
pub struct Flush {
    /// The face of the first body.
    pub a: FaceId,
    /// The face of the second body.
    pub b: FaceId,
    /// The chart the overlap is drawn in: of `a`'s surface (about `b`'s axis where `a` is a whole
    /// sphere and `b` a part of it about another).
    pub chart: Chart,
    /// The overlap's regions in the chart, at the coarser of the bodies' resolutions.
    pub overlap: Vec<Region>,
    /// The overlap's area on the surface, in square millimetres.
    pub area: f64,
}

/// A chart of one surface, in millimetres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Chart {
    /// A plane: `(x, y)` in the frame's plane.
    Plane {
        /// The plane's frame.
        frame: Frame,
    },
    /// A cylinder: `(r phi, h)`, `phi` counter-clockwise about the frame's z from its x, `h`
    /// along z.
    Cylinder {
        /// The axis frame.
        frame: Frame,
        /// The radius, in millimetres.
        radius: f64,
    },
    /// A sphere: `(r phi, r lat)`, `phi` as a cylinder's, `lat` from the equator toward z.
    Sphere {
        /// The frame at the centre.
        frame: Frame,
        /// The radius, in millimetres.
        radius: f64,
    },
    /// A cone: `(s phi, l)`, `phi` as a cylinder's, `l` the distance from the apex along the
    /// ruling. Rulings are vertical lines and circles about the axis horizontal ones, as on a
    /// cylinder; the area element is `l sin(half_angle) / s` per unit of chart area.
    Cone {
        /// The frame at the apex, its z along the axis into the nappe.
        frame: Frame,
        /// The half-angle between the axis and a ruling, radians, in `(0, pi/2)`.
        half_angle: f64,
        /// Millimetres of `x` per radian of `phi`: the first face's distance from the axis
        /// at the middle of its uv box.
        scale: f64,
    },
    /// A torus: `(R phi, r theta)`, `phi` as a cylinder's, `theta` round the tube from its
    /// outer equator toward z.
    Torus {
        /// The frame at the centre.
        frame: Frame,
        /// The major radius `R`, in millimetres.
        major: f64,
        /// The minor radius `r`, in millimetres.
        minor: f64,
    },
}

impl Chart {
    /// The point of the surface at chart point `p`.
    #[must_use]
    pub fn place(&self, p: Point2) -> Point3 {
        match *self {
            Self::Plane { frame } => {
                frame.origin() + (frame.x().as_vec() * p.x + frame.y().as_vec() * p.y)
            }
            Self::Cylinder { frame, radius } => {
                let phi = p.x / radius;
                frame.origin()
                    + (frame.x().as_vec() * (radius * fmath::cos(phi))
                        + frame.y().as_vec() * (radius * fmath::sin(phi))
                        + frame.z().as_vec() * p.y)
            }
            Self::Sphere { frame, radius } => {
                let (phi, lat) = (p.x / radius, p.y / radius);
                let c = radius * fmath::cos(lat);
                frame.origin()
                    + (frame.x().as_vec() * (c * fmath::cos(phi))
                        + frame.y().as_vec() * (c * fmath::sin(phi))
                        + frame.z().as_vec() * (radius * fmath::sin(lat)))
            }
            Self::Cone {
                frame,
                half_angle,
                scale,
            } => {
                let phi = p.x / scale;
                let c = p.y * fmath::sin(half_angle);
                frame.origin()
                    + (frame.x().as_vec() * (c * fmath::cos(phi))
                        + frame.y().as_vec() * (c * fmath::sin(phi))
                        + frame.z().as_vec() * (p.y * fmath::cos(half_angle)))
            }
            Self::Torus {
                frame,
                major,
                minor,
            } => {
                let (phi, theta) = (p.x / major, p.y / minor);
                let c = major + minor * fmath::cos(theta);
                frame.origin()
                    + (frame.x().as_vec() * (c * fmath::cos(phi))
                        + frame.y().as_vec() * (c * fmath::sin(phi))
                        + frame.z().as_vec() * (minor * fmath::sin(theta)))
            }
        }
    }

    /// The chart's frame.
    const fn frame(&self) -> &Frame {
        match self {
            Self::Plane { frame }
            | Self::Cylinder { frame, .. }
            | Self::Sphere { frame, .. }
            | Self::Cone { frame, .. }
            | Self::Torus { frame, .. } => frame,
        }
    }
}

/// A pair of faces that may be flush, unsettled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Unsettled {
    /// The face of the first body.
    pub a: FaceId,
    /// The face of the second body.
    pub b: FaceId,
    /// Why.
    pub why: FlushDoubt,
}

/// Why a pair of faces is [`Unsettled`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FlushDoubt {
    /// The surfaces are not two of one analytic kind (plane, cylinder, sphere, cone, torus):
    /// NURBS, or a NURBS face beside an analytic one, so no closed form says they are one.
    Surface,
    /// A face's boundary has an edge the chart does not take to a line or an arc: on a
    /// plane, an edge that is neither a line nor a circle; on a round face, a pcurve that
    /// does not run along one uv direction, or on parts of one sphere about two axes, whose
    /// edges no one chart takes to lines.
    Edge,
    /// A face's loops are no region in the chart (a round face bounded by two whole
    /// circles with no seam between them, say).
    Loops,
    /// The certified crossings cannot settle the overlay within the resolution (two
    /// boundaries tangent within it, say).
    Overlay,
}

impl core::fmt::Display for FlushDoubt {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Surface => "the surfaces are not two of one analytic kind",
            Self::Edge => {
                "a face's boundary has an edge the chart does not take to a line or an arc"
            }
            Self::Loops => "a face's loops are no region in the chart",
            Self::Overlay => "the certified crossings cannot settle the overlay",
        })
    }
}

/// Where `a` and `b` lie face to face: every pair of a face of `a` and a face of `b` whose
/// surfaces are one surface turned over within the coincidence, with the regions where the
/// faces overlap (research 74 §6, the port of `flush_contact`; it replaces the centroid
/// test, which compared a face's centroid with the other's plane and never asked whether
/// the faces overlap).
///
/// The coincidence and the overlay's resolution are the coarser of the two bodies'. Work is [`faces_within`]'s walk, a
/// unit per pair of atoms the overlays cross, nothing for a pair the closed forms reject, and
/// [`faces_contact`]'s search for a pair they do not settle, up to a set number of units each.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`] from the budget and `stop`;
/// [`BodyqRefusal::EmptyBody`](crate::BodyqRefusal::EmptyBody) for a body with no face;
/// [`BodyqDefect::Overlay`] for an overlay whose pieces do not close; a face's outward
/// normal's own errors.
pub fn flush_contact(
    a: &Brep,
    b: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FlushContact, BodyqError> {
    let within = coincidence(a, None).max(coincidence(b, None));
    let res = if b.resolution().zone() > a.resolution().zone() {
        b.resolution()
    } else {
        a.resolution()
    };
    let mut out = FlushContact::default();
    for (ia, ib) in faces_within(a, b, within, budget, stop)? {
        stop.check()?;
        let (Some(fa), Some(fb)) = (a.face(ia), b.face(ib)) else {
            continue;
        };
        let doubt = |why| Unsettled { a: ia, b: ib, why };
        let chart = match one_surface(a, fa, b, fb, within)? {
            Same::No => continue,
            Same::Doubt(why) => {
                if !apart(a, ia, b, ib, within, budget, stop)? {
                    out.unsettled.push(doubt(why));
                }
                continue;
            }
            Same::Yes(chart) => chart,
        };
        match overlap(&chart, fa, fb, within, res, budget, stop)? {
            Ok(overlap) if overlap.is_empty() => {}
            Ok(overlap) => {
                let area = overlap.iter().map(|r| area(&chart, r)).sum();
                out.flush.push(Flush {
                    a: ia,
                    b: ib,
                    chart,
                    overlap,
                    area,
                });
            }
            Err(why) => {
                if !apart(a, ia, b, ib, within, budget, stop)? {
                    out.unsettled.push(doubt(why));
                }
            }
        }
    }
    Ok(out)
}

/// The most units one pair's proof of standing apart may take ([`apart`]). The search's cells
/// shrink with the gap where two walls run side by side: a call with two cubic walls 4 by 10 a gap
/// of 0.1 apart takes 61,000 units, 249,000 at 0.01, 2.3 million at 0.001, over 20 million at 1e-4.
/// Past this the pair is unsettled, which is what every such pair was before it was asked.
const MOST_APART: u64 = 1 << 18;

/// Whether face `ia` of `a` and face `ib` of `b`, within their edges, are proved farther
/// apart than `within`. A search that ends without that proof answers no, one that took
/// [`MOST_APART`] units or met a face it cannot read among them: only the caller's budget and
/// `stop` end the query.
// perf: up to `MOST_APART` units for each pair the closed forms do not settle.
fn apart(
    a: &Brep,
    ia: FaceId,
    b: &Brep,
    ib: FaceId,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let aim = Aim::Decide {
        allowance: within,
        width: within,
    };
    let mut own = Budget::new(MOST_APART.min(budget.remaining()));
    let found = faces_contact(a, &[ia], b, &[ib], aim, &mut own, stop);
    // (a search the caller's budget cut short is past it here)
    budget.charge(own.used())?;
    match found {
        Ok(found) => Ok(found.gap.lower() > within),
        Err(ContactError::Short { reached, why }) => match why {
            Short::Stopped => Err(BodyqError::Cancelled),
            _ => Ok(reached.gap.lower() > within),
        },
        Err(ContactError::Query(BodyqError::Refused(_) | BodyqError::Unsupported(_))) => Ok(false),
        Err(ContactError::Query(e)) => Err(e),
    }
}

/// Whether two faces' surfaces are one surface turned over.
enum Same {
    No,
    Doubt(FlushDoubt),
    Yes(Chart),
}

/// A point of `face`'s surface (at its uv box's middle) and the outward normal there.
fn sample(body: &Brep, face: Face<'_>) -> Result<Option<(Point3, Vec3)>, BodyqError> {
    let uv = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?
        .mid();
    Ok(outward_normal(body, face.id(), uv)?.map(|n| (face.surface().point(uv), n)))
}

/// `frame` turned so its z is along `n`.
fn along(frame: &Frame, n: Vec3) -> Option<Frame> {
    let z = frame.z().as_vec();
    if z.dot(n) >= 0.0 {
        Some(*frame)
    } else {
        Frame::new(frame.origin(), -z, frame.x().as_vec())
    }
}

/// Whether `fa` of `a` and `fb` of `b` lie on one surface with opposite outward normals.
fn one_surface(
    a: &Brep,
    fa: Face<'_>,
    b: &Brep,
    fb: Face<'_>,
    within: f64,
) -> Result<Same, BodyqError> {
    let (sa, sb) = (fa.surface(), fb.surface());
    if sa.is_analytic()
        && sb.is_analytic()
        && core::mem::discriminant(sa) != core::mem::discriminant(sb)
    {
        return Ok(Same::No);
    }
    if !sa.is_analytic() || !sb.is_analytic() {
        return Ok(Same::Doubt(FlushDoubt::Surface));
    }
    let (Some((pa, na)), Some((pb, nb))) = (sample(a, fa)?, sample(b, fb)?) else {
        return Ok(Same::Doubt(FlushDoubt::Surface));
    };
    Ok(match (sa, sb) {
        (Surface::Plane(qa), Surface::Plane(qb)) => {
            let turned = along(qb.frame(), nb).and_then(|f| along(&f, -nb));
            let (Some(fa_out), Some(fb_in), Some(bx)) =
                (along(qa.frame(), na), turned, fa.bounding_box())
            else {
                return Ok(Same::Doubt(FlushDoubt::Surface));
            };
            match plane_bound(&Plane::new(fa_out), &Plane::new(fb_in), &bx) {
                Ok(d) if d <= within => Same::Yes(Chart::Plane { frame: *qa.frame() }),
                _ => Same::No,
            }
        }
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => {
            let (fra, frb) = (ca.frame(), cb.frame());
            let (za, zb) = (fra.z().as_vec(), frb.z().as_vec());
            let sin = za.cross(zb).length();
            let Some(bx) = fa.bounding_box() else {
                return Ok(Same::Doubt(FlushDoubt::Surface));
            };
            let d = frb.origin() - fra.origin();
            let off = (d - za * d.dot(za)).length();
            let reach = (bx.max() - bx.min()).length() + (bx.mid() - fra.origin()).length();
            let (ra, rb) = (ca.radius().mm(), cb.radius().mm());
            let gap = off + sin * (reach + d.length()) + (ra - rb).abs();
            let convex = |p: Point3, n: Vec3, f: &Frame| {
                let v = p - f.origin();
                let z = f.z().as_vec();
                n.dot(v - z * v.dot(z)) > 0.0
            };
            if sin > CREASE || gap > within || convex(pa, na, fra) == convex(pb, nb, frb) {
                Same::No
            } else {
                Same::Yes(Chart::Cylinder {
                    frame: *fra,
                    radius: ra,
                })
            }
        }
        (Surface::Sphere(ka), Surface::Sphere(kb)) => {
            let (fra, frb) = (ka.frame(), kb.frame());
            let (ra, rb) = (ka.radius().mm(), kb.radius().mm());
            let gap = (frb.origin() - fra.origin()).length() + (ra - rb).abs();
            let convex = |p: Point3, n: Vec3, f: &Frame| n.dot(p - f.origin()) > 0.0;
            if gap > within || convex(pa, na, fra) == convex(pb, nb, frb) {
                return Ok(Same::No);
            }
            let own = |frame: &Frame, radius| Chart::Sphere {
                frame: *frame,
                radius,
            };
            // Only about one axis do both faces' edges run along the chart's lines. A whole
            // sphere has no edge but its seam, and its rectangle is the same about any axis.
            let sin = fra.z().as_vec().cross(frb.z().as_vec()).length();
            if (sin <= CREASE && sin * ra <= within) || whole(&own(frb, rb), fb, within) {
                Same::Yes(own(fra, ra))
            } else if whole(&own(fra, ra), fa, within) {
                Same::Yes(own(frb, ra))
            } else {
                Same::Doubt(FlushDoubt::Edge)
            }
        }
        (Surface::Cone(ka), Surface::Cone(kb)) => {
            let (Some((fra, aa)), Some((frb, ab)), Some(bx)) =
                (tip(ka), tip(kb), fa.bounding_box())
            else {
                return Ok(Same::Doubt(FlushDoubt::Surface));
            };
            let (za, zb) = (fra.z().as_vec(), frb.z().as_vec());
            let sin = za.cross(zb).length();
            let reach = (bx.max() - bx.min()).length() + (bx.mid() - fra.origin()).length();
            let gap = (frb.origin() - fra.origin()).length() + (sin + (aa - ab).abs()) * reach;
            let off_axis = |p: Point3, f: &Frame| {
                let v = p - f.origin();
                let z = f.z().as_vec();
                v - z * v.dot(z)
            };
            let convex = |p: Point3, n: Vec3, f: &Frame| n.dot(off_axis(p, f)) > 0.0;
            let scale = off_axis(pa, &fra).length();
            if sin > CREASE
                || za.dot(zb) <= 0.0
                || gap > within
                || convex(pa, na, &fra) == convex(pb, nb, &frb)
            {
                Same::No
            } else if scale > 0.0 {
                Same::Yes(Chart::Cone {
                    frame: fra,
                    half_angle: aa,
                    scale,
                })
            } else {
                Same::Doubt(FlushDoubt::Surface)
            }
        }
        (Surface::Torus(ta), Surface::Torus(tb)) => {
            let (fra, frb) = (ta.frame(), tb.frame());
            let (za, zb) = (fra.z().as_vec(), frb.z().as_vec());
            let sin = za.cross(zb).length();
            let Some(bx) = fa.bounding_box() else {
                return Ok(Same::Doubt(FlushDoubt::Surface));
            };
            let d = frb.origin() - fra.origin();
            let reach = (bx.max() - bx.min()).length() + (bx.mid() - fra.origin()).length();
            let (big_a, ra) = (ta.major().mm(), ta.minor().mm());
            let (big_b, rb) = (tb.major().mm(), tb.minor().mm());
            let gap = d.length() + sin * reach + (big_a - big_b).abs() + (ra - rb).abs();
            // Convex where the normal points away from the tube's centre circle.
            let convex = |p: Point3, n: Vec3, f: &Frame, big: f64| {
                let v = p - f.origin();
                let z = f.z().as_vec();
                let out = v - z * v.dot(z);
                let len = out.length();
                len > 0.0 && n.dot(v - out * (big / len)) > 0.0
            };
            if sin > CREASE
                || gap > within
                || convex(pa, na, fra, big_a) == convex(pb, nb, frb, big_b)
            {
                Same::No
            } else {
                Same::Yes(Chart::Torus {
                    frame: *fra,
                    major: big_a,
                    minor: ra,
                })
            }
        }
        _ => Same::No,
    })
}

/// Whether `face` covers the whole of its sphere, `chart` its own: one loop round the chart's
/// whole rectangle, a turn by half a turn.
fn whole(chart: &Chart, face: Face<'_>, within: f64) -> bool {
    let Chart::Sphere { radius, .. } = *chart else {
        return false;
    };
    let Ok(loops) = round_loops(chart, face, within) else {
        return false;
    };
    let [ring] = loops.as_slice() else {
        return false;
    };
    let twice: f64 = ring
        .iter()
        .map(|s| s.start().x * s.end().y - s.end().x * s.start().y)
        .sum();
    let (wide, high) = (TAU * radius, PI * radius);
    0.5 * twice.abs() >= wide * high - within * (wide + high)
}

/// A cone's apex frame (its z along the axis into the nappe, its x the cone's) and its
/// unsigned half-angle.
fn tip(k: &Cone) -> Option<(Frame, f64)> {
    let f = k.frame();
    let z = f.z().as_vec() * k.sense().sign();
    let slope = fmath::tan(k.half_angle());
    let apex = f.origin() + z * (-k.radius().mm() / slope);
    let open = z * slope.signum();
    Frame::new(apex, open, f.x().as_vec()).map(|frame| (frame, k.half_angle().abs()))
}

/// The overlap of `fa` and `fb` in `chart`: `Ok(Err(_))` for a pair the chart or the
/// overlay cannot settle.
fn overlap(
    chart: &Chart,
    fa: Face<'_>,
    fb: Face<'_>,
    within: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<Region>, FlushDoubt>, BodyqError> {
    let drawn = |face| match chart {
        Chart::Plane { frame } => plane_loops(face, frame, within),
        _ => round_loops(chart, face, within),
    };
    let (la, lb) = match (drawn(fa), drawn(fb)) {
        (Ok(la), Ok(lb)) => (la, lb),
        (Err(why), _) | (_, Err(why)) => return Ok(Err(why)),
    };
    let shifts = match *chart {
        Chart::Plane { .. } => vec![(0.0, 0.0)],
        Chart::Cylinder { radius, .. } | Chart::Sphere { radius, .. } => {
            turns(&la, &lb, TAU * radius, None)
        }
        Chart::Cone { scale, .. } => turns(&la, &lb, TAU * scale, None),
        Chart::Torus { major, minor, .. } => turns(&la, &lb, TAU * major, Some(TAU * minor)),
    };
    let Some(ra) = region(la, (0.0, 0.0), res) else {
        return Ok(Err(FlushDoubt::Loops));
    };
    let mut rb = Vec::with_capacity(shifts.len());
    for by in shifts {
        let Some(r) = region(lb.clone(), by, res) else {
            return Ok(Err(FlushDoubt::Loops));
        };
        rb.push(r);
    }
    let rb: Vec<&Region> = rb.iter().collect();
    match boolean(&[&ra], &rb, RegionOp::Intersect, res, budget, stop) {
        Ok(pieces) => Ok(Ok(pieces.into_iter().map(|p| p.region).collect())),
        Err(RegionBooleanError::Exhausted(e)) => Err(e.into()),
        Err(RegionBooleanError::Stopped) => Err(BodyqError::Cancelled),
        Err(RegionBooleanError::Undecided) => Ok(Err(FlushDoubt::Overlay)),
        Err(_) => Err(BodyqError::Defect(BodyqDefect::Overlay { face: fa.id() })),
    }
}

/// The shifts by whole turns (`period` long in the chart along x, and `round` along y on a
/// torus) that bring `b`'s loops over `a`'s.
fn turns(
    a: &[Vec<Segment>],
    b: &[Vec<Segment>],
    period: f64,
    round: Option<f64>,
) -> Vec<(f64, f64)> {
    let xs = periods(a, b, period, |p| p.x);
    let ys = match round {
        Some(period) => periods(a, b, period, |p| p.y),
        None => vec![0.0],
    };
    xs.iter()
        .flat_map(|&dx| ys.iter().map(move |&dy| (dx, dy)))
        .collect()
}

/// The shifts by whole multiples of `period` along the coordinate `at` that bring `b`'s
/// span over `a`'s.
fn periods(
    a: &[Vec<Segment>],
    b: &[Vec<Segment>],
    period: f64,
    at: impl Fn(Point2) -> f64,
) -> Vec<f64> {
    let span = |loops: &[Vec<Segment>]| {
        loops
            .iter()
            .flatten()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
                let (p, q) = (at(s.start()), at(s.end()));
                (lo.min(p).min(q), hi.max(p).max(q))
            })
    };
    let ((alo, ahi), (blo, bhi)) = (span(a), span(b));
    if !(alo <= ahi && blo <= bhi) || period <= 0.0 {
        return Vec::new();
    }
    let first = ((alo - bhi) / period).floor() as i64;
    let last = ((ahi - blo) / period).ceil() as i64;
    (first..=last)
        .map(|k| k as f64 * period)
        .filter(|d| blo + d < ahi && bhi + d > alo)
        .collect()
}

/// `loops` moved by `by` as a region: the loop of greatest area outside, the rest holes;
/// `None` when they are no region.
fn region(loops: Vec<Vec<Segment>>, by: (f64, f64), res: Resolution) -> Option<Region> {
    let moved: Vec<Vec<Segment>> = if by == (0.0, 0.0) {
        loops
    } else {
        loops
            .into_iter()
            .map(|l| {
                l.iter()
                    .map(|s| s.translated(Vec2::new(by.0, by.1)))
                    .collect()
            })
            .collect()
    };
    let size =
        |l: &Vec<Segment>| Region::new(l.clone(), Vec::new(), res).map_or(0.0, |r| r.area().abs());
    let mut moved = moved;
    let sizes: Vec<f64> = moved.iter().map(size).collect();
    let at = sizes
        .iter()
        .enumerate()
        .max_by(|x, y| x.1.total_cmp(y.1))
        .map(|(i, _)| i)?;
    let outer = moved.swap_remove(at);
    Region::new(outer, moved, res).ok()
}

/// `p` in the plane `frame`: its coordinates and its height above.
fn local(frame: &Frame, p: Point3) -> (Point2, f64) {
    let d = p - frame.origin();
    (
        Point2::new(d.dot(frame.x().as_vec()), d.dot(frame.y().as_vec())),
        d.dot(frame.z().as_vec()),
    )
}

/// A planar face's loops in the plane `frame`, from its edges' lines and circles.
fn plane_loops(
    face: Face<'_>,
    frame: &Frame,
    within: f64,
) -> Result<Vec<Vec<Segment>>, FlushDoubt> {
    let mut loops = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            let (s, h) = local(frame, u.start().point());
            let (e, he) = local(frame, u.end().point());
            if h.abs() > within || he.abs() > within {
                return Err(FlushDoubt::Loops);
            }
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            match curve {
                Curve::Line(_) => segs.push(Segment::line(s, e)),
                Curve::Circle(c) => {
                    let f = c.frame();
                    let (centre, hc) = local(frame, f.origin());
                    if hc.abs() > within
                        || f.z().as_vec().cross(frame.z().as_vec()).length() > CREASE
                    {
                        return Err(FlushDoubt::Edge);
                    }
                    // Counter-clockwise about the chart's z along the use.
                    let flips = [
                        c.sense() == Sense::Reversed,
                        u.sense() == Sense::Reversed,
                        f.z().as_vec().dot(frame.z().as_vec()) < 0.0,
                    ];
                    let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
                    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                    let [e0, e1] = edge.ends();
                    let whole = e0 == e1 && interval.max() - interval.min() > TAU - 1e-9;
                    // a whole circle starts at its edge's vertex (PF1373)
                    segs.push(if whole {
                        Segment::circle_seamed_at(centre, c.radius().mm(), s, sense)
                            .ok_or(FlushDoubt::Edge)?
                    } else {
                        Segment::arc(centre, s, e, sense)
                    });
                }
                _ => return Err(FlushDoubt::Edge),
            }
        }
        if !segs.is_empty() {
            loops.push(segs);
        }
    }
    if loops.is_empty() {
        return Err(FlushDoubt::Loops);
    }
    Ok(loops)
}

/// A round face's angles and heights (or latitudes) in its own surface's terms.
fn step_of(surface: &Surface, uv: Point2) -> Option<Point2> {
    match surface {
        Surface::Cylinder(c) => Some(c.to_step(uv)),
        Surface::Sphere(s) => Some(s.to_step(uv)),
        Surface::Cone(k) => Some(k.to_step(uv)),
        Surface::Torus(t) => Some(t.to_step(uv)),
        _ => None,
    }
}

/// The surface's point at its own angle and height (or latitude).
fn of_step(surface: &Surface, step: Point2) -> Option<Point3> {
    match surface {
        Surface::Cylinder(c) => Some(c.point(c.from_step(step))),
        Surface::Sphere(s) => Some(s.point(s.from_step(step))),
        Surface::Cone(k) => Some(k.point(k.from_step(step))),
        Surface::Torus(t) => Some(t.point(t.from_step(step))),
        _ => None,
    }
}

/// A point's angle about the axis and its second coordinate in a round chart, before
/// scaling: the height on a cylinder, the latitude on a sphere, the distance from the apex
/// on a cone, the angle round the tube on a torus.
fn angles(chart: &Chart, p: Point3) -> Point2 {
    let frame = chart.frame();
    let v = p - frame.origin();
    let (x, y, z) = (
        v.dot(frame.x().as_vec()),
        v.dot(frame.y().as_vec()),
        v.dot(frame.z().as_vec()),
    );
    let phi = fmath::atan2(y, x);
    match *chart {
        Chart::Sphere { .. } => {
            let r = v.length();
            let s = if r > 0.0 {
                (z / r).clamp(-1.0, 1.0)
            } else {
                0.0
            };
            Point2::new(phi, fmath::asin(s))
        }
        Chart::Cone { .. } => Point2::new(phi, v.length()),
        Chart::Torus { major, .. } => Point2::new(phi, fmath::atan2(z, fmath::hypot(x, y) - major)),
        _ => Point2::new(phi, z),
    }
}

/// `x` brought into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    let w = (x + PI).rem_euclid(TAU) - PI;
    if w <= -PI { w + TAU } else { w }
}

/// The map from a round face's own STEP angles and heights to the chart: an angle turned
/// and maybe reversed, the second coordinate moved, scaled and maybe reversed, found by
/// placing three points of the face's surface in the chart (the surfaces are one within the
/// coincidence, so the map is exact up to it). A cone's points are taken 1 and 2 mm from
/// the axis, clear of the apex, where the angle about the axis is undefined.
fn step_map(chart: &Chart, surface: &Surface) -> Option<impl Fn(Point2) -> Point2> {
    // The x scale, the step height of the base point and the rise to the raised one.
    let (sx, h0, rise) = match (*chart, surface) {
        (Chart::Cylinder { radius, .. }, _) => (radius, 0.0, 1.0),
        (Chart::Sphere { radius, .. }, _) => (radius, 0.0, 0.5),
        (Chart::Cone { scale, .. }, Surface::Cone(k)) => {
            let slope = fmath::tan(k.half_angle());
            (scale, (1.0 - k.radius().mm()) / slope, 1.0 / slope)
        }
        (Chart::Torus { major, .. }, _) => (major, 0.0, 1.0),
        _ => return None,
    };
    let at = |s: Point2| of_step(surface, s).map(|p| angles(chart, p));
    let base = at(Point2::new(0.0, h0))?;
    let turned = at(Point2::new(1.0, h0))?;
    let raised = at(Point2::new(0.0, h0 + rise))?;
    let sign = |d: f64| if d >= 0.0 { 1.0 } else { -1.0 };
    let sigma = sign(wrap(turned.x - base.x));
    // `y = eps + ys * (tau * (step - h0))`.
    let (eps, ys, tau) = match (*chart, surface) {
        (Chart::Cylinder { .. }, _) => (base.y, 1.0, sign(raised.y - base.y)),
        (Chart::Sphere { radius, .. }, _) => (0.0, radius, sign(raised.y - base.y)),
        (Chart::Cone { .. }, Surface::Cone(k)) => (
            base.y,
            1.0 / fmath::cos(k.half_angle()),
            sign((raised.y - base.y) * rise),
        ),
        (Chart::Torus { minor, .. }, _) => (minor * base.y, minor, sign(wrap(raised.y - base.y))),
        _ => return None,
    };
    let delta = base.x;
    Some(move |s: Point2| Point2::new(sx * (delta + sigma * s.x), eps + ys * (tau * (s.y - h0))))
}

/// A round face's loops in `chart`: each use's pcurve must be a uv line along one
/// direction, which the chart takes to a horizontal or vertical line.
fn round_loops(
    chart: &Chart,
    face: Face<'_>,
    within: f64,
) -> Result<Vec<Vec<Segment>>, FlushDoubt> {
    let surface = face.surface();
    let map = step_map(chart, surface).ok_or(FlushDoubt::Surface)?;
    let to_chart = |uv: Point2| step_of(surface, uv).map(&map).ok_or(FlushDoubt::Surface);
    let mut loops = Vec::new();
    for lp in face.loops() {
        let mut pts: Vec<Point2> = Vec::new();
        for u in lp.uses() {
            let ends = match u.geom() {
                UseGeom::Pcurve { curve, interval } => {
                    if !matches!(curve, Curve2::Line(_) | Curve2::AngleLine(_)) {
                        return Err(FlushDoubt::Edge);
                    }
                    let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                    if u.sense() == Sense::Reversed {
                        [q, p]
                    } else {
                        [p, q]
                    }
                }
                UseGeom::Point(p) => [*p, *p],
            };
            for e in ends {
                let c = to_chart(e)?;
                if pts.last().is_none_or(|l| far(*l, c, within)) {
                    pts.push(c);
                }
            }
        }
        if pts.len() > 1
            && pts
                .first()
                .zip(pts.last())
                .is_some_and(|(f, l)| !far(*f, *l, within))
        {
            pts.pop();
        }
        if pts.len() < 3 {
            return Err(FlushDoubt::Loops);
        }
        on_axes(&mut pts, within)?;
        let segs = pts
            .iter()
            .zip(pts.iter().cycle().skip(1))
            .map(|(p, q)| Segment::line(*p, *q))
            .collect();
        loops.push(segs);
    }
    if loops.is_empty() {
        return Err(FlushDoubt::Loops);
    }
    Ok(loops)
}

/// A loop's points in a round chart, each step snapped onto the chart axis it runs along
/// within `within`; the closing step too, by moving the last point, which must leave the
/// step into it along its axis (PF2681: a pin's wall whose top circle ends 6.7e-16 in the
/// chart from where its seam starts). [`FlushDoubt::Edge`] for a step along neither axis,
/// [`FlushDoubt::Loops`] for a closing step that cannot be snapped so.
fn on_axes(pts: &mut [Point2], within: f64) -> Result<(), FlushDoubt> {
    let first = *pts.first().ok_or(FlushDoubt::Loops)?;
    let mut prev = first;
    for q in pts.iter_mut().skip(1) {
        if (q.x - prev.x).abs() <= within {
            q.x = prev.x;
        } else if (q.y - prev.y).abs() <= within {
            q.y = prev.y;
        } else {
            return Err(FlushDoubt::Edge);
        }
        prev = *q;
    }
    if prev.x == first.x || prev.y == first.y {
        return Ok(());
    }
    let [.., before, last] = pts else {
        return Err(FlushDoubt::Loops);
    };
    if (last.x - first.x).abs() <= within && before.y == last.y {
        last.x = first.x;
    } else if (last.y - first.y).abs() <= within && before.x == last.x {
        last.y = first.y;
    } else {
        return Err(FlushDoubt::Loops);
    }
    Ok(())
}

/// Whether two chart points are more than `within` apart along either axis.
fn far(p: Point2, q: Point2, within: f64) -> bool {
    (p.x - q.x).abs() > within || (p.y - q.y).abs() > within
}

/// The area on the surface of a region in `chart`: by Green, the integral of `P dx` round
/// its loops, `-dP/dy` the area element per unit of chart area (the overlap's segments are
/// lines).
fn area(chart: &Chart, r: &Region) -> f64 {
    // The integral of `P dx` along the line from `p` to `q`.
    let piece: Box<dyn Fn(Point2, Point2) -> f64> = match *chart {
        Chart::Plane { .. } | Chart::Cylinder { .. } => return r.area(),
        // The element `cos(lat)`: `P = -r sin(y / r)`.
        Chart::Sphere { radius, .. } => Box::new(move |p: Point2, q: Point2| {
            let (dx, dy) = (q.x - p.x, q.y - p.y);
            if dy.abs() <= f64::EPSILON * radius {
                -radius * fmath::sin(p.y / radius) * dx
            } else {
                -radius * radius * dx / dy * (fmath::cos(p.y / radius) - fmath::cos(q.y / radius))
            }
        }),
        // The element `l sin(a) / s`: `P = -sin(a) y^2 / (2 s)`, and `y^2` along the line
        // averages to `(p^2 + p q + q^2) / 3`.
        Chart::Cone {
            half_angle, scale, ..
        } => {
            let c = fmath::sin(half_angle) / (2.0 * scale);
            Box::new(move |p: Point2, q: Point2| {
                -c * (q.x - p.x) * (p.y * p.y + p.y * q.y + q.y * q.y) / 3.0
            })
        }
        // The element `1 + (r / R) cos(y / r)`: `P = -(y + (r^2 / R) sin(y / r))`.
        Chart::Torus { major, minor, .. } => Box::new(move |p: Point2, q: Point2| {
            let (dx, dy) = (q.x - p.x, q.y - p.y);
            let k = minor * minor / major;
            let wave = if dy.abs() <= f64::EPSILON * minor {
                fmath::sin(p.y / minor) * dx
            } else {
                minor * dx / dy * (fmath::cos(p.y / minor) - fmath::cos(q.y / minor))
            };
            -(0.5 * (p.y + q.y) * dx + k * wave)
        }),
    };
    core::iter::once(r.outer())
        .chain(r.holes())
        .flat_map(Loop::segments)
        .map(|s| piece(s.start(), s.end()))
        .sum()
}

#[cfg(test)]
mod on_axes_tests {
    use super::*;

    #[test]
    fn a_loop_closing_within_the_coincidence_is_snapped_onto_its_axis() {
        let turn = TAU * 3.0;
        // SolidCraft's chamfered pin's wall: its top circle ends 6.7e-16 from the seam's foot.
        let mut pts = [
            Point2::new(0.0, 0.0),
            Point2::new(turn, 0.0),
            Point2::new(turn, 8.5),
            Point2::new(6.661338147750939e-16, 8.5),
        ];
        assert_eq!(on_axes(&mut pts, 1e-5), Ok(()));
        assert_eq!(pts[3], Point2::new(0.0, 8.5));
        // Off by more than the coincidence: no loop of the chart.
        let mut far_off = [
            Point2::new(0.0, 0.0),
            Point2::new(turn, 0.0),
            Point2::new(turn, 8.5),
            Point2::new(2e-5, 8.5),
        ];
        assert_eq!(on_axes(&mut far_off, 1e-5), Err(FlushDoubt::Loops));
        // A last point whose snap would move its own step off its axis.
        let mut corner = [
            Point2::new(0.0, 0.0),
            Point2::new(0.0, 8.5),
            Point2::new(5.0, 8.5),
            Point2::new(5.0, 1e-6),
            Point2::new(2.0, 1e-6),
        ];
        assert_eq!(on_axes(&mut corner, 1e-5), Err(FlushDoubt::Loops));
        // One the snap leaves on its step's axis: closed.
        let mut along = [
            Point2::new(0.0, 0.0),
            Point2::new(turn, 0.0),
            Point2::new(turn, 8.5),
            Point2::new(1.0, 8.5),
            Point2::new(1.0, 1e-6),
        ];
        assert_eq!(on_axes(&mut along, 1e-5), Ok(()));
        assert_eq!(along[4], Point2::new(1.0, 0.0));
    }
}
