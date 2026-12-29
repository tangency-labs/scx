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
//!    Parts of a sphere about two axes have no chart in common. Where one of them goes the
//!    whole way round its axis between two latitudes and the other is proved to lie inside it
//!    (a whole sphere holds any), the overlap is that other face, in its own chart.
//! 4. **Area.** A plane's and a cylinder's charts keep area; on the others the area is
//!    Green's integral of `P dx` round the overlap's loops, `P` an antiderivative of the
//!    area element in `y` (§48b, §48c).
//!
//! A pair the closed forms do not reach (NURBS, a slanted pcurve on a round face, an
//! overlay the certified crossings cannot settle) is answered as [`Unsettled`], never
//! guessed, unless the two faces are proved farther apart than the coincidence
//! ([`faces_contact`]): boxes that meet say nothing of the faces in them.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::{Brep, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Loop, Region, RegionBooleanError, RegionOp, Segment, boolean};
use scx_surface::{Aim, CREASE, Cone, Plane, Short, Sphere, Surface, plane_bound};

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
    /// The chart the overlap is drawn in: of `a`'s surface. Where both are parts of a sphere about
    /// two axes, of the surface of the one that lies inside the other, whichever is `a`.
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
    /// edges no one chart takes to lines and neither of which is proved to lie inside the other.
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
/// unit per pair of atoms the overlays cross, a unit or two per edge use of the faces it draws
/// and a part of one per edge use and loop for their regions, nothing for a pair the closed forms
/// reject, and [`faces_contact`]'s search for a pair they do not settle, up to a set number of
/// units each.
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
        let (chart, held) = match one_surface(a, fa, b, fb, within, budget, stop)? {
            Same::No => continue,
            Same::Doubt(why) => {
                if !apart(a, ia, b, ib, within, budget, stop)? {
                    out.unsettled.push(doubt(why));
                }
                continue;
            }
            Same::Yes(chart) => (chart, None),
            Same::Held(chart, loops) => (chart, Some(loops)),
        };
        let mut pay = |units| {
            stop.check()?;
            Ok(budget.charge(units)?)
        };
        let shared = match held {
            Some(loops) => region(loops, (0.0, 0.0), res, &mut pay)?
                .map(|r| vec![r])
                .ok_or(FlushDoubt::Loops),
            None => overlap(&chart, fa, fb, within, res, budget, stop)?,
        };
        match shared {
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

/// Pays for units of work before they are done, and says when to stop.
type Pay<'a> = dyn FnMut(u64) -> Result<(), BodyqError> + 'a;

/// Why a face's loops were not drawn.
#[derive(Debug)]
enum Halt {
    Doubt(FlushDoubt),
    /// The budget ran out or the caller asked to stop.
    Ended(BodyqError),
}

impl From<FlushDoubt> for Halt {
    fn from(why: FlushDoubt) -> Self {
        Self::Doubt(why)
    }
}

impl From<BodyqError> for Halt {
    fn from(e: BodyqError) -> Self {
        Self::Ended(e)
    }
}

/// A drawing's doubt as an answer, its end as an error.
fn settle<T>(drawn: Result<T, Halt>) -> Result<Result<T, FlushDoubt>, BodyqError> {
    match drawn {
        Ok(t) => Ok(Ok(t)),
        Err(Halt::Doubt(why)) => Ok(Err(why)),
        Err(Halt::Ended(e)) => Err(e),
    }
}

/// Whether two faces' surfaces are one surface turned over.
enum Same {
    No,
    Doubt(FlushDoubt),
    Yes(Chart),
    /// Two parts of a sphere about two axes, one inside the other: its chart and its loops there.
    Held(Chart, Vec<Vec<Segment>>),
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
    budget: &mut Budget,
    stop: &Stop,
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
            // Only about one axis do both faces' edges run along the chart's lines. The larger
            // radius, so that the order of the bodies does not decide: the tilt alone moves no
            // point of either face by more than `within` (`gap` above is held to it on its own).
            let sin = fra.z().as_vec().cross(frb.z().as_vec()).length();
            if sin <= CREASE && sin * ra.max(rb) <= within {
                Same::Yes(own(fra, ra))
            } else {
                // Each in its own chart, so that the order of the bodies does not decide.
                let mut pay = |units| {
                    stop.check()?;
                    Ok(budget.charge(units)?)
                };
                if let Some(held) = held(fa, fb, within, MOST_HELD, &mut pay)? {
                    held
                } else if let Some(held) = held(fb, fa, within, MOST_HELD, &mut pay)? {
                    held
                } else {
                    Same::Doubt(FlushDoubt::Edge)
                }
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

/// The most drawn segments of a part of a sphere [`held`] takes, counted once ends that lie close
/// together are made one, so the face can have more uses: its region is built in one step that
/// cannot be stopped, and asks for each hole after the whole outer loop.
const MOST_HELD: usize = 1 << 10;

/// The chart of a sphere's own frame and radius.
const fn own_chart(sphere: &Sphere) -> Chart {
    Chart::Sphere {
        frame: *sphere.frame(),
        radius: sphere.radius().mm(),
    }
}

/// `face`, a part of a sphere, in its own chart, where it is proved to lie inside `holder`, a part
/// of the same sphere about another axis; `None` where it is not, or has more than
/// `most` edge uses.
///
/// `holder` must be a [`zone`]. `face` lies between two latitudes about its own axis, and all
/// that lies between those lies, about the other axis, between the least and the greatest angle
/// from its pole that the tilt allows: exact for a face that goes the whole way round, wider
/// than need be for one that does not. `most` is [`MOST_HELD`].
// perf: a walk over the edge uses of both faces, twice for a pair neither of which holds the
// other, for two parts of a sphere about two axes alone.
fn held(
    face: Face<'_>,
    holder: Face<'_>,
    within: f64,
    most: usize,
    pay: &mut Pay<'_>,
) -> Result<Option<Same>, BodyqError> {
    let (Surface::Sphere(sphere), Surface::Sphere(about)) = (face.surface(), holder.surface())
    else {
        return Ok(None);
    };
    let Some([south, north]) = zone(holder, within, pay)? else {
        return Ok(None);
    };
    let (chart, radius) = (own_chart(sphere), sphere.radius().mm());
    let whole = south <= -FRAC_PI_2 && north >= FRAC_PI_2;
    let loops = match settle(round_loops(&chart, face, within, pay))? {
        Ok(loops) => loops,
        Err(why) => return Ok(whole.then_some(Same::Doubt(why))),
    };
    if loops.iter().map(Vec::len).sum::<usize>() > most {
        return Ok(None);
    }
    if !whole {
        let (lo, hi) = loops
            .iter()
            .flatten()
            .map(|s| s.start().y / radius)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), y| {
                (lo.min(y), hi.max(y))
            });
        let (z, axis) = (sphere.frame().z().as_vec(), about.frame().z().as_vec());
        let tilt = fmath::atan2(z.cross(axis).length(), z.dot(axis));
        // The least angle from the direction at `at` from `z` to a point between the latitudes.
        let clear = |at: f64| (FRAC_PI_2 - hi - at).max(at - (FRAC_PI_2 - lo)).max(0.0);
        // The surfaces lie `within` apart, `face`'s points were merged and snapped by as much
        // each, and `holder`'s edges lie half of it off their latitudes.
        let slack = 4.0 * within / radius;
        if (north < FRAC_PI_2 && clear(tilt) <= FRAC_PI_2 - north + slack)
            || (south > -FRAC_PI_2 && clear(PI - tilt) <= FRAC_PI_2 + south + slack)
        {
            return Ok(None);
        }
    }
    Ok(Some(Same::Held(chart, loops)))
}

/// The latitudes about its sphere's axis, in radians and the southern first, between which
/// `face` covers the sphere the whole way round: `-pi/2` and `pi/2` for a whole sphere. `None`
/// for a face of any other shape, or one that cannot be told.
///
/// Read off the face's own angles, before any point is merged or snapped: its one loop must run
/// along the four sides of a rectangle a whole turn wide, each step along one side, however the
/// sides are divided and wherever the seam lies. So a step inward from the seam or a pole is no
/// zone, however little area it cuts off. A point may lie less than half of `within` off its
/// side, so that nothing `within` wide is missing at the seam or a pole.
fn zone(face: Face<'_>, within: f64, pay: &mut Pay<'_>) -> Result<Option<[f64; 2]>, BodyqError> {
    let surface = face.surface();
    let Surface::Sphere(sphere) = surface else {
        return Ok(None);
    };
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return Ok(None);
    };
    let chart = own_chart(sphere);
    // (a reversed sphere's own latitudes run against its axis)
    let Some(map) = step_map(&chart, surface) else {
        return Ok(None);
    };
    let mut pts = Vec::new();
    for u in lp.uses() {
        pay(1)?;
        let Ok(ends) = straight_ends(u.geom(), u.sense()) else {
            return Ok(None);
        };
        for e in ends {
            let Some(p) = step_of(surface, e).map(&map) else {
                return Ok(None);
            };
            pts.push(p);
        }
    }
    Ok(full_turn(&pts, sphere.radius().mm(), within))
}

/// The latitudes of [`zone`] for a sphere of `radius` whose face's one loop runs straight from
/// each of `pts` to the next in the sphere's own chart, and from the last to the first.
fn full_turn(pts: &[Point2], radius: f64, within: f64) -> Option<[f64; 2]> {
    let span = |at: fn(&Point2) -> f64| {
        pts.iter()
            .map(at)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    };
    let ((west, east), (south, north)) = (span(|p| p.x), span(|p| p.y));
    let (turn, pole, off) = (TAU * radius, FRAC_PI_2 * radius, 0.5 * within);
    // The sides: a whole turn apart about the loop's middle, and at a pole where one is near.
    let middle = 0.5 * (west + east);
    let (west, east) = (middle - 0.5 * turn, middle + 0.5 * turn);
    let south = if south < off - pole { -pole } else { south };
    let north = if north > pole - off { pole } else { north };
    if north - south <= within {
        return None;
    }
    let along = |p: f64, q: f64, side: f64| (p - side).abs() < off && (q - side).abs() < off;
    let mut twice = 0.0;
    for (p, q) in pts.iter().zip(pts.iter().cycle().skip(1)) {
        if !(along(p.x, q.x, west)
            || along(p.x, q.x, east)
            || along(p.y, q.y, south)
            || along(p.y, q.y, north))
        {
            return None;
        }
        twice += p.x * q.y - q.x * p.y;
    }
    // A closed walk along the sides goes round them a whole number of times, and one that goes
    // round no time (up a side and down again) has no area.
    let latitude = |y: f64| {
        if y.abs() >= pole {
            FRAC_PI_2.copysign(y)
        } else {
            y / radius
        }
    };
    (twice.abs() > turn * (north - south)).then(|| [latitude(south), latitude(north)])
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
    let mut pay = |units| {
        stop.check()?;
        Ok(budget.charge(units)?)
    };
    let mut drawn = |face| match chart {
        Chart::Plane { frame } => settle(plane_loops(face, frame, within, &mut pay)),
        _ => settle(round_loops(chart, face, within, &mut pay)),
    };
    let (la, lb) = match (drawn(fa)?, drawn(fb)?) {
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
    let Some(ra) = region(la, (0.0, 0.0), res, &mut pay)? else {
        return Ok(Err(FlushDoubt::Loops));
    };
    let mut rb = Vec::with_capacity(shifts.len());
    for by in shifts {
        let Some(r) = region(lb.clone(), by, res, &mut pay)? else {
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
///
/// Paid before each step: a unit a segment for the loops one by one, and one for each 64 pairs of
/// a hole and a segment, for the winding of the outer loop round each hole. One step, a
/// [`Region`]'s checks, cannot be stopped.
fn region(
    loops: Vec<Vec<Segment>>,
    by: (f64, f64),
    res: Resolution,
    pay: &mut Pay<'_>,
) -> Result<Option<Region>, BodyqError> {
    let mut moved = Vec::with_capacity(loops.len());
    let mut largest: Option<(usize, f64)> = None;
    let mut segments = 0_u64;
    for (i, l) in loops.into_iter().enumerate() {
        pay(l.len() as u64)?;
        segments = segments.saturating_add(l.len() as u64);
        let l: Vec<Segment> = if by == (0.0, 0.0) {
            l
        } else {
            l.iter()
                .map(|s| s.translated(Vec2::new(by.0, by.1)))
                .collect()
        };
        let size = Region::new(l.clone(), Vec::new(), res).map_or(0.0, |r| r.area().abs());
        // (the last of equals, as `max_by` takes)
        if largest.is_none_or(|(_, most)| size.total_cmp(&most).is_ge()) {
            largest = Some((i, size));
        }
        moved.push(l);
    }
    let Some((at, _)) = largest else {
        return Ok(None);
    };
    let outer = moved.swap_remove(at);
    pay(segments.saturating_mul(moved.len() as u64) / 64)?;
    Ok(Region::new(outer, moved, res).ok())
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
    pay: &mut Pay<'_>,
) -> Result<Vec<Vec<Segment>>, Halt> {
    let mut loops = Vec::new();
    for lp in face.loops() {
        pay(1)?;
        let mut segs = Vec::with_capacity(lp.len());
        for u in lp.uses() {
            pay(1)?;
            let (s, h) = local(frame, u.start().point());
            let (e, he) = local(frame, u.end().point());
            if h.abs() > within || he.abs() > within {
                return Err(FlushDoubt::Loops.into());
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
                        return Err(FlushDoubt::Edge.into());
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
                _ => return Err(FlushDoubt::Edge.into()),
            }
        }
        if !segs.is_empty() {
            loops.push(segs);
        }
    }
    if loops.is_empty() {
        return Err(FlushDoubt::Loops.into());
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

/// The uv ends of a use along its loop, whose pcurve must be a line or a point.
fn straight_ends(geom: &UseGeom, sense: Sense) -> Result<[Point2; 2], FlushDoubt> {
    Ok(match geom {
        UseGeom::Pcurve { curve, interval } => {
            if !matches!(curve, Curve2::Line(_) | Curve2::AngleLine(_)) {
                return Err(FlushDoubt::Edge);
            }
            let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
            if sense == Sense::Reversed {
                [q, p]
            } else {
                [p, q]
            }
        }
        UseGeom::Point(p) => [*p, *p],
    })
}

/// A round face's loops in `chart`: each use's pcurve must be a uv line along one
/// direction, which the chart takes to a horizontal or vertical line.
fn round_loops(
    chart: &Chart,
    face: Face<'_>,
    within: f64,
    pay: &mut Pay<'_>,
) -> Result<Vec<Vec<Segment>>, Halt> {
    let surface = face.surface();
    let map = step_map(chart, surface).ok_or(FlushDoubt::Surface)?;
    let to_chart = |uv: Point2| step_of(surface, uv).map(&map).ok_or(FlushDoubt::Surface);
    let mut loops = Vec::new();
    for lp in face.loops() {
        pay(1)?;
        let mut pts: Vec<Point2> = Vec::new();
        for u in lp.uses() {
            pay(1)?;
            for e in straight_ends(u.geom(), u.sense())? {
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
            return Err(FlushDoubt::Loops.into());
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
        return Err(FlushDoubt::Loops.into());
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

/// `1 - sin h / h`, with nothing cancelled for a small `h`.
fn short_of_one(h: f64) -> f64 {
    let s = h * h;
    if s < 0.01 {
        s / 6.0 * (1.0 - s / 20.0 * (1.0 - s / 42.0 * (1.0 - s / 72.0)))
    } else {
        1.0 - fmath::sin(h) / h
    }
}

/// The integral of the area element in `y` from `from` to `y`, averaged over `y` from `p` to `q`
/// (one line of the overlap): the area under the line down to `from`, for each unit of `x`.
///
/// Every term is a product of differences, so that a face low between two latitudes or beside a
/// pole keeps its digits: there the integral from the equator is nearly the same number along
/// every edge, and the area was lost between the edges.
fn mean_rise(chart: &Chart, from: f64, p: f64, q: f64) -> f64 {
    let (middle, half) = (0.5 * (p + q), 0.5 * (q - p));
    match *chart {
        // The element 1.
        Chart::Plane { .. } | Chart::Cylinder { .. } => middle - from,
        // The element `cos(lat)`, its integral `r (sin lat - sin lat0)`, by the angles from the
        // nearer pole.
        Chart::Sphere { radius, .. } => {
            let north = from >= 0.0;
            let off = |y: f64| {
                let to = if north { y } else { -y };
                (FRAC_PI_2 * radius - to) / radius
            };
            let (a, b) = (off(from), off(middle));
            let up = if north { a - b } else { b - a };
            radius
                * (2.0 * fmath::sin(0.5 * (a + b)) * fmath::sin(0.5 * up)
                    - fmath::sin(middle / radius) * short_of_one(half / radius))
        }
        // The element `l sin(a) / s`; `y^2` averages to `middle^2 + half^2 / 3`.
        Chart::Cone {
            half_angle, scale, ..
        } => {
            fmath::sin(half_angle) / (2.0 * scale)
                * ((middle - from) * (middle + from) + half * half / 3.0)
        }
        // The element `1 + (r / R) cos(theta)`. With `phi` from the inner equator, where a tube
        // nearly as wide as its ring has next to no area, it is `(1 - r / R) + (r / R) (1 - cos phi)`.
        Chart::Torus { major, minor, .. } => {
            let phi = |y: f64| (y - PI * minor) / minor;
            let (a, b) = (phi(from), phi(middle));
            // `(b - sin b) - (a - sin a)`
            let d = (middle - from) / (2.0 * minor);
            let s = fmath::sin(0.25 * (a + b));
            let bent = 2.0 * (d * short_of_one(d) + 2.0 * fmath::sin(d) * s * s)
                + fmath::sin(b) * short_of_one(half / minor);
            (major - minor) / major * (middle - from) + minor / major * minor * bent
        }
    }
}

/// The area on the surface of a region in `chart`: by Green, the integral of `-P dx` round its
/// loops, `dP/dy` the area element per unit of chart area and `P` nothing at the height of the
/// region's first corner (the overlap's segments are lines, but for a plane's).
fn area(chart: &Chart, r: &Region) -> f64 {
    if matches!(chart, Chart::Plane { .. } | Chart::Cylinder { .. }) {
        return r.area();
    }
    let segments = || {
        core::iter::once(r.outer())
            .chain(r.holes())
            .flat_map(Loop::segments)
    };
    let from = segments().next().map_or(0.0, |s| s.start().y);
    segments()
        .map(|s| {
            let (p, q) = (s.start(), s.end());
            -mean_rise(chart, from, p.y, q.y) * (q.x - p.x)
        })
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod full_turn_tests {
    use super::*;

    const R: f64 = 5.0;
    const WITHIN: f64 = 1e-5;

    fn read(pts: &[(f64, f64)]) -> Option<[f64; 2]> {
        let there: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        let back: Vec<Point2> = there.iter().rev().copied().collect();
        let got = full_turn(&there, R, WITHIN);
        assert_eq!(got, full_turn(&back, R, WITHIN), "the other way round");
        got
    }

    #[test]
    fn a_whole_sphere_is_read_with_its_seam_anywhere_and_its_sides_divided() {
        let (w, h) = (TAU * R, FRAC_PI_2 * R);
        for x in [0.0, -PI * R, 1.7, 40.0] {
            let plain = [(x, -h), (x + w, -h), (x + w, h), (x, h)];
            assert_eq!(read(&plain), Some([-FRAC_PI_2, FRAC_PI_2]), "{x}");
            let divided = [
                (x, -h),
                (x + 9.0, -h),
                (x + w, -h),
                (x + w, -1.0),
                (x + w, 2.0),
                (x + w, h),
                (x, h),
                (x, 2.0),
                (x, -1.0),
            ];
            assert_eq!(read(&divided), Some([-FRAC_PI_2, FRAC_PI_2]), "{x}");
        }
        assert_eq!(
            read(&[(0.0, -1.0), (w, -1.0), (w, 2.0), (0.0, 2.0)]),
            Some([-0.2, 0.4])
        );
    }

    #[test]
    fn a_step_inward_or_a_missing_strip_is_no_whole_sphere() {
        let (w, h) = (TAU * R, FRAC_PI_2 * R);
        // An opening 0.02 by 0.01 across the seam: 1e-4 of the sphere's 493 are gone.
        let (d, e) = (0.01, 0.005);
        let open = |d: f64, e: f64| {
            read(&[
                (0.0, -h),
                (w, -h),
                (w, -e),
                (w - d, -e),
                (w - d, e),
                (w, e),
                (w, h),
                (0.0, h),
                (0.0, e),
                (d, e),
                (d, -e),
                (0.0, -e),
            ])
        };
        assert_eq!(open(d, e), None);
        // One wider than the coincidence by a hair, each half of it narrower.
        assert_eq!(open(5.1e-6, 3.0), None);
        // A cap of 1.4 times the coincidence is a face to one side of a latitude, not the whole.
        let top = h - 1.4e-5;
        let got = read(&[(0.0, -h), (w, -h), (w, top), (0.0, top)]).unwrap();
        assert!(got[0] <= -FRAC_PI_2 && got[1] < FRAC_PI_2, "{got:?}");
        // Less than a turn, more than one, and a seam gone up and down again.
        for x in [w - 1.4e-5, w + 1.4e-5] {
            assert_eq!(read(&[(0.0, -h), (x, -h), (x, h), (0.0, h)]), None);
        }
        assert_eq!(read(&[(0.0, -h), (w, -h), (w, h), (w, -h)]), None);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod area_tests {
    use super::*;

    fn rectangle(wide: f64, low: f64, high: f64) -> Region {
        let c =
            [(0.0, low), (wide, low), (wide, high), (0.0, high)].map(|(x, y)| Point2::new(x, y));
        let ring = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        Region::new(ring, Vec::new(), Resolution::DEFAULT).unwrap()
    }

    /// The area of a low face is its own, not what rounding leaves of the areas down to an equator
    /// far away: caps at both poles, bands anywhere, a ring's inner side, a band far down a cone.
    #[test]
    fn a_low_face_keeps_its_area() {
        let near = |got: f64, want: f64, what: &str| {
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what}: {got} is not {want}"
            );
        };
        let frame = Frame::WORLD;
        for radius in [5.0, 4096.0, 1_048_576.0] {
            let (wide, pole) = (TAU * radius, FRAC_PI_2 * radius);
            let sphere = Chart::Sphere { frame, radius };
            for h in [0.01, 0.02, 1.0] {
                let half = fmath::sin(0.5 * h / radius);
                let want = 2.0 * TAU * radius * radius * half * half;
                let what = format!("{h} on {radius}");
                near(
                    area(&sphere, &rectangle(wide, -pole, h - pole)),
                    want,
                    &what,
                );
                near(area(&sphere, &rectangle(wide, pole - h, pole)), want, &what);
                let y = 0.7 * radius;
                let want = 2.0 * wide * radius * half * fmath::cos(0.7 + 0.5 * h / radius);
                near(area(&sphere, &rectangle(wide, y, y + h)), want, &what);
                near(area(&sphere, &rectangle(wide, -y - h, -y)), want, &what);
            }
        }
        // At the inner equator of a tube 1e-3 narrower than its ring: element `(R - r) / R` there.
        let (major, minor) = (1000.0, 999.999);
        let torus = Chart::Torus {
            frame,
            major,
            minor,
        };
        let (h, y) = (0.02, PI * minor);
        let half = h / 2.0;
        let want =
            10.0 * (h * (major - minor) / major + half * half * half / (3.0 * major * minor));
        near(
            area(&torus, &rectangle(10.0, y - half, y + half)),
            want,
            "torus",
        );
        let (half_angle, scale) = (0.3, 7.0);
        let cone = Chart::Cone {
            frame,
            half_angle,
            scale,
        };
        let want = 10.0 * fmath::sin(half_angle) / scale * 0.015_625 * (1e6 + 0.007_812_5);
        near(
            area(&cone, &rectangle(10.0, 1e6, 1e6 + 0.015_625)),
            want,
            "cone",
        );
    }

    /// A line of latitude a few last places off level bounds the area the level one does. The
    /// difference of two cosines that near gave the sphere's 0 or twice as much.
    #[test]
    fn a_hair_off_level_changes_no_area() {
        let (r, major, res) = (5.0, 9.0, Resolution::DEFAULT);
        let (wide, low, high) = (20.0, -0.3, 0.43);
        let sphere = Chart::Sphere {
            frame: Frame::WORLD,
            radius: r,
        };
        let torus = Chart::Torus {
            frame: Frame::WORLD,
            major,
            minor: r,
        };
        let rise = fmath::sin(high / r) - fmath::sin(low / r);
        let wants = [r * wide * rise, wide * (high - low + r * r / major * rise)];
        for lift in [0.0, 1e-15, 1.5e-15, 2e-15, 5e-15, 1e-13, 1e-9] {
            let c = [
                Point2::new(0.0, low),
                Point2::new(wide, low),
                Point2::new(wide, high + lift),
                Point2::new(0.0, high),
            ];
            let ring = (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect();
            let region = Region::new(ring, Vec::new(), res).unwrap();
            for (chart, want) in [sphere, torus].iter().zip(wants) {
                let got = area(chart, &region);
                assert!((got - want).abs() < 1e-7, "{lift:e}: {got} is not {want}");
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod pay_tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{bowl, sphere};

    /// Runs `work`, and again with a stop set during its walk at each place it pays: it must end
    /// there every time. What it took in all.
    fn stopped_anywhere<T>(work: impl Fn(&mut Pay<'_>) -> Result<T, BodyqError>) -> (T, u64) {
        let (mut calls, mut units) = (0_u64, 0_u64);
        let done = work(&mut |n| {
            (calls, units) = (calls + 1, units + n);
            Ok(())
        });
        for last in 0..calls {
            let (stop, mut at) = (Stop::new(), 0);
            let got = work(&mut |_| {
                if at == last {
                    stop.set();
                }
                at += 1;
                Ok(stop.check()?)
            });
            assert!(
                matches!(got, Err(BodyqError::Cancelled)),
                "{last} of {calls}"
            );
            assert_eq!(at, last + 1, "went on after the stop");
        }
        (done.unwrap(), units)
    }

    #[test]
    fn a_held_face_is_paid_for_stoppable_and_bounded() {
        let (doc, mm) = (Document::default(), Length::from_mm);
        let tilted = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let seat = bowl(&Frame::WORLD, mm(5.0), mm(8.0), &doc).unwrap();
        let ball = sphere(&tilted, mm(5.0), &doc).unwrap().body;
        let face = seat.body.face(seat.faces.seat).unwrap();
        let whole = ball.faces().next().unwrap();
        let ask = |most: usize| stopped_anywhere(|pay| held(face, whole, 1e-5, most, pay));
        let (got, units) = ask(4);
        assert!(matches!(got, Some(Same::Held(..))));
        assert_eq!(units, 4 + 1 + 4, "the uses of both and the loop");
        assert!(ask(3).0.is_none(), "one edge more than it takes");
        // The other way round neither walk finds anything, and both are paid for.
        let (got, units) = stopped_anywhere(|pay| held(whole, face, 1e-5, MOST_HELD, pay));
        assert!(got.is_none());
        assert_eq!(units, 4 + 1 + 4);
    }

    /// A square with `n` steps in its outer loop and as many square holes less a few.
    fn holed(n: usize) -> Vec<Vec<Segment>> {
        let ring = |pts: Vec<Point2>| -> Vec<Segment> {
            (0..pts.len())
                .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
                .collect()
        };
        let side = n as f64;
        let mut outer: Vec<_> = (0..n).map(|i| Point2::new(i as f64, 0.0)).collect();
        outer.extend([Point2::new(side, side), Point2::new(0.0, side)]);
        let mut loops = vec![ring(outer)];
        loops.extend((1..n - 1).map(|i| {
            let at = |x: f64, y: f64| Point2::new(i as f64 + x, i as f64 + y);
            ring(vec![at(0.2, 0.2), at(0.2, 0.7), at(0.7, 0.7), at(0.7, 0.2)])
        }));
        loops
    }

    #[test]
    fn a_region_is_paid_for_by_its_holes_times_its_edges() {
        let took = |n: usize| {
            let loops = holed(n);
            let edges: usize = loops.iter().map(Vec::len).sum();
            let (got, units) =
                stopped_anywhere(|pay| region(loops.clone(), (0.0, 0.0), Resolution::DEFAULT, pay));
            assert_eq!(got.unwrap().holes().len(), n - 2);
            assert_eq!(units, (edges + edges * (n - 2) / 64) as u64);
            units - edges as u64
        };
        assert!(took(80) > 3 * took(40), "twice the holes and the edges");
        // Paid before it is done: a grant one short of the whole ends at the last step.
        let (loops, mut left) = (holed(40), 194 + 194 * 38 / 64 - 1);
        let got = region(loops, (0.0, 0.0), Resolution::DEFAULT, &mut |n| {
            let mut budget = Budget::new(left);
            budget.charge(n)?;
            left -= n;
            Ok(())
        });
        assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{got:?}");
    }
}
