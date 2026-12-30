// Written for solidcorex. Apache-2.0.
//! The whole-body turn of a body with curved faces that is not a body of revolution about
//! one line: the body cut on its characteristics, united with the solid each front face
//! sweeps (the pin's `swept_volume` prism route, `solidcore-ops` `swept_volume` with the
//! kernel's `turn_characteristic`, `revolution_turned` and `prism_embeds`).
//!
//! Under a turn about the unit axis `k` through `o`, a point `x` moves with the velocity
//! `v(x) = k x (x - o)`, the same at every instant in the moving body. A point of the
//! boundary with outward normal `n` leaves the body where `n . v > 0` (a **front** point);
//! front and back meet on the characteristic, where `n . v = 0`. Each face is cut there
//! ([`characteristic`], the pin's `turn_characteristic`):
//!
//! - a plane of normal `n`: `n . v = (n x k) . (x - o)`, zero on the plane through the axis
//!   square to `n x k` (none when the plane is square to the axis: it moves along itself);
//! - a sphere about `c`: `n . v` is zero on the plane through `c` square to `k x (c - o)`
//!   (none when `c` is on the axis);
//! - a cylinder, cone or torus about an axis `e` through `q`: with `x = q + h e + rho(h)
//!   rho_hat`, `n` is along `rho_hat - rho'(h) e`, and where the axes meet at `q + h0 e`,
//!   `n . v` is along `(h - h0 + rho rho') (k . (e x rho_hat))`: the meridians in the plane
//!   of both axes, and the parallels where the normal line passes through the meeting
//!   point (`h - h0 + rho rho' = 0`: `h0` for a cylinder, one level for a cone, two for a
//!   torus). With the axes parallel only the meridians in their plane, and for a torus also
//!   the cylinder of its major radius, which parts the tube's inner and outer halves (not
//!   the characteristic, but each half is met at most twice by a circle about the axis).
//!   Coaxial, the surface moves along itself. Axes that neither meet nor parallel are
//!   refused ([`SweepSolidUnsupported::SkewAxes`], the pin's `SkewAxes`): the characteristic
//!   is no line or circle.
//!
//! A point of the swept solid outside the body was last in the body where its orbit left
//! it, across a front piece, so the swept solid is the cut body united with the solid each
//! front face sweeps (`sweep_selected::turned_piece`: the face, its turned copy and the
//! surfaces of revolution its edges sweep). That solid is one to one where each circle about
//! the axis meets the face at most twice, once leaving and once entering (the pin's
//! `prism_embeds`): a plane, sphere, cylinder or cone face cut on its characteristic, and a
//! torus face about a parallel axis. A torus face about an axis that meets the turn's is
//! refused ([`SweepSolidUnsupported::TurnCrosses`]).
//!
//! **Decided up front.** Every face's surface is a plane, sphere, cylinder, cone or torus
//! ([`takes`]); the body is not one of revolution about one line (those take the revolved
//! route, `sweep_revolved`, which builds them as one revolve and a band), or is one about a
//! parallel line whose section that route declines from its shape alone (an overhang, a hole
//! the turn does not cover, an end reaching round to the start) and has no torus face
//! ([`takes_revolution`]: the pin builds these face by face, as it does every turn); no
//! vertex of a front face lies on the axis (the pin's `Refusal::OnAxis`); the turn falls short of a
//! whole one by more than the resolution at the body's reach (the pin's `WholeTurn`).
//!
//! The pin certifies an envelope shell first for a convex body of revolution about a
//! parallel axis (`turn_meets_once`); the revolved route builds such a body before it reaches
//! here, unless its ends reach round to its start, where `turn_meets_once` is false and the pin
//! takes this route too, so that branch is not needed on this route.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, Face, FaceId};
use scx_num::budget::Budget;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use crate::sweep_envelope::{cut_at, front_out, leads_by};
use crate::sweep_selected::{settled, turned_piece};
use crate::sweep_solid::{
    Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, joined,
};

/// The pin's `SMALL`: a length this much smaller than the scale (a cross product of unit
/// vectors, a distance against `max(|o - c|, 1)`) is taken as none.
const SMALL: f64 = 1e-12;

/// The pin's slack on the meeting of two axes (`revolution_turned`: the distance between
/// them past `SMALL` times the scale times `1e3` is skew).
const MEET: f64 = 1e3;

/// Whether this route takes `body` turned about the unit `k`: every face on a plane, sphere,
/// cylinder, cone or torus, some face curved, and the body not one of revolution about a
/// line (`of_revolution`, decided by the caller from the revolved route's own test).
pub(crate) fn takes(body: &Brep, of_revolution: bool) -> bool {
    !of_revolution
        && body.faces().all(|f| f.surface().is_analytic())
        && body
            .faces()
            .any(|f| !matches!(f.surface(), Surface::Plane(_)))
}

/// Whether this route takes a body of revolution about a line parallel to the turn's axis
/// whose section the revolved route declines (`sweep_revolved::Revolved::Declined`: an
/// overhang, a hole wider than the turn carries it, an end reaching round to the start), as
/// the pin's prism route builds them: every face on a plane, sphere, cylinder or cone, some
/// face curved. A torus face keeps the revolved route's refusal: the pin's cut does not
/// separate a torus about a parallel axis there (`NotOneFoot`), and here the union of its
/// tube pieces is not resolved.
pub(crate) fn takes_revolution(body: &Brep) -> bool {
    body.faces().all(|f| {
        matches!(
            f.surface(),
            Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_)
        )
    }) && body
        .faces()
        .any(|f| !matches!(f.surface(), Surface::Plane(_)))
}

/// The solid `body` ([`takes`], [`takes_revolution`]) fills as it turns by `angle` radians (positive) about the
/// line through `origin` along the unit `k` (the module docs). `misfit` is the face that
/// sent the body here, named by the whole-turn refusal.
///
/// # Errors
///
/// - [`SweepSolidRefusal::Turn`] for a turn that moves no point by more than the
///   resolution, [`SweepSolidUnsupported::Turned`] for a whole turn (the pin's
///   `WholeTurn`), [`SweepSolidRefusal::OnAxis`] for a vertex of a front face on the axis.
/// - [`SweepSolidUnsupported::SkewAxes`] for a curved face about an axis skew to the turn's,
///   [`SweepSolidUnsupported::TurnCrosses`] for a front torus face about an axis that meets
///   the turn's.
/// - The cut's, the pieces' and the union's errors.
pub(crate) fn turn(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    settled(cx, |budget, cx| {
        turned(body, origin, k, angle, misfit, cx, budget)
    })
    .map(|(swept, _)| swept)
}

/// [`turn`], its walls' proofs on `budget`.
fn turned(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Swept, SweepSolidError> {
    let zone = cx.doc.resolution().zone().mm();
    let off_axis = |p: Point3| (p - origin).cross(k).length();
    // The body's reach from the axis: its vertices', and a face may bulge past them by its
    // largest radius (the pin's `bulge`).
    let mut reach: f64 = 0.0;
    let mut bulge: f64 = 0.0;
    for v in body.vertices() {
        reach = reach.max(off_axis(v.point()));
    }
    for f in body.faces() {
        bulge = bulge.max(match f.surface() {
            Surface::Cylinder(c) => c.radius().mm(),
            Surface::Sphere(s) => s.radius().mm(),
            Surface::Cone(c) => c.radius().mm().abs(),
            Surface::Torus(t) => t.major().mm() + t.minor().mm(),
            _ => 0.0,
        });
    }
    let reach = reach + bulge;
    if angle * reach <= zone {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::Turn {
            origin: [origin.x, origin.y, origin.z],
            axis: [k.x, k.y, k.z],
            angle,
        }));
    }
    if (TAU - angle) * reach <= zone {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Turned { face: misfit },
        ));
    }
    let cut = cut_at(body, |f| characteristic(f, origin, k), cx)?;
    let mut front = BTreeSet::new();
    for face in cut.faces() {
        let along = moves_along(face, origin, k);
        if leads_by(face, |x| k.cross(x - origin), along)? {
            front.insert(face.id());
        }
    }
    if front.is_empty() {
        return Err(SweepSolidError::Defect {
            why: "a turned body has no front face",
        });
    }
    // Decided before any piece is built: each front face's solid is one to one, and no
    // vertex of it stays on the axis.
    for face in cut.faces().filter(|f| front.contains(&f.id())) {
        if !embeds(face.surface(), k) {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::TurnCrosses { face: face.id() },
            ));
        }
        for u in face.uses() {
            for v in [u.edge().start(), u.edge().end()] {
                if off_axis(v.point()) <= zone {
                    return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                        vertex: v.id(),
                    }));
                }
            }
        }
    }
    let mut pieces = Vec::with_capacity(front.len());
    for face in cut.faces().filter(|f| front.contains(&f.id())) {
        // A front face moves to its outside: to the front of its surface's normal where that
        // side is outside, else away from it (a reversed surface, or a hole's wall).
        let s = if front_out(face) { 1.0 } else { -1.0 };
        pieces.push(turned_piece(face, origin, k, angle, s, cx, budget)?);
    }
    let refs: Vec<&Brep> = pieces.iter().collect();
    let done = boolean_all(&cut, &refs, BooleanOp::Union, cx)?;
    Ok(Swept {
        body: joined(done.body, cx)?,
        route: Route::TurnFaces,
        pieces: pieces.len(),
        warnings: done.report.warnings,
    })
}

/// The plane through `at` square to the unit `normal`.
pub(crate) fn plane(at: Point3, normal: Vec3) -> Result<Surface, SweepSolidError> {
    let seed = if normal.x.abs() < 0.6 {
        Vec3::X
    } else {
        Vec3::Y
    };
    Frame::new(at, normal, normal.cross(seed))
        .map(|f| Surface::Plane(Plane::new(f)))
        .ok_or(SweepSolidError::Defect {
            why: "a characteristic plane has no frame",
        })
}

/// The unit vector along `v`, or a defect.
pub(crate) fn unit(v: Vec3) -> Result<Vec3, SweepSolidError> {
    v.normalized()
        .map(scx_num::math::UnitVec3::as_vec)
        .ok_or(SweepSolidError::Defect {
            why: "a characteristic normal has no length",
        })
}

/// The pin's `turn_characteristic` of `face`'s surface under a turn about the unit `k`
/// through `c` (the module docs): the unbounded surfaces that cut it where `n . v` changes
/// sign; none where it keeps one sign or the surface moves along itself.
///
/// # Errors
///
/// [`SweepSolidUnsupported::SkewAxes`] for a cylinder, cone or torus about an axis skew to
/// the turn's; [`SweepSolidUnsupported::Surface`] for any other surface kind.
fn characteristic(face: Face<'_>, c: Point3, k: Vec3) -> Result<Vec<Surface>, SweepSolidError> {
    let (frame, profile) = match face.surface() {
        Surface::Plane(p) => {
            // the pin's `plane_turned`: the plane through the axis square to `n x k`
            let m = p.frame().z().as_vec().cross(k);
            if m.length() <= SMALL {
                return Ok(Vec::new());
            }
            return Ok(vec![plane(c, unit(m)?)?]);
        }
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            let m = k.cross(o - c);
            if m.length() <= SMALL * s.radius().mm().max(1.0) {
                return Ok(Vec::new());
            }
            return Ok(vec![plane(o, unit(m)?)?]);
        }
        Surface::Cylinder(s) => (*s.frame(), Profile::Cylinder),
        Surface::Cone(s) => (
            *s.frame(),
            Profile::Cone {
                r0: s.radius().mm(),
                t: crate::sweep_envelope::slope_up(s),
            },
        ),
        Surface::Torus(s) => (
            *s.frame(),
            Profile::Torus {
                major: s.major().mm(),
                minor: s.minor().mm(),
            },
        ),
        _ => {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Surface { face: face.id() },
            ));
        }
    };
    revolution_turned(&frame, profile, c, k).ok_or_else(|| {
        SweepSolidError::Unsupported(SweepSolidUnsupported::SkewAxes { face: face.id() })
    })?
}

/// A surface of revolution's meridian, as its characteristic needs it.
#[derive(Clone, Copy)]
enum Profile {
    Cylinder,
    /// `r(h) = r0 + h t`.
    Cone {
        r0: f64,
        t: f64,
    },
    Torus {
        major: f64,
        minor: f64,
    },
}

/// The pin's `revolution_turned`: the characteristic of a surface of revolution about
/// `frame`'s z axis turned about the line through `c` along the unit `a` (the module docs);
/// `None` where the axes are skew.
fn revolution_turned(
    frame: &Frame,
    profile: Profile,
    c: Point3,
    a: Vec3,
) -> Option<Result<Vec<Surface>, SweepSolidError>> {
    let o = frame.origin();
    let e = frame.z().as_vec();
    let ae = a.cross(e);
    let oc = o - c;
    let scale = oc.length().max(1.0);
    let tools = || -> Result<Option<Vec<Surface>>, SweepSolidError> {
        if ae.length() <= SMALL {
            let w = oc - e * oc.dot(e);
            if w.length() <= SMALL * scale {
                // coaxial: it moves along itself
                return Ok(Some(Vec::new()));
            }
            let mut tools = vec![plane(o, unit(e.cross(w))?)?];
            if let Profile::Torus { major, .. } = profile {
                // not the characteristic: the tube's inner and outer halves apart, so a
                // circle about the turn's axis meets each piece at most twice
                let cylinder = Cylinder::new(
                    *frame,
                    scx_num::units::Length::from_mm(major),
                    Sense::Forward,
                )
                .map_err(|e| SweepSolidError::from(crate::MakeError::from(e)))?;
                tools.push(Surface::Cylinder(cylinder));
            }
            return Ok(Some(tools));
        }
        // the axes meet iff (o - c) . (a x e) = 0
        let plane_normal = unit(ae)?;
        if oc.dot(plane_normal).abs() > SMALL * scale * MEET {
            return Ok(None);
        }
        // q = o + h0 e on both lines: h0 = -((o - c) x a) . (e x a) / |e x a|^2
        let h0 = -oc.cross(a).dot(e.cross(a)) / ae.dot(ae);
        let mut tools = vec![plane(o, plane_normal)?];
        let level = |h: f64| plane(o + e * h, e);
        match profile {
            Profile::Cylinder => tools.push(level(h0)?),
            Profile::Cone { r0, t } => {
                let h = (h0 - r0 * t) / (1.0 + t * t);
                if r0 + h * t > 0.0 {
                    tools.push(level(h)?);
                }
            }
            Profile::Torus { major, minor } => {
                // (rho - R)(h - h0) = rho h with rho = R + r cos w, h = r sin w: tan w = -h0 / R
                let w = scx_num::fmath::atan2(-h0, major);
                let h = minor * scx_num::fmath::sin(w);
                tools.push(level(h)?);
                if h != 0.0 {
                    tools.push(level(-h)?);
                }
            }
        }
        Ok(Some(tools))
    };
    tools().transpose()
}

/// Whether the turn about the unit `k` through `c` carries `face`'s surface along itself
/// everywhere (the pin's `Characteristic::Along`): a plane square to the axis, a sphere
/// about a point of it, a cylinder, cone or torus about it.
fn moves_along(face: Face<'_>, c: Point3, k: Vec3) -> bool {
    let coaxial = |f: &Frame| {
        let oc = f.origin() - c;
        let e = f.z().as_vec();
        k.cross(e).length() <= SMALL
            && (oc - e * oc.dot(e)).length() <= SMALL * oc.length().max(1.0)
    };
    match face.surface() {
        Surface::Plane(p) => p.frame().z().as_vec().cross(k).length() <= SMALL,
        Surface::Sphere(s) => {
            k.cross(s.frame().origin() - c).length() <= SMALL * s.radius().mm().max(1.0)
        }
        Surface::Cylinder(s) => coaxial(s.frame()),
        Surface::Cone(s) => coaxial(s.frame()),
        Surface::Torus(s) => coaxial(s.frame()),
        _ => false,
    }
}

/// The pin's `prism_embeds` under a turn: a face cut on its characteristic is met at most
/// twice by each circle about the axis on a plane, sphere, cylinder or cone, and on a torus
/// about an axis parallel to the turn's.
fn embeds(surface: &Surface, k: Vec3) -> bool {
    match surface {
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_) => true,
        Surface::Torus(t) => k.cross(t.frame().z().as_vec()).length() <= SMALL,
        _ => false,
    }
}
