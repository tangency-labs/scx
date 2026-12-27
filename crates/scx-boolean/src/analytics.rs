// Derived from solidcore `solidcore/crates/solidcore/src/boolean/merge/p2.rs` (the merge's
// face copy, `copy_face_surface` in later solidcore) and
// `solidcore/crates/solidcore/src/nurbs/b_spline_surface/p2.rs`
// (`BSplineSurface::copy_and_add_analytics`) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from those files): Upstream: `source/SMLib/src/SmMerge.cpp`,
// `source/SMLib/inc/SmMerge.h`. Upstream: `source/SMLib/src/SmBSplineSurface.cpp`,
// `source/SMLib/inc/SmBSplineSurface.h`.
// Changes: the face's loops are written again on the analytic surface (scx's analytic kinds
// hold no net, so the net's uv is not theirs); a face whose loops cannot be written exactly or
// by a proved fit with no raise keeps its net, where the pin keeps the copy whose
// parameterisation is not the analytic's. Errors are typed.

//! The result's NURBS faces that are a plane, a cone (or cylinder) or a sphere, written as
//! that surface (row `PF4669`, the pin's `CopyAndAddAnalytics` at the merge's face copy).
//!
//! The pin copies every face its Boolean keeps through `copy_face_surface`, which reads a
//! B-spline face as the analytic surface it is (a plane, then a cone, sphere, surface of
//! revolution or extrusion) and takes it where that surface gives the net's points at the
//! net's parameters. So a loft's wall between two coaxial circles, a rational net of degree 1
//! across two rows, comes out of any Boolean as its cone, and a body cut once counts that
//! face as a cone.
//!
//! Here each NURBS face of the result whose net has a kind's structure (the pin's recognisers
//! read that structure first) is read by [`scx_surface::recognize_kinds`] over the net's whole
//! domain, within the result's zone (the pin's `same_parameterization` bound):
//! - a **plane**: a net of degree 1 both ways on two rows each, a rectangle (the pin's plane
//!   test: perpendicular derivatives at the corners, the net its affine parametrisation);
//! - a **cone or cylinder**: rational, of degree 1 on two rows one way and 2 the other (the
//!   pin's `Cone::is_nurb_surface_cone`);
//! - a **sphere**: rational, of degree 2 both ways (`Sphere::is_nurb_surface_sphere`).
//!
//! The face's loops are then written on the analytic surface ([`Draft::fitted_loops`]: exact
//! pcurves where they exist, else a fit); a face whose fit is not proved or raises an edge
//! keeps its net, decided before the face is changed. So does a face that reaches a pole of its net
//! beside which the net's side is not proved ([`Recognized::side_holds`], row `PF6664`), but for a caller that
//! takes a ball's net with its rounded poles made points and says so ([`with_analytics_repaired`], row `PF8809`). A surface of revolution or of extrusion
//! the pin also reads is not read here (scx writes those as procedural surfaces from their
//! definitions, and no net is read back as one): those faces keep their nets.

use scx_brep::op::{Proofs, carry_debts};
use std::collections::BTreeSet;

use scx_brep::{Brep, Document, Draft, EdgeId, EdgeShape, FaceId, FitCause, PcurveWriteError};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Cone, Cylinder, RecognizeKinds, Recognized, Surface, SurfaceError, recognize_kinds,
};

use crate::error::BooleanError;

mod circles;
mod poles;

pub use poles::{Repair, poles_stay, repaired};

/// Each NURBS face of `draft` that `takes_part` and is a plane, cone, cylinder or sphere, written as
/// that surface with its loops written again on it: a solid the Boolean left as it was keeps its nets
/// (row `PF9998`).
///
/// # Errors
///
/// The budget's exhaustion and a stop; nothing else (a face not read or not written keeps its
/// net).
pub(crate) fn add(
    draft: &mut Draft,
    doc: Document,
    proofs: Proofs,
    takes_part: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    write(draft, doc, proofs, takes_part, None, budget, stop)
}

/// [`add`]; with `repairs`, the body `draft` edits and what is told of it, a face that reaches a pole its
/// net is a point at by rounding alone is written too, on its sphere, where the net with those poles made
/// points is proved to take the sphere's side ([`repaired`]) and the poles stay ([`poles_stay`]), and is
/// told there.
///
/// perf: one more proof of a side, and only for a face [`add`] would have left on such a net.
fn write(
    draft: &mut Draft,
    doc: Document,
    proofs: Proofs,
    takes_part: impl Fn(FaceId) -> bool,
    mut repairs: Option<(&Brep, &mut Vec<(FaceId, Repair)>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(acc) = Accuracy::new(doc.resolution().zone()) else {
        return Ok(());
    };
    let faces: Vec<FaceId> = (draft.faces().map(scx_brep::Face::id))
        .filter(|&f| takes_part(f))
        .collect();
    for f in faces {
        stop.check()?;
        let Some(view) = draft.face(f) else {
            continue;
        };
        let Surface::Nurbs(net) = view.surface() else {
            continue;
        };
        let domain = net.domain();
        let Some(read) = read(view.surface(), acc, budget, stop)? else {
            continue;
        };
        // the sphere or cone takes the net's side over the face: one not proved there keeps the net
        let repair = if read.side_holds(domain, || view.uv_enclosure()) {
            None
        } else if let Some(given) = repairs.as_ref().and_then(|(body, _)| body.face(f))
            && let Some(repair) = made_points(given, &read, acc, budget, stop)?
        {
            Some(repair)
        } else {
            continue;
        };
        let found = read.surface;
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let (mut written, fitted) =
            match draft.fitted_loops(&found, &loops, &[], &doc, proofs, budget, stop) {
                Ok((w, fit)) if fit.iter().all(|u| u.proved && u.raise.is_none()) => (w, fit),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(x),
                    ..
                }) => return Err(BooleanError::of_budget(x)),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                }) => return Err(BooleanError::Cancelled),
                Ok(_) | Err(_) => continue,
            };
        crate::imprint::record_left_off(
            draft,
            written.iter().flat_map(|l| &l.uses),
            &fitted,
            &found,
            doc.resolution().zone().mm(),
            budget,
            stop,
        )?;
        draft.edit_face(f, |r| {
            let uses = r.loops.iter().flat_map(|l| &l.uses);
            let was: Vec<_> = uses
                .filter_map(|u| Some((u.edge, u.sense, u.bound.clone()?)))
                .collect();
            carry_debts(&was, &mut written);
            r.surface = found;
            r.loops = written;
        });
        if let (Some(repairs), Some(repair)) = (repairs.as_mut(), repair) {
            repairs.1.push((f, repair));
        }
    }
    Ok(())
}

/// The repair that puts `f` on the sphere `read` though a pole it reaches is one by rounding alone
/// ([`repaired`] over what the face covers of its net); `None` where there is none.
fn made_points(
    f: scx_brep::Face<'_>,
    read: &Recognized,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Repair>, BooleanError> {
    // cut to the net's ends; `repaired` asks that nothing of the face went with it
    let over = f.uv_cover();
    let Some(over) = over.filter(|_| poles_stay(f, &read.surface, 0.5 * acc.length().mm())) else {
        return Ok(None);
    };
    repaired(f, read, &over, acc, budget, stop).map_err(|e| match e {
        SurfaceError::Exhausted(x) => BooleanError::of_budget(x),
        _ => BooleanError::Cancelled,
    })
}

/// `body` with each NURBS face that is a plane, cone, cylinder or sphere written as that surface
/// ([`add`]), every id kept: a body read as the pin's operations read their input, whose faces
/// reach them through the same `CopyAndAddAnalytics` reading (the pin's thicken of a sheet
/// whose bend is a rational net of a circular arc offsets that bend as its cylinder, row
/// `PF5878`). `None` where no face is written again. The reading is bounded: a face is
/// written only where its net is the kind over its whole domain within the zone (`read`), so
/// a net a little off its kind keeps its net.
///
/// An edge of a face written again whose every use is now on an analytic face, on a NURBS
/// curve of degree 1 ([`Curve::as_line`]), is written as its line by the same parameter where
/// the two are proved the same curve to the rounding of the net's own points
/// ([`same_line`]): a plane face's edge then runs on past its ends where an offset of it is
/// extended to a corner (a convex crease thickened over its ridge). Any other edge keeps its
/// curve.
///
/// # Errors
///
/// [`BooleanRefusal::OtherDocument`](crate::BooleanRefusal::OtherDocument) for a body of another
/// resolution than `doc`'s (whether or not a face would be written); the budget's exhaustion
/// and a stop; a draft the reading leaves unfinished is a defect (each face's loops are
/// written again exactly or by a proved fit with no raise, so it has none).
pub fn with_analytics(
    body: &Brep,
    doc: &Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Brep>, BooleanError> {
    written(body, *doc, proofs, None, budget, stop)
}

/// A body with its nets read, and each face whose net's rounded poles were made points for it.
pub type ReadRepaired = (Brep, Vec<(FaceId, Repair)>);

/// [`with_analytics`], a ball's face that reaches a pole its net is a point at by rounding alone put on its
/// sphere too, where the net with those poles made points is proved to take the sphere's side
/// ([`repaired`], row `PF8809`), and told with what the repair moved: the caller says so of its result
/// ([`Repair::warning`]).
///
/// # Errors
///
/// As [`with_analytics`].
pub fn with_analytics_repaired(
    body: &Brep,
    doc: &Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ReadRepaired>, BooleanError> {
    let mut repairs = Vec::new();
    let made = written(body, *doc, proofs, Some(&mut repairs), budget, stop)?;
    Ok(made.map(|b| (b, repairs)))
}

/// [`with_analytics`], with `repairs` as [`write`] takes them.
fn written(
    body: &Brep,
    doc: Document,
    proofs: Proofs,
    repairs: Option<&mut Vec<(FaceId, Repair)>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Brep>, BooleanError> {
    if body.resolution() != doc.resolution() {
        return Err(BooleanError::Refused(
            crate::BooleanRefusal::OtherDocument {
                operand: scx_brep::Operand::from_raw(0),
            },
        ));
    }
    // Only a body with a NURBS face of a kind's structure is read again (`structure`): any
    // other is the body itself, at the cost of one pass over its faces.
    if !body
        .faces()
        .any(|f| matches!(f.surface(), Surface::Nurbs(n) if structure(n).is_some()))
    {
        return Ok(None);
    }
    let mut draft = body.edit();
    write(
        &mut draft,
        doc,
        proofs,
        |_| true,
        repairs.map(|r| (body, r)),
        budget,
        stop,
    )?;
    let written: BTreeSet<FaceId> = body
        .faces()
        .filter(|f| is_nurbs(f.surface()))
        .filter(|f| draft.face(f.id()).is_some_and(|g| !is_nurbs(g.surface())))
        .map(scx_brep::Face::id)
        .collect();
    if written.is_empty() {
        return Ok(None);
    }
    let lines: Vec<_> = body
        .edges()
        .filter(|e| e.fins().any(|u| written.contains(&u.face)))
        .filter(|e| {
            e.fins()
                .all(|u| draft.face(u.face).is_some_and(|g| !is_nurbs(g.surface())))
        })
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Nurbs(_),
                interval,
            } => same_line(curve, *interval).map(|l| (e.id(), l, *interval)),
            _ => None,
        })
        .collect();
    for (e, line, interval) in lines {
        draft
            .attach_curve(e, Curve::Line(line), interval)
            .map_err(|_| crate::trim::defect())?;
    }
    draft
        .finish_sides_carried(&doc, &[body])
        .map(|(b, _)| Some(b))
        .map_err(|_| crate::trim::defect())
}

/// The line of a degree-1 NURBS `curve` ([`Curve::as_line`]) where it is that curve over
/// `interval` to the rounding of the curve's own points: both are affine in the parameter, so
/// they part most at an end, and the line's points there (with the rounding of evaluating it
/// anywhere on the interval, bounded by `4 eps (|origin| + |direction| |t|)`) lie within
/// `64 eps` of the largest coordinate of the curve's points from the curve's own. `None`
/// otherwise: far from the origin (a knot of `1e12`) the line's origin, read back to the
/// parameter's zero, loses the ends' digits, and the edge keeps its curve.
fn same_line(curve: &Curve, interval: scx_num::extent1d::Extent1d) -> Option<scx_curve::Line> {
    let line = curve.as_line()?;
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let size = n
        .points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    let reach = interval.min().abs().max(interval.max().abs());
    let o = line.origin();
    let origin = o.x.abs().max(o.y.abs()).max(o.z.abs());
    let round = 4.0 * f64::EPSILON * (origin + line.direction().length() * reach);
    let drift = [interval.min(), interval.max()]
        .into_iter()
        .map(|t| (line.point(t) - curve.point(t)).length())
        .fold(0.0_f64, f64::max);
    (drift + round <= 64.0 * f64::EPSILON * size && drift.is_finite()).then_some(line)
}

const fn is_nurbs(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_))
}

/// The analytic surface a Boolean writes a face on `surface` as ([`add`]): for a NURBS surface whose
/// net has a plane's, cone's (or cylinder's) or sphere's structure and is that surface over its
/// whole domain within `res`'s zone, the surface (a cone or cylinder with its seam at the net's
/// first corner); `None` for any other. Whether a given face is so written rests on its trim
/// too, where the side is proved short of a pole ([`Recognized::side_holds`] over the net's domain). A
/// caller that compares a Boolean's result faces with a NURBS surface it handed in compares
/// them with both.
///
/// # Errors
///
/// The budget's exhaustion and a stop.
pub fn analytic_reading(
    surface: &Surface,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recognized>, BooleanError> {
    let Some(acc) = Accuracy::new(res.zone()) else {
        return Ok(None);
    };
    read(surface, acc, budget, stop)
}

/// [`analytic_reading`] within `acc`.
fn read(
    surface: &Surface,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recognized>, BooleanError> {
    let Surface::Nurbs(net) = surface else {
        return Ok(None);
    };
    let Some(kinds) = structure(net) else {
        return Ok(None);
    };
    if !circles_hold(net, kinds) {
        return Ok(None);
    }
    // the sign a strip beside a pole leaves missing is settled by the face, not here
    let settled = |r: &Recognized| r.owed.iter().all(|k| *k == Owed::RoundedPole);
    let mut found = match recognize_kinds(surface, &net.domain(), acc, kinds, budget, stop) {
        Ok(Some(r)) if settled(&r) && r.deviation <= acc.length() => r,
        Err(SurfaceError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
        Ok(_) | Err(_) => return Ok(None),
    };
    if !kind_kept(kinds, &found.surface) {
        return Ok(None);
    }
    found.surface = at_net_seam(found.surface, net);
    Ok(Some(found))
}

/// The kinds `net`'s structure may be, as the pin's recognisers read it before any geometry:
/// a bilinear patch on four points a plane, a rational net of degree 1 on two rows one way and
/// 2 the other a cone or cylinder, a rational net of degree 2 both ways a sphere. `None` for any
/// other net.
fn structure(net: &NurbsSurface<3>) -> Option<RecognizeKinds> {
    let (du, dv) = (net.degree(ParamAxis::U), net.degree(ParamAxis::V));
    let (nu, nv) = (net.points().nrows(), net.points().ncols());
    if !net.is_rational() && (du, dv, nu, nv) == (1, 1, 2, 2) {
        return square_corners(net).then_some(RecognizeKinds::Plane);
    }
    if !net.is_rational() {
        return None;
    }
    let ruled = (du == 1 && nu == 2 && dv == 2) || (dv == 1 && nv == 2 && du == 2);
    if ruled {
        return Some(RecognizeKinds::All);
    }
    (du == 2 && dv == 2).then_some(RecognizeKinds::UpToCylinder)
}

/// Whether `net`'s iso curves are the circles the pin's recogniser for `kinds` requires
/// within its scaled zero, before the analytic is bounded at the zone (row `PF5121`): a ruled
/// net's ([`circles::cone`], `Cone::is_nurb_surface_cone`) and a biquadratic net's
/// ([`circles::sphere`], `Sphere::is_nurb_surface_sphere`). A plane's net has none to test.
fn circles_hold(net: &NurbsSurface<3>, kinds: RecognizeKinds) -> bool {
    let Some(zero) = circles::scaled_zero(net) else {
        return false;
    };
    match kinds {
        RecognizeKinds::Plane => true,
        RecognizeKinds::All => {
            let linear = if net.degree(ParamAxis::U) == 1 && net.points().nrows() == 2 {
                ParamAxis::U
            } else {
                ParamAxis::V
            };
            circles::cone(net, linear, zero)
        }
        RecognizeKinds::UpToCylinder => circles::sphere(net, zero),
        _ => false,
    }
}

/// Whether a bilinear patch's first derivatives are square at its corners `(0, 0)` and
/// `(1, 1)`, within the pin's angle of `1e-4` degrees (`IsNurbSurfacePlane`): a rectangle, whose
/// plane's parameterisation is the patch's.
fn square_corners(net: &NurbsSurface<3>) -> bool {
    let at = |i: usize, j: usize| {
        net.points()
            .get(i, j)
            .map(|&[x, y, z]| Point3::new(x, y, z))
    };
    let (Some(p00), Some(p01), Some(p10), Some(p11)) = (at(0, 0), at(0, 1), at(1, 0), at(1, 1))
    else {
        return false;
    };
    // The cosine of an angle within 1e-4 degrees of square.
    let tol = scx_num::fmath::sin(1e-4_f64.to_radians());
    let square = |a: Vec3, b: Vec3| {
        let n = a.length() * b.length();
        n > 0.0 && a.dot(b).abs() <= tol * n
    };
    square(p10 - p00, p01 - p00) && square(p11 - p01, p11 - p10)
}

/// `found`, a cone or cylinder turned about its axis so its seam (its frame's x axis) runs
/// through the net's first corner: where the net's own seam is, as the pin's analytic keeps the
/// net's parameterisation. The point set is the same, so the bound is. Any other surface, or a
/// corner on the axis, as it is.
fn at_net_seam(found: Surface, net: &NurbsSurface<3>) -> Surface {
    let Some(&[x, y, z]) = net.points().get(0, 0) else {
        return found;
    };
    let corner = Point3::new(x, y, z);
    let turned = |f: &Frame| Frame::new(f.origin(), f.z().as_vec(), corner - f.origin());
    match &found {
        Surface::Cylinder(c) => turned(c.frame())
            .and_then(|f| Cylinder::new(f, c.radius(), c.sense()).ok())
            .map_or(found, Surface::Cylinder),
        Surface::Cone(c) => turned(c.frame())
            .and_then(|f| Cone::new(f, c.radius(), c.half_angle(), c.sense()).ok())
            .map_or(found, Surface::Cone),
        _ => found,
    }
}

/// Whether `found` is a kind the structure read stands for: a plane for the bilinear patch;
/// a cone or cylinder for the ruled net (the pin refuses the flat annulus a ruled net between
/// coplanar circles is, and a torus or sphere has no such net); a sphere for the net of degree
/// 2 both ways.
const fn kind_kept(kinds: RecognizeKinds, found: &Surface) -> bool {
    match kinds {
        RecognizeKinds::Plane => matches!(found, Surface::Plane(_)),
        RecognizeKinds::All => matches!(found, Surface::Cone(_) | Surface::Cylinder(_)),
        RecognizeKinds::UpToCylinder => matches!(found, Surface::Sphere(_)),
        _ => false,
    }
}
