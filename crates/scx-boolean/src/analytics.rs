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
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeShape, Face, FaceId, FitCause, FittedUse, PcurveWriteError,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::parameter_line::homogeneous_net;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{
    Cone, Cylinder, Plane, RecognizeKinds, Recognized, Surface, SurfaceError, Torus,
    recognize_kinds,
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

/// [`add`] for the face `f` alone, which the caller found: no other is looked at.
///
/// # Errors
///
/// As [`add`].
pub(crate) fn add_to(
    draft: &mut Draft,
    f: FaceId,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    write_each(draft, vec![f], (doc, proofs), None, budget, stop)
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
    repairs: Option<(&Brep, &mut Vec<(FaceId, Repair)>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let faces = (draft.faces().map(Face::id))
        .filter(|&f| takes_part(f))
        .collect();
    write_each(draft, faces, (doc, proofs), repairs, budget, stop)
}

/// [`write`] for each of `faces`.
fn write_each(
    draft: &mut Draft,
    faces: Vec<FaceId>,
    (doc, proofs): (Document, Proofs),
    mut repairs: Option<(&Brep, &mut Vec<(FaceId, Repair)>)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let Some(acc) = Accuracy::new(doc.resolution().zone()) else {
        return Ok(());
    };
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
        if put(
            draft,
            f,
            read.surface,
            Gaps::Told,
            (doc, proofs),
            budget,
            stop,
        )?
        .is_none()
        {
            continue;
        }
        if let (Some(repairs), Some(repair)) = (repairs.as_mut(), repair) {
            repairs.1.push((f, repair));
        }
    }
    Ok(())
}

/// What [`put`] does with an edge that stands farther off the surface than its record, or the zone, says.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Gaps {
    /// Its use, or the edge, says how far.
    Told,
    /// The face is left as it was, and no gap is recorded.
    Refused,
}

/// The face `f` of `draft` put on `found`, its loops written again there: exactly, or by a proved fit
/// that raises no edge. The farthest a fitted loop stands off its edge comes back, or `None`, and the face as
/// it was, where they are not, or where `gaps` allows none and one is farther off than its edge says.
///
/// # Errors
///
/// The budget's exhaustion and a stop.
fn put(
    draft: &mut Draft,
    f: FaceId,
    found: Surface,
    gaps: Gaps,
    (doc, proofs): (Document, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let Some(view) = draft.face(f) else {
        return Ok(None);
    };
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
            Ok(_) | Err(_) => return Ok(None),
        };
    let zone = doc.resolution().zone().mm();
    let within = |u: &FittedUse| {
        let edge = draft.edge(u.edge).map(scx_brep::Edge::geometry);
        let own = edge.and_then(|g| crate::geom::recorded(g.accuracy.as_deref()));
        u.bound <= own.map_or(zone, |a| a.length().mm().max(zone))
    };
    if gaps == Gaps::Refused && !fitted.iter().all(within) {
        return Ok(None);
    }
    crate::imprint::record_left_off(
        draft,
        written.iter().flat_map(|l| &l.uses),
        &fitted,
        &found,
        doc.resolution().zone().mm(),
        budget,
        stop,
    )?;
    let off = fitted.iter().map(|u| u.bound).fold(0.0, f64::max);
    draft.edit_face(f, |r| {
        let uses = r.loops.iter().flat_map(|l| &l.uses);
        let was: Vec<_> = uses
            .filter_map(|u| Some((u.edge, u.sense, u.bound.clone()?)))
            .collect();
        carry_debts(&was, &mut written);
        r.surface = found;
        r.loops = written;
    });
    Ok(Some(off))
}

/// The repair that puts `f` on the sphere `read` though a pole it reaches is one by rounding alone
/// ([`repaired`] over what the face covers of its net); `None` where there is none.
fn made_points(
    f: Face<'_>,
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

/// Refuses a `body` of another resolution than `doc`'s, whatever faces it has.
fn of_document(body: &Brep, doc: Document) -> Result<(), BooleanError> {
    if body.resolution() == doc.resolution() {
        return Ok(());
    }
    let operand = scx_brep::Operand::from_raw(0);
    let refusal = crate::BooleanRefusal::OtherDocument { operand };
    Err(BooleanError::Refused(refusal))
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
    of_document(body, doc)?;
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
    lined(draft, body, doc)
}

/// `draft`, some of whose faces were nets in `body` and are analytic now, finished with the straight
/// edges between analytic faces written as lines ([`with_analytics`]); `None` where no face was written
/// again.
fn lined(mut draft: Draft, body: &Brep, doc: Document) -> Result<Option<Brep>, BooleanError> {
    let written: BTreeSet<FaceId> = body
        .faces()
        .filter(|f| is_nurbs(f.surface()))
        .filter(|f| draft.face(f.id()).is_some_and(|g| !is_nurbs(g.surface())))
        .map(Face::id)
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

/// `body` with each of `faces`, on nets of any degree and any number of points, written as the plane its
/// net is proved to be over its whole domain within the approximation tolerance, every id kept; `None`
/// where none is. [`with_analytics`] leaves a flat net without a plane's structure as it is, and a body
/// a Boolean makes keeps it: this reading is for an operation that puts the nets back
/// ([`with_nets`]).
///
/// # Errors
///
/// As [`with_analytics`].
// perf: one certificate for each face, and its loops written again.
pub fn with_flat_nets(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    doc: &Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Brep>, BooleanError> {
    of_document(body, *doc)?;
    let Some(acc) = Accuracy::new(doc.resolution().approx()) else {
        return Ok(None);
    };
    let mut draft = body.edit();
    for &f in faces {
        stop.check()?;
        let Some(face) = body.face(f) else {
            continue;
        };
        let surface @ Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        let (domain, plane) = (net.domain(), RecognizeKinds::Plane);
        let read = match recognize_kinds(surface, &domain, acc, plane, budget, stop) {
            Ok(Some(r)) if r.owed.is_empty() && r.deviation <= acc.length() => r,
            Err(SurfaceError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
            Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
            Ok(_) | Err(_) => continue,
        };
        if read.side_holds(domain, || face.uv_enclosure()) {
            put(
                &mut draft,
                f,
                read.surface,
                Gaps::Told,
                (*doc, proofs),
                budget,
                stop,
            )?;
        }
    }
    lined(draft, body, *doc)
}

/// [`with_analytics`] first, by its own rules. Then each of `faces` still on a net, of any degree and any
/// number of points, is written as a cylinder or torus where the net is certified to lie within the
/// approximation tolerance of one over its whole domain, and on the side the face needs: for an operation that reads two rounds together, and makes on nets of them what it makes on
/// the surfaces themselves. A net without a kind's structure, or of a torus, is left by [`with_analytics`]
/// as it is.
///
/// # Errors
///
/// As [`with_analytics`].
// perf: beside the reading, one certificate for each face left, and its loops written again.
pub fn with_rounds(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    doc: &Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Brep>, BooleanError> {
    let first = with_analytics(body, doc, proofs, budget, stop)?;
    let at = first.as_ref().unwrap_or(body);
    let Some(acc) = Accuracy::new(doc.resolution().approx()) else {
        return Ok(first);
    };
    // the copy to write in, made for the first face there is to write
    let mut draft: Option<Draft> = None;
    let mut written = false;
    for &f in faces {
        stop.check()?;
        budget.charge(1).map_err(BooleanError::of_budget)?;
        let Some(face) = at.face(f) else {
            continue;
        };
        let surface @ Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        let (domain, kinds) = (net.domain(), RecognizeKinds::AllButCone);
        let mut read = match recognize_kinds(surface, &domain, acc, kinds, budget, stop) {
            Ok(Some(r)) if r.owed.is_empty() && r.deviation <= acc.length() => r,
            Err(SurfaceError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
            Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
            Ok(_) | Err(_) => continue,
        };
        if !matches!(read.surface, Surface::Cylinder(_) | Surface::Torus(_)) {
            continue;
        }
        read.surface = at_net_seam(read.surface, net);
        if read.side_holds(domain, || face.uv_enclosure()) {
            let with = (*doc, proofs);
            if draft.is_none() {
                stop.check()?;
                budget
                    .charge(at.edges().len() as u64)
                    .map_err(BooleanError::of_budget)?;
            }
            let draft = draft.get_or_insert_with(|| at.edit());
            written |= put(draft, f, read.surface, Gaps::Told, with, budget, stop)?.is_some();
        }
    }
    match draft {
        Some(draft) if written => lined(draft, at, *doc),
        _ => Ok(first),
    }
}

/// `body` with each face of `nets`, on an analytic surface, put on the net given for it, every id kept:
/// the way back from [`with_analytics`] and [`with_flat_nets`]. A net that ends short of its face is
/// continued by its own end pieces as far as the face goes. `None` where one does not go back: its loops
/// are not written there by a proof, or a net continued for a plane leaves it.
///
/// # Errors
///
/// As [`with_analytics`].
// perf: each face's loops written once, and twice more where its net is continued.
pub fn with_nets(
    body: &Brep,
    nets: Vec<(FaceId, Surface)>,
    doc: &Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Brep>, BooleanError> {
    of_document(body, *doc)?;
    let mut draft = body.edit();
    for (f, net) in nets {
        stop.check()?;
        let Surface::Nurbs(n) = &net else {
            return Ok(None);
        };
        let own = n.domain();
        let with = (*doc, proofs);
        pay_net(n, 1, budget)?;
        // The writer takes a loop that runs off a net by a little more than the zone too, past its end or held
        // at it: the net is continued under it.
        if put(
            &mut draft,
            f,
            net.clone(),
            Gaps::Refused,
            with,
            budget,
            stop,
        )?
        .is_some()
            && on_net(&draft, f, with.0, budget, stop)?
        {
            continue;
        }
        stop.check()?;
        pay_net(n, 3, budget)?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if region(face, budget, stop)?.is_none() {
            return Ok(None);
        }
        let ends = [own.min(), own.max(), Point2::new(own.min().x, own.max().y)];
        let far = face.bounding_box().map(|b| {
            let reach = ends.map(|uv| b.max_distance_to_point(net.point(uv)));
            reach.into_iter().fold(0.0, f64::max)
        });
        let grown = far.map(|far| scx_surface::grown_by(&net, own, far));
        let Some(Ok(long)) = grown.map(|to| scx_surface::extend(&net, to)) else {
            return Ok(None);
        };
        let Some(off) = put(&mut draft, f, long.surface, Gaps::Told, with, budget, stop)? else {
            return Ok(None);
        };
        // The same parameters over no more than the face takes.
        let uv = match draft.face(f) {
            Some(on) => region(on, budget, stop)?,
            None => None,
        };
        let held = uv
            .and_then(|uv| past(own, uv))
            .map(|to| scx_surface::extend(&net, to));
        let Some(Ok(held)) = held else {
            return Ok(None);
        };
        // A net of one bilinear span stays one, as a Boolean's merge leaves it.
        let held = crate::build::one_span(&net, &held.surface).unwrap_or(held.surface);
        if let Surface::Plane(p) = face.surface()
            && !stays_on(&held, p, doc.resolution().zone().mm())
        {
            return Ok(None);
        }
        // Written once more on the net that stays, so that what is recorded is of that one: no edge stands
        // farther off it than off the long one, but within the zone.
        let most = off.max(doc.resolution().zone().mm());
        match put(&mut draft, f, held, Gaps::Told, with, budget, stop)? {
            Some(off) if off <= most && on_net(&draft, f, with.0, budget, stop)? => {}
            _ => return Ok(None),
        }
    }
    draft
        .finish_sides_carried(doc, &[body])
        .map(|(b, _)| Some(b))
        .map_err(|_| crate::trim::defect())
}

/// The least share of a net's length that a side of it is continued by ([`past`]): a face that ends at the
/// net's own side comes a rounding past it, and a span as short as that is a point to the check. It places
/// a side no face reaches, and decides nothing.
const LEAST_SPAN: f64 = 1.0 / 64.0;

/// The share of the zone that a face may run off its net by and count as ending on the net's own side: the
/// rounding of a loop written there.
const HAIR: f64 = 1e-3;

/// `times` units for each point of `net`: it is read, continued or held to a plane so often.
///
/// # Errors
///
/// The budget's exhaustion.
fn pay_net(net: &NurbsSurface<3>, times: u64, budget: &mut Budget) -> Result<(), BooleanError> {
    let points = net.points().points().len() as u64;
    budget
        .charge(points.saturating_mul(times))
        .map_err(BooleanError::of_budget)
}

/// The box of the region of `f` in uv, paid for before it is read.
///
/// # Errors
///
/// The budget's exhaustion and a stop.
fn region<S: scx_brep::Stage>(
    f: Face<'_, S>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, BooleanError> {
    match f.read_region_within(budget, stop) {
        Ok(()) => Ok(f.uv_box()),
        Err(CurveError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
        Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Whether the loops of `f`, just written on its net, end on the net: they run off its domain by no more than
/// a rounding ([`HAIR`]), proved.
///
/// # Errors
///
/// The budget's exhaustion and a stop.
fn on_net(
    draft: &Draft,
    f: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(face) = draft.face(f) else {
        return Ok(false);
    };
    let (Some(uv), Surface::Nurbs(net)) = (region(face, budget, stop)?, face.surface()) else {
        return Ok(false);
    };
    let past = runs_off(net, uv, budget)?;
    Ok(past.is_some_and(|past| past <= HAIR * doc.resolution().zone().mm()))
}

/// A bound on how far the region `uv` runs off `net` on its continuation: at each side it passes, what it
/// passes it by times the greatest speed of the continuation there ([`speed`]). Round a direction that repeats
/// nothing is run off. `None` where the continuation gives no bound.
///
/// # Errors
///
/// The budget's exhaustion.
// perf: nothing but a comparison for a region inside; else the net continued, and cut at each side passed.
fn runs_off(
    net: &Arc<NurbsSurface<3>>,
    uv: Extent2d,
    budget: &mut Budget,
) -> Result<Option<f64>, BooleanError> {
    let own = net.domain();
    let kept = |axis, own: Extent1d, uv: Extent1d| {
        if net.period(axis).is_some() { own } else { uv }
    };
    let uv = [
        kept(ParamAxis::U, own.x_interval(), uv.x_interval()),
        kept(ParamAxis::V, own.y_interval(), uv.y_interval()),
    ];
    let own = [own.x_interval(), own.y_interval()];
    let inside = |(own, uv): (&Extent1d, &Extent1d)| own.min() <= uv.min() && uv.max() <= own.max();
    if own.iter().zip(&uv).all(inside) {
        return Ok(Some(0.0));
    }
    pay_net(net, 3, budget)?;
    let [own_u, own_v] = own;
    let [uv_u, uv_v] = uv;
    let to = past(
        Extent2d::from_intervals(own_u, own_v),
        Extent2d::from_intervals(uv_u, uv_v),
    );
    let long = to.and_then(|to| scx_surface::extend(&Surface::Nurbs(net.clone()), to).ok());
    let Some(Surface::Nurbs(long)) = long.map(|l| l.surface) else {
        return Ok(None);
    };
    let all = [long.domain().x_interval(), long.domain().y_interval()];
    let mut sum = 0.0;
    for (axis, own, uv, long_side, across) in [
        (ParamAxis::U, own_u, uv_u, all[0], all[1]),
        (ParamAxis::V, own_v, uv_v, all[1], all[0]),
    ] {
        let strips = [
            (own.min() - uv.min(), (long_side.min(), own.min())),
            (uv.max() - own.max(), (own.max(), long_side.max())),
        ];
        for (out, (from, to)) in strips {
            if out <= 0.0 {
                continue;
            }
            let fast = Extent1d::new(from, to).and_then(|strip| {
                let over = match axis {
                    ParamAxis::U => Extent2d::from_intervals(strip, across),
                    ParamAxis::V => Extent2d::from_intervals(across, strip),
                };
                speed(&long, axis, over)
            });
            let Some(fast) = fast else {
                return Ok(None);
            };
            sum += out * fast;
        }
    }
    Ok(Some(sum))
}

/// A bound on the length of the derivative of `net` along `axis` over the box `over`, where the net is one
/// piece that way: with the points `P` weighted `w` and read from `c`, a place `S` moves by
/// `(A' - (S - c) w') / w`, `A` the sum of `w (P - c)`, and each of those is within its control points.
/// `None` where the net has joints there, or a weight not above zero.
fn speed(net: &NurbsSurface<3>, axis: ParamAxis, over: Extent2d) -> Option<f64> {
    let cut = net.restrict(&over).ok()?;
    let (rows, cols) = (cut.points().nrows(), cut.points().ncols());
    let degree = cut.degree(axis);
    let (count, step, long) = match axis {
        ParamAxis::U => (rows, cols, over.x_interval().length()),
        ParamAxis::V => (cols, 1, over.y_interval().length()),
    };
    if count != degree + 1 || long <= 0.0 {
        return None;
    }
    let all = homogeneous_net(&cut);
    let &[x, y, z, w] = all.first()?;
    let c = Vec3::new(x / w, y / w, z / w);
    let read: Vec<(Vec3, f64)> = all
        .iter()
        .map(|&[x, y, z, w]| (Vec3::new(x, y, z) - c * w, w))
        .collect();
    let least = read.iter().map(|q| q.1).fold(f64::INFINITY, f64::min);
    if least <= 0.0 || least.is_nan() {
        return None;
    }
    let wide = read.iter().map(|q| q.0.length() / q.1).fold(0.0, f64::max);
    let (mut a, mut b) = (0.0_f64, 0.0_f64);
    for (i, p) in read.iter().enumerate() {
        let last = match axis {
            ParamAxis::U => i + step >= read.len(),
            ParamAxis::V => (i + 1) % cols == 0,
        };
        if last {
            continue;
        }
        let q = read.get(i + step)?;
        a = a.max((q.0 - p.0).length());
        b = b.max((q.1 - p.1).abs());
    }
    let fast = f64::from(u32::try_from(degree).ok()?) / long * (a + wide * b) / least;
    fast.is_finite().then_some(fast)
}

/// The domain `own` of a net, continued past each side that the region `uv` passes.
fn past(own: Extent2d, uv: Extent2d) -> Option<Extent2d> {
    let side = |own: Extent1d, uv: Extent1d| {
        let least = LEAST_SPAN * own.length();
        let lo = if uv.min() < own.min() {
            uv.min().min(own.min() - least)
        } else {
            own.min()
        };
        let hi = if uv.max() > own.max() {
            uv.max().max(own.max() + least)
        } else {
            own.max()
        };
        Extent1d::new(lo, hi)
    };
    let u = side(own.x_interval(), uv.x_interval())?;
    let v = side(own.y_interval(), uv.y_interval())?;
    Some(Extent2d::from_intervals(u, v))
}

/// Whether `net` lies within `tol` of `plane` over its whole domain, by its control points, its weights
/// above zero.
fn stays_on(net: &Surface, plane: &Plane, tol: f64) -> bool {
    let Surface::Nurbs(net) = net else {
        return false;
    };
    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    homogeneous_net(net)
        .into_iter()
        .all(|[x, y, z, w]| w > 0.0 && (Point3::new(x / w, y / w, z / w) - o).dot(n).abs() <= tol)
}

/// The line of a degree-1 NURBS `curve` ([`Curve::as_line`]) where it is that curve over
/// `interval` to the rounding of the curve's own points: both are affine in the parameter, so
/// they part most at an end, and the line's points there (with the rounding of evaluating it
/// anywhere on the interval, bounded by `4 eps (|origin| + |direction| |t|)`) lie within
/// `64 eps` of the largest coordinate of the curve's points from the curve's own. `None`
/// otherwise: far from the origin (a knot of `1e12`) the line's origin, read back to the
/// parameter's zero, loses the ends' digits, and the edge keeps its curve.
fn same_line(curve: &Curve, interval: Extent1d) -> Option<scx_curve::Line> {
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

/// `found`, a cone, cylinder or torus turned about its axis so its seam (its frame's x axis) runs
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
        Surface::Torus(t) => turned(t.frame())
            .and_then(|f| Torus::new(f, t.major(), t.minor(), t.sense()).ok())
            .map_or(found, Surface::Torus),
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

#[cfg(test)]
mod nets_tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_testkit::bodies::net_lid;

    use super::*;

    /// How far the lid of [`lid`] runs past its net in `u`.
    const PAST: f64 = 9e-9;

    /// The flat net `x = u (1 + 4 (m - 1) v (1 - v))`, `y = v` over the unit square: its corners stand 1 apart, and
    /// half way up it runs `m` times as fast in `u`.
    fn bulged(m: f64) -> Arc<NurbsSurface<3>> {
        let knots =
            |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
        let row = |x: [f64; 3]| [[x[0], 0.0, 0.0], [x[1], 0.5, 0.0], [x[2], 1.0, 0.0]];
        let points = [row([0.0; 3]), row([1.0, 2.0 * m - 1.0, 1.0])].concat();
        let net = Net::new(2, 3, points).unwrap();
        Arc::new(NurbsSurface::new(knots(1), knots(2), net, None).unwrap())
    }

    /// The sheet over the unit square of [`bulged`] and [`PAST`] more in `u`, on the net continued so far.
    fn lid(m: f64) -> (Brep, FaceId) {
        let over = Extent2d::from_bounds(0.0, 0.0, 1.25, 1.0).unwrap();
        let Surface::Nurbs(long) = scx_surface::extend(&Surface::Nurbs(bulged(m)), over)
            .unwrap()
            .surface
        else {
            unreachable!("a net is continued as a net");
        };
        let u = 1.0 + PAST;
        let corners = [[0.0, 0.0], [u, 0.0], [u, 1.0], [0.0, 1.0]];
        let (draft, f) = net_lid(&long, &corners, None, &Document::default()).unwrap();
        (draft.finish(&Document::default()).unwrap().0, f)
    }

    /// The bound is no less than what the middle of the net runs past, `m` times what its corners do.
    #[test]
    fn the_run_past_a_net_is_bounded_between_its_corners_too() {
        for (m, most) in [(1.0, 1.1 * PAST), (500.0, 1e-5), (2000.0, 4e-5)] {
            let net = bulged(m);
            let over = Extent2d::from_bounds(0.0, 0.0, 1.0 + PAST, 1.0).unwrap();
            let far = runs_off(&net, over, &mut Budget::unlimited())
                .unwrap()
                .unwrap();
            assert!((m * PAST * (1.0 - 1e-6)..most).contains(&far), "{m}: {far}");
            let within = runs_off(&net, net.domain(), &mut Budget::new(0));
            assert_eq!(within.unwrap(), Some(0.0));
        }
    }

    /// A lid that runs off its net by [`PAST`] at the corners, and `m` times as far between them. The writer holds its
    /// edge at the net's end. Up to the zone that is proved to hold it, and the net stays as it is; farther off the
    /// net is continued under it. No edge is said to stand farther off than the zone, and none does.
    #[test]
    fn a_net_is_put_under_what_runs_past_between_its_corners() {
        for (m, kept) in [(1.0, true), (500.0, true), (2000.0, false)] {
            let (b, f) = lid(m);
            let nets = || vec![(f, Surface::Nurbs(bulged(m)))];
            let doc = Document::default();
            let put = |budget: &mut Budget, stop: &Stop| {
                with_nets(&b, nets(), &doc, Proofs::Prove, budget, stop)
            };
            let mut all = Budget::unlimited();
            let made = put(&mut all, &Stop::new()).unwrap().unwrap();
            let face = made.face(f).unwrap();
            let Surface::Nurbs(net) = face.surface() else {
                unreachable!("the face is on a net");
            };
            let to = net.domain().max().x;
            assert_eq!(to.to_bits() == 1.0_f64.to_bits(), kept, "{m}: to {to}");
            let past = runs_off(net, face.uv_box().unwrap(), &mut Budget::unlimited());
            assert!(past.unwrap().is_some_and(|past| past <= 1e-8), "{m}");
            let zone = doc.resolution().zone().mm();
            for u in face.uses() {
                let own = crate::geom::recorded(u.edge().accuracy());
                let said = own.map_or(0.0, |a| a.length().mm());
                assert!(said <= zone, "{m}: {said}");
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    continue;
                };
                for k in 0..=64 {
                    let t = interval.min() + interval.length() * f64::from(k) / 64.0;
                    let on = net_point(net, curve.point(t));
                    assert!(on <= zone, "{m}: {on} at {t}");
                }
            }
            // One unit short, and stopped.
            let used = all.used();
            assert!(put(&mut Budget::new(used), &Stop::new()).is_ok(), "{m}");
            let short = put(&mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(BooleanError::Exhausted { .. })), "{m}");
            let stop = Stop::new();
            stop.set();
            assert!(matches!(
                put(&mut Budget::unlimited(), &stop),
                Err(BooleanError::Cancelled)
            ));
        }
    }

    /// How far `p` is from the net of [`bulged`] or its continuation, `net`, over the domain of `net`.
    fn net_point(net: &NurbsSurface<3>, p: Point3) -> f64 {
        let over = net.domain();
        let v = p.y.clamp(over.min().y, over.max().y);
        let on = |u: f64| Surface::Nurbs(Arc::new(net.clone())).point(Point2::new(u, v));
        let u = |u: f64| on(u).x;
        let (from, to) = (over.min().x, over.max().x);
        let at = from + (p.x - u(from)) / (u(to) - u(from)) * (to - from);
        on(at.clamp(from, to)).distance(p)
    }
}
