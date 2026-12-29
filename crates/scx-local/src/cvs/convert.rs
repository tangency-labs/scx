// Written for solidcorex. Apache-2.0.
//! Faces put on NURBS surfaces, each on its own net where it has one (PF11032): the pin's ops
//! `surface_cvs::convert_faces`.
//!
//! A face has a net of its own where [`face_net`](super::face_net) reads one: an analytic face
//! that is its whole box in uv has its exact form's, a plane face of three or four edges its Coons
//! spline's. It is put on that net, each use along its side of the net's box, so it reads
//! untrimmed after and an edit of the net takes it. Any other face is put on its exact image over
//! its uv box ([`scx_bodyq::nurbs_image`]) with its pcurves as they were, and stays trimmed there.
//!
//! **What does not change.** The faces, edges and vertices keep their ids, and every edge its
//! curve, interval, ends and accuracy: two converted faces, or a converted face and one left as
//! it is, share the edge they shared. Only the face's surface and its own uses change. A face of
//! three edges takes one more edge, collapsed at its loop's first vertex: the side its net draws to
//! a point (the body's idiom for a pole, as a cone's apex; the pin's face drops that side).
//!
//! **A plane face's uses** run along its net's sides at their edges' own pace: a line or a
//! polynomial spline affinely, a conic in its angle ([`scx_curve::AngleLine2`]), a rational spline
//! as [`scx_surface::pcurve_standing`] proves. An edge with no such exact pcurve (an arc cut
//! from a longer one across a quarter of its circle) would need another curve, so that face takes its
//! image and says so ([`NurbsForm::Trimmed`]). So does a face whose net the body's check would
//! find a flaw of ([`scx_surface::nurbs_health`], as the pin's `net_passes`): where two edges run
//! on smoothly at a corner, as at a plate's round end, the net has no normal there. The net is made of the edges, which lie on the
//! plane only within their accuracy, so each point that is not on the plane is put square on it, as
//! the pin does: the face stays where it was, and each edge as far from it. The net that is stored
//! is the one read for a flaw, and each edge is proved within its accuracy of its pcurve there.
//!
//! **Work.** One grant for the whole call, asked-again faces and declined ones too, and the stop
//! polled at each charge. Each read is paid before it is made, from the size of what it reads: a
//! unit a pick; a face's loops one by one as they are reached, each with its uses, and each use with
//! the control points of its curves ([`trims`]); its net or its image as large as its surface, or a
//! plane's edges, can make it ([`net_size`], [`image_size`]); its uv box a part of a pcurve at a time
//! ([`scx_brep::Face::uv_box_by`]). The patch's certificates and the extent's searches charge what they
//! did.

use scx_bodyq::{Kept, nurbs_image};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_num::expansion::{cross3, difference3, dot3, vec3};
use scx_num::interval::Ivl;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Aim, GapError, Plane, Short, Standing, SurfaceError, nurbs_health, pcurve_edge_gap,
    pcurve_standing,
};
use std::collections::BTreeSet;

use super::{
    Arc, Brep, Cx, Done, Draft, EdgeShape, EditableUnsupported, FaceId, FaceNet, Form, LocalDefect,
    LocalError, LocalRefusal, NetMoved, NetUnsupported, NurbsSurface, Owed, Point3, Report,
    Surface, UseGeom, absent, add_pole, affine_side, coons_ends, coons_pcurve, domain_box,
    edit_net, marked, note_owed, pcurve_ends, pole_use, side_in, zone,
};
use crate::error::LocalCause;

#[cfg(test)]
mod tests;

/// What [`convert_faces`] put a face on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum NurbsForm {
    /// It was on a NURBS surface already, and is unchanged.
    Already,
    /// Its own net: the face is its surface's whole box, so [`surface_net`](super::surface_net)
    /// reads it untrimmed. This says how the face is written now, not that every later edit takes
    /// it (an edit can be refused for a neighbour), and the points are those
    /// [`face_net`](super::face_net) read before only where these were on the face's plane.
    Net,
    /// Its exact image over its uv box, its trims as they were; why it has no net of its own.
    Trimmed(NetUnsupported),
}

/// One face [`convert_faces`] was asked for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FaceConverted {
    /// The face.
    pub face: FaceId,
    /// What it is on now.
    pub form: NurbsForm,
    /// How far a plane's net is proved not to fold: [`Owed::CoonsFold`] where that is sampled,
    /// `None` where nothing is owed. The body carries the debt as a whole, on no edge: a record on
    /// an edge would change how later operations read it.
    pub basis: Option<Basis>,
}

/// The body [`convert_faces`] made.
#[derive(Debug)]
pub struct Converted {
    /// The body with the faces on their NURBS surfaces.
    pub done: Done<NetMoved>,
    /// Each face asked for, once, in the order asked.
    pub faces: Vec<FaceConverted>,
}

/// How a face is converted.
enum Plan {
    Already,
    /// On its own net; for a plane face, each use's pcurve in the loop's order.
    Net {
        surface: Arc<NurbsSurface<3>>,
        form: Form,
        uses: Vec<UseGeom>,
    },
    Image(Arc<NurbsSurface<3>>, NetUnsupported),
}

/// `body` with each of `faces` on a NURBS surface it lies on exactly: on its own net where it has
/// one, else on its image over its box, trimmed ([module](self) docs). A repeat is one; a face on a
/// NURBS surface already is left as it is. All existing edges and vertices are preserved. The pin's
/// `convert_faces`.
///
/// Nothing is fitted or sampled, but the fold of a plane's spline where its net does not decide
/// it: the body then owes [`Owed::CoonsFold`], and [`FaceConverted::basis`] names the face.
///
/// # Errors
///
/// [`LocalRefusal::NoFaces`] for none; [`LocalRefusal::NoFace`] for a face the body does not
/// hold; [`NetUnsupported::Editable`] naming a face with no exact NURBS form (a sweep) or no
/// bounded box, whatever else was asked with it; [`LocalError::Stopped`] when the stop flag was
/// set; a cause of the kind [`ErrorKind::Exhausted`] when the budget ran out.
pub fn convert_faces(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Converted, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    cx.own_budget(|budget, cx| {
        let plans = plans(body, faces.iter().copied(), budget, cx)?;
        write(body, plans, budget, cx)
    })
}

/// Polls `stop` and charges `units`.
fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget
        .charge(units as u64)
        .map_err(|e| CurveError::from(e).into())
}

/// How each of `faces` is converted, each once, in the order first asked.
fn plans(
    body: &Brep,
    faces: impl Iterator<Item = FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<(FaceId, Plan)>, LocalError> {
    let mut seen = BTreeSet::new();
    let mut plans = Vec::new();
    for face in faces {
        pay(budget, cx.stop, 1)?;
        if seen.insert(face) {
            plans.push((face, plan(body, face, budget, cx)?));
        }
    }
    Ok(plans)
}

/// `body` with its faces converted as `plans` says.
fn write(
    body: &Brep,
    plans: Vec<(FaceId, Plan)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Converted, LocalError> {
    let mut draft = body.edit();
    let mut report = Vec::with_capacity(plans.len());
    for (face, plan) in plans {
        let sampled = matches!(
            &plan,
            Plan::Net {
                form: Form::Coons { sampled: true },
                ..
            }
        );
        let form = match plan {
            Plan::Already => NurbsForm::Already,
            Plan::Image(image, why) => {
                pay(budget, cx.stop, points_of(&image))?;
                let f = draft.face_mut(face).ok_or(LocalRefusal::NoFace(face))?;
                f.surface = Surface::Nurbs(image);
                NurbsForm::Trimmed(why)
            }
            Plan::Net { surface, uses, .. } => {
                pay(budget, cx.stop, points_of(&surface) + uses.len())?;
                lay(body, &mut draft, face, surface, uses)?;
                NurbsForm::Net
            }
        };
        let basis = sampled.then_some(Basis::Sampled {
            owed: Owed::CoonsFold,
        });
        report.push(FaceConverted { face, form, basis });
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mark = cx.scratch.owed_mark();
    let (mut made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| LocalDefect::Finish(un.cause))?;
    if report.iter().any(|c| c.basis.is_some()) {
        cx.scratch.owe(Owed::CoonsFold, None);
    }
    let work = budget.used();
    let said = match note_owed(&mut made, cx.scratch, mark) {
        Some(warnings) => Report::new(marked(warnings, &made), Vec::new(), Vec::new(), work),
        None => Report::empty(work),
    };
    Ok(Converted {
        done: Done::new(made, changes, said),
        faces: report,
    })
}

/// How many control points `net` has.
fn points_of(net: &NurbsSurface<3>) -> usize {
    net.points().nrows() * net.points().ncols()
}

/// How many control points `curve` holds: none for a kind of closed form.
fn points_on(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => n.points().len(),
        _ => 0,
    }
}

/// Walks the loops of `f`, paying for each as it is reached: one unit and one a use, then each use's
/// control points, its edge's and its pcurve's. So a face of many loops, or of a few long splines,
/// is left where the grant ends. Returns what the face's uv box reads of the uses themselves, past the
/// parts it pays for: each use, and its pcurve's points twice.
fn trims(f: scx_brep::Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<usize, LocalError> {
    let mut boxes = 0_usize;
    for lp in f.loops() {
        #[cfg(test)]
        tests::reached(tests::Read::Loop);
        pay(budget, stop, 1 + lp.uses().len())?;
        for u in lp.uses() {
            let along = match u.edge().shape() {
                EdgeShape::Curve { curve, .. } => points_on(curve),
                EdgeShape::Collapsed => 0,
            };
            let pcurve = match u.geom() {
                UseGeom::Pcurve { curve, .. } => match curve {
                    Curve2::Nurbs(n) => n.points().len(),
                    Curve2::OnChart(c) => points_on(c.curve()),
                    _ => 0,
                },
                UseGeom::Point(_) => 0,
            };
            if along + pcurve > 0 {
                pay(budget, stop, along + pcurve)?;
            }
            boxes = boxes.saturating_add(1 + 2 * pcurve);
        }
    }
    Ok(boxes)
}

/// The most control points the image of `s` over a face's box can have, read from `s` alone. A
/// procedural surface's is cut from its net, or from that net over two turns where the box passes
/// it: twice the net's, with a cut's rows at either end.
fn image_size(s: &Surface) -> usize {
    match s {
        Surface::Plane(_) => 4,
        Surface::Nurbs(n) => points_of(n),
        Surface::Procedural(p) => {
            let n = p.net();
            let lines = |count: usize, axis| count + 2 * n.knot_vector(axis).degree();
            2_usize
                .saturating_mul(lines(n.points().nrows(), ParamAxis::U))
                .saturating_mul(lines(n.points().ncols(), ParamAxis::V))
        }
        // two turns of quarter arcs one way at most, one the other
        _ => 17 * 9,
    }
}

/// The most control points the net of the face `f` can have, read from its surface, or for a plane
/// from the edges its Coons spline is made of; none where it has more loops or edges than a net has
/// sides, which is told without reading them.
fn net_size(f: scx_brep::Face<'_>) -> usize {
    let mut loops = f.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return 0;
    };
    if !matches!(f.surface(), Surface::Plane(_)) {
        return image_size(f.surface());
    }
    if !(3..=4).contains(&lp.uses().len()) {
        return 0;
    }
    // Each side's points and degree; the fourth of a three-sided face is a point.
    let mut sides = [(2_usize, 1_usize); 4];
    for (side, u) in sides.iter_mut().zip(lp.uses()) {
        *side = match u.edge().shape() {
            EdgeShape::Curve { curve, .. } => match curve {
                Curve::Line(_) => (2, 1),
                Curve::Nurbs(n) => (n.points().len(), n.degree()),
                // a turn of quarter arcs at most
                _ => (9, 2),
            },
            EdgeShape::Collapsed => return 0,
        };
    }
    let [a, b, c, d] = sides;
    // Two sides opposite each other, raised to one degree, on the knots of both.
    let both = |(m, p): (usize, usize), (n, q): (usize, usize)| {
        let top = p.max(q);
        let raised =
            |n: usize, p: usize| n.saturating_add(n.saturating_sub(p).saturating_mul(top - p));
        raised(m, p).saturating_add(raised(n, q))
    };
    both(a, c).saturating_mul(both(b, d))
}

/// How face `face` of `body` is converted.
fn plan(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Plan, LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    if matches!(f.surface(), Surface::Nurbs(_)) {
        return Ok(Plan::Already);
    }
    let boxes = trims(f, budget, cx.stop)?;
    // The net's form, its sheet and its ties.
    pay(budget, cx.stop, net_size(f).saturating_mul(3))?;
    #[cfg(test)]
    tests::reached(tests::Read::Net);
    let why = match cx.metered(budget, |cx| edit_net(body, face, cx)) {
        Ok((net, form)) => {
            let Surface::Plane(plane) = f.surface() else {
                return Ok(Plan::Net {
                    surface: net.surface,
                    form,
                    uses: Vec::new(),
                });
            };
            match on_plane_net(body, f, &net, plane, budget, cx.stop) {
                Ok((surface, uses)) => {
                    return Ok(Plan::Net {
                        surface,
                        form,
                        uses,
                    });
                }
                Err(LocalError::Unsupported(LocalCause::Net(why))) => why,
                Err(e) => return Err(e),
            }
        }
        Err(LocalError::Unsupported(LocalCause::Net(why))) => why,
        Err(e) => return Err(e),
    };
    // The box and the extent of the face in uv, then its image over them.
    pay(budget, cx.stop, boxes)?;
    #[cfg(test)]
    tests::reached(tests::Read::Box);
    let stop = cx.stop;
    f.uv_box_by(|units| {
        #[cfg(test)]
        tests::reached_part();
        // a boundary read before is asked for whole: it ends at the unit a first read ends at
        let units = units.min(budget.remaining().saturating_add(1));
        pay(budget, stop, usize::try_from(units).unwrap_or(usize::MAX))
    })?;
    f.uv_enclosure_within(budget, stop)?;
    pay(budget, cx.stop, image_size(f.surface()))?;
    #[cfg(test)]
    tests::reached(tests::Read::Image);
    let image = nurbs_image(body, face).map_err(|e| match e.kind() {
        ErrorKind::Cancelled => LocalError::Stopped,
        _ => LocalDefect::Image(Box::new(e)).into(),
    })?;
    match image {
        Ok(image) => Ok(Plan::Image(Arc::new(image), why)),
        Err(Kept::NoBox) => Err(none(face, EditableUnsupported::NotBox)),
        Err(_) => Err(none(face, EditableUnsupported::NoForm)),
    }
}

/// The Coons spline `net` of the plane face `f` with its points on `plane`, and its uses there:
/// the net as it is stored, read for a flaw, with every edge held to its pcurve ([`held`]).
///
/// # Errors
///
/// [`NetUnsupported::Flaw`]; [`NetUnsupported::Trimmed`] naming an edge with no exact pcurve on
/// its side, or one the net on the plane is not proved to hold.
fn on_plane_net(
    body: &Brep,
    f: scx_brep::Face<'_>,
    net: &FaceNet,
    plane: &Plane,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Arc<NurbsSurface<3>>, Vec<UseGeom>), LocalError> {
    let face = f.id();
    // Its points put on the plane, then its flaws.
    pay(budget, stop, 2 * points_of(&net.surface))?;
    let stored = on_plane(&net.surface, plane)?;
    let surface = stored.as_ref().unwrap_or(&net.surface);
    if let Some(&flaw) = nurbs_health(surface).flaws.first() {
        return Err(NetUnsupported::Flaw { face, flaw }.into());
    }
    let uses = side_uses(body, f, net, budget, stop)?;
    // The edges are the unmoved net's sides exactly; a net with points moved is held to them.
    if stored.is_some() {
        let on = Surface::Nurbs(Arc::clone(surface));
        for (u, geom) in f.uses().zip(&uses) {
            if !held(body, &on, u.edge(), geom, budget, stop)? {
                let edge = u.edge().id();
                return Err(NetUnsupported::Trimmed { face, edge }.into());
            }
        }
    }
    Ok((Arc::clone(surface), uses))
}

/// Whether `edge` is proved within the larger of its recorded accuracy and the body's resolution of
/// its pcurve `geom` on `surface`.
fn held(
    body: &Brep,
    surface: &Surface,
    edge: scx_brep::Edge<'_>,
    geom: &UseGeom,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. }) =
        (edge.shape(), geom)
    else {
        return Err(absent(edge.id()).into());
    };
    let allowance = edge
        .accuracy()
        .map_or(0.0_f64, |a| a.acc.length().mm())
        .max(zone(body));
    let aim = Aim::Decide {
        allowance,
        width: allowance / 64.0,
    };
    match pcurve_edge_gap(surface, pc, curve, interval, aim, budget, stop) {
        Ok(gap) => Ok(gap.exceeds(allowance) == Some(false)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(LocalError::Stopped),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(CurveError::from(e).into()),
        Err(_) => Ok(false),
    }
}

fn none(face: FaceId, why: EditableUnsupported) -> LocalError {
    NetUnsupported::Editable { face, why }.into()
}

/// The pcurve of each use of the plane face `f` along its side of its Coons spline `net`, at its
/// edge's pace, from the side's one end to its other.
///
/// # Errors
///
/// [`NetUnsupported::Trimmed`] naming an edge with no exact pcurve there.
fn side_uses(
    body: &Brep,
    f: scx_brep::Face<'_>,
    net: &FaceNet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<UseGeom>, LocalError> {
    let domain = domain_box(&net.surface);
    let surface = Surface::Nurbs(Arc::clone(&net.surface));
    let mut out = Vec::new();
    for (u, &(edge, side)) in f.uses().zip(&net.sides) {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(absent(edge).into());
        };
        let sense = u.record().sense;
        if affine_side(e.shape()) {
            out.push(coons_pcurve(domain, side, sense, *interval)?);
            continue;
        }
        pay(budget, stop, points_of(&net.surface) + points_on(curve))?;
        let trimmed = NetUnsupported::Trimmed { face: f.id(), edge };
        // No closed form there, or one not proved on the side: the edge has no exact pcurve on it.
        let Ok((pcurve, Standing::Exact)) =
            pcurve_standing(curve, &surface, *interval, body.resolution())
        else {
            return Err(trimmed.into());
        };
        let geom = UseGeom::Pcurve {
            curve: pcurve,
            interval: *interval,
        };
        let (axis, _, [a, b]) = coons_ends(domain, side, sense);
        // A side that is the same curve as the one opposite reads as either.
        let along = pcurve_ends(&geom, axis).is_some_and(|[p, q]| (q - p) * (b - a) > 0.0);
        if side_in(domain, &geom) != Some(side) || !along {
            return Err(trimmed.into());
        }
        out.push(geom);
    }
    Ok(out)
}

/// `net` with each point that is not on `plane` put square on it; `None` where all are, exactly.
/// A point off it by less than its doubles can show counts as moved though it stays, so that the
/// edges are proved then too. A point's place is its own alone, so points that were one (a pole's,
/// a seam's) stay one, and two that were a little apart are not drawn together.
///
/// The plane is the one its frame's `x` and `y` span, as it is evaluated: the frame's `z` is square to
/// them to rounding only, which far from the origin is a distance. The height is summed exactly and
/// rounded once, so an origin far out in the plane hides none of it.
fn on_plane(
    net: &Arc<NurbsSurface<3>>,
    plane: &Plane,
) -> Result<Option<Arc<NurbsSurface<3>>>, LocalError> {
    let frame = plane.frame();
    let square = cross3(&vec3(*frame.x()), &vec3(*frame.y()));
    let length = dot3(&square, &square).enclosure().sqrt();
    let n = frame.z().as_vec();
    let mut points = net.points().clone();
    let mut moved = false;
    for i in 0..points.nrows() {
        for p in points.row_mut(i).into_iter().flatten() {
            let at = Point3::from_array(*p);
            let off = dot3(&difference3(at, frame.origin()), &square).enclosure();
            if off != Ivl::from(0.0) {
                *p = (at - n * (off / length).mid()).to_array();
                moved = true;
            }
        }
    }
    if !moved {
        return Ok(None);
    }
    let net = net.with_points(points).map_err(SurfaceError::Nurbs)?;
    Ok(Some(Arc::new(net)))
}

/// Face `face` of `draft` on its net `surface`, a plane face's `uses` along the net's sides (with
/// the pole of a three-sided one); an analytic face's uses are none here, and stay: its form is
/// in its own uv. A use's recorded bound stays: the edge is as far from the net on the plane as it
/// was from the plane.
fn lay(
    body: &Brep,
    draft: &mut Draft,
    face: FaceId,
    surface: Arc<NurbsSurface<3>>,
    uses: Vec<UseGeom>,
) -> Result<(), LocalError> {
    let domain = domain_box(&surface);
    let pole = (uses.len() == 3)
        .then(|| add_pole(body, draft, face))
        .transpose()?;
    let f = draft.face_mut(face).ok_or(LocalRefusal::NoFace(face))?;
    f.surface = Surface::Nurbs(surface.with_smooth_periods());
    let lp = f.loops.first_mut().ok_or(LocalDefect::Boundary)?;
    for (u, geom) in lp.uses.iter_mut().zip(uses) {
        u.geom = geom;
    }
    if let Some(e) = pole {
        lp.uses.push(pole_use(e, domain)?);
    }
    Ok(())
}
