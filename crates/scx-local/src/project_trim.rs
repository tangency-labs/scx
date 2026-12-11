// Written for solidcorex. Apache-2.0.
//! [`project_and_trim`]: a body cut where a curve swept along a direction crosses it, and the
//! faces on one side of the sweep taken away (the pin's `SmBrep::ProjectAndTrim`,
//! `topology/brep/p10.rs`: `project_and_trim`, `project_and_trim_body`, `faces_to_delete`,
//! `side_vote`, `ends_inside`, and `p1::find_side_of_curve`; research 88 PT310).
//!
//! 1. **The sweep.** The pin intersects each face with the curve's linear sweep along the
//!    direction (`CreateParallelProjectionCurves`) and merges the curves into the faces. Here
//!    the sweep is a one-face sheet and it is imprinted on the body
//!    ([`scx_boolean::imprint`], [`Imprint::Edges`]). The sheet is the exact strip where the
//!    sweep is a quadric ([`exact_strip`]: a line's plane, an arc's cylinder when its axis
//!    runs exactly along the direction), else the ruled surface between the curve moved back
//!    and on along the direction ([`scx_make::ruled`], the curve's exact NURBS form swept
//!    linearly). It runs [`reach_past`] the hull of the body and the curve both ways, so it
//!    crosses every face the infinite sweep crosses.
//! 2. **Split** stops there. Otherwise each face of the cut body is voted onto one side of
//!    the curve as the direction sees it ([`Seen::side`]): by its vertices; else by its edges'
//!    mid-parameters; and where the votes tie, fall on both sides, or the face holds an end
//!    of the cut (an edge of the sweep used twice by one of its loops: the curve ends inside
//!    the face), by where the line through the reference point along the direction meets
//!    it.
//! 3. **Removal.** [`ProjectTrim::KeepPoint`] removes the faces on the other side from the
//!    reference point, [`ProjectTrim::DeletePoint`] those on its side
//!    ([`remove_faces`](crate::remove_faces)): what is left is a sheet.
//!
//! **The side of a point** is the pin's: the point and the curve are seen along the
//! direction (both moved square onto a plane across it, the curve's image exact by
//! [`scx_surface::project_curve`]), the point's foot on the image found over the curve's
//! extent, and the point is right of the curve where `(tangent x (point - foot)) . direction`
//! is at most zero. It is open (no vote) where the point is on the image (within the
//! coincidence), where the image has no tangent there, where the foot is an end of an open
//! curve and the point lies off the end rather than beside it, and where the two vectors are
//! parallel.
//!
//! **Truth over pin.**
//! - The on-curve test is the coincidence of the body's resolution for every point. The pin
//!   uses a quarter of the body's tolerance for the reference and five times the point's and
//!   that quarter for the votes: scx has no per-entity tolerance, and the cut's own vertices
//!   lie on the sweep within the coincidence.
//! - The foot is the certified nearest point ([`Curve::invert_within`]), so the pin's
//!   "no foot although the curve comes nearer inside" (#13679, refused there) cannot arise.
//! - Where the line through the reference point misses a tie's face, the pin takes the face's
//!   point nearest that line (a minimising search). scx reads it exactly: seen along the
//!   direction it is on an edge's image or on a fold of the surface (a plane has none; a
//!   cylinder's and a cone's are rulings, a sphere's a great circle, a torus's seen along or
//!   square to its axis circles), and the least of those feet is the nearest point. Feet tied
//!   at the least distance on different sides of the curve are
//!   [`ProjectTrimUnsupported::NearestTies`], where the pin answers with whichever its search
//!   finds; a torus seen at a slant or a NURBS face is [`ProjectTrimUnsupported::LineMisses`].
//! - The pin keeps a slit where the curve ends inside a face (`MergeCurvesOnSurface`); the
//!   imprint leaves such a face as it was, which [`ends_inside`] and the both-sides vote read
//!   alike.
//!
//! The body is operand 0 of the result's lineage and the sweep sheet operand 1: the cut
//! edges name its face.

use core::fmt;
use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, face_contains, face_line_hits};
use scx_boolean::curve_sweep::{Swept, closes, exact_strip, reach_past};
use scx_boolean::{BooleanError, Imprint, imprint};
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, Operand, Origin};
use scx_curve::{Curve, CurveError};
use scx_make::{Bound, Join, MakeError, RuledError, RuledSide, face, ruled};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, ProjectError, Surface, Torus, project_curve};
use std::borrow::Cow;

use crate::LocalError;
use crate::remove::{NoItems, remove_faces};

/// Which faces [`project_and_trim`] takes away (the pin's `TrimType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProjectTrim {
    /// None: the body is only cut along the sweep.
    Split,
    /// Those on the other side of the curve from the reference point.
    KeepPoint,
    /// Those on the reference point's side.
    DeletePoint,
}

/// The cut body with the faces on one side taken away.
#[derive(Debug, Clone)]
pub struct ProjectTrimmed {
    /// The body (cut, and a sheet where faces went), what changed and the work done.
    pub done: Done<NoItems>,
    /// The faces taken away, ascending, by their ids in the cut body (`done.changes` lists
    /// them as removed).
    pub removed: Vec<FaceId>,
}

impl Outcome for ProjectTrimmed {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why a projection and trim is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProjectTrimRefusal {
    /// The direction has no length, or a coordinate is not finite.
    Direction,
    /// The reference point, or the curve over its extent, is not finite.
    NotFinite,
    /// The curve runs along the direction: its sweep has no area.
    AlongDirection,
    /// The body has no box (no face).
    Empty,
    /// The reference point's side of the curve is open: it is on the curve as the direction
    /// sees it, off an end of it, or beside a point with no tangent.
    ReferenceOpen,
}

/// What a projection and trim does not answer yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProjectTrimUnsupported {
    /// A closed curve whose sweep is not a quadric strip: the ruled sheet takes open sides.
    ClosedSweep,
    /// The face's votes tie and the line through the reference point along the direction
    /// misses it, on a torus seen at a slant to its axis or a NURBS surface: its point nearest
    /// the line may lie on a fold inside it, which is not read there.
    LineMisses(FaceId),
    /// The face's votes tie, the line through the reference point misses it, and its points
    /// nearest that line tie on different sides of the curve: no one point decides it.
    NearestTies(FaceId),
}

impl fmt::Display for ProjectTrimRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Direction => "the direction has no length or is not finite",
            Self::NotFinite => "the reference point or the curve is not finite",
            Self::AlongDirection => "the curve runs along the direction: its sweep has no area",
            Self::Empty => "the body has no face",
            Self::ReferenceOpen => {
                "the reference point is on the curve as the direction sees it, or off its end"
            }
        })
    }
}

impl fmt::Display for ProjectTrimUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ClosedSweep => {
                f.write_str("a closed curve whose sweep is not a plane or cylinder strip")
            }
            Self::LineMisses(_) => f.write_str(
                "a NURBS face's or slanted torus face's votes tie and the line through the \
                 reference point misses it",
            ),
            Self::NearestTies(_) => f.write_str(
                "a face's votes tie and its points nearest the reference line lie on both \
                 sides of the curve",
            ),
        }
    }
}

/// Why [`project_and_trim`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ProjectTrimError {
    /// Refused.
    Refused(ProjectTrimRefusal),
    /// Not answered yet.
    Unsupported(ProjectTrimUnsupported),
    /// The strip's face was not made.
    Strip(MakeError),
    /// The ruled sweep was not made.
    Ruled(RuledError),
    /// The curve's image across the direction, or the curve moved along it.
    Project(ProjectError),
    /// A foot on a curve's image.
    Curve(CurveError),
    /// The imprint of the sweep.
    Imprint(BooleanError),
    /// A query of the cut body.
    Query(BodyqError),
    /// The removal of the faces.
    Remove(LocalError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped(Stopped),
}

impl ProjectTrimError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Strip(e) => e.kind(),
            Self::Ruled(e) => e.kind(),
            Self::Project(e) => e.kind(),
            Self::Curve(e) => e.kind(),
            Self::Imprint(e) => e.kind(),
            Self::Query(e) => e.kind(),
            Self::Remove(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
        }
    }
}

impl fmt::Display for ProjectTrimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "project and trim: {r}"),
            Self::Unsupported(u) => write!(f, "project and trim: {u}"),
            Self::Strip(e) => write!(f, "project and trim: the sweep strip: {e}"),
            Self::Ruled(e) => write!(f, "project and trim: the ruled sweep: {e}"),
            Self::Project(e) => write!(
                f,
                "project and trim: the curve seen along the direction: {e}"
            ),
            Self::Curve(e) => write!(f, "project and trim: a foot on the curve: {e}"),
            Self::Imprint(e) => write!(f, "project and trim: the imprint: {e}"),
            Self::Query(e) => write!(f, "project and trim: {e}"),
            Self::Remove(e) => write!(f, "project and trim: the removal: {e}"),
            Self::Exhausted(e) => write!(f, "project and trim: {e}"),
            Self::Stopped(e) => write!(f, "project and trim: {e}"),
        }
    }
}

impl core::error::Error for ProjectTrimError {}

impl From<ProjectTrimRefusal> for ProjectTrimError {
    fn from(r: ProjectTrimRefusal) -> Self {
        Self::Refused(r)
    }
}

impl From<CurveError> for ProjectTrimError {
    fn from(e: CurveError) -> Self {
        Self::Curve(e)
    }
}

impl From<BodyqError> for ProjectTrimError {
    fn from(e: BodyqError) -> Self {
        Self::Query(e)
    }
}

impl From<Exhausted> for ProjectTrimError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for ProjectTrimError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

/// `body` cut where `curve` over `extent`, swept along `along`, crosses it, and unless
/// [`ProjectTrim::Split`] the faces on one side of the sweep taken away as `trim` and the
/// `reference` point pick (module docs). Built in `body.edit()` by the imprint and the
/// removal.
///
/// # Errors
///
/// - [`ProjectTrimRefusal`]: a direction of no length, numbers not finite, a curve along the
///   direction, a body with no face, or (unless splitting) a reference point whose side is
///   open.
/// - [`ProjectTrimUnsupported`]: a closed curve whose sweep is not a quadric strip, or a tie
///   on a face other than a plane that the reference line misses.
/// - The sweep's, the imprint's, the queries' and the removal's own errors, each wrapped
///   (the removal refuses taking every face away), and exhaustion and the stop.
pub fn project_and_trim(
    body: &Brep,
    curve: &Curve,
    extent: Extent1d,
    along: Vec3,
    reference: Point3,
    trim: ProjectTrim,
    cx: &mut Cx<'_>,
) -> Result<ProjectTrimmed, ProjectTrimError> {
    let Some(dir) = along.normalized() else {
        return Err(ProjectTrimRefusal::Direction.into());
    };
    if !reference.is_finite() {
        return Err(ProjectTrimRefusal::NotFinite.into());
    }
    let mut budget = cx.budget();
    let stop = cx.stop;
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    // Seen along the direction first: a curve along it has no sweep.
    let seen = Seen::new(curve, extent, dir, res)?;
    let hull = sweep_hull(body, curve, extent)?;
    let sheet = sweep_sheet(curve, extent, dir, &hull, cx)?;
    let cut = imprint(body, &sheet, Imprint::Edges, cx).map_err(ProjectTrimError::Imprint)?;
    budget.charge(cut.report.work)?;
    if trim == ProjectTrim::Split {
        return Ok(ProjectTrimmed {
            done: Done::new(cut.body, cut.changes, Report::empty(budget.used())),
            removed: Vec::new(),
        });
    }
    let tool = Operand::from_raw(1);
    let swept: BTreeSet<EdgeId> = cut
        .changes
        .edges
        .created
        .iter()
        .filter(|(_, o)| {
            o.iter()
                .any(|o| matches!(o, Origin::Operand(k, _) if *k == tool))
        })
        .map(|&(e, _)| e)
        .collect();
    let removed = faces_to_delete(
        &cut.body,
        &seen,
        dir,
        reference,
        trim,
        &swept,
        zone,
        &mut budget,
        stop,
    )?;
    if removed.is_empty() {
        return Ok(ProjectTrimmed {
            done: Done::new(cut.body, cut.changes, Report::empty(budget.used())),
            removed,
        });
    }
    let gone = remove_faces(&cut.body, &removed, cx).map_err(ProjectTrimError::Remove)?;
    budget.charge(gone.done.report.work)?;
    let Done {
        body: out,
        changes: step,
        ..
    } = gone.done;
    let changes = cut.changes.then(step, &out, |o| o);
    Ok(ProjectTrimmed {
        done: Done::new(out, changes, Report::empty(budget.used())),
        removed,
    })
}

/// The hull of the body's box and the curve's over `extent`.
fn sweep_hull(body: &Brep, curve: &Curve, extent: Extent1d) -> Result<Extent3d, ProjectTrimError> {
    let bx = body.bounding_box().ok_or(ProjectTrimRefusal::Empty)?;
    let p = curve.enclose_over(extent.min(), extent.max());
    let cb = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
        .ok_or(ProjectTrimRefusal::NotFinite)?;
    Ok(bx.union(cb))
}

/// The curve's sweep along `dir` as a one-face sheet that passes `hull` both ways (module
/// docs, step 1).
fn sweep_sheet(
    curve: &Curve,
    extent: Extent1d,
    dir: UnitVec3,
    hull: &Extent3d,
    cx: &mut Cx<'_>,
) -> Result<Brep, ProjectTrimError> {
    let start = curve.point(extent.min());
    // Every point of the hull is nearer than this to every point of the curve.
    let far = reach_past(hull, start);
    if let Some(Swept { surface, u, v }) = exact_strip(curve, extent, dir) {
        let both = Extent1d::new(-far, far).ok_or(ProjectTrimRefusal::NotFinite)?;
        let (u, v) = (u.unwrap_or(both), v.unwrap_or(both));
        let uv =
            Extent2d::from_corners(Point2::new(u.min(), v.min()), Point2::new(u.max(), v.max()))
                .ok_or(ProjectTrimRefusal::NotFinite)?;
        let made = face(&surface, &Bound::Box(uv), cx).map_err(ProjectTrimError::Strip)?;
        return Ok(made.body);
    }
    if closes(start, curve.point(extent.max())) {
        return Err(ProjectTrimError::Unsupported(
            ProjectTrimUnsupported::ClosedSweep,
        ));
    }
    let moved = |by: f64| -> Result<RuledSide, ProjectTrimError> {
        let (c, shift) = curve
            .transformed(&Affine::translation(dir.as_vec() * by))
            .map_err(ProjectTrimError::Curve)?;
        let e = shift.extent(extent).ok_or(ProjectTrimRefusal::NotFinite)?;
        Ok(RuledSide::new(c, e))
    };
    let made =
        ruled(&moved(-far)?, &moved(far)?, Join::Same, cx).map_err(ProjectTrimError::Ruled)?;
    Ok(made.body)
}

/// The faces of the cut body on the side `trim` takes away (the pin's `faces_to_delete`),
/// ascending.
#[allow(clippy::too_many_arguments)]
fn faces_to_delete(
    body: &Brep,
    seen: &Seen,
    dir: UnitVec3,
    reference: Point3,
    trim: ProjectTrim,
    swept: &BTreeSet<EdgeId>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, ProjectTrimError> {
    // The side the reference point is on.
    let delete_right = seen
        .side(reference, zone, budget, stop)?
        .ok_or(ProjectTrimRefusal::ReferenceOpen)?;
    let mut out = Vec::new();
    for f in body.faces() {
        stop.check()?;
        let mut vertices = Vec::new();
        let mut edges = Vec::new();
        for lp in f.loops() {
            for u in lp.uses() {
                let v = u.start();
                if !vertices
                    .iter()
                    .any(|w: &scx_brep::Vertex<'_>| w.id() == v.id())
                {
                    vertices.push(v);
                }
                let e = u.edge();
                if !edges.iter().any(|g: &scx_brep::Edge<'_>| g.id() == e.id()) {
                    edges.push(e);
                }
            }
        }
        let (mut right, mut left) = (0_usize, 0_usize);
        for v in &vertices {
            match seen.side(v.point(), zone, budget, stop)? {
                Some(true) => right += 1,
                Some(false) => left += 1,
                None => {}
            }
        }
        if right == 0 && left == 0 {
            // The mid-parameter of each edge.
            for e in &edges {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let p = curve.point(interval.mid());
                match seen.side(p, zone, budget, stop)? {
                    Some(true) => right += 1,
                    Some(false) => left += 1,
                    None => {}
                }
            }
        }
        let mut face_right = right >= left;
        // (the pin's #13697, WR-781) A face the cut ends inside, or with votes on both
        // sides, is not cut in two: it is judged like a tie, by the reference line.
        let uncut = (right > 0 && left > 0) || ends_inside(f, swept);
        if right == left || uncut {
            let hits = face_line_hits(body, f.id(), reference, dir.as_vec(), budget, stop)?;
            let near = match hits.first() {
                Some(h) => vec![h.point],
                None => nearest_on_face(body, f, seen, reference, zone, budget, stop)?,
            };
            // Points tied as nearest decide together: on one side, or all under the curve.
            let mut side = None;
            for p in near {
                let s = seen.side(p, zone, budget, stop)?;
                match side {
                    None => side = Some(s),
                    Some(t) if t == s => {}
                    Some(_) => {
                        return Err(ProjectTrimError::Unsupported(
                            ProjectTrimUnsupported::NearestTies(f.id()),
                        ));
                    }
                }
            }
            face_right = match side.flatten() {
                Some(s) => s,
                // The face's nearest point is under the curve: the face is on the other
                // side from the reference point (the pin's reading).
                None => !delete_right,
            };
        }
        let goes = match trim {
            ProjectTrim::Split => false,
            ProjectTrim::KeepPoint => delete_right != face_right,
            ProjectTrim::DeletePoint => delete_right == face_right,
        };
        if goes {
            out.push(f.id());
        }
    }
    out.sort_unstable();
    Ok(out)
}

/// Whether the cut ends inside face `f`: an edge of the sweep is used twice by one of its
/// loops (the pin's `ends_inside`, not upstream, #13697 WR-781).
fn ends_inside(f: scx_brep::Face<'_>, swept: &BTreeSet<EdgeId>) -> bool {
    f.loops().any(|lp| {
        let mut seen: Vec<EdgeId> = Vec::new();
        lp.uses().any(|u| {
            let e = u.edge().id();
            if !swept.contains(&e) {
                return false;
            }
            if seen.contains(&e) {
                return true;
            }
            seen.push(e);
            false
        })
    })
}

/// The points of face `f` nearest the line through `reference` along the direction, which
/// misses it (the pin minimises the distance from the face to that line): those within the
/// coincidence `zone` of the least distance, as the direction sees it.
///
/// Seen along the direction the line is the point `q`, and the face's image is a region not
/// holding it, so the nearest point of the image is on its boundary: on the image of an edge,
/// or on a fold, where the surface turns square to the direction (its silhouette). The
/// candidates are the foot of `q` on each edge's image and on each fold's: a cylinder's two
/// rulings and a cone's, square to the direction, and the sphere's great circle square to it
/// (its point towards `q`), each kept where it is on the face. A cylinder along the direction
/// and a cone whose nappe the direction runs inside fold nowhere but at the apex, which is a
/// collapsed edge of any face holding it; a sphere about the line folds at its farthest from
/// it. A torus's folds are circles seen along its axis or square to it ([`torus_fold_feet`]);
/// a torus seen at a slant, or a NURBS face, is [`ProjectTrimUnsupported::LineMisses`].
fn nearest_on_face(
    body: &Brep,
    f: scx_brep::Face<'_>,
    seen: &Seen,
    reference: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, ProjectTrimError> {
    let misses = || ProjectTrimError::Unsupported(ProjectTrimUnsupported::LineMisses(f.id()));
    let folds = fold_feet(f.surface(), seen.dir.as_vec(), reference, zone).ok_or_else(misses)?;
    let q = seen.across(reference);
    let mut found: Vec<(f64, Point3)> = Vec::new();
    for p in folds {
        if face_contains(body, f.id(), p, budget, stop)? {
            found.push((seen.across(p).distance(q), p));
        }
    }
    for lp in f.loops() {
        for u in lp.uses() {
            let e = u.edge();
            match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    match project_curve(curve, *interval, &seen.plane, seen.dir, seen.res) {
                        Ok(images) => {
                            for im in images {
                                let foot =
                                    im.curve.invert_within(q, Some(&im.extent), budget, stop)?;
                                let ft = foot.foot();
                                found.push((ft.distance, ft.point));
                            }
                        }
                        // An edge along the direction is seen as its start.
                        Err(ProjectError::Flattened) => {
                            let p = seen.across(u.start().point());
                            found.push((p.distance(q), p));
                        }
                        Err(e) => return Err(ProjectTrimError::Project(e)),
                    }
                }
                EdgeShape::Collapsed => {
                    let p = seen.across(u.start().point());
                    found.push((p.distance(q), p));
                }
            }
        }
    }
    let least = found
        .iter()
        .map(|&(d, _)| d)
        .min_by(f64::total_cmp)
        .ok_or_else(misses)?;
    Ok(found
        .into_iter()
        .filter(|&(d, _)| d <= least + zone)
        .map(|(_, p)| p)
        .collect())
}

/// The feet of the line through `reference` along unit `d` on the folds of `surface` seen
/// along `d` (see [`nearest_on_face`]): points of the surface, on or off a face of it. `None`
/// for a surface whose folds are not read here (a torus seen at a slant, a NURBS surface).
fn fold_feet(surface: &Surface, d: Vec3, reference: Point3, zone: f64) -> Option<Vec<Point3>> {
    let mut out = Vec::new();
    match surface {
        Surface::Plane(_) => {}
        Surface::Cylinder(c) => {
            let (o, r) = (c.frame().origin(), c.radius().mm());
            let a = *c.frame().z();
            // The rulings whose normal is square to the direction.
            if let Some(m) = a.cross(d).normalized() {
                let m = m.as_vec();
                out.extend(ruling_foot(o + m * r, a, reference, d));
                out.extend(ruling_foot(o - m * r, a, reference, d));
            }
        }
        Surface::Sphere(s) => {
            let c = s.frame().origin();
            let e = c - reference;
            if let Some(u) = (e - d * e.dot(d)).normalized() {
                out.push(c - u.as_vec() * s.radius().mm());
            }
        }
        Surface::Cone(k) => {
            // S(u, v) = O + (r + k v) D(u) + v Z: the normal along the ruling at D is
            // square to D' and to k D + Z, so along D - k Z, and square to the direction
            // where D . d = k (Z . d).
            let fr = k.frame();
            let z = *fr.z() * k.sense().sign();
            let (x, y) = (*fr.x(), *fr.y());
            let (dx, dy, dz) = (d.dot(x), d.dot(y), d.dot(z));
            let across = (dx * dx + dy * dy).sqrt();
            if across > 0.0 {
                let cos = k.slope() * dz / across;
                if cos.abs() <= 1.0 {
                    let sin = (1.0 - cos * cos).sqrt();
                    let e1 = (x * dx + y * dy) / across;
                    let e2 = (y * dx - x * dy) / across;
                    let apex = k.pole().point;
                    for s in [sin, -sin] {
                        let w = (e1 * cos + e2 * s) * k.slope() + z;
                        out.extend(ruling_foot(apex, w, reference, d));
                    }
                }
            }
        }
        Surface::Torus(t) => out = torus_fold_feet(t, d, reference, zone)?,
        _ => return None,
    }
    Some(out)
}

/// [`fold_feet`] on a torus, where its folds are circles: seen along its axis, or square to
/// it, within the zone over the torus's reach (row PF2965). With `n = cos v D(u) + sin v Z`
/// the normal at `(u, v)`, a fold is where `n . d = 0`:
///
/// - along the axis, `sin v = 0`: the outer and inner equators, circles of radius `R + r`
///   and `R - r` (a torus is a ring, `R > r`) about the axis in the plane `z = 0`, each
///   seen as itself; the foot of the line is the circle's point towards it;
/// - square to the axis, `cos v = 0` or `D(u) . d = 0`: the top and bottom circles, radius
///   `R` at `z = +-r`, each seen edge-on as the segment `[-R, R]` across the direction at its
///   height, whose foot `s` is the nearest of that segment and lifts to the two points of the
///   circle at `s` across (one where `s = +-R`); and the two meridian circles in the plane
///   through the axis square to the direction, about `+-R` across it, each seen as itself.
///
/// A slant between the two folds along a curve of no closed form: `None`.
fn torus_fold_feet(t: &Torus, d: Vec3, reference: Point3, zone: f64) -> Option<Vec<Point3>> {
    let fr = t.frame();
    let (o, z) = (fr.origin(), *fr.z());
    let (big, r) = (t.major().mm(), t.minor().mm());
    let reach = big + r;
    let e = reference - o;
    let along = d.dot(z);
    let flat = e - z * e.dot(z);
    let mut out = Vec::new();
    if (d - z * along).length() * reach <= zone {
        // Along the axis: the equators, each towards the line.
        let toward = flat.normalized()?.as_vec();
        out.push(o + toward * (big + r));
        out.push(o + toward * (big - r));
        return Some(out);
    }
    if along.abs() * reach > zone {
        return None;
    }
    // Square to the axis: `m` across the direction, `w` along it, both square to the axis.
    let m = z.cross(d).normalized()?.as_vec();
    let w = m.cross(z);
    let (across, up) = (e.dot(m), e.dot(z));
    // The top and bottom circles, seen as the segment [-R, R] across at height +-r.
    let s = across.clamp(-big, big);
    let c = s / big;
    let back = (1.0 - c * c).max(0.0).sqrt();
    for h in [r, -r] {
        let base = o + z * h + m * s;
        out.push(base + w * (big * back));
        if back > 0.0 {
            out.push(base - w * (big * back));
        }
    }
    // The meridian circles about +-R across, each seen as itself: towards the line.
    for side in [big, -big] {
        let (du, dz) = (across - side, up);
        let len = scx_num::fmath::hypot(du, dz);
        if len > 0.0 {
            out.push(o + m * (side + du * r / len) + z * (dz * r / len));
        }
    }
    Some(out)
}

/// The point of the line through `p` along `w` nearest the line through `reference` along
/// unit `d`; `None` where the two run together.
fn ruling_foot(p: Point3, w: Vec3, reference: Point3, d: Vec3) -> Option<Point3> {
    let ws = w - d * w.dot(d);
    let ww = ws.dot(ws);
    let e = p - reference;
    let t = -(e - d * e.dot(d)).dot(ws) / ww;
    let foot = p + w * t;
    (ww > 0.0 && foot.is_finite()).then_some(foot)
}

/// The curve as the direction sees it: its exact image on the plane square to the direction
/// through its start, over the image of its extent.
struct Seen {
    image: Curve,
    extent: Extent1d,
    closed: bool,
    dir: UnitVec3,
    origin: Point3,
    plane: Surface,
    res: scx_num::units::Resolution,
}

impl Seen {
    fn new(
        curve: &Curve,
        extent: Extent1d,
        dir: UnitVec3,
        res: scx_num::units::Resolution,
    ) -> Result<Self, ProjectTrimError> {
        let origin = curve.point(extent.min());
        if !(origin.is_finite() && curve.point(extent.max()).is_finite()) {
            return Err(ProjectTrimRefusal::NotFinite.into());
        }
        let d = dir.as_vec();
        // The coordinate axis least along the direction, for the plane's x.
        let hint = [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .min_by(|a, b| a.dot(d).abs().total_cmp(&b.dot(d).abs()))
            .unwrap_or(Vec3::X);
        let frame = Frame::new(origin, d, hint).ok_or(ProjectTrimRefusal::Direction)?;
        let plane = Surface::Plane(Plane::new(frame));
        let images = project_curve(curve, extent, &plane, dir, res).map_err(|e| match e {
            ProjectError::Flattened => {
                ProjectTrimError::Refused(ProjectTrimRefusal::AlongDirection)
            }
            e => ProjectTrimError::Project(e),
        })?;
        // A plane's image is one piece.
        let [image] = <[_; 1]>::try_from(images)
            .map_err(|_| ProjectTrimError::Refused(ProjectTrimRefusal::AlongDirection))?;
        let closed = closes(
            image.curve.point(image.extent.min()),
            image.curve.point(image.extent.max()),
        );
        Ok(Self {
            image: image.curve,
            extent: image.extent,
            closed,
            dir,
            origin,
            plane,
            res,
        })
    }

    /// `p` moved along the direction onto the plane.
    fn across(&self, p: Point3) -> Point3 {
        let d = self.dir.as_vec();
        p - d * (p - self.origin).dot(d)
    }

    /// Whether `p` is right of the curve as the direction sees it: `None` where its side is
    /// open (module docs).
    fn side(
        &self,
        p: Point3,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, ProjectTrimError> {
        let q = self.across(p);
        let inv = self
            .image
            .invert_within(q, Some(&self.extent), budget, stop)?;
        let foot = inv.foot();
        let vec = q - foot.point;
        // On the curve.
        if vec.length() <= zone {
            return Ok(None);
        }
        let (lo, hi) = (self.extent.min(), self.extent.max());
        let approach = if foot.at >= hi {
            Approach::Below
        } else {
            Approach::Above
        };
        let Some(tan) = self.image.tangent_dir(foot.at, approach) else {
            return Ok(None);
        };
        let tan = tan.as_vec();
        // (the pin's #13658) Off an end of an open curve, not beside it.
        let at_end = foot.at <= lo || foot.at >= hi;
        if at_end && !self.closed && vec.dot(tan) != 0.0 {
            return Ok(None);
        }
        let side = tan.cross(vec);
        if side == Vec3::ZERO {
            return Ok(None);
        }
        Ok(Some(side.dot(self.dir.as_vec()) <= 0.0))
    }
}

#[cfg(test)]
mod tests {
    use scx_num::fmath::hypot;
    use scx_num::frame::Sense;
    use scx_num::units::Length;

    use super::*;

    fn torus(z: Vec3) -> Torus {
        let f = Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap_or_else(|| unreachable!());
        Torus::new(
            f,
            Length::from_mm(5.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap_or_else(|_| unreachable!())
    }

    fn near(got: &[Point3], want: Point3) -> bool {
        got.iter().any(|p| (*p - want).length() <= 1e-12)
    }

    /// Square to the axis: the meridian about -R across, towards the line through
    /// (-12, ., 1), is at -5 - 2 (7, 1) / sqrt 50 across and 2 / sqrt 50 = 0.283 up (the
    /// umbrella-scan case of PF2965); the top and bottom circles' feet at the segment's end.
    #[test]
    fn square_to_the_axis_the_folds_are_the_meridians_and_the_top_and_bottom() {
        let t = torus(Vec3::Z);
        let d = Vec3::new(0.0, -1.0, 0.0);
        let got = torus_fold_feet(&t, d, Point3::new(-12.0, 20.0, 1.0), 1e-5).unwrap_or_default();
        let k = 2.0 / 50f64.sqrt();
        assert!(near(&got, Point3::new(-5.0 - 7.0 * k, 0.0, k)), "{got:?}");
        assert!(near(&got, Point3::new(-5.0, 0.0, 2.0)), "{got:?}");
        assert!(near(&got, Point3::new(-5.0, 0.0, -2.0)), "{got:?}");
        for p in &got {
            let off = (hypot(hypot(p.x, p.y) - 5.0, p.z) - 2.0).abs();
            assert!(off <= 1e-12, "{p:?} off the torus by {off}");
        }
    }

    /// Along the axis: the outer and inner equators towards the line; at a slant, no closed
    /// form.
    #[test]
    fn along_the_axis_the_folds_are_the_equators_and_a_slant_has_none() {
        let t = torus(Vec3::Z);
        let r = Point3::new(3.0, 4.0, 9.0);
        let got = torus_fold_feet(&t, Vec3::Z, r, 1e-5).unwrap_or_default();
        assert_eq!(got.len(), 2);
        assert!(near(&got, Point3::new(4.2, 5.6, 0.0)), "{got:?}");
        assert!(near(&got, Point3::new(1.8, 2.4, 0.0)), "{got:?}");
        let slant = Vec3::new(0.0, 0.6, 0.8);
        assert_eq!(torus_fold_feet(&t, slant, r, 1e-5), None);
    }
}
