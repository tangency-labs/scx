// Written for solidcorex. Apache-2.0.
//! The thicken (research 80 §6e, row `OF5`; research 74 §91, row `CO11`): [`thicken`]
//! makes a sheet into a solid of one thickness.
//!
//! **Built:** a connected, orientable sheet of any number of faces on any surface
//! `offset_surfaces` offsets. The faces' natural normals are made one side ("up") by
//! turning each face to agree with its neighbour across every edge two faces share; `Out`
//! is up as the lowest face's natural normal reads it. The solid is the sheet swept along
//! up between two heights, built as two layers and the walls between them:
//!
//! - each layer's faces are the sheet's faces offset (in closed form for the analytic
//!   kinds, a certified fit otherwise);
//! - an edge where two faces meet smoothly (or a seam) is the image of the edge on the
//!   offset; an edge where they meet at an angle (a crease) is the line where the two
//!   offset planes meet ([`Join::Extend`]), or, between faces not both planes, the closed-form
//!   curve (a line, circle or ellipse) where their offsets meet (row `PF1049`), its ends on
//!   the wall plane at the rim or on a third face's offset plane;
//! - a face on a spline (a NURBS or procedural surface) is put on its offset's certified net,
//!   and its edges on the net's iso curves where they lie on iso lines of the face, a rim off
//!   them on the net at its pcurve (exact on a line, else a certified fit; row `PF718`)
//!   (`crate::spline_rim`);
//! - each rim edge has a wall, the surface its face's normal sweeps along it: a plane on a
//!   line, and on a circle a cylinder (normal parallel to the axis), a plane (normal
//!   radial) or a cone (between). On a spline face's rim it is a plane where the rim and its
//!   normals are in one, else the ruled surface between the rim's two images. Consecutive
//!   rim edges whose walls are one plane share one wall face, so a bracket's side is one face
//!   across its crease.
//!
//! A closed sheet (no rim) bounds a void: the inner layer faces a cavity. The records carry
//! their lineage: the new layer's records are [`Origin::Offset`] of the sheet's, each wall
//! [`Origin::Edge`] of its first rim edge and each edge between the layers
//! [`Origin::Vertex`] of its vertex. [`Thicken::Both`] moves the sheet's own records to the
//! low layer (modified, not created).
//!
//! Spline faces may be on several surfaces, or beside faces of other kinds (row `PF715`): each
//! surface's faces are proved clear of themselves swept (`crate::sweep`) and the built solid is
//! checked for faces crossing, as any sheet not on one surface is. A crease between a spline
//! face and another is met on their nets by the general intersector, its image's pcurves
//! fitted.
//!
//! **Not built** (research 74 §91 Open): a crease whose offsets meet past a spline face's
//! net (the convex side of a crease beside a spline face: the net is not extended); a spline
//! face's smooth edge or seam off its iso lines; a crease sharp over part of its length only
//! (the hood corner's, smooth at its ends);
//! a crease ending at a vertex that is not met by a plane, or a closed crease met by more than
//! smooth edges (one met only by its faces' seams, as round a ring of polygonal section, ends
//! where a seam's image crosses its image, row `PF2720`); [`Join::Round`]; a layer whose topology changes
//! (a face collapsing, an edge turning back) is refused, not trimmed, except for a sheet
//! of revolution, which is read in a meridian half-plane instead
//! (`thick_section`: a bend thickened toward its centre past its radius).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, record_owed};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, Fin, Given,
    LoopRecord, Origin, RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cone, Cylinder, Plane, Surface, WholeBox};

use crate::error::{
    JoinWhy, OffsetDefect, OffsetError, OffsetFacesError, OffsetUnsupported, SheetWhy,
};
use crate::join::{Join, gate, gate_except};
use crate::sheets::certified_image;
use crate::spline_rim::{self, Image, Place, WallEdges, is_spline};
use crate::stations::{Far, sampled_record, station_meet};
use crate::surface::{clamped, fold_on, offset_over};
use crate::sweep;

/// Which way, and how far, a sheet is thickened: along its up side (`Out`: the lowest
/// face's natural normal, the other faces turned to agree), against it (`In`), or both.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Thicken {
    /// The solid on the natural normal's side of the sheet, this thick.
    Out(Length),
    /// The solid on the other side, this thick.
    In(Length),
    /// The solid on the side of the sheet that `point` is on (read at the sheet's point
    /// nearest it), this thick. The side is named by a place, not by the surface's natural
    /// normal, so the result moves with the sheet: a mirror turns the natural normal to the
    /// image of the old back side (a sheet records no side of its own), but the image of
    /// `point` is on the image of the side.
    Toward {
        /// A point off the sheet's plane, by more than the resolution.
        point: Point3,
        /// The thickness.
        thickness: Length,
    },
    /// The solid on both sides: `out` along the natural normal, `inside` against it.
    Both {
        /// The part along the natural normal.
        out: Length,
        /// The part against it.
        inside: Length,
    },
}

impl Thicken {
    /// The solid's span along the natural normal, from the sheet: `[low, high]`, mm.
    fn span(self) -> [f64; 2] {
        match self {
            Self::Out(t) => [0.0, t.mm()],
            Self::In(t) => [-t.mm(), 0.0],
            // The side is read at the sheet; the span is the thickness on the up side.
            Self::Toward { thickness, .. } => [0.0, thickness.mm()],
            Self::Both { out, inside } => [-inside.mm(), out.mm()],
        }
    }

    /// The parts as given, each of which must be finite and not negative.
    fn parts(self) -> [f64; 2] {
        match self {
            Self::Out(t) | Self::In(t) | Self::Toward { thickness: t, .. } => [t.mm(), t.mm()],
            Self::Both { out, inside } => [out.mm(), inside.mm()],
        }
    }
}

/// The result kind of [`thicken`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Thickened {}

/// The sheet's one face and its plane's natural normal: a body of no solid, one face on a
/// plane, every edge a line or a circle used once.
pub(crate) fn one_plane(body: &Brep) -> Result<(FaceId, Vec3), OffsetError> {
    if body.regions().any(scx_brep::Region::is_solid) {
        return Err(OffsetError::NotSheet);
    }
    let count = body.faces().len();
    let face = match body.faces().next() {
        Some(f) if count == 1 => f,
        _ => return Err(sheet(SheetWhy::Faces { count })),
    };
    let Surface::Plane(pl) = face.surface() else {
        return Err(sheet(SheetWhy::NotPlane { face: face.id() }));
    };
    for edge in body.edges() {
        let kind = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_) | Curve::Circle(_),
                ..
            }
        );
        if !kind || edge.fins().len() != 1 {
            return Err(sheet(SheetWhy::Edge { edge: edge.id() }));
        }
    }
    Ok((face.id(), pl.frame().z().as_vec()))
}

fn sheet(why: SheetWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Sheet(why))
}

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// One layer of the sheet moved, or (a face collapsing in a sheet of revolution) the whole
/// thickened solid read from its meridian.
enum Moved {
    Layer(Layer),
    Whole(Box<Done<Thickened>>),
}

/// `sheet` made a solid `how` thick (module docs). `join` is how the offsets of two faces
/// meet across a sharp edge of the sheet: [`Join::Extend`] extends them until they meet;
/// [`Join::Round`] is refused.
///
/// The work in the report is one unit per record written (the sheet's own records, moved
/// back for [`Thicken::Both`], are not counted).
///
/// # Errors
///
/// - [`OffsetError::Thickness`] for a part not finite or negative, a total within the
///   resolution of zero, or a total within the section tolerance
///   ([`scx_surface::SECTION_TOL`]) where a rim's wall is ruled (its two sides would run
///   together); [`OffsetError::OtherDocument`]; [`OffsetError::NotSheet`] for a
///   body with a solid; [`OffsetError::SideOnPlane`] for a [`Thicken::Toward`] point on
///   the sheet;
/// - [`OffsetError::Faces`] for a face whose offset collapses (a cylinder, sphere or tube
///   thickened past its radius, a cone past its apex), unless the sheet is one of
///   revolution whose thickened meridian is one region off the axis (built from that), and
///   for a NURBS face whose offset is proved to fold on the face ([`Part::Fold`](crate::Part::Fold),
///   the pin's fold test, row `PF2686`);
/// - [`OffsetError::Unsupported`]: [`SheetWhy`] for a sheet not built, [`Join::Round`],
///   [`OffsetUnsupported::TopologyChanges`] where the thickened faces cross, an edge of the
///   offset turns back, or a spline sheet is not proved clear of itself (it folds, it meets
///   itself, or it comes within a few hundredths of doing so);
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`], [`OffsetError::Defect`].
pub fn thicken(
    sheet_body: &Brep,
    how: Thicken,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let [low, high] = how.span();
    for p in how.parts() {
        if !p.is_finite() || p < 0.0 {
            return Err(OffsetError::Thickness { value: p });
        }
    }
    if high - low <= sheet_body.resolution().zone().mm() {
        return Err(OffsetError::Thickness { value: high - low });
    }
    if sheet_body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if join == Join::Round {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: None,
            why: JoinWhy::Round,
        }));
    }
    if sheet_body.regions().any(scx_brep::Region::is_solid) {
        return Err(OffsetError::NotSheet);
    }
    let mut budget = cx.budget();
    let stop = cx.stop;
    let mark = cx.scratch.owed_mark();
    let read = Read::of(sheet_body, &mut budget, stop)?;
    let how = read.side(sheet_body, how, &mut budget, stop)?;
    let [lo, hi] = how.span();
    // A ruled rim wall's two sides are the rim and its image, the thickness apart all along:
    // within the health check's section tolerance they run together (`SidesOverlap`), so no
    // such wall passes Full; refused up front, not built (row `PF2769`).
    if hi - lo <= scx_surface::SECTION_TOL
        && read.chains.iter().any(|c| matches!(c.wall, Wall::Ruled))
    {
        return Err(OffsetError::Thickness { value: hi - lo });
    }
    // The sheet's own records hold one layer: the sheet where it is, or (both sides grown)
    // the sheet moved back to `lo`, modified with every id kept.
    let (kept, new) = if lo < 0.0 && hi > 0.0 {
        (lo, hi)
    } else if hi > 0.0 {
        (0.0, hi)
    } else {
        (0.0, lo)
    };
    // The creases met on extended offsets (row `PF1465`), decided up front; their faces'
    // groups are swept over the base extended as far as the farther layer's extension.
    let ended = read.tangent_ended(sheet_body)?;
    let reach = lo.abs().max(hi.abs());
    // A group proved on a fitted net owes the proof on its surface (`Owed::FittedSweep`).
    let mut swept_owed = BTreeSet::new();
    for group in &read.splines {
        let creases: Vec<EdgeId> = ended
            .iter()
            .filter(|(_, pair)| pair.iter().any(|f| group.contains(f)))
            .map(|(&e, _)| e)
            .collect();
        swept_owed.extend(read.sweep(
            sheet_body,
            group,
            [lo, hi],
            (!creases.is_empty()).then_some((reach, creases.as_slice())),
            &mut budget,
            stop,
        )?);
    }
    let mut draft = sheet_body.edit();
    // A face whose offset collapses (a bend thickened toward its centre past its radius):
    // a sheet of revolution is read in its meridian instead (`crate::thick_section`), else
    // the collapse is the refusal.
    let mut layer = |d: f64, budget: &mut Budget| match read.layer(sheet_body, d, budget, stop) {
        Ok(l) => Ok(Moved::Layer(l)),
        Err(e @ OffsetError::Faces(_)) => {
            crate::thick_section::revolved(sheet_body, &read.sigma, [lo, hi], cx)
                .map(|done| Moved::Whole(Box::new(done)))
                .ok_or(e)
        }
        Err(e) => Err(e),
    };
    let kept_layer = if kept == 0.0 {
        Layer::own(sheet_body)
    } else {
        match layer(kept, &mut budget)? {
            Moved::Layer(l) => l,
            Moved::Whole(done) => return Ok(*done),
        }
    };
    let new_layer = match layer(new, &mut budget)? {
        Moved::Layer(l) => l,
        Moved::Whole(done) => return Ok(*done),
    };
    if kept != 0.0 {
        kept_layer.write_over(
            &mut draft,
            sheet_body,
            &read.faces,
            &read.kinds,
            cx,
            &mut budget,
        )?;
    }
    let built = build(
        &mut draft,
        sheet_body,
        &read,
        [&kept_layer, &new_layer],
        [kept, new],
        cx,
        &mut budget,
    )?;
    let work = built.work;
    let (mut made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // A single plane face's prism cannot cross itself and a spline sheet's is proved not to
    // before it is built; any other result is checked for faces passing through each other
    // (a concave fold thickened past its room).
    // perf: on a cylinder sheet with spline rims (row PF2760) the gate's general intersections
    // of the ruled walls are about 2.75e9 instructions of a 2.79e9 thicken (SolidCraft's weld
    // zones); the layers and walls themselves are about 3.4e7.
    if !read.single_plane && !read.one_surface {
        let decided = read.decided(&ended, &built, kept != 0.0, cx)?;
        if decided.is_empty() {
            gate(&made, cx)?;
        } else {
            gate_except(&made, &decided, cx)?;
        }
    }
    let mut report = Report::empty(work);
    // A crease image taken by a sampled method (the pin's span test, `traced_meet`, or the
    // station meet) owes its bound, each by its own kind.
    let owed: BTreeSet<Owed> = [&kept_layer, &new_layer]
        .iter()
        .flat_map(|l| l.records.values())
        .filter_map(|r| match r.basis {
            Basis::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    for o in owed.into_iter().chain(swept_owed) {
        cx.scratch.owe(o, None);
    }
    if let Some(warnings) = record_owed(&mut made, cx.scratch, mark) {
        report.warnings.extend(warnings);
    }
    Ok(Done::new(made, changes, report))
}

/// Two unit vectors are one direction (a smooth join, one normal at a vertex).
const SAME: f64 = 1e-8;

fn same_dir(a: Vec3, b: Vec3) -> bool {
    (a - b).length() <= SAME
}

/// How an edge of the sheet is thickened.
#[derive(Debug, Clone, Copy)]
enum Kind {
    /// A pole: collapsed in every layer.
    Collapsed,
    /// On the rim: the face's, with a wall.
    Rim(FaceId),
    /// Between faces (or a seam) whose normals agree along it: its image on the first
    /// face's offset.
    Smooth(FaceId),
    /// Between two faces whose normals differ along it: the meet of their offsets.
    Crease([FaceId; 2]),
}

/// A rim edge travelled with the solid's up side on its left: along its face's loop when
/// the face's natural normal is up, else against it.
#[derive(Debug, Clone, Copy)]
struct Rim {
    edge: EdgeId,
    travel: Sense,
    from: VertexId,
    to: VertexId,
}

/// How a wall's run of rim edges closes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ends {
    /// Between two up edges, at its first edge's start and last edge's end.
    Open,
    /// Round a whole rim loop on a periodic wall: one up edge, its seam.
    Seam,
    /// Round a whole rim loop on a plane: a ring of two loops, no up edge.
    Ring,
}

/// The surface of a wall.
#[derive(Debug, Clone)]
enum Wall {
    /// Known from the sheet.
    On(Surface),
    /// Ruled between its one rim edge's images on the two layers.
    Ruled,
    /// The procedural extrusion of its one rim edge's curve along `along`, a unit vector (the
    /// plane face's up direction or its opposite, whichever puts the front away from the
    /// material), over the layers' heights: an ellipse rim on a plane (row `PF3013`).
    Extruded {
        /// The direction the curve is slid along.
        along: Vec3,
        /// The extrusion's `v` at the layer at height `h` is `rate h`: `1` along up, `-1`
        /// against it.
        rate: f64,
    },
}

/// One wall face: a run of rim edges whose walls are one surface.
#[derive(Debug, Clone)]
struct Chain {
    uses: Vec<Rim>,
    wall: Wall,
    ends: Ends,
}

impl Chain {
    fn first(&self) -> Result<Rim, OffsetError> {
        self.uses.first().copied().ok_or_else(defect)
    }

    fn last(&self) -> Result<Rim, OffsetError> {
        self.uses.last().copied().ok_or_else(defect)
    }
}

/// What the thicken reads off the sheet, the same for every layer.
struct Read {
    faces: Vec<FaceId>,
    /// `+1` where the face's natural normal is up, `-1` where it is down.
    sigma: BTreeMap<FaceId, f64>,
    /// The up direction at each vertex on each face round it.
    ups: BTreeMap<VertexId, Vec<(FaceId, Vec3)>>,
    kinds: BTreeMap<EdgeId, Kind>,
    /// The edges whose image is on a spline face's net, each with its place (an iso line or
    /// its pcurve) on the face its kind names.
    places: BTreeMap<EdgeId, Place>,
    chains: Vec<Chain>,
    /// The wall plane through a rim vertex where sharp edges end inside one wall.
    walls_at: BTreeMap<VertexId, Surface>,
    single_plane: bool,
    /// The spline faces, one group per surface (row `PF715`: the pin's shell executive
    /// thickens a sheet of spline faces on several surfaces, or beside other kinds).
    splines: Vec<Vec<FaceId>>,
    /// Every face is on one spline surface: its sweep, proved one to one, leaves no pair of
    /// faces to check for crossing.
    one_surface: bool,
}

/// One layer of the solid: the sheet's records moved to a height along the up side.
struct Layer {
    faces: BTreeMap<FaceId, Surface>,
    edges: BTreeMap<EdgeId, EdgeShape>,
    points: BTreeMap<VertexId, Point3>,
    /// The recorded gap of each edge whose image on its spline face's net is fitted, for its
    /// use there (the pcurve is the source's).
    bounds: BTreeMap<EdgeId, Arc<Recorded>>,
    /// The record of each crease image traced and taken by the pin's sampled span test
    /// ([`traced_meet`]), for its edge.
    records: BTreeMap<EdgeId, Arc<Recorded>>,
}

fn sigma_of(sigma: &BTreeMap<FaceId, f64>, f: FaceId) -> Result<f64, OffsetError> {
    sigma.get(&f).copied().ok_or_else(defect)
}

/// The natural normal of `s` at its point nearest `p`.
fn normal_at(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, OffsetError> {
    let foot = s
        .invert(p, None, None, budget, stop)
        .map_err(|_| defect())?;
    let uv = foot.foot().at;
    s.normal(uv, [Approach::Above; 2])
        .map(scx_num::vector3d::UnitVec3::as_vec)
        .ok_or_else(defect)
}

/// Whether `p` lies on `s` within `zone`.
fn on(s: &Surface, p: Point3, zone: f64, budget: &mut Budget, stop: &Stop) -> bool {
    s.invert(p, None, None, budget, stop)
        .is_ok_and(|i| i.foot().distance <= zone)
}

/// The one up direction of `round`, where every face agrees.
fn one_up(round: &[(FaceId, Vec3)]) -> Option<Vec3> {
    let (_, first) = round.first()?;
    round
        .iter()
        .all(|(_, u)| same_dir(*u, *first))
        .then_some(*first)
}

/// Whether the face is smooth across its seam `e`: its normals at the seam's two uses agree
/// at three points along it.
fn smooth_seam(e: scx_brep::Edge<'_>, interval: Extent1d) -> bool {
    (0..3).all(|k| {
        let t = interval.min() + interval.length() * f64::from(k) / 2.0;
        let mut first: Option<Vec3> = None;
        e.uses().all(|u| {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return false;
            };
            let n = u
                .face()
                .surface()
                .normal(curve.point(t), [Approach::Above; 2]);
            n.is_some_and(|n| same_dir(*first.get_or_insert(n.as_vec()), n.as_vec()))
        })
    })
}

/// The sheet's spline faces, one group per surface in face order: the faces of a group share
/// its uv, so its sweep is proved over one box (`Read::sweep`).
fn spline_groups(body: &Brep) -> Vec<Vec<FaceId>> {
    let mut groups: Vec<(&Surface, Vec<FaceId>)> = Vec::new();
    for f in body.faces().filter(|f| is_spline(f.surface())) {
        match groups.iter_mut().find(|(s, _)| *s == f.surface()) {
            Some((_, g)) => g.push(f.id()),
            None => groups.push((f.surface(), vec![f.id()])),
        }
    }
    groups.into_iter().map(|(_, g)| g).collect()
}

impl Read {
    fn of(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Self, OffsetError> {
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let sigma = orient(body, &faces)?;
        let single_plane = faces.len() == 1
            && body
                .faces()
                .all(|f| matches!(f.surface(), Surface::Plane(_)));
        let splines = spline_groups(body);
        let one_surface = matches!(splines.as_slice(), [g] if g.len() == faces.len());
        // The up direction at every vertex, on each face round it.
        let mut ups: BTreeMap<VertexId, Vec<(FaceId, Vec3)>> = BTreeMap::new();
        for v in body.vertices() {
            let mut round: Vec<(FaceId, Vec3)> = Vec::new();
            for e in v.edges() {
                for fin in e.fins() {
                    if round.iter().any(|(f, _)| *f == fin.face) {
                        continue;
                    }
                    let face = body.face(fin.face).ok_or_else(defect)?;
                    let n = normal_at(face.surface(), v.point(), budget, stop)?;
                    round.push((fin.face, n * sigma_of(&sigma, fin.face)?));
                }
            }
            ups.insert(v.id(), round);
        }
        let mut kinds = BTreeMap::new();
        let mut places = BTreeMap::new();
        for e in body.edges() {
            let id = e.id();
            let bad = || sheet(SheetWhy::Edge { edge: id });
            let fins: Vec<Fin> = e.fins().collect();
            let image = spline_rim::image_of(e, body.resolution().zone()).map_err(|()| bad())?;
            let kind = match (e.shape(), fins.as_slice()) {
                (EdgeShape::Collapsed, [_, ..]) => Kind::Collapsed,
                (EdgeShape::Curve { curve, .. }, [one]) => {
                    let affine = || {
                        body.face(one.face)
                            .is_some_and(|f| moves_affine(f.surface()))
                    };
                    if image.is_none()
                        && !matches!(curve, Curve::Line(_) | Curve::Circle(_))
                        && !affine()
                    {
                        return Err(bad());
                    }
                    Kind::Rim(one.face)
                }
                (EdgeShape::Curve { curve, interval }, [a, b]) => {
                    if a.face == b.face {
                        if image.is_some() && !smooth_seam(e, *interval) {
                            return Err(sheet(SheetWhy::Crease { edge: id }));
                        }
                        Kind::Smooth(a.face)
                    } else {
                        let (fa, fb) = (
                            body.face(a.face).ok_or_else(defect)?,
                            body.face(b.face).ok_or_else(defect)?,
                        );
                        let (sa, sb) = (sigma_of(&sigma, a.face)?, sigma_of(&sigma, b.face)?);
                        let mut agree = [false; 3];
                        for (k, at) in agree.iter_mut().enumerate() {
                            let t = interval.min() + interval.length() * k as f64 / 2.0;
                            let p = curve.point(t);
                            let na = normal_at(fa.surface(), p, budget, stop)? * sa;
                            let nb = normal_at(fb.surface(), p, budget, stop)? * sb;
                            *at = same_dir(na, nb);
                        }
                        match agree {
                            [true, true, true] => Kind::Smooth(a.face),
                            // a crease tangent at its ends and bent between them (row
                            // `PF1465`, a loft's span seam): met by `station_meet`
                            [false, false, false] | [true, false, true] => {
                                Kind::Crease([a.face, b.face])
                            }
                            _ => return Err(sheet(SheetWhy::Crease { edge: id })),
                        }
                    }
                }
                _ => return Err(bad()),
            };
            // An edge of a spline face: the face its image is on, and every refusal of its
            // layer that the sheet alone decides, before an offset is fitted. A crease's
            // image is its faces' offsets' meet, on their nets (`Read::layer`).
            let kind = match (kind, image) {
                (kind @ (Kind::Rim(_) | Kind::Smooth(_)), Some(image)) => {
                    // A rim's image is cut where a crease ending at its vertex meets its
                    // wall (`Read::layer`); a smooth edge's is not.
                    for v in e.ends() {
                        let round = ups.get(&v).ok_or_else(defect)?;
                        if matches!(kind, Kind::Smooth(_)) && one_up(round).is_none() {
                            return Err(sheet(SheetWhy::Corner { vertex: v }));
                        }
                    }
                    match (kind, image) {
                        (Kind::Rim(f), Image::Net(_, place)) => {
                            places.insert(id, place);
                            Kind::Rim(f)
                        }
                        // A smooth edge or seam off the iso lines is not built here: the
                        // image would lie on one face's net only.
                        (_, Image::Net(_, Place::Pcurve(_))) => return Err(bad()),
                        (_, Image::Net(f, place)) => {
                            places.insert(id, place);
                            Kind::Smooth(f)
                        }
                        (_, Image::Closed(f)) => Kind::Smooth(f),
                    }
                }
                (kind, _) => kind,
            };
            kinds.insert(id, kind);
        }
        let mut read = Self {
            faces,
            sigma,
            ups,
            kinds,
            places,
            chains: Vec::new(),
            walls_at: BTreeMap::new(),
            single_plane,
            splines,
            one_surface,
        };
        read.chains(body, budget, stop)?;
        Ok(read)
    }

    /// No NURBS face of `group` folds moved to either height of `[lo, hi]` along its up side
    /// ([`fold_on`] over the face's box, as each layer's offset reads it). A face with no box
    /// is left to the sweep's refusal.
    fn folds(
        &self,
        body: &Brep,
        group: &[FaceId],
        [lo, hi]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        for &f in group {
            let face = body.face(f).ok_or_else(defect)?;
            if !matches!(face.surface(), Surface::Nurbs(_)) {
                continue;
            }
            let Some(over) = face
                .uv_box()
                .and_then(|b| clamped(b, &face.surface().domain()))
            else {
                continue;
            };
            let sigma = sigma_of(&self.sigma, f)?;
            for h in [lo, hi] {
                if h == 0.0 {
                    continue;
                }
                fold_on(
                    face.surface(),
                    Length::from_mm(h * sigma),
                    over,
                    &WholeBox,
                    budget,
                    stop,
                )
                .map_err(|cause| OffsetError::Faces(OffsetFacesError::Face { face: f, cause }))?;
            }
        }
        Ok(())
    }

    /// The faces of `group`, on one spline surface, do not meet themselves swept along their
    /// up side over `span` (`crate::sweep`). Faces on other surfaces are checked against them
    /// on the built solid (`gate`).
    fn sweep(
        &self,
        body: &Brep,
        group: &[FaceId],
        [lo, hi]: [f64; 2],
        extended: Option<(f64, &[EdgeId])>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Owed>, OffsetError> {
        let first = *group.first().ok_or_else(defect)?;
        let no_net = || sheet(SheetWhy::Net { face: first });
        let own = body.face(first).ok_or_else(defect)?.surface();
        let mut over: Option<scx_num::extent2d::Extent2d> = None;
        for &f in group {
            let b = body
                .face(f)
                .ok_or_else(defect)?
                .uv_extent()
                .ok_or_else(no_net)?;
            over = Some(over.map_or(b, |o| o.union(b)));
        }
        // A group with a face met on its extended offset (row `PF1465`) is swept over the
        // base extended as that offset's is ([`extended_base`]), so the proof holds the
        // offset's part past the source face too. That part lies past the tangent-ended
        // creases only, within the extension's reach of them (row `PF1951`): the box takes
        // each crease's uv extent on the group's faces grown by the extension's step, not the
        // whole face's, whose far sides and corners the built faces never reach.
        let wide = match extended {
            Some((reach, creases)) => {
                Some((extended_base(own, reach).ok_or_else(no_net)?, creases))
            }
            None => None,
        };
        let (surface, over) = match &wide {
            Some(((wide, step), creases)) => {
                let mut grown = over;
                for &e in *creases {
                    let past = crease_extent(body, e, group).ok_or_else(no_net)?;
                    let past = past.expanded_vec(*step).ok_or_else(no_net)?;
                    grown = grown.map(|b| b.union(past));
                }
                (wide, grown)
            }
            None => (own, over),
        };
        let over = over
            .and_then(|b| clamped(b, &surface.domain()))
            .ok_or_else(no_net)?;
        let aim = body.resolution().approx().mm();
        let Swept {
            net,
            at: moved,
            owed,
        } = swept_net(surface, &over, aim).ok_or_else(no_net)?;
        // An edge closes the surface where both its uses are on the group's faces.
        let mut closed = [false; 2];
        for e in body.edges() {
            if !e.fins().all(|fin| group.contains(&fin.face)) {
                continue;
            }
            match spline_rim::closes(e) {
                Some(ParamAxis::U) => closed[0] = true,
                Some(ParamAxis::V) => closed[1] = true,
                None => {}
            }
        }
        let heights = if sigma_of(&self.sigma, first)? > 0.0 {
            [lo, hi]
        } else {
            [-hi, -lo]
        }
        .map(|h| h + moved);
        if sweep::one_to_one(net, closed, heights, budget, stop)? {
            return Ok(owed);
        }
        // The pin runs its fold test on each face's offset before anything is built
        // (`refuse_singular_or_folding_offset`, WR-718). Here the sweep comes first and the
        // fold test runs only to name its refusal: a group thickened past a radius of
        // curvature on a face is refused as that fold (row `PF2686`). A sweep that passes
        // leaves the fold to each layer's own offset, the same test over the same box, so
        // which refusal is made does not depend on the order.
        self.folds(body, group, [lo, hi], budget, stop)?;
        Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: group.to_vec(),
            },
        ))
    }

    /// The pairs of the built solid's faces decided by construction, left out of its gate
    /// (row `PF1465`; [`gate_except`]), chosen before the gate asks anything:
    ///
    /// - each face of a swept spline group ([`Read::sweep`]) against its own image in the
    ///   other layer: both lie in the sweep's image at different heights, which the sweep
    ///   proved one to one (as for a sheet of one surface, whose gate is not run at all);
    /// - the two offsets of a tangent-ended crease ([`Read::tangent_ended`]), in each moved
    ///   layer: they meet along the station meet ([`station_meet`]), which is that pair's
    ///   evidence that they meet nowhere else near the crease. That is sampled, not proved:
    ///   recorded `Owed::CreaseStations` on the meet's edge (the pin asks no such pair).
    fn decided(
        &self,
        ended: &BTreeMap<EdgeId, [FaceId; 2]>,
        built: &Built,
        kept_moved: bool,
        cx: &mut Cx<'_>,
    ) -> Result<BTreeSet<(FaceId, FaceId)>, OffsetError> {
        let new = |f: FaceId| built.faces.get(&f).copied().ok_or_else(defect);
        let mut out = BTreeSet::new();
        for group in &self.splines {
            for &f in group {
                out.insert((f, new(f)?));
            }
        }
        for (&e, &[f, g]) in ended {
            out.insert((new(f)?, new(g)?));
            let image = built.edges.get(&e).copied().ok_or_else(defect)?;
            cx.scratch
                .owe(Owed::CreaseStations, Some(Entity::Edge(image)));
            if kept_moved {
                out.insert((f, g));
                cx.scratch.owe(Owed::CreaseStations, Some(Entity::Edge(e)));
            }
        }
        Ok(out)
    }

    /// The up direction at `v` on face `f`.
    fn up(&self, v: VertexId, f: FaceId) -> Result<Vec3, OffsetError> {
        self.ups
            .get(&v)
            .and_then(|r| r.iter().find(|(g, _)| *g == f))
            .map(|(_, u)| *u)
            .ok_or_else(defect)
    }

    /// The creases between two spline faces whose up sides agree at both ends and part
    /// between them (row `PF1465`, a loft's span seams): decided up front from the ups, each
    /// with its pair of faces. Their meet lies past the seam on both offsets, so it is met on
    /// the offsets of the faces' surfaces extended ([`extended_offset`]), station by station
    /// along the source crease ([`station_meet`]).
    fn tangent_ended(&self, body: &Brep) -> Result<BTreeMap<EdgeId, [FaceId; 2]>, OffsetError> {
        let mut out = BTreeMap::new();
        for (&id, &kind) in &self.kinds {
            let Kind::Crease([f, g]) = kind else {
                continue;
            };
            let splines = [f, g].iter().all(|&k| {
                body.face(k)
                    .is_some_and(|face| matches!(face.surface(), Surface::Nurbs(_)))
            });
            let [a, b] = body.edge(id).ok_or_else(defect)?.ends();
            if splines
                && same_dir(self.up(a, f)?, self.up(a, g)?)
                && same_dir(self.up(b, f)?, self.up(b, g)?)
            {
                out.insert(id, [f, g]);
            }
        }
        Ok(out)
    }

    /// The one up direction at `v`, where every face round it agrees.
    fn smooth_up(&self, v: VertexId) -> Option<Vec3> {
        one_up(self.ups.get(&v)?)
    }

    /// The rim loops cut into wall runs (`self.chains`), and the wall plane at each rim
    /// vertex where sharp edges end inside a run (`self.walls_at`).
    fn chains(&mut self, body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
        let mut out_of: BTreeMap<VertexId, Rim> = BTreeMap::new();
        for (&edge, kind) in &self.kinds {
            let Kind::Rim(f) = *kind else { continue };
            let e = body.edge(edge).ok_or_else(defect)?;
            let fin = e.fins().next().ok_or_else(defect)?;
            let travel = if sigma_of(&self.sigma, f)? > 0.0 {
                fin.sense
            } else {
                fin.sense.reversed()
            };
            let [a, b] = e.ends();
            let (from, to) = if travel == Sense::Forward {
                (a, b)
            } else {
                (b, a)
            };
            let rim = Rim {
                edge,
                travel,
                from,
                to,
            };
            if out_of.insert(from, rim).is_some() {
                return Err(sheet(SheetWhy::Corner { vertex: from }));
            }
        }
        let mut left: BTreeSet<VertexId> = out_of.keys().copied().collect();
        while let Some(start) = left.pop_first() {
            let mut cycle: Vec<Rim> = Vec::new();
            let mut v = start;
            loop {
                let rim = *out_of
                    .get(&v)
                    .ok_or_else(|| sheet(SheetWhy::Corner { vertex: v }))?;
                cycle.push(rim);
                v = rim.to;
                if v == start {
                    break;
                }
                if !left.remove(&v) {
                    return Err(sheet(SheetWhy::Corner { vertex: v }));
                }
            }
            let walls = cycle
                .iter()
                .map(|r| self.wall(body, r, budget, stop))
                .collect::<Result<Vec<_>, _>>()?;
            self.cut(&cycle, &walls)?;
        }
        Ok(())
    }

    /// One rim loop and its walls cut into runs at every change of wall.
    fn cut(&mut self, cycle: &[Rim], walls: &[Wall]) -> Result<(), OffsetError> {
        let pairs: Vec<(Rim, &Wall)> = cycle.iter().copied().zip(walls).collect();
        let n = pairs.len();
        let (Some(&(first, first_wall)), Some(&(_, last_wall))) = (pairs.first(), pairs.last())
        else {
            return Err(defect());
        };
        // A run starts where the wall differs from the one before it (round the loop).
        let mut breaks: Vec<usize> = Vec::new();
        if n > 1 {
            let mut before = last_wall;
            for (i, (_, w)) in pairs.iter().enumerate() {
                if !same_plane(before, w) {
                    breaks.push(i);
                }
                before = w;
            }
        }
        let corner = |v| sheet(SheetWhy::Corner { vertex: v });
        let Some(&start) = breaks.first() else {
            let ends = if matches!(first_wall, Wall::On(Surface::Plane(_))) {
                Ends::Ring
            } else {
                if self.smooth_up(first.from).is_none() {
                    return Err(corner(first.from));
                }
                Ends::Seam
            };
            for (k, r) in cycle.iter().enumerate() {
                let inside = k > 0 || ends == Ends::Ring;
                if inside
                    && self.smooth_up(r.from).is_none()
                    && let Wall::On(w) = first_wall
                {
                    self.walls_at.insert(r.from, w.clone());
                }
            }
            self.chains.push(Chain {
                uses: cycle.to_vec(),
                wall: first_wall.clone(),
                ends,
            });
            return Ok(());
        };
        for (k, &b) in breaks.iter().enumerate() {
            let next = breaks.get(k + 1).copied().unwrap_or(start + n);
            let run: Vec<(Rim, &Wall)> = pairs
                .iter()
                .cycle()
                .skip(b)
                .take(next - b)
                .copied()
                .collect();
            let Some(&(head, wall)) = run.first() else {
                return Err(defect());
            };
            if self.smooth_up(head.from).is_none() {
                return Err(corner(head.from));
            }
            for (r, _) in run.iter().skip(1) {
                if self.smooth_up(r.from).is_none()
                    && let Wall::On(w) = wall
                {
                    self.walls_at.insert(r.from, w.clone());
                }
            }
            self.chains.push(Chain {
                uses: run.iter().map(|(r, _)| *r).collect(),
                wall: wall.clone(),
                ends: Ends::Open,
            });
        }
        Ok(())
    }

    /// The wall on a rim edge: the surface its face's up direction sweeps along it, its
    /// front away from the face's material.
    fn wall(
        &self,
        body: &Brep,
        rim: &Rim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Wall, OffsetError> {
        let e = body.edge(rim.edge).ok_or_else(defect)?;
        let Some(Kind::Rim(f)) = self.kinds.get(&rim.edge).copied() else {
            return Err(defect());
        };
        let s = sigma_of(&self.sigma, f)?;
        let surface = body.face(f).ok_or_else(defect)?.surface().clone();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(defect());
        };
        let fail = || sheet(SheetWhy::Wall { edge: rim.edge });
        let sign = rim.travel.sign();
        let zone = body.resolution().zone().mm();
        // Four samples along the edge (the last is the first again on a closed one).
        let ts: [f64; 4] = core::array::from_fn(|k| {
            interval.min() + interval.length() * f64::from(u8::try_from(k).unwrap_or(0)) / 3.0
        });
        let mut ups = [Vec3::new(0.0, 0.0, 0.0); 4];
        let from = body.vertex(rim.from).ok_or_else(defect)?.point();
        if let Some(place) = self.places.get(&rim.edge) {
            for (u, &t) in ups.iter_mut().zip(&ts) {
                let n = surface.normal(place.uv(t), [Approach::Above; 2]);
                *u = n.ok_or_else(fail)?.as_vec() * s;
            }
            let at = ts.iter().copied().zip(ups);
            return match spline_rim::plane(curve, *interval, from, sign, at, SAME) {
                Some(p) => Ok(Wall::On(Surface::Plane(p))),
                None if spline_rim::rules(curve, *interval) => Ok(Wall::Ruled),
                None => Err(fail()),
            };
        }
        for (u, &t) in ups.iter_mut().zip(&ts) {
            *u = normal_at(&surface, curve.point(t), budget, stop)? * s;
        }
        match curve {
            Curve::Line(l) => {
                if !ups.iter().all(|u| same_dir(*u, ups[0])) {
                    return Err(fail());
                }
                let d = l.direction() * sign;
                let frame = Frame::new(from, d.cross(ups[0]), d).ok_or_else(fail)?;
                Ok(Wall::On(Surface::Plane(Plane::new(frame))))
            }
            Curve::Circle(c) => {
                let cf = c.frame();
                let (o, r) = (cf.origin(), c.radius().mm());
                let axis = cf.z().as_vec();
                let turn = axis * c.sense().sign();
                // The normal in the circle's frame at each sample: axial, radial, along.
                let parts: Vec<[f64; 2]> = ts
                    .iter()
                    .zip(&ups)
                    .map(|(&t, u)| {
                        let p = curve.point(t);
                        let radial = (p - o) * (1.0 / r);
                        let along = turn.cross(radial);
                        (u.dot(along).abs() <= SAME).then(|| [u.dot(axis), u.dot(radial)])
                    })
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(fail)?;
                let [alpha, beta] = *parts.first().ok_or_else(fail)?;
                if !parts
                    .iter()
                    .all(|p| (p[0] - alpha).abs() <= SAME && (p[1] - beta).abs() <= SAME)
                {
                    return Err(fail());
                }
                let mid_t = interval.min() + interval.length() / 2.0;
                let mid = curve.point(mid_t);
                let mid_up = normal_at(&surface, mid, budget, stop)? * s;
                let mid_along = turn.cross((mid - o) * (1.0 / r)) * sign;
                let outward = mid_along.cross(mid_up);
                let x = from - o;
                let mut candidates: Vec<Surface> = Vec::new();
                if alpha.abs() <= SAME {
                    let z = if axis.dot(outward) >= 0.0 {
                        axis
                    } else {
                        -axis
                    };
                    let frame = Frame::new(o, z, x).ok_or_else(fail)?;
                    candidates.push(Surface::Plane(Plane::new(frame)));
                } else {
                    for z in [axis, -axis] {
                        let frame = Frame::new(o, z, x).ok_or_else(fail)?;
                        for sense in [Sense::Forward, Sense::Reversed] {
                            if beta.abs() <= SAME {
                                if let Ok(k) = Cylinder::new(frame, c.radius(), sense) {
                                    candidates.push(Surface::Cylinder(k));
                                }
                            } else {
                                // A cone's sense also turns which way its height runs, so
                                // both signs of the opening are tried with each.
                                let half = scx_num::fmath::atan(beta / alpha).abs();
                                for h in [half, -half] {
                                    if let Ok(k) = Cone::new(frame, c.radius(), h, sense) {
                                        candidates.push(Surface::Cone(k));
                                    }
                                }
                            }
                        }
                    }
                }
                for w in candidates {
                    let holds = ts.iter().zip(&ups).all(|(&t, u)| {
                        let p = curve.point(t);
                        on(&w, p, zone, budget, stop) && on(&w, p + *u, zone, budget, stop)
                    });
                    if holds && normal_at(&w, mid, budget, stop)?.dot(outward) > 0.0 {
                        return Ok(Wall::On(w));
                    }
                }
                Err(fail())
            }
            // An ellipse rim on a plane (row `PF3013`, a plane sheet cut by a cylinder off its
            // axis): every up is the plane's one normal, so the wall is the rim slid along it,
            // the procedural extrusion of the ellipse itself, exact at any length of arc (the
            // circle's cylinder above, an elliptic one here). Its `v` runs along the up
            // direction or against it, whichever turns its front away from the material.
            Curve::Ellipse(_) if matches!(surface, Surface::Plane(_)) => {
                let up = ups[0];
                let mid_t = interval.min() + interval.length() / 2.0;
                let tangent = *curve
                    .jet::<1>(mid_t, Approach::Above)
                    .d
                    .first()
                    .ok_or_else(fail)?;
                let outward = (tangent * sign).cross(up);
                // `S = G(u) + v d`: its natural normal is `G' x d`.
                let rate = if tangent.cross(up).dot(outward) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                let along = (up * rate).normalized().ok_or_else(fail)?.as_vec();
                Ok(Wall::Extruded { along, rate })
            }
            // Any other rim on a plane, sphere or cylinder: its image is the rim moved by the
            // offset's affine map (`certified_image`), at the rim's own parameter, so the
            // normals sweep a plane where they and the rim lie in one, else the surface ruled
            // between the rim and its image (rows `PF1466`, `PF2760`).
            _ if moves_affine(&surface) => {
                let at = ts.iter().copied().zip(ups);
                match spline_rim::plane(curve, *interval, from, sign, at, SAME) {
                    Some(p) => Ok(Wall::On(Surface::Plane(p))),
                    None if spline_rim::rules(curve, *interval) => Ok(Wall::Ruled),
                    None => Err(fail()),
                }
            }
            _ => Err(sheet(SheetWhy::Edge { edge: rim.edge })),
        }
    }

    /// `how` with a [`Thicken::Toward`] resolved to `Out` or `In` by the side of the sheet
    /// its point is on, read at the sheet's nearest point.
    fn side(
        &self,
        body: &Brep,
        how: Thicken,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Thicken, OffsetError> {
        let Thicken::Toward { point, thickness } = how else {
            return Ok(how);
        };
        if !point.is_finite() {
            return Err(OffsetError::SideOnPlane { distance: f64::NAN });
        }
        let near = scx_bodyq::closest_to_point(body, &self.faces, &[], point, budget, stop)
            .map_err(|_| OffsetError::Exhausted)?
            .ok_or_else(defect)?;
        let Entity::Face(f) = near.member else {
            return Err(defect());
        };
        let surface = body.face(f).ok_or_else(defect)?.surface();
        let up = normal_at(surface, near.point, budget, stop)? * sigma_of(&self.sigma, f)?;
        let distance = (point - near.point).dot(up);
        if !distance.is_finite() || distance.abs() <= body.resolution().zone().mm() {
            Err(OffsetError::SideOnPlane { distance })
        } else if distance > 0.0 {
            Ok(Thicken::Out(thickness))
        } else {
            Ok(Thicken::In(thickness))
        }
    }

    /// The sheet moved `h` along its up side: each face on its offset, each smooth or rim
    /// edge on its closed-form image, each sharp edge on the meet of its faces' offsets,
    /// each vertex moved along its normal or, where sharp edges end, at their meet.
    fn layer(
        &self,
        body: &Brep,
        h: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Layer, OffsetError> {
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let mut faces = BTreeMap::new();
        // the exact offsets of the faces met on their extended offsets, for the stations
        let mut exact = BTreeMap::new();
        let ended = self.tangent_ended(body)?;
        for &f in &self.faces {
            let face = body.face(f).ok_or_else(defect)?;
            let along = h * sigma_of(&self.sigma, f)?;
            if ended.iter().any(|(_, pair)| pair.contains(&f)) {
                let (surface, offset) = extended_offset(face.surface(), along, aim, budget, stop)
                    .ok_or_else(|| sheet(SheetWhy::Net { face: f }))?;
                faces.insert(f, surface);
                exact.insert(f, offset);
                continue;
            }
            let reach = || match face.surface() {
                Surface::Cone(_) => face.uv_extent(),
                _ => face.uv_box(),
            };
            let made = offset_over(
                face.surface(),
                Length::from_mm(along),
                reach,
                aim,
                budget,
                stop,
            )
            .map_err(|cause| OffsetError::Faces(OffsetFacesError::Face { face: f, cause }))?;
            // A revolution's offset is already its fitted net (`Route::Revolved`).
            let surface = if h != 0.0
                && is_spline(face.surface())
                && made.route != crate::surface::Route::Revolved
            {
                spline_rim::net_of(&made.surface, aim, budget, stop)
                    .ok_or_else(|| sheet(SheetWhy::Net { face: f }))?
            } else {
                made.surface
            };
            faces.insert(f, surface);
        }
        let mut points = BTreeMap::new();
        for v in body.vertices() {
            if let Some(u) = self.smooth_up(v.id()) {
                points.insert(v.id(), v.point() + u * h);
            }
        }
        let mut edges = BTreeMap::new();
        let mut bounds = BTreeMap::new();
        let mut records = BTreeMap::new();
        let mut refit = Vec::new();
        for (&id, &kind) in &self.kinds {
            let e = body.edge(id).ok_or_else(defect)?;
            let [a, b] = e.ends();
            let shape = match (kind, e.shape()) {
                (Kind::Collapsed, _) => EdgeShape::Collapsed,
                (Kind::Rim(f) | Kind::Smooth(f), EdgeShape::Curve { interval, .. })
                    if let Some(place) = self.places.get(&id) =>
                {
                    let Some(Surface::Nurbs(net)) = faces.get(&f) else {
                        return Err(defect());
                    };
                    let image = place
                        .image(net, *interval, aim, budget, stop)
                        .ok_or_else(|| sheet(SheetWhy::Edge { edge: id }))?;
                    if let Some(b) = image.bound {
                        bounds.insert(id, b);
                    }
                    if !(points.contains_key(&a) && points.contains_key(&b)) {
                        refit.push(id);
                    }
                    EdgeShape::Curve {
                        curve: image.curve,
                        interval: *interval,
                    }
                }
                (Kind::Rim(f) | Kind::Smooth(f), EdgeShape::Curve { curve, interval }) => {
                    let surface = body.face(f).ok_or_else(defect)?.surface();
                    let start = curve.point(interval.min());
                    let moved = start + self.up(a, f)? * h;
                    let (c, iv) = certified_image(surface, curve, *interval, moved)
                        .map_err(|_| sheet(SheetWhy::Edge { edge: id }))?;
                    if !(points.contains_key(&a) && points.contains_key(&b)) {
                        refit.push(id);
                    }
                    EdgeShape::Curve {
                        curve: c,
                        interval: iv,
                    }
                }
                (Kind::Crease([f, g]), EdgeShape::Curve { curve, interval }) => {
                    let (Some(sf), Some(sg)) = (faces.get(&f), faces.get(&g)) else {
                        return Err(defect());
                    };
                    let start = curve.point(interval.min());
                    let end = curve.point(interval.max());
                    let hint = start + (self.up(a, f)? + self.up(a, g)?) * (h / 2.0);
                    let met = if ended.contains_key(&id) {
                        let hint_b = end + (self.up(b, f)? + self.up(b, g)?) * (h / 2.0);
                        let (Some(xf), Some(xg)) = (exact.get(&f), exact.get(&g)) else {
                            return Err(defect());
                        };
                        station_meet(
                            [xf, xg],
                            aim,
                            (curve, *interval),
                            (hint, 0.0),
                            Far::At(hint_b),
                            body.resolution(),
                            budget,
                            stop,
                        )?
                        .map(|s| Met {
                            curve: s.curve,
                            interval: *interval,
                            record: Some(s.record),
                        })
                    } else if let Some(line) = plane_meet(sf, sg, hint, end - start) {
                        Some(Met {
                            curve: Curve::Line(line),
                            interval: *interval,
                            record: None,
                        })
                    } else {
                        let hint_b = end + (self.up(b, f)? + self.up(b, g)?) * (h / 2.0);
                        let boxes = [f, g].map(|k| body.face(k).and_then(scx_brep::Face::uv_box));
                        crease_meet(
                            [sf, sg],
                            boxes,
                            (curve, *interval),
                            [hint, hint_b],
                            body.resolution(),
                            budget,
                            stop,
                        )?
                    };
                    let met = met.ok_or_else(|| sheet(SheetWhy::Crease { edge: id }))?;
                    refit.push(id);
                    if let Some(r) = met.record {
                        records.insert(id, r);
                    }
                    EdgeShape::Curve {
                        curve: met.curve,
                        interval: met.interval,
                    }
                }
                _ => return Err(defect()),
            };
            edges.insert(id, shape);
        }
        // Where sharp edges end: the meet of one with a wall or a third face's offset.
        for v in body.vertices() {
            if points.contains_key(&v.id()) {
                continue;
            }
            let p = self.corner(body, v.id(), &faces, &edges, zone, budget, stop)?;
            points.insert(v.id(), p);
        }
        for id in refit {
            let e = body.edge(id).ok_or_else(defect)?;
            let [a, b] = e.ends();
            let (Some(&pa), Some(&pb)) = (points.get(&a), points.get(&b)) else {
                return Err(defect());
            };
            let Some(EdgeShape::Curve { curve, interval }) = edges.get_mut(&id) else {
                return Err(defect());
            };
            // A NURBS image ends inside its domain: an end past it (an offset that would
            // have to be extended to meet it) has no foot on the curve.
            let reach = |f: Option<(f64, f64)>| {
                f.filter(|&(_, d)| !matches!(curve, Curve::Nurbs(_)) || d <= zone)
                    .map(|(t, _)| t)
            };
            let ta = reach(curve_foot(curve, pa, budget, stop)?);
            let tb = reach(curve_foot(curve, pb, budget, stop)?);
            let (Some(ta), Some(tb)) = (ta, tb) else {
                return Err(sheet(SheetWhy::Corner { vertex: a }));
            };
            // On a conic each end is read in the turn nearest the image's interval so far (the
            // edge's own, or the crease's ends moved up, `crease_meet`).
            // A closed crease (row `PF2720`) runs one whole turn from its vertex.
            let closed = a == b && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_));
            let (ta, tb) = match curve {
                _ if closed => {
                    let ta = nearest_turn(ta, interval.min());
                    (ta, ta + core::f64::consts::TAU)
                }
                Curve::Circle(_) | Curve::Ellipse(_) => (
                    nearest_turn(ta, interval.min()),
                    nearest_turn(tb, interval.max()),
                ),
                _ => (ta, tb),
            };
            let long = match curve {
                _ if closed => true,
                Curve::Line(l) => (tb - ta) * l.direction().length() > zone,
                _ => tb > ta && (pb - pa).length() > zone,
            };
            match Extent1d::new(ta, tb) {
                Some(iv) if long => *interval = iv,
                _ => {
                    let faces = e.fins().map(|f| f.face).collect();
                    return Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { faces },
                    ));
                }
            }
        }
        // A planar wall holds the rim's image on a net, not only the normals it was read at.
        for chain in &self.chains {
            let Wall::On(Surface::Plane(plane)) = &chain.wall else {
                continue;
            };
            for r in chain
                .uses
                .iter()
                .filter(|r| self.places.contains_key(&r.edge))
            {
                let Some(EdgeShape::Curve { curve, interval }) = edges.get(&r.edge) else {
                    return Err(defect());
                };
                if spline_rim::off_plane(curve, *interval, plane) > aim {
                    return Err(sheet(SheetWhy::Wall { edge: r.edge }));
                }
            }
        }
        Ok(Layer {
            faces,
            edges,
            points,
            bounds,
            records,
        })
    }

    /// The offset of vertex `v` where sharp edges end: a sharp edge's image met with the
    /// wall plane there (on the rim) or with the offset plane of a third face round it; it
    /// must lie on every face's offset round it.
    #[allow(clippy::too_many_arguments)]
    fn corner(
        &self,
        body: &Brep,
        v: VertexId,
        faces: &BTreeMap<FaceId, Surface>,
        edges: &BTreeMap<EdgeId, EdgeShape>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, OffsetError> {
        let fail = || sheet(SheetWhy::Corner { vertex: v });
        let vertex = body.vertex(v).ok_or_else(defect)?;
        let (e, [f, g]) = vertex
            .edges()
            .find_map(|e| match self.kinds.get(&e.id()) {
                Some(Kind::Crease(fg)) => Some((e.id(), *fg)),
                _ => None,
            })
            .ok_or_else(fail)?;
        let Some(EdgeShape::Curve { curve, .. }) = edges.get(&e) else {
            return Err(fail());
        };
        let round = self.ups.get(&v).ok_or_else(defect)?;
        let target = match self.walls_at.get(&v) {
            Some(w) => Some(w),
            None => round
                .iter()
                .find(|(k, _)| *k != f && *k != g)
                .and_then(|(k, _)| faces.get(k)),
        };
        // A closed crease met only by smooth edges (a seam of each face beside it, as round
        // a hexagonal ring's crease circles, row `PF2720`): no wall or third face ends it, so
        // the vertex's offset is where a smooth edge's image (a line on its face's offset)
        // crosses the crease's image, in closed form.
        let p = if let Some(target) = target {
            let Surface::Plane(pl) = target else {
                return Err(fail());
            };
            let n = pl.frame().z().as_vec();
            match curve {
                Curve::Line(line) => {
                    let across = line.direction().dot(n);
                    if across.abs() <= SAME * line.direction().length() {
                        return Err(fail());
                    }
                    let t = (pl.frame().origin() - line.origin()).dot(n) / across;
                    line.point(t)
                }
                Curve::Circle(_) | Curve::Ellipse(_) => {
                    conic_on_plane(curve, pl.frame().origin(), n, vertex.point())
                        .ok_or_else(fail)?
                }
                Curve::Nurbs(_) => {
                    nurbs_on_plane(curve, pl, vertex.point(), body.resolution(), budget, stop)?
                        .ok_or_else(fail)?
                }
                _ => return Err(fail()),
            }
        } else {
            self.seam_on_crease(body, v, curve, edges)
                .ok_or_else(fail)?
        };
        for (k, _) in round {
            let s = faces.get(k).ok_or_else(defect)?;
            if !on(s, p, zone, budget, stop) {
                return Err(fail());
            }
        }
        Ok(p)
    }

    /// Where the image of a smooth edge at `v` (a line on its face's offset) crosses the
    /// image `crease` of the closed crease there, a circle or an ellipse: the conic's point on
    /// the plane through the line and the conic's centre (a line meeting a conic lies in
    /// one such plane, which cuts the conic at two points opposite each other), the one on
    /// the line. `None` where the crease is not closed, no smooth edge's image at `v` is a
    /// line, or the line passes through the centre along the conic's plane.
    fn seam_on_crease(
        &self,
        body: &Brep,
        v: VertexId,
        crease: &Curve,
        edges: &BTreeMap<EdgeId, EdgeShape>,
    ) -> Option<Point3> {
        if !matches!(crease, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        let vertex = body.vertex(v)?;
        let closed = vertex.edges().any(|e| {
            matches!(self.kinds.get(&e.id()), Some(Kind::Crease(_))) && e.ends() == [v, v]
        });
        if !closed {
            return None;
        }
        let half = core::f64::consts::FRAC_PI_2;
        let (p0, p1, p2) = (
            crease.point(0.0),
            crease.point(half),
            crease.point(core::f64::consts::PI),
        );
        let centre = p0 + (p2 - p0) * 0.5;
        let across = (p0 - centre).cross(p1 - centre);
        let line = vertex.edges().find_map(|e| match self.kinds.get(&e.id()) {
            Some(Kind::Smooth(_)) => match edges.get(&e.id()) {
                Some(EdgeShape::Curve {
                    curve: Curve::Line(l),
                    ..
                }) => Some(*l),
                _ => None,
            },
            _ => None,
        })?;
        let d = line.direction();
        let to_centre = centre - line.origin();
        // The plane through the line and the centre; through the line across the conic's
        // plane where the line passes through the centre.
        let mut n = d.cross(to_centre);
        if n.length() <= SAME * d.length() * to_centre.length().max(1.0) {
            n = d.cross(across);
        }
        let size = n.length();
        if size <= SAME * d.length() * across.length() {
            return None;
        }
        let n = n * (1.0 / size);
        let foot = |q: Point3| {
            let w = q - line.origin();
            (w - d * (w.dot(d) / d.dot(d))).length()
        };
        let near = line.origin();
        let p = conic_on_plane(crease, line.origin(), n, near)?;
        // The other crossing is the point opposite; take the one on the line.
        let q = centre + (centre - p);
        Some(if foot(q) < foot(p) { q } else { p })
    }
}

/// Every face's sign (`+1` where its natural normal is up), spread from the lowest face
/// across every edge two faces share: a face that uses the edge in the other's sense is
/// turned the other way.
fn orient(body: &Brep, faces: &[FaceId]) -> Result<BTreeMap<FaceId, f64>, OffsetError> {
    let mut sigma: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut pieces = 0;
    for &first in faces {
        if sigma.contains_key(&first) {
            continue;
        }
        pieces += 1;
        sigma.insert(first, 1.0);
        let mut stack = vec![first];
        while let Some(f) = stack.pop() {
            let s = sigma_of(&sigma, f)?;
            let face = body.face(f).ok_or_else(defect)?;
            for lp in face.loops() {
                for u in lp.uses() {
                    let e = u.edge();
                    let fins: Vec<Fin> = e.fins().collect();
                    let [a, b] = fins.as_slice() else { continue };
                    let other = if a.face == f && a.sense == u.sense() {
                        b
                    } else {
                        a
                    };
                    let want = if other.sense == u.sense() { -s } else { s };
                    match sigma.get(&other.face) {
                        Some(&had) if had != want => {
                            return Err(sheet(SheetWhy::NotOrientable { edge: e.id() }));
                        }
                        Some(_) => {}
                        None => {
                            sigma.insert(other.face, want);
                            stack.push(other.face);
                        }
                    }
                }
            }
        }
    }
    if pieces != 1 {
        return Err(sheet(SheetWhy::Pieces { count: pieces }));
    }
    Ok(sigma)
}

/// Whether the offset of `s` is an affine map of space on it (a plane's a translation, a
/// sphere's a scaling about its centre, a cylinder's a scaling square to its axis), so that
/// any rim curve on it has its image in closed form (`certified_image`).
fn moves_affine(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
    )
}

/// Whether two walls are one plane, facing one way.
fn same_plane(a: &Wall, b: &Wall) -> bool {
    let (Wall::On(Surface::Plane(p)), Wall::On(Surface::Plane(q))) = (a, b) else {
        return false;
    };
    let (n, m) = (p.frame().z().as_vec(), q.frame().z().as_vec());
    let size = 1.0_f64
        .max(p.frame().origin().max_dimension())
        .max(q.frame().origin().max_dimension());
    same_dir(n, m) && (q.frame().origin() - p.frame().origin()).dot(n).abs() <= SAME * size
}

/// The line where two offset planes meet, nearest `hint`, running along `along`.
fn plane_meet(a: &Surface, b: &Surface, hint: Point3, along: Vec3) -> Option<Line> {
    let (Surface::Plane(p), Surface::Plane(q)) = (a, b) else {
        return None;
    };
    let (n1, n2) = (p.frame().z().as_vec(), q.frame().z().as_vec());
    let c = n1.dot(n2);
    let det = 1.0 - c * c;
    if det <= SAME {
        return None;
    }
    let r1 = (p.frame().origin() - hint).dot(n1);
    let r2 = (q.frame().origin() - hint).dot(n2);
    let (s, t) = ((r1 - c * r2) / det, (r2 - c * r1) / det);
    let point = hint + n1 * s + n2 * t;
    let dir = n1.cross(n2).normalized()?.as_vec();
    let dir = if dir.dot(along) < 0.0 { -dir } else { dir };
    Line::new(point, dir).ok()
}

/// Where the offsets `surfaces` of two faces meeting at a crease meet, not both planes (row
/// `PF1049`; the pin's shell executive meets every pair of moved neighbours by its surface
/// intersector): the closed-form intersection curve nearest the crease's ends moved up
/// (`hints`), turned to run as the source edge `source` does, with its span between the hints. Each offset is read over its
/// face's uv box (a closed-form offset keeps its source's uv) and the hints' feet, half as
/// large again on each side; the meet is looked for there only.
///
/// Where the pair has no closed form, the general intersector's branch ([`traced_meet`]).
///
/// `None` where the offsets do not cross there, the nearest closed-form piece is not a line,
/// circle or ellipse, or no branch is taken: the crease is then refused.
///
/// # Errors
///
/// [`traced_meet`]'s stop and budget.
fn crease_meet(
    surfaces: [&Surface; 2],
    boxes: [Option<scx_num::extent2d::Extent2d>; 2],
    source: (&Curve, Extent1d),
    hints: [Point3; 2],
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Met>, OffsetError> {
    use scx_ssi::analytic::{Contact, Intersection, intersect};
    let extent = |s: &Surface, uv_box: Option<scx_num::extent2d::Extent2d>, budget: &mut Budget| {
        let feet = hints
            .iter()
            .map(|&p| {
                s.invert(p, None, None, budget, stop)
                    .ok()
                    .map(|i| i.foot().at)
            })
            .collect::<Option<Vec<_>>>()?;
        let hull = scx_num::extent2d::Extent2d::hull(feet)?;
        let over = uv_box.map_or(hull, |b| b.union(hull));
        clamped(over.expanded_relative(0.5)?, &s.domain())
    };
    let ([sa, sb], [ba, bb]) = (surfaces, boxes);
    let (Some(ea), Some(eb)) = (extent(sa, ba, budget), extent(sb, bb, budget)) else {
        return Ok(None);
    };
    let far = |c: &Curve, budget: &mut Budget| -> Result<Option<f64>, OffsetError> {
        let mut sum = 0.0;
        for &p in &hints {
            let Some((_, d)) = curve_foot(c, p, budget, stop)? else {
                return Ok(None);
            };
            sum += d;
        }
        Ok(Some(sum))
    };
    let (met, record) = match intersect(sa, &ea, sb, &eb, [Accuracy::ZERO; 2], res) {
        scx_surface::Closed::Solved(Intersection::Pieces { curves, .. }) => {
            let mut nearest: Option<(f64, Curve)> = None;
            for c in curves.into_iter().filter(|c| {
                c.contact == Contact::Transversal
                    && matches!(
                        c.curve,
                        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
                    )
            }) {
                if let Some(d) = far(&c.curve, budget)?
                    && nearest.as_ref().is_none_or(|(n, _)| d < *n)
                {
                    nearest = Some((d, c.curve));
                }
            }
            let Some((_, met)) = nearest else {
                return Ok(None);
            };
            (met, None)
        }
        scx_surface::Closed::General => {
            match traced_meet([sa, sb], [&ea, &eb], far, res, budget, stop)? {
                Some(m) => m,
                None => return Ok(None),
            }
        }
        _ => return Ok(None),
    };
    turned(met, record, source, hints, budget, stop)
}

/// The offset by `along` of the spline `surface` extended on every side, ruled, keeping its
/// parameters (the pin's `get_create_extended_surface` of an offset face: the offset of its
/// base extended, `reach::extended_by_margin`), as its certified net. Each side goes on by
/// `|along|` in length (its parameter step read from the chord of the side across it), at
/// least as far as two offsets meet past a crease between tangent ends: by
/// `|along| tan(theta / 2)` for a bend `theta` under a right angle.
///
/// With it, the exact offset it stands in for, on which the crease's stations are solved
/// ([`station_meet`]).
///
/// `None` where the surface is not a NURBS surface, the extension or the offset is refused,
/// or the net cannot be certified within `aim`.
fn extended_offset(
    surface: &Surface,
    along: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(Surface, Surface)> {
    let (wide, _) = extended_base(surface, along.abs())?;
    let Surface::Nurbs(n) = &wide else {
        return None;
    };
    let ext = n.domain();
    let made = offset_over(
        &wide,
        Length::from_mm(along),
        || Some(ext),
        aim,
        budget,
        stop,
    )
    .ok()?;
    let net = spline_rim::net_of(&made.surface, aim, budget, stop)?;
    Some((net, made.surface))
}

/// The net [`Read::sweep`] proves the swept sheet one to one on, the height the surface
/// stands at on it, and the proof owed where the net is a fit (row `PF716`).
struct Swept {
    net: scx_nurbs_surface::NurbsSurface<3>,
    at: f64,
    owed: Option<Owed>,
}

/// The net whose sweep along its normal stands for `surface`'s over `over` (row `PF716`):
///
/// - exact ([`exact_swept`]): the surface's own exact net, or an unplaced offset's base;
/// - else, for a procedural surface whose fitted net covers `over` within `aim` (a sweep, an
///   in-volume surface, a drafted wall, a placed or flipped offset), that net at height 0,
///   the proof on it owing the proof on the surface (`Owed::FittedSweep`: the net's points
///   are within its bound, its normals unbounded). The pin reads the same net
///   (`OffsetExecutive::shell_brep`) and checks the built faces in pairs.
///
/// `None` where neither holds (`SheetWhy::Net`).
fn swept_net(surface: &Surface, over: &scx_num::extent2d::Extent2d, aim: f64) -> Option<Swept> {
    if let Some((net, at)) = exact_swept(surface, over) {
        return Some(Swept {
            net,
            at,
            owed: None,
        });
    }
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let (net, bound) = p.net_over(over)?;
    if bound.is_nan() || bound > aim {
        return None;
    }
    // Owed::FittedSweep: the proof below runs on the fit, not on the definition.
    // perf: a placed offset reaches here, and its layers then nest an offset in an offset
    // (`Surface::offset` folds only an unmoved one): 425.7G against the pin's 14.1G on the
    // turned offset trough, nearly all in the nested fit (SD row, PF716 slice 2).
    let net = Surface::Nurbs(Arc::clone(net)).to_nurbs(over).ok()?;
    Some(Swept {
        net,
        at: 0.0,
        owed: Some(Owed::FittedSweep),
    })
}

/// The exact net whose sweep along its normal is `surface`'s, over `over`, and the height
/// `surface` stands at on it (row `PF716`): the surface's own exact net at height 0, or, for
/// a procedural offset `B + d N_B` (no exact net of its own: its net is a fit), its base's
/// net at height `d`, the base read so again where it is an offset too. Then
/// `S + s N_S = B + (d + s) N_B` exactly, so the sweep of `S` over heights `[lo, hi]` is the
/// base's over `[d + lo, d + hi]`: `N_S` is `N_B` where both factors `1 - k d` are positive,
/// which the offset's fold check proved over its box, `over` inside it
/// ([`Surface::unmoved_offset`], `Surface::offset`'s own fold). An offset placed or flipped, or unproved free of folds over `over`, and every
/// other procedural with no exact net, have none here ([`swept_net`] reads their fitted net).
fn exact_swept(
    surface: &Surface,
    over: &scx_num::extent2d::Extent2d,
) -> Option<(scx_nurbs_surface::NurbsSurface<3>, f64)> {
    let Some(o) = surface.unmoved_offset(*over) else {
        return surface.to_nurbs(over).ok().map(|n| (n, 0.0));
    };
    let (net, at) = exact_swept(o.base(), over)?;
    Some((net, at + o.distance().mm()))
}

/// The uv extent of the tangent-ended crease `edge` on the faces of `group` that use it, its
/// pcurves' boxes joined (closed form for lines, conics, a certified search otherwise:
/// [`scx_curve::Curve2::extent_over`]). `None` where a use has no pcurve or its extent is
/// not found, which refuses the sweep.
fn crease_extent(
    body: &Brep,
    edge: EdgeId,
    group: &[FaceId],
) -> Option<scx_num::extent2d::Extent2d> {
    let mut out: Option<scx_num::extent2d::Extent2d> = None;
    for &f in group {
        for u in body.face(f)?.uses() {
            if u.edge().id() != edge {
                continue;
            }
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let scale = [interval.min(), interval.max()]
                .map(|t| curve.point(t))
                .iter()
                .fold(1.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
            let e = curve.extent_over(interval.min(), interval.max(), 1e-12 * scale)?;
            out = Some(out.map_or(e, |o| o.union(e)));
        }
    }
    out
}

/// A NURBS `surface` extended ruled past each side by `reach` in length, keeping its
/// parameters (its parameter step each way read from the chord of the side across it), with
/// that step: the base [`extended_offset`] offsets and [`Read::sweep`] sweeps.
fn extended_base(surface: &Surface, reach: f64) -> Option<(Surface, Vec2)> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let d = n.domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    let p = |a: f64, b: f64| surface.point(scx_num::vector2d::Point2::new(a, b));
    let across_u = (p(u.max(), v.min()) - p(u.min(), v.min()))
        .length()
        .min((p(u.max(), v.max()) - p(u.min(), v.max())).length());
    let across_v = (p(u.min(), v.max()) - p(u.min(), v.min()))
        .length()
        .min((p(u.max(), v.max()) - p(u.max(), v.min())).length());
    if across_u <= 0.0 || across_v <= 0.0 {
        return None;
    }
    let step = Vec2::new(reach / across_u * u.length(), reach / across_v * v.length());
    let ext = d.expanded_vec(step)?;
    let wide = n
        .extended_over(ext, scx_nurbs_surface::SideContinuity::Ruled)
        .ok()?;
    Some((Surface::Nurbs(Arc::new(wide)), step))
}

/// The meet `met` turned to run as the source edge does at its start, with its span between
/// the hints (the second on past the first round a conic).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] for a NURBS meet's inversion.
fn turned(
    met: Curve,
    record: Option<Arc<Recorded>>,
    (curve, interval): (&Curve, Extent1d),
    hints: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Met>, OffsetError> {
    let Some(&along) = curve.jet::<1>(interval.min(), Approach::Above).d.first() else {
        return Ok(None);
    };
    let Some((at, _)) = curve_foot(&met, hints[0], budget, stop)? else {
        return Ok(None);
    };
    let Some(&ahead) = met.jet::<1>(at, Approach::Above).d.first() else {
        return Ok(None);
    };
    let met = if ahead.dot(along) < 0.0 {
        met.reversed()
    } else {
        met
    };
    let (Some((ta, _)), Some((tb, _))) = (
        curve_foot(&met, hints[0], budget, stop)?,
        curve_foot(&met, hints[1], budget, stop)?,
    ) else {
        return Ok(None);
    };
    let tb = match met {
        Curve::Circle(_) | Curve::Ellipse(_) if tb <= ta => tb + core::f64::consts::TAU,
        _ => tb,
    };
    Ok(Extent1d::new(ta, tb).map(|interval| Met {
        interval,
        curve: met,
        record,
    }))
}

/// The foot of `p` on `c`, a NURBS curve's by the certified search charged to `budget`
/// ([`Curve::invert_within`]): its parameter and distance. `None` where the curve has no
/// foot (a NURBS curve with a weight that is not positive), which refuses the crease.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] for the search's stop and budget.
fn curve_foot(
    c: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, OffsetError> {
    match c.invert_within(p, None, budget, stop) {
        Ok(i) => {
            let f = i.foot();
            Ok(Some((f.at, f.distance)))
        }
        Err(scx_curve::CurveError::Stopped) => Err(OffsetError::Stopped),
        Err(scx_curve::CurveError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(_) => Ok(None),
    }
}

/// A crease's image on the new layer: its curve, its span, and the record of a traced one
/// taken by the pin's sampled span test (`None`: exact, or within the resolution).
struct Met {
    curve: Curve,
    interval: Extent1d,
    record: Option<Arc<Recorded>>,
}

/// The share of the approximation tolerance the general intersector is asked to trace a
/// crease's meet within (scx-local replace's `TRACE_ASK`: its chords' sag is held within half
/// of what it is asked, and its bound a few times that sag).
const TRACE_ASK: f64 = 0.25;

/// A traced crease meet: its curve and the record of one taken by the sampled span test.
type Traced = (Curve, Option<Arc<Recorded>>);

/// Where two offsets with no closed-form meet cross (row `PF1049`; the pin's shell executive
/// meets them by its surface intersector, `SurfaceIntersector`, which marches the curve and
/// takes each span by its sampled test `test_span_accuracy`): the general intersector's
/// branch nearest the crease's ends moved up (`far`, the sum of their distances).
///
/// The pin makes no certified attempt: it takes every span by its sampled test. scx traces
/// the branch certified first (an scx improvement over the pin, not a retry: the branch is
/// one trace, read once). A branch within [`TRACE_ASK`] of the approximation tolerance is
/// taken as certified, with no record. A looser one is taken only where the pin's sampled
/// span test passes on its Hermite refit ([`general::refit`]), recorded Sampled owing
/// `Owed::TracedSpan` with its sampled deviation, as scx-local replace and the Boolean take
/// one (rows `BO40`, `PT16b`); a branch where the surfaces touch is not taken.
///
/// `None` (the crease refused) where the intersector refuses the pair, no branch is near,
/// or the refit's test fails.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] for the intersector's or the
/// refit's stop and budget; [`crate::OffsetDefect::NotFinite`] where the refit deviates by
/// no finite distance (PF1549).
fn traced_meet(
    [sa, sb]: [&Surface; 2],
    [ea, eb]: [&scx_num::extent2d::Extent2d; 2],
    far: impl Fn(&Curve, &mut Budget) -> Result<Option<f64>, OffsetError>,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, OffsetError> {
    use scx_ssi::SsiError;
    use scx_ssi::analytic::Contact;
    use scx_ssi::general::{self, OnSurface};
    // The intersector's refusal of the pair refuses the crease; a stop or a spent budget is
    // the call's.
    let ended = |e: SsiError| match e {
        SsiError::Stopped => Err(OffsetError::Stopped),
        SsiError::Budget(_) => Err(OffsetError::Exhausted),
        _ => Ok(None),
    };
    let within = res.approx();
    let traced = match general::intersect(
        sa,
        ea,
        sb,
        eb,
        [Accuracy::ZERO; 2],
        res,
        within * TRACE_ASK,
        budget,
        stop,
    ) {
        Ok(t) => t,
        Err(e) => return ended(e),
    };
    let mut nearest = None;
    for b in traced
        .branches
        .iter()
        .filter(|b| b.contact() == Contact::Transversal)
    {
        if let Some(d) = far(&Curve::Nurbs(Arc::clone(&b.curve)), budget)?
            && nearest.is_none_or(|(n, _)| d < n)
        {
            nearest = Some((d, b));
        }
    }
    let Some((_, branch)) = nearest else {
        return Ok(None);
    };
    let c = &branch.certificate;
    let loose = c.curve.to_surfaces() > within
        || c.on_surface
            .iter()
            .any(|o| matches!(o, OnSurface::Within(w) if *w > within));
    if !loose {
        return Ok(Some((Curve::Nurbs(Arc::clone(&branch.curve)), None)));
    }
    // Owed::TracedSpan: the pin's sampled span test, not a bound (module `sampled` of
    // scx-ssi's general intersector).
    let refit = match general::refit(
        &branch.curve,
        &branch.pcurves,
        branch.contact(),
        [sa, sb],
        within.mm(),
        budget,
        stop,
    ) {
        Ok(r) => r,
        Err(e) => return ended(e),
    };
    let Some((fit, _, taken)) = refit.filter(|(_, _, t)| t.owed == Owed::TracedSpan) else {
        return Ok(None);
    };
    // a non-finite deviation is a failed trace, refused as a defect: never a missing meet,
    // never a zero (exact) claim (PF1549)
    let record = sampled_record(taken.dev, Owed::TracedSpan)?;
    Ok(Some((Curve::Nurbs(Arc::new(fit)), Some(record))))
}

/// Where a traced crease image `curve` (a NURBS curve over its whole domain) crosses the plane
/// `pl`: the crossing nearest `near` (the source vertex), by the certified curve-surface
/// intersector. The plane is searched over a square about `near`'s foot as wide as the
/// curve's ends are from `near`. `None` where it does not cross.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; the intersector's other
/// refusals refuse the corner (`None`).
fn nurbs_on_plane(
    curve: &Curve,
    pl: &Plane,
    near: Point3,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, OffsetError> {
    use scx_surface::{CurveSurfaceHit, SurfaceError};
    let Curve::Nurbs(n) = curve else {
        return Ok(None);
    };
    let span = n.domain();
    let reach = [span.min(), span.max()]
        .map(|t| (curve.point(t) - near).length())
        .into_iter()
        .fold(0.0, f64::max);
    let foot = pl.invert(near, None).foot().at;
    let Some(on) = scx_num::extent2d::Extent2d::from_bounds(
        foot.x - reach,
        foot.y - reach,
        foot.x + reach,
        foot.y + reach,
    ) else {
        return Ok(None);
    };
    let hits = match scx_surface::intersect_curve(
        curve,
        &span,
        &Surface::Plane(*pl),
        &on,
        res,
        budget,
        stop,
    ) {
        Ok(h) => h,
        Err(SurfaceError::Stopped) => return Err(OffsetError::Stopped),
        Err(SurfaceError::Exhausted(_)) => return Err(OffsetError::Exhausted),
        Err(_) => return Ok(None),
    };
    Ok(hits
        .into_iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => Some(point),
            CurveSurfaceHit::Overlap { .. } => None,
        })
        .min_by(|a, b| (*a - near).length().total_cmp(&(*b - near).length())))
}

/// The fitted pcurves of a layer's face, each accepted only where its certified gap is within
/// D10's sum, so no edge's accuracy is raised (as the Boolean's `imprint::certified` takes
/// them): an unproven fit, or one past the edge's reach plus the zone, refuses the crease,
/// named by its sheet edge (`back` of the fitted edge).
fn held_fits(
    fitted: &[scx_brep::FittedUse],
    back: impl Fn(EdgeId) -> EdgeId,
) -> Result<(), OffsetError> {
    match fitted.iter().find(|u| !u.proved || u.raise.is_some()) {
        Some(u) => Err(sheet(SheetWhy::Crease { edge: back(u.edge) })),
        None => Ok(()),
    }
}

/// Whether the face has a crease's use.
fn creased(face: scx_brep::Face<'_>, kinds: &BTreeMap<EdgeId, Kind>) -> bool {
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .any(|u| matches!(kinds.get(&u.edge().id()), Some(Kind::Crease(_))))
}

/// `t` moved by whole turns to lie nearest `to`.
fn nearest_turn(t: f64, to: f64) -> f64 {
    let turn = core::f64::consts::TAU;
    t + ((to - t) / turn).round() * turn
}

/// The point where the circle or ellipse `conic` crosses the plane through `origin` across
/// `n`, nearest `near`; `None` where it does not cross it (it misses it, or lies in a plane
/// parallel to it). The conic is read as `c + X cos t + Y sin t`, the frame its own points at
/// `0`, `pi / 2` and `pi` give, so the crossing is the closed form of
/// `n . (c - origin) + (n . X) cos t + (n . Y) sin t = 0`.
fn conic_on_plane(conic: &Curve, origin: Point3, n: Vec3, near: Point3) -> Option<Point3> {
    use scx_num::fmath::{acos, atan2, cos, hypot, sin};
    let half = core::f64::consts::FRAC_PI_2;
    let (p0, p1, p2) = (
        conic.point(0.0),
        conic.point(half),
        conic.point(core::f64::consts::PI),
    );
    let c = p0 + (p2 - p0) * 0.5;
    let (x, y) = (p0 - c, p1 - c);
    let (a, b) = (n.dot(x), n.dot(y));
    let r = hypot(a, b);
    if r <= SAME * x.length().max(y.length()) {
        return None;
    }
    let k = -n.dot(c - origin) / r;
    if k.abs() > 1.0 {
        return None;
    }
    let (phi, w) = (atan2(b, a), acos(k));
    [phi + w, phi - w]
        .into_iter()
        .map(|t| c + x * cos(t) + y * sin(t))
        .min_by(|p, q| (*p - near).length().total_cmp(&(*q - near).length()))
}

impl Layer {
    /// The sheet's own geometry.
    fn own(body: &Brep) -> Self {
        let faces = body
            .faces()
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        let edges = body.edges().map(|e| (e.id(), e.shape().clone())).collect();
        let points = body.vertices().map(|v| (v.id(), v.point())).collect();
        Self {
            faces,
            edges,
            points,
            bounds: BTreeMap::new(),
            records: BTreeMap::new(),
        }
    }

    /// Writes this layer over the sheet's own records in `draft` (ids kept), and the faces'
    /// pcurves on it.
    fn write_over(
        &self,
        draft: &mut Draft,
        body: &Brep,
        faces: &[FaceId],
        kinds: &BTreeMap<EdgeId, Kind>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<(), OffsetError> {
        for (&v, &p) in &self.points {
            let rec = draft.vertex_mut(v).ok_or_else(defect)?;
            rec.point = p;
            rec.accuracy = None;
        }
        for (&e, shape) in &self.edges {
            let rec = draft.edge_mut(e).ok_or_else(defect)?;
            rec.shape = shape.clone();
            rec.accuracy = self.records.get(&e).cloned();
        }
        for (&f, s) in &self.faces {
            draft.face_mut(f).ok_or_else(defect)?.surface = s.clone();
        }
        for &f in faces {
            // A spline face's net is on the source's uv: its pcurves are the source's, each
            // use of a fitted image recording the fit's gap.
            if let Some(surface) = self.faces.get(&f).filter(|s| is_spline(s)) {
                let face = body.face(f).ok_or_else(defect)?;
                if creased(face, kinds) {
                    let loops = self.spline_loops(draft, face, surface, kinds, Some, cx, budget)?;
                    draft.face_mut(f).ok_or_else(defect)?.loops = loops;
                    continue;
                }
                let rec = draft.face_mut(f).ok_or_else(defect)?;
                for u in rec.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                    if let Some(b) = self.bounds.get(&u.edge) {
                        u.bound = Some(Arc::clone(b));
                    }
                    // A rim cut short where a crease meets its wall runs over part of it.
                    if let (
                        UseGeom::Pcurve { interval, .. },
                        Some(EdgeShape::Curve { interval: here, .. }),
                    ) = (&mut u.geom, self.edges.get(&u.edge))
                    {
                        *interval = *here;
                    }
                }
                continue;
            }
            // A traced crease image has no exact pcurve: it is fitted (a use with an exact
            // one does no fitting work).
            let fitted = draft
                .write_pcurves_fitting(f, cx.doc, cx.settings.proofs, budget, cx.stop)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
            held_fits(&fitted, |e| e)?;
        }
        Ok(())
    }

    /// The loops of the spline face `face` on this layer's net `surface`, its edges named by
    /// `id`. The net is on the source's uv: each use keeps the source's pcurve over its edge's
    /// interval here (a rim cut short where a crease meets its wall runs over part of it), with
    /// the gap of a fitted image. A crease's image is its offsets' meet, off the source's uv:
    /// a face with one has its loops written by the fitting writer, the other uses given
    /// (row `PF715`).
    #[allow(clippy::too_many_arguments)]
    fn spline_loops(
        &self,
        draft: &Draft,
        face: scx_brep::Face<'_>,
        surface: &Surface,
        kinds: &BTreeMap<EdgeId, Kind>,
        id: impl Fn(EdgeId) -> Option<EdgeId>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Vec<LoopRecord>, OffsetError> {
        let crease = |e: EdgeId| matches!(kinds.get(&e), Some(Kind::Crease(_)));
        let geom = |e: EdgeId, g: &UseGeom| match (g, self.edges.get(&e)) {
            (UseGeom::Pcurve { curve, .. }, Some(EdgeShape::Curve { interval, .. })) => {
                UseGeom::Pcurve {
                    curve: curve.clone(),
                    interval: *interval,
                }
            }
            _ => g.clone(),
        };
        if !creased(face, kinds) {
            return face
                .loops()
                .map(|lp| {
                    lp.uses()
                        .map(|u| {
                            let e = u.edge().id();
                            let mut used = EdgeUse::new(id(e)?, u.sense(), geom(e, u.geom()));
                            used.bound = self.bounds.get(&e).cloned();
                            Some(used)
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(LoopRecord::new)
                })
                .collect::<Option<Vec<_>>>()
                .ok_or_else(defect);
        }
        let mut given = Vec::new();
        let mut loops = Vec::new();
        for lp in face.loops() {
            let mut uses = Vec::new();
            for u in lp.uses() {
                let e = u.edge().id();
                let to = id(e).ok_or_else(defect)?;
                uses.push((to, u.sense()));
                if crease(e) {
                    continue;
                }
                if let UseGeom::Pcurve { curve, interval } = geom(e, u.geom()) {
                    given.push(Given {
                        edge: to,
                        sense: u.sense(),
                        pcurve: curve,
                        interval,
                        bound: self.bounds.get(&e).cloned(),
                    });
                }
            }
            loops.push(uses);
        }
        let (records, fitted) = draft
            .fitted_loops(
                surface,
                &loops,
                &given,
                cx.doc,
                cx.settings.proofs,
                budget,
                cx.stop,
            )
            .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
        held_fits(&fitted, |n| {
            face.loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.edge().id())
                .find(|&e| id(e) == Some(n))
                .unwrap_or(n)
        })?;
        Ok(records)
    }

    fn point(&self, v: VertexId) -> Result<Point3, OffsetError> {
        self.points.get(&v).copied().ok_or_else(defect)
    }

    /// The diagonal of the box round this layer's vertices and its edges' midpoints.
    fn size(&self) -> f64 {
        let mut pts: Vec<Point3> = self.points.values().copied().collect();
        pts.extend(self.edges.values().filter_map(mid_point));
        diagonal(&pts)
    }

    /// The diagonal of the box round this layer's images of the rim edges `uses` (their
    /// ends and midpoints).
    fn run_size(&self, uses: &[Rim]) -> f64 {
        let mut pts = Vec::new();
        for r in uses {
            if let Some(EdgeShape::Curve { curve, interval }) = self.edges.get(&r.edge) {
                for k in 0..4 {
                    pts.push(curve.point(interval.min() + interval.length() * f64::from(k) / 4.0));
                }
            }
        }
        diagonal(&pts)
    }
}

fn mid_point(shape: &EdgeShape) -> Option<Point3> {
    match shape {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(interval.min() + interval.length() / 2.0))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The diagonal of the box round `pts`.
fn diagonal(pts: &[Point3]) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in pts {
        for ((l, h), c) in lo.iter_mut().zip(hi.iter_mut()).zip([p.x, p.y, p.z]) {
            *l = l.min(c);
            *h = h.max(c);
        }
    }
    lo.iter()
        .zip(&hi)
        .map(|(l, h)| (h - l) * (h - l))
        .sum::<f64>()
        .sqrt()
}

/// Writes the solid into `draft`: the new layer's records, the sides of both layers, the
/// up edges and the walls. `layers` is `[kept, new]`; `kept_low` says the kept layer is
/// the low one. Returns the records written.
fn build(
    draft: &mut Draft,
    body: &Brep,
    read: &Read,
    layers: [&Layer; 2],
    [kept_h, new_h]: [f64; 2],
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Built, OffsetError> {
    let kept_low = kept_h < new_h;
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let lineage = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
    let pcurve = |e| OffsetError::Defect(OffsetDefect::Pcurve(e));
    let [kept, new] = layers;
    let first = body.faces().next().ok_or_else(defect)?;
    let outside = first.record().sides[0];
    let region: RegionId = draft.add_region(true).map_err(table)?;
    let solid: ShellId = draft.add_shell(ShellRecord::new(region)).map_err(table)?;
    let mut work: u64 = 2;
    // A closed sheet bounds a void: its inner layer faces a cavity, a second shell of the
    // solid on the other side.
    let closed = read.chains.is_empty();
    let (material, cavity) = if closed {
        let material = draft.add_shell(ShellRecord::new(region)).map_err(table)?;
        let void = draft.add_region(false).map_err(table)?;
        let cavity = draft.add_shell(ShellRecord::new(void)).map_err(table)?;
        work += 3;
        (material, cavity)
    } else {
        (solid, outside)
    };
    let (low, high) = if kept_low { (kept, new) } else { (new, kept) };
    let outer_low = closed && low.size() > high.size();
    let sides = |is_low: bool, sigma: f64| {
        let (out, mat) = if closed && is_low != outer_low {
            (cavity, material)
        } else {
            (outside, solid)
        };
        let front_out = if is_low { sigma < 0.0 } else { sigma > 0.0 };
        if front_out { [out, mat] } else { [mat, out] }
    };
    let mut nv: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for v in body.vertices() {
        let id = draft
            .add_vertex(VertexRecord::new(new.point(v.id())?))
            .map_err(table)?;
        draft
            .derive(id, Origin::Offset(Entity::Vertex(v.id())))
            .map_err(lineage)?;
        nv.insert(v.id(), id);
        work += 1;
    }
    let mut ne: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut nf: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for e in body.edges() {
        let [a, b] = e.ends();
        let (Some(&na), Some(&nb), Some(shape)) = (nv.get(&a), nv.get(&b), new.edges.get(&e.id()))
        else {
            return Err(defect());
        };
        let mut geom = EdgeGeom::new(shape.clone(), [na, nb]);
        geom.accuracy = new.records.get(&e.id()).cloned();
        let id = draft.add_edge(geom).map_err(table)?;
        draft
            .derive(id, Origin::Offset(Entity::Edge(e.id())))
            .map_err(lineage)?;
        ne.insert(e.id(), id);
        work += 1;
    }
    for face in body.faces() {
        let f = face.id();
        let sigma = sigma_of(&read.sigma, f)?;
        let surface = new.faces.get(&f).ok_or_else(defect)?.clone();
        let records = if is_spline(&surface) {
            new.spline_loops(
                draft,
                face,
                &surface,
                &read.kinds,
                |e| ne.get(&e).copied(),
                cx,
                budget,
            )?
        } else {
            let loops: Vec<Vec<(EdgeId, Sense)>> = face
                .loops()
                .map(|lp| {
                    lp.uses()
                        .map(|u| ne.get(&u.edge().id()).map(|&e| (e, u.sense())))
                        .collect::<Option<Vec<_>>>()
                })
                .collect::<Option<Vec<_>>>()
                .ok_or_else(defect)?;
            // A traced crease image has no exact pcurve: it is fitted (a use with an exact
            // one does no fitting work, and is written as `exact_loops` writes it).
            let (records, fitted) = draft
                .fitted_loops(
                    &surface,
                    &loops,
                    &[],
                    cx.doc,
                    cx.settings.proofs,
                    budget,
                    cx.stop,
                )
                .map_err(pcurve)?;
            held_fits(&fitted, |n| {
                ne.iter()
                    .find_map(|(&old, &new)| (new == n).then_some(old))
                    .unwrap_or(n)
            })?;
            records
        };
        let id = draft
            .add_face(FaceRecord::new(surface, sides(!kept_low, sigma), records))
            .map_err(table)?;
        nf.insert(f, id);
        draft
            .derive(id, Origin::Offset(Entity::Face(f)))
            .map_err(lineage)?;
        work += 1;
        draft.face_mut(f).ok_or_else(defect)?.sides = sides(kept_low, sigma);
    }
    let low_v = |v: VertexId| {
        if kept_low {
            Some(v)
        } else {
            nv.get(&v).copied()
        }
    };
    let high_v = |v: VertexId| {
        if kept_low {
            nv.get(&v).copied()
        } else {
            Some(v)
        }
    };
    let low_e = |e: EdgeId| {
        if kept_low {
            Some(e)
        } else {
            ne.get(&e).copied()
        }
    };
    let high_e = |e: EdgeId| {
        if kept_low {
            ne.get(&e).copied()
        } else {
            Some(e)
        }
    };
    // The up edges, one per vertex where walls change (shared by the two walls there).
    let mut ups: BTreeMap<VertexId, EdgeId> = BTreeMap::new();
    for chain in &read.chains {
        let ends: Vec<VertexId> = match chain.ends {
            Ends::Ring => Vec::new(),
            Ends::Seam => vec![chain.first()?.from],
            Ends::Open => vec![chain.first()?.from, chain.last()?.to],
        };
        for v in ends {
            if ups.contains_key(&v) {
                continue;
            }
            let (p, q) = (low.point(v)?, high.point(v)?);
            let line = Line::new(p, q - p).map_err(|_| defect())?;
            let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
            let (Some(a), Some(b)) = (low_v(v), high_v(v)) else {
                return Err(defect());
            };
            let up = draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval: unit,
                    },
                    [a, b],
                ))
                .map_err(table)?;
            draft.derive(up, Origin::Vertex(v)).map_err(lineage)?;
            ups.insert(v, up);
            work += 1;
        }
    }
    // The walls, each with its front away from the solid.
    for chain in &read.chains {
        let extruded;
        let wall = match &chain.wall {
            Wall::On(s) => s,
            Wall::Extruded { along, rate } => {
                // The rim's own curve slid along `along` over the layers' heights read on it.
                let r = chain.first()?;
                let Some(EdgeShape::Curve { curve, interval }) =
                    body.edge(r.edge).map(scx_brep::Edge::shape)
                else {
                    return Err(defect());
                };
                let (a, b) = (kept_h * rate, new_h * rate);
                let heights = Extent1d::new(a.min(b), a.max(b)).ok_or_else(defect)?;
                // A closed rim (its one edge round the whole loop, `Ends::Seam`) is a whole
                // turn of the ellipse, a fact of the topology; its interval is one turn only to
                // the rounding of its ends (a trim on a plane tilted about a general axis gives
                // `2 pi` plus or minus an ulp), which the extrusion read as past a turn or as
                // short of closing round the seam. Its wall is the extrusion over exactly one
                // turn from the rim's start, stated as such (`min + 2 pi`): periodic, its seam
                // at the rim's.
                let range = if chain.ends == Ends::Seam {
                    let from = interval.min();
                    Extent1d::new(from, from + core::f64::consts::TAU).ok_or_else(defect)?
                } else {
                    *interval
                };
                let e = scx_surface::Extrusion::new(curve, range, *along, heights)
                    .map_err(|_| sheet(SheetWhy::Wall { edge: r.edge }))?;
                extruded = Surface::Procedural(Arc::new(
                    scx_surface::Procedural::new(e)
                        .map_err(|_| sheet(SheetWhy::Wall { edge: r.edge }))?,
                ));
                &extruded
            }
            Wall::Ruled => {
                let r = chain.first()?;
                let (Some(low_id), Some(high_id), Some(&start), Some(&end)) = (
                    low_e(r.edge),
                    high_e(r.edge),
                    ups.get(&r.from),
                    ups.get(&r.to),
                ) else {
                    return Err(defect());
                };
                let (
                    Some(EdgeShape::Curve { curve: a, interval }),
                    Some(EdgeShape::Curve { curve: b, .. }),
                ) = (low.edges.get(&r.edge), high.edges.get(&r.edge))
                else {
                    return Err(defect());
                };
                let edges = WallEdges {
                    low: low_id,
                    high: high_id,
                    start,
                    end,
                };
                let (surface, lp) = spline_rim::ruled([a, b], *interval, r.travel, &edges)
                    .ok_or_else(|| sheet(SheetWhy::Wall { edge: r.edge }))?;
                let w = draft
                    .add_face(FaceRecord::new(surface, [outside, solid], vec![lp]))
                    .map_err(table)?;
                draft.derive(w, Origin::Edge(r.edge)).map_err(lineage)?;
                work += 1;
                continue;
            }
        };
        let low_run = chain
            .uses
            .iter()
            .map(|r| low_e(r.edge).map(|e| (e, r.travel)))
            .collect::<Option<Vec<_>>>()
            .ok_or_else(defect)?;
        let high_run = chain
            .uses
            .iter()
            .rev()
            .map(|r| high_e(r.edge).map(|e| (e, r.travel.reversed())))
            .collect::<Option<Vec<_>>>()
            .ok_or_else(defect)?;
        let loops = match chain.ends {
            Ends::Ring => {
                // The outer loop first: the wider of the two rims.
                if low.run_size(&chain.uses) >= high.run_size(&chain.uses) {
                    vec![low_run, high_run]
                } else {
                    vec![high_run, low_run]
                }
            }
            Ends::Seam | Ends::Open => {
                let start = chain.first()?.from;
                let end = chain.last()?.to;
                let (Some(&up_a), Some(&up_b)) = (ups.get(&start), ups.get(&end)) else {
                    return Err(defect());
                };
                let mut lp = low_run;
                lp.push((up_b, Sense::Forward));
                lp.extend(high_run);
                lp.push((up_a, Sense::Reversed));
                vec![lp]
            }
        };
        let records = draft.exact_loops(wall, &loops, cx.doc).map_err(pcurve)?;
        let w = draft
            .add_face(FaceRecord::new(wall.clone(), [outside, solid], records))
            .map_err(table)?;
        draft
            .derive(w, Origin::Edge(chain.first()?.edge))
            .map_err(lineage)?;
        work += 1;
    }
    Ok(Built {
        work,
        faces: nf,
        edges: ne,
    })
}

/// What [`build`] made: its work, and the new layer's face and edge for each of the sheet's.
struct Built {
    work: u64,
    faces: BTreeMap<FaceId, FaceId>,
    edges: BTreeMap<EdgeId, EdgeId>,
}
