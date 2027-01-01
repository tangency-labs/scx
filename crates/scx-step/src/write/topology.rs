// Written for solidcorex. Apache-2.0.
//! A body as ISO 10303-42 topology. Each solid region becomes a `MANIFOLD_SOLID_BREP`, or a
//! `BREP_WITH_VOIDS` when voids lie inside it (each void's `CLOSED_SHELL` through an
//! `ORIENTED_CLOSED_SHELL`); the sheets (shells whose faces have the same shell on both sides)
//! become one `SHELL_BASED_SURFACE_MODEL` of `OPEN_SHELL`s, and the closed surfaces (shells
//! round a region that holds no material) one of `CLOSED_SHELL`s.
//!
//! - **Every face is written.** A face lies in a solid's shell, is a sheet, or lies between two
//!   regions without material ([`Piece`]); a body with any other face is refused
//!   ([`BodyCause::FaceLeftOut`]), never written without it. What is kept is the faces and the
//!   closed skins, each facing out of what it encloses. Which hollows of one body share a wall
//!   is not stated by the file, so a reader need not find the same regions again.
//! - **Sides.** Every face of a solid is written with its normal out of the material, and its
//!   loops run counter-clockwise about that normal (ISO 10303-42 `face_bound`): a face whose
//!   natural normal points into the material has its loops and edges turned. The face's
//!   `same_sense` says whether the written normal is the STEP surface's own.
//! - **Edges.** Each `EDGE_CURVE` runs from the edge's first vertex to its second on the edge's
//!   curve, `same_sense` true (the curve keeps its parameter). A collapsed edge (a pole) has no
//!   STEP form: its uses are left out, and a loop of nothing else is a `VERTEX_LOOP`.
//! - **A sphere's seam** is no edge of the solid. Where it runs from pole to pole, alone on a whole
//!   sphere or through the holes that lie across it, the face is bounded by a `VERTEX_LOOP` at a
//!   pole and a loop for each rim ([`Item::unseamed`]).
//! - **Pcurves** are not written: the edge's 3-D curve and the surface say everything, and a
//!   reader that wants a pcurve fits one.
//! - **Edges of more than two uses.** Where a solid touches itself along a line, or two solids
//!   meet along one, the edge has more than two solid uses. Each sector of material round it is
//!   written as an `EDGE_CURVE` of its own (the same curve and vertices), bounded by the two
//!   faces that meet across that sector, so every `EDGE_CURVE` has two uses.
//! - **A face that winds round its surface** (a thread's cylinder) is written in pieces of less
//!   than a turn, and the edges its cuts cross in parts ([`wound`]): in the file alone.
//! - **Nothing is shared between solids.** A face between two solids is written once for each.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Fin, RegionId, Shell, Use,
    UseGeom, VertexId,
};
use scx_curve::Curve;
use scx_mass::outer_shell;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::geom::{self as g, Placement};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};
use scx_surface::{Definition, NetProof, Procedural, Surface, TorusPart};

use super::error::{BodyCause, Unwritable};
use super::geometry;
use crate::solids::ENTRIES;

mod ball;
mod wound;

pub use wound::Uncut;

/// Why a body is not written.
pub(crate) enum Fault {
    Body(BodyCause),
    Exchange(P21Error),
    /// The trial of a sweep's face is spent or stopped ([`Item::pace`]).
    Ended,
}

impl From<P21Error> for Fault {
    fn from(e: P21Error) -> Self {
        Self::Exchange(e)
    }
}

impl From<BodyCause> for Fault {
    fn from(c: BodyCause) -> Self {
        Self::Body(c)
    }
}

type Result<T> = core::result::Result<T, Fault>;

fn s() -> Param {
    Param::Str(String::new())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

fn boolean(b: bool) -> Param {
    Param::Enum(if b { "T" } else { "F" }.to_owned())
}

fn list(ids: Vec<u64>) -> Param {
    Param::List(ids.into_iter().map(r).collect())
}

/// What a body wrote.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Out {
    /// The `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS` of each solid region, in region order,
    /// or the single `CSG_SOLID` where a checked primitive takes their place.
    pub solids: Vec<u64>,
    /// The `SHELL_BASED_SURFACE_MODEL` of the open shells, if there are any.
    pub sheets: Option<u64>,
    /// The `SHELL_BASED_SURFACE_MODEL` of the closed surfaces' `CLOSED_SHELL`s, if there are
    /// any: a model of its own, since a reader takes a closed shell beside open ones for a
    /// solid (the pin's `closed_sheets`, #35269).
    pub closed: Option<u64>,
    /// The first id the surface models' entities have, if there are any: what is at or past
    /// it is a surface model's.
    pub sheets_from: Option<u64>,
    /// Each face written and its `ADVANCED_FACE`, in the order written.
    pub faces: Vec<(FaceId, u64)>,
    /// Each `EDGE_CURVE` written and its recorded accuracy in mm, where it has one.
    pub edges: Vec<(EdgeId, u64, Option<f64>)>,
    /// Each `VERTEX_POINT` written and its recorded accuracy in mm, where it has one.
    pub vertices: Vec<(VertexId, u64, Option<f64>)>,
    /// Each procedural face written as its net where the net is not proved within the
    /// resolution over the face, with the net's gap in mm (`None` where the face's uv box
    /// reaches past the net's domain).
    pub loose: Vec<(FaceId, Option<f64>)>,
    /// Each procedural face written as its net and the net's proof state, once per time the
    /// face is written (the writer's provenance reads it, PF3480).
    pub nets: Vec<(FaceId, NetProof)>,
    /// The other entities of a face or an edge written in several, by the first of them.
    pub rest: BTreeMap<u64, Vec<u64>>,
    /// The surface of each face written in several, by the first of them.
    pub surfaces: BTreeMap<u64, u64>,
    /// Each vertex that a cut put on an edge, farther from the cut than the resolution, mm.
    pub cuts: Vec<(u64, f64)>,
    /// Each face that winds round its surface and is written whole.
    pub uncut: Vec<(u64, Uncut)>,
}

impl Out {
    /// The entities of the face or edge whose first is `first`.
    pub fn all_of(&self, first: u64) -> Vec<u64> {
        let rest = self.rest.get(&first).into_iter().flatten().copied();
        core::iter::once(first).chain(rest).collect()
    }

    /// The faces written, each that is written in several by the first of them: once for each
    /// time the body's face is in the file.
    pub fn whole_faces(&self) -> Vec<(FaceId, u64)> {
        firsts(&self.faces, &self.rest)
    }
}

/// `written` without the entities that are in `rest`: those after the first of a face or edge.
fn firsts<I: Copy>(written: &[(I, u64)], rest: &BTreeMap<u64, Vec<u64>>) -> Vec<(I, u64)> {
    let later: BTreeSet<u64> = rest.values().flatten().copied().collect();
    let first = written.iter().filter(|w| !later.contains(&w.1));
    first.copied().collect()
}

/// The edges and vertices of a body that something else in the file refers to (its PMI).
#[derive(Clone, Debug, Default)]
pub(crate) struct Named {
    pub edges: BTreeSet<EdgeId>,
    pub vertices: BTreeSet<VertexId>,
    /// The faces and edges that a kept record names, which takes one entity: they are not written
    /// in parts.
    pub single_faces: BTreeSet<FaceId>,
    pub single_edges: BTreeSet<EdgeId>,
}

/// The state of one item (a solid or the sheets): what is written once for each entity.
struct Item<'a> {
    w: &'a mut Writer,
    b: &'a Brep,
    face_name: &'a dyn Fn(FaceId) -> String,
    /// The edges and vertices something else in the file refers to: a sphere's seam among
    /// them, or with a pole among them, is written.
    named: &'a Named,
    /// The distance uncertainty the file states, in mm: what a reader may take for one point.
    uncertainty: f64,
    /// What the feet of a ball's rims are charged to, and what stops their search.
    search: (&'a mut Budget, &'a Stop),
    /// Whether to stop, for a face that is only tried: asked for each use of an edge, before
    /// it is collected and before it is written, before a spline is prepared, and for each
    /// control point; `search` pays for each. `None` where a body
    /// is written.
    pace: Option<&'a dyn Fn() -> bool>,
    vertices: BTreeMap<VertexId, u64>,
    /// Each `EDGE_CURVE` by its edge and the radial sector it bounds ([`sector`]).
    edges: BTreeMap<(EdgeId, usize), Arc<[u64]>>,
    /// How the faces that wind round their surfaces are cut, and what of the cuts is written.
    cuts: &'a wound::Cuts,
    nodes: BTreeMap<usize, u64>,
    lines: BTreeMap<(FaceId, usize), u64>,
    stretches: BTreeMap<(FaceId, usize), Arc<[u64]>>,
    /// Whether an edge of more than two uses has an `EDGE_CURVE` for each sector ([`sector`]):
    /// not in a piece whose faces are not all of a shell, where one edge joins them.
    sectors: bool,
    out: &'a mut Out,
    /// How many entities a test lets it write before the stop is set.
    #[cfg(test)]
    stops_at: usize,
}

/// A body's items as both exchange formats write them: each solid region's outer shell with
/// its voids' linings, in region order, every shell that holds a sheet face, in region then
/// shell order, and the pieces of faces between two regions without material. Every face of
/// the body is in one of them.
#[derive(Debug)]
#[non_exhaustive]
pub struct Layout<'b> {
    /// Each solid region: its outer shell and its voids' linings, in shell id order.
    pub solids: Vec<(Shell<'b>, Vec<Shell<'b>>)>,
    /// The shells that hold sheet faces (faces with the same shell on both sides).
    pub sheets: Vec<Shell<'b>>,
    /// The faces between two regions without material: closed surfaces first, then the rest.
    pub pieces: Vec<Piece<'b>>,
}

/// Connected faces between two regions that hold no material.
///
/// - **A closed surface**: the outer shell of a bounded region without material, where nothing
///   else bounds the region from outside (a solid turned into a surface; the pin's
///   `Layout::closed_sheets`). A face between two such regions is in the piece of each, as a
///   face between two solids is written for each.
/// - **Any other**: a wall that closes a hollow only together with a solid's faces (a lid on a
///   cup's mouth, or a skin that a solid inside touches along edges). It is closed where each
///   of its edges has two uses in it, and its sides are then those towards what it encloses.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Piece<'b> {
    /// The faces, each with the side the written normal points away from.
    pub faces: Vec<(Face<'b>, FaceSide)>,
    /// Whether the faces close.
    pub closed: bool,
    /// Whether they are the whole outer shell of a region.
    whole: bool,
}

/// The items of `b` ([`Layout`]). `budget` and `stop` serve the volume sign that tells a
/// solid's outer shell from its voids' (only where a region has several shells).
///
/// # Errors
///
/// [`BodyCause::WireOrVertex`] for a shell with wires or lone vertices,
/// [`BodyCause::NoOuterShell`] for a region whose outer shell is not certified,
/// [`BodyCause::Sign`] where the sign fails, and [`BodyCause::FaceLeftOut`] for a face none of
/// the items holds (material all round the body).
pub fn layout<'b>(
    b: &'b Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> core::result::Result<Layout<'b>, BodyCause> {
    let mut out = Layout {
        solids: Vec::new(),
        sheets: Vec::new(),
        pieces: Vec::new(),
    };
    for region in b.regions() {
        for shell in region.shells() {
            if shell.wires().len() > 0 || shell.lone_vertices().len() > 0 {
                return Err(BodyCause::WireOrVertex {
                    at: Entity::Shell(shell.id()),
                });
            }
            if shell.faces().any(|(f, _)| sheet(f)) {
                out.sheets.push(shell);
            }
        }
        if !region.is_solid() || region.is_outside() {
            continue;
        }
        let shells: Vec<Shell<'_>> = region.shells().collect();
        out.solids
            .push(split(b, region.id(), &shells, budget, stop)?);
    }
    // perf: one look at both sides of every face of a written body, so that none is left out
    let mut walls = BTreeSet::new();
    for face in b.faces().filter(|f| !sheet(*f)) {
        let regions = FaceSide::BOTH.map(|side| face.shell(side).region());
        if regions.iter().any(|r| r.is_solid() && r.is_outside()) {
            return Err(BodyCause::FaceLeftOut {
                at: Entity::Face(face.id()),
            });
        }
        if in_surface_model(face) {
            walls.insert(face.id());
        }
    }
    if !walls.is_empty() {
        out.pieces = pieces(b, &walls, budget, stop)?;
    }
    Ok(out)
}

/// The [`Piece`]s of `walls`, the faces of `b` between two regions without material.
fn pieces<'b>(
    b: &'b Brep,
    walls: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> core::result::Result<Vec<Piece<'b>>, BodyCause> {
    let mut out = Vec::new();
    let mut left = walls.clone();
    for region in b.regions().filter(|r| !r.is_solid() && !r.is_outside()) {
        // The shells that bound the region: one of sheets alone bounds nothing.
        let shells: Vec<Shell<'_>> = region
            .shells()
            .filter(|s| s.faces().any(|(f, _)| !sheet(f)))
            .collect();
        if !shells
            .iter()
            .any(|s| s.faces().any(|(f, _)| walls.contains(&f.id())))
        {
            continue;
        }
        let (outer, _) = split(b, region.id(), &shells, budget, stop)?;
        let faces: Vec<_> = outer.faces().filter(|(f, _)| !sheet(*f)).collect();
        if faces.iter().all(|(f, _)| walls.contains(&f.id())) {
            for (f, _) in &faces {
                left.remove(&f.id());
            }
            out.push(Piece {
                faces,
                closed: true,
                whole: true,
            });
        }
    }
    let mut rest = Vec::new();
    while let Some(first) = left.pop_first() {
        let mut found = vec![first];
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        let mut next = 0;
        while let Some(face) = found.get(next).and_then(|&f| b.face(f)) {
            next += 1;
            for u in face.loops().flat_map(scx_brep::Loop::uses) {
                let edge = u.edge();
                if matches!(edge.geometry().shape, EdgeShape::Collapsed) {
                    continue;
                }
                *uses.entry(edge.id()).or_default() += 1;
                found.extend(edge.fins().map(|f| f.face).filter(|f| left.remove(f)));
            }
        }
        found.sort_unstable();
        let faces: Vec<Face<'b>> = found.iter().filter_map(|&f| b.face(f)).collect();
        let closed = uses.values().all(|&n| n == 2);
        rest.push(Piece {
            closed,
            // An open piece has its natural normals, as a sheet has.
            faces: if closed {
                inside(b, &faces)?
            } else {
                faces.into_iter().map(|f| (f, FaceSide::Back)).collect()
            },
            whole: false,
        });
    }
    rest.sort_by_key(|p: &Piece<'_>| !p.closed);
    out.extend(rest);
    Ok(out)
}

/// `faces`, a connected closed piece of `b`, each with its side towards what the piece
/// encloses.
///
/// Such a piece parts space in two, and a region is outside it where a way leads there from
/// the body's outside through none of its faces: from region to region through any other face,
/// a solid's too. So the regions inside need not be one (a solid whose edges lie on the skin
/// parts them), nor those outside (the piece may lie in a larger hollow). Decided on the
/// body's own records, no volume read.
///
/// # Errors
///
/// [`BodyCause::NoOuterShell`] naming a face with not exactly one side outside, or one whose
/// sides so chosen run an edge the way its neighbour does: the piece's sides are not known.
fn inside<'b>(
    b: &'b Brep,
    faces: &[Face<'b>],
) -> core::result::Result<Vec<(Face<'b>, FaceSide)>, BodyCause> {
    let skin: BTreeSet<FaceId> = faces.iter().map(|f| f.id()).collect();
    // perf: one pass over the body's faces per closed piece that is no region's whole shell
    let mut ways: BTreeMap<RegionId, Vec<RegionId>> = BTreeMap::new();
    for face in b.faces().filter(|f| !skin.contains(&f.id())) {
        let [x, y] = FaceSide::BOTH.map(|side| face.shell(side).region().id());
        if x != y {
            ways.entry(x).or_default().push(y);
            ways.entry(y).or_default().push(x);
        }
    }
    let mut next: Vec<RegionId> = b
        .regions()
        .filter(|r| r.is_outside())
        .map(scx_brep::Region::id)
        .collect();
    let mut outside: BTreeSet<RegionId> = next.iter().copied().collect();
    while let Some(r) = next.pop() {
        for &to in ways.get(&r).into_iter().flatten() {
            if outside.insert(to) {
                next.push(to);
            }
        }
    }
    let mut runs: BTreeSet<(EdgeId, bool)> = BTreeSet::new();
    let mut out = Vec::with_capacity(faces.len());
    for &face in faces {
        let unknown = || BodyCause::NoOuterShell {
            at: Entity::Face(face.id()),
        };
        let within = |side| !outside.contains(&face.shell(side).region().id());
        let side = match FaceSide::BOTH.map(within) {
            [true, false] => FaceSide::BOTH[0],
            [false, true] => FaceSide::BOTH[1],
            _ => return Err(unknown()),
        };
        for u in face.loops().flat_map(scx_brep::Loop::uses) {
            let edge = u.edge();
            // The loop runs about the natural normal, which is the written one where the
            // enclosed side is the back.
            let along = (u.sense() == Sense::Forward) == (side == FaceSide::Back);
            if !matches!(edge.geometry().shape, EdgeShape::Collapsed)
                && !runs.insert((edge.id(), along))
            {
                return Err(unknown());
            }
        }
        out.push((face, side));
    }
    Ok(out)
}

/// Writes `b`'s solids and sheets, each item named `name` and each face named by `face_name`
/// (unnamed where it gives an empty name). What `named` holds has an entity of its own even
/// where it is a sphere's seam or that seam's end. `uncertainty` is the one the file states, in
/// mm. `budget` and `stop` serve the rims of a ball, and the volume sign that tells a solid's outer
/// shell from its voids' (only where a region has several shells).
pub(crate) fn body(
    w: &mut Writer,
    b: &Brep,
    name: &str,
    face_name: &dyn Fn(FaceId) -> String,
    named: &Named,
    uncertainty: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Out> {
    let mut out = Out::default();
    let item_name = Param::Str(name.to_owned());
    let items = layout(b, budget, stop)?;
    let cuts = wound::cuts(b, named, uncertainty, budget, stop)?;
    for (outer, voids) in items.solids {
        let mut item = Item::new(
            w,
            b,
            face_name,
            named,
            &cuts,
            uncertainty,
            (&mut *budget, stop),
            &mut out,
        );
        let outer = item.shell(outer, true)?;
        let mut oriented = Vec::with_capacity(voids.len());
        for v in voids {
            let closed = item.shell(v, true)?;
            oriented.push(item.w.add_distinct(Instance::simple(
                "ORIENTED_CLOSED_SHELL",
                vec![s(), Param::Derived, r(closed), boolean(true)],
            ))?);
        }
        let solid = if oriented.is_empty() {
            Instance::simple("MANIFOLD_SOLID_BREP", vec![item_name.clone(), r(outer)])
        } else {
            Instance::simple(
                "BREP_WITH_VOIDS",
                vec![item_name.clone(), r(outer), list(oriented)],
            )
        };
        let id = item.w.add_distinct(solid)?;
        out.solids.push(id);
    }
    let (closed, open): (Vec<Piece<'_>>, Vec<Piece<'_>>) =
        items.pieces.into_iter().partition(|p| p.closed);
    let (mut open_ids, mut closed_ids) = (Vec::new(), Vec::new());
    if !items.sheets.is_empty() || !open.is_empty() || !closed.is_empty() {
        out.sheets_from = Some(w.len() as u64 + 1);
    }
    if !items.sheets.is_empty() || !open.is_empty() {
        let mut item = Item::new(
            w,
            b,
            face_name,
            named,
            &cuts,
            uncertainty,
            (&mut *budget, stop),
            &mut out,
        );
        for shell in items.sheets {
            open_ids.push(item.sheet_shell(shell)?);
        }
        item.sectors = false;
        for piece in open {
            open_ids.push(item.piece(&piece)?);
        }
    }
    for piece in closed {
        let mut item = Item::new(
            w,
            b,
            face_name,
            named,
            &cuts,
            uncertainty,
            (&mut *budget, stop),
            &mut out,
        );
        item.sectors = piece.whole;
        closed_ids.push(item.piece(&piece)?);
    }
    for (ids, model) in [(open_ids, &mut out.sheets), (closed_ids, &mut out.closed)] {
        if !ids.is_empty() {
            *model = Some(w.add_distinct(Instance::simple(
                "SHELL_BASED_SURFACE_MODEL",
                vec![item_name.clone(), list(ids)],
            ))?);
        }
    }
    Ok(out)
}

/// The sector of `edge`'s radial order that the face use `fin` bounds on its `side`: the
/// material between it and its neighbour among the solid uses, counted from the solid use that
/// opens it. An edge of two solid uses, or of fewer, has one sector, 0. Where a solid touches
/// itself along a line, or two solids meet along one, the edge has more uses: each sector of
/// material is a manifold edge of its own on the same curve and the same two vertices, as the
/// pin's record has it.
fn sector(b: &Brep, edge: Edge<'_>, fin: Fin, side: FaceSide) -> usize {
    if edge.fins().len() <= 2 {
        return 0;
    }
    let solid = |f: &Fin| b.face(f.face).is_some_and(|f| !sheet(f));
    let fins: Vec<Fin> = edge.fins().filter(solid).collect();
    let n = fins.len();
    let Some(i) = fins.iter().position(|f| *f == fin).filter(|_| n > 2) else {
        return 0;
    };
    // The sector counter-clockwise after a fin is on the face side the fin's sense faces.
    let after = match fin.sense {
        Sense::Forward => FaceSide::Front,
        Sense::Reversed => FaceSide::Back,
    };
    if after == side { i } else { (i + n - 1) % n }
}

/// Whether a use is a point in the file, not an edge: a collapsed edge's (a pole).
fn point(u: Use<'_>) -> bool {
    matches!(u.geom(), UseGeom::Point(_))
        || matches!(u.edge().geometry().shape, EdgeShape::Collapsed)
}

/// The edges and vertices of `b` that [`body`] gives an entity where something names them: the
/// edges in its faces' loops with their ends, and the vertex of a loop that is a point. Every
/// face has one.
pub(crate) fn writable(b: &Brep) -> Named {
    let mut out = Named::default();
    // perf: one pass over the loops of a body whose part has PMI, which writes it whole
    for lp in b.faces().flat_map(Face::loops) {
        let mut drawn = lp.uses().filter(|u| !point(*u)).peekable();
        if drawn.peek().is_none() {
            out.vertices
                .extend(lp.uses().next().map(|u| u.edge().ends()[0]));
        }
        for edge in drawn.map(Use::edge) {
            out.edges.insert(edge.id());
            out.vertices.extend(edge.ends());
        }
    }
    out
}

/// A face with the same shell on both sides: a sheet.
pub fn sheet(f: Face<'_>) -> bool {
    f.record().sides[0] == f.record().sides[1]
}

/// Whether [`body`] writes solids of `b`, and whether it writes surface models.
pub(crate) fn forms(b: &Brep) -> [bool; 2] {
    let solids = b.regions().any(|r| r.is_solid() && !r.is_outside());
    let sheets = b.faces().any(|f| {
        let sides = FaceSide::BOTH.map(|side| f.shell(side).region());
        sheet(f) || sides.iter().all(|r| !r.is_solid())
    });
    [solids, sheets]
}

/// Whether [`layout`] has `f` in a surface model and in no solid: a [`sheet`], also one with
/// material all round it, or a face between two regions without material. The validation
/// properties ask here too which area a face belongs to.
pub(crate) fn in_surface_model(f: Face<'_>) -> bool {
    let empty = |side: &FaceSide| !f.shell(*side).region().is_solid();
    sheet(f) || FaceSide::BOTH.iter().all(empty)
}

/// A solid region's outer shell and its voids' linings, in shell id order ([`outer_shell`]).
fn split<'b>(
    b: &Brep,
    region: RegionId,
    shells: &[Shell<'b>],
    budget: &mut Budget,
    stop: &Stop,
) -> core::result::Result<(Shell<'b>, Vec<Shell<'b>>), BodyCause> {
    outer_shell(b, shells, budget, stop)
        .map_err(BodyCause::Sign)?
        .ok_or(BodyCause::NoOuterShell {
            at: Entity::Region(region),
        })
}

/// Write only the bounded profile of a sweep. A shell or a surface model
/// around it would introduce an extra item in the file. It is a trial: on what is left of
/// `work`, and `stopped` is asked all along the loops.
pub(super) fn profile(
    w: &mut Writer,
    sheet: &Brep,
    uncertainty: f64,
    work: &mut Budget,
    stop: &Stop,
    stopped: &dyn Fn() -> bool,
) -> Option<u64> {
    let mut faces = sheet.faces();
    let face = faces.next()?;
    if faces.next().is_some() {
        return None;
    }
    let (named, mut out) = (Named::default(), Out::default());
    let name = |_| String::new();
    let (cuts, search) = (wound::Cuts::default(), (work, stop));
    let mut item = Item::new(
        w,
        sheet,
        &name,
        &named,
        &cuts,
        uncertainty,
        search,
        &mut out,
    );
    item.pace = Some(stopped);
    match item.face(face, FaceSide::Back).ok()?.as_slice() {
        &[id] => Some(id),
        _ => None,
    }
}

impl<'a> Item<'a> {
    fn new(
        w: &'a mut Writer,
        b: &'a Brep,
        face_name: &'a dyn Fn(FaceId) -> String,
        named: &'a Named,
        cuts: &'a wound::Cuts,
        uncertainty: f64,
        search: (&'a mut Budget, &'a Stop),
        out: &'a mut Out,
    ) -> Self {
        Self {
            w,
            b,
            face_name,
            named,
            uncertainty,
            search,
            pace: None,
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
            cuts,
            nodes: BTreeMap::new(),
            lines: BTreeMap::new(),
            stretches: BTreeMap::new(),
            sectors: true,
            out,
            #[cfg(test)]
            stops_at: usize::MAX,
        }
    }

    /// Where the face is only tried, pays `units` for what comes next, unless it is to stop.
    fn go_on(&mut self, units: usize) -> Result<()> {
        let Some(stopped) = self.pace else {
            return Ok(());
        };
        if stopped() || self.search.0.charge(units as u64).is_err() {
            return Err(Fault::Ended);
        }
        Ok(())
    }

    /// The `CLOSED_SHELL` or `OPEN_SHELL` of faces between regions without material.
    fn piece(&mut self, piece: &Piece<'_>) -> Result<u64> {
        let mut faces = Vec::with_capacity(piece.faces.len());
        for &(face, side) in &piece.faces {
            faces.extend(self.face(face, side)?);
        }
        let kind = if piece.closed {
            "CLOSED_SHELL"
        } else {
            "OPEN_SHELL"
        };
        Ok(self
            .w
            .add_distinct(Instance::simple(kind, vec![s(), list(faces)]))?)
    }

    /// The `CLOSED_SHELL` of a solid region's shell: its faces with their normals out of the
    /// material (the shell is the region's, so the material is on the shell's side of a face).
    fn shell(&mut self, shell: Shell<'_>, closed: bool) -> Result<u64> {
        let mut faces = Vec::new();
        for (face, side) in shell.faces().filter(|(f, _)| !sheet(*f)) {
            // The natural normal points into the front side's region: out of the material
            // when the material is behind.
            faces.extend(self.face(face, side)?);
        }
        let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        Ok(self
            .w
            .add_distinct(Instance::simple(kind, vec![s(), list(faces)]))?)
    }

    /// An `OPEN_SHELL` of the sheet faces of `shell`, each face once, its normal the natural
    /// one.
    fn sheet_shell(&mut self, shell: Shell<'_>) -> Result<u64> {
        let mut faces = Vec::new();
        let mut last = None;
        for (face, _) in shell.faces().filter(|(f, _)| sheet(*f)) {
            // A sheet face comes twice, once per side, in face id order.
            if last.replace(face.id()) != Some(face.id()) {
                faces.extend(self.face(face, FaceSide::Back)?);
            }
        }
        Ok(self
            .w
            .add_distinct(Instance::simple("OPEN_SHELL", vec![s(), list(faces)]))?)
    }

    fn vertex(&mut self, v: VertexId) -> Result<u64> {
        self.vertex_at(v, None)
    }

    /// The `VERTEX_POINT` of `v`, with the point `at` in place of its own where one is given.
    fn vertex_at(&mut self, v: VertexId, at: Option<Point3>) -> Result<u64> {
        if let Some(&id) = self.vertices.get(&v) {
            return Ok(id);
        }
        let Some(vx) = self.b.vertex(v) else {
            return Err(BodyCause::NotFinite.into());
        };
        let at = at.unwrap_or_else(|| vx.point());
        let p = p42::point(self.w, geometry::pt(at))?;
        let id = self
            .w
            .add_distinct(Instance::simple("VERTEX_POINT", vec![s(), r(p)]))?;
        self.vertices.insert(v, id);
        self.out
            .vertices
            .push((v, id, vx.accuracy().map(|a| a.acc.length().mm())));
        Ok(id)
    }

    /// The `EDGE_CURVE` of `edge` for the sector `at` of its radial order. An edge of more than
    /// two solid uses is written once for each sector of material round it, so that every
    /// `EDGE_CURVE` has two uses.
    ///
    /// An edge that a cut of a face crosses is written in parts, on one curve: they are given
    /// in the order the edge runs.
    fn edge(&mut self, edge: Edge<'_>, at: usize) -> Result<Arc<[u64]>> {
        if let Some(ids) = self.edges.get(&(edge.id(), at)) {
            return Ok(Arc::clone(ids));
        }
        let EdgeShape::Curve { curve, .. } = edge.geometry().shape.clone() else {
            return Err(BodyCause::Unwritable {
                at: Entity::Edge(edge.id()),
                what: Unwritable::Curve,
            }
            .into());
        };
        let [a, z] = edge.ends();
        let (start, end) = (self.vertex(a)?, self.vertex(z)?);
        let unwritable = |what| BodyCause::Unwritable {
            at: Entity::Edge(edge.id()),
            what,
        };
        let c = if let (Some(_), Curve::Nurbs(n)) = (self.pace, &curve) {
            self.tried(n, &unwritable)?
        } else {
            p42::curve(self.w, &geometry::curve(&curve).map_err(unwritable)?)?
        };
        let ids = self.parts(wound::Source::Edge(edge.id()), [start, end], c)?;
        let accuracy = edge.accuracy().map(|a| a.acc.length().mm());
        for &id in &*ids {
            self.polled()?;
            self.out.edges.push((edge.id(), id, accuracy));
        }
        self.edges.insert((edge.id(), at), Arc::clone(&ids));
        Ok(ids)
    }

    /// The `EDGE_CURVE`s on the curve `c` from `ends[0]` to `ends[1]`, cut at `source`'s new
    /// vertices.
    fn parts(&mut self, source: wound::Source, ends: [u64; 2], c: u64) -> Result<Arc<[u64]>> {
        let cuts = self.cuts;
        let mut ids = Vec::new();
        let mut from = ends[0];
        for &(_, node) in cuts.splits.get(&source).into_iter().flatten() {
            self.polled()?;
            let to = self.node(node)?;
            ids.push(self.edge_curve(from, to, c)?);
            from = to;
        }
        ids.push(self.edge_curve(from, ends[1], c)?);
        if let [first, rest @ ..] = ids.as_slice()
            && !rest.is_empty()
        {
            self.out.rest.insert(*first, rest.to_vec());
        }
        Ok(ids.into())
    }

    /// Asks the stop while the cuts are written. The budget has paid for them where they were looked for.
    fn polled(&self) -> Result<()> {
        #[cfg(test)]
        if self.w.len() >= self.stops_at {
            self.search.1.set();
        }
        let stopped = |_| BodyCause::Sign(scx_mass::MassError::Cancelled);
        Ok(self.search.1.check().map_err(stopped)?)
    }

    fn edge_curve(&mut self, start: u64, end: u64, c: u64) -> Result<u64> {
        Ok(self.w.add_distinct(Instance::simple(
            "EDGE_CURVE",
            vec![s(), r(start), r(end), r(c), boolean(true)],
        ))?)
    }

    /// The `VERTEX_POINT` of a vertex that the cuts of the body put on a curve.
    fn node(&mut self, node: usize) -> Result<u64> {
        if let Some(&id) = self.nodes.get(&node) {
            return Ok(id);
        }
        let Some(at) = self.cuts.nodes.get(node) else {
            return Err(BodyCause::NotFinite.into());
        };
        let p = p42::point(self.w, geometry::pt(at.at))?;
        let id = self
            .w
            .add_distinct(Instance::simple("VERTEX_POINT", vec![s(), r(p)]))?;
        self.nodes.insert(node, id);
        if at.off > self.b.resolution().zone().mm() {
            self.out.cuts.push((id, at.off));
        }
        Ok(id)
    }

    /// The spline `n` of a face that is only tried, as [`p42::curve`] writes it: what it is
    /// prepared from is paid for in blocks, and each control point before it is written.
    fn tried(
        &mut self,
        n: &NurbsCurve<3>,
        unwritable: &dyn Fn(Unwritable) -> BodyCause,
    ) -> Result<u64> {
        let mut pay = |entries: usize| self.go_on(entries.div_ceil(ENTRIES)).is_ok();
        let spline = geometry::spline(n, &mut pay).ok_or(Fault::Ended)?;
        let spline = spline.map_err(unwritable)?;
        let mut points = Vec::new();
        for &p in &spline.points {
            self.go_on(1)?;
            points.push(p42::point(self.w, p)?);
        }
        Ok(p42::bspline_curve_on(self.w, &spline, points)?)
    }

    /// The `EDGE_CURVE`s of the stretch `k` of a cut line of `face`, along the line.
    fn stretch(&mut self, face: FaceId, cut: &wound::Cut, k: usize) -> Result<Arc<[u64]>> {
        if let Some(ids) = self.stretches.get(&(face, k)) {
            return Ok(Arc::clone(ids));
        }
        let missing = || Fault::Body(BodyCause::NotFinite);
        let stretch = cut.stretches.get(k).ok_or_else(missing)?;
        let line = (face, stretch.line);
        let c = if let Some(&c) = self.lines.get(&line) {
            c
        } else {
            let curve = cut.lines.get(stretch.line).ok_or_else(missing)?;
            let curve = geometry::curve(curve).map_err(|what| BodyCause::Unwritable {
                at: Entity::Face(face),
                what,
            })?;
            let c = p42::curve(self.w, &curve)?;
            self.lines.insert(line, c);
            c
        };
        let mut ends = [0; 2];
        for (id, end) in ends.iter_mut().zip(stretch.ends) {
            *id = match end {
                wound::End::Node(n) => self.node(n)?,
                wound::End::Vertex(v) => self.vertex(v)?,
            };
        }
        let ids = self.parts(wound::Source::Stretch(face, k), ends, c)?;
        self.stretches.insert((face, k), Arc::clone(&ids));
        Ok(ids)
    }

    /// The `EDGE_LOOP` of `runs`, one of a piece of a face about its natural normal.
    fn piece_loop(&mut self, side: FaceSide, cut: &wound::Cut, runs: &[wound::Run]) -> Result<u64> {
        let natural_out = side == FaceSide::Back;
        let mut oriented = Vec::new();
        for run in runs {
            self.polled()?;
            let ids = match run.source {
                wound::Source::Stretch(f, k) => self.stretch(f, cut, k)?,
                wound::Source::Edge(e) => {
                    let (Some(edge), Some(fin)) = (self.b.edge(e), run.fin) else {
                        return Err(BodyCause::NotFinite.into());
                    };
                    let at = if self.sectors {
                        sector(self.b, edge, fin, side)
                    } else {
                        0
                    };
                    self.edge(edge, at)?
                }
            };
            let place = |node: Option<usize>| {
                let node = node.map(|n| self.cuts.places.get(&(run.source, n)).copied());
                node.map(|at| at.ok_or(Fault::Body(BodyCause::NotFinite)))
                    .transpose()
            };
            let from = place(run.nodes[0])?.map_or(0, |i| i + 1);
            let to = place(run.nodes[1])?.unwrap_or(ids.len() - 1);
            // a run with nothing in it would leave the loop open
            let parts = ids.get(from..=to).filter(|p| !p.is_empty());
            let parts = parts.ok_or(Fault::Body(BodyCause::NotFinite))?;
            let along = run.along == natural_out;
            for k in 0..parts.len() {
                self.polled()?;
                let k = if run.along { k } else { parts.len() - 1 - k };
                let &e = parts.get(k).ok_or(Fault::Body(BodyCause::NotFinite))?;
                oriented.push(self.w.add_distinct(Instance::simple(
                    "ORIENTED_EDGE",
                    vec![s(), Param::Derived, Param::Derived, r(e), boolean(along)],
                ))?);
            }
        }
        if !natural_out {
            oriented.reverse();
        }
        Ok(self
            .w
            .add_distinct(Instance::simple("EDGE_LOOP", vec![s(), list(oriented)]))?)
    }

    /// The `VERTEX_LOOP` at the vertex `v`, whose point the file has `at`.
    fn vertex_loop(&mut self, v: VertexId, at: Option<Point3>) -> Result<u64> {
        let v = self.vertex_at(v, at)?;
        Ok(self
            .w
            .add_distinct(Instance::simple("VERTEX_LOOP", vec![s(), r(v)]))?)
    }

    /// The `ADVANCED_FACE` of `face` as the shell on its `side` has it: its normal out of the
    /// material, which is the natural one where the shell is on the back. Several where it winds
    /// round its surface, all on the one surface.
    fn face(&mut self, face: Face<'_>, side: FaceSide) -> Result<Vec<u64>> {
        let natural_out = side == FaceSide::Back;
        let cuts = self.cuts;
        let cut = cuts.faces.get(&face.id());
        let unwritable = |what| BodyCause::Unwritable {
            at: Entity::Face(face.id()),
            what,
        };
        // A procedural surface has no Part 42 form; a spindle torus's part is written as the
        // `DEGENERATE_TOROIDAL_SURFACE` it is, and any other has its NURBS net, at the same `uv`,
        // written in its place, as the pin writes a blend, sweep or ball face's stored form
        // (`write::topology::as_form`). Where the net's gap is past the body's resolution (the
        // accuracy the file's context states), or the face's uv box is not within the net's
        // domain, the net is written all the same and the face is listed with its gap
        // (PF1477): the write owes the certificate of that face.
        let (surface, agrees) = match face.surface() {
            Surface::Procedural(p) => {
                if let Some(t) = spindle(face, p) {
                    t
                } else {
                    // the net's gap over the face; `None` where the face's uv box reaches
                    // past the net's domain
                    let gap = face
                        .uv_box()
                        .and_then(|uv| within(uv, p.net().domain()))
                        .and_then(|uv| p.net_over(&uv))
                        .map(|(_, gap)| gap);
                    if gap.is_none_or(|gap| gap > self.b.resolution().zone().mm()) {
                        self.out.loose.push((face.id(), gap));
                    }
                    self.out.nets.push((face.id(), p.proof()));
                    let n = p.net();
                    let net = Surface::Nurbs(Arc::new(n.clone()));
                    (
                        geometry::surface(&net).map_err(unwritable)?,
                        geometry::surface_normal_agrees(&net),
                    )
                }
            }
            other => (
                geometry::surface(other).map_err(unwritable)?,
                geometry::surface_normal_agrees(other),
            ),
        };
        // The written normal is the natural one or its opposite; STEP's surface normal is the
        // natural one where it `agrees`.
        let same_sense = natural_out == agrees;
        if let Some(cut) = cut {
            // No piece may run across the seam of a closed net, which has no period in the file:
            // the pieces of each side have the net with its seam on the other.
            let mut written: BTreeMap<usize, u64> = BTreeMap::new();
            let mut surf_of = |w: &mut _, side: usize| -> Result<u64> {
                let net = cut.nets.as_ref().and_then(|n| n.get(side));
                let key = if net.is_some() { side } else { 0 };
                if let Some(&id) = written.get(&key) {
                    return Ok(id);
                }
                let id = match net {
                    Some(net) => p42::surface(w, &geometry::surface(net).map_err(unwritable)?)?,
                    None => p42::surface(w, &surface)?,
                };
                written.insert(key, id);
                Ok(id)
            };
            let mut ids = Vec::with_capacity(cut.pieces.len());
            let mut first_on = None;
            for (loops, &on) in cut.pieces.iter().zip(&cut.sides) {
                let surf = surf_of(self.w, on)?;
                first_on = first_on.or(Some(surf));
                let mut bounds = Vec::with_capacity(loops.len());
                for (i, runs) in loops.iter().enumerate() {
                    let bound = self.piece_loop(side, cut, runs)?;
                    let kind = if i == 0 {
                        "FACE_OUTER_BOUND"
                    } else {
                        "FACE_BOUND"
                    };
                    bounds.push(self.w.add_distinct(Instance::simple(
                        kind,
                        vec![s(), r(bound), boolean(true)],
                    ))?);
                }
                ids.push(self.advanced_face(face.id(), bounds, surf, same_sense)?);
            }
            if let [first, rest @ ..] = ids.as_slice()
                && !rest.is_empty()
                && let Some(surf) = first_on
            {
                self.out.rest.insert(*first, rest.to_vec());
                self.out.surfaces.insert(*first, surf);
            }
            return Ok(ids);
        }
        let surf = p42::surface(self.w, &surface)?;
        // Loop 0 is the outer loop when the region of the face is bounded (not holes in the
        // whole domain).
        let outer_first = face.record().is_bounded_region() != Some(false);
        let mut bounds = Vec::with_capacity(face.loops().len());
        let unseamed = self.unseamed(face);
        let seamless = unseamed.is_some();
        let loops: Vec<Vec<Use<'_>>> = if let Some(ball) = unseamed {
            // No outer bound: that one separates the face's inside from its outside (ISO
            // 10303-42, 5.5.18), which a point does not, nor one rim of several.
            let bound = self.vertex_loop(ball.pole, ball.moved)?;
            bounds.push(self.w.add_distinct(Instance::simple(
                "FACE_BOUND",
                vec![s(), r(bound), boolean(true)],
            ))?);
            ball.rims
        } else {
            let mut loops = Vec::with_capacity(face.loops().len());
            for lp in face.loops() {
                let mut uses = Vec::new();
                for u in lp.uses() {
                    self.go_on(1)?;
                    uses.push(u);
                }
                loops.push(uses);
            }
            loops
        };
        for (i, mut uses) in loops.into_iter().enumerate() {
            if !natural_out {
                uses.reverse();
            }
            let mut oriented = Vec::with_capacity(uses.len());
            let mut lone = None;
            for u in uses {
                let edge = u.edge();
                self.go_on(1)?;
                if point(u) {
                    lone = lone.or_else(|| Some(edge.ends()[0]));
                    continue;
                }
                let at = if self.sectors {
                    sector(self.b, edge, u.fin(), side)
                } else {
                    0
                };
                let parts = self.edge(edge, at)?;
                let along = (u.sense() == Sense::Forward) == natural_out;
                for k in 0..parts.len() {
                    self.polled()?;
                    let k = if along { k } else { parts.len() - 1 - k };
                    let Some(&e) = parts.get(k) else { continue };
                    oriented.push(self.w.add_distinct(Instance::simple(
                        "ORIENTED_EDGE",
                        vec![s(), Param::Derived, Param::Derived, r(e), boolean(along)],
                    ))?);
                }
            }
            let bound = match (oriented.is_empty(), lone) {
                (false, _) => self
                    .w
                    .add_distinct(Instance::simple("EDGE_LOOP", vec![s(), list(oriented)]))?,
                (true, Some(v)) => self.vertex_loop(v, None)?,
                (true, None) => continue,
            };
            let kind = if outer_first && !seamless && i == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(
                self.w
                    .add_distinct(Instance::simple(kind, vec![s(), r(bound), boolean(true)]))?,
            );
        }
        let id = self.advanced_face(face.id(), bounds, surf, same_sense)?;
        if let Some(why) = cuts.uncut.get(&face.id()) {
            self.out.uncut.push((id, *why));
        }
        Ok(vec![id])
    }

    fn advanced_face(
        &mut self,
        face: FaceId,
        bounds: Vec<u64>,
        surf: u64,
        same_sense: bool,
    ) -> Result<u64> {
        let id = self.w.add_distinct(Instance::simple(
            "ADVANCED_FACE",
            vec![
                Param::Str((self.face_name)(face)),
                list(bounds),
                r(surf),
                boolean(same_sense),
            ],
        ))?;
        self.out.faces.push((face, id));
        Ok(id)
    }
}

/// A face on a revolution that is a spindle torus's apple or lemon
/// ([`scx_surface::Revolution::spindle`], row `PF1080a`) as STEP's
/// `DEGENERATE_TOROIDAL_SURFACE`, the surface it is (ruled 12-05; the pin keeps a horn or
/// spindle torus on its NURBS form, `singular_torus`, which reads back as a B-spline face, not
/// the torus): the view's frame and radii, `select_outer` for the apple, the part the whole
/// generator lies on ([`scx_surface::SpindleView::generator_part`]). With whether the face's
/// natural normal is the written surface's own (the torus formula's, which a reader gives the
/// part), compared at the face box's middle. `None` for any other procedural surface, a
/// generator that reaches across the axis or a face whose middle has no normal: the net is
/// written then.
fn spindle(face: Face<'_>, p: &Procedural) -> Option<(g::Surface, bool)> {
    let Definition::Revolution(rev) = p.definition() else {
        return None;
    };
    let view = rev.spindle()?;
    let part = view.generator_part()?;
    let uv = face.uv_box()?;
    let mid = uv.mid();
    let natural = face.surface().normal(mid, [Approach::Above; 2])?;
    let formula = view.formula_normal(part, face.surface().point(mid))?;
    let f = view.frame();
    let surface = g::Surface::DegenerateTorus {
        position: Placement {
            origin: geometry::pt(f.origin()),
            axis: Some(geometry::arr(f.z().as_vec())),
            ref_direction: Some(geometry::arr(f.x().as_vec())),
        },
        major_radius: view.major().mm(),
        minor_radius: view.minor().mm(),
        select_outer: part == TorusPart::Apple,
    };
    Some((surface, natural.as_vec().dot(formula) > 0.0))
}

/// `uv` inside `domain`, a side past it by its parameters' rounding (a billionth of the
/// domain's span) moved onto it; `None` for a box past it by more.
fn within(uv: Extent2d, domain: Extent2d) -> Option<Extent2d> {
    let (lo, hi, dl, dh) = (uv.min(), uv.max(), domain.min(), domain.max());
    let slack = |a: f64, b: f64| 1e-9 * (b - a).abs().max(1.0);
    let (su, sv) = (slack(dl.x, dh.x), slack(dl.y, dh.y));
    if lo.x < dl.x - su || lo.y < dl.y - sv || hi.x > dh.x + su || hi.y > dh.y + sv {
        return None;
    }
    Extent2d::from_corners(
        Point2::new(lo.x.max(dl.x), lo.y.max(dl.y)),
        Point2::new(hi.x.min(dh.x), hi.y.min(dh.y)),
    )
}
