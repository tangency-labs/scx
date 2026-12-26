// Written for solidcorex. Apache-2.0.
//! A part's bodies as QIF's topology, numbered and ready to write.
//!
//! - **Bodies.** The division is the STEP writer's ([`scx_step::write::layout`]): each solid
//!   region is a `Body` of form `SOLID` with its outer shell and its voids' linings; the sheets
//!   and closed surfaces are one of form `SHEET`. Every face is written or the body is refused.
//!   Nothing is shared between two `Body` elements: a face between two solids is in both.
//! - **Faces.** Loops run counter-clockwise about the surface's own normal, whatever `turned`
//!   says (measured on the DMSC's sample models: their planes' outer loops do on turned faces
//!   too). `turned` says that the normal out of the material is the other one.
//! - **`hasOuter`** is false where no loop bounds the face from outside, as for a torus with a
//!   hole in it: the surface's own border then is the outer bound. A plane, cylinder or cone has
//!   no border to be one, so such a face of it is refused.
//! - **Shells** are the kernel's. The faces between two regions without material are one where
//!   they are the whole of a region's shell; otherwise the document's shell is none of the
//!   body's, and the identifier of one that has no element is reported.
//! - **Edges** run along their curves. A collapsed edge (a pole) has no curve, and
//!   `EdgeType` needs one: its uses are left out, and a loop of nothing else.
//! - **`tolerance`** of an edge or vertex is the accuracy the kernel records for it, if any. A
//!   line is written from vertex to vertex, so what its own ends miss them by is added. So is
//!   what rounding the written numbers may move the curve, its faces' surfaces and the vertex by
//!   ([`geometry::Rounding`]): far from the origin a length in inches is off by more than a small
//!   accuracy.
//! - **Curves in the surface's parameters** (`Curve12`) are optional and not written.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceSide, Shell, UseGeom, Vertex, VertexId,
};
use scx_num::budget::Stop;
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_step::write::{BodyCause, Unwritable, geometry as step, layout, sheet};
use scx_surface::Surface;

use super::geometry::{self, Curve, Reach, Shape, Sweep, V3};
use super::{Body, EntityId, Identified, LengthUnit};
use crate::error::QifError;
use crate::uuid::Uuid;

/// The numbers of a document's elements (`QIFIdType`), from 1.
#[derive(Clone, Default)]
pub(super) struct Ids(u32);

impl Ids {
    pub fn next(&mut self) -> Result<u32, QifError> {
        self.0 = self.0.checked_add(1).ok_or(QifError::TooMany)?;
        Ok(self.0)
    }

    /// The greatest number given (`idMax`).
    pub const fn max(&self) -> u32 {
        self.0
    }
}

/// An element that has a persistent identifier.
pub(super) struct Marked<T> {
    pub id: u32,
    pub uuid: Option<Uuid>,
    pub what: T,
}

pub(super) struct VertexOut {
    pub point: u32,
    pub tolerance: Option<f64>,
}

pub(super) struct EdgeOut {
    pub curve: u32,
    pub ends: [u32; 2],
    pub tolerance: Option<f64>,
}

pub(super) struct LoopOut {
    pub id: u32,
    pub outer: bool,
    /// Each edge and whether the loop runs along it.
    pub edges: Vec<(u32, bool)>,
}

pub(super) struct FaceOut {
    pub surface: u32,
    pub loops: Vec<u32>,
    pub has_outer: bool,
    pub turned: bool,
    /// Whether it bounds a solid.
    pub solid: bool,
    /// `None` where the kernel does not know the face's region.
    pub sweep: Option<Sweep>,
}

pub(super) struct ShellOut {
    pub faces: Vec<u32>,
    pub closed: bool,
    pub form: &'static str,
}

pub(super) struct BodyOut {
    pub label: String,
    pub form: &'static str,
    pub shells: Vec<u32>,
    pub faces: Vec<u32>,
    pub loops: Vec<u32>,
    pub edges: Vec<u32>,
    pub vertices: Vec<u32>,
}

/// Everything of the part, each list in the order of its numbers.
#[derive(Default)]
pub(super) struct Model {
    pub points: Vec<(u32, V3)>,
    pub curves: Vec<(u32, Curve)>,
    pub surfaces: Vec<(u32, Shape)>,
    pub vertices: Vec<Marked<VertexOut>>,
    pub edges: Vec<Marked<EdgeOut>>,
    pub loops: Vec<LoopOut>,
    pub faces: Vec<Marked<FaceOut>>,
    pub shells: Vec<Marked<ShellOut>>,
    pub bodies: Vec<Marked<BodyOut>>,
    /// Each entity written and its number.
    pub entities: Vec<EntityId>,
}

/// A face to write and whether its natural normal points out of the material.
type FaceItem<'b> = (Face<'b>, bool);

/// The state of one input body.
struct Source<'a> {
    body: usize,
    name: &'a str,
    uuids: BTreeMap<Entity, &'a Uuid>,
    /// Up to here an accuracy goes without a record.
    resolution: f64,
    unit: LengthUnit,
    stop: &'a Stop,
}

impl Source<'_> {
    fn uuid(&self, at: Entity) -> Option<Uuid> {
        self.uuids.get(&at).map(|u| (*u).clone())
    }

    fn unwritable(&self, at: Entity) -> impl Fn(Unwritable) -> QifError + '_ {
        move |what| self.fail(BodyCause::Unwritable { at, what })
    }

    const fn fail(&self, cause: BodyCause) -> QifError {
        QifError::Body {
            body: self.body,
            cause,
        }
    }
}

/// Adds `body` (the part's body `index`) to `m`.
pub(super) fn add(
    m: &mut Model,
    ids: &mut Ids,
    index: usize,
    body: &Body<'_>,
    unit: LengthUnit,
    cx: &mut Cx<'_>,
) -> Result<(), QifError> {
    let stop = cx.stop;
    let mut source = Source {
        body: index,
        name: body.name,
        uuids: BTreeMap::new(),
        resolution: body.body.resolution().zone().mm(),
        unit,
        stop,
    };
    for Identified { entity, uuid } in body.identifiers {
        if !has(body.body, *entity) {
            return Err(QifError::NoSuchEntity {
                body: index,
                at: *entity,
            });
        }
        if source.uuids.insert(*entity, uuid).is_some() {
            return Err(QifError::TwoIdentifiers {
                body: index,
                at: *entity,
            });
        }
    }
    let mut budget = cx.budget();
    let items = layout(body.body, &mut budget, stop).map_err(|c| match c.kind() {
        ErrorKind::Cancelled => QifError::Cancelled,
        _ => source.fail(c),
    })?;
    for (outer, voids) in items.solids {
        let mut item = Item::new(m, ids, &source, true);
        item.shell(Some(outer), &solid_faces(outer), true, "OUTER")?;
        for v in voids {
            item.shell(Some(v), &solid_faces(v), true, "INNER")?;
        }
        item.finish("SOLID", Some(Entity::Region(outer.region().id())))?;
    }
    if !items.sheets.is_empty() || !items.pieces.is_empty() {
        let mut item = Item::new(m, ids, &source, false);
        for s in items.sheets {
            item.shell(Some(s), &sheet_faces(s), false, "UNKNOWN")?;
        }
        for p in items.pieces {
            let faces: Vec<FaceItem<'_>> = p
                .faces
                .iter()
                .map(|&(f, side)| (f, side == FaceSide::Back))
                .collect();
            item.shell(whole_shell(&p.faces), &faces, p.closed, "UNKNOWN")?;
        }
        item.finish("SHEET", None)?;
    }
    Ok(())
}

fn has(b: &Brep, at: Entity) -> bool {
    match at {
        Entity::Region(id) => b.region(id).is_some(),
        Entity::Shell(id) => b.shell(id).is_some(),
        Entity::Face(id) => b.face(id).is_some(),
        Entity::Edge(id) => b.edge(id).is_some(),
        Entity::Vertex(id) => b.vertex(id).is_some(),
    }
}

/// The faces of a solid region's shell: the material is on the shell's side of each, so the
/// natural normal points out of it when that is the back.
fn solid_faces(sh: Shell<'_>) -> Vec<FaceItem<'_>> {
    sh.faces()
        .filter(|(f, _)| !sheet(*f))
        .map(|(f, side)| (f, side == FaceSide::Back))
        .collect()
}

/// The sheet faces of a shell, each once, with their natural normals.
fn sheet_faces(sh: Shell<'_>) -> Vec<FaceItem<'_>> {
    let mut seen = BTreeSet::new();
    sh.faces()
        .filter(|(f, _)| sheet(*f) && seen.insert(f.id()))
        .map(|(f, _)| (f, true))
        .collect()
}

/// The shell that `faces`, each with the side it is seen from, are all of; `None` where they
/// are a part of one or of several.
fn whole_shell<'b>(faces: &[(Face<'b>, FaceSide)]) -> Option<Shell<'b>> {
    let &(first, side) = faces.first()?;
    let shell = first.shell(side);
    let key = |(f, side): (Face<'b>, FaceSide)| (f.id(), side);
    let own: BTreeSet<_> = shell.faces().map(key).collect();
    let given: BTreeSet<_> = faces.iter().copied().map(key).collect();
    (own == given).then_some(shell)
}

/// One `Body` being made: its edges and vertices are written once.
struct Item<'m, 's> {
    m: &'m mut Model,
    ids: &'m mut Ids,
    source: &'s Source<'s>,
    vertices: BTreeMap<VertexId, u32>,
    edges: BTreeMap<EdgeId, u32>,
    vertices_off: BTreeMap<VertexId, Off>,
    edges_off: BTreeMap<EdgeId, Off>,
    /// Whether its faces bound material.
    solid: bool,
    out: BodyOut,
}

impl<'m, 's> Item<'m, 's> {
    fn new(m: &'m mut Model, ids: &'m mut Ids, source: &'s Source<'s>, solid: bool) -> Self {
        Self {
            m,
            ids,
            source,
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
            vertices_off: BTreeMap::new(),
            edges_off: BTreeMap::new(),
            solid,
            out: BodyOut {
                label: source.name.to_owned(),
                form: "UNDEFINED",
                shells: Vec::new(),
                faces: Vec::new(),
                loops: Vec::new(),
                edges: Vec::new(),
                vertices: Vec::new(),
            },
        }
    }

    fn finish(mut self, form: &'static str, region: Option<Entity>) -> Result<(), QifError> {
        // Known only once every face at an edge and every edge at a vertex is written.
        let resolution = self.source.resolution;
        for off in self.vertices_off.values() {
            if let Some(v) = self.m.vertices.get_mut(off.index) {
                v.what.tolerance = off.stated(resolution);
            }
        }
        for off in self.edges_off.values() {
            if let Some(e) = self.m.edges.get_mut(off.index) {
                e.what.tolerance = off.stated(resolution);
            }
        }
        self.out.form = form;
        let id = self.ids.next()?;
        self.note(region, id);
        self.m.bodies.push(Marked {
            id,
            uuid: region.and_then(|r| self.source.uuid(r)),
            what: self.out,
        });
        Ok(())
    }

    fn note(&mut self, entity: Option<Entity>, id: u32) {
        if let Some(entity) = entity {
            self.m.entities.push(EntityId {
                body: self.source.body,
                entity,
                id,
            });
        }
    }

    fn shell(
        &mut self,
        shell: Option<Shell<'_>>,
        faces: &[FaceItem<'_>],
        closed: bool,
        form: &'static str,
    ) -> Result<(), QifError> {
        let mut written = Vec::with_capacity(faces.len());
        for (face, natural_out) in faces {
            written.push(self.face(*face, *natural_out)?);
        }
        let id = self.ids.next()?;
        let at = shell.map(|s| Entity::Shell(s.id()));
        self.note(at, id);
        self.out.shells.push(id);
        self.m.shells.push(Marked {
            id,
            uuid: at.and_then(|at| self.source.uuid(at)),
            what: ShellOut {
                faces: written,
                closed,
                form,
            },
        });
        Ok(())
    }

    fn face(&mut self, face: Face<'_>, natural_out: bool) -> Result<u32, QifError> {
        self.source.stop.check().map_err(|_| QifError::Cancelled)?;
        let at = Entity::Face(face.id());
        let unwritable = self.source.unwritable(at);
        // The surface's own normal against the kernel's natural one, which the loops follow.
        let agrees = step::surface_normal_agrees(face.surface());
        let mut has_outer = face.record().is_bounded_region() != Some(false);
        // Holes alone leave the rest of a surface without end, which QIF has no form for.
        let endless = matches!(
            face.surface(),
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        );
        if endless && !has_outer {
            return Err(unwritable(Unwritable::Surface));
        }
        let mut reach = Reach::default();
        let mut loops = Vec::new();
        for (k, lp) in face.loops().enumerate() {
            let mut edges = Vec::with_capacity(lp.len());
            for u in lp.uses() {
                reach.points.push(geometry::point(u.start().point()));
                let edge = u.edge();
                if matches!(u.geom(), UseGeom::Point(_))
                    || matches!(edge.geometry().shape, EdgeShape::Collapsed)
                {
                    continue;
                }
                let id = self.edge(edge, &mut reach)?;
                edges.push((id, u.sense() == Sense::Forward));
            }
            if edges.is_empty() {
                has_outer &= k != 0;
                continue;
            }
            if !agrees {
                edges.reverse();
                for (_, along) in &mut edges {
                    *along = !*along;
                }
            }
            loops.push((k == 0, edges));
        }
        has_outer &= !loops.is_empty();
        let (shape, rounding) = geometry::surface(face.surface(), &reach).map_err(unwritable)?;
        let moved = rounding.of(self.source.unit);
        for u in face.uses() {
            if let Some(off) = self.edges_off.get_mut(&u.edge().id()) {
                off.others = off.others.max(moved);
            }
        }
        let sweep = face
            .uv_extent()
            .or_else(|| face.uv_box())
            .map(|uv| geometry::sweep(face.surface(), &shape, uv));
        let surface = self.ids.next()?;
        self.m.surfaces.push((surface, shape));
        let mut written = Vec::with_capacity(loops.len());
        for (first, edges) in loops {
            let id = self.ids.next()?;
            self.m.loops.push(LoopOut {
                id,
                outer: first && has_outer,
                edges,
            });
            self.out.loops.push(id);
            written.push(id);
        }
        let id = self.ids.next()?;
        self.note(Some(at), id);
        self.out.faces.push(id);
        self.m.faces.push(Marked {
            id,
            uuid: self.source.uuid(at),
            what: FaceOut {
                surface,
                loops: written,
                has_outer,
                turned: natural_out != agrees,
                solid: self.solid,
                sweep,
            },
        });
        Ok(id)
    }

    /// The number of `edge`, written at its first use; its curve joins the face's `reach`.
    fn edge(&mut self, edge: Edge<'_>, reach: &mut Reach) -> Result<u32, QifError> {
        let at = Entity::Edge(edge.id());
        let ends = [edge.start(), edge.end()];
        let points = ends.map(|v| geometry::point(v.point()));
        let curve = geometry::curve(edge, points)
            .and_then(|c| c.ok_or(Unwritable::Curve))
            .map_err(self.source.unwritable(at))?;
        reach.curves.push(curve.clone());
        if let Some(id) = self.edges.get(&edge.id()) {
            return Ok(*id);
        }
        let [a, b] = ends;
        let ends = [self.vertex(a)?, self.vertex(b)?];
        let moved = curve.rounding().of(self.source.unit);
        if !matches!(curve, Curve::Segment { .. }) {
            // A segment ends at the vertices' own numbers.
            for v in [a, b] {
                if let Some(off) = self.vertices_off.get_mut(&v.id()) {
                    let point = geometry::Rounding::point(geometry::point(v.point()));
                    off.moved = point.of(self.source.unit);
                    off.others = off.others.max(moved);
                }
            }
        }
        let off = Off {
            index: self.m.edges.len(),
            recorded: stated(edge.accuracy()),
            moved: missed(edge) + moved,
            others: 0.0,
        };
        self.edges_off.insert(edge.id(), off);
        let curve_id = self.ids.next()?;
        self.m.curves.push((curve_id, curve));
        let id = self.ids.next()?;
        self.edges.insert(edge.id(), id);
        self.note(Some(at), id);
        self.out.edges.push(id);
        self.m.edges.push(Marked {
            id,
            uuid: self.source.uuid(at),
            what: EdgeOut {
                curve: curve_id,
                ends,
                tolerance: None,
            },
        });
        Ok(id)
    }

    fn vertex(&mut self, vertex: Vertex<'_>) -> Result<u32, QifError> {
        if let Some(id) = self.vertices.get(&vertex.id()) {
            return Ok(*id);
        }
        let point = self.ids.next()?;
        self.m.points.push((point, geometry::point(vertex.point())));
        let id = self.ids.next()?;
        self.vertices.insert(vertex.id(), id);
        let off = Off {
            index: self.m.vertices.len(),
            recorded: stated(vertex.accuracy()),
            moved: 0.0,
            others: 0.0,
        };
        self.vertices_off.insert(vertex.id(), off);
        let at = Entity::Vertex(vertex.id());
        self.note(Some(at), id);
        self.out.vertices.push(id);
        self.m.vertices.push(Marked {
            id,
            uuid: self.source.uuid(at),
            what: VertexOut {
                point,
                tolerance: None,
            },
        });
        Ok(id)
    }
}

/// The accuracy a record states: a sampled one can have found no figure, and its zero is none.
fn stated(record: Option<&Recorded>) -> Option<f64> {
    let stated = record.and_then(Recorded::stated);
    stated.map(|a| a.length().mm())
}

/// What an edge's or vertex's tolerance is made of, in mm.
struct Off {
    /// Where it is in the model's list.
    index: usize,
    /// The accuracy the kernel records.
    recorded: Option<f64>,
    /// What writing it moves it by against the kernel's own.
    moved: f64,
    /// The most that writing moves what it is measured from: an edge's surfaces, or the ends of
    /// a vertex's edges.
    others: f64,
}

impl Off {
    /// How far apart they may be as written: stated where there is a record, or where writing
    /// alone may take them past the body's `resolution`, up to which there is none.
    fn stated(&self, resolution: f64) -> Option<f64> {
        let by_writing = self.moved + self.others;
        let sum = match self.recorded {
            Some(r) if by_writing > 0.0 => r + by_writing,
            None if by_writing > resolution => resolution + by_writing,
            r => return r,
        };
        // The sums above round too.
        Some(sum * (1.0 + 4.0 * f64::EPSILON))
    }
}

/// What the line of `edge` misses its vertices by, which it is written between; 0 for any other
/// curve.
fn missed(edge: Edge<'_>) -> f64 {
    let EdgeShape::Curve {
        curve: scx_curve::Curve::Line(line),
        interval,
    } = &edge.geometry().shape
    else {
        return 0.0;
    };
    let far = |p: scx_num::vector3d::Point3| fmath::hypot(fmath::hypot(p.x, p.y), p.z);
    let miss = |t: f64, v: Vertex<'_>| {
        let p = line.point(t);
        // With the rounding of the line's own point.
        (p - v.point()).length() + 2.0 * f64::EPSILON * (far(p) + far(line.origin()))
    };
    miss(interval.min(), edge.start()).max(miss(interval.max(), edge.end()))
}

/// How much of a [`Model`] there was at one time.
pub(super) struct Values {
    points: usize,
    curves: usize,
    surfaces: usize,
    vertices: usize,
    edges: usize,
}

impl Model {
    /// How much of it there is now, for [`Self::is_finite_after`].
    pub const fn values(&self) -> Values {
        Values {
            points: self.points.len(),
            curves: self.curves.len(),
            surfaces: self.surfaces.len(),
            vertices: self.vertices.len(),
            edges: self.edges.len(),
        }
    }

    /// Whether every number that came to it after `before` is finite. So each body is looked at
    /// once, however many a part has.
    pub fn is_finite_after(&self, before: &Values) -> bool {
        let mut tolerances = self
            .vertices
            .iter()
            .skip(before.vertices)
            .map(|v| v.what.tolerance)
            .chain(
                self.edges
                    .iter()
                    .skip(before.edges)
                    .map(|e| e.what.tolerance),
            )
            .flatten();
        self.points
            .iter()
            .skip(before.points)
            .flat_map(|(_, p)| p)
            .all(|x| x.is_finite())
            && self
                .curves
                .iter()
                .skip(before.curves)
                .all(|(_, c)| c.is_finite())
            && self
                .surfaces
                .iter()
                .skip(before.surfaces)
                .all(|(_, s)| s.is_finite())
            && tolerances.all(f64::is_finite)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One element of each kind that has a number, with `x` for the one numbered `bad`.
    fn add(m: &mut Model, bad: usize, x: f64) {
        let at = |k: usize| if k == bad { x } else { 1.0 };
        m.points.push((1, [0.0, at(0), 0.0]));
        let ends = [[0.0; 3], [at(1); 3]];
        m.curves.push((2, Curve::Segment { ends }));
        let frame = geometry::Axes {
            origin: [0.0; 3],
            z: [0.0, 0.0, 1.0],
            x: [1.0, 0.0, 0.0],
        };
        let diameter = at(2);
        m.surfaces.push((3, Shape::Sphere { frame, diameter }));
        m.vertices.push(Marked {
            id: 4,
            uuid: None,
            what: VertexOut {
                point: 1,
                tolerance: Some(at(3)),
            },
        });
        m.edges.push(Marked {
            id: 5,
            uuid: None,
            what: EdgeOut {
                curve: 2,
                ends: [4, 4],
                tolerance: Some(at(4)),
            },
        });
    }

    /// Only what came after is looked at: with a look at all of it, the work for a part would
    /// grow with the square of its bodies.
    #[test]
    fn only_the_numbers_a_body_brought_are_looked_at() {
        for bad in 0..5 {
            let mut m = Model::default();
            let start = m.values();
            add(&mut m, bad, f64::NAN);
            assert!(!m.is_finite_after(&start), "{bad}");
            let then = m.values();
            add(&mut m, bad, 2.0);
            assert!(m.is_finite_after(&then), "{bad}: an earlier body's");
            add(&mut m, bad, f64::INFINITY);
            assert!(!m.is_finite_after(&then), "{bad}");
        }
    }
}
