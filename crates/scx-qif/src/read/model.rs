// Written for solidcorex. Apache-2.0.
//! A part's bodies and requirements, read.
//!
//! Each `Body` is restated as a STEP exchange of its own and built by [`scx_step::import`], so
//! the formats share one way from a file's topology to a checked body, as for `scx-iges`. A body
//! that cannot be read or built is named in [`Model::skipped`] and the others are read.
//!
//! - **What a body is.** Closed shells of a `Body` are a solid, the one of form `OUTER` (or the
//!   first) outside and the others its voids, unless the body is a `SHEET`. Open shells, and
//!   faces of a body without shells, are sheets.
//! - **Pieces.** The build makes a body of each part that hangs together. A `Body` whose shells
//!   do not is several [`ModelBody`]s of its number and name.
//! - **Several parts.** Only one is read. Its bodies are those it lists; where the document has
//!   one part alone, all are its own.
//! - **Sides.** QIF's loops run counter-clockwise about the surface's own normal, STEP's about
//!   the face's: a turned face has its bounds turned.
//! - **Curves in a surface's parameters** (`Curve12`) are passed over; the build makes its own.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Entity, FaceId, ShellId};
use scx_p21::exchange::{Exchange, FileDescription, FileName, Header, Instance, Param, Record};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};
use scx_step::{Built, ClosedModels, ReadOptions, StepError};

use super::document::{Document, R, Unread, flag, moved, need, reference};
use super::error::{Malformed, ReadError};
use super::geometry;
use super::requirements;
use super::tree::{At, Tree, Wrong};
use super::units::Units;
use crate::uuid::Uuid;
use crate::write::{EntityId, Identified, PERSISTENT_ID, Requirements};

/// The accuracy the bodies are stated with (mm) where the document gives no larger tolerance.
const ACCURACY: f64 = 1e-5;
/// The largest a document's tolerances make it.
const MAX_ACCURACY: f64 = 0.05;

/// A part read from a document.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Model {
    /// The document's identifier (`QPId`).
    pub document: Uuid,
    /// The part's name (`Header`), or else its `label`.
    pub name: String,
    /// Its persistent identifier.
    pub uuid: Option<Uuid>,
    /// Its number (`ModelNumber`).
    pub number: String,
    /// Its version.
    pub version: String,
    /// Its bodies, in the document's order. A `Body` in several pieces is one for each.
    pub bodies: Vec<ModelBody>,
    /// What is required of it, on the items of [`bodies`](Self::bodies), with the designators and
    /// identifiers of the records.
    pub requirements: Requirements,
    /// Each record of [`requirements`](Self::requirements) and its number in the document.
    pub numbers: Vec<(scx_step::pmi::Record, u32)>,
    /// What is not read, and why.
    pub skipped: Vec<NotRead>,
    /// The parts of the document that a model reader passes over, by their elements' names, such
    /// as `ViewSet` or `Results`.
    pub passed_over: Vec<String>,
}

/// A body read from a document.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct ModelBody {
    /// The number of its `Body`, which the other pieces of that have too.
    pub id: u32,
    /// Its name (`label`).
    pub name: String,
    /// What the STEP reader built: the body, its accuracies and its findings.
    pub built: Built,
    /// The document's number of each of its entities. A number may stand for several entities,
    /// where the build cut one or closed gaps.
    pub entities: Vec<EntityId>,
    /// The persistent identifiers of its entities.
    pub identifiers: Vec<Identified>,
}

/// An element that is not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct NotRead {
    /// Its number.
    pub id: Option<u32>,
    /// Its name.
    pub element: String,
    /// Why.
    pub why: Unread,
}

/// The part in a QIF document: its bodies, their identifiers and its requirements.
///
/// `opts` are the STEP reader's. Their `assume_units` serve a document that states no unit; the
/// document's own always win. Whether a closed surface is a solid the document says itself.
///
/// # Errors
///
/// [`ReadError`] for bytes that are no QIF 3 document, one beyond a limit, or one whose numbers,
/// identifiers or units are wrong, so that no reference in it could be trusted.
pub fn model(bytes: &[u8], opts: &ReadOptions, cx: &mut Cx<'_>) -> Result<Model, ReadError> {
    let text = super::xml::decode(bytes)?;
    let mut passed_over: Vec<String> = Vec::new();
    let mut named: BTreeSet<String> = BTreeSet::new();
    let tree = Tree::read(&text, |parent, name| {
        let keep = match parent {
            "QIFDocument" => matches!(
                name,
                "QPId"
                    | "FileUnits"
                    | "StandardsDefinitions"
                    | "DatumDefinitions"
                    | "DatumTargetDefinitions"
                    | "DatumReferenceFrames"
                    | "Product"
                    | "Features"
                    | "FeatureZones"
                    | "Characteristics"
            ),
            "Product" => matches!(name, "GeometrySet" | "TopologySet" | "PartSet" | "RootPart"),
            "GeometrySet" => matches!(name, "PointSet" | "Curve13Set" | "SurfaceSet"),
            "TopologySet" => name != "PointCloudSet",
            "Features" => name == "FeatureNominals",
            "Characteristics" => matches!(
                name,
                "FormalStandardId" | "CharacteristicDefinitions" | "CharacteristicNominals"
            ),
            // The outline of a plane feature, which its entities say better.
            _ => return name != "PolyLine" && name != "PointList",
        };
        // What is of no body and no requirement anyway need not be named.
        let expected = matches!(
            name,
            "Version" | "Header" | "Attributes" | "Curve12Set" | "FeatureDefinitions"
        );
        if !keep && !expected && named.insert(name.to_owned()) {
            passed_over.push(name.to_owned());
        }
        keep
    })?;
    parts(&tree, passed_over, opts, cx).map_err(|w| tree.place(w))
}

/// The part in `tree`.
fn parts(
    tree: &Tree<'_>,
    passed_over: Vec<String>,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<Model, Wrong> {
    let root = tree.root();
    let document = root
        .child("QPId")
        .ok_or_else(|| root.wrong(Malformed::Missing("QPId")))?
        .uuid()?;
    let mut d = Document::new(tree.by_id()?, Units::read(root, opts.assume_units)?);
    let mut skipped = Vec::new();
    let (part, foreign) = the_part(&mut d, root, &mut skipped);
    let text = |path: &[&str]| {
        part.and_then(|p| p.find(path))
            .map_or_else(String::new, |e| e.text().to_owned())
    };
    let mut out = Model {
        document,
        name: Some(text(&["Header", "Name"]))
            .filter(|n| !n.is_empty())
            .or_else(|| Some(part?.given("label")?.to_owned()))
            .unwrap_or_default(),
        uuid: part
            .and_then(|p| p.child("UUID"))
            .map(At::uuid)
            .transpose()?,
        number: text(&["ModelNumber"]),
        version: text(&["Version"]),
        bodies: Vec::new(),
        requirements: Requirements::new(),
        numbers: Vec::new(),
        skipped,
        passed_over,
    };
    // One part has the document's bodies, whether it lists them or not. Of several each has
    // those it lists.
    let listed: Option<BTreeSet<u32>> = match (part, &foreign) {
        (Some(p), Some(_)) => Some(
            d.list(p, "BodyIds")
                .unwrap_or_default()
                .into_iter()
                .collect(),
        ),
        _ => None,
    };
    let foreign = foreign.unwrap_or_default();
    let mut used = BTreeSet::new();
    for b in root
        .find(&["Product", "TopologySet", "BodySet"])
        .into_iter()
        .flat_map(At::children)
    {
        let index = out.bodies.len();
        let id = b.number();
        if id.is_some_and(|id| foreign.contains(&id)) {
            continue;
        }
        let owned = listed
            .as_ref()
            .is_none_or(|l| id.is_some_and(|id| l.contains(&id)));
        let read = if owned {
            body(&mut d, b, index, &mut used, opts, cx)
        } else {
            Err(Unread::Unowned)
        };
        match read {
            Ok(b) => out.bodies.extend(b),
            Err(why) => out.skipped.push(NotRead {
                id: b.number(),
                element: b.name().to_owned(),
                why,
            }),
        }
    }
    requirements::read(&mut d, root, &foreign, &mut out);
    Ok(out)
}

/// The document's part: the one `RootPart` names, or else the first. Others are named as not
/// read, and where there are any, the numbers of what only they list come with it: bodies,
/// characteristics, datums and targets.
fn the_part<'t, 'a>(
    d: &mut Document<'t, 'a>,
    root: At<'t, 'a>,
    skipped: &mut Vec<NotRead>,
) -> (Option<At<'t, 'a>>, Option<BTreeSet<u32>>) {
    let Some(product) = root.child("Product") else {
        return (None, None);
    };
    let named = d
        .named(product, "RootPart")
        .ok()
        .filter(|p| p.name() == "Part")
        .and_then(At::number);
    let parts: Vec<At<'t, 'a>> = product
        .child("PartSet")
        .into_iter()
        .flat_map(At::children)
        .collect();
    let Some(part) = parts
        .iter()
        .find(|p| named.is_some() && p.number() == named)
        .or_else(|| parts.first())
        .copied()
    else {
        return (None, None);
    };
    let own = part.number();
    let mut lists = |p: At<'t, 'a>| -> Vec<u32> {
        [
            "BodyIds",
            "CharacteristicNominalIds",
            "DatumDefinitionIds",
            "DatumTargetDefinitionIds",
        ]
        .iter()
        .flat_map(|name| d.list(p, name).unwrap_or_default())
        .collect()
    };
    let mut foreign = BTreeSet::new();
    for p in parts.iter().filter(|p| p.number() != own) {
        foreign.extend(lists(*p));
        skipped.push(NotRead {
            id: p.number(),
            element: p.name().to_owned(),
            why: Unread::kind_of(*p),
        });
    }
    if parts.len() == 1 {
        return (Some(part), None);
    }
    for id in lists(part) {
        foreign.remove(&id);
    }
    (Some(part), Some(foreign))
}

/// A body restated: its exchange, and the STEP ids of its faces, edges and vertices by number.
struct Restated<'t, 'a> {
    w: Writer,
    faces: BTreeMap<u32, u64>,
    edges: BTreeMap<u32, u64>,
    vertices: BTreeMap<u32, u64>,
    /// With whether the surface's own normal is turned.
    surfaces: BTreeMap<u32, (u64, bool)>,
    curves: BTreeMap<u32, u64>,
    /// The elements with an identifier, by number.
    marked: Vec<At<'t, 'a>>,
    /// The greatest tolerance stated, mm.
    tolerance: f64,
}

/// The body `b`, one for each piece the build makes of it; none for one without faces (wires
/// and points beside a part). The first is the part's body `index`.
fn body<'t, 'a>(
    d: &mut Document<'t, 'a>,
    b: At<'t, 'a>,
    index: usize,
    used: &mut BTreeSet<u32>,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> R<Vec<ModelBody>> {
    let id = b.number().ok_or(Unread::Number)?;
    if b.child("Transform").is_some() {
        return Err(Unread::Transform);
    }
    let mut x = Restated {
        w: Writer::new(),
        faces: BTreeMap::new(),
        edges: BTreeMap::new(),
        vertices: BTreeMap::new(),
        surfaces: BTreeMap::new(),
        curves: BTreeMap::new(),
        marked: vec![b],
        tolerance: 0.0,
    };
    let sheet = b.given("form") == Some("SHEET");
    // Each shell: its number, whether it is closed, and its STEP id.
    let mut shells: Vec<(Option<u32>, bool, bool, u64)> = Vec::new();
    for s in d.list(b, "ShellIds")? {
        let shell = own(d, s, "Shell", used)?;
        x.mark(shell);
        let turned = flag(shell, "turned", false);
        let faces = d.list(shell, "FaceIds")?;
        let mut ids = Vec::with_capacity(faces.len());
        for f in faces {
            ids.push(x.face(d, f, turned, used)?);
        }
        if ids.is_empty() {
            continue;
        }
        let closed = flag(shell, "closed", false);
        let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        let step = x.simple(kind, vec![text(""), refs(&ids)])?;
        shells.push((Some(s), closed, shell.given("form") == Some("OUTER"), step));
    }
    if shells.is_empty() {
        let mut ids = Vec::new();
        for f in d.list(b, "FaceIds")? {
            ids.push(x.face(d, f, false, used)?);
        }
        if ids.is_empty() {
            return Ok(Vec::new());
        }
        let step = x.simple("OPEN_SHELL", vec![text(""), refs(&ids)])?;
        shells.push((None, false, false, step));
    }
    let name = b.given("label").unwrap_or_default().to_owned();
    let solid = !sheet && shells.iter().all(|s| s.1);
    let items = if solid {
        let outer = shells.iter().position(|s| s.2).unwrap_or(0);
        let voids: Vec<u64> = shells
            .iter()
            .enumerate()
            .filter(|(k, _)| *k != outer)
            .map(|(_, s)| s.3)
            .collect();
        let outer = shells.get(outer).map(|s| s.3).ok_or(Unread::NoItems)?;
        if voids.is_empty() {
            vec![x.simple("MANIFOLD_SOLID_BREP", vec![text(&name), Param::Ref(outer)])?]
        } else {
            let mut oriented = Vec::with_capacity(voids.len());
            for v in voids {
                oriented.push(x.simple(
                    "ORIENTED_CLOSED_SHELL",
                    vec![text(""), Param::Derived, Param::Ref(v), boolean(true)],
                )?);
            }
            vec![x.simple(
                "BREP_WITH_VOIDS",
                vec![text(&name), Param::Ref(outer), refs(&oriented)],
            )?]
        }
    } else {
        // A model of closed and open shells would have its closed ones read as solids, sheet or
        // not: each closed one is a model of its own then, and the open ones are another.
        let of = |closed: bool| -> Vec<u64> {
            let own = shells.iter().filter(|s| s.1 == closed);
            own.map(|s| s.3).collect()
        };
        let (closed, open) = (of(true), of(false));
        let models: Vec<Vec<u64>> = if open.is_empty() {
            vec![closed]
        } else {
            closed.iter().map(|s| vec![*s]).chain([open]).collect()
        };
        let mut items = Vec::with_capacity(models.len());
        for m in models {
            let model = vec![text(&name), refs(&m)];
            items.push(x.simple("SHELL_BASED_SURFACE_MODEL", model)?);
        }
        items
    };
    let accuracy = x.tolerance.clamp(ACCURACY, MAX_ACCURACY);
    let exchange = product(&mut x, &items, solid, accuracy)
        .map(|()| std::mem::take(&mut x.w))
        .map(|w| Exchange::new(header(), w.finish(None)))
        .map_err(refused)?;
    let mut opts = *opts;
    if sheet {
        opts.closed_models = ClosedModels::Surfaces;
    }
    let mut import =
        scx_step::import(&exchange, &opts, cx).map_err(|e| Unread::Refused(e.into()))?;
    if let Some(u) = import.unbuilt.pop() {
        return Err(Unread::Unbuilt(Box::new(u.why)));
    }
    if import.built.is_empty() {
        return Err(Unread::NoItems);
    }
    let known = x.known(d, shells.iter().filter_map(|s| s.0))?;
    import
        .built
        .into_iter()
        .enumerate()
        .map(|(k, built)| {
            let name = d.copy(&name)?;
            Ok(finish((id, index + k), name, built, &known))
        })
        .collect()
}

/// The element `id` of the kind `kind`, which no other uses.
fn own<'t, 'a>(
    d: &mut Document<'t, 'a>,
    id: u32,
    kind: &str,
    used: &mut BTreeSet<u32>,
) -> R<At<'t, 'a>> {
    let e = d.at(id)?;
    if e.name() != kind {
        return Err(if e.name().starts_with(kind) {
            // A mesh of its kind (`FaceMesh`, `LoopMesh`).
            Unread::kind_of(e)
        } else {
            Unread::Reference(id)
        });
    }
    if !used.insert(id) {
        return Err(Unread::Shared(id));
    }
    Ok(e)
}

fn refused(e: P21Error) -> Unread {
    Unread::Refused(Box::new(StepError::from(e)))
}

fn text(t: &str) -> Param {
    Param::Str(t.to_owned())
}

fn refs(ids: &[u64]) -> Param {
    Param::List(ids.iter().map(|i| Param::Ref(*i)).collect())
}

fn boolean(b: bool) -> Param {
    Param::Enum(if b { "T" } else { "F" }.to_owned())
}

impl<'t, 'a> Restated<'t, 'a> {
    fn simple(&mut self, name: &str, params: Vec<Param>) -> R<u64> {
        self.w
            .add_distinct(Instance::simple(name, params))
            .map_err(refused)
    }

    /// Notes `e` if it has a persistent identifier.
    fn mark(&mut self, e: At<'t, 'a>) {
        if e.child("Attributes").is_some() {
            self.marked.push(e);
        }
    }

    fn face(
        &mut self,
        d: &mut Document<'t, 'a>,
        id: u32,
        shell_turned: bool,
        used: &mut BTreeSet<u32>,
    ) -> R<u64> {
        let f = own(d, id, "Face", used)?;
        self.mark(f);
        // Looked up before it is looked through: many faces may lie on one large surface.
        let sid = reference(need(need(f, "Surface")?, "Id")?)?;
        let (surface, back) = if let Some(k) = self.surfaces.get(&sid) {
            *k
        } else {
            let s = d.at(sid)?;
            let g = geometry::surface(d, s)?;
            let k = p42::surface(&mut self.w, &g).map_err(refused)?;
            self.surfaces.insert(sid, (k, geometry::turned(s)));
            (k, geometry::turned(s))
        };
        // The face's normal against the surface's own, which the loops run about; STEP knows no
        // turned surface.
        let turned = flag(f, "turned", false) != shell_turned;
        let same_sense = turned == back;
        let has_outer = flag(f, "hasOuter", true);
        let mut bounds = Vec::new();
        for (k, l) in d.list(f, "LoopIds")?.into_iter().enumerate() {
            let edges = self.edge_loop(d, l, used)?;
            let kind = if k == 0 && has_outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(self.simple(kind, vec![text(""), Param::Ref(edges), boolean(!turned)])?);
        }
        if bounds.is_empty() {
            // A whole sphere: STEP asks for a bound, and takes a point.
            let core = need(d.at(sid)?, "Sphere23Core").map_err(|_| Unread::Missing("LoopIds"))?;
            let north = need(need(core, "LatitudeLongitudeSweep")?, "DirNorthPole")?;
            let pole = moved(
                d.point(need(core, "Location")?)?,
                super::document::direction(north)?,
                0.5 * d.size(core, "Diameter")?,
            );
            let p = p42::point(&mut self.w, pole).map_err(refused)?;
            let v = self.simple("VERTEX_POINT", vec![text(""), Param::Ref(p)])?;
            let l = self.simple("VERTEX_LOOP", vec![text(""), Param::Ref(v)])?;
            bounds.push(self.simple("FACE_BOUND", vec![text(""), Param::Ref(l), boolean(true)])?);
        }
        let step = self.simple(
            "ADVANCED_FACE",
            vec![
                text(""),
                refs(&bounds),
                Param::Ref(surface),
                boolean(same_sense),
            ],
        )?;
        self.faces.insert(id, step);
        Ok(step)
    }

    fn edge_loop(&mut self, d: &mut Document<'t, 'a>, id: u32, used: &mut BTreeSet<u32>) -> R<u64> {
        let l = own(d, id, "Loop", used)?;
        let mut oriented = Vec::new();
        for c in need(l, "CoEdges")?.children() {
            d.spend(1)?;
            let o = need(c, "EdgeOriented")?;
            let e = d.follow(need(o, "Id")?)?;
            let edge = self.edge(d, e)?;
            oriented.push(self.simple(
                "ORIENTED_EDGE",
                vec![
                    text(""),
                    Param::Derived,
                    Param::Derived,
                    Param::Ref(edge),
                    boolean(!flag(o, "turned", false)),
                ],
            )?);
        }
        if oriented.is_empty() {
            return Err(Unread::Missing("CoEdge"));
        }
        self.simple("EDGE_LOOP", vec![text(""), refs(&oriented)])
    }

    fn edge(&mut self, d: &mut Document<'t, 'a>, e: At<'t, 'a>) -> R<u64> {
        let id = e.number().ok_or(Unread::Number)?;
        if let Some(k) = self.edges.get(&id) {
            return Ok(*k);
        }
        if e.name() != "Edge" {
            return Err(Unread::Reference(id));
        }
        self.mark(e);
        self.tolerate(d, e)?;
        let begin = d.named(e, "VertexBeg")?;
        let end = d.named(e, "VertexEnd")?;
        let ends = [self.vertex(d, begin)?, self.vertex(d, end)?];
        let c = d.named(e, "Curve")?;
        let cid = c.number().ok_or(Unread::Number)?;
        let curve = if let Some(k) = self.curves.get(&cid) {
            *k
        } else {
            let g = geometry::curve(d, c)?;
            let k = p42::curve(&mut self.w, &g).map_err(refused)?;
            self.curves.insert(cid, k);
            k
        };
        let step = self.simple(
            "EDGE_CURVE",
            vec![
                text(""),
                Param::Ref(ends[0]),
                Param::Ref(ends[1]),
                Param::Ref(curve),
                boolean(true),
            ],
        )?;
        self.edges.insert(id, step);
        Ok(step)
    }

    fn vertex(&mut self, d: &mut Document<'t, 'a>, v: At<'t, 'a>) -> R<u64> {
        let id = v.number().ok_or(Unread::Number)?;
        if let Some(k) = self.vertices.get(&id) {
            return Ok(*k);
        }
        if v.name() != "Vertex" {
            return Err(Unread::Reference(id));
        }
        self.mark(v);
        self.tolerate(d, v)?;
        let p = d.named(v, "Point")?;
        let p = d.point(need(p, "XYZ")?)?;
        let p = p42::point(&mut self.w, p).map_err(refused)?;
        let step = self.simple("VERTEX_POINT", vec![text(""), Param::Ref(p)])?;
        self.vertices.insert(id, step);
        Ok(step)
    }

    /// Notes the tolerance `e` states, which is in the document's length unit.
    fn tolerate(&mut self, d: &Document<'t, 'a>, e: At<'t, 'a>) -> R<()> {
        if let Some(t) = e.given("tolerance") {
            let t = super::tree::number(t).ok_or(Unread::Number)?;
            self.tolerance = self
                .tolerance
                .max(t * d.units.length(None).ok_or(Unread::Unit)?);
        }
        Ok(())
    }

    /// What the pieces of the body are finished with; `shells` are the numbers of its shells.
    fn known(&self, d: &Document<'t, 'a>, shells: impl Iterator<Item = u32>) -> R<Known> {
        let numbers = |of: &BTreeMap<u32, u64>| of.iter().map(|(n, step)| (*step, *n)).collect();
        let first = |s: u32| {
            let list = d.by_id.get(&s)?.child("FaceIds")?;
            Some((super::tree::id(list.children().next()?.text())?, s))
        };
        let mut uuids = BTreeMap::new();
        for e in &self.marked {
            if let Some(uuid) = persistent(*e)? {
                uuids.insert(e.number().ok_or(Unread::Number)?, uuid);
            }
        }
        Ok(Known {
            faces: numbers(&self.faces),
            edges: numbers(&self.edges),
            vertices: numbers(&self.vertices),
            shells: shells.filter_map(first).collect(),
            uuids,
        })
    }
}

/// What a body's pieces are finished with, made once for all of them.
struct Known {
    /// The document's numbers of faces, edges and vertices, by their STEP ids.
    faces: BTreeMap<u64, u32>,
    edges: BTreeMap<u64, u32>,
    vertices: BTreeMap<u64, u32>,
    /// Each shell by its first face.
    shells: BTreeMap<u32, u32>,
    /// The identifiers of the elements that have one.
    uuids: BTreeMap<u32, Uuid>,
}

/// The piece `built`, the part's body `body`, of the `Body` numbered `id`, with its entities by
/// number and their identifiers. The work is the piece's, not the whole body's.
fn finish((id, body): (u32, usize), name: String, built: Built, known: &Known) -> ModelBody {
    let Known {
        faces,
        edges,
        vertices,
        shells,
        uuids,
    } = known;
    let b = &built.body;
    let mut entities: Vec<EntityId> = Vec::new();
    let mut add = |entity, id| entities.push(EntityId { body, entity, id });
    for (step, f) in &built.faces {
        if let Some(n) = faces.get(step) {
            add(Entity::Face(*f), *n);
        }
    }
    for (step, e) in &built.edges {
        if let Some(n) = edges.get(step) {
            add(Entity::Edge(*e), *n);
        }
    }
    for (step, v) in &built.vertices {
        if let Some(n) = vertices.get(step) {
            add(Entity::Vertex(*v), *n);
        }
    }
    // A shell is the kernel's shell of its first face, on the side of the material.
    let of_face: BTreeMap<u32, FaceId> = built
        .faces
        .iter()
        .filter_map(|(step, f)| Some((*faces.get(step)?, *f)))
        .collect();
    let mut holds: BTreeMap<FaceId, ShellId> = BTreeMap::new();
    for r in b
        .regions()
        .filter(|r| r.is_solid())
        .chain(b.regions().filter(|r| !r.is_solid()))
    {
        for s in r.shells() {
            for (f, _) in s.faces() {
                holds.entry(f.id()).or_insert_with(|| s.id());
            }
        }
    }
    for (n, f) in &of_face {
        if let (Some(s), Some(shell)) = (shells.get(n), holds.get(f)) {
            add(Entity::Shell(*shell), *s);
        }
    }
    if let Some(r) = b.regions().find(|r| r.is_solid()) {
        add(Entity::Region(r.id()), id);
    }
    let identifiers = entities
        .iter()
        .filter_map(|e| {
            Some(Identified {
                entity: e.entity,
                uuid: uuids.get(&e.id)?.clone(),
            })
        })
        .collect();
    ModelBody {
        id,
        name,
        built,
        entities,
        identifiers,
    }
}

/// The persistent identifier among `e`'s attributes.
pub(super) fn persistent(e: At<'_, '_>) -> R<Option<Uuid>> {
    let Some(a) = e
        .child("Attributes")
        .into_iter()
        .flat_map(At::children)
        .find(|a| a.name() == "AttributeQPId" && a.given("name") == Some(PERSISTENT_ID))
    else {
        return Ok(None);
    };
    Uuid::new(need(a, "Value")?.text())
        .map(Some)
        .map_err(|_| Unread::Number)
}

fn header() -> Header {
    let description = FileDescription {
        description: vec!["QIF import".to_owned()],
        implementation_level: "2;1".to_owned(),
    };
    let file_name = FileName {
        preprocessor_version: "solidcorex QIF".to_owned(),
        ..FileName::default()
    };
    let schema = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }";
    Header::new(&description, &file_name, &[schema.to_owned()])
}

/// The product that has `items`, in mm and radians with `accuracy` (mm).
fn product(
    x: &mut Restated<'_, '_>,
    items: &[u64],
    solid: bool,
    accuracy: f64,
) -> Result<(), P21Error> {
    let w = &mut x.w;
    let r = Param::Ref;
    let none = || text("");
    let mut add = |name: &str, params: Vec<Param>| w.add_distinct(Instance::simple(name, params));
    let app = add("APPLICATION_CONTEXT", vec![text("mechanical design")])?;
    let pc = add("PRODUCT_CONTEXT", vec![none(), r(app), text("mechanical")])?;
    let dc = add(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![text("part definition"), r(app), text("design")],
    )?;
    let p = add("PRODUCT", vec![none(), none(), none(), refs(&[pc])])?;
    let f = add("PRODUCT_DEFINITION_FORMATION", vec![none(), none(), r(p)])?;
    let pd = add(
        "PRODUCT_DEFINITION",
        vec![text("design"), none(), r(f), r(dc)],
    )?;
    let shape = add("PRODUCT_DEFINITION_SHAPE", vec![none(), none(), r(pd)])?;
    let named = || Record::new("NAMED_UNIT", vec![Param::Derived]);
    let si = |prefix: Param, unit: &str| {
        Record::new("SI_UNIT", vec![prefix, Param::Enum(unit.to_owned())])
    };
    let mm = w.add(Instance::complex(vec![
        Record::new("LENGTH_UNIT", vec![]),
        named(),
        si(Param::Enum("MILLI".to_owned()), "METRE"),
    ]))?;
    let rad = w.add(Instance::complex(vec![
        named(),
        Record::new("PLANE_ANGLE_UNIT", vec![]),
        si(Param::Unset, "RADIAN"),
    ]))?;
    let sr = w.add(Instance::complex(vec![
        named(),
        si(Param::Unset, "STERADIAN"),
        Record::new("SOLID_ANGLE_UNIT", vec![]),
    ]))?;
    let within = w.add_distinct(Instance::simple(
        "UNCERTAINTY_MEASURE_WITH_UNIT",
        vec![
            Param::typed("LENGTH_MEASURE", Param::Real(accuracy)),
            r(mm),
            text("distance_accuracy_value"),
            none(),
        ],
    ))?;
    let context = w.add_distinct(Instance::complex(vec![
        Record::new("GEOMETRIC_REPRESENTATION_CONTEXT", vec![Param::Int(3)]),
        Record::new("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", vec![refs(&[within])]),
        Record::new("GLOBAL_UNIT_ASSIGNED_CONTEXT", vec![refs(&[mm, rad, sr])]),
        Record::new("REPRESENTATION_CONTEXT", vec![none(), none()]),
    ]))?;
    let kind = if solid {
        "ADVANCED_BREP_SHAPE_REPRESENTATION"
    } else {
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
    };
    let rep = w.add_distinct(Instance::simple(
        kind,
        vec![none(), refs(items), r(context)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_DEFINITION_REPRESENTATION",
        vec![r(shape), r(rep)],
    ))?;
    Ok(())
}
