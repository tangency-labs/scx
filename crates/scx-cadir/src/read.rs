// Written for solidcorex. Apache-2.0.
//! The reader: a [`Model`] into bodies, one region at a time, each entity decided once (R22).
//!
//! Each region is read in one pass of two phases.
//!
//! 1. **Decide.** Every face the region's shells list is accepted or refused with a typed
//!    [`Cause`]: its id, its owner (the face must name the shell listing it, its loops the face,
//!    their coedges the loop, and each is listed once), its numbers (finite, tolerances not
//!    negative), its surface and its edges' curves made (by the STEP build's own conversion,
//!    [`scx_step::carriers`], within the region's allowance), and its edges of no curve
//!    (collapsed). Nothing is retried: a refused face stays refused, and the region is built from
//!    the faces accepted.
//! 2. **Build.** The accepted faces go to the shared finishing step ([`scx_step::assemble`]),
//!    which shares the model's vertices and edges, encloses the gaps, writes the pcurves and
//!    orients the shells. Two edges of the model in one place, where the body touches itself along
//!    them, are one edge there ([`Note::CopiesJoined`] where they are written differently). A
//!    region with a face refused is built as a sheet: its faces close no volume. With [`Gaps::Closing`], a region whose topology does not close is built again a
//!    sheet per face from the same decisions and sewn within the allowance, as the STEP build's
//!    `build_closing_gaps` does.
//!
//! Nothing is snapped. A collapsed edge (no curve, or a degenerate one) is left out of its loop,
//! as a pole's is in STEP; its two vertices, where distinct, are joined only within the region's
//! allowance, and the join is recorded ([`Joined`]); farther apart, the faces through it are
//! refused ([`Cause::Collapsed`]). A loop of collapsed edges only is the point bound at its
//! vertex. An edge is bounded by its vertices (the edge's stated interval is not read, as the
//! STEP build does not read a file's trims).
//!
//! A coedge's pcurve (PF1649) is taken where the face's chart is the kernel's uv (a plane or a
//! NURBS surface stated directly, in millimetres, not recognized as another kind): it is handed
//! to the finishing step as given, which takes it in place of a fit where the exact writer has
//! no closed form, and only while the edge made runs the model edge's curve its own way. It may
//! lie off that curve by the edge's own stated tolerance and the resolution together, where that
//! tolerance is more than the edge's gap from its faces ([`Assembler::edge_tolerance`]). A
//! pcurve there that is not a curve refuses the face ([`Cause::Pcurve`]). Elsewhere it is not
//! read: the exact writer's closed forms (or the fitter, as without one) make the pcurve.
//!
//! A surface given by its definition ([`SurfaceCarrier::Defined`]) is read by its net, exactly as
//! that net alone would be (a net that is a torus or a cylinder within the allowance is that, as any
//! other), and [`RegionRead::left_out`] says for each face what was left out and why. One
//! definition is taken: a ball patch is the sphere it states where the net is shown to lie on it
//! within the face's own tolerance. An edge on a net that is a line, a circle or an ellipse is the
//! net, and named too. What the model says of the distance between a net and its definition is
//! handed on and used for nothing. Points multiplied by their weights are divided by them.
//!
//! The work is linear in the model: each id kind is indexed once, each face, loop, coedge, shell
//! and region is read at most once (the owner and once-only checks), and each vertex, edge and
//! carrier is made once and shared. Only a surface turned or extruded from a curve is made for each
//! face, over the box of that face's edges.

use std::borrow::Cow;
use std::collections::HashMap;
use std::sync::Arc;

use scx_brep::op::{Cx, Outcome};
use scx_brep::{Brep, Changes, EdgeId, FaceId, VertexId};
use scx_check::{Findings, Scope};
use scx_curve::{Curve as MadeCurve, Curve2 as MadeCurve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::frame::Sense as Way;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_p21::part42::geom;
use scx_step::assemble::{
    Assembled, Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec, allowance,
    joined_touching, sew_on,
};
use scx_step::carriers::{self, Recognize};
use scx_step::{BuildError, Note, Raise, Recognition, ShellRole, SolidOrSheet, Uncertainty, Waits};
use scx_stitch::{StitchReport, open_edges};
use scx_surface::{Sphere, Surface as MadeSurface};

use crate::carrier::{Carriers, Made, Room, divides, interrupted, pay_pcurve, rigid};
use crate::cause::{Cause, ModelError};
use crate::definition::{Against, Claim, ClaimBasis, SurfaceDefinition};
use crate::index::Index;
use crate::key::{Kind, key};
use crate::keys::KeyMap;
use crate::left_out::{LeftOut, NotKept, WhyLeftOut, in_mm, near, sphere};
use crate::{
    BodyKind, Boundary, CurveCarrier, EdgeCarrier, FaceLoops, LengthUnit, Model, Pcurve, Sense,
    SurfaceCarrier,
};

/// What to do with a region whose topology does not close.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Gaps {
    /// Build it as written: loops that do not close or edges that do not pair refuse the region
    /// ([`scx_step::build`]'s rule).
    AsWritten,
    /// Build it again a sheet per face and sew within the allowance
    /// ([`scx_step::build_closing_gaps`]'s rule).
    Closing,
}

/// A model read: each body, in the model's order.
#[derive(Debug)]
pub struct Read {
    /// The bodies.
    pub bodies: Vec<BodyRead>,
}

/// One body read.
#[derive(Debug)]
pub struct BodyRead {
    /// The body's id.
    pub id: String,
    /// Its regions, or why the body is refused as a whole (a wire body, or a placement that is
    /// not rigid).
    pub outcome: Result<ReadBody, Cause>,
}

/// A body's regions, and its placement.
#[derive(Debug)]
pub struct ReadBody {
    /// The placement the model gives the body, checked rigid, its translation in millimetres:
    /// the rows of `[R | t]`. The bodies are built where their carriers are; placing them is the
    /// caller's.
    pub placement: Option<[[f64; 4]; 3]>,
    /// Its regions, in the body's order.
    pub regions: Vec<RegionRead>,
}

/// One region read.
#[derive(Debug)]
pub struct RegionRead {
    /// The region's id as the body lists it.
    pub id: String,
    /// The faces refused, each with its cause, in the shells' order.
    pub refused: Vec<Refusal>,
    /// The faces read from their nets, their definition left out, and the edges whose form was, in
    /// the order the faces are listed, an edge with the first face on it. A face refused when the
    /// region is built is in [`Self::refused`] as well.
    pub left_out: Vec<LeftOut>,
    /// The vertices joined across collapsed edges while deciding the region.
    pub joined: Vec<Joined>,
    /// The region built, or why it is not.
    pub outcome: Result<Loaded, Cause>,
}

/// A face refused.
#[derive(Clone, Debug, PartialEq)]
pub struct Refusal {
    /// The face's id as its shell lists it.
    pub face: String,
    /// Why.
    pub cause: Cause,
}

/// Two vertices of a collapsed edge made one, within the region's allowance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Joined {
    /// The edge's key.
    pub edge: u64,
    /// The vertex joined (its key).
    pub vertex: u64,
    /// The vertex it is joined into (its key), which the body keeps.
    pub into: u64,
    /// How far apart they were, in millimetres.
    pub distance: f64,
}

/// A region built. Entities are named by key ([`crate::key::entity`], [`Model::id_of`]).
#[derive(Debug)]
pub struct Loaded {
    /// What it is built as: a solid where every face is accepted and the body is one (or a
    /// general body whose edges all pair), a sheet otherwise.
    pub kind: SolidOrSheet,
    /// The body, where the model's carriers are, in millimetres.
    pub body: Brep,
    /// The faces built on a quadric written as another kind (keys: face, surface).
    pub recognized: Vec<Recognition>,
    /// The accuracies raised to certified gaps, in key order.
    pub raised: Vec<Raise>,
    /// What the finishing step changed, in order.
    pub notes: Vec<Note>,
    /// The import check's findings.
    pub findings: Findings,
    /// Each face key and the face it is.
    pub faces: Vec<(u64, FaceId)>,
    /// Each edge key and the edges standing for it.
    pub edges: Vec<(u64, EdgeId)>,
    /// Each vertex key and the vertices standing for it.
    pub vertices: Vec<(u64, VertexId)>,
    /// The shells' wire edges and free vertices, which are not read.
    pub unread: Vec<(Kind, String)>,
    /// The stitch's report where the region was sewn ([`Gaps::Closing`]).
    pub stitch: Option<StitchReport>,
}

impl Loaded {
    /// Each face, edge and vertex of [`Self::body`] and the key of the model entity it is read
    /// from, both ways (one key may stand for several edges where the region is sewn). Built on
    /// each call from [`Self::faces`], [`Self::edges`] and [`Self::vertices`], so build it once
    /// and keep it.
    #[must_use]
    pub fn key_map(&self) -> KeyMap {
        KeyMap::read(&self.faces, &self.edges, &self.vertices)
    }
}

impl Outcome for Loaded {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    /// Made from nothing, so nothing to say but the body's own Sampled and Decided records
    /// ([`marked`](scx_brep::op::marked)), read when asked.
    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Owned(scx_brep::op::marked(Vec::new(), &self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// Reads every body of `model`, each region once.
///
/// # Errors
///
/// [`ModelError`] where the unit or the model's tolerance is hostile. Every other fault refuses
/// only the body, region or face it is in, with its [`Cause`].
pub fn read(model: &Model, gaps: Gaps, cx: &mut Cx<'_>) -> Result<Read, ModelError> {
    let mm = model.units.millimetres();
    if !(mm.is_finite() && mm > 0.0) {
        return Err(ModelError::Unit { millimetres: mm });
    }
    if let Some(t) = model.tolerance
        && !(t.is_finite() && t >= 0.0)
    {
        return Err(ModelError::Tolerance(t));
    }
    let mut r = Reader::new(model, mm);
    let bodies = model
        .bodies
        .iter()
        .map(|b| BodyRead {
            id: b.id.clone(),
            outcome: r.body(b, gaps, cx),
        })
        .collect();
    Ok(Read { bodies })
}

/// An edge decided: on a curve, or collapsed (no curve, or a point).
#[derive(Clone, Debug)]
enum EdgeIs {
    Curve {
        curve: usize,
        made: MadeCurve,
        /// Whether `made` runs at the model curve's own parameter, so a pcurve over it is one
        /// over `made` (not where a two-point segment of uneven weights is read as its line).
        same_parameter: bool,
        start: usize,
        end: usize,
    },
    Collapsed {
        start: usize,
        end: usize,
    },
}

/// What a face is read without, why, and what the model claims of it.
type Without = (NotKept, WhyLeftOut, Claim);

/// The surface a definition is taken as and how far its net is from it, or what the face is read without.
type Kept = Result<(MadeSurface, Length), Without>;

/// A face accepted, with what the build needs.
#[derive(Clone)]
struct Plan {
    face: usize,
    shell: usize,
    surface: usize,
    made: MadeSurface,
    deviation: Option<Length>,
    natural: bool,
    bounds: Vec<(Vec<(usize, Sense)>, bool)>,
    /// The pcurves the model gives, where the face's chart is the kernel's uv (PF1649): each
    /// with its bound's index in `bounds` and its use's in the bound. Empty where there are
    /// none, so a model without them allocates nothing here.
    pcurves: Vec<(usize, usize, MadeCurve2)>,
    points: Vec<usize>,
}

/// Whether each face, loop, coedge, shell and region has been listed.
struct Listed {
    regions: Vec<bool>,
    shells: Vec<bool>,
    faces: Vec<bool>,
    loops: Vec<bool>,
    coedges: Vec<bool>,
}

/// Marks `i` listed; `false` where it already was.
fn first(flags: &mut [bool], i: usize) -> bool {
    match flags.get_mut(i) {
        Some(f) if !*f => {
            *f = true;
            true
        }
        _ => false,
    }
}

fn twice(kind: Kind, id: &str) -> Cause {
    Cause::Twice {
        kind,
        id: id.to_owned(),
    }
}

fn owner(kind: Kind, id: &str, of: &str) -> Cause {
    Cause::Owner {
        kind,
        id: id.to_owned(),
        owner: of.to_owned(),
    }
}

/// An index the model's own index gave that names nothing: not reached, since the index is
/// built from the lists it indexes.
fn gone(kind: Kind) -> Cause {
    Cause::Missing {
        kind,
        id: String::new(),
    }
}

fn not_finite(kind: Kind, id: &str) -> Cause {
    Cause::NotFinite {
        kind,
        id: id.to_owned(),
    }
}

fn point3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// What was made of the region's surfaces, by their place in the model, each once however many faces are
/// on it.
struct Surfaces<'d> {
    /// The surface, and how far recognizing it as another kind moved it.
    made: HashMap<usize, Result<Carrier, Cause>>,
    /// The edges of the faces on swept surfaces, each added once, for how far such a face reaches.
    edges: Assembler<'d>,
    /// The sphere a ball patch's net is shown to lie on ([`near`]).
    near: HashMap<usize, Option<(Sphere, Length)>>,
}

/// A surface as a face is on it, and how far recognizing it as another kind moved it.
type MadeOn = (MadeSurface, Option<Length>);

/// What was made of a surface of the model.
#[derive(Clone)]
enum Carrier {
    /// One surface for all its faces.
    Made(MadeOn),
    /// A swept surface, made for each face over the piece the face reaches.
    Swept(Arc<geom::Surface>),
}

struct Reader<'m> {
    m: &'m Model,
    ids: Index<'m>,
    mm: f64,
    carriers: Carriers<'m>,
    listed: Listed,
    vertices: Vec<Option<Result<[f64; 3], Cause>>>,
    edges: Vec<Option<Result<EdgeIs, Cause>>>,
    /// Each curve made, with whether it runs at the model curve's own parameter.
    curves: Vec<Option<Result<(MadeCurve, bool), Cause>>>,
    /// The size in millimetres of each source's unit, by its id; `None` where the model repeats the id
    /// or the size is not finite and above 0.
    sources: HashMap<&'m str, Option<f64>>,
    /// The edges whose form was said to be left out.
    said: Vec<bool>,
    /// The union-find of vertices joined across collapsed edges.
    parent: Vec<usize>,
}

impl<'m> Reader<'m> {
    fn new(m: &'m Model, mm: f64) -> Self {
        let mut sources = HashMap::with_capacity(m.sources.len());
        for s in &m.sources {
            let size = s.units.millimetres();
            let size = (size.is_finite() && size > 0.0).then_some(size);
            (sources.entry(s.id.as_str()))
                .and_modify(|v| *v = None)
                .or_insert(size);
        }
        Self {
            sources,
            said: vec![false; m.edges.len()],
            m,
            ids: Index::new(m),
            mm,
            carriers: Carriers::new(m, mm),
            listed: Listed {
                regions: vec![false; m.regions.len()],
                shells: vec![false; m.shells.len()],
                faces: vec![false; m.faces.len()],
                loops: vec![false; m.loops.len()],
                coedges: vec![false; m.coedges.len()],
            },
            vertices: vec![None; m.vertices.len()],
            edges: vec![None; m.edges.len()],
            curves: vec![None; m.curves.len()],
            parent: (0..m.vertices.len()).collect(),
        }
    }

    fn body(&mut self, b: &'m crate::Body, gaps: Gaps, cx: &mut Cx<'_>) -> Result<ReadBody, Cause> {
        let kind = match b.kind {
            BodyKind::Solid => Some(SolidOrSheet::Solid),
            BodyKind::Sheet => Some(SolidOrSheet::Sheet),
            BodyKind::General => None,
            BodyKind::Wire => return Err(Cause::Wire),
        };
        let placement = match &b.placement {
            None => None,
            Some(p) => Some(
                rigid(p, self.mm)
                    .map_err(|fault| Cause::Placement {
                        kind: Kind::Body,
                        id: b.id.clone(),
                        fault,
                    })?
                    .rows(),
            ),
        };
        let regions = b
            .regions
            .iter()
            .map(|rid| {
                let mut joined = Vec::new();
                let mut refused = Vec::new();
                let mut left_out = Vec::new();
                let notes = (&mut refused, &mut left_out, &mut joined);
                let outcome = self.region(b, rid, kind, gaps, notes, cx);
                RegionRead {
                    id: rid.clone(),
                    refused,
                    left_out,
                    joined,
                    outcome,
                }
            })
            .collect();
        Ok(ReadBody { placement, regions })
    }

    fn root(&mut self, v: usize) -> usize {
        scx_base::union_find::root(&mut self.parent, v)
    }

    fn vertex(&mut self, i: usize) -> Result<[f64; 3], Cause> {
        if let Some(Some(r)) = self.vertices.get(i) {
            return r.clone();
        }
        let v = self.m.vertices.get(i).ok_or_else(|| gone(Kind::Vertex))?;
        let r = if v.point.iter().all(|x| x.is_finite()) {
            Ok(v.point.map(|x| x * self.mm))
        } else {
            Err(not_finite(Kind::Vertex, &v.id))
        };
        if let Some(s) = self.vertices.get_mut(i) {
            *s = Some(r.clone());
        }
        r
    }

    /// The curve at `i` made, with whether it runs at the model curve's own parameter
    /// ([`carriers::edge_curve`]); `None` for a point.
    fn made_curve(
        &mut self,
        i: usize,
        room: &mut Room<'_>,
    ) -> Result<Option<(MadeCurve, bool)>, Cause> {
        if let Some(Some(r)) = self.curves.get(i) {
            return r.clone().map(Some);
        }
        let r = match self.carriers.curve(&self.ids, i, room)? {
            Made::Point(_) => return Ok(None),
            Made::Curve(g) => carriers::edge_curve(key(Kind::Curve, i), &g).map_err(Cause::Build),
        };
        if let Some(s) = self.curves.get_mut(i) {
            *s = Some(r.clone());
        }
        r.map(Some)
    }

    /// The edge at `i`, decided once. Where `room` ends it, it stays undecided.
    fn edge(&mut self, i: usize, room: &mut Room<'_>) -> Result<EdgeIs, Cause> {
        if let Some(Some(r)) = self.edges.get(i) {
            return r.clone();
        }
        let r = self.decide_edge(i, room);
        if let Err(e) = &r
            && interrupted(e)
        {
            return r;
        }
        if let Some(s) = self.edges.get_mut(i) {
            *s = Some(r.clone());
        }
        r
    }

    /// The edge at `i` of a face accepted, which decided it.
    fn decided(&self, i: usize) -> Result<EdgeIs, Cause> {
        (self.edges.get(i).cloned().flatten()).unwrap_or_else(|| Err(gone(Kind::Edge)))
    }

    fn decide_edge(&mut self, i: usize, room: &mut Room<'_>) -> Result<EdgeIs, Cause> {
        let m = self.m;
        let e = m.edges.get(i).ok_or_else(|| gone(Kind::Edge))?;
        let start = self.ids.get(Kind::Vertex, &e.start)?;
        let end = self.ids.get(Kind::Vertex, &e.end)?;
        self.vertex(start)?;
        self.vertex(end)?;
        let curve = match &e.carrier {
            EdgeCarrier::Free | EdgeCarrier::Endpoints(_) => None,
            EdgeCarrier::Curve(c) | EdgeCarrier::Bounded { curve: c, .. } => {
                Some(self.ids.get(Kind::Curve, c)?)
            }
        };
        let Some(curve) = curve else {
            return Ok(EdgeIs::Collapsed { start, end });
        };
        Ok(match self.made_curve(curve, room)? {
            Some((made, same_parameter)) => EdgeIs::Curve {
                curve,
                made,
                same_parameter,
                start,
                end,
            },
            None => EdgeIs::Collapsed { start, end },
        })
    }

    /// The face listed as `fid` in the shell at position `shell` of the region, decided.
    fn plan(
        &mut self,
        fi: usize,
        shell: usize,
        (allowance, own): (f64, f64),
        surfaces: &mut Surfaces<'_>,
        rec: &mut Recognize<'_>,
        (left_out, joined): (&mut Vec<LeftOut>, &mut Vec<Joined>),
    ) -> Result<Plan, Cause> {
        let m = self.m;
        let f = m.faces.get(fi).ok_or_else(|| gone(Kind::Face))?;
        let si = self.ids.get(Kind::Surface, &f.surface)?;
        let carrier = if let Some(r) = surfaces.made.get(&si) {
            r.clone()?
        } else {
            let mut room = Room {
                budget: &mut *rec.budget,
                stop: rec.stop,
            };
            let g = self.carriers.surface(&self.ids, si, &mut room);
            let r = g.and_then(|g| {
                if carriers::reaches(&g) {
                    return Ok(Carrier::Swept(g));
                }
                carriers::surface(key(Kind::Surface, si), &g, rec)
                    .map(Carrier::Made)
                    .map_err(Cause::Build)
            });
            surfaces.made.insert(si, r.clone());
            r?
        };
        let (mut made, mut deviation) = match carrier {
            Carrier::Made(made) => made,
            Carrier::Swept(g) => self.swept(f, si, &g, &mut surfaces.edges, rec)?,
        };
        // What of the face was left out, and the edges whose form was: said if the face is accepted.
        let mut lost = None;
        let mut forms: Vec<(usize, Claim)> = Vec::new();
        match self.without(si, (&made, deviation), own, &mut surfaces.near, rec)? {
            Some(Ok((sphere, bound))) => (made, deviation) = (sphere, Some(bound)),
            Some(Err((of, why, claim))) => lost = Some((of, why, claim)),
            None => {}
        }
        // The model's pcurves are taken where its chart is the kernel's uv: a plane or a NURBS
        // surface stated directly (not placed, not recognized as another kind), in millimetres
        // (PF1649). Elsewhere the exact writer's closed forms (or the fitter) make them.
        let charted = m.units == LengthUnit::Millimetre
            && deviation.is_none()
            && matches!(
                (m.surfaces.get(si).map(|s| &s.carrier), &made),
                (Some(SurfaceCarrier::Plane { .. }), MadeSurface::Plane(_))
                    | (
                        Some(
                            SurfaceCarrier::Nurbs(_)
                                | SurfaceCarrier::NurbsWeighted(_)
                                | SurfaceCarrier::Defined(_)
                        ),
                        MadeSurface::Nurbs(_)
                    )
            );
        let mut pcurves = Vec::new();
        let loops: Vec<(&String, bool)> = match &f.loops {
            FaceLoops::Unspecified(v) => v.iter().map(|l| (l, false)).collect(),
            FaceLoops::Classified { outer, inner } => core::iter::once((outer, true))
                .chain(inner.iter().map(|l| (l, false)))
                .collect(),
        };
        let mut bounds = Vec::with_capacity(loops.len());
        let mut points = Vec::new();
        for (lid, outer) in loops {
            let li = self.ids.get(Kind::Loop, lid)?;
            let l = m.loops.get(li).ok_or_else(|| gone(Kind::Loop))?;
            if l.face != f.id {
                return Err(owner(Kind::Loop, lid, &l.face));
            }
            if !first(&mut self.listed.loops, li) {
                return Err(twice(Kind::Loop, lid));
            }
            let ring = match &l.boundary {
                Boundary::Vertex(v) => {
                    let vi = self.ids.get(Kind::Vertex, v)?;
                    self.vertex(vi)?;
                    points.push(vi);
                    continue;
                }
                Boundary::Ring(r) => r,
            };
            if ring.is_empty() {
                return Err(Cause::EmptyLoop { id: lid.clone() });
            }
            let mut uses = Vec::with_capacity(ring.len());
            let mut pole = None;
            for cid in ring {
                let ci = self.ids.get(Kind::Coedge, cid)?;
                let c = m.coedges.get(ci).ok_or_else(|| gone(Kind::Coedge))?;
                if c.owner_loop != l.id {
                    return Err(owner(Kind::Coedge, cid, &c.owner_loop));
                }
                if !first(&mut self.listed.coedges, ci) {
                    return Err(twice(Kind::Coedge, cid));
                }
                let ei = self.ids.get(Kind::Edge, &c.edge)?;
                let mut room = Room {
                    budget: &mut *rec.budget,
                    stop: rec.stop,
                };
                match self.edge(ei, &mut room)? {
                    EdgeIs::Curve {
                        same_parameter,
                        curve,
                        ..
                    } => {
                        if let Some(claim) = self.form(curve) {
                            forms.push((ei, claim));
                        }
                        // A pcurve is over the model curve's parameter: not taken where the
                        // edge is read at another (the writer's closed form or the fit makes it).
                        if charted
                            && same_parameter
                            && let Some(p) = &c.pcurve
                        {
                            pay_pcurve(p, &mut room)?;
                            let p = pcurve2(p).ok_or_else(|| Cause::Pcurve { id: cid.clone() })?;
                            pcurves.push((bounds.len(), uses.len(), p));
                        }
                        uses.push((ei, c.sense));
                    }
                    EdgeIs::Collapsed { start, end } => {
                        self.collapse(ei, start, end, allowance, joined)?;
                        pole.get_or_insert(start);
                    }
                }
            }
            if uses.is_empty() {
                // Collapsed edges only: the point bound at their vertex.
                points.extend(pole);
            } else {
                bounds.push((uses, outer));
            }
        }
        left_out.extend(lost.map(|(of, why, claim)| LeftOut {
            kind: Kind::Face,
            id: f.id.clone(),
            of,
            why,
            claim,
        }));
        for (ei, claim) in forms {
            if let Some(e) = m.edges.get(ei)
                && first(&mut self.said, ei)
            {
                left_out.push(LeftOut {
                    kind: Kind::Edge,
                    id: e.id.clone(),
                    of: NotKept::CurveForm,
                    why: WhyLeftOut::NotRead,
                    claim,
                });
            }
        }
        Ok(Plan {
            face: fi,
            shell,
            surface: si,
            made,
            deviation,
            natural: f.sense == Sense::Forward,
            bounds,
            pcurves,
            points,
        })
    }

    /// The swept surface at `si`, `g`, as the face `f` is on it: over the box of the face's own edges
    /// and points, as the STEP build makes it. A line turned or a curve extruded has no end of its
    /// own, so where an edge has no box the surface is refused by its kind.
    fn swept(
        &mut self,
        f: &crate::Face,
        si: usize,
        g: &geom::Surface,
        edges: &mut Assembler<'_>,
        rec: &mut Recognize<'_>,
    ) -> Result<MadeOn, Cause> {
        let m = self.m;
        let loops: Vec<&String> = match &f.loops {
            FaceLoops::Unspecified(v) => v.iter().collect(),
            FaceLoops::Classified { outer, inner } => {
                core::iter::once(outer).chain(inner).collect()
            }
        };
        let (mut corners, mut hull, mut enclosed) = (Vec::new(), Hull3d::EMPTY, true);
        for lid in loops {
            let li = self.ids.get(Kind::Loop, lid)?;
            let l = m.loops.get(li).ok_or_else(|| gone(Kind::Loop))?;
            let ring = match &l.boundary {
                Boundary::Vertex(v) => {
                    let vi = self.ids.get(Kind::Vertex, v)?;
                    corners.push(point3(self.vertex(vi)?));
                    continue;
                }
                Boundary::Ring(r) => r,
            };
            for cid in ring {
                let ci = self.ids.get(Kind::Coedge, cid)?;
                let c = m.coedges.get(ci).ok_or_else(|| gone(Kind::Coedge))?;
                let ei = self.ids.get(Kind::Edge, &c.edge)?;
                let mut room = Room {
                    budget: &mut *rec.budget,
                    stop: rec.stop,
                };
                match self.edge(ei, &mut room)? {
                    EdgeIs::Curve { .. } => {
                        let (e, _) = self
                            .commit_edge(edges, ei, rec.budget, rec.stop)
                            .map_err(Cause::Build)?;
                        corners.extend(edges.edge_points(e).into_iter().skip(1));
                        match edges.edge_box(e) {
                            Some(b) => hull.add_extent(b),
                            None => enclosed = false,
                        }
                    }
                    EdgeIs::Collapsed { start, end } => {
                        corners.push(point3(self.vertex(start)?));
                        corners.push(point3(self.vertex(end)?));
                    }
                }
            }
        }
        for &p in &corners {
            hull.add(p);
        }
        let reach = if enclosed { hull.finish() } else { None };
        carriers::surface_over(key(Kind::Surface, si), g, rec, &corners, reach.as_ref())
            .map_err(Cause::Build)
    }

    /// What a face on the surface at `si`, made from its net as `made`, is without: nothing (`None`);
    /// its definition or the form of the curve it sweeps, by its name, with why and what the model
    /// claims of it; or the net, where it is shown to lie within `own` of the sphere a ball patch
    /// states, which it then is, with that bound.
    fn without(
        &self,
        si: usize,
        made: (&MadeSurface, Option<Length>),
        own: f64,
        nears: &mut HashMap<usize, Option<(Sphere, Length)>>,
        rec: &mut Recognize<'_>,
    ) -> Result<Option<Kept>, Cause> {
        let Some(end) = self.carriers.surface_end(si) else {
            return Ok(None);
        };
        Ok(match end {
            SurfaceCarrier::Defined(d) => {
                let direct = matches!(
                    self.m.surfaces.get(si).map(|s| &s.carrier),
                    Some(SurfaceCarrier::Defined(_))
                );
                let read = match &d.definition {
                    SurfaceDefinition::BallPatch(b) if direct => {
                        let inside = match &d.source {
                            None => Some(self.mm),
                            Some(id) => self.sources.get(id.as_str()).copied().flatten(),
                        };
                        let near = if let Some(known) = nears.get(&si) {
                            *known
                        } else {
                            let found = near(made, rec)?;
                            nears.insert(si, found);
                            found
                        };
                        sphere((d, b), near, (self.mm, inside), own)
                    }
                    _ => Err(WhyLeftOut::NotRead),
                };
                let named = |why| (NotKept::of(&d.definition), why, in_mm(&d.claim, self.mm));
                Some(read.map_err(named))
            }
            SurfaceCarrier::Extrusion { profile, .. }
            | SurfaceCarrier::Revolution { profile, .. } => {
                let claim = (self.ids.get(Kind::Curve, profile).ok()).and_then(|i| self.form(i));
                claim.map(|c| Err((NotKept::CurveForm, WhyLeftOut::NotRead, c)))
            }
            _ => None,
        })
    }

    /// What the model claims of the net of the curve at `i`, resolved, where the curve is given as the
    /// net of a line, circle or ellipse, placed or not.
    fn form(&self, i: usize) -> Option<Claim> {
        match self.carriers.curve_end(i)? {
            CurveCarrier::Form(f) => {
                let claim = Claim {
                    bound: f.within,
                    basis: ClaimBasis::Estimated,
                    against: Against::Definition,
                    aim: None,
                };
                Some(in_mm(&claim, self.mm))
            }
            _ => None,
        }
    }

    /// A collapsed edge's vertices made one, within `allowance`.
    fn collapse(
        &mut self,
        edge: usize,
        start: usize,
        end: usize,
        allowance: f64,
        joined: &mut Vec<Joined>,
    ) -> Result<(), Cause> {
        let (a, b) = (self.root(start), self.root(end));
        if a == b {
            return Ok(());
        }
        let d = distance(self.vertex(a)?, self.vertex(b)?);
        if d > allowance {
            return Err(Cause::Collapsed {
                edge: self
                    .m
                    .edges
                    .get(edge)
                    .map_or_else(String::new, |e| e.id.clone()),
                distance: d,
                allowance,
            });
        }
        // The lower index is kept, so the join does not depend on which face meets it first.
        let (keep, gone) = if a < b { (a, b) } else { (b, a) };
        if let Some(p) = self.parent.get_mut(gone) {
            *p = keep;
        }
        joined.push(Joined {
            edge: key(Kind::Edge, edge),
            vertex: key(Kind::Vertex, gone),
            into: key(Kind::Vertex, keep),
            distance: d,
        });
        Ok(())
    }

    fn region(
        &mut self,
        b: &'m crate::Body,
        rid: &str,
        kind: Option<SolidOrSheet>,
        gaps: Gaps,
        (refused, left_out, joined): (&mut Vec<Refusal>, &mut Vec<LeftOut>, &mut Vec<Joined>),
        cx: &mut Cx<'_>,
    ) -> Result<Loaded, Cause> {
        let mut work = cx.budget();
        let made = cx.counted(|cx| {
            let notes = (refused, left_out, joined);
            let made = self.region_on(b, rid, kind, gaps, notes, cx, &mut work);
            // The check of a region that comes in ends at the unit that does not fit, not done.
            let done = match &made {
                Ok(_) => work.used().min(work.limit()),
                Err(_) => work.used(),
            };
            (made, done)
        });
        match made {
            Err(why) if cx.stop.is_set() || why.kind() == ErrorKind::Cancelled => {
                Err(Cause::Build(BuildError::Cancelled))
            }
            made => made,
        }
    }

    /// [`Self::region`] on `budget`, which pays for every step of it: the faces decided, every build
    /// and sewing, and the check. Where it runs out or the stop is set, the region ends so
    /// ([`halts`]), and no other way to build it is tried.
    #[allow(clippy::too_many_arguments)]
    fn region_on(
        &mut self,
        b: &'m crate::Body,
        rid: &str,
        kind: Option<SolidOrSheet>,
        gaps: Gaps,
        (refused, left_out, joined): (&mut Vec<Refusal>, &mut Vec<LeftOut>, &mut Vec<Joined>),
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Loaded, Cause> {
        let m = self.m;
        let ri = self.ids.get(Kind::Region, rid)?;
        let region = m.regions.get(ri).ok_or_else(|| gone(Kind::Region))?;
        if region.body != b.id {
            return Err(owner(Kind::Region, rid, &region.body));
        }
        if !first(&mut self.listed.regions, ri) {
            return Err(twice(Kind::Region, rid));
        }
        // The shells, and the faces each lists, checked for id and owner.
        let mut shells = Vec::with_capacity(region.shells.len());
        let mut listed = Vec::new();
        let mut unread = Vec::new();
        for (k, sid) in region.shells.iter().enumerate() {
            let si = self.ids.get(Kind::Shell, sid)?;
            let s = m.shells.get(si).ok_or_else(|| gone(Kind::Shell))?;
            if s.region != region.id {
                return Err(owner(Kind::Shell, sid, &s.region));
            }
            if !first(&mut self.listed.shells, si) {
                return Err(twice(Kind::Shell, sid));
            }
            shells.push(si);
            unread.extend(s.wire_edges.iter().map(|e| (Kind::Edge, e.clone())));
            unread.extend(s.free_vertices.iter().map(|v| (Kind::Vertex, v.clone())));
            for fid in &s.faces {
                let fi = self.ids.get(Kind::Face, fid).and_then(|fi| {
                    let f = m.faces.get(fi).ok_or_else(|| gone(Kind::Face))?;
                    if f.shell != s.id {
                        return Err(owner(Kind::Face, fid, &f.shell));
                    }
                    if !first(&mut self.listed.faces, fi) {
                        return Err(twice(Kind::Face, fid));
                    }
                    if f.tolerance.is_some_and(|t| !(t.is_finite() && t >= 0.0)) {
                        return Err(not_finite(Kind::Face, fid));
                    }
                    Ok(fi)
                });
                listed.push((fid, k, fi));
            }
        }
        // The region's stated accuracy: its largest face tolerance, else the model's.
        let stated = listed
            .iter()
            .filter_map(|(_, _, fi)| m.faces.get(*fi.as_ref().ok()?)?.tolerance)
            .reduce(f64::max)
            .or(m.tolerance)
            .map(|t| t * self.mm)
            .filter(|&t| t > 0.0);
        let uncertainty = stated.map_or(Uncertainty::Absent, Uncertainty::Stated);
        let allowance = allowance(*cx.doc, uncertainty);
        let accuracy = Accuracy::new(Length::from_mm(allowance)).ok_or_else(|| {
            Cause::Build(BuildError::Pending {
                entity: key(Kind::Region, ri),
                waits: Waits::OtherSurface,
            })
        })?;
        // Phase 1: every face decided.
        let mut surfaces = Surfaces {
            made: HashMap::new(),
            edges: Assembler::new(
                cx.doc,
                SolidOrSheet::Sheet,
                uncertainty,
                scx_step::ProvedTo::Document,
                Vec::new(),
                None,
            ),
            near: HashMap::new(),
        };
        let mut plans = Vec::with_capacity(listed.len());
        for (fid, k, fi) in listed {
            let mut rec = Recognize {
                accuracy,
                kind: cx.doc.resolution().zone().mm(),
                rims: Vec::new(),
                ends: carriers::Ends::EACH,
                hull: None,
                budget: &mut *budget,
                stop: cx.stop,
            };
            let stated = fi.as_ref().ok().and_then(|&fi| m.faces.get(fi)?.tolerance);
            // The face's own limit: what it states, else the model, and no more than the region's.
            let own = (stated.or(m.tolerance).map(|t| t * self.mm))
                .filter(|&t| t > 0.0)
                .map_or(Uncertainty::Absent, Uncertainty::Stated);
            let own = scx_step::assemble::allowance(*cx.doc, own).min(allowance);
            let notes = (&mut *left_out, &mut *joined);
            match fi
                .and_then(|fi| self.plan(fi, k, (allowance, own), &mut surfaces, &mut rec, notes))
            {
                Ok(p) => plans.push(p),
                Err(cause) if halts(&cause, cx.stop) => return Err(cause),
                Err(cause) => refused.push(Refusal {
                    face: fid.clone(),
                    cause,
                }),
            }
        }
        if plans.is_empty() {
            return Err(Cause::NoFaces);
        }
        let mut kind = if !refused.is_empty() {
            SolidOrSheet::Sheet
        } else if let Some(k) = kind {
            k
        } else if Self::pairs(&plans) {
            SolidOrSheet::Solid
        } else {
            SolidOrSheet::Sheet
        };
        let role = |k: usize| match kind {
            SolidOrSheet::Solid if k == 0 => ShellRole::Outer,
            SolidOrSheet::Solid => ShellRole::Void,
            SolidOrSheet::Sheet => ShellRole::Sheet,
        };
        let specs: Vec<ShellSpec> = shells
            .iter()
            .enumerate()
            .map(|(k, &si)| ShellSpec {
                entity: key(Kind::Shell, si),
                role: role(k),
                reversed: false,
            })
            .collect();
        // Phase 2: the accepted faces built.
        let built = self.build(&plans, specs.clone(), kind, uncertainty, None, budget, cx);
        let close = gaps == Gaps::Closing
            && match &built {
                Err(
                    BuildError::Unfinished { .. }
                    | BuildError::NotOrientable { .. }
                    | BuildError::Unfitted { .. }
                    | BuildError::Pending {
                        waits: Waits::PcurveFit,
                        ..
                    },
                ) => true,
                Ok((body, _)) => kind == SolidOrSheet::Sheet && !open_edges(body).is_empty(),
                Err(_) => false,
            };
        let made = if close {
            // A shell of its own for each face, as the STEP build's `close`.
            let own: Vec<ShellSpec> = plans
                .iter()
                .map(|p| {
                    specs.get(p.shell).copied().unwrap_or_else(|| ShellSpec {
                        entity: key(Kind::Region, ri),
                        role: ShellRole::Sheet,
                        reversed: false,
                    })
                })
                .collect();
            let alone: Vec<usize> = (0..plans.len()).collect();
            let sewn = self
                .build_with(
                    &plans,
                    &alone,
                    own,
                    SolidOrSheet::Sheet,
                    uncertainty,
                    (Some(allowance), None),
                    budget,
                    cx,
                )
                .and_then(|(exploded, parts)| {
                    sew_on(&exploded, parts, kind, allowance, cx, budget)
                });
            // Owed::ScxRetry (PF1227, G10): scx's own retry, run only under the caller's
            // Gaps::Closing: the region's faces did not close as one shell (or a sheet kept
            // open edges), so each face is built alone and the faces sewn.
            cx.scratch.owe(Owed::ScxRetry, None);
            sewn.map(|(sewn, parts, report)| (sewn, parts, Some(report)))
        } else {
            built.map(|(body, parts)| (body, parts, None))
        };
        // Two edges in one place where the body touches itself are one edge of four fins, as in a
        // STEP import, whichever way each of them runs.
        let made = made.and_then(|(body, mut parts, stitch)| {
            let body = joined_touching(body, &mut parts, cx, budget)?;
            Ok((body, parts, stitch))
        });
        // A region the finishing step refuses comes in, under Gaps::Closing, as an open
        // surface of the faces that build, those it cannot left out and named (the pin's
        // `without_named_faces`, row PF5012).
        // One with an edge kept far off its faces comes in only if its check is clean, as in a STEP
        // import (#3236): that check, kept for the body it was of.
        let mut checked = None;
        let made = match made {
            Ok((body, parts, stitch)) if !parts.kept_wide.is_empty() => {
                let findings = checked_on(&body, cx, budget)?;
                if let Some(why) = parts.wide_refusal(&body, &findings, budget) {
                    Err(why)
                } else {
                    checked = Some(findings);
                    Ok((body, parts, stitch))
                }
            }
            made => made,
        };
        let (body, mut parts, stitch) = match made {
            Ok(made) => made,
            Err(why) if gaps == Gaps::Closing && !stops_here(&why, cx.stop) => {
                let made = self.as_surfaces(
                    &plans,
                    &specs,
                    ri,
                    (uncertainty, allowance),
                    why,
                    refused,
                    budget,
                    cx,
                )?;
                kind = SolidOrSheet::Sheet;
                made
            }
            Err(why) => return Err(Cause::Build(why)),
        };
        let findings = match checked {
            Some(findings) => findings,
            None => checked_on(&body, cx, budget)?,
        };
        parts.raised.sort_by_key(|r| r.entity);
        Ok(Loaded {
            kind,
            body,
            recognized: parts.recognized,
            raised: parts.raised,
            notes: parts.notes,
            findings,
            faces: parts.faces,
            edges: parts.edges,
            vertices: parts.vertices,
            unread,
            stitch,
        })
    }

    /// The region's faces as an open surface, after the finishing step refused them all
    /// together with `why`: the pin's `without_named_faces` (`solidcore_cadir`), as
    /// [`scx_step::build_as_surfaces`] reads a refused STEP solid (row PF5012). Each face is
    /// built alone, held to the region's size, and one that is refused so is left out; so is
    /// the face `why` names. The rest are built a sheet each and sewn; where that is refused
    /// naming a face still in, it is left out too and the rest built again, at most
    /// [`MAX_LEFT_OUT_ROUNDS`] builds in all, each after the first the pin's retry
    /// ([`Owed::PinRetry`]). Each face left out is added to `refused` with its cause.
    ///
    /// `why` stands where no face is left out, every face is, or the rounds run out. A build that
    /// halts ([`halts`]) ends it so: it says nothing of the face.
    #[allow(clippy::too_many_arguments)]
    fn as_surfaces(
        &mut self,
        plans: &[Plan],
        specs: &[ShellSpec],
        ri: usize,
        (uncertainty, allowance): (Uncertainty, f64),
        why: BuildError,
        refused: &mut Vec<Refusal>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, Assembled, Option<StitchReport>), Cause> {
        let sheet = |p: &Plan| {
            specs.get(p.shell).copied().map_or_else(
                || ShellSpec {
                    entity: key(Kind::Region, ri),
                    role: ShellRole::Sheet,
                    reversed: false,
                },
                |s| ShellSpec {
                    role: ShellRole::Sheet,
                    ..s
                },
            )
        };
        // The box of the region's vertices: the size a face alone is held to.
        let mut outer: Option<Extent3d> = None;
        for p in plans {
            for &(e, _) in p.bounds.iter().flat_map(|(ring, _)| ring) {
                if let Ok(EdgeIs::Curve { start, end, .. } | EdgeIs::Collapsed { start, end }) =
                    self.decided(e)
                {
                    for v in [start, end] {
                        let r = self.root(v);
                        let Ok(q) = self.vertex(r) else {
                            continue;
                        };
                        if let Some(b) = Extent3d::from_point(Point3::new(q[0], q[1], q[2])) {
                            outer = Some(outer.map_or(b, |o| o.union(b)));
                        }
                    }
                }
            }
        }
        let mut out: Vec<(usize, BuildError)> = Vec::new();
        for (i, p) in plans.iter().enumerate() {
            if cx.stop.is_set() {
                return Err(Cause::Build(why));
            }
            let alone = self.build_with(
                core::slice::from_ref(p),
                &[0],
                vec![sheet(p)],
                SolidOrSheet::Sheet,
                uncertainty,
                (Some(allowance), outer),
                budget,
                cx,
            );
            match alone {
                Ok(_) => {}
                Err(e) if stops_here(&e, cx.stop) => return Err(Cause::Build(e)),
                Err(e) => out.push((i, e)),
            }
        }
        // The face the refusal names is left out too, built alone or not.
        if let Some(i) = named_plan(plans, &why)
            && !out.iter().any(|(k, _)| *k == i)
        {
            out.push((i, why.clone()));
        }
        let mut made = None;
        for round in 0..MAX_LEFT_OUT_ROUNDS {
            if out.is_empty() || out.len() >= plans.len() || cx.stop.is_set() {
                break;
            }
            if round > 0 {
                // The pin's retry: the faces built again without the one the last refusal
                // named.
                cx.scratch.owe(Owed::PinRetry, None);
            }
            let kept: Vec<Plan> = plans
                .iter()
                .enumerate()
                .filter(|(i, _)| !out.iter().any(|(k, _)| k == i))
                .map(|(_, p)| p.clone())
                .collect();
            let own: Vec<ShellSpec> = kept.iter().map(sheet).collect();
            let at: Vec<usize> = (0..kept.len()).collect();
            let built = self
                .build_with(
                    &kept,
                    &at,
                    own,
                    SolidOrSheet::Sheet,
                    uncertainty,
                    (Some(allowance), outer),
                    budget,
                    cx,
                )
                .and_then(|(exploded, parts)| {
                    sew_on(&exploded, parts, SolidOrSheet::Sheet, allowance, cx, budget)
                });
            match built {
                Ok(m) => {
                    made = Some(m);
                    break;
                }
                Err(e) if stops_here(&e, cx.stop) => return Err(Cause::Build(e)),
                Err(e) => {
                    match named_plan(plans, &e).filter(|i| !out.iter().any(|(k, _)| k == i)) {
                        Some(i) => out.push((i, e)),
                        None => break,
                    }
                }
            }
        }
        let Some((body, parts, report)) = made else {
            return Err(Cause::Build(why));
        };
        out.sort_by_key(|(i, _)| *i);
        for (i, e) in out {
            let face = plans
                .get(i)
                .and_then(|p| self.m.faces.get(p.face))
                .map_or_else(String::new, |f| f.id.clone());
            refused.push(Refusal {
                face,
                cause: Cause::Build(e),
            });
        }
        Ok((body, parts, Some(report)))
    }

    /// Whether every edge of the accepted faces is used exactly twice (a general body is a
    /// solid where it is).
    fn pairs(plans: &[Plan]) -> bool {
        let mut uses: HashMap<usize, u32> = HashMap::new();
        for p in plans {
            for (ring, _) in &p.bounds {
                for &(e, _) in ring {
                    *uses.entry(e).or_insert(0) += 1;
                }
            }
        }
        !uses.is_empty() && uses.values().all(|&n| n == 2)
    }

    fn build(
        &mut self,
        plans: &[Plan],
        shells: Vec<ShellSpec>,
        kind: SolidOrSheet,
        uncertainty: Uncertainty,
        join: Option<f64>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, Assembled), BuildError> {
        let at: Vec<usize> = plans.iter().map(|p| p.shell).collect();
        self.build_with(
            plans,
            &at,
            shells,
            kind,
            uncertainty,
            (join, None),
            budget,
            cx,
        )
    }

    /// The plans given to the finishing step, plan `i` in shell `at[i]`, joined within `join`
    /// and held to the size of `outer` where given.
    fn build_with(
        &mut self,
        plans: &[Plan],
        at: &[usize],
        shells: Vec<ShellSpec>,
        kind: SolidOrSheet,
        uncertainty: Uncertainty,
        (join, outer): (Option<f64>, Option<Extent3d>),
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, Assembled), BuildError> {
        let mut asm = Assembler::new(
            cx.doc,
            kind,
            uncertainty,
            scx_step::ProvedTo::Document,
            shells,
            join,
        );
        // A face built alone is held to the region's size, not its own (row PF2870).
        if let Some(outer) = outer {
            asm = asm.within_body(outer);
        }
        let stop = cx.stop;
        for (p, &shell) in plans.iter().zip(at) {
            let face = key(Kind::Face, p.face);
            if let Some(deviation) = p.deviation {
                asm.note(Note::Recognized {
                    face,
                    deviation: deviation.mm(),
                });
                asm.recognized(Recognition::new(
                    face,
                    key(Kind::Surface, p.surface),
                    p.made.clone(),
                    deviation,
                ));
            }
            let mut bounds = Vec::with_capacity(p.bounds.len());
            // The given pcurves, in bound and use order as the plan recorded them.
            let mut given = p.pcurves.iter().peekable();
            for (b, (ring, outer)) in p.bounds.iter().enumerate() {
                let mut uses = Vec::with_capacity(ring.len());
                let mut pcurves = Vec::new();
                for (i, &(e, sense)) in ring.iter().enumerate() {
                    let (eid, way) = self.commit_edge(&mut asm, e, budget, stop)?;
                    let forward = (sense == Sense::Forward) == (way == Way::Forward);
                    let along = if forward { Way::Forward } else { Way::Reversed };
                    asm.copy_use(key(Kind::Edge, e), along);
                    uses.push((eid, along));
                    // A given pcurve is over the model edge's curve: taken only where the edge
                    // made runs that curve its own way (not turned, not a copy of another).
                    if let Some((_, _, pc)) = given.next_if(|g| g.0 == b && g.1 == i) {
                        let runs = way == Way::Forward
                            && matches!(self.decided(e), Ok(EdgeIs::Curve { made, .. })
                                if asm.edge_curve(eid).as_ref() == Some(&made));
                        pcurves.resize(i, None);
                        pcurves.push(runs.then(|| pc.clone()));
                    }
                }
                bounds.push(BoundSpec {
                    uses,
                    outer: *outer,
                    pcurves,
                });
            }
            let mut points = Vec::with_capacity(p.points.len());
            for &v in &p.points {
                points.push(self.commit_vertex(&mut asm, v)?.id());
            }
            asm.add_face(FaceSpec {
                entity: face,
                shell,
                surface: p.made.clone(),
                natural: p.natural,
                bounds,
                points,
            });
        }
        asm.finish_on(cx, budget)
    }

    fn commit_vertex(&mut self, asm: &mut Assembler<'_>, v: usize) -> Result<Corner, BuildError> {
        let r = self.root(v);
        let k = key(Kind::Vertex, r);
        if let Some(c) = asm.vertex_of(k) {
            return Ok(c);
        }
        // Decided in phase 1: the point is finite.
        let p = self.vertex(r).unwrap_or([0.0; 3]);
        asm.add_vertex(k, point3(p))
    }

    fn commit_edge(
        &mut self,
        asm: &mut Assembler<'_>,
        e: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(EdgeId, Way), BuildError> {
        let k = key(Kind::Edge, e);
        if let Some(found) = asm.edge_of(k) {
            return Ok(found);
        }
        // Decided in phase 1: an edge on a curve (collapsed ones are not in a plan's bounds).
        let Ok(EdgeIs::Curve {
            curve,
            made,
            start,
            end,
            ..
        }) = self.decided(e)
        else {
            return Err(BuildError::Degenerate { edge: k });
        };
        let (start, end) = (
            self.commit_vertex(asm, start)?,
            self.commit_vertex(asm, end)?,
        );
        let added = asm.add_edge(
            EdgeSpec {
                entity: k,
                curve_entity: key(Kind::Curve, curve),
                curve: made,
                start,
                end,
                same_sense: true,
            },
            budget,
            stop,
        )?;
        if let Some(t) = self.m.edges.get(e).and_then(|e| e.tolerance) {
            asm.edge_tolerance(k, Length::from_mm(t * self.mm));
        }
        Ok(added)
    }
}

/// Most builds of a refused region's kept faces together: the pin's `MAX_LEFT_OUT_ROUNDS`.
const MAX_LEFT_OUT_ROUNDS: usize = 8;

/// Whether `why` ends the region as it stands: the stop is set, or `why` is that or the budget run
/// out. It says nothing of what was read, so nothing else is tried on it.
fn stops_here(why: &BuildError, stop: &Stop) -> bool {
    stop.is_set() || matches!(why.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted)
}

/// [`stops_here`] of a region's or a face's cause.
fn halts(why: &Cause, stop: &Stop) -> bool {
    match why {
        Cause::Build(e) => stops_here(e, stop),
        _ => stop.is_set(),
    }
}

/// The import check of `body` on what is left of `budget`.
fn checked_on(body: &Brep, cx: &mut Cx<'_>, budget: &mut Budget) -> Result<Findings, Cause> {
    cx.metered(budget, |cx| scx_check::check(body, cx, Scope::Import))
        .map_err(|e| Cause::Build(BuildError::Check(e)))
}

/// The plan a refusal names: the face of a [`BuildError::Pcurve`] or [`BuildError::PastPatch`],
/// or the face, or the first face on the surface, a [`BuildError::Pending`] or
/// [`BuildError::Geometry`] names (`scx_step`'s `named_face`).
fn named_plan(plans: &[Plan], why: &BuildError) -> Option<usize> {
    let e = match *why {
        BuildError::Pending { entity, .. } | BuildError::Geometry { entity, .. } => entity,
        BuildError::Pcurve { face, .. }
        | BuildError::Unfitted { face, .. }
        | BuildError::PastPatch { face, .. } => face,
        _ => return None,
    };
    plans
        .iter()
        .position(|p| key(Kind::Face, p.face) == e || key(Kind::Surface, p.surface) == e)
}

/// A model pcurve as the kernel's 2-D curve, at the same parameter; `None` where it is not
/// one (a number not finite, a zero direction or axis, a radius not positive, knots or weights
/// that do not make a NURBS curve).
fn pcurve2(p: &Pcurve) -> Option<MadeCurve2> {
    use scx_curve::{Circle2, Ellipse2, Line2};
    use scx_num::frame::Frame2;
    use scx_num::vector2d::{Point2, Vec2};
    let pt = |a: [f64; 2]| Point2::new(a[0], a[1]);
    let way = |s: Sense| match s {
        Sense::Forward => Way::Forward,
        Sense::Reversed => Way::Reversed,
    };
    Some(match p {
        Pcurve::Line { origin, direction } => {
            MadeCurve2::Line(Line2::new(pt(*origin), Vec2::new(direction[0], direction[1])).ok()?)
        }
        Pcurve::Circle {
            centre,
            x,
            radius,
            sense,
        } => MadeCurve2::Circle(
            Circle2::new(
                Frame2::new(pt(*centre), Vec2::new(x[0], x[1]))?,
                Length::from_mm(*radius),
                way(*sense),
            )
            .ok()?,
        ),
        Pcurve::Ellipse {
            centre,
            x,
            major,
            minor,
            sense,
        } => MadeCurve2::Ellipse(
            Ellipse2::new(
                Frame2::new(pt(*centre), Vec2::new(x[0], x[1]))?,
                Length::from_mm(*major),
                Length::from_mm(*minor),
                way(*sense),
            )
            .ok()?,
        ),
        Pcurve::Nurbs(n) => {
            let kv = scx_nurbs::KnotVector::new(usize::try_from(n.degree).ok()?, n.knots.clone())
                .ok()?;
            let c = scx_nurbs::NurbsCurve::new(kv, n.points.clone(), n.weights.clone()).ok()?;
            MadeCurve2::Nurbs(Arc::new(c))
        }
        // Points and weights as they stand: the kernel's own form, nothing divided.
        Pcurve::NurbsWeighted(n) => {
            let w = n.weights.clone()?;
            if w.len() != n.points.len() || !divides(&w) {
                return None;
            }
            let kv = scx_nurbs::KnotVector::new(usize::try_from(n.degree).ok()?, n.knots.clone())
                .ok()?;
            let c = scx_nurbs::NurbsCurve::from_homogeneous(kv, n.points.clone(), w).ok()?;
            MadeCurve2::Nurbs(Arc::new(c))
        }
    })
}
