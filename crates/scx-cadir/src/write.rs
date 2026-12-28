// Written for solidcorex. Apache-2.0.
//! The writer (86 CD3): a body into the neutral [`Model`], the inverse of [`read`](crate::read).
//!
//! - **Exact where the model has the definition.** An analytic surface or curve is its carrier
//!   by kind, through the STEP writer's own conversion (`scx_step::carriers`), so a face's
//!   normal, a reversed conic and a cone's direction are written as STEP writes them and read
//!   back as the reader reads them. A NURBS surface or curve is its knots, points and weights.
//!   An edge is its curve with the interval it runs over ([`EdgeCarrier::Bounded`]).
//! - **A procedural surface** is written by its definition where the model has one: a
//!   revolution or an extrusion whose generator is a line, a circle, an ellipse in its own axes
//!   or a NURBS curve ([`SurfaceCarrier::Revolution`], [`SurfaceCarrier::Extrusion`]). Every
//!   other procedural surface (a sweep, a blend, an offset, an in-volume or a drafted surface,
//!   or a conic generator whose semi-diameters are not square) is its NURBS net, with the
//!   certified distance from the definition recorded in [`Approximation`] and added to the
//!   tolerance of the faces on it where it is more than the model's.
//! - **Topology.** A solid region is a [`BodyKind::Solid`] body, its outer shell first and its
//!   voids after; the sheets are one [`BodyKind::Sheet`] body. Faces are written with their
//!   normals out of the material and their loops counter-clockwise about it, as STEP's writer
//!   writes them. A collapsed edge (a pole) is left out of its loop, and a loop of nothing
//!   else is a vertex loop. The edge, vertex and face accuracies the body records are the
//!   model's per-entity tolerances (STEP has none); the model's own tolerance is the body's
//!   resolution.
//! - **Pcurves** (PF1649). A use's pcurve is written on its coedge where it is exact on the
//!   face's surface and the model can state it in the written carrier's own chart: on a plane
//!   and a NURBS surface as it is (a line, a circle, an ellipse or a NURBS curve); on a cylinder,
//!   a cone, a sphere and a torus as the line it is in STEP's radians chart (a line in angle and
//!   height, or a line along a length). Everything else is left out, never fitted: a fitted
//!   pcurve, a procedural face's, and a pcurve no line in that chart.
//!
//! - **Provenance** (research 105 §5.3, PF3480). A body carrying sampled, deferred or decided
//!   records is written as a certified one is, and so is a net with no proved bound: a
//!   [`NetProof::Deferred`] net with its estimate ([`Approximation::basis`] says so), one with
//!   no finite bound at all with an infinite [`Approximation::bound`]. The write says so:
//!   [`Written::into_parts`] hands back the model with its [`Provenance`] (counted as scx-step's
//!   writer counts), and the model's description ends with `not certified: ..` lines that
//!   [`Provenance::read`] gives back. A certified body's model has no such line.
//!
//! The model is in millimetres. Ids are `b`, `r`, `sh`, `f`, `l`, `ce`, `e`, `v`, `c` and `s`
//! (body, region, shell, face, loop, coedge, edge, vertex, curve, surface) and a count, in the
//! order written.

mod carrier;
mod error;
mod pcurve;

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Scratch};
use scx_brep::{
    Brep, Edge as BrepEdge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, RegionId,
    Shell as BrepShell, UseGeom, VertexId,
};
use scx_mass::{Sign, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::frame::Sense as Way;
use scx_surface::{Definition, NetProof, Procedural, Surface};

pub use error::WriteError;
pub use scx_step::write::{Provenance, Unreadable};

use crate::geometry::{Curve, Surface as ModelSurface, SurfaceCarrier};
use crate::keys::KeyMap;
use crate::model::{
    Body, BodyKind, Boundary, Coedge, Edge, EdgeCarrier, Face as ModelFace, FaceLoops, LengthUnit,
    Loop, Model, Region, Sense, Shell, Vertex,
};

/// The kind of procedural surface that was written as its net.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Source {
    /// A revolution whose generator the model cannot state exactly.
    Revolution,
    /// An extrusion whose generator the model cannot state exactly.
    Extrusion,
    /// A sweep (a screw or a path).
    Sweep,
    /// A surface carried through a volume map.
    InVolume,
    /// A blend's face.
    Blend,
    /// An offset.
    Offset,
    /// A drafted extrusion's wall.
    DraftWall,
}

/// A surface written as a NURBS net that stands for a procedural definition: how far the net is
/// from it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Approximation {
    /// The first face written on the surface.
    pub face: FaceId,
    /// What the surface is a net of.
    pub of: Source,
    /// Every point of the net over its knots' box is within this many millimetres of the
    /// definition at the same parameters, rounding included; where [`Self::basis`] is `Some`,
    /// the construction's estimate of that distance instead, not a bound. Infinite for a net
    /// that states no finite bound ([`Provenance::unbounded`]).
    pub bound: f64,
    /// Whether the bound came within the net's own aim ([`NetProof::Certified`]), or is the
    /// certificate reached where the fit's search stopped ([`NetProof::Unproven`]) or an
    /// estimate ([`NetProof::Deferred`]).
    pub within_aim: bool,
    /// `None` where `bound` is the net's certificate; the net's own [`Basis`] (Deferred or
    /// Sampled) where it is an estimate.
    pub basis: Option<Basis>,
}

/// A body written. The model comes out only with what in it is not certified
/// ([`Written::into_parts`], research 105 §5.3).
#[derive(Clone, Debug)]
#[non_exhaustive]
#[must_use = "a written body says whether it is certified: take its provenance with into_parts"]
pub struct Written {
    /// The model, in millimetres.
    model: Model,
    /// What in the model is not certified; empty for a certified body.
    provenance: Provenance,
    /// Each procedural surface written as a net, in the order its first face is written.
    pub approximations: Vec<Approximation>,
    /// Each face written and its id.
    pub faces: Vec<(FaceId, String)>,
    /// Each edge written and its id.
    pub edges: Vec<(EdgeId, String)>,
    /// Each vertex written and its id.
    pub vertices: Vec<(VertexId, String)>,
}

impl Written {
    /// The model and what in it is not certified: the only way to the model.
    pub fn into_parts(self) -> (Model, Provenance) {
        (self.model, self.provenance)
    }

    /// What in the model is not certified.
    #[must_use]
    pub const fn provenance(&self) -> &Provenance {
        &self.provenance
    }

    /// The largest bound of any [`Approximation`]: 0 where every surface is exact.
    #[must_use]
    pub fn largest_bound(&self) -> f64 {
        self.approximations
            .iter()
            .map(|a| a.bound)
            .fold(0.0, f64::max)
    }

    /// Each written face, edge and vertex and the key of the model entity it is written as
    /// ([`crate::key::key`]), both ways. Built on each call from [`Self::faces`],
    /// [`Self::edges`] and [`Self::vertices`] (the `i`th of each is the model's `i`th of its
    /// kind), so build it once and keep it.
    #[must_use]
    pub fn key_map(&self) -> KeyMap {
        KeyMap::written(&self.faces, &self.edges, &self.vertices)
    }
}

/// Writes `b` as a [`Model`].
///
/// `cx` serves only the certified volume sign that tells a solid's outer shell from its voids
/// (a region with more than one shell).
///
/// # Errors
///
/// [`WriteError`]: a curve or surface the model has no carrier for, a solid region with no
/// single outer shell, or a body not finished. A body that is not certified is written, and
/// [`Written::provenance`] says so.
pub fn write(b: &Brep, cx: &mut Cx<'_>) -> Result<Written, WriteError> {
    let mut budget = cx.budget();
    let mut w = Writer::new(b);
    w.body(&mut budget, cx.stop)?;
    let mut out = w.out;
    // What the body's edges and vertices owe, written or not (a collapsed pole edge is not
    // written, but its records are the body's: export-review-1 FIX 1).
    out.provenance.mark_body(b);
    out.model.description.extend(out.provenance.lines());
    Ok(out)
}

/// The face and shell state of one write.
struct Writer<'a> {
    b: &'a Brep,
    out: Written,
    vertices: BTreeMap<VertexId, String>,
    edges: BTreeMap<EdgeId, String>,
}

/// What a shell is written as.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// A solid region's shell: its faces with normals out, and its wires and vertices.
    Solid,
    /// A shell of the sheet body; `loose` where it brings its wires and vertices (its region
    /// is not a solid).
    Sheet { loose: bool },
}

fn id(prefix: &str, n: usize) -> String {
    format!("{prefix}{n}")
}

fn sense(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

/// A face with the same shell on both sides: a sheet.
fn sheet(f: Face<'_>) -> bool {
    f.record().sides[0] == f.record().sides[1]
}

impl<'a> Writer<'a> {
    fn new(b: &'a Brep) -> Self {
        let model = Model {
            units: LengthUnit::Millimetre,
            tolerance: Some(b.resolution().zone().mm()),
            description: Vec::new(),
            bodies: Vec::new(),
            regions: Vec::new(),
            shells: Vec::new(),
            faces: Vec::new(),
            loops: Vec::new(),
            coedges: Vec::new(),
            edges: Vec::new(),
            vertices: Vec::new(),
            curves: Vec::new(),
            surfaces: Vec::new(),
            sources: Vec::new(),
        };
        Self {
            b,
            out: Written {
                model,
                provenance: Provenance::default(),
                approximations: Vec::new(),
                faces: Vec::new(),
                edges: Vec::new(),
                vertices: Vec::new(),
            },
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
        }
    }

    fn model(&mut self) -> &mut Model {
        &mut self.out.model
    }

    fn body(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), WriteError> {
        let b = self.b;
        // perf: one look at both sides of every face of a written body, so that none is left
        // out: each is a sheet's or bounds a solid that is not all round the body.
        if let Some(face) = b.faces().find(|f| {
            !sheet(*f)
                && !FaceSide::BOTH.iter().any(|&side| {
                    let region = f.shell(side).region();
                    region.is_solid() && !region.is_outside()
                })
        }) {
            return Err(WriteError::FaceLeftOut {
                at: Entity::Face(face.id()),
            });
        }
        // The shells with sheet faces or, in a region that is not a solid, wires or lone
        // vertices, each with whether it brings its wires and vertices.
        let mut sheet_shells: Vec<(BrepShell<'_>, bool)> = Vec::new();
        for region in b.regions() {
            let solid = region.is_solid() && !region.is_outside();
            for shell in region.shells() {
                let loose = !solid && (shell.wires().len() > 0 || shell.lone_vertices().len() > 0);
                if loose || shell.faces().any(|(f, _)| sheet(f)) {
                    sheet_shells.push((shell, loose));
                }
            }
            if !solid {
                continue;
            }
            let shells: Vec<BrepShell<'_>> = region.shells().collect();
            let (outer, voids) = split(b, region.id(), &shells, budget, stop)?;
            let body = id("b", self.model().bodies.len());
            let rid = id("r", self.model().regions.len());
            let mut shell_ids = Vec::with_capacity(1 + voids.len());
            for s in std::iter::once(outer).chain(voids) {
                shell_ids.push(self.shell(s, &rid, Kind::Solid)?);
            }
            self.model().regions.push(Region {
                id: rid.clone(),
                body: body.clone(),
                shells: shell_ids,
            });
            self.model().bodies.push(Body {
                id: body,
                name: None,
                kind: BodyKind::Solid,
                regions: vec![rid],
                placement: None,
            });
        }
        if !sheet_shells.is_empty() {
            let body = id("b", self.model().bodies.len());
            let rid = id("r", self.model().regions.len());
            let mut shell_ids = Vec::with_capacity(sheet_shells.len());
            let mut faces = false;
            for (s, loose) in sheet_shells {
                faces |= s.faces().any(|(f, _)| sheet(f));
                shell_ids.push(self.shell(s, &rid, Kind::Sheet { loose })?);
            }
            self.model().regions.push(Region {
                id: rid.clone(),
                body: body.clone(),
                shells: shell_ids,
            });
            self.model().bodies.push(Body {
                id: body,
                name: None,
                kind: if faces {
                    BodyKind::Sheet
                } else {
                    BodyKind::Wire
                },
                regions: vec![rid],
                placement: None,
            });
        }
        Ok(())
    }

    /// One shell of a solid region (its faces with their normals out of the material), or of
    /// the sheets (each sheet face once, its natural normal).
    fn shell(
        &mut self,
        shell: BrepShell<'_>,
        region: &str,
        kind: Kind,
    ) -> Result<String, WriteError> {
        let sheets = matches!(kind, Kind::Sheet { .. });
        let sid = id("sh", self.model().shells.len());
        let mut faces = Vec::new();
        let mut last = None;
        for (face, side) in shell.faces().filter(|(f, _)| sheet(*f) == sheets) {
            if sheets {
                // A sheet face comes twice, once per side, in face id order.
                if last.replace(face.id()) == Some(face.id()) {
                    continue;
                }
                faces.push(self.face(face, true, &sid)?);
            } else {
                // The natural normal points into the front side's region: out of the material
                // when the material is behind.
                faces.push(self.face(face, side == FaceSide::Back, &sid)?);
            }
        }
        let (mut wire_edges, mut free_vertices) = (Vec::new(), Vec::new());
        if kind != (Kind::Sheet { loose: false }) {
            for e in shell.wires() {
                wire_edges.extend(self.edge(e)?);
            }
            for v in shell.lone_vertices() {
                free_vertices.push(self.vertex(v.id())?);
            }
        }
        self.model().shells.push(Shell {
            id: sid.clone(),
            region: region.to_owned(),
            faces,
            wire_edges,
            free_vertices,
        });
        Ok(sid)
    }

    /// A curve carrier added to the model, its id.
    fn curve(&mut self, carrier: crate::geometry::CurveCarrier) -> String {
        let cid = id("c", self.model().curves.len());
        self.model().curves.push(Curve {
            id: cid.clone(),
            carrier,
        });
        cid
    }

    fn vertex(&mut self, v: VertexId) -> Result<String, WriteError> {
        if let Some(i) = self.vertices.get(&v) {
            return Ok(i.clone());
        }
        let Some(vx) = self.b.vertex(v) else {
            return Err(WriteError::Dangling {
                at: Entity::Vertex(v),
            });
        };
        let i = id("v", self.model().vertices.len());
        let p = vx.point();
        let tolerance = vx.accuracy().map(|a| a.acc.length().mm());
        self.model().vertices.push(Vertex {
            id: i.clone(),
            point: [p.x, p.y, p.z],
            tolerance,
        });
        self.vertices.insert(v, i.clone());
        self.out.vertices.push((v, i.clone()));
        Ok(i)
    }

    /// The edge's id, written on first use; `None` for a collapsed edge, which has no form.
    fn edge(&mut self, edge: BrepEdge<'_>) -> Result<Option<String>, WriteError> {
        if let Some(i) = self.edges.get(&edge.id()) {
            return Ok(Some(i.clone()));
        }
        let EdgeShape::Curve { curve, interval } = edge.geometry().shape.clone() else {
            return Ok(None);
        };
        let [a, z] = edge.ends();
        let (start, end) = (self.vertex(a)?, self.vertex(z)?);
        let carrier = carrier::curve(&curve).ok_or_else(|| WriteError::Curve {
            at: Entity::Edge(edge.id()),
        })?;
        let cid = self.curve(carrier);
        let i = id("e", self.model().edges.len());
        let tolerance = edge.accuracy().map(|a| a.acc.length().mm());
        self.model().edges.push(Edge {
            id: i.clone(),
            carrier: EdgeCarrier::Bounded {
                curve: cid,
                interval: [interval.min(), interval.max()],
            },
            start,
            end,
            tolerance,
        });
        self.edges.insert(edge.id(), i.clone());
        self.out.edges.push((edge.id(), i.clone()));
        Ok(Some(i))
    }

    /// The surface of `face` as a model surface, its id, whether the face's natural normal is
    /// the carrier's own, and the distance the carrier may stand from the surface (0 where it
    /// is the surface).
    fn surface(&mut self, face: Face<'_>) -> Result<(String, bool, f64), WriteError> {
        let at = Entity::Face(face.id());
        let (carrier, agrees, bound) = match face.surface() {
            Surface::Procedural(p) => self.procedural(p, face.id())?,
            s => {
                let (c, agrees) = carrier::surface(s).ok_or(WriteError::Surface { at })?;
                (c, agrees, 0.0)
            }
        };
        let sid = id("s", self.model().surfaces.len());
        self.model().surfaces.push(ModelSurface {
            id: sid.clone(),
            carrier,
        });
        Ok((sid, agrees, bound))
    }

    /// A procedural surface by its definition where the model has it, else its net. The
    /// procedural kinds' normal is the definition's `S_u x S_v`, which is STEP's for a
    /// revolution and an extrusion and a NURBS surface's for the net: the carrier's own.
    fn procedural(
        &mut self,
        p: &Procedural,
        face: FaceId,
    ) -> Result<(SurfaceCarrier, bool, f64), WriteError> {
        let (exact, of) = match p.definition() {
            Definition::Revolution(r) => (
                carrier::generator(&r.generator()).map(|g| {
                    let cid = self.curve(g);
                    SurfaceCarrier::Revolution {
                        profile: cid,
                        origin: r.origin().to_array(),
                        axis: r.axis().as_vec().to_array(),
                    }
                }),
                Source::Revolution,
            ),
            Definition::Extrusion(e) => (
                carrier::generator(&e.generator()).map(|g| {
                    let cid = self.curve(g);
                    SurfaceCarrier::Extrusion {
                        profile: cid,
                        vector: e.along().to_array(),
                    }
                }),
                Source::Extrusion,
            ),
            Definition::InVolume(_) => (None, Source::InVolume),
            Definition::Blend(_) => (None, Source::Blend),
            Definition::Offset(_) => (None, Source::Offset),
            Definition::DraftWall(_) => (None, Source::DraftWall),
            // A sweep, and any kind added later: its net.
            _ => (None, Source::Sweep),
        };
        if let Some(c) = exact {
            return Ok((c, true, 0.0));
        }
        let proof = p.proof();
        let (bound, within_aim, basis) = match proof {
            NetProof::Certified { bound } => (bound, true, None),
            NetProof::Unproven { bound, .. } => (bound, false, None),
            // a net built under `Proofs::Defer` states an estimate, not a bound: written with
            // it and its basis, and counted (research 105 §5.3, the owner 12-12)
            NetProof::Deferred { estimate, basis } => (estimate, false, Some(basis)),
        };
        let c = carrier::net(p).ok_or(WriteError::Surface {
            at: Entity::Face(face),
        })?;
        // a net with no finite bound is written too, counted unbounded
        self.out.provenance.net(proof);
        self.out.approximations.push(Approximation {
            face,
            of,
            bound,
            within_aim,
            basis,
        });
        Ok((c, true, bound))
    }

    /// The face with its normal the natural one (`natural_out`) or its opposite.
    fn face(
        &mut self,
        face: Face<'_>,
        natural_out: bool,
        shell: &str,
    ) -> Result<String, WriteError> {
        let (surface, agrees, bound) = self.surface(face)?;
        let fid = id("f", self.model().faces.len());
        // The chart the uses' exact pcurves are written in (PF1649): none for a procedural
        // surface, written by its definition or as its net.
        let chart = self
            .out
            .model
            .surfaces
            .last()
            .and_then(|w| pcurve::Chart::of(face.surface(), &w.carrier));
        // Loop 0 is the outer loop when the region of the face is bounded (not holes in the
        // whole domain).
        let outer_first = face.record().is_bounded_region() != Some(false);
        let mut loop_ids = Vec::with_capacity(face.loops().len());
        let mut outer_written = false;
        for lp in face.loops() {
            let mut uses: Vec<_> = lp.uses().collect();
            if !natural_out {
                uses.reverse();
            }
            let lid = id("l", self.model().loops.len());
            let mut ring = Vec::with_capacity(uses.len());
            let mut lone = None;
            for u in uses {
                let edge = u.edge();
                if matches!(u.geom(), UseGeom::Point(_)) {
                    lone = lone.or_else(|| Some(edge.ends()[0]));
                    continue;
                }
                let Some(e) = self.edge(edge)? else {
                    lone = lone.or_else(|| Some(edge.ends()[0]));
                    continue;
                };
                let along = (u.sense() == Way::Forward) == natural_out;
                // An exact pcurve the chart states; never fitted (PF1649).
                let pcurve = match (u.geom(), &chart) {
                    (UseGeom::Pcurve { curve, .. }, Some(ch)) if u.bound().is_none() => {
                        ch.pcurve(curve)
                    }
                    _ => None,
                };
                let cid = id("ce", self.model().coedges.len());
                self.model().coedges.push(Coedge {
                    id: cid.clone(),
                    owner_loop: lid.clone(),
                    edge: e,
                    sense: sense(along),
                    pcurve,
                });
                ring.push(cid);
            }
            let boundary = match (ring.is_empty(), lone) {
                (false, _) => Boundary::Ring(ring),
                (true, Some(v)) => Boundary::Vertex(self.vertex(v)?),
                (true, None) => continue,
            };
            if outer_first && lp.index() == 0 {
                outer_written = true;
            }
            self.model().loops.push(Loop {
                id: lid.clone(),
                face: fid.clone(),
                boundary,
            });
            loop_ids.push((lp.index(), lid));
        }
        let loops = if outer_written {
            let mut ids = loop_ids.into_iter().map(|(_, l)| l);
            FaceLoops::Classified {
                outer: ids.next().unwrap_or_default(),
                inner: ids.collect(),
            }
        } else {
            FaceLoops::Unspecified(loop_ids.into_iter().map(|(_, l)| l).collect())
        };
        // The face's accuracy, and the net's distance from its definition where that is more than
        // the model already allows every face.
        let own = face.accuracy().map(|a| a.length().mm());
        let floor = self.out.model.tolerance.unwrap_or(0.0);
        // (an infinite bound, a net that states none, widens nothing: the provenance counts it)
        let tolerance = match (own, bound.is_finite() && bound > floor) {
            (own, true) => Some(own.unwrap_or(0.0).max(bound)),
            (own, false) => own,
        };
        self.model().faces.push(ModelFace {
            id: fid.clone(),
            shell: shell.to_owned(),
            surface,
            // The written normal is the natural one or its opposite; the carrier's normal is
            // the natural one where it `agrees`.
            sense: sense(natural_out == agrees),
            loops,
            tolerance,
        });
        self.out.faces.push((face.id(), fid.clone()));
        Ok(fid)
    }
}

/// A solid region's outer shell and its voids' linings, in shell id order. A region with one
/// shell is bounded by it; with several, the outer one is the one whose volume sign is
/// certified positive.
fn split<'b>(
    b: &Brep,
    region: RegionId,
    shells: &[BrepShell<'b>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(BrepShell<'b>, Vec<BrepShell<'b>>), WriteError> {
    let none = || WriteError::NoOuterShell {
        at: WriteError::region(region),
    };
    let [only] = shells else {
        let mut outer = None;
        let mut voids = Vec::new();
        for &sh in shells {
            match volume_sign(b, sh.id(), &mut Scratch::new(), budget, stop)
                .map_err(WriteError::Sign)?
            {
                Sign::Positive if outer.is_none() => outer = Some(sh),
                Sign::Negative => voids.push(sh),
                _ => return Err(none()),
            }
        }
        return Ok((outer.ok_or_else(none)?, voids));
    };
    Ok((*only, Vec::new()))
}
