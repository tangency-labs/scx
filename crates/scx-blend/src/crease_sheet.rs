// Written for solidcorex. Apache-2.0.
//! The sheet a crease trim sections (row `PF101`, the pin's `trim_sheet_into`, step 1): the
//! round of a chain traced past its face, as one lamina of certified blend faces, one per pair
//! of supports its feet roll on.
//!
//! **The pin's sheet** (`fillet_executive::session::trim_at_creases`): the ball is rolled
//! along the chain on the supports continued past their faces, its supports swapped across
//! each smooth seam a foot crosses (`Recovery::split_rail`, the rail split there), and run on
//! past the chain's ends; the sheet is the lamina of those pieces, which the creases then
//! section (later steps).
//!
//! **Here.** Each run of the chain is marched as the crease trim marches it
//! ([`crate::trace::pieces`], over [`START`] intervals of its reach): every support swap
//! ([`Rolling::swap`](crate::trace)) hands back its seam section's parameter and the blend on
//! the supports past it. Each piece, from a seam section or the run's reach to the next, is
//! that blend's certified net ([`Blend::to_nurbs`], [`NetFit::Exact`]) over its run of spine
//! parameters, turned so its normal agrees with its first support's at the piece's middle
//! ([`crate::geom::facing`]). The pieces are written in chain order as one lamina
//! ([`open_sheet`]): each piece one face bounded by its two rails (the net's `v` sides) and
//! its two end sections (the net's `u` sides). Two neighbouring pieces share their section:
//! the earlier piece's (in chain order) is the edge, and the later piece uses it with the
//! line of its own end on its net as the pcurve, the gap between the two proved and
//! recorded on that use (below). The chain's two ends are the runs' reach: past the chain's
//! end faces, where the creases will cut the sheet.
//!
//! **Certified**: each face is its net, within the net's bound of its blend; each shared
//! section's edge is proved within the tolerance of the later piece's net at its pcurve
//! ([`crate::geom::on_surfaces`], [`scx_surface::pcurve_edge_gap`]), which it records on
//! that use. Sampled only where the blend is: a chamfer held along its faces' sections
//! ([`Blend::held_along`], row `PF5366`) has no enclosure of its feet, so each of its
//! pieces is the blend's sampled net ([`Blend::to_nurbs_sampled`]) in every mode, as a run's
//! net of it is, and the trim's faces record [`Owed::ChamferAlong`].
//!
//! **Inside** ([`CreaseSheet::inside`], step 2): the pin splits each sheet face by the
//! body's faces it crosses, leaving out the faces that hold one of its rails (`held`, by
//! `edge_on_surface`), and keeps the pieces whose inner point is in material. Here the faces
//! that hold a rail are known from the trace (each piece's two supports), so the rest of
//! the body's faces, as one sheet ([`Brep::without_faces`]), cut every face of the sheet in
//! one pass ([`split_faces`], certified as any split's sections are). Each piece's inner
//! point is classified against the body ([`scx_bodyq::classify_point`]); the pieces outside
//! are dropped, and one on the body's boundary refuses, as the pin's
//! `PieceOnBoundaryAwayFromCreases` does. Where a rail of a plane/cone round passes
//! an end corner, the two walls at that corner cut by their surfaces continued
//! ([`corner`]). Their cuts are parted at the crossing and read against the original trims.
//! A cylinder bounding the other end likewise cuts once, by its continued surface.
//!
//! **The chain's ends.** Before it trims, the pin bounds a chain's open ends by their end
//! faces' surfaces continued (`bound_open_fillet_ends`): past its end the sheet may run on
//! inside the material, beside the end face, where no face of the body cuts it. Here each
//! end face's plane is one more tool of the same split, and the pieces past it (on the side
//! away from the chain) are dropped. An end where the chain's edge runs on tangentially into
//! an edge not asked ([`EndKind::AtSmooth`](crate::EndKind::AtSmooth)) is the pin's section
//! end (WR-674, `fillet_cliff_overflow::section_end`): the sheet is cut there by the chain's
//! section through the vertex, square to its edge, the faces at the vertex (which the sheet
//! only touches there) cut nothing, each proved first to lie past the section within its
//! coincidence (row PF2662: by its box, so it meets the kept sheet only at its section), and
//! the lamina is closed by the flat face from that
//! section to the vertex (`section_end_face`; [`Inside::sewn_into`]). Any other end with no
//! one end face refuses the sheet, as the crease trim refuses it. A curved end face that
//! continues as itself (a cylinder, cone, sphere or torus) cuts it by its surface run on, as
//! the pin's does ([`CurvedEnd`], row `PF9048`), and so does one stored as a net, by the net
//! run on (row `PF9218`; the pin refuses it); any other curved one refuses it.
//!
//! **Where the kept boundary lies** ([`Inside::on`], step 4's input): an edge a wall's cut
//! made lies on that wall (the split's lineage, `Origin::Operand(1, Face(g))`); an edge an
//! end plane's cut alone made lies on that plane past its face, in the material
//! ([`Lies::Past`]: the pin extends the end face to it, step 5); any other is a stretch of
//! a rail, on whichever of its piece's two supports holds its middle within the piece's
//! bound and the tolerance (both or neither refuses).
//!
//! **Several chains** are taken only as a closed ring on one net, whose corners are solved first
//! and whose sheet is one lamina with them ([`ring`], row `PF7501`), or as whole rims that touch,
//! each a ring of its own, one lamina along the sharp lines they meet in ([`touching`], row
//! `PF6404`).
//!
//! **Refused** (`None`): any other plan of more than one chain, no trace, a link with no run, a swap whose seam
//! section does not solve, a net not certified within the tolerance, a shared section not
//! proved within the tolerance of the later piece, a face at a section end's vertex not
//! proved past the section, and a sheet the draft does not finish.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::PointClass;
use scx_boolean::{Cut as BoolCut, Tool, imprint_curves, split_faces};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Merge, Operand, Origin, Origins, UvSide,
    VertexId,
};
use scx_curve::{Curve, Curve2, Inversion, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurfaceError, ParamAxis};
use scx_stitch::Want;
use scx_surface::blend::{Blend, NetFit};
use scx_surface::extend_by_margin;
use scx_surface::{Definition, Procedural};
use scx_surface::{Surface, SurfaceError};

use crate::balance::{noted, on_balance};
use crate::crease_trim::{Creased, Cut};
use crate::region_writer::{RegionEdge, RegionFace, RegionUse, open_sheet};
use crate::trace::Piece;
use crate::{Bend, BlendAsk, GeomError, InsertError, MadeBlend, MadeFace, RunOutWhy};

mod corner;
mod cut_seam;
mod even_rail;
mod halved_arc;
mod spent_wall;

use even_rail::{EvenRail, Rail};
use spent_wall::{FloorFoot, SpentWall};
use touching::step;

/// The intervals of each run's reach it is marched at to find its swaps (as the crease trim's
/// first stations).
const START: usize = 16;

mod ring;
mod touching;

pub(crate) use cut_seam::{
    Parted, cut_seam, cut_seam_refused, foot_changed, parted_end, parted_on_wider, sheet_asked,
};
pub(crate) use ring::{net_ring, ring_trim};
pub(crate) use touching::{Arc1, Rim, Touch, Uncut, rims_trim};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One face of a [`CreaseSheet`]: the piece of a run between support swaps it is made on.
#[derive(Debug, Clone)]
pub struct SheetFace {
    face: FaceId,
    edge: EdgeId,
    faces: [FaceId; 2],
    over: [f64; 2],
    bound: f64,
    /// What the net rests on where it is not certified.
    basis: Option<Basis>,
    /// The plan's chain and the ask it is of.
    chain: usize,
    ask: usize,
    /// Set for a piece of no round ([`Step`]).
    step: Option<Step>,
}

/// A face of a [`ring`]'s sheet that is a wall of the body run on past its edge `side`, up to a
/// round's cut by it: merged into `wall` once the sheet is sewn in.
#[derive(Debug, Clone)]
struct Step {
    wall: FaceId,
    side: EdgeId,
    /// The rail that runs on over the step from the wall, and its pcurve on the wall's surface:
    /// one curve over both, cut at `side` for the sheet.
    rail: (Curve, Curve2),
}

impl SheetFace {
    /// The face in the sheet.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The chain's edge whose run the piece is of.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The body's faces the piece's two supports are of.
    #[must_use]
    pub const fn supports(&self) -> [FaceId; 2] {
        self.faces
    }

    /// The piece's run of spine parameters.
    #[must_use]
    pub const fn over(&self) -> [f64; 2] {
        self.over
    }

    /// The certified bound of the face's net from its blend; its largest sampled distance
    /// where the net is sampled ([`Self::owed`]).
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// The proof the face's net owes where it is the blend's sampled net (row `PF5366`);
    /// `None` for a certified net.
    #[must_use]
    pub fn owed(&self) -> Option<Owed> {
        self.basis.and_then(|b| b.owed())
    }
}

/// A chain's round as the lamina a crease trim sections (the module docs).
#[derive(Debug, Clone)]
pub struct CreaseSheet {
    body: Brep,
    faces: Vec<SheetFace>,
    /// The chain's bend: a convex round's sheet lies in the material it takes off.
    bend: Bend,
    /// Each end of the chain: what bounds it, with its plane, normal toward the chain (the
    /// pin bounds a chain's open ends by their end faces' surfaces continued, or a section
    /// end by its section through the vertex).
    ends: Vec<(EndBy, Cut)>,
    /// The curved end faces that bound the chain's ends, each once ([`CurvedEnd`]).
    curved: Vec<CurvedEnd>,
    /// The end and the wall beyond each corner crossed by a rail, one at each end of the
    /// chain at most, cut together on their continued surfaces (#2399).
    across: Vec<corner::Across>,
    /// A face of the sheet and the uv of a point inside it, in the chain's middle: what the
    /// curved ends leave of the sheet is what hangs together with it ([`CreaseSheet::cut_off`]).
    /// `None` for a closed chain, which has no ends.
    middle: Option<(FaceId, Point2)>,
    /// Each face's blend, as [`Self::faces`].
    blends: Vec<Blend>,
    /// The wall the chain takes whole, out of the body the sheet is cut by and sewn into
    /// (row `PF5548`).
    spent: Option<SpentWall>,
    /// The body with the opening the chain's wall makes in its floor filled, where the wall is
    /// left in part ([`spent_wall::floor_filled`], row `PF7665`): what the sheet is cut by.
    filled: Option<Brep>,
    /// Whether a rail stops along its net and could not be written on its own length: a sheet
    /// that keeps that place is refused, one cut short of it is not (row `PF5548`).
    stops: bool,
    /// Whether it is run on past the chain's flat end faces ([`cut_seam`], #2724): each bounds
    /// it by its plane alone, once, not as a wall of the body as well.
    run_on: bool,
}

/// What bounds an end of a chain's sheet ([`CreaseSheet`]'s ends).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EndBy {
    /// The end face's plane continued (the pin's `bound_open_fillet_ends` by the end face).
    Face(FaceId),
    /// The chain's section through its end vertex, square to its edge there, where the
    /// edge runs on tangentially into an edge not asked (the plan's
    /// [`EndKind::AtSmooth`](crate::EndKind::AtSmooth); the pin's WR-674 section end,
    /// `fillet_cliff_overflow::section_end`): the sheet is cut there and closed by the flat
    /// face from its section to the vertex (`section_end_face`).
    Section(VertexId),
}

/// A curved end face that bounds a chain's sheet by its surface run on (row `PF9048`; the pin's
/// `bound_open_fillet_ends`: an end face that is not planar but continues as itself, a cylinder,
/// cone, sphere or torus, cuts the round by its surface continued). One face may bound both ends
/// (a bore's rim that breaks out twice through one rounded corner).
///
/// A face stored as a net is cut by as the net it is, whatever shape it holds (row `PF9218`,
/// beyond the pin, which refuses it): its own end pieces run on past the face by the
/// farthest the sheet's sections at the chain's ends stand from their vertices
/// ([`extend_by_margin`]). The run-on only parts the sheet: an
/// edge it makes past the face itself refuses the trim ([`Lies::Past`]).
#[derive(Debug, Clone)]
struct CurvedEnd {
    face: FaceId,
    surface: Surface,
}

impl CurvedEnd {
    /// The curved end face at the chain's end `v`, run on by `reach` where it is a net. `None`
    /// where there is no one end face, or its surface does not continue as itself.
    fn at(body: &Brep, v: VertexId, chain_faces: &[FaceId], reach: f64) -> Option<Self> {
        let face = crate::crease_trim::end_face(body, v, chain_faces)?;
        let f = body.face(face)?;
        let surface = match f.surface() {
            own @ (Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)) => own.clone(),
            net @ Surface::Nurbs(_) => extend_by_margin(net, f.uv_box()?, reach).0,
            _ => return None,
        };
        Some(Self { face, surface })
    }

    /// Whether `p` is within `reach` of the surface.
    fn holds(
        &self,
        p: Point3,
        reach: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        match self.surface.invert(p, None, None, budget, cx.stop) {
            Ok(inv) => Ok((self.surface.point(inv.foot().at) - p).length() <= reach),
            Err(e) => no_foot(e).map(|()| false),
        }
    }
}

impl CreaseSheet {
    /// The plane of the section end at `v`, if the chain ends there by its section.
    fn section_of(&self, v: VertexId) -> Option<Cut> {
        self.ends
            .iter()
            .find_map(|&(by, c)| (by == EndBy::Section(v)).then_some(c))
    }

    /// `body` with the supports at each section end cut by its plane: the section of the
    /// material the round takes off there, which the flat face closing the lamina meets
    /// ([`Inside::section_face`]). A support that already ends on the plane at the vertex
    /// (an edge of it there lies on the plane) is not cut. A planar support is cut later,
    /// only from the vertex to the lamina's rail ([`Sectioned::legs`], imprinted with the
    /// rail, as the pin's section face meets it only there). Any other is split by the plane
    /// ([`split_faces`]). `body` as it is where the chain has no section end; `None` where
    /// the cut is refused.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn sectioned(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Sectioned>, InsertError> {
        let tol = cx.doc.resolution().approx().mm();
        let on_plane = |b: &Brep, e: EdgeId, c: &Cut| {
            b.edge(e).is_some_and(|x| {
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    return false;
                };
                let at = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
                at.iter()
                    .all(|&q| (q - c.at).dot(c.normal).abs() <= tol * c.normal.length())
            })
        };
        let mut supports: Vec<FaceId> = Vec::new();
        let mut split: Vec<FaceId> = Vec::new();
        let mut legs: Vec<(FaceId, VertexId)> = Vec::new();
        let mut planes: Vec<(Cut, Surface)> = Vec::new();
        for &(by, c) in &self.ends {
            let EndBy::Section(v) = by else {
                continue;
            };
            let Some(x) = body.vertex(v) else {
                return Ok(None);
            };
            let mut at_v: Vec<FaceId> = x
                .edges()
                .flat_map(|e| e.fins().map(|f| f.face))
                .filter(|f| self.faces.iter().any(|s| s.faces.contains(f)))
                .collect();
            at_v.sort_unstable();
            at_v.dedup();
            for f in at_v {
                supports.push(f);
                let ends_there = x
                    .edges()
                    .any(|e| e.fins().any(|fin| fin.face == f) && on_plane(body, e.id(), &c));
                if ends_there {
                    continue;
                }
                match body.face(f).map(scx_brep::Face::surface) {
                    Some(Surface::Plane(_)) => legs.push((f, v)),
                    _ => split.push(f),
                }
            }
            let Some(plane) = section_plane(c) else {
                return Ok(None);
            };
            planes.push((c, plane));
        }
        if planes.is_empty() {
            let (body, changes) = match &self.spent {
                Some(s) => (s.body.clone(), s.changes.clone()),
                None => (body.clone(), Changes::default()),
            };
            return Ok(Some(Sectioned {
                body,
                changes,
                edges: Vec::new(),
                legs,
            }));
        }
        split.sort_unstable();
        split.dedup();
        let (cut, changes) = if split.is_empty() {
            (body.clone(), Changes::default())
        } else {
            let tools: Vec<Tool<'_>> = planes.iter().map(|(_, p)| Tool::Surface(p)).collect();
            let done = on_balance(
                budget,
                cx,
                |cx| split_faces(body, &split, &tools, cx),
                |r| r.as_ref().map_or(0, |d| d.report.work),
            )?;
            match self.step(done, cx)? {
                Some(d) => (d.body, d.changes),
                None => return Ok(None),
            }
        };
        // the section of the supports: their edges on one of the planes, made by the cut or
        // there before it (a support ending on the plane)
        let mut edges: Vec<EdgeId> = Vec::new();
        for f in supports {
            let pieces = changes
                .faces
                .split_of(f)
                .map_or_else(|| vec![f], |s| s.pieces.clone());
            for g in pieces {
                let Some(face) = cut.face(g) else {
                    continue;
                };
                for lp in face.loops() {
                    for u in lp.uses() {
                        let e = u.record().edge;
                        if !edges.contains(&e) && planes.iter().any(|(c, _)| on_plane(&cut, e, c)) {
                            edges.push(e);
                        }
                    }
                }
            }
        }
        Ok(Some(Sectioned {
            body: cut,
            changes,
            edges,
            legs,
        }))
    }

    /// The lamina: every face's both sides outside.
    #[must_use]
    pub const fn body(&self) -> &Brep {
        &self.body
    }

    /// What a step of the sheet's own operations (a split, an imprint, a sewing) made; `None` where the
    /// geometry is refused.
    ///
    /// # Errors
    ///
    /// A defect by the sheet's first edge, a spent budget or a stop.
    fn step<T>(
        &self,
        made: Result<T, impl Into<RunOutWhy>>,
        cx: &Cx<'_>,
    ) -> Result<Option<T>, InsertError> {
        let made = made.map_err(Into::into);
        // a failure put in one of this call's steps (the tests)
        #[cfg(test)]
        let made = crate::carry_on::tests::injected(made, cx.stop);
        match made {
            Ok(made) => Ok(Some(made)),
            // a sheet has a face
            Err(e) => (self.faces.first())
                .map_or(Ok(()), |f| crate::carry_on::failed(e, f.edge, cx))
                .map(|()| None),
        }
    }

    /// [`unbuilt`] by the sheet's first edge.
    fn given_up(&self, why: impl Into<RunOutWhy>) -> Result<(), InsertError> {
        self.faces.first().map_or(Ok(()), |f| unbuilt(why, f.edge))
    }

    /// Its faces of a round: all but a ring's steps.
    fn rounds(&self) -> impl Iterator<Item = &SheetFace> {
        self.faces.iter().filter(|s| s.step.is_none())
    }

    /// Its faces in chain order.
    #[must_use]
    pub fn faces(&self) -> &[SheetFace] {
        &self.faces
    }

    /// The sheet split by the faces of `body` it crosses, the pieces inside `body` kept (the
    /// pin's `trim_sheet_into`, step 2; module docs): a lamina (empty where no piece is in
    /// material: [`Inside::bare_edge`] names a link that keeps none), or `None` where the
    /// split is refused, a piece lies on the body's boundary, and for a concave chain's
    /// sheet that is not run on past its end faces (whose pieces are kept outside the material).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub fn inside(&self, body: &Brep, cx: &mut Cx<'_>) -> Result<Option<Inside>, InsertError> {
        let mut budget = cx.budget();
        noted(&mut budget, cx, |budget, cx| {
            self.inside_on(body, budget, cx)
        })
    }

    /// [`Self::inside`], its split and its readings on `budget`.
    fn inside_on(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Inside>, InsertError> {
        // a concave round's sheet lies in the void it fills (the pin keeps its pieces outside
        // the body): taken where it is run on past the chain's end faces alone, as the crease
        // trim takes no concave chain
        if self.bend != Bend::Convex && !self.run_on {
            return Ok(None);
        }
        // the faces that hold a rail cut nothing: the sheet meets them only along it
        let mut held: Vec<FaceId> = self.faces.iter().flat_map(|f| f.faces).collect();
        // at a section end the faces at its vertex cut nothing either: the edge runs on
        // into theirs tangentially, so the sheet only touches them at the section, which
        // bounds it there (the pin's cut at an open end drops a touching section)
        held.sort_unstable();
        held.dedup();
        let mut at_sections = Vec::new();
        for &(by, cut) in &self.ends {
            if let EndBy::Section(v) = by {
                for g in body
                    .vertex(v)
                    .into_iter()
                    .flat_map(scx_brep::Vertex::edges)
                    .flat_map(|e| e.fins().map(|f| f.face))
                {
                    // a face that holds a rail is held for that; any other must be proved
                    // to lie past the section (row PF2662)
                    if held.binary_search(&g).is_err() {
                        if !past_section(body, g, cut) {
                            return Ok(None);
                        }
                        at_sections.push(g);
                    }
                }
            }
        }
        held.extend(at_sections);
        // a wall and its plane would cut the sheet along one line twice, and where the round
        // meets a face's edge there at a tangent the two part it at different points
        if self.run_on {
            held.extend(self.flat_ends());
        }
        // Where a rail crosses the edge at a corner it touches the free boundary
        // left by removing its support. Cut by the two surfaces through the corner
        // instead: the cuts meet one another on the sheet, clear of that boundary.
        for c in &self.across {
            held.extend([c.wall, c.plane]);
            // Both rail ends meet the free boundary of the opposite cylinder
            // too. Its continued surface is already among the end tools.
            held.extend(c.opposite);
        }
        held.sort_unstable();
        held.dedup();
        // a wall taken whole cuts nothing, and the floor the sheet ends on holds its rail
        let walls = match &self.spent {
            Some(s) => {
                held.retain(|&f| f != s.wall);
                if let Err(at) = held.binary_search(&s.floor) {
                    held.insert(at, s.floor);
                }
                s.body.without_faces(&held, cx.doc)
            }
            None => match &self.filled {
                Some(b) => {
                    held.retain(|&f| b.face(f).is_some());
                    b.without_faces(&held, cx.doc)
                }
                None => body.without_faces(&held, cx.doc),
            },
        };
        let Ok(walls) = walls else {
            return Ok(None);
        };
        // The walls, then the wall across each corner if any, then the end
        // surfaces. Each tool's operand is its index plus one.
        let mut ends: Vec<Surface> = Vec::with_capacity(self.ends.len());
        for &(by, c) in &self.ends {
            match by {
                EndBy::Face(g) => {
                    let Some(f) = body.face(g) else {
                        return Ok(None);
                    };
                    ends.push(f.surface().clone());
                }
                EndBy::Section(_) => {
                    let Some(plane) = section_plane(c) else {
                        return Ok(None);
                    };
                    ends.push(plane);
                }
            }
        }
        ends.extend(self.curved.iter().map(|c| c.surface.clone()));
        let mut tools: Vec<Tool<'_>> = Vec::with_capacity(ends.len() + self.across.len() + 1);
        if let Some(facing) = walls.faces().next() {
            tools.push(Tool::Sheet {
                sheet: &walls,
                facing: facing.id(),
            });
        }
        for c in &self.across {
            let Some(wall) = body.face(c.wall) else {
                return Ok(None);
            };
            tools.push(Tool::Surface(wall.surface()));
        }
        let first_end = tools.len() + 1;
        tools.extend(ends.iter().map(Tool::Surface));
        let (pieces, changes) = if tools.is_empty() {
            (self.body.clone(), Changes::default())
        } else {
            let asked: Vec<FaceId> = self.faces.iter().map(SheetFace::face).collect();
            let split = on_balance(
                budget,
                cx,
                |cx| split_faces(&self.body, &asked, &tools, cx),
                |r| r.as_ref().map_or(0, |d| d.report.work),
            )?;
            match self.step(split, cx)? {
                Some(done) => (done.body, done.changes),
                None => return Ok(None),
            }
        };
        // each piece kept where its inner point is in the body's material (a concave chain's,
        // outside it); one on its boundary is not decided (the pin refuses it,
        // `PieceOnBoundaryAwayFromCreases`)
        let Some(past) = self.cut_off(&pieces, &changes, first_end, cx.stop)? else {
            return Ok(None);
        };
        let mut gone = Vec::new();
        for f in pieces.faces() {
            cx.stop.check()?;
            let Some(p) = f.inner_point() else {
                return Ok(None);
            };
            // past an end of the chain: cut off by its end face's plane
            if self
                .ends
                .iter()
                .any(|(_, c)| (p - c.at).dot(c.normal) < 0.0)
            {
                gone.push(f.id());
                continue;
            }
            if past.contains(&f.id()) {
                gone.push(f.id());
                continue;
            }
            cx.rest_on_nets(body);
            let class =
                match scx_bodyq::classify_point_under(body, p, cx.settings.proofs, budget, cx.stop)
                {
                    Ok(c) => c,
                    Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                        return Err(Exhausted { limit }.into());
                    }
                    Err(scx_bodyq::BodyqError::Cancelled) => return Err(InsertError::Stopped),
                    Err(e) => {
                        self.given_up(e)?;
                        return Ok(None);
                    }
                };
            match class {
                PointClass::In(r) => {
                    if body.region(r).is_some_and(scx_brep::Region::is_solid)
                        != (self.bend == Bend::Convex)
                    {
                        gone.push(f.id());
                    }
                }
                // on the boundary (or a class not known here): not decided
                _ => return Ok(None),
            }
        }
        // each kept piece with the sheet face it is of: a face cut keeps its id among its
        // pieces, one not cut is its own piece
        let dropped: BTreeSet<FaceId> = gone.iter().copied().collect();
        let mut of = Vec::new();
        for (i, sf) in self.faces.iter().enumerate() {
            let split = changes.faces.split_of(sf.face);
            let all =
                split.map_or_else(|| core::slice::from_ref(&sf.face), |s| s.pieces.as_slice());
            of.extend(all.iter().filter(|p| !dropped.contains(p)).map(|&p| (p, i)));
        }
        let kept = if gone.is_empty() {
            pieces
        } else {
            let Ok(kept) = pieces.without_faces(&gone, cx.doc) else {
                return Ok(None);
            };
            kept
        };
        let Some(on) = self.lying_on(body, &kept, &of, &changes, first_end, budget, cx)? else {
            return Ok(None);
        };
        Ok(Some(Inside { body: kept, of, on }))
    }

    /// The pieces of the split sheet the curved ends cut off: those that do not hang together
    /// with the chain's middle except across a curved end's cut (the pin's
    /// `cut_fillet_at_open_end` keeps the piece that holds the middle of the filleted edge).
    /// `None` where the middle's piece is not told: no piece is found to hold it, or several may
    /// (it is on a cut, [`UvSide::Near`]) and an end's cut parts them.
    ///
    /// # Errors
    ///
    /// A stop.
    fn cut_off(
        &self,
        pieces: &Brep,
        changes: &Changes,
        first_end: usize,
        stop: &Stop,
    ) -> Result<Option<Vec<FaceId>>, InsertError> {
        if self.curved.is_empty() {
            return Ok(Some(Vec::new()));
        }
        let Some((face, at)) = self.middle else {
            return Ok(None);
        };
        let split = changes.faces.split_of(face);
        let of = split.map_or_else(|| core::slice::from_ref(&face), |s| s.pieces.as_slice());
        let sides: Vec<(FaceId, Option<UvSide>)> = of
            .iter()
            .map(|&f| {
                stop.check()?;
                Ok((f, pieces.face(f).and_then(|x| x.contains_uv(at))))
            })
            .collect::<Result<_, InsertError>>()?;
        // the piece proved to hold the middle, else every one not proved clear of it
        let inside = sides.iter().find(|(_, s)| *s == Some(UvSide::Inside));
        let may: Vec<FaceId> = match inside {
            Some(&(f, _)) => vec![f],
            None if sides.iter().any(|(_, s)| *s == Some(UvSide::Near)) => (sides.iter())
                .filter(|(_, s)| *s != Some(UvSide::Outside))
                .map(|&(f, _)| f)
                .collect(),
            None => return Ok(None),
        };
        let Some(&first) = may.first() else {
            return Ok(None);
        };
        let first_curved = first_end + self.ends.len();
        let by_end = |o: &Origin| match *o {
            Origin::Operand(op, _) if op.raw() as usize >= first_curved => true,
            // the end face among the walls: the same cut
            Origin::Operand(op, Entity::Face(g)) => {
                first_end > 1 && op.raw() == 1 && self.curved.iter().any(|c| c.face == g)
            }
            _ => false,
        };
        // the pieces beside each across an edge no end cut
        let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for e in pieces.edges() {
            stop.check()?;
            let from = changes.edges.origins(e.id());
            if from.is_some_and(|os| os.iter().any(by_end)) {
                continue;
            }
            let at_e: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            for &f in &at_e {
                let others = at_e.iter().copied().filter(|&g| g != f);
                beside.entry(f).or_default().extend(others);
            }
        }
        let mut on = BTreeSet::from([first]);
        let mut front = vec![first];
        while let Some(f) = front.pop() {
            stop.check()?;
            for &g in beside.get(&f).into_iter().flatten() {
                if on.insert(g) {
                    front.push(g);
                }
            }
        }
        if !may.iter().all(|f| on.contains(f)) {
            return Ok(None);
        }
        let all = pieces.faces().map(scx_brep::Face::id);
        Ok(Some(all.filter(|f| !on.contains(f)).collect()))
    }

    /// The flat end faces that bound it.
    fn flat_ends(&self) -> impl Iterator<Item = FaceId> + '_ {
        self.ends.iter().filter_map(|(by, _)| match by {
            EndBy::Face(g) => Some(*g),
            EndBy::Section(_) => None,
        })
    }

    /// The flat end face of `body` that holds the edge `shape`, a cut of the sheet by the plane of
    /// one: two end faces may lie on one plane, so `by`, whose plane made the cut, is asked first. Held is a
    /// cut whose middle and quarter points lie on the face's plane within the approximation and not outside its
    /// outline; its ends lie on the face's own edges. `None` where no one of them holds it.
    fn end_holding(
        &self,
        body: &Brep,
        by: FaceId,
        shape: &EdgeShape,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<FaceId>, InsertError> {
        let EdgeShape::Curve { curve, interval } = shape else {
            return Ok(None);
        };
        let at = [0.25, 0.5, 0.75].map(|k| curve.point(interval.min() + k * interval.length()));
        let approx = cx.doc.resolution().approx();
        let first = self.flat_ends().filter(|&g| g == by).take(1);
        for g in first.chain(self.flat_ends().filter(|&g| g != by)) {
            let Some(f) = body.face(g) else {
                continue;
            };
            let mut held = true;
            for p in at {
                budget.charge(1)?;
                cx.stop.check()?;
                held = held
                    && match f.surface().invert(p, None, None, budget, cx.stop) {
                        // on its plane, not only over or under the face
                        Ok(inv) => {
                            inv.foot().is_on(approx)
                                && (f.contains_uv(inv.foot().at))
                                    .is_some_and(|s| s != UvSide::Outside)
                        }
                        Err(e) => no_foot(e).map(|()| false)?,
                    };
            }
            if held {
                return Ok(Some(g));
            }
        }
        Ok(None)
    }

    /// Whether the walls it is cut by are the body's own faces, with the body's own edges.
    const fn whole(&self) -> bool {
        self.spent.is_none() && self.filled.is_none()
    }

    /// Each free edge of the kept lamina `kept` with the faces of the body (`faces`, by id
    /// and surface) it lies on (step 4's "the target faces it lies on", known here without
    /// the pin's `edge_on_surface` scans): an edge the split made lies on the wall face that
    /// cut it (its lineage, `Origin::Operand(1, Face(g))`); any other is a stretch of a rail,
    /// on the one of its piece's two supports whose surface holds its middle within the
    /// piece's bound and the tolerance; an end section on neither (the run's reach ending
    /// on the chain's end face) lies on that end face where its plane holds it within the
    /// same. `None` where a rail's support is not decided (on both, or on neither and no end
    /// face).
    fn lying_on(
        &self,
        body: &Brep,
        kept: &Brep,
        of: &[(FaceId, usize)],
        changes: &Changes,
        first_end: usize,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Vec<(EdgeId, Lies)>>, InsertError> {
        let tol = cx.doc.resolution().approx().mm();
        let mut sheet_face = BTreeMap::new();
        for &(p, i) in of {
            sheet_face.entry(p).or_insert(i);
        }
        let walls = Operand::from_raw(1);
        let mut on = Vec::new();
        for e in kept.edges() {
            cx.stop.check()?;
            let mut fins = e.fins();
            let (Some(fin), None) = (fins.next(), fins.next()) else {
                continue;
            };
            let mut cut: Vec<FaceId> = Vec::new();
            let mut end = None;
            for o in changes
                .edges
                .origins(e.id())
                .map_or(&[][..], |os| os.as_slice())
            {
                let Origin::Operand(op, Entity::Face(g)) = *o else {
                    continue;
                };
                let corner = (op.raw() as usize + self.across.len()).checked_sub(first_end);
                if let Some(c) = corner.and_then(|k| self.across.get(k)) {
                    end = Some(EndBy::Face(c.wall));
                } else if op == walls && first_end > 1 {
                    cut.push(g);
                } else if let Some(k) = (op.raw() as usize).checked_sub(first_end) {
                    let curved = || self.curved.get(k.checked_sub(self.ends.len())?);
                    end = match self.ends.get(k) {
                        Some(&(by, _)) => Some(by),
                        None => curved().map(|c| EndBy::Face(c.face)).or(end),
                    };
                }
            }
            // the walls' own edge
            if end.is_none()
                && self.whole()
                && let Some(g) = along_an_edge(body, &cut, e, budget, cx)?
            {
                on.push((e.id(), Lies::Along(g)));
                continue;
            }
            // a wall's cut lies on that face, an end plane's alone past its face (where the
            // two make one cut, the end face is the wall: on it)
            match (end, cut.is_empty()) {
                (Some(EndBy::Face(g)), true) => {
                    // At a crossed corner each tool stands for the face only
                    // inside its trim. Outside, the cut is still past the face.
                    let mut lies = Lies::Past(g);
                    for c in &self.across {
                        if c.holds(body, g, e, budget, cx.stop)? {
                            lies = Lies::On(vec![g]);
                            break;
                        }
                    }
                    if matches!(lies, Lies::Past(_)) && self.run_on && self.bend == Bend::Convex {
                        // an end face held out of the walls holds its cut of a convex chain
                        if let Some(g) = self.end_holding(body, g, e.shape(), budget, cx)? {
                            lies = Lies::On(vec![g]);
                        }
                    }
                    on.push((e.id(), lies));
                    continue;
                }
                (Some(EndBy::Section(v)), true) => {
                    on.push((e.id(), Lies::Section(v)));
                    continue;
                }
                (_, false) => {
                    on.push((e.id(), Lies::On(cut)));
                    continue;
                }
                (None, true) => {}
            }
            // a rail's stretch: on one of its piece's supports
            let Some(sf) = (sheet_face.get(&fin.face)).and_then(|&i| self.faces.get(i)) else {
                return Ok(None);
            };
            // a step's own side is the body's edge it runs on past (row PF7501)
            if let Some(step) = &sf.step {
                on.push((e.id(), Lies::Along(step.side)));
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(None);
            };
            if self.stops && even_rail::stops(curve, *interval, budget, cx)? {
                return Ok(None);
            }
            let mid = curve.point(interval.mid());
            let mut held = Vec::new();
            for s in sf.faces {
                // over a wall taken whole the foot rail is on the floor, or short of it by no
                // more than the resolution
                let (s, tol) = match &self.spent {
                    Some(w) if w.wall == s => (w.floor, cx.doc.resolution().zone().mm()),
                    _ => (s, tol),
                };
                let Some(surface) = body.face(s).map(scx_brep::Face::surface) else {
                    return Ok(None);
                };
                let inv = match surface.invert(mid, None, None, budget, cx.stop) {
                    Ok(inv) => inv,
                    Err(e) => {
                        no_foot(e)?;
                        continue;
                    }
                };
                if (surface.point(inv.foot().at) - mid).length() <= sf.bound + tol {
                    held.push(s);
                }
            }
            // on neither support: the run's end section where its reach ends on the chain's
            // end face (not run on past it, so no plane cut it), on that face's plane: its
            // ends and middle within the piece's bound and the tolerance
            if held.is_empty() {
                let at = [
                    curve.point(interval.min()),
                    mid,
                    curve.point(interval.max()),
                ];
                let reach = sf.bound + tol;
                let on_plane =
                    |c: &Cut| at.iter().all(|&q| (q - c.at).dot(c.normal).abs() <= reach);
                // a section end's plane through a section of the sheet's own (a piece's end
                // where it swaps supports at the vertex): that section is the end
                if let Some(&(EndBy::Section(v), _)) = self
                    .ends
                    .iter()
                    .find(|(by, c)| matches!(by, EndBy::Section(_)) && on_plane(c))
                {
                    on.push((e.id(), Lies::Section(v)));
                    continue;
                }
                held.extend(
                    self.ends
                        .iter()
                        .filter(|(_, c)| {
                            at.iter().all(|&q| (q - c.at).dot(c.normal).abs() <= reach)
                        })
                        .filter_map(|&(by, _)| match by {
                            EndBy::Face(g) => Some(g),
                            EndBy::Section(_) => None,
                        }),
                );
                for c in &self.curved {
                    let mut on_it = true;
                    for q in at {
                        on_it &= c.holds(q, reach, budget, cx)?;
                    }
                    if on_it {
                        held.push(c.face);
                    }
                }
            }
            let [one] = held.as_slice() else {
                return Ok(None);
            };
            on.push((e.id(), Lies::On(vec![*one])));
        }
        Ok(Some(on))
    }
}

/// The edge of one of `body`'s faces `cut` that the lamina's edge `e`, a wall's cut, is a stretch
/// of: both are the one curve, and `e` lies within the edge's part of it (the pin's WR-717: a
/// crease that runs along an edge of the face is that edge; row PF8924: where a round's cut of the
/// base meets the base's rim at a hair's angle, the stretch the two share is the rim's). Each loop
/// is charged its uses before they are read.
///
/// # Errors
///
/// A spent budget or a stop.
fn along_an_edge(
    body: &Brep,
    cut: &[FaceId],
    e: scx_brep::Edge<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    for l in cut
        .iter()
        .filter_map(|&g| body.face(g))
        .flat_map(scx_brep::Face::loops)
    {
        budget.charge(l.uses().count() as u64)?;
        cx.stop.check()?;
        let found = l.uses().map(|u| u.record().edge).find(|&x| {
            body.edge(x).is_some_and(|x| match x.shape() {
                EdgeShape::Curve {
                    curve: own,
                    interval: over,
                } => over.min() <= interval.min() && interval.max() <= over.max() && own == curve,
                EdgeShape::Collapsed => false,
            })
        });
        if found.is_some() {
            return Ok(found);
        }
    }
    Ok(None)
}

/// The most halvings, and the most reads (a point's foot, a stretch, each knot either goes over),
/// [`runs_along`] tells an edge by.
const ALONG_DEPTH: u32 = 24;
const ALONG_READS: u64 = 1 << 14;

/// The points [`searched_foot`] reads.
const SEARCH_READS: u64 = 33 + 2 * 60 + 1;

/// A parameter within `over` near the one at which `far` is least, how far a curve's point is from a
/// given one: the best of 33 evenly spaced ones, narrowed between its neighbours, each read once. No
/// proof of the nearest: [`runs_along`] encloses how far the point it gives is, and any will do.
fn searched_foot(mut far: impl FnMut(f64) -> f64, over: Extent1d) -> f64 {
    let step = over.length() / 32.0;
    let mut best = (over.min(), f64::INFINITY);
    for k in 0..=32_u32 {
        let t = (over.min() + step * f64::from(k)).min(over.max());
        let d = far(t);
        if d < best.1 {
            best = (t, d);
        }
    }
    let (mut a, mut b) = (
        (best.0 - step).max(over.min()),
        (best.0 + step).min(over.max()),
    );
    for _ in 0..60 {
        let third = (b - a) / 3.0;
        if far(a + third) < far(b - third) {
            b -= third;
        } else {
            a += third;
        }
    }
    let mid = 0.5 * (a + b);
    if far(mid) < best.1 { mid } else { best.0 }
}

/// Whether every point of the edge's `curve` over `interval` is proved to lie within `tol` of the
/// cut's own part of its curve (row PF8924): the stretch between two of their meets where no piece
/// of the cut is kept, too near the edge to be told from it. A point whose foot on the curve is
/// past the cut's end is as far as that end.
///
/// The edge is halved. Over a stretch of length `h` in its parameter a curve stands off the straight
/// way between its two ends by no more than `h / 4` of how much its derivative varies there, a
/// corner too; so do the two parts between the ends of the edge's stretch and their feet, and the
/// straight ways stand no farther apart than their ends do. Where the three together are within
/// `tol` the stretch is told: each is enclosed, the ends at the parameters as they are held, so an
/// edge far out, whose places round by more than it runs past the cut, is not. A foot is only a
/// choice of parameter, and any on the cut's part will do. An end not proved within `tol` of its
/// foot ends it, and an edge not told in [`ALONG_DEPTH`] halvings or [`ALONG_READS`] is not taken.
/// Each read is charged before it is made.
///
/// # Errors
///
/// A spent budget or a stop.
fn runs_along(
    (curve, interval): (&Curve, Extent1d),
    cut: &BoolCut,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(over) = cut.interval() else {
        return Ok(false);
    };
    let on = cut.curve();
    let mut left = ALONG_READS;
    let mut pay = |reads: u64| -> Result<bool, InsertError> {
        cx.stop.check()?;
        let Some(rest) = left.checked_sub(reads) else {
            return Ok(false);
        };
        left = rest;
        budget.charge(reads)?;
        Ok(true)
    };
    // the foot on a polyline goes over all of it, on another NURBS curve it is searched for
    let to_foot = match on {
        Curve::Nurbs(n) if n.degree() == 1 => 1 + n.points().len() as u64,
        Curve::Nurbs(_) => SEARCH_READS,
        _ => 1,
    };
    // the knots a box of the curve goes over
    let knots = |c: &Curve, a: f64, b: f64| match c {
        Curve::Nurbs(n) => {
            let from = n.knots().partition_point(|k| *k <= a.min(b));
            (n.knots().partition_point(|k| *k < a.max(b))).saturating_sub(from) as u64
        }
        _ => 0,
    };
    // a parameter of the cut's own part, near its point nearest to the edge's at `t`, and no less
    // than how far apart the two points are
    let foot = |t: f64| -> Option<(f64, f64, f64)> {
        let p = curve.point(t);
        let far = |at: f64| on.point(at).distance(p);
        let at = match on.invert(p, Some(&over)) {
            Ok(Inversion::Inside(f)) => f.at.max(over.min()).min(over.max()),
            Ok(Inversion::Outside(_)) if far(over.min()) <= far(over.max()) => over.min(),
            Ok(Inversion::Outside(_)) => over.max(),
            Err(_) => searched_foot(far, over),
        };
        let (p, q) = (curve.enclose_over(t, t), on.enclose_over(at, at));
        let away = norm3_upper([(p.x - q.x).mag(), (p.y - q.y).mag(), (p.z - q.z).mag()]);
        (away <= tol).then_some((t, at, away))
    };
    let bow = |c: &Curve, a: f64, b: f64| {
        let d = c.enclose_jet_over(a.min(b), a.max(b)).d[0];
        let wide = [d.x, d.y, d.z].map(|x| (Ivl::from(x.hi) - Ivl::from(x.lo)).mag());
        ((Ivl::from(b) - Ivl::from(a)) * Ivl::from(norm3_upper(wide)))
            .times_point(0.25)
            .mag()
    };
    if !pay(2 * to_foot)? {
        return Ok(false);
    }
    let (Some(a), Some(b)) = (foot(interval.min()), foot(interval.max())) else {
        return Ok(false);
    };
    let mut stack = vec![(a, b, 0_u32)];
    while let Some((a, b, depth)) = stack.pop() {
        if !pay(1 + knots(curve, a.0, b.0) + knots(on, a.1, b.1))? {
            return Ok(false);
        }
        let bows = Ivl::from(bow(curve, a.0, b.0)) + Ivl::from(bow(on, a.1, b.1));
        if (Ivl::from(a.2.max(b.2)) + bows).hi <= tol {
            continue;
        }
        if depth >= ALONG_DEPTH || !pay(to_foot)? {
            return Ok(false);
        }
        let Some(m) = foot(0.5 * (a.0 + b.0)) else {
            return Ok(false);
        };
        stack.push((a, m, depth + 1));
        stack.push((m, b, depth + 1));
    }
    Ok(true)
}

/// The pieces of a [`CreaseSheet`] in the body's material ([`CreaseSheet::inside`]).
#[derive(Debug, Clone)]
pub struct Inside {
    body: Brep,
    /// Each kept piece with the index of the sheet face it is of.
    of: Vec<(FaceId, usize)>,
    /// Each free edge of the lamina with where it lies on the body.
    on: Vec<(EdgeId, Lies)>,
}

/// The body with a sheet's pieces sewn in ([`Inside::sewn_into`]).
pub(crate) struct Sewn {
    body: Brep,
    changes: Changes,
    /// Each piece of a step ([`SheetFace::step`]), by the face it is in `body`, with its wall in
    /// the body before; and each piece an end face grows by ([`cut_seam::grown`]), with that face.
    steps: Vec<(FaceId, FaceId)>,
}

/// Where a free edge of the kept lamina lies on the body ([`Inside::on`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Lies {
    /// On these faces of the body: a crease, where the walls cut the sheet (the faces
    /// that cut it), or a stretch of a rail (the support it lies on). Step 4 imprints it
    /// on them.
    On(Vec<FaceId>),
    /// On this end face's plane, past the face, in the material: the sheet's end at a
    /// chain end, cut off by the end face's plane continued. The pin's extension of that
    /// face is bounded by it (step 5).
    Past(FaceId),
    /// On the chain's section through this end vertex, in the material: the sheet's end at
    /// a section end ([`EndBy::Section`]), closed by the flat face from it to the vertex.
    Section(VertexId),
    /// Along this edge of the body, on the edge's own curve: the side of a wall run on past the
    /// edge (row `PF7501`). It is that stretch of the edge, not imprinted, and the take-off
    /// stops at it.
    Along(EdgeId),
}

impl Inside {
    /// The kept pieces: a lamina.
    #[must_use]
    pub const fn body(&self) -> &Brep {
        &self.body
    }

    /// Each kept piece, with the index (in [`CreaseSheet::faces`]) of the sheet face it was
    /// cut from.
    #[must_use]
    pub fn pieces(&self) -> &[(FaceId, usize)] {
        &self.of
    }

    /// Each free edge of the lamina, with where it lies on the body.
    #[must_use]
    pub fn on(&self) -> &[(EdgeId, Lies)] {
        &self.on
    }

    /// The lamina sewn into `body` in place of the material the round of `sheet` takes
    /// off (the pin's `trim_sheet_into`, steps 4 to 6; module docs), with what changed from
    /// `body`: each free edge imprinted on the faces it lies on, the faces between the
    /// imprint and the blended edges taken off, and the lamina stitched into what is left
    /// as a solid. At a section end the supports are first cut by its plane
    /// ([`CreaseSheet::sectioned`]) and the flat face closing the lamina there
    /// ([`Inside::section_face`]) is stitched in with it. Each kept piece is made along its
    /// link's edge. `None` where an edge lies
    /// past an end face (the pin's extension of that face is not built here), or an
    /// imprint, the take-off or the stitch is refused.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn sewn_into(
        &self,
        sheet: &CreaseSheet,
        body: &Brep,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Sewn>, InsertError> {
        let mut chain: Vec<EdgeId> = sheet.rounds().map(SheetFace::edge).collect();
        chain.dedup();
        let Some(cut) = sheet.sectioned(body, &mut *budget, cx)? else {
            return Ok(None);
        };
        let chain: Vec<EdgeId> = chain
            .into_iter()
            .flat_map(|e| {
                cut.changes
                    .edges
                    .split_of(e)
                    .map_or_else(|| vec![e], |s| s.pieces.clone())
            })
            .collect();
        let Some(imprint) = self.imprinted(sheet, &cut, &chain, &mut *budget, cx)? else {
            return Ok(None);
        };
        let openings = match &sheet.spent {
            Some(s) => match imprint.openings(s, cx) {
                Some(f) => f,
                None => return Ok(None),
            },
            None => Vec::new(),
        };
        // a concave chain fills the corner beside its end faces: they stay, and grow
        let fills = sheet.run_on && sheet.bend == Bend::Concave;
        let kept: Vec<FaceId> = if fills {
            sheet.flat_ends().collect()
        } else {
            Vec::new()
        };
        let Some(mut open) = imprint.taken_off(&openings, &kept, cx) else {
            return Ok(None);
        };
        if sheet.run_on {
            let ends: Vec<FaceId> = sheet.flat_ends().collect();
            open = cut_seam::to_corners(self, open, &ends, &mut *budget, cx)?;
        }
        let mut closers = Vec::new();
        for (e, lies) in &self.on {
            if let Lies::Section(v) = lies {
                let Some(c) = sheet.section_of(*v) else {
                    return Ok(None);
                };
                let Some(f) = self.section_face(&imprint, *e, *v, c, *cx.doc) else {
                    return Ok(None);
                };
                closers.push(f);
            }
        }
        // the pieces the end faces grow by, each with the end face it is merged into
        let mut grown: Vec<(usize, FaceId)> = Vec::new();
        if fills {
            let Some(pieces) = cut_seam::grown((sheet, self), &open, &kept, &mut *budget, cx)?
            else {
                return Ok(None);
            };
            for (piece, g) in pieces {
                grown.push((closers.len(), g));
                closers.push(piece);
            }
        }
        let mut parts: Vec<&Brep> = vec![&open, &self.body];
        parts.extend(closers.iter());
        let sewn = on_balance(
            budget,
            cx,
            |cx| scx_stitch::stitch(&parts, Want::Solid, cx),
            |r| r.as_ref().map_or(0, |s| s.done.report.work),
        )?;
        let Some(done) = sheet.step(sewn.map(|s| s.done), cx)? else {
            return Ok(None);
        };
        // the stitch as an edit of the imprinted body: the lamina's pieces (operand 1) made
        // along their links' edges, the rest of it new; what the take-off removed, removed
        // (a step's along its wall)
        let mut sheet_face = BTreeMap::new();
        for &(p, i) in &self.of {
            sheet_face.entry(p).or_insert(i);
        }
        let piece_of = |f: FaceId| {
            (sheet_face.get(&f).and_then(|&i| sheet.faces.get(i))).map(|s| {
                s.step
                    .as_ref()
                    .map_or(Origin::Edge(s.edge), |t| Origin::Face(t.wall))
            })
        };
        let mut stitched = done.changes;
        // each step's pieces, by the face each is now: every one of them, or no trim
        let mut steps = Vec::new();
        for &(p, i) in &self.of {
            let Some(step) = sheet.faces.get(i).and_then(|s| s.step.as_ref()) else {
                continue;
            };
            let piece = Origin::Operand(Operand::from_raw(1), Entity::Face(p));
            let mut now = (stitched.faces.created.iter())
                .filter(|(_, os)| os.iter().any(|o| *o == piece))
                .map(|(f, _)| *f);
            let (Some(f), None) = (now.next(), now.next()) else {
                return Ok(None);
            };
            steps.push((f, step.wall));
        }
        for (k, g) in grown {
            let made = closers.get(k).and_then(|c| c.faces().next());
            let raw = u32::try_from(k).ok().and_then(|k| k.checked_add(2));
            let (Some(made), Some(raw)) = (made, raw) else {
                return Ok(None);
            };
            let piece = Origin::Operand(Operand::from_raw(raw), Entity::Face(made.id()));
            let mut now = (stitched.faces.created.iter())
                .filter(|(_, os)| os.iter().any(|o| *o == piece))
                .map(|(f, _)| *f);
            let (Some(f), None) = (now.next(), now.next()) else {
                return Ok(None);
            };
            steps.push((f, g));
        }
        let result = &done.body;
        sewn_changes(&mut stitched, piece_of, &imprint.body, result);
        let changes = imprint.changes.then(stitched, result, |o| o);
        Ok(Some(Sewn {
            body: done.body,
            changes,
            steps,
        }))
    }

    /// Step 4: `body` with each free edge of the lamina imprinted on the faces it lies on,
    /// one face at a time ([`imprint_curves`], as the pin's `merge_curves` per target
    /// face); the imprint's edges and `chain`'s are followed through each later imprint's
    /// cuts (the pin's #12342 fix-up: every piece of an imprint edge cut by a later imprint
    /// is still the imprint). `None` where an edge lies past an end face or an imprint is
    /// refused.
    fn imprinted(
        &self,
        sheet: &CreaseSheet,
        cut: &Sectioned,
        chain: &[EdgeId],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Imprint>, InsertError> {
        let body = &cut.body;
        let mut by_face: BTreeMap<FaceId, Vec<BoolCut>> = BTreeMap::new();
        for (e, lies) in &self.on {
            if matches!(lies, Lies::Section(_) | Lies::Along(_)) {
                continue;
            }
            // off the body, on the plane of an end face that grows as far
            if matches!(lies, Lies::Past(_)) && sheet.run_on && sheet.bend == Bend::Concave {
                continue;
            }
            let Lies::On(faces) = lies else {
                return Ok(None);
            };
            let Some(edge) = self.body.edge(*e) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(None);
            };
            for &f in faces {
                let cut = BoolCut::over(curve.clone(), *interval);
                by_face.entry(f).or_default().push(cut);
            }
        }
        // a planar support at a section end, cut from the vertex to the end of the lamina's
        // section on it (where its rail ends), with the rail
        let tol = cx.doc.resolution().approx().mm();
        for &(f, v) in &cut.legs {
            let Some(Surface::Plane(plane)) = body.face(f).map(scx_brep::Face::surface) else {
                return Ok(None);
            };
            let (o, n): (Point3, Vec3) = (plane.frame().origin(), plane.frame().z().into());
            let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
                return Ok(None);
            };
            let mut ends = self.on.iter().filter_map(|(e, lies)| {
                if *lies != Lies::Section(v) {
                    return None;
                }
                let EdgeShape::Curve { curve, interval } = self.body.edge(*e)?.shape() else {
                    return None;
                };
                [interval.min(), interval.max()]
                    .map(|t| curve.point(t))
                    .into_iter()
                    .find(|&q| (q - o).dot(n).abs() <= tol)
            });
            let (Some(to), None) = (ends.next(), ends.next()) else {
                return Ok(None);
            };
            let (Ok(line), Some(over)) =
                (scx_curve::Line::through(at, to), Extent1d::new(0.0, 1.0))
            else {
                return Ok(None);
            };
            let leg = BoolCut::over(Curve::Line(line), over);
            by_face.entry(f).or_default().push(leg);
        }
        // a flat end face last: its cut meets a face's edge where that face's rail does, which is a
        // vertex by then, and may run along the edge from there
        let ends: Vec<FaceId> = if sheet.run_on {
            sheet.flat_ends().collect()
        } else {
            Vec::new()
        };
        // Imprint the rails before the groove. A cut coincident with the
        // rim then has an edge of its own to stop the take-off at.
        let grooves: Vec<corner::Across> = sheet
            .across
            .iter()
            .filter(|c| {
                matches!(
                    body.face(c.wall).map(scx_brep::Face::surface),
                    Some(Surface::Cylinder(_))
                )
            })
            .copied()
            .collect();
        let groove = |f: FaceId| grooves.iter().find(|c| c.wall == f).copied();
        let mut by_face: Vec<(FaceId, Vec<BoolCut>)> = by_face.into_iter().collect();
        by_face.sort_by_key(|(f, _)| (groove(*f).is_some(), ends.contains(f), *f));
        let mut out = body.clone();
        let mut changes: Option<Changes> = Some(cut.changes.clone());
        let mut edges: Vec<EdgeId> = cut.edges.clone();
        let mut chain = chain.to_vec();
        // the body's edges a step's side runs along, each with the pieces it is cut into
        let mut sides: Vec<(EdgeId, Vec<EdgeId>)> = Vec::new();
        for (_, lies) in &self.on {
            if let Lies::Along(e) = *lies
                && !sides.iter().any(|s| s.0 == e)
            {
                let split = cut.changes.edges.split_of(e);
                sides.push((e, split.map_or_else(|| vec![e], |s| s.pieces.clone())));
            }
        }
        for (f, cuts) in by_face {
            cx.stop.check()?;
            if let Some(c) = groove(f)
                && let [one] = cuts.as_slice()
                && let Some(ch) = &changes
                && let Some(rim) = c.on_rim(&out, ch, one, budget, cx)?
            {
                edges.push(rim);
                continue;
            }
            let imprinted = on_balance(
                budget,
                cx,
                |cx| imprint_curves(&out, f, &cuts, cx),
                |r| r.as_ref().map_or(0, |d| d.done.report.work),
            )?;
            let Some(done) = sheet.step(imprinted.map(|d| d.done), cx)? else {
                return Ok(None);
            };
            let ch = &done.changes;
            let pieces = |es: Vec<EdgeId>| -> Vec<EdgeId> {
                es.into_iter()
                    .flat_map(|e| {
                        ch.edges
                            .split_of(e)
                            .map_or_else(|| vec![e], |s| s.pieces.clone())
                    })
                    .collect()
            };
            edges = pieces(edges);
            chain = pieces(chain);
            for (_, at) in &mut sides {
                *at = pieces(core::mem::take(at));
            }
            edges.extend(
                ch.edges
                    .created
                    .iter()
                    .filter(|(_, os)| {
                        os.contains(Origin::Face(f))
                            && !os.iter().any(|o| matches!(o, Origin::Edge(_)))
                    })
                    .map(|(e, _)| *e),
            );
            // the stretches of the face's own edges that a cut runs along stand as its imprint
            budget.charge(edges.len() as u64 + chain.len() as u64)?;
            let mut taken: BTreeSet<EdgeId> = edges.iter().copied().collect();
            for lp in out.face(f).into_iter().flat_map(scx_brep::Face::loops) {
                for u in lp.uses() {
                    budget.charge(1)?;
                    cx.stop.check()?;
                    let e = u.record().edge;
                    let split = ch.edges.split_of(e);
                    for &p in
                        split.map_or_else(|| core::slice::from_ref(&e), |s| s.pieces.as_slice())
                    {
                        let Some(EdgeShape::Curve { curve, interval }) =
                            done.body.edge(p).map(scx_brep::Edge::shape)
                        else {
                            continue;
                        };
                        if taken.contains(&p) {
                            continue;
                        }
                        for c in &cuts {
                            if runs_along((curve, *interval), c, tol, budget, cx)? {
                                taken.insert(p);
                                edges.push(p);
                                break;
                            }
                        }
                    }
                }
            }
            changes = Some(match changes {
                Some(c) => c.then(done.changes, &done.body, |o| o),
                None => done.changes,
            });
            out = done.body;
        }
        // the take-off stops at each step's side: the stretch of the edge between the two
        // rails imprinted on its faces, by the parameter the two share
        for (e, lies) in &self.on {
            let Lies::Along(side) = lies else {
                continue;
            };
            let over = self.body.edge(*e).map(|x| x.shape().clone());
            let Some(EdgeShape::Curve { interval: over, .. }) = over else {
                return Ok(None);
            };
            let of = sides.iter().find(|s| s.0 == *side);
            let within = of.into_iter().flat_map(|s| &s.1).filter(|p| {
                out.edge(**p).is_some_and(|x| match x.shape() {
                    EdgeShape::Curve { interval, .. } => {
                        let within = |a: &Extent1d, t: f64| a.min() < t && t < a.max();
                        within(&over, interval.mid()) || within(interval, over.mid())
                    }
                    EdgeShape::Collapsed => false,
                })
            });
            let before = edges.len();
            edges.extend(within.copied());
            if edges.len() == before {
                return Ok(None);
            }
        }
        Ok(Some(Imprint {
            body: out,
            changes: changes.unwrap_or_default(),
            edges,
            chain,
        }))
    }

    /// The flat face closing the lamina at the section end at `v` (the pin's
    /// `section_end_face`): on the section's plane `c`, bounded by the lamina's section edge
    /// `e` and the two edges of the body's section through `v` from its ends to the vertex
    /// (the section's cut of the supports, [`CreaseSheet::sectioned`], cut at the rails by
    /// the imprint), as one open face whose edges are those curves. `None` where those
    /// edges are not found or the face is not written.
    fn section_face(
        &self,
        imprint: &Imprint,
        e: EdgeId,
        v: VertexId,
        c: Cut,
        doc: scx_brep::Document,
    ) -> Option<Brep> {
        let edge = self.body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let ends = [curve.point(interval.min()), curve.point(interval.max())];
        let b = &imprint.body;
        let at = b.vertex(v)?.point();
        let near = doc.resolution().approx().mm();
        // the edge of the body's section from the vertex to each end of the lamina's
        let leg = |p: Point3| -> Option<RegionEdge> {
            b.vertex(v)?.edges().find_map(|x| {
                if !imprint.edges.contains(&x.id()) {
                    return None;
                }
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    return None;
                };
                let [a, z] = x.ends();
                let other = if a == v { z } else { a };
                if (b.vertex(other)?.point() - p).length() > near {
                    return None;
                }
                Some(RegionEdge {
                    curve: curve.clone(),
                    over: *interval,
                    ends: if a == v { [2, 3] } else { [3, 2] },
                    accuracy: x.accuracy().map(|r| Arc::new(*r)),
                })
            })
        };
        let mut l0 = leg(ends[0])?;
        let mut l1 = leg(ends[1])?;
        // vertices: the lamina edge's start (0), end (1), the vertex (2); each leg's far
        // end is that end of the lamina edge
        let far = |l: &mut RegionEdge, k: usize| {
            for i in &mut l.ends {
                if *i == 3 {
                    *i = k;
                }
            }
        };
        far(&mut l0, 0);
        far(&mut l1, 1);
        let section = RegionEdge {
            curve: curve.clone(),
            over: *interval,
            ends: [0, 1],
            accuracy: edge.accuracy().map(|r| Arc::new(*r)),
        };
        // the loop: start -> end along the section, end -> vertex, vertex -> start
        let sense = |l: &RegionEdge, from: usize| {
            if l.ends[0] == from {
                Sense::Forward
            } else {
                Sense::Reversed
            }
        };
        let uses = vec![
            RegionUse {
                edge: 0,
                sense: Sense::Forward,
                pcurve: None,
                bound: None,
            },
            RegionUse {
                edge: 2,
                sense: sense(&l1, 1),
                pcurve: None,
                bound: None,
            },
            RegionUse {
                edge: 1,
                sense: sense(&l0, 2),
                pcurve: None,
                bound: None,
            },
        ];
        let face = RegionFace {
            surface: section_plane(c)?,
            uses,
        };
        let (made, _) = open_sheet(
            &[ends[0], ends[1], at],
            vec![section, l0, l1],
            vec![face],
            doc,
        )
        .ok()?;
        Some(made)
    }

    /// The first of `sheet`'s chain edges whose round keeps no piece (the pin's
    /// `trim_sheet_into`, step 3): the blend keeps no length of that edge, larger than the
    /// faces allow (`CornersTakeWholeEdge`, `OverflowKeepsNothing`); `None` where every edge
    /// keeps one.
    #[must_use]
    pub fn bare_edge(&self, sheet: &CreaseSheet) -> Option<EdgeId> {
        let Ok(bare) = self.bare_edge_by(sheet, || Ok::<(), core::convert::Infallible>(()));
        bare
    }

    /// [`Self::bare_edge`], `charge` called before each piece and each round is read.
    fn bare_edge_by<E>(
        &self,
        sheet: &CreaseSheet,
        mut charge: impl FnMut() -> Result<(), E>,
    ) -> Result<Option<EdgeId>, E> {
        let mut kept = BTreeSet::new();
        for &(_, i) in &self.of {
            charge()?;
            kept.extend((sheet.faces.get(i).filter(|f| f.step.is_none())).map(SheetFace::edge));
        }
        for e in sheet.rounds().map(SheetFace::edge) {
            charge()?;
            if !kept.contains(&e) {
                return Ok(Some(e));
            }
        }
        Ok(None)
    }
}

/// A body with its supports cut by the sheet's section ends' planes
/// ([`CreaseSheet::sectioned`]).
struct Sectioned {
    body: Brep,
    /// What the cut changed.
    changes: Changes,
    /// The edges the cut made: the section of the supports, which bounds what the round
    /// takes off at a section end.
    edges: Vec<EdgeId>,
    /// Each planar support not cut yet, with its section end's vertex: the imprint cuts it
    /// from the vertex to the lamina's rail ([`Inside::imprinted`]).
    legs: Vec<(FaceId, VertexId)>,
}

/// A body with a lamina's boundary imprinted on it ([`Inside::imprinted`]).
struct Imprint {
    body: Brep,
    /// What the imprints changed.
    changes: Changes,
    /// The edges the imprint made (every piece of them).
    edges: Vec<EdgeId>,
    /// The blended edges (every piece of them).
    chain: Vec<EdgeId>,
}

impl Imprint {
    /// The pieces of a spent wall's floor that lie over its openings: `None` where a point
    /// inside one is not proved in one piece.
    fn openings(&self, spent: &SpentWall, cx: &Cx<'_>) -> Option<Vec<FaceId>> {
        let mut budget = cx.budget();
        let pieces = self
            .changes
            .faces
            .split_of(spent.floor)
            .map_or_else(|| vec![spent.floor], |s| s.pieces.clone());
        let mut over = Vec::new();
        for &p in &spent.openings {
            let mut held = None;
            for &g in &pieces {
                let face = self.body.face(g)?;
                let inv = face
                    .surface()
                    .invert(p, None, None, &mut budget, cx.stop)
                    .ok()?;
                match face.contains_uv(inv.foot().at)? {
                    UvSide::Inside if held.is_none() => held = Some(g),
                    UvSide::Outside => {}
                    _ => return None,
                }
            }
            over.push(held?);
        }
        Some(over)
    }

    /// Step 5: the sheet of the body less the faces round the blended edges, up to the
    /// imprint (the pin's take-off: from the faces of the blended edges, across every edge
    /// that is not the imprint's); `None` where it takes off nothing or every face (the
    /// pin's `TakesOffNothing`, `TakesOffEveryFace`).
    ///
    /// `openings` go with them: the floor's pieces over a wall already taken out.
    fn taken_off(&self, openings: &[FaceId], kept: &[FaceId], cx: &Cx<'_>) -> Option<Brep> {
        let b = &self.body;
        let imprint: BTreeSet<EdgeId> = self.edges.iter().copied().collect();
        let mut gone: BTreeSet<FaceId> = openings.iter().copied().collect();
        let mut front: Vec<FaceId> = gone.iter().copied().collect();
        for &e in &self.chain {
            let beside = b.edge(e)?.fins().map(|fin| fin.face);
            front.extend(beside.filter(|&f| gone.insert(f)));
        }
        while let Some(f) = front.pop() {
            for lp in b.face(f)?.loops() {
                for u in lp.uses() {
                    let e = u.record().edge;
                    if imprint.contains(&e) {
                        continue;
                    }
                    let beside = b.edge(e)?.fins().map(|fin| fin.face);
                    front.extend(beside.filter(|&f| !kept.contains(&f) && gone.insert(f)));
                }
            }
        }
        if gone.is_empty() || gone.len() >= b.faces().count() {
            return None;
        }
        let gone: Vec<FaceId> = gone.into_iter().collect();
        b.without_faces(&gone, cx.doc).ok()
    }
}

/// The body less the round of `asks`' one chain by the pin's crease trim of its sheet
/// (`trim_sheet_into`; row `PF2558`): the sheet traced past its face ([`crease_sheet`]),
/// its pieces in the material kept ([`CreaseSheet::inside`]) and sewn in
/// ([`Inside::sewn_into`]), each kept piece made along its link's edge. `None` where any
/// step is refused or a link keeps no piece (the caller's refusal then stands).
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn sheet_trim(
    body: &Brep,
    asks: &[BlendAsk],
    reads: crate::Reads<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    match crease_sheet(body, asks, reads, tolerance, budget, cx)? {
        Some(sheet) => trimmed_in(body, &sheet, budget, cx),
        None => Ok(None),
    }
}

/// The body less the chamfer of `plan`'s one closed chain where it takes the wall it runs along
/// whole ([`spent_wall`], row `PF5548`), decided from the geometry before anything is built, in
/// every proof mode alike: a foot that only reaches the wall's far edge may leave the wall for
/// one mode's reading and stay on it for the other's. `None` where the wall is not taken whole.
///
/// # Errors
///
/// [`InsertError::Unrolled`] naming the wall and the floor where the sheet is refused; a spent
/// budget or a stop.
// perf: PF5548: a closed convex chamfer along one wall over a plane floor solves one station of
// each run; only where they all reach the floor are the nets made
pub(crate) fn wall_taken_whole(
    body: &Brep,
    plan: &crate::Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    let chord = asks
        .get(planned.ask())
        .is_some_and(|a| a.section == scx_surface::blend::Section::Chord);
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    if !chord || planned.bend() != Bend::Convex || !planned.chain().is_closed() {
        return Ok(None);
    }
    let Some([wall, floor]) = spent_wall::reaches_floor(body, trace, budget, cx)? else {
        return Ok(None);
    };
    // a chamfer whose faces are straight lines turned about its rim's axis (a low boss's) is a
    // cone, however many edges the rim is in, and keeps that closed form: a sampled sheet is for
    // a chamfer that has none (row PF8635)
    let tol = cx.doc.resolution().approx().mm();
    let mut turned = true;
    for r in trace.runs() {
        let [lo, hi] = crate::trace::station_span(r);
        turned = turned
            && match crate::meridian::section(r.blend(), 0.5 * (lo + hi), tol, budget, cx.stop) {
                Ok(s) => s.is_some(),
                Err(crate::TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
                Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
                Err(e) => {
                    unbuilt(e, r.lead())?;
                    false
                }
            };
    }
    if turned {
        return Ok(None);
    }
    let tolerance = cx.doc.resolution().approx();
    let reads = plan.reads(cx.settings.proofs);
    let Some(sheet) = crease_sheet(body, asks, reads, tolerance, budget, cx)? else {
        return Ok(None);
    };
    if sheet.spent.is_none() {
        return Ok(None);
    }
    let Some(first) = sheet.faces.first() else {
        return Ok(None);
    };
    let refused = InsertError::Unrolled {
        overflow: Box::new(crate::Overflow::Off {
            chain: 0,
            edge: first.edge,
            face: wall,
        }),
        why: crate::RollWhy::RunsOff {
            face: wall,
            at: None,
            onto: Some(floor),
        },
    };
    trimmed_in(body, &sheet, budget, cx)?
        .map(Some)
        .ok_or(refused)
}

/// `body` with `sheet`'s pieces in its material sewn in, a ring's steps merged into their walls
/// ([`steps_merged`]); `None` where a step is refused. All of it on `budget`.
fn trimmed_in(
    body: &Brep,
    sheet: &CreaseSheet,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    let Some(inside) = sheet.inside_on(body, budget, cx)? else {
        return Ok(None);
    };
    let stop = cx.stop;
    if (inside.bare_edge_by(sheet, || step(budget, stop))?).is_some() {
        return Ok(None);
    }
    let Some(sewn) = inside.sewn_into(sheet, body, budget, cx)? else {
        return Ok(None);
    };
    let Some((done, changes)) = steps_merged(sewn, sheet, budget, cx)? else {
        return Ok(None);
    };
    let mut made = Vec::new();
    for (f, edge, i) in made_of(&sheet.faces, &changes.faces.created, budget, stop)? {
        let (Some(s), Some(blend)) = (sheet.faces.get(i), sheet.blends.get(i)) else {
            return Ok(None);
        };
        made.push(MadeFace {
            wedge: None,
            face: f,
            edge,
            chain: s.chain,
            ask: s.ask,
            blend: MadeBlend::Rolled(blend.clone()),
        });
    }
    if made.is_empty() {
        return Ok(None);
    }
    let Some((done, gap)) = within_trim(done, &made, budget, cx)? else {
        return Ok(None);
    };
    // a wall taken whole ends the sheet at the row that may stand still: a sheet that turns back
    // there is no face
    if sheet.spent.is_some() && made.iter().any(|m| folded(&done, m.face)) {
        return Ok(None);
    }
    let Some(done) = recorded_sampled(done, sheet, &made, gap, cx)? else {
        return Ok(None);
    };
    Ok(Some((done, changes, made, Vec::new())))
}

/// Each of the faces `created` along an edge a round of `faces` is of, with that edge and the place of the
/// first such round: whose piece it is. A step a sheet face, a face made and an origin of it.
///
/// # Errors
///
/// A spent budget or a stop.
fn made_of(
    faces: &[SheetFace],
    created: &[(FaceId, Origins)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, EdgeId, usize)>, InsertError> {
    let mut first: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, s) in faces.iter().enumerate() {
        step(budget, stop)?;
        if s.step.is_none() {
            first.entry(s.edge).or_insert(i);
        }
    }
    let mut made = Vec::new();
    for (f, origins) in created {
        step(budget, stop)?;
        for o in origins {
            step(budget, stop)?;
            if let Origin::Edge(e) = *o {
                made.extend(first.get(&e).map(|&i| (*f, e, i)));
                break;
            }
        }
    }
    Ok(made)
}

/// Whether the sampled held chamfer of `body`'s face `f` turns back somewhere over the part of
/// its section it is stored over ([`scx_surface::BlendSurface::turns_nowhere`], row `PF5548`).
fn folded(body: &Brep, f: FaceId) -> bool {
    let Some(Surface::Procedural(p)) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    match p.definition() {
        Definition::Blend(b) if b.base().owed() == Some(Owed::ChamferAlong) => {
            b.turns_nowhere() == Some(false)
        }
        _ => false,
    }
}

/// `done` with each step of `sheet` merged into its wall: the two are one surface, the wall's as
/// it was run on for the step, so nothing is moved or proved. `None` unless every piece of a step
/// ends in one face with its own wall ([`with_their_walls`]).
///
/// # Errors
///
/// A spent budget or a stop.
fn steps_merged(
    sewn: Sewn,
    sheet: &CreaseSheet,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let Sewn {
        body,
        changes,
        steps,
    } = sewn;
    if steps.is_empty() {
        return Ok(Some((body, changes)));
    }
    // each step's piece with what is left of its wall itself, which the imprint may have made anew
    let of_wall = |w: FaceId| -> Vec<FaceId> {
        let split = changes.faces.split_of(w);
        (changes.faces.created.iter())
            .filter(|(_, os)| os.iter().any(|o| *o == Origin::Face(w)))
            .map(|(f, _)| *f)
            .chain(split.map_or_else(|| vec![w], |s| s.pieces.clone()))
            .filter(|f| body.face(*f).is_some() && !steps.iter().any(|(s, _)| s == f))
            .collect()
    };
    let steps: Vec<(FaceId, Vec<FaceId>)> = steps.iter().map(|&(f, w)| (f, of_wall(w))).collect();
    let mut faces: Vec<FaceId> = (steps.iter())
        .flat_map(|(f, wall)| wall.iter().copied().chain([*f]))
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let merged = on_balance(
        budget,
        cx,
        |cx| scx_stitch::merge_faces(&body, &faces, cx),
        |r| r.as_ref().map_or(0, |m| m.done.report.work),
    )?;
    let Some(merged) = sheet.step(merged.map(|m| m.done), cx)? else {
        return Ok(None);
    };
    if !with_their_walls(&steps, &merged.changes.faces.merged) {
        return Ok(None);
    }
    let changes = changes.then(merged.changes, &merged.body, |o| o);
    let Some((body, joined)) = rails_joined(&merged.body, sheet, &faces, budget, cx)? else {
        return Ok(None);
    };
    let changes = changes.then(joined, &body, |o| o);
    Ok(Some((body, changes)))
}

/// Whether every step's piece is one face with some of its own wall after the merges `merged`:
/// `steps` holds each piece with the faces of its wall. By which face took in which, not by how
/// many are left: two pieces of a wall joined elsewhere say nothing of a step left alone.
fn with_their_walls(steps: &[(FaceId, Vec<FaceId>)], merged: &[Merge<FaceId>]) -> bool {
    let now = |f: FaceId| {
        (merged.iter())
            .find(|m| m.absorbed.contains(&f))
            .map_or(f, |m| m.survivor)
    };
    (steps.iter()).all(|(piece, wall)| wall.iter().any(|&w| now(w) == now(*piece)))
}

/// `body` with each rail that ran on over a step ([`Step::rail`]) one edge again, where the edge
/// it was cut at is gone with the merge into the walls `walls`: every piece of it takes the
/// rail's own pcurve on the wall, its gap proved within the tolerance, and the pieces, now one
/// curve in space and on both faces, are joined ([`scx_brep::Draft::join_edges_at`]). A vertex
/// another edge ends at stays. `None` where a gap is not proved.
///
/// # Errors
///
/// A spent budget or a stop.
fn rails_joined(
    body: &Brep,
    sheet: &CreaseSheet,
    walls: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut draft = body.edit();
    let mut ends: Vec<VertexId> = Vec::new();
    for &f in walls {
        let Some(wall) = body.face(f) else {
            continue;
        };
        let surface = wall.surface();
        for (l, lp) in wall.record().loops.iter().enumerate() {
            for (k, u) in lp.uses.iter().enumerate() {
                let Some(edge) = body.edge(u.edge) else {
                    return Ok(None);
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let of = (sheet.faces.iter())
                    .filter_map(|s| s.step.as_ref())
                    .find(|s| s.rail.0 == *curve);
                let Some(Step { rail: (_, pc), .. }) = of else {
                    continue;
                };
                let on = [(surface, pc)];
                let bound =
                    match crate::geom::on_surfaces(&on, curve, *interval, tol, budget, cx.stop) {
                        Ok(Some(b)) => b,
                        Ok(None) => return Ok(None),
                        Err(e) => return no_geometry(e).map(|()| None),
                    };
                let to = draft
                    .face_mut(f)
                    .and_then(|r| r.loops.get_mut(l)?.uses.get_mut(k));
                let Some(to) = to else {
                    return Ok(None);
                };
                to.geom = scx_brep::UseGeom::Pcurve {
                    curve: pc.clone(),
                    interval: *interval,
                };
                to.bound = Some(bound);
                ends.extend(edge.ends());
            }
        }
    }
    ends.sort_unstable();
    let between = ends
        .windows(2)
        .filter(|w| matches!(w, [a, b] if a == b))
        .filter_map(|w| w.first().copied());
    for v in between {
        if body.vertex(v).is_some_and(|x| x.edges().count() == 2) {
            // refused, the draft stands with the rail in two pieces, as sound
            let _kept = draft.join_edges_at(v, &BTreeSet::new(), cx.doc);
        }
    }
    Ok(draft.finish(cx.doc).ok())
}

/// `body` with each of the trim's faces `made` on its blend over the part of the section its
/// region holds (row PF6214, [`scx_surface::BlendSurface::over_v`]): a sheet face cut across its section
/// (the bottom of a wall a chamfer runs past) carries no support past its cut, where the
/// section run on may fold back on itself (a held foot that turns back under the bottom).
/// The net is restricted on the same parameters, so the face's pcurves, edges and seam
/// mates stand as they are; a face whose region spans its section keeps its surface. With it
/// the most a restriction's rounding moves a net by. `None` where a face's region has no enclosure or the restriction is refused.
fn within_trim(
    body: Brep,
    made: &[MadeFace],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, f64)>, InsertError> {
    let mut over = Vec::new();
    let mut gap = 0.0_f64;
    for m in made {
        cx.stop.check()?;
        let Some(face) = body.face(m.face) else {
            return Ok(None);
        };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let have = b.net().domain().y_interval();
        crate::flat::pay_boundary(face, budget, cx.stop)?;
        let Some(v) = face
            .uv_enclosure()
            .and_then(|e| e.y_interval().intersect(have))
        else {
            return Ok(None);
        };
        if v.min() == have.min() && v.max() == have.max() {
            continue;
        }
        // the net cut, held against the whole, and both once more below
        let size = b.net().points().points().len() as u64;
        crate::flat::pay(size.saturating_mul(5), budget, cx.stop)?;
        let Ok(s) = b.over_v(v) else {
            return Ok(None);
        };
        // a net read backwards is cut from its other end: its weights may round another way, and then
        // it is no slice bit for bit, but as near one as this bound says
        let (whole, part) = (b.net(), s.net());
        let moved = match whole.slice_gap(part) {
            Some((_, gap)) => Some(gap),
            None => match whole.apart_over_paid(part, part.domain(), budget, cx.stop) {
                Ok(gap) => gap,
                Err(NurbsSurfaceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
                Err(NurbsSurfaceError::Stopped(_)) => return Err(InsertError::Stopped),
                Err(_) => None,
            },
        };
        let Some(moved) = moved else {
            return Ok(None);
        };
        gap = gap.max(moved);
        let Ok(q) = Procedural::new(Definition::Blend(s)) else {
            return Ok(None);
        };
        over.push((m.face, Surface::Procedural(Arc::new(q))));
    }
    if over.is_empty() {
        return Ok(Some((body, gap)));
    }
    let mut draft = body.edit();
    for (f, surface) in over {
        let Some(rec) = draft.face_mut(f) else {
            return Ok(None);
        };
        rec.surface = surface;
    }
    let Ok((out, _)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some((out, gap)))
}

/// `body` with every edge of the trim's faces `made` recorded sampled where a sheet face of
/// theirs is the blend's sampled net ([`SheetFace::owed`], row `PF5366`): owed that proof, at
/// the larger of the edge's own accuracy and the net's sampled distance with the rounding `gap`
/// of its restriction (as a run's sampled
/// net records its faces). `body` as it is where every net is certified; `None` where the
/// edit is refused.
fn recorded_sampled(
    body: Brep,
    sheet: &CreaseSheet,
    made: &[MadeFace],
    gap: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let mut rests = None;
    let mut far = 0.0_f64;
    let along: BTreeSet<EdgeId> = made.iter().map(|m| m.edge).collect();
    for s in sheet.rounds().filter(|s| along.contains(&s.edge)) {
        cx.stop.check()?;
        if let Some(b) = s.basis {
            rests = Some(b);
            far = far.max(s.bound + gap);
        }
    }
    let Some(basis) = rests else {
        return Ok(Some(body));
    };
    record_sampled(&body, basis, far, made, cx)
}

/// `body` with every edge of the faces `made` recorded `basis`, at the larger of the edge's own
/// accuracy and `far`, the net's sampled distance; `None` where the edit is refused.
pub(crate) fn record_sampled(
    body: &Brep,
    basis: Basis,
    far: f64,
    made: &[MadeFace],
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(acc) = Accuracy::new(Length::from_mm(far.max(f64::EPSILON))) else {
        return Ok(None);
    };
    let mut edges: Vec<EdgeId> = Vec::new();
    for m in made {
        cx.stop.check()?;
        if let Some(face) = body.face(m.face) {
            for lp in face.loops() {
                edges.extend(lp.uses().map(|u| u.record().edge));
            }
        }
    }
    edges.sort_unstable();
    edges.dedup();
    let mut draft = body.edit();
    for e in &edges {
        if let Some(g) = draft.edge_mut(*e) {
            let acc = match g.accuracy.as_deref() {
                Some(r) if r.acc.length().mm() > acc.length().mm() => r.acc,
                _ => acc,
            };
            scx_brep::op::rewrite(&mut g.accuracy, Some(Arc::new(Recorded { acc, basis })));
        }
    }
    let Ok((out, _)) = draft.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(out))
}

/// The sheet of `asks`' one chain on `body`, traced past its face
/// ([`crate::plan::plan_past`]) within `tolerance` (the module docs); `None` where the sheet
/// is refused.
///
/// # Errors
///
/// A spent budget or a stop.
pub fn crease_sheet(
    body: &Brep,
    asks: &[BlendAsk],
    reads: crate::Reads<'_>,
    tolerance: Length,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    match planned_past(body, asks, reads, tolerance, budget, cx)? {
        Some(plan) => sheet_of(body, &plan, [None; 2], budget, cx),
        None => Ok(None),
    }
}

/// The chains of `asks` traced on past their faces; `None` where the plan is refused.
fn planned_past(
    body: &Brep,
    asks: &[BlendAsk],
    reads: crate::Reads<'_>,
    tolerance: Length,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<crate::Plan>, InsertError> {
    let asks = &*crate::touching::as_balls(asks, budget, cx.stop)?;
    let end_at = crate::ends::in_order(reads.end_at, budget, cx.stop)?;
    let reads = crate::Reads {
        end_at: &end_at,
        ..reads
    };
    match crate::plan::plan_past(body, asks, tolerance, budget, cx.stop, reads, cx.promotes()) {
        Ok(p) => Ok(Some(p)),
        Err(e) if crate::opposite::refuses(e.kind()) => Ok(None),
        Err(e) => Err(InsertError::Plan(e)),
    }
}

/// That an inversion failed with `e`: no foot, unless it was stopped, had no budget left or went wrong.
///
/// # Errors
///
/// Those three, as they are.
fn no_foot(e: SurfaceError) -> Result<(), InsertError> {
    match e {
        SurfaceError::Exhausted(x) => Err(x.into()),
        SurfaceError::Stopped => Err(InsertError::Stopped),
        e if e.kind() == ErrorKind::Defect => Err(InsertError::Foot(crate::Unread::Surface(e))),
        _ => Ok(()),
    }
}

/// That a reading of the sheet's own geometry, of a plan's one chain, failed with `cause`: none, as
/// [`no_foot`].
///
/// # Errors
///
/// A stop, a spent budget and a defect, as they are.
fn no_geometry(cause: GeomError) -> Result<(), InsertError> {
    match cause {
        GeomError::Exhausted(x) => Err(x.into()),
        GeomError::Stopped => Err(InsertError::Stopped),
        cause if cause.kind() == ErrorKind::Defect => Err(InsertError::Geom { chain: 0, cause }),
        _ => Ok(()),
    }
}

/// That a reading or a making of a piece along `edge` failed with `why`, no stop and no spent budget of the
/// caller's, which the match at hand has answered: not built, unless it went wrong. A search that came
/// to the end of its own steps is geometry not built.
///
/// # Errors
///
/// A defect ([`InsertError::RunOutDefect`]).
fn unbuilt(why: impl Into<RunOutWhy>, edge: EdgeId) -> Result<(), InsertError> {
    let cause: RunOutWhy = why.into();
    if cause.kind() != ErrorKind::Defect {
        return Ok(());
    }
    Err(InsertError::RunOutDefect {
        edge,
        cause: Box::new(cause),
    })
}

/// One piece placed: its net as a surface, the net's parameters at its ends, its record.
struct Placed {
    surface: Surface,
    /// The net's `u` at the piece's start and end in chain order.
    u: [f64; 2],
    /// The net's `v` sides.
    v: [f64; 2],
    edge: EdgeId,
    faces: [FaceId; 2],
    over: [f64; 2],
    bound: f64,
    owed: Option<Owed>,
    blend: Blend,
    /// Where it ends on the floor over a wall its chain takes whole (row `PF5548`).
    floor: Option<PlacedFoot>,
}

/// A [`Placed`]'s foot on the floor.
struct PlacedFoot {
    /// The net's `v` side it is on, 0 or 1.
    side: usize,
    /// The net's `v` there at the piece's start and end in chain order.
    at: [f64; 2],
    /// The foot rail; `None` where it is the net's own row.
    rail: Option<EvenRail>,
}

impl Placed {
    /// The net's `v` at the two rails, at the piece's start (0) or end (1) in chain order.
    fn across(&self, end: usize) -> [f64; 2] {
        let mut v = self.v;
        if let Some(f) = &self.floor
            && let (Some(v), Some(&at)) = (v.get_mut(f.side), f.at.get(end))
        {
            *v = at;
        }
        v
    }

    /// This piece of a held chamfer's sampled net with the rows its face ends at kept from
    /// turning back ([`BlendSurface::kept_forward`], row `PF5548`), before anything is written on
    /// it: its rails, or on the side of `foot` the row at which it meets the floor. Its distance
    /// from its blend stays within `tol`.
    fn forward(mut self, foot: Option<&FloorFoot>, tol: f64) -> Self {
        if self.owed != Some(Owed::ChamferAlong) {
            return self;
        }
        let side = foot.map_or(0, |f| f.side);
        // the other rail first: it is held while the foot's row is written
        for (side, foot) in [(1 - side, None), (side, foot)] {
            let Surface::Procedural(p) = &self.surface else {
                return self;
            };
            let Definition::Blend(b) = p.definition() else {
                return self;
            };
            let part = match foot {
                Some(f) => spent_wall::least_part(b.net(), side, f, self.bound),
                None => Some(0.0),
            };
            let Some(Ok(Some(kept))) = part.map(|part| b.kept_forward(side, part, tol)) else {
                continue;
            };
            let Some(bound) = kept.base().sampled() else {
                continue;
            };
            if let Ok(q) = Procedural::new(Definition::Blend(kept)) {
                self.surface = Surface::Procedural(Arc::new(q));
                self.bound = bound;
            }
        }
        self
    }

    /// This piece ended on the floor at `foot`; `None` where its rail there is not proved.
    fn ended(
        mut self,
        foot: FloorFoot,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Self>, InsertError> {
        let side = foot.side;
        let (Some(&v), Some(&from)) = (self.v.get(side), self.v.get(1 - side)) else {
            return Ok(None);
        };
        if foot.along {
            let (at, rail) = ([v; 2], None);
            self.floor = Some(PlacedFoot { side, at, rail });
            return Ok(Some(self));
        }
        let Surface::Procedural(net) = &self.surface else {
            return Ok(None);
        };
        let Some(over) = Extent1d::new(self.u[0].min(self.u[1]), self.u[0].max(self.u[1])) else {
            return Ok(None);
        };
        let (Ok(row), Ok(far)) = (
            net.net().iso(ParamAxis::V, from),
            net.net().iso(ParamAxis::V, v),
        ) else {
            return Ok(None);
        };
        let made = even_rail::floor_rail(
            [&row, &far],
            &self.surface,
            [from, v],
            (foot.o, foot.n),
            over,
            budget,
            cx,
        )?;
        let Some((rail, [a, b])) = made else {
            return Ok(None);
        };
        let at = if self.u[0] <= self.u[1] {
            [a, b]
        } else {
            [b, a]
        };
        let rail = Some(rail);
        self.floor = Some(PlacedFoot { side, at, rail });
        Ok(Some(self))
    }
}

/// Whether `run` of `trace`, its pieces placed as `these`, may run off a face it is traced past
/// onto another that continues it smoothly, one no link of the chain runs along (a link's own
/// face is that link's to follow): there the foot rolls on onto that face, which the sheet on the
/// first face's surface, run on past it, does not follow (row PF8635: a hole's rim in the flat of
/// a plate, its chamfer 12 past the flat onto the round beside it, came out the cone of the flat
/// run on, 125 of 19072 too large). An edge proved farther from the run's edge than the feet
/// reach ([`reach_of_feet`]) is no exit; any other that is smooth, or is not read, may be. That
/// is a sample, not a proof: an edge is read at five places, and one smooth only between them is
/// taken for a crease, so an exit there is not seen and the sheet is run on past it.
fn may_leave_smoothly(
    body: &Brep,
    trace: &crate::Trace,
    run: &crate::Run,
    these: &[Placed],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    if run.past() == [false; 2] {
        return Ok(false);
    }
    // no sheet is made over a pair a seam parts ([`sheet_of`])
    let Some(edge) = run.pieces().single() else {
        return Ok(true);
    };
    let rim = body.edge(edge).map(scx_brep::Edge::shape);
    let Some(EdgeShape::Curve {
        curve: rim,
        interval: over,
    }) = rim
    else {
        return Ok(true);
    };
    let Some(reach) = reach_of_feet(body, edge, these, budget, cx)? else {
        return Ok(true);
    };
    let in_chain = |g: FaceId| trace.runs().iter().any(|r| r.faces().contains(&g));
    let scale = run.blend().size().length().mm();
    for (&f, past) in run.faces().iter().zip(run.past()) {
        if !past {
            continue;
        }
        let edges = (body.face(f).into_iter())
            .flat_map(scx_brep::Face::loops)
            .flat_map(|lp| lp.uses().map(|u| u.record().edge));
        for e in edges {
            let Some(edge) = body.edge(e) else {
                return Ok(true);
            };
            // the face's own seam leads back to it
            if edge.fins().all(|fin| in_chain(fin.face)) {
                continue;
            }
            // a collapsed edge is a point, which no foot runs off over
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            cx.stop.check()?;
            budget.charge(1)?;
            if matches!(
                rim.proved_apart(*over, curve, *interval, reach, cx.stop),
                Ok(true)
            ) {
                continue;
            }
            for k in [0.125, 0.3, 0.5, 0.7, 0.875] {
                let t = interval.min() + k * interval.length();
                let sharp = crate::chain::read(body, e, t, budget, cx.stop)
                    .and_then(|r| crate::chain::decide_sides(body, e, &r, scale));
                match sharp {
                    Ok(_) => {}
                    Err(crate::TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
                    Err(why) => {
                        unbuilt(why, e)?;
                        return Ok(true);
                    }
                }
            }
        }
    }
    Ok(false)
}

/// No less than any foot of the pieces `these` stands from the edge `rim`: each foot lies in the
/// hull of the neighbouring points of its net's row, so it is no farther than the farthest of
/// them from the edge and the widest such hull. `None` where a row is not read or a weight is
/// not positive.
fn reach_of_feet(
    body: &Brep,
    rim: EdgeId,
    these: &[Placed],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Length>, InsertError> {
    let mut reach = 0.0_f64;
    for p in these {
        let Surface::Procedural(net) = &p.surface else {
            return Ok(None);
        };
        for v in p.v {
            let Ok(row) = net.net().iso(ParamAxis::V, v) else {
                return Ok(None);
            };
            if row.weights().is_some_and(|w| w.iter().any(|w| *w <= 0.0)) {
                return Ok(None);
            }
            let points: Vec<Point3> = row
                .points()
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect();
            let (mut far, mut wide) = (0.0_f64, 0.0_f64);
            for (i, a) in points.iter().enumerate() {
                match scx_bodyq::edge_distance(body, rim, *a, budget, cx.stop) {
                    Ok(d) => far = far.max(d.mm()),
                    Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                        return Err(InsertError::Exhausted(Exhausted { limit }));
                    }
                    Err(scx_bodyq::BodyqError::Cancelled) => return Err(InsertError::Stopped),
                    Err(e) => {
                        unbuilt(e, rim)?;
                        return Ok(None);
                    }
                }
                for b in points.iter().skip(i + 1).take(row.degree()) {
                    wide = wide.max(a.distance(*b));
                }
            }
            reach = reach.max(far + wide + p.bound);
        }
    }
    Ok(reach.is_finite().then(|| Length::from_mm(reach)))
}

/// Whether the refused rail crosses the corner this trim takes (#2399).
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn crosses_corner(
    body: &Brep,
    edge: EdgeId,
    leave: &crate::Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    Ok(corner::across(body, edge, leave, budget, stop)?.is_some())
}

/// The sheet of `plan`'s one chain (the module docs), its first and last run taken to the
/// parameters `past` where they are given.
pub(crate) fn sheet_of(
    body: &Brep,
    plan: &crate::Plan,
    past: [Option<f64>; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let [planned] = plan.chains() else {
        return Ok(None);
    };
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    // each link's one edge, where its sections and end planes are read (row PF7118)
    if planned.chain().one_edge_each().is_err() {
        return Ok(None);
    }
    // each run's pieces, in chain order
    let mut placed: Vec<Placed> = Vec::new();
    let mut across = Vec::new();
    let count = planned.chain().links().len();
    for (k, link) in planned.chain().links().iter().enumerate() {
        let Some(run) = trace.runs().iter().find(|r| link.pieces().same(r.pieces())) else {
            return Ok(None);
        };
        let [mut lo, mut hi] = match crate::trace::station_reach(body, run) {
            Ok(over) => over,
            Err(crate::TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
            Err(e) => {
                unbuilt(e, run.lead())?;
                return Ok(None);
            }
        };
        let [start, end] = [
            past[0].filter(|_| k == 0),
            past[1].filter(|_| k + 1 == count),
        ];
        let (below, above) = if link.is_forward() {
            (start, end)
        } else {
            (end, start)
        };
        lo = below.unwrap_or(lo);
        hi = above.unwrap_or(hi);
        #[allow(clippy::cast_precision_loss)]
        let ts: Vec<f64> = (0..=START)
            .map(|i| lo + (hi - lo) * (i as f64) / (START as f64))
            .collect();
        let mut pieces = match crate::trace::pieces(
            body,
            run,
            [lo, hi],
            &ts,
            tol,
            &mut crate::trace::FeetFound::default(),
            budget,
            cx.stop,
        ) {
            Ok(Some(p)) => p,
            Err(crate::TraceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(crate::TraceError::Stopped) => return Err(InsertError::Stopped),
            Ok(None) => return Ok(None),
            Err(e) => {
                unbuilt(e, run.lead())?;
                return Ok(None);
            }
        };
        let extended = if let [piece] = pieces.as_mut_slice()
            && piece.own
            && past == [None; 2]
        {
            let corners = corner::at_ends(body, plan, run, budget, cx.stop)?;
            across.extend(corners.iter().map(|(c, ..)| *c));
            corner::run_on(body, run, &corners, piece, tol, budget, cx.stop)?
        } else {
            None
        };
        let run = extended.as_ref().unwrap_or(run);
        let mut these = Vec::with_capacity(pieces.len());
        let zone = cx.doc.resolution().zone().mm();
        let Some(EdgeShape::Curve { curve: spine, .. }) =
            body.edge(run.lead()).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        for mut p in pieces {
            if past != [None; 2] && !p.own {
                p.blend = p.on_its_rails();
            }
            // a piece whose stretch of the spine (the link's edge) is one place, within the
            // zone (a support swap at the run's reach, within rounding of it: the next link's
            // run carries on from there), makes no face. A closed edge's whole turn ends where
            // it starts and is no such piece: its middle stands off (row PF8635)
            let [a, b] = p.over;
            let from = spine.point(a);
            let near = |t: f64| (spine.point(t) - from).length() <= zone;
            if near(b) && near(0.5 * (a + b)) {
                continue;
            }
            let mut one = place(&p, run, (link.is_forward(), None), tol, budget, cx)?;
            // run on past an end face over a spline, no net of it certified within the
            // tolerance: the sampled one, recorded as owing that (#2724)
            let net = |f: FaceId| {
                let of = body.face(f).map(scx_brep::Face::surface);
                matches!(of, Some(Surface::Nurbs(_)))
            };
            if one.is_none() && past != [None; 2] && p.faces.into_iter().any(net) {
                let sampled = Some(Owed::TraceAtSeam);
                one = place(&p, run, (link.is_forward(), sampled), tol, budget, cx)?;
            }
            let Some(one) = one else {
                return Ok(None);
            };
            these.push(one);
        }
        if may_leave_smoothly(body, trace, run, &these, budget, cx)? {
            return Ok(None);
        }
        if !link.is_forward() {
            these.reverse();
        }
        placed.extend(these);
    }
    // a closed chain's sheet is a ring: its last piece ends on its first piece's start
    // section, and it has no ends to cut (row PF5366)
    let closed = planned.chain().is_closed();
    // a wall the chain takes whole: its far edge bounds nothing more, and each piece ends
    // where it meets the floor (row PF5548)
    let mut spent = None;
    if closed && let Some((s, sides)) = spent_wall::spent_wall(body, &placed, budget, cx)? {
        let mut on = Vec::with_capacity(placed.len());
        for (p, foot) in placed.into_iter().zip(sides) {
            let Some(p) = p.forward(Some(&foot), tol).ended(foot, budget, cx)? else {
                return Ok(None);
            };
            on.push(p);
        }
        placed = on;
        spent = Some(s);
    } else {
        placed = placed.into_iter().map(|p| p.forward(None, tol)).collect();
    }
    // the sheet's sections at the chain's two ends, and its middle
    let section = |p: &Placed, end: usize| {
        let [a, b] = p.across(end);
        let u = p.u.get(end).copied().unwrap_or(f64::NAN);
        [a, b].map(|v| p.surface.point(Point2::new(u, v)))
    };
    // a sheet run on past an end has more of its pieces there: its middle is the piece at the
    // middle link's own middle, and its kept side that point's
    let on_link = (past != [None; 2])
        .then(|| {
            let e = planned.chain().links().get(count / 2)?.lead();
            let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
                return None;
            };
            let t = interval.mid();
            let holds = |p: &Placed| p.edge == e && p.over[0] <= t && t <= p.over[1];
            Some((placed.iter().position(holds)?, curve.point(t)))
        })
        .flatten();
    let middle = on_link.map_or(placed.len() / 2, |(i, _)| i);
    let (Some(p0), Some(p1), Some(pm)) = (placed.first(), placed.last(), placed.get(middle)) else {
        return Ok(None);
    };
    let reaches = [section(p0, 0), section(p1, 1)];
    let [v0, v1] = [0, 1].map(|end| {
        let [a, b] = pm.across(end);
        f64::midpoint(a, b)
    });
    let mid_uv = Point2::new(f64::midpoint(pm.u[0], pm.u[1]), f64::midpoint(v0, v1));
    let Some(mut sheet) = written(placed, planned.bend(), closed, tol, budget, cx)? else {
        return Ok(None);
    };
    for s in &mut sheet.faces {
        s.ask = planned.ask();
    }
    sheet.spent = spent;
    sheet.run_on = past != [None; 2];
    if closed {
        if sheet.spent.is_none() {
            let chain: Vec<EdgeId> = sheet.faces.iter().map(SheetFace::edge).collect();
            sheet.filled = spent_wall::floor_filled(body, &chain, budget, cx)?;
        }
        return Ok(Some(sheet));
    }
    // each end of the chain's end face and its plane, kept toward the sheet's middle
    let links = planned.chain().links();
    let (Some(first), Some(last)) = (links.first(), links.last()) else {
        return Ok(None);
    };
    let end_of = |l: &crate::chain::Link, start: bool| {
        body.edge(l.lead()).map(|x| {
            let [a, b] = x.ends();
            if start == l.is_forward() { a } else { b }
        })
    };
    let (Some(v0), Some(v1)) = (end_of(first, true), end_of(last, false)) else {
        return Ok(None);
    };
    let mut chain_faces: Vec<FaceId> = Vec::new();
    for l in links {
        if let Some(x) = body.edge(l.lead()) {
            chain_faces.extend(x.fins().map(|f| f.face));
        }
    }
    for r in trace.runs() {
        chain_faces.extend(r.faces());
    }
    sheet.middle = sheet.faces.get(middle).map(|f| (f.face, mid_uv));
    let inner = || {
        let f = sheet.faces.get(middle)?;
        sheet.body.face(f.face)?.inner_point()
    };
    let Some(keep) = on_link.map(|(_, p)| p).or_else(inner) else {
        return Ok(None);
    };
    // one length for both ends: one face may bound the two
    let reach = [v0, v1]
        .into_iter()
        .zip(reaches)
        .filter_map(|(v, at)| Some((body.vertex(v)?.point(), at)))
        .flat_map(|(o, at)| at.map(|q| (q - o).length()))
        .fold(0.0, f64::max);
    for (v, link) in [(v0, first), (v1, last)] {
        // where the chain's edge runs on tangentially into an edge not asked, the pin's
        // section end (WR-674): cut by the section through the vertex, square to the edge
        if let Some(crate::CornerKind::End(crate::EndKind::AtSmooth { .. })) =
            plan.corner(v).map(crate::Corner::kind)
        {
            let Some(cut) = section_at(body, link.lead(), v, keep) else {
                return Ok(None);
            };
            sheet.ends.push((EndBy::Section(v), cut));
            continue;
        }
        // a sheet run on past its end faces is cut by the plane of a spline that is one too
        let at = if sheet.run_on {
            match crate::crease_trim::end_face(body, v, &chain_faces) {
                Some(g) => cut_seam::proved_cut(body, g, keep, budget, cx)?.map(|cut| (g, cut)),
                None => None,
            }
        } else {
            crate::crease_trim::end_face_plane(body, v, &chain_faces, keep)
        };
        if let Some((g, cut)) = at {
            sheet.ends.push((EndBy::Face(g), cut));
            continue;
        }
        let Some(end) = CurvedEnd::at(body, v, &chain_faces, reach) else {
            return Ok(None);
        };
        if sheet.curved.iter().all(|c| c.face != end.face) {
            sheet.curved.push(end);
        }
    }
    let bounds = |c: &corner::Across| {
        sheet.ends.iter().any(|(by, _)| *by == EndBy::Face(c.plane))
            && c.opposite
                .is_none_or(|g| sheet.curved.iter().any(|end| end.face == g))
    };
    if across.iter().all(bounds) {
        sheet.across = across;
    }
    Ok(Some(sheet))
}

/// The section of the chain's edge `e` at its end vertex `v`: the plane through the vertex
/// square to the edge's tangent there, its normal turned toward `keep` (the pin's
/// `fillet_cliff_overflow::section_end`); `None` where the edge has no tangent there.
fn section_at(body: &Brep, e: EdgeId, v: VertexId, keep: Point3) -> Option<Cut> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at = body.vertex(v)?.point();
    let [a, _] = edge.ends();
    let (t, side) = if a == v {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let mut normal: Vec3 = curve.tangent_dir(t, side)?.into();
    if (keep - at).dot(normal) < 0.0 {
        normal *= -1.0;
    }
    Some(Cut { at, normal })
}

/// Whether the face `g` of `body`, at a section end's vertex, is proved to lie past the
/// section `cut` (row PF2662): its box, shrunk by what it was grown by
/// ([`crate::room::shrunk_span`]), reaches no further onto the kept side of the plane than
/// the face's coincidence with it ([`coincident`] of the body's resolution and the face's
/// accuracy). The sheet's kept pieces lie on that side (the pieces past the plane are
/// dropped), so the face meets them only on the plane: at the sheet's section there, which
/// bounds the sheet. Holding the face out of the walls then misses no crossing. `false` where
/// that is not proved (a face that reaches back over the section, or one with no box), and
/// the sheet is refused.
fn past_section(body: &Brep, g: FaceId, cut: Cut) -> bool {
    let Some(face) = body.face(g) else {
        return false;
    };
    let allowed = coincident(
        body.resolution(),
        face.accuracy().unwrap_or(Accuracy::ZERO),
        Accuracy::ZERO,
    )
    .mm();
    let Some(normal) = cut
        .normal
        .normalized()
        .map(scx_num::vector3d::UnitVec3::as_vec)
    else {
        return false;
    };
    crate::room::shrunk_span(body, face, cut.at, normal).is_some_and(|[_, hi]| hi <= allowed)
}

/// The plane of a section end's cut.
fn section_plane(c: Cut) -> Option<Surface> {
    let hints = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let frame = Frame::toward_first(c.at, c.normal, &hints)?;
    Some(Surface::Plane(scx_surface::Plane::new(frame)))
}

/// `piece`'s certified net, turned to agree with its first support, as a [`Placed`] taken
/// `forward` along the chain or against it; `None` where the net is not certified within
/// `tol` or has no normal at its middle. Of `sampled` it is the sampled net, read within `tol` at its
/// samples, which owes that.
fn place(
    piece: &Piece,
    run: &crate::trace::Run,
    (forward, sampled): (bool, Option<Owed>),
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Placed>, InsertError> {
    let [a, b] = piece.over;
    let Some(along) = Extent1d::new(a, b) else {
        return Ok(None);
    };
    cx.stop.check()?;
    // the net's rows are the lamina's rails, which the imprint lays on their supports' faces
    // only within the zone ([`scx_boolean::imprint_curves`]); the net is fitted within half
    // of what the zone leaves past the tolerance, so a rail stands within the zone of its
    // feet with room for a sampled net's distance, read at samples and not bounded (row
    // PF5366)
    // perf: a finer net than the tolerance asks, more spans on curved supports (PF5366)
    let zone = cx.doc.resolution().zone().mm();
    let fit = 0.5 * (zone - tol);
    if fit.is_nan() || fit <= 0.0 {
        return Ok(None);
    }
    // a chamfer held along its faces' sections is the blend's sampled net in every mode, as
    // a run's net of it is (`Owed::ChamferAlong`): its feet's lengths are read by quadrature
    // with no enclosure, and the certified net's series holds them still along the spine,
    // so its rows leave the supports by more than its bound (row PF5366: the_toilet's rail
    // on the round 1.006e-5 off it at d 9 under a bound of 2.1e-6)
    // so is the net of a run traced by samples across a net wall's seam, as its face's net is
    // (row PF8923), where both its faces are nets: it runs on the support unrolled there, and no
    // span between two is certified. Beside an analytic face the certified net builds and stands
    // nearer, and a run that owes its trace another proof has one all the same
    let held = piece.blend.held_along().then_some(Owed::ChamferAlong);
    let nets = (piece.blend.supports().iter()).all(|s| matches!(s.surface(), Surface::Nurbs(_)));
    let owed = held
        .or(sampled)
        .or_else(|| (run.sampled()).filter(|o| *o == Owed::TraceAtSeam && nets));
    let (joints, exact) = (if piece.own { run.joints() } else { &[] }, NetFit::Exact);
    let built = match owed {
        Some(_) => piece
            .blend
            .to_nurbs_sampled(along, joints, &[], fit, exact, budget, cx.stop),
        None => piece
            .blend
            .to_nurbs_across(along, joints, &[], fit, exact, budget, cx.stop),
    };
    let net = match built {
        Ok(n) => n,
        Err(scx_surface::blend::NetError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(scx_surface::blend::NetError::Stopped) => return Err(InsertError::Stopped),
        Err(e) => {
            unbuilt(e, run.lead())?;
            return Ok(None);
        }
    };
    budget.charge(1)?;
    let bound = match owed {
        Some(_) => net.sampled(),
        None => net.bound(),
    };
    let Some(bound) = bound.filter(|b| *b <= tol) else {
        return Ok(None);
    };
    let leader = net.leader();
    let mid = along.mid();
    let [s0, s1] = piece.blend.supports();
    // seeded at each support's own rail, as the trace's first station is (row PF5366: a
    // chamfer wider than the wall's height does not solve from both feet seeded at one)
    let Ok(st) = piece
        .blend
        .station_from(mid, [s0.rail().point(mid), s1.rail().point(mid)])
    else {
        return Ok(None);
    };
    let [uv0, _] = st.uv();
    let Some(want) = s0.surface().normal(uv0, ABOVE) else {
        return Ok(None);
    };
    let p = match crate::geom::facing(net, leader.u(mid), want.into()) {
        Ok(p) => p,
        Err(Some(e)) => return no_foot(SurfaceError::Procedural(e)).map(|()| None),
        Err(None) => return Ok(None),
    };
    let d = p.net().domain();
    let v = [d.y_interval().min(), d.y_interval().max()];
    let u = if forward {
        [leader.u(a), leader.u(b)]
    } else {
        [leader.u(b), leader.u(a)]
    };
    Ok(Some(Placed {
        surface: Surface::Procedural(Arc::new(p)),
        u,
        v,
        edge: run.lead(),
        faces: piece.faces,
        over: piece.over,
        bound,
        owed,
        blend: piece.blend.clone(),
        floor: None,
    }))
}

/// A line in a net's uv: `from` along `dir`.
fn line(from: Point2, dir: Vec2) -> Option<Curve2> {
    Line2::new(from, dir).ok().map(Curve2::Line)
}

/// The pieces `placed`, in chain order, written as one lamina of a chain of bend `bend`
/// (the module docs). Of a `closed` chain the lamina is a ring: the first piece's start
/// section is the last piece's end, the edge its own (as the last piece's end) and used by
/// the first piece at its start, as every other shared section is.
fn written(
    placed: Vec<Placed>,
    bend: Bend,
    closed: bool,
    tol: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<CreaseSheet>, InsertError> {
    let n = placed.len();
    if n == 0 {
        return Ok(None);
    }
    let mut vertices: Vec<Point3> = Vec::with_capacity(2 * (n + 1));
    let mut edges: Vec<RegionEdge> = Vec::with_capacity(3 * n + 1);
    // each section in chain order: its edge, and its two vertices by the `v` side of the
    // piece after it (the first piece's own at the start)
    let section = |p: &Placed, end: usize| -> Option<Curve> {
        let Surface::Procedural(s) = &p.surface else {
            return None;
        };
        let u = *p.u.get(end)?;
        s.net()
            .iso(ParamAxis::U, u)
            .ok()
            .map(|c| Curve::Nurbs(Arc::new(c)))
    };
    // section k (k in 0..=n): edge index, and vertex indices at each `v` side of piece
    // k's net (piece k - 1's for the last)
    let mut sections: Vec<(usize, [usize; 2])> = Vec::with_capacity(n + 1);
    let mut uses_of: Vec<Vec<RegionUse>> = vec![Vec::new(); n];
    // a closed chain's first section is its last ([`written`]'s docs): made once, as the
    // last piece's end
    let first_k = usize::from(closed);
    for k in first_k..=n {
        cx.stop.check()?;
        // the section's edge is the earlier piece's end, or the first piece's start
        let (owner, end) = if k == 0 { (0, 0) } else { (k - 1, 1) };
        let Some(p) = placed.get(owner) else {
            return Ok(None);
        };
        let Some(curve) = section(p, end) else {
            return Ok(None);
        };
        let [v0, v1] = p.across(end);
        let Some(over) = Extent1d::new(v0, v1) else {
            return Ok(None);
        };
        let ends = [curve.point(over.min()), curve.point(over.max())];
        let first = vertices.len();
        vertices.extend(ends);
        let e = edges.len();
        edges.push(RegionEdge {
            curve: curve.clone(),
            over,
            ends: [first, first + 1],
            accuracy: None,
        });
        sections.push((e, [first, first + 1]));
        let Some(u) = p.u.get(end).copied() else {
            return Ok(None);
        };
        if let Some(uses) = uses_of.get_mut(owner) {
            uses.push(RegionUse {
                edge: e,
                sense: Sense::Forward,
                pcurve: line(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)),
                bound: None,
            });
        }
        // the later piece uses it on its own net, its `v` matched by the section's ends
        let user = if k < n { k } else { 0 };
        if k > 0
            && (k < n || closed)
            && let Some(q) = placed.get(user)
        {
            let Surface::Procedural(_) = &q.surface else {
                return Ok(None);
            };
            let uq = q.u[0];
            let at = |v: f64| q.surface.point(Point2::new(uq, v));
            let [q0, q1] = q.across(0);
            let same = (at(q0) - ends[0]).length() + (at(q1) - ends[1]).length()
                <= (at(q0) - ends[1]).length() + (at(q1) - ends[0]).length();
            // the pcurve: v_q as an affine map of the edge's v_p
            let scale = (q1 - q0) / (over.max() - over.min());
            let (from, dir) = if same {
                (q0 - scale * over.min(), scale)
            } else {
                (q1 + scale * over.min(), -scale)
            };
            // one net's arc may be the other's in two halves, whose `v` is no even map of its own (#2724);
            // not on a foot at the floor, where the section is a part of the net's
            let halved = (p.across(end) == p.v && q.across(0) == q.v)
                .then(|| {
                    let (Surface::Procedural(own), Curve::Nurbs(c)) = (&q.surface, &curve) else {
                        return None;
                    };
                    let v = if same { [q0, q1] } else { [q1, q0] };
                    halved_arc::pcurve((c, over), halved_arc::form(own.net()), uq, v)
                })
                .flatten();
            let Some(pcurve) = halved.or_else(|| line(Point2::new(uq, from), Vec2::new(0.0, dir)))
            else {
                return Ok(None);
            };
            // the edge proved within the tolerance of the later piece's net there
            let bound = match crate::geom::on_surfaces(
                &[(&q.surface, &pcurve)],
                &curve,
                over,
                tol,
                budget,
                cx.stop,
            ) {
                Ok(Some(b)) => Some(b),
                Ok(None) => return Ok(None),
                Err(e) => return no_geometry(e).map(|()| None),
            };
            let pcurve = Some(pcurve);
            if let Some(uses) = uses_of.get_mut(user) {
                uses.push(RegionUse {
                    edge: e,
                    sense: Sense::Forward,
                    pcurve,
                    bound,
                });
            }
        }
    }
    if closed {
        let Some(&last) = sections.last() else {
            return Ok(None);
        };
        sections.insert(0, last);
    }
    // each piece's rails, between its two sections' vertices on the same `v` side
    let mut faces = Vec::with_capacity(n);
    let mut sheets = Vec::with_capacity(n);
    let mut blends: Vec<Blend> = Vec::with_capacity(n);
    let mut stops = false;
    for (k, mut p) in placed.into_iter().enumerate() {
        let (Some(&(_, s0)), Some(&(_, s1))) = (sections.get(k), sections.get(k + 1)) else {
            return Ok(None);
        };
        let Surface::Procedural(net) = &p.surface else {
            return Ok(None);
        };
        let Some(u_over) = Extent1d::new(p.u[0].min(p.u[1]), p.u[0].max(p.u[1])) else {
            return Ok(None);
        };
        let rising = p.u[0] <= p.u[1];
        let Some(uses) = uses_of.get_mut(k) else {
            return Ok(None);
        };
        let mut uses = core::mem::take(uses);
        let (at_start, at_end) = (p.across(0), p.across(1));
        let mut foot = p
            .floor
            .take()
            .and_then(|f| f.rail.map(|rail| (f.side, rail)));
        for ((side, v), (va, vb)) in
            p.v.into_iter()
                .enumerate()
                .zip(at_start.into_iter().zip(at_end))
        {
            let Ok(row) = net.net().iso(ParamAxis::V, v) else {
                return Ok(None);
            };
            // a row that all but stops along its net is written on its own length (row PF5548)
            let written = match foot.take_if(|(s, _)| *s == side) {
                Some((_, rail)) => Rail::Even(rail),
                None => even_rail::rail(&row, &p.surface, v, u_over, budget, cx)?,
            };
            let (curve, over, pcurve, bound) = match written {
                kept @ (Rail::Row | Rail::Stops) => {
                    stops |= matches!(kept, Rail::Stops);
                    (
                        Curve::Nurbs(Arc::new(row)),
                        u_over,
                        line(Point2::new(0.0, v), Vec2::new(1.0, 0.0)),
                        None,
                    )
                }
                Rail::Even(EvenRail {
                    curve,
                    over,
                    pcurve,
                    bound,
                }) => (curve, over, Some(pcurve), Some(bound)),
            };
            // the vertices nearest the rail's ends at this piece's start and end
            let nearest = |of: [usize; 2], q: Point3| {
                let d = |i: usize| vertices.get(i).map_or(f64::INFINITY, |x| (*x - q).length());
                if d(of[0]) <= d(of[1]) { of[0] } else { of[1] }
            };
            let start = p.surface.point(Point2::new(p.u[0], va));
            let end = p.surface.point(Point2::new(p.u[1], vb));
            let (a, b) = (nearest(s0, start), nearest(s1, end));
            let e = edges.len();
            edges.push(RegionEdge {
                curve,
                over,
                ends: if rising { [a, b] } else { [b, a] },
                accuracy: None,
            });
            uses.push(RegionUse {
                edge: e,
                sense: Sense::Forward,
                pcurve,
                bound,
            });
        }
        // the loop in turn: start section, one rail, end section, the other rail back
        let order = if closed && n == 1 {
            ring_order(&uses, &edges, rising)
        } else {
            loop_order(&uses, &edges)
        };
        let Some(uses) = order else {
            return Ok(None);
        };
        sheets.push((p.edge, p.faces, p.over, p.bound, p.owed));
        blends.push(p.blend);
        faces.push(RegionFace {
            surface: p.surface,
            uses,
        });
    }
    let Ok((body, ids)) = open_sheet(&vertices, edges, faces, *cx.doc) else {
        return Ok(None);
    };
    let faces = sheets
        .into_iter()
        .zip(ids)
        .map(|((edge, faces, over, bound, owed), face)| SheetFace {
            face,
            edge,
            faces,
            over,
            bound,
            basis: owed.map(|owed| Basis::Sampled { owed }),
            chain: 0,
            ask: 0,
            step: None,
        })
        .collect();
    Ok(Some(CreaseSheet {
        body,
        faces,
        bend,
        ends: Vec::new(),
        across: Vec::new(),
        curved: Vec::new(),
        middle: None,
        blends,
        spent: None,
        filled: None,
        stops,
        run_on: false,
    }))
}

/// `uses` (two sections and two rails, any order and sense) put head to tail as one loop,
/// each use's sense set so it runs from the vertex the last one ended at; `None` where they
/// do not close.
fn loop_order(uses: &[RegionUse], edges: &[RegionEdge]) -> Option<Vec<RegionUse>> {
    let ends = |u: &RegionUse| edges.get(u.edge).map(|e| e.ends);
    let mut left: Vec<RegionUse> = uses.to_vec();
    let first = left.remove(0);
    let [s, mut at] = ends(&first)?;
    let mut out = vec![RegionUse {
        sense: Sense::Forward,
        ..first
    }];
    while !left.is_empty() {
        let i = left
            .iter()
            .position(|u| ends(u).is_some_and(|[a, b]| a == at || b == at))?;
        let u = left.remove(i);
        let [a, b] = ends(&u)?;
        let (sense, next) = if a == at {
            (Sense::Forward, b)
        } else {
            (Sense::Reversed, a)
        };
        out.push(RegionUse { sense, ..u });
        at = next;
    }
    (at == s).then_some(out)
}

/// The loop of a ring of one piece (a chain of one closed edge, row `PF8635`): its section is
/// both its end and its start, and each rail comes back to its own vertex, so the vertices
/// alone don't tell which way a rail runs ([`loop_order`]). `uses` as [`written`] makes them:
/// the section at the net's end, at its start, the rail on the low `v` side and on the high
/// one, each rail's edge on the net's own `u`, which rises along the chain where `rising`. The
/// loop runs up the end section, back along the high rail, down the start section and out
/// along the low rail; `None` where a rail does not close at the section's vertex on its side.
fn ring_order(uses: &[RegionUse], edges: &[RegionEdge], rising: bool) -> Option<Vec<RegionUse>> {
    let [end, start, low, high] = uses else {
        return None;
    };
    let ends = |u: &RegionUse| edges.get(u.edge).map(|e| e.ends);
    let [v0, v1] = ends(end)?;
    if start.edge != end.edge || ends(low)? != [v0; 2] || ends(high)? != [v1; 2] {
        return None;
    }
    let (out, back) = if rising {
        (Sense::Forward, Sense::Reversed)
    } else {
        (Sense::Reversed, Sense::Forward)
    };
    let turned = |u: &RegionUse, sense: Sense| RegionUse { sense, ..u.clone() };
    Some(vec![
        turned(end, Sense::Forward),
        turned(high, back),
        turned(start, Sense::Reversed),
        turned(low, out),
    ])
}

/// The origins of a stitch of the lamina (operand 1) on the body, in the body's own terms: a piece
/// of the lamina is what `piece_of` says it stands for, all else of an operand is new.
fn of_the_body(stitched: &mut Changes, piece_of: impl Fn(FaceId) -> Option<Origin>) {
    stitched.map_operand_origins(|op, e| match e {
        Entity::Face(f) if op == Operand::from_raw(1) => piece_of(f).into_iter().collect(),
        _ => Vec::new(),
    });
}

/// Stitching a sheet into an opening also removes the entities taken off to make it.
pub(crate) fn sewn_changes(
    stitched: &mut Changes,
    piece_of: impl Fn(FaceId) -> Option<Origin>,
    ib: &Brep,
    result: &Brep,
) {
    of_the_body(stitched, piece_of);
    let known: BTreeSet<FaceId> = stitched.faces.removed.iter().copied().collect();
    let mut faces: Vec<FaceId> = ib
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| result.face(*f).is_none() && !known.contains(f))
        .collect();
    let known: BTreeSet<EdgeId> = stitched.edges.removed.iter().copied().collect();
    let mut edges: Vec<EdgeId> = ib
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| result.edge(*e).is_none() && !known.contains(e))
        .collect();
    let known: BTreeSet<VertexId> = stitched.vertices.removed.iter().copied().collect();
    let mut vertices: Vec<VertexId> = ib
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| result.vertex(*v).is_none() && !known.contains(v))
        .collect();
    stitched.faces.removed.append(&mut faces);
    stitched.edges.removed.append(&mut edges);
    stitched.vertices.removed.append(&mut vertices);
    stitched.faces.removed.sort_unstable();
    stitched.edges.removed.sort_unstable();
    stitched.vertices.removed.sort_unstable();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::touching_rims::tests::paid_and_polled;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// A foot is searched for with the reads that are charged for it, each once, and is the nearest
    /// place of a distance with one least place, at an end or between.
    #[test]
    fn a_searched_foot_reads_what_is_charged() {
        let over = Extent1d::new(-1.0, 3.0).unwrap();
        for at in [-2.0, -1.0, 0.3, 1.0, 2.99, 3.0, 5.0] {
            let mut reads = 0;
            let far = |t: f64| {
                reads += 1;
                (t - at).abs()
            };
            let foot = searched_foot(far, over);
            assert!((foot - at.clamp(-1.0, 3.0)).abs() < 1e-9, "{at}: {foot}");
            assert_eq!(reads, SEARCH_READS);
        }
    }

    /// Row `PF8924`: an edge runs along a cut only where all of it lies on the cut's own part. The
    /// stretch next to the cut's end, on the same line, does not, nor one that leaves the cut
    /// between its ends and its middle (by about 5e-4, and back at each); one within 5e-6 does.
    #[test]
    fn an_edge_runs_along_a_cut_only_where_all_of_it_does() {
        let line = scx_curve::Line::through(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        let over = |lo: f64, hi: f64| Extent1d::new(lo, hi).unwrap();
        let ripple = |high: f64| {
            let knots = [vec![0.0; 3], vec![0.25, 0.5, 0.5, 0.75], vec![1.0; 3]].concat();
            let knots = KnotVector::new(2, knots).unwrap();
            let y = [0.0, high, -high, 0.0, high, -high, 0.0];
            let x = [0.0, 0.125, 0.375, 0.5, 0.625, 0.875, 1.0];
            let points = x.into_iter().zip(y).map(|(x, y)| [x, y, 0.0]).collect();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let along = |edge: (&Curve, Extent1d), cut: Extent1d, limit: u64| {
            told_along(edge, &BoolCut::over(line.clone(), cut), 1e-5, limit).0
        };
        let (half, whole) = (over(0.0, 0.5), over(0.0, 1.0));
        assert!(along((&line, over(0.1, 0.4)), half, 1000).unwrap());
        assert!(!along((&line, over(0.5, 0.8)), half, 1000).unwrap());
        assert!(!along((&line, over(0.4, 0.6)), half, 1000).unwrap());
        let off = ripple(1e-3);
        for t in [0.0, 0.5, 1.0] {
            assert!(off.point(t).y.abs() < 1e-15);
        }
        assert!(!along((&off, whole), whole, 100_000).unwrap());
        assert!(along((&ripple(5e-6), whole), whole, 100_000).unwrap());
        // paid before it is read
        let short = along((&line, half), whole, 1);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
    }

    /// Row `PF8924` (t2 1361S): an edge that runs past the cut's end by more than the tolerance does not
    /// run along it, wherever the two lie: at 1e6 and at 2^34 the places round by more than it is
    /// too long by. One well inside the tolerance at 1e6 does.
    #[test]
    fn an_edge_that_runs_past_a_cut_far_out_does_not_run_along_it() {
        let over = |hi: f64| Extent1d::new(0.5, hi).unwrap();
        let along = |x: f64, to: f64, tol: f64| {
            let (from, on) = (Point3::new(x, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
            let line = Curve::Line(scx_curve::Line::new(from, on).unwrap());
            let cut = BoolCut::over(line.clone(), Extent1d::new(0.0, 1.0).unwrap());
            told_along((&line, over(to)), &cut, tol, 1000).0.unwrap()
        };
        for x in [0.0, 1e6, 17_179_869_184.0] {
            assert!(!along(x, 1.000_005_25, 5e-6), "{x}");
            assert!(!along(x, 1.0 + 1.000_000_05e-5, 1e-5), "{x}");
        }
        for x in [0.0, 1e6] {
            assert!(along(x, 1.000_005_25, 1e-5), "{x}");
        }
    }

    /// Row `PF8924` (t2 1361S): beside a cut held as a polyline each foot goes over all of it: paid
    /// before, and one of more than [`ALONG_READS`] is not read.
    #[test]
    fn an_edge_beside_a_cut_of_many_spans_pays_for_them() {
        let line = scx_curve::Line::through(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        let cut = |n: u32| {
            let at = |i: u32| f64::from(i) / f64::from(n);
            let knots = [vec![0.0], (0..=n).map(at).collect(), vec![1.0]].concat();
            let points = (0..=n).map(|i| [at(i), 0.0, 0.0]).collect();
            let net = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            let whole = Extent1d::new(0.0, 1.0).unwrap();
            BoolCut::over(Curve::Nurbs(Arc::new(net)), whole)
        };
        let edge = (&line, Extent1d::new(0.0, 1.0).unwrap());
        let (found, spent) = told_along(edge, &cut(2), 1e-5, 100);
        assert!(found.unwrap() && spent == 2 * 4 + 2, "{spent}");
        let (found, spent) = told_along(edge, &cut(1024), 1e-5, 10_000);
        assert!(found.unwrap() && spent == 2 * 1026 + 1024, "{spent}");
        let (found, _) = told_along(edge, &cut(1024), 1e-5, 2000);
        assert!(matches!(found, Err(InsertError::Exhausted(_))), "{found:?}");
        let (found, spent) = told_along(edge, &cut(16_384), 1e-5, 100_000);
        assert!(!found.unwrap() && spent == 0, "{spent}");
    }

    /// What [`runs_along`] tells, and the work spent.
    fn told_along(
        edge: (&Curve, Extent1d),
        cut: &BoolCut,
        tol: f64,
        limit: u64,
    ) -> (Result<bool, InsertError>, u64) {
        let doc = scx_brep::Document::default();
        let settings = scx_brep::op::Settings::new();
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let mut budget = Budget::new(limit);
        let found = runs_along(edge, cut, tol, &mut budget, &cx);
        (found, budget.used())
    }

    /// Row `PF7501`: a step is merged only where it is one face with its own wall. Two pieces of
    /// the wall joined elsewhere, or a step joined to another's wall, are one face less too, and
    /// leave a step on its own.
    #[test]
    fn a_step_is_merged_only_with_its_own_wall() {
        let [wall, rest, step, other, next] = [1, 2, 3, 4, 5].map(FaceId::from_raw);
        let steps = [(step, vec![wall, rest]), (next, vec![other])];
        let took = |survivor: FaceId, absorbed: &[FaceId]| Merge {
            survivor,
            absorbed: absorbed.to_vec(),
            taken: Vec::new(),
        };
        let both = [took(wall, &[step]), took(other, &[next])];
        assert!(with_their_walls(&steps, &both));
        // the step's piece stays and takes its wall in; both pieces of the wall
        let turned = [took(step, &[wall, rest]), took(other, &[next])];
        assert!(with_their_walls(&steps, &turned));
        let elsewhere = [took(wall, &[rest]), took(other, &[next])];
        assert!(!with_their_walls(&steps, &elsewhere));
        let crossed = [took(other, &[step]), took(wall, &[next])];
        assert!(!with_their_walls(&steps, &crossed));
        assert!(!with_their_walls(&steps, &[]));
    }

    /// Row PF2662: a face at a section end's vertex is held out of the walls only where its
    /// box proves it lies past the section (on the side whose pieces are dropped), within its
    /// coincidence. At a cube's corner: every face lies past a plane through the corner whose
    /// kept side faces away from the cube; against a kept side along -x, the face in the
    /// plane x = corner lies on it (proved), and the two faces reaching back over it along x
    /// are not proved past, which refuses the sheet.
    #[test]
    fn a_face_at_a_section_end_is_held_only_where_its_box_lies_past_the_section() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = scx_make::block(&Frame::WORLD, [Length::from_mm(1.0); 3], &mut cx)
            .unwrap()
            .body;
        let sum = |p: Point3| p.x + p.y + p.z;
        let corner = body
            .vertices()
            .max_by(|a, b| sum(a.point()).total_cmp(&sum(b.point())))
            .unwrap();
        let at = corner.point();
        let mut faces: Vec<FaceId> = corner
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face))
            .collect();
        faces.sort_unstable();
        faces.dedup();
        assert_eq!(faces.len(), 3);
        let away = Cut {
            at,
            normal: Vec3::new(1.0, 1.0, 1.0),
        };
        assert!(faces.iter().all(|&g| past_section(&body, g, away)));
        let along_x = Cut {
            at,
            normal: Vec3::new(-1.0, 0.0, 0.0),
        };
        let in_plane = |g: FaceId| {
            body.face(g)
                .and_then(scx_brep::Face::inner_point)
                .is_some_and(|p| (p.x - at.x).abs() < 1e-9)
        };
        for &g in &faces {
            assert_eq!(past_section(&body, g, along_x), in_plane(g), "{g:?}");
        }
        assert_eq!(faces.iter().filter(|&&g| in_plane(g)).count(), 1);
    }

    /// A convex sheet of no geometry: a round of each of `edges`, in turn.
    fn rounds_of(edges: &[EdgeId]) -> CreaseSheet {
        let face = |(k, &edge): (usize, &EdgeId)| SheetFace {
            face: FaceId::from_raw(k as u32),
            edge,
            faces: [FaceId::from_raw(20), FaceId::from_raw(21)],
            over: [0.0, 1.0],
            bound: 0.0,
            basis: None,
            chain: 0,
            ask: 0,
            step: None,
        };
        CreaseSheet {
            body: nothing(),
            faces: edges.iter().enumerate().map(face).collect(),
            bend: Bend::Convex,
            ends: Vec::new(),
            across: Vec::new(),
            curved: Vec::new(),
            middle: None,
            blends: Vec::new(),
            spent: None,
            filled: None,
            stops: false,
            run_on: false,
        }
    }

    fn nothing() -> Brep {
        let made = scx_brep::Draft::new().finish(&scx_brep::Document::default());
        made.unwrap_or_else(|_| unreachable!("an empty body finishes"))
            .0
    }

    fn inside(of: Vec<(FaceId, usize)>) -> Inside {
        Inside {
            body: nothing(),
            of,
            on: Vec::new(),
        }
    }

    /// Whether every edge keeps a piece is told in a step a piece and a round, however many: the last
    /// round's missing piece too, twice as many at twice the cost.
    #[test]
    fn a_bare_edge_is_looked_for_in_one_pass() {
        for n in [500, 1_000] {
            let edges: Vec<EdgeId> = (0..n as u32).map(EdgeId::from_raw).collect();
            let sheet = rounds_of(&edges);
            // the pieces of the last rounds first
            let all: Vec<(FaceId, usize)> = (0..n)
                .rev()
                .map(|i| (FaceId::from_raw(i as u32), i))
                .collect();
            for (of, bare) in [(&all[..], None), (&all[1..], edges.last().copied())] {
                let inside = inside(of.to_vec());
                let cost = paid_and_polled(&|budget, stop| {
                    let told = inside.bare_edge_by(&sheet, || step(budget, stop));
                    assert_eq!(told.map_err(|e| e.kind())?, bare);
                    Ok(())
                });
                assert_eq!(cost, (of.len() + n) as u64);
                assert_eq!(inside.bare_edge(&sheet), bare);
            }
        }
    }

    /// The faces made are matched with their rounds in a step a round, a face and an origin read, the last
    /// with no round of its own or not: twice as many at twice the cost. Of two rounds of one edge the
    /// first is taken, and the first of a face's edges alone counts.
    #[test]
    fn the_faces_made_are_matched_in_one_pass() {
        let (e, f) = (EdgeId::from_raw, FaceId::from_raw);
        for n in [500_u32, 1_000] {
            let edges: Vec<EdgeId> = (0..n).map(e).collect();
            let of = |k: u32| Origins::new(vec![Origin::Face(f(k)), Origin::Edge(e(k))]);
            for last in [0, n] {
                // the last round's face first; the last face is of the first round, or of none
                let mut created: Vec<_> = (1..n).rev().map(|k| (f(k), of(k))).collect();
                created.push((f(n), of(last)));
                let read: usize = (created.iter())
                    .map(|(_, os)| {
                        1 + os
                            .iter()
                            .take_while(|o| !matches!(o, Origin::Edge(_)))
                            .count()
                    })
                    .sum();
                let sheet = rounds_of(&edges);
                let cost = paid_and_polled(&|budget, stop| {
                    let made = made_of(&sheet.faces, &created, budget, stop);
                    let made = made.map_err(|e| e.kind())?;
                    assert_eq!(made.len(), n as usize - usize::from(last == n));
                    assert_eq!(made[0], (f(n - 1), e(n - 1), n as usize - 1));
                    Ok(())
                });
                assert_eq!(cost, u64::from(n) * 2 + read as u64);
            }
        }
        let sheet = rounds_of(&[e(3), e(7), e(7)]);
        let created = [
            (f(4), Origins::new(vec![Origin::Edge(e(7))])),
            (
                f(5),
                Origins::new(vec![Origin::Edge(e(5)), Origin::Edge(e(7))]),
            ),
        ];
        let made = made_of(
            &sheet.faces,
            &created,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(made.unwrap(), vec![(f(4), e(7), 1)]);
    }

    /// Step 3 (the pin's "a blended edge whose blend keeps no face in the body"): a link
    /// whose sheet faces keep no piece is named, the first in chain order; one piece of
    /// any of its faces is enough.
    #[test]
    fn a_link_with_no_piece_kept_is_named_bare() {
        let (e0, e1) = (EdgeId::from_raw(3), EdgeId::from_raw(7));
        let sheet = rounds_of(&[e0, e1, e1]);
        let f = FaceId::from_raw;
        assert_eq!(inside(vec![]).bare_edge(&sheet), Some(e0));
        assert_eq!(inside(vec![(f(0), 0)]).bare_edge(&sheet), Some(e1));
        assert_eq!(inside(vec![(f(9), 2)]).bare_edge(&sheet), Some(e0));
        assert_eq!(inside(vec![(f(0), 0), (f(9), 2)]).bare_edge(&sheet), None);
    }

    /// Row PF9218: a sheet of one square face, split in two by a cylinder through the uv the
    /// chain's middle is told by, or beside it. On the cut neither piece is told to hold the
    /// middle: where the cut is a curved end's nothing is said, where it is a wall's the pieces
    /// hang together and none is cut off. Beside it the other piece is the end's. The order the
    /// split lists its pieces in says nothing in any of them.
    #[test]
    fn a_middle_on_an_end_cut_is_not_told_whatever_the_order_of_the_pieces() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = scx_make::block(&Frame::WORLD, [Length::from_mm(2.0); 3], &mut cx)
            .unwrap()
            .body;
        let height = |f: &scx_brep::Face<'_>| f.inner_point().map_or(f64::NAN, |p| p.z);
        let top = block
            .faces()
            .max_by(|a, b| height(a).total_cmp(&height(b)))
            .unwrap()
            .id();
        let others: Vec<FaceId> = (block.faces().map(scx_brep::Face::id))
            .filter(|&f| f != top)
            .collect();
        let body = block.without_faces(&others, &doc).unwrap();
        let middle = body.face(top).unwrap().inner_point().unwrap();
        let on = body.face(top).unwrap().surface().clone();
        let uv = |p: Point3| {
            let inv = on.invert(p, None, None, &mut Budget::new(1 << 20), &stop);
            inv.unwrap().foot().at
        };
        // the cylinder's wall crosses the face at the middle's x, bowed along y
        let axis = Frame::new(
            middle - Vec3::new(5.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let wall = Surface::Cylinder(
            scx_surface::Cylinder::new(axis, Length::from_mm(5.0), Sense::Forward).unwrap(),
        );
        let done = split_faces(&body, &[top], &[Tool::Surface(&wall)], &mut cx).unwrap();
        assert_eq!(done.body.faces().count(), 2);
        let sheet = |at: Point2| CreaseSheet {
            body: body.clone(),
            faces: Vec::new(),
            bend: Bend::Convex,
            ends: Vec::new(),
            across: Vec::new(),
            curved: vec![CurvedEnd {
                face: FaceId::from_raw(900),
                surface: wall.clone(),
            }],
            middle: Some((top, at)),
            blends: Vec::new(),
            spent: None,
            filled: None,
            stops: false,
            run_on: false,
        };
        let mut turned = done.changes.clone();
        for s in &mut turned.faces.split {
            s.pieces.reverse();
        }
        let x_of = |f: FaceId| done.body.face(f).unwrap().inner_point().unwrap().x;
        let beside = uv(middle + Vec3::new(0.5, 0.0, 0.0));
        for changes in [&done.changes, &turned] {
            // the one tool is operand 1: an end's where the ends begin there, else the walls'
            let cut = |at: Point2, first_end: usize| {
                (sheet(at).cut_off(&done.body, changes, first_end, &stop)).unwrap()
            };
            assert_eq!(cut(uv(middle), 1), None);
            assert_eq!(cut(uv(middle), 2), Some(Vec::new()));
            assert_eq!(cut(beside, 2), Some(Vec::new()));
            let off = cut(beside, 1).unwrap();
            assert_eq!(off.len(), 1);
            assert!(off.iter().all(|&f| x_of(f) < middle.x));
        }
    }

    #[test]
    fn a_loop_of_four_uses_is_put_head_to_tail() {
        let edge = |ends: [usize; 2]| RegionEdge {
            curve: Curve::Line(
                scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0))
                    .unwrap_or_else(|_| unreachable!("a unit direction")),
            ),
            over: Extent1d::new(0.0, 1.0).unwrap_or_else(|| unreachable!("ordered")),
            ends,
            accuracy: None,
        };
        let edges = vec![edge([0, 1]), edge([2, 3]), edge([0, 2]), edge([1, 3])];
        let use_ = |edge: usize| RegionUse {
            edge,
            sense: Sense::Forward,
            pcurve: None,
            bound: None,
        };
        let uses = vec![use_(0), use_(1), use_(2), use_(3)];
        let out = loop_order(&uses, &edges).unwrap_or_else(|| unreachable!("closes"));
        let got: Vec<(usize, Sense)> = out.iter().map(|u| (u.edge, u.sense)).collect();
        assert_eq!(
            got,
            vec![
                (0, Sense::Forward),
                (3, Sense::Forward),
                (1, Sense::Reversed),
                (2, Sense::Reversed)
            ]
        );
        assert!(loop_order(&[use_(0), use_(1)], &edges).is_none());
    }

    /// An edge that took in one of the lamina's names what the piece stands for in the body: a
    /// link's edge, or nothing.
    #[test]
    fn what_an_edge_took_from_the_lamina_is_the_bodys() {
        let lamina = |e: Entity| Origin::Operand(Operand::from_raw(1), e);
        let (piece, other) = (FaceId::from_raw(4), FaceId::from_raw(5));
        let link = Origin::Edge(EdgeId::from_raw(7));
        let merge = |survivor, taken| Merge {
            survivor: EdgeId::from_raw(survivor),
            absorbed: Vec::new(),
            taken,
        };
        let mut stitched = Changes::default();
        stitched.edges.merged = vec![
            merge(1, vec![lamina(Entity::Face(piece))]),
            merge(2, vec![lamina(Entity::Face(other))]),
            merge(3, vec![lamina(Entity::Edge(EdgeId::from_raw(8)))]),
        ];
        of_the_body(&mut stitched, |f| (f == piece).then_some(link));
        assert_eq!(stitched.edges.merged, [merge(1, vec![link])]);
    }
}
