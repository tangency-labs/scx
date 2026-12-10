// Written for solidcorex. Apache-2.0.
//! A body as ISO 10303-42 topology. Each solid region becomes a `MANIFOLD_SOLID_BREP`, or a
//! `BREP_WITH_VOIDS` when voids lie inside it (each void's `CLOSED_SHELL` through an
//! `ORIENTED_CLOSED_SHELL`); the sheets (shells whose faces have the same shell on both sides)
//! become one `SHELL_BASED_SURFACE_MODEL`.
//!
//! - **Sides.** Every face of a solid is written with its normal out of the material, and its
//!   loops run counter-clockwise about that normal (ISO 10303-42 `face_bound`): a face whose
//!   natural normal points into the material has its loops and edges turned. The face's
//!   `same_sense` says whether the written normal is the STEP surface's own.
//! - **Edges.** Each `EDGE_CURVE` runs from the edge's first vertex to its second on the edge's
//!   curve, `same_sense` true (the curve keeps its parameter). A collapsed edge (a pole) has no
//!   STEP form: its uses are left out, and a loop of nothing else is a `VERTEX_LOOP`.
//! - **Pcurves** are not written: the edge's 3-D curve and the surface say everything, and a
//!   reader that wants a pcurve fits one.
//! - **Edges of more than two uses.** Where a solid touches itself along a line, or two solids
//!   meet along one, the edge has more than two solid uses. Each sector of material round it is
//!   written as an `EDGE_CURVE` of its own (the same curve and vertices), bounded by the two
//!   faces that meet across that sector, so every `EDGE_CURVE` has two uses.
//! - **Nothing is shared between solids.** A face between two solids is written once for each.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Scratch;

use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, Fin, RegionId, Shell, UseGeom,
    VertexId,
};
use scx_mass::{Sign, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::geom::{self as g, Placement};
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};
use scx_surface::{Definition, Procedural, Surface, TorusPart};

use super::error::{BodyCause, Unwritable};
use super::geometry;

/// Why a body is not written.
pub(crate) enum Fault {
    Body(BodyCause),
    Exchange(P21Error),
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
    /// The `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS` of each solid region, in region order.
    pub solids: Vec<u64>,
    /// The `SHELL_BASED_SURFACE_MODEL` of the sheets, if there are any.
    pub sheets: Option<u64>,
    /// The first id the sheets' entities have, if there are sheets: what is at or past it is
    /// the surface model's.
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
}

/// The state of one item (a solid or the sheets): what is written once for each entity.
struct Item<'a> {
    w: &'a mut Writer,
    b: &'a Brep,
    face_name: &'a dyn Fn(FaceId) -> String,
    vertices: BTreeMap<VertexId, u64>,
    /// Each `EDGE_CURVE` by its edge and the radial sector it bounds ([`sector`]).
    edges: BTreeMap<(EdgeId, usize), u64>,
    out: &'a mut Out,
}

/// A body's items as both exchange formats write them: each solid region's outer shell with
/// its voids' linings, in region order, and every shell that holds a sheet face, in region then
/// shell order.
#[derive(Debug)]
#[non_exhaustive]
pub struct Layout<'b> {
    /// Each solid region: its outer shell and its voids' linings, in shell id order.
    pub solids: Vec<(Shell<'b>, Vec<Shell<'b>>)>,
    /// The shells that hold sheet faces (faces with the same shell on both sides).
    pub sheets: Vec<Shell<'b>>,
}

/// The items of `b` ([`Layout`]). `budget` and `stop` serve the volume sign that tells a
/// solid's outer shell from its voids' (only where a region has several shells).
///
/// # Errors
///
/// [`BodyCause::WireOrVertex`] for a shell with wires or lone vertices,
/// [`BodyCause::NoOuterShell`] for a solid region whose outer shell is not certified, and
/// [`BodyCause::Sign`] where the sign fails.
pub fn layout<'b>(
    b: &'b Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> core::result::Result<Layout<'b>, BodyCause> {
    let mut out = Layout {
        solids: Vec::new(),
        sheets: Vec::new(),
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
    Ok(out)
}

/// Writes `b`'s solids and sheets, each item named `name` and each face named by `face_name`
/// (unnamed where it gives an empty name). `budget` and `stop` serve the volume sign that tells a
/// solid's outer shell from its voids' (only where a region has several shells).
pub(crate) fn body(
    w: &mut Writer,
    b: &Brep,
    name: &str,
    face_name: &dyn Fn(FaceId) -> String,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Out> {
    let mut out = Out::default();
    let item_name = Param::Str(name.to_owned());
    let items = layout(b, budget, stop)?;
    for (outer, voids) in items.solids {
        let mut item = Item::new(w, b, face_name, &mut out);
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
    let sheet_shells = items.sheets;
    if !sheet_shells.is_empty() {
        out.sheets_from = Some(w.len() as u64 + 1);
        let mut item = Item::new(w, b, face_name, &mut out);
        let mut ids = Vec::with_capacity(sheet_shells.len());
        for shell in sheet_shells {
            ids.push(item.sheet_shell(shell)?);
        }
        let id = w.add_distinct(Instance::simple(
            "SHELL_BASED_SURFACE_MODEL",
            vec![item_name, list(ids)],
        ))?;
        out.sheets = Some(id);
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

/// A face with the same shell on both sides: a sheet.
pub fn sheet(f: Face<'_>) -> bool {
    f.record().sides[0] == f.record().sides[1]
}

/// A solid region's outer shell and its voids' linings, in shell id order. A region with one
/// shell is bounded by it; with several, the outer one is the one whose volume sign is
/// certified positive.
fn split<'b>(
    b: &Brep,
    region: RegionId,
    shells: &[Shell<'b>],
    budget: &mut Budget,
    stop: &Stop,
) -> core::result::Result<(Shell<'b>, Vec<Shell<'b>>), BodyCause> {
    let none = || BodyCause::NoOuterShell {
        at: Entity::Region(region),
    };
    let [only] = shells else {
        let mut outer = None;
        let mut voids = Vec::new();
        for &sh in shells {
            match volume_sign(b, sh.id(), &mut Scratch::new(), budget, stop)
                .map_err(BodyCause::Sign)?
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

impl<'a> Item<'a> {
    fn new(
        w: &'a mut Writer,
        b: &'a Brep,
        face_name: &'a dyn Fn(FaceId) -> String,
        out: &'a mut Out,
    ) -> Self {
        Self {
            w,
            b,
            face_name,
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
            out,
        }
    }

    /// The `CLOSED_SHELL` of a solid region's shell: its faces with their normals out of the
    /// material (the shell is the region's, so the material is on the shell's side of a face).
    fn shell(&mut self, shell: Shell<'_>, closed: bool) -> Result<u64> {
        let mut faces = Vec::new();
        for (face, side) in shell.faces().filter(|(f, _)| !sheet(*f)) {
            // The natural normal points into the front side's region: out of the material
            // when the material is behind.
            faces.push(self.face(face, side)?);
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
                faces.push(self.face(face, FaceSide::Back)?);
            }
        }
        Ok(self
            .w
            .add_distinct(Instance::simple("OPEN_SHELL", vec![s(), list(faces)]))?)
    }

    fn vertex(&mut self, v: VertexId) -> Result<u64> {
        if let Some(&id) = self.vertices.get(&v) {
            return Ok(id);
        }
        let Some(vx) = self.b.vertex(v) else {
            return Err(BodyCause::NotFinite.into());
        };
        let p = p42::point(self.w, geometry::pt(vx.point()))?;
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
    fn edge(&mut self, edge: Edge<'_>, at: usize) -> Result<u64> {
        if let Some(&id) = self.edges.get(&(edge.id(), at)) {
            return Ok(id);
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
        let curve = geometry::curve(&curve).map_err(|what| BodyCause::Unwritable {
            at: Entity::Edge(edge.id()),
            what,
        })?;
        let c = p42::curve(self.w, &curve)?;
        let id = self.w.add_distinct(Instance::simple(
            "EDGE_CURVE",
            vec![s(), r(start), r(end), r(c), boolean(true)],
        ))?;
        self.edges.insert((edge.id(), at), id);
        self.out
            .edges
            .push((edge.id(), id, edge.accuracy().map(|a| a.acc.length().mm())));
        Ok(id)
    }

    /// The `ADVANCED_FACE` of `face` as the shell on its `side` has it: its normal out of the
    /// material, which is the natural one where the shell is on the back.
    fn face(&mut self, face: Face<'_>, side: FaceSide) -> Result<u64> {
        let natural_out = side == FaceSide::Back;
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
        let surf = p42::surface(self.w, &surface)?;
        // The written normal is the natural one or its opposite; STEP's surface normal is the
        // natural one where it `agrees`.
        let same_sense = natural_out == agrees;
        // Loop 0 is the outer loop when the region of the face is bounded (not holes in the
        // whole domain).
        let outer_first = face.record().is_bounded_region() != Some(false);
        let mut bounds = Vec::with_capacity(face.loops().len());
        for lp in face.loops() {
            let mut uses: Vec<_> = lp.uses().collect();
            if !natural_out {
                uses.reverse();
            }
            let mut oriented = Vec::with_capacity(uses.len());
            let mut lone = None;
            for u in uses {
                let edge = u.edge();
                if matches!(u.geom(), UseGeom::Point(_))
                    || matches!(edge.geometry().shape, EdgeShape::Collapsed)
                {
                    lone = lone.or_else(|| Some(edge.ends()[0]));
                    continue;
                }
                let at = sector(self.b, edge, u.fin(), side);
                let e = self.edge(edge, at)?;
                let along = (u.sense() == Sense::Forward) == natural_out;
                oriented.push(self.w.add_distinct(Instance::simple(
                    "ORIENTED_EDGE",
                    vec![s(), Param::Derived, Param::Derived, r(e), boolean(along)],
                ))?);
            }
            let bound = match (oriented.is_empty(), lone) {
                (false, _) => self
                    .w
                    .add_distinct(Instance::simple("EDGE_LOOP", vec![s(), list(oriented)]))?,
                (true, Some(v)) => {
                    let v = self.vertex(v)?;
                    self.w
                        .add_distinct(Instance::simple("VERTEX_LOOP", vec![s(), r(v)]))?
                }
                (true, None) => continue,
            };
            let kind = if outer_first && lp.index() == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(
                self.w
                    .add_distinct(Instance::simple(kind, vec![s(), r(bound), boolean(true)]))?,
            );
        }
        let id = self.w.add_distinct(Instance::simple(
            "ADVANCED_FACE",
            vec![
                Param::Str((self.face_name)(face.id())),
                list(bounds),
                r(surf),
                boolean(same_sense),
            ],
        ))?;
        self.out.faces.push((face.id(), id));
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
