// Written for solidcorex. Apache-2.0.
//! IGES 5.3 export (research 88 PT20, the pin's `iges_out.rs`): each body's solid regions as
//! manifold solid B-reps (186), its sheets as open shells (514 form 2) and its closed surfaces
//! (shells round a region that holds no material) as closed shells no solid holds (514 form
//! 1), each with its own vertex list (502), edge list (504), loops (508) and faces (510).
//! Every face of a body is written, or the body is refused ([`scx_step::write::layout`]).
//!
//! - **Geometry** is the STEP writer's ([`scx_step::write::geometry`]), exact: lines (110),
//!   circles (100) and ellipses (104 form 1) placed by a transformation (124), B-spline curves
//!   (126); planes, cylinders, cones, spheres and tori (190 to 198, form 1) and B-spline surfaces
//!   (128). A wall turned or extruded from a line, a circle, an ellipse or a spline goes out as
//!   such: a surface of revolution (120) or a tabulated cylinder (122). Any other kind the STEP
//!   writer has no form for has none here either.
//! - **Sides.** IGES loops run counter-clockwise about the IGES surface's normal, which is the
//!   STEP surface's: a face whose natural normal disagrees has its loops turned. A surface of
//!   revolution has its parameters the other way round (along the profile, then round the axis:
//!   IGES 5.3 §4.18), so its axis is written reversed, which keeps the normal. The shell's
//!   face flag says whether the surface normal points out of the material (STEP's `same_sense`).
//! - **Edges** run along their curves from the edge's first vertex to its second, over the
//!   edge's interval; a collapsed edge (a pole) has no IGES form, so its uses are left out.
//! - **Names.** Each top-level entity (186 or 514) carries its body's name as a name
//!   property (406 form 15) and an 8-character label.
//! - **Colours** (PF1643, the pin's `W::color`): a body's colour marks its top-level entities
//!   and a face's own colour its face (510), each through a colour definition (314: the
//!   components as percentages, then the colour's name when it has one), one per distinct
//!   colour, an independent definition (entity use flag 02, IGES 5.3 §4.76). IGES has no
//!   transparency, so a colour's opacity is not written.
//! - **Provenance** (research 105 §5.3, the owner 12-12: export indicates, never rejects). A body
//!   carrying sampled, deferred or decided records is written as a certified one is, and says
//!   so: [`Written::into_parts`] hands back the text with its [`Provenance`] (counted as
//!   scx-step's writer counts), and the start section ends with `not certified: ..` lines of
//!   at most 72 columns ([`Provenance::lines_within`]) that [`Provenance::read`] gives back
//!   from [`crate::File::start`]. A certified body's file is unchanged.
//! - **Deterministic**: the text depends only on the bodies and the options (the time stamp is
//!   an option, never the clock).

use std::collections::BTreeMap;
use std::fmt::Write as _;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, EdgeShape, Entity as BrepEntity, Face, FaceId, FaceSide, Shell, UseGeom, VertexId,
};
use scx_curve::Curve;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_p21::exchange::FileName;
use scx_p21::part42::geom::{
    BSplineCurve, Curve as GCurve, Placement, Surface as GSurface, Vector,
};
use scx_step::write::geometry;
use scx_step::write::{BodyCause, Colour, Provenance, Unwritable, layout, sheet};
use scx_surface::{Definition, Generator, Procedural, Surface};

use crate::error::IgesError;
use crate::text::{holl, real, wrap};

type V3 = [f64; 3];

/// A body to write, its name and its colours (the pin's `ExportBody`).
#[derive(Clone, Copy, Debug)]
pub struct Body<'a> {
    /// The name of its solids and sheets (a 406 name property and the directory label).
    pub name: &'a str,
    /// The body, written as it is.
    pub body: &'a Brep,
    /// The colour of the whole body (its solids and sheets), if it has one.
    pub colour: Option<&'a Colour>,
    /// Faces with colours of their own. A face the body does not have is refused
    /// ([`BodyCause::NotItsFace`]).
    pub faces: &'a [(FaceId, Colour)],
}

impl<'a> Body<'a> {
    /// `body` named `name`, with no colour.
    #[must_use]
    pub const fn new(name: &'a str, body: &'a Brep) -> Self {
        Self {
            name,
            body,
            colour: None,
            faces: &[],
        }
    }
}

/// What the global section states besides the geometry.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct WriteOptions {
    /// The file name, time stamp (ISO 8601; digits are taken from it), author, organization and
    /// originating system. An empty system is written as `solidcorex`.
    pub file_name: FileName,
}

impl WriteOptions {
    /// These options with the given header fields.
    #[must_use]
    pub fn with_file_name(mut self, file_name: FileName) -> Self {
        self.file_name = file_name;
        self
    }
}

/// What a write gives. The text comes out only with what in it is not certified
/// ([`Written::into_parts`], research 105 §5.3): a sampled, deferred or decided body is
/// written, and says so.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
#[must_use = "a written body says whether it is certified: take its provenance with into_parts"]
pub struct Written {
    /// The IGES text.
    text: String,
    /// What in the text is not certified; empty for a certified body, whose start section has
    /// no `not certified` line.
    provenance: Provenance,
}

impl Written {
    /// The text and what in it is not certified: the only way to the text.
    pub fn into_parts(self) -> (String, Provenance) {
        (self.text, self.provenance)
    }

    /// What in the text is not certified.
    #[must_use]
    pub const fn provenance(&self) -> &Provenance {
        &self.provenance
    }
}

struct Ent {
    typ: u32,
    form: u32,
    params: Vec<String>,
    xform: usize,
    label: String,
    dependent: bool,
    /// The colour definition (314) it points to (written negated in the directory).
    colour: Option<usize>,
}

/// A colour definition's key: its components' bits and its name.
type ColourKey = ([u64; 3], String);

/// The entities written so far; entity `n` (from 0) has the directory pointer `2n + 1`.
struct W {
    ents: Vec<Ent>,
    /// The largest coordinate written (the global section's maximum coordinate).
    max_coord: f64,
    /// Whether a value that is not finite was met.
    not_finite: bool,
    /// The colour definitions (314) written, by colour.
    colours: BTreeMap<ColourKey, usize>,
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl W {
    fn add(&mut self, typ: u32, form: u32, params: Vec<String>) -> usize {
        self.not_finite |= params
            .iter()
            .any(|p| p.contains("NaN") || p.contains("inf"));
        self.ents.push(Ent {
            typ,
            form,
            params,
            xform: 0,
            label: String::new(),
            dependent: true,
            colour: None,
        });
        2 * self.ents.len() - 1
    }

    /// The colour definition (314) of `c`, written once per colour: red, green and blue as
    /// percentages, then the name when it has one (an empty name is left out: a Hollerith
    /// count is at least one).
    fn colour(&mut self, c: &Colour) -> usize {
        let rgb = c.rgb();
        let key = (rgb.map(f64::to_bits), c.name().to_owned());
        if let Some(d) = self.colours.get(&key) {
            return *d;
        }
        let mut params: Vec<String> = rgb.iter().map(|x| self.real(x * 100.0)).collect();
        if !c.name().is_empty() {
            params.push(holl(c.name()));
        }
        let d = self.add(314, 0, params);
        if let Some(e) = self.get_mut(d) {
            e.dependent = false;
        }
        self.colours.insert(key, d);
        d
    }

    /// Marks the entity `de` with the colour `c`.
    fn paint(&mut self, de: usize, c: &Colour) {
        let cd = self.colour(c);
        if let Some(e) = self.get_mut(de) {
            e.colour = Some(cd);
        }
    }

    fn get_mut(&mut self, de: usize) -> Option<&mut Ent> {
        self.ents.get_mut(de.saturating_sub(1) / 2)
    }

    /// The coordinates of a model point, noted for the maximum coordinate.
    fn coords(&mut self, p: V3) -> [String; 3] {
        for x in p {
            if x.is_finite() {
                self.max_coord = self.max_coord.max(x.abs());
            } else {
                self.not_finite = true;
            }
        }
        p.map(real)
    }

    fn real(&mut self, x: f64) -> String {
        self.not_finite |= !x.is_finite();
        real(x)
    }

    fn point(&mut self, p: V3) -> usize {
        let c = self.coords(p);
        self.add(116, 0, c.to_vec())
    }

    fn direction(&mut self, d: V3) -> usize {
        let c = d.map(|x| self.real(x));
        self.add(123, 0, c.to_vec())
    }

    /// A transformation (124) taking a frame's local coordinates to the model.
    fn frame(&mut self, o: V3, x: V3, z: V3) -> usize {
        let y = cross(z, x);
        let mut rows = Vec::with_capacity(12);
        for (((xi, yi), zi), oi) in x.into_iter().zip(y).zip(z).zip(o) {
            for v in [xi, yi, zi, oi] {
                rows.push(self.real(v));
            }
        }
        self.add(124, 0, rows)
    }
}

/// A placement's origin, axis and reference direction (the axis `+z` and the reference `+x`
/// when the placement leaves them out, as ISO 10303-42 defaults them).
fn axes(p: &Placement) -> (V3, V3, V3) {
    (
        p.origin,
        p.axis.unwrap_or([0.0, 0.0, 1.0]),
        p.ref_direction.unwrap_or([1.0, 0.0, 0.0]),
    )
}

/// Each knot repeated by its multiplicity.
fn full_knots(knots: &[f64], mults: &[usize]) -> Vec<f64> {
    knots
        .iter()
        .zip(mults)
        .flat_map(|(k, m)| std::iter::repeat_n(*k, *m))
        .collect()
}

fn whole(n: usize) -> String {
    n.to_string()
}

/// A B-spline curve (126) over `[t0, t1]`.
fn bspline_curve(w: &mut W, s: &BSplineCurve, [t0, t1]: [f64; 2]) -> usize {
    let n = s.points.len();
    let weights = s.weights.clone().unwrap_or_else(|| vec![1.0; n]);
    let rational = weights.iter().any(|x| (x - 1.0).abs() > 1e-12);
    let mut p = vec![
        whole(n.saturating_sub(1)),
        whole(s.degree),
        "0".into(),
        "0".into(),
        if rational { "0" } else { "1" }.into(),
        "0".into(),
    ];
    for k in full_knots(&s.knots, &s.multiplicities) {
        p.push(w.real(k));
    }
    for x in weights {
        p.push(w.real(x));
    }
    for q in &s.points {
        p.extend(w.coords(*q));
    }
    p.extend([w.real(t0), w.real(t1), real(0.0), real(0.0), real(0.0)]);
    w.add(126, 0, p)
}

/// The curve over `interval` as an IGES entity running from `a` to `b` (the edge's vertices);
/// `closed` when they are one vertex. Its directory pointer.
fn curve(
    w: &mut W,
    c: &GCurve,
    interval: [f64; 2],
    [a, b]: [V3; 2],
    closed: bool,
) -> Result<usize, Unwritable> {
    match c {
        GCurve::Line { .. } => {
            let (ca, cb) = (w.coords(a), w.coords(b));
            Ok(w.add(110, 0, ca.into_iter().chain(cb).collect()))
        }
        GCurve::Circle { position, .. } | GCurve::Ellipse { position, .. } => {
            let (o, z, x) = axes(position);
            let y = cross(z, x);
            let local = |q: V3| {
                let v = sub(q, o);
                [dot(v, x), dot(v, y)]
            };
            let (la, lb) = (local(a), if closed { local(a) } else { local(b) });
            let tr = w.frame(o, x, z);
            let ends = [la[0], la[1], lb[0], lb[1]].map(|v| w.real(v));
            let de = if let GCurve::Ellipse {
                semi_axis_1: ra,
                semi_axis_2: rb,
                ..
            } = c
            {
                // A x² + C y² + F = 0 with F = -1: A = 1/ra², C = 1/rb².
                let mut p = vec![
                    w.real(1.0 / (ra * ra)),
                    real(0.0),
                    w.real(1.0 / (rb * rb)),
                    real(0.0),
                    real(0.0),
                    real(-1.0),
                    real(0.0),
                ];
                p.extend(ends);
                w.add(104, 1, p)
            } else {
                let mut p = vec![real(0.0), real(0.0), real(0.0)];
                p.extend(ends);
                w.add(100, 0, p)
            };
            if let Some(ent) = w.get_mut(de) {
                ent.xform = tr;
            }
            Ok(de)
        }
        GCurve::BSpline(s) => Ok(bspline_curve(w, s, interval)),
        _ => Err(Unwritable::Curve),
    }
}

/// A face's surface (form 1 for the analytic ones: location, axis and reference direction).
fn surface(w: &mut W, s: &GSurface) -> Result<usize, Unwritable> {
    let mut analytic = |typ: u32, p: &Placement, extra: &[f64]| {
        let (o, z, x) = axes(p);
        let (po, pz, px) = (w.point(o), w.direction(z), w.direction(x));
        let e: Vec<String> = extra.iter().map(|v| w.real(*v)).collect();
        let mut v = vec![whole(po)];
        match (typ, e.as_slice()) {
            (190, _) => v.extend([whole(pz), whole(px)]),
            (192, [r]) => v.extend([whole(pz), r.clone(), whole(px)]),
            (194, [r, a]) => v.extend([whole(pz), r.clone(), a.clone(), whole(px)]),
            (196, [r]) => v.extend([r.clone(), whole(pz), whole(px)]),
            (_, [r0, r1]) => v.extend([whole(pz), r0.clone(), r1.clone(), whole(px)]),
            _ => {}
        }
        w.add(typ, 1, v)
    };
    match s {
        GSurface::Plane { position } => Ok(analytic(190, position, &[])),
        GSurface::Cylinder { position, radius } => Ok(analytic(192, position, &[*radius])),
        GSurface::Cone {
            position,
            radius,
            semi_angle,
        } => Ok(analytic(194, position, &[*radius, semi_angle.to_degrees()])),
        GSurface::Sphere { position, radius } => Ok(analytic(196, position, &[*radius])),
        GSurface::Torus {
            position,
            major_radius,
            minor_radius,
        } => Ok(analytic(198, position, &[*major_radius, *minor_radius])),
        GSurface::BSpline(b) => {
            let nu = b.points.len();
            let nv = b.points.first().map_or(0, Vec::len);
            if nu == 0 || nv == 0 || b.points.iter().any(|r| r.len() != nv) {
                return Err(Unwritable::Surface);
            }
            let (ku, kv) = (
                full_knots(&b.u_knots, &b.u_multiplicities),
                full_knots(&b.v_knots, &b.v_multiplicities),
            );
            let wt = |i: usize, j: usize| {
                b.weights
                    .as_ref()
                    .and_then(|w| w.get(i)?.get(j).copied())
                    .unwrap_or(1.0)
            };
            let rational = (0..nu).any(|i| (0..nv).any(|j| (wt(i, j) - 1.0).abs() > 1e-12));
            let mut v = vec![
                whole(nu - 1),
                whole(nv - 1),
                whole(b.u_degree),
                whole(b.v_degree),
                "0".into(),
                "0".into(),
                if rational { "0" } else { "1" }.into(),
                "0".into(),
                "0".into(),
            ];
            v.extend(ku.iter().map(|x| w.real(*x)));
            v.extend(kv.iter().map(|x| w.real(*x)));
            // The first index runs fastest.
            for j in 0..nv {
                for i in 0..nu {
                    v.push(w.real(wt(i, j)));
                }
            }
            for j in 0..nv {
                for i in 0..nu {
                    let q = b
                        .points
                        .get(i)
                        .and_then(|r| r.get(j))
                        .copied()
                        .unwrap_or([0.0; 3]);
                    v.extend(w.coords(q));
                }
            }
            let range = |k: &[f64], d: usize, n: usize| {
                (
                    k.get(d).copied().unwrap_or(0.0),
                    k.get(n).copied().unwrap_or(1.0),
                )
            };
            let ((u0, u1), (v0, v1)) = (range(&ku, b.u_degree, nu), range(&kv, b.v_degree, nv));
            v.extend([u0, u1, v0, v1].map(real));
            Ok(w.add(128, 0, v))
        }
        _ => Err(Unwritable::Surface),
    }
}

/// A face's surface as IGES has it.
enum Form {
    /// A surface with an ISO 10303-42 form that is written as it stands.
    Placed(GSurface),
    /// A curve turned or extruded.
    Swept(Swept),
}

/// A profile and how it moves.
struct Swept {
    profile: GCurve,
    /// The profile's own parameters it runs over, for a spline.
    interval: [f64; 2],
    ends: [V3; 2],
    motion: Motion,
}

enum Motion {
    /// A whole turn about the axis through a point, in a direction.
    Turned(V3, V3),
    /// From the profile along a vector.
    Along(V3),
}

fn arr(v: Vec3) -> V3 {
    [v.x, v.y, v.z]
}

/// The curve of a turned or an extruded wall with its motion; `None` for any other procedural
/// surface, and for a profile with no entity of its own: a conic whose stated half-diameters are
/// not square.
fn swept(p: &Procedural) -> Option<Swept> {
    let over = p.net().domain();
    let v0 = over.y_interval().min();
    let (generator, range, motion) = match p.definition() {
        Definition::Revolution(r) => {
            let o = r.origin();
            let turned = Motion::Turned([o.x, o.y, o.z], arr(r.axis().as_vec()));
            (r.generator(), r.range(), turned)
        }
        Definition::Extrusion(e) => {
            // The profile stands where the wall starts, and the vector takes it to where it ends.
            let along = e.along() * over.y_interval().length();
            (e.generator(), e.range(), Motion::Along(arr(along)))
        }
        _ => return None,
    };
    let at = |t: f64| {
        let uv = match motion {
            Motion::Turned(..) => Point2::new(0.0, t),
            Motion::Along(_) => Point2::new(t, v0),
        };
        let q = p.point(uv);
        [q.x, q.y, q.z]
    };
    let ends = [at(range.min()), at(range.max())];
    // How far the profile is moved to where the wall starts.
    let moved = match (&motion, p.definition()) {
        (Motion::Along(_), Definition::Extrusion(e)) => e.along() * v0,
        _ => Vec3::ZERO,
    };
    let mut interval = [0.0, 1.0];
    let profile = match generator {
        Generator::Line { origin, direction } => GCurve::Line {
            origin: arr((origin + moved).to_vec()),
            vector: Vector {
                orientation: arr(direction),
                magnitude: direction.length(),
                scale: [1.0; 3],
            },
        },
        Generator::Conic { origin, a, b } => {
            let (la, lb) = (a.length(), b.length());
            // Square within 16 ε of the product, the bound the procedural kind itself uses.
            if !(la > 0.0 && lb > 0.0) || a.dot(b).abs() > 16.0 * f64::EPSILON * la * lb {
                return None;
            }
            let z = a.cross(b).normalized()?.as_vec();
            let position = Placement {
                origin: arr((origin + moved).to_vec()),
                axis: Some(arr(z)),
                ref_direction: Some(arr(a.normalized()?.as_vec())),
            };
            if (la - lb).abs() <= 16.0 * f64::EPSILON * la.max(lb) {
                GCurve::Circle {
                    position,
                    radius: la,
                }
            } else {
                GCurve::Ellipse {
                    position,
                    semi_axis_1: la,
                    semi_axis_2: lb,
                }
            }
        }
        Generator::Nurbs(n) => {
            interval = [n.domain().min(), n.domain().max()];
            match geometry::curve(&Curve::Nurbs(n)).ok()? {
                GCurve::BSpline(mut s) => {
                    for q in &mut s.points {
                        for (x, d) in q.iter_mut().zip(arr(moved)) {
                            *x += d;
                        }
                    }
                    GCurve::BSpline(s)
                }
                other => other,
            }
        }
        _ => return None,
    };
    Some(Swept {
        profile,
        interval,
        ends,
        motion,
    })
}

/// A turned (120) or extruded (122) wall: its profile, and its axis or where the profile's start
/// goes.
fn sweep(w: &mut W, s: &Swept) -> Result<usize, Unwritable> {
    let [a, b] = s.ends;
    let gap = sub(a, b);
    let closed = dot(gap, gap).sqrt() <= ZONE_DEFAULT;
    let profile = curve(w, &s.profile, s.interval, s.ends, closed)?;
    Ok(match s.motion {
        Motion::Turned(o, d) => {
            let (from, to) = (w.coords(o), w.coords(sub(o, d)));
            let axis = w.add(110, 0, from.into_iter().chain(to).collect());
            let turn = [real(0.0), real(core::f64::consts::TAU)];
            let [start, end] = turn;
            w.add(120, 0, vec![whole(axis), whole(profile), start, end])
        }
        Motion::Along(v) => {
            let to = w.coords([a[0] + v[0], a[1] + v[1], a[2] + v[2]]);
            let params = core::iter::once(whole(profile)).chain(to).collect();
            w.add(122, 0, params)
        }
    })
}

/// One face to write: the face, whether its natural normal points out of the material.
type FaceItem<'b> = (Face<'b>, bool);

/// The parameters of a shell (514): its faces, with their vertex list, edge list, loops and
/// faces written first.
#[allow(clippy::too_many_lines)]
fn shell(
    w: &mut W,
    b: &Brep,
    faces: &[FaceItem<'_>],
    painted: &BTreeMap<FaceId, &Colour>,
) -> Result<Vec<String>, BodyCause> {
    // The shell's vertices and edges, in first-use order.
    let mut vidx: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut verts: Vec<V3> = Vec::new();
    let mut eidx = BTreeMap::new();
    let mut edges = Vec::new();
    // Each face: surface, the IGES flag, whether loop 0 is the outer loop, and its loops as
    // (edge index, along the edge).
    let mut face_data = Vec::with_capacity(faces.len());
    for &(face, natural_out) in faces {
        let unwritable = |what| BodyCause::Unwritable {
            at: BrepEntity::Face(face.id()),
            what,
        };
        let swept = match face.surface() {
            Surface::Procedural(p) => swept(p),
            _ => None,
        };
        // A swept wall's normal is its definition's, which its entity has too.
        let (s, agrees) = match swept {
            Some(s) => (Form::Swept(s), true),
            None => (
                Form::Placed(geometry::surface(face.surface()).map_err(unwritable)?),
                geometry::surface_normal_agrees(face.surface()),
            ),
        };
        let outer_first = face.record().is_bounded_region() != Some(false);
        let mut loops: Vec<Vec<(usize, bool)>> = Vec::new();
        for lp in face.loops() {
            let mut l = Vec::new();
            for u in lp.uses() {
                let edge = u.edge();
                if matches!(u.geom(), UseGeom::Point(_))
                    || matches!(edge.geometry().shape, EdgeShape::Collapsed)
                {
                    continue;
                }
                let k = if let Some(&k) = eidx.get(&edge.id()) {
                    k
                } else {
                    for v in edge.ends() {
                        if let std::collections::btree_map::Entry::Vacant(e) = vidx.entry(v) {
                            let Some(vx) = b.vertex(v) else {
                                return Err(BodyCause::NotFinite);
                            };
                            let p = vx.point();
                            e.insert(verts.len());
                            verts.push([p.x, p.y, p.z]);
                        }
                    }
                    eidx.insert(edge.id(), edges.len());
                    edges.push(edge);
                    edges.len() - 1
                };
                l.push((k, u.sense() == Sense::Forward));
            }
            // The record's loops run counter-clockwise about the natural normal; IGES's about
            // the surface's.
            if !agrees {
                l.reverse();
                for x in &mut l {
                    x.1 = !x.1;
                }
            }
            if !l.is_empty() {
                loops.push(l);
            }
        }
        face_data.push((s, natural_out == agrees, outer_first, loops));
    }
    let mut vp = vec![whole(verts.len())];
    for v in &verts {
        vp.extend(w.coords(*v));
    }
    let vlist = w.add(502, 1, vp);
    let mut ep = vec![whole(edges.len())];
    for edge in &edges {
        let EdgeShape::Curve { curve: c, interval } = &edge.geometry().shape else {
            continue;
        };
        let unwritable = |what| BodyCause::Unwritable {
            at: BrepEntity::Edge(edge.id()),
            what,
        };
        let g = geometry::curve(c).map_err(unwritable)?;
        let [sv, tv] = edge.ends().map(|v| vidx.get(&v).copied().unwrap_or(0));
        let at = |i: usize| verts.get(i).copied().unwrap_or([0.0; 3]);
        let cd = curve(
            w,
            &g,
            [interval.min(), interval.max()],
            [at(sv), at(tv)],
            sv == tv,
        )
        .map_err(unwritable)?;
        ep.extend([
            whole(cd),
            whole(vlist),
            whole(sv + 1),
            whole(vlist),
            whole(tv + 1),
        ]);
    }
    let elist = w.add(504, 1, ep);
    let mut sp = vec![whole(face_data.len())];
    for ((s, flag, outer_first, loops), &(face, _)) in face_data.into_iter().zip(faces) {
        let sd = match &s {
            Form::Placed(s) => surface(w, s),
            Form::Swept(s) => sweep(w, s),
        };
        let sd = sd.map_err(|what| BodyCause::Unwritable {
            at: BrepEntity::Face(face.id()),
            what,
        })?;
        let mut lids = Vec::with_capacity(loops.len());
        for l in loops {
            let mut lp = vec![whole(l.len())];
            for (k, along) in l {
                lp.extend([
                    "0".into(),
                    whole(elist),
                    whole(k + 1),
                    if along { "1" } else { "0" }.into(),
                    "0".into(),
                ]);
            }
            lids.push(whole(w.add(508, 1, lp)));
        }
        let mut fp = vec![
            whole(sd),
            whole(lids.len()),
            if outer_first { "1" } else { "0" }.into(),
        ];
        fp.extend(lids);
        let fd = w.add(510, 1, fp);
        if let Some(c) = painted.get(&face.id()) {
            w.paint(fd, c);
        }
        sp.extend([whole(fd), if flag { "1" } else { "0" }.into()]);
    }
    Ok(sp)
}

/// The faces of a solid region's shell, each with its normal's side (the material is on the
/// shell's side of a face, so the natural normal points out of it when the material is behind).
fn solid_faces(sh: Shell<'_>) -> Vec<FaceItem<'_>> {
    sh.faces()
        .filter(|(f, _)| !sheet(*f))
        .map(|(f, side)| (f, side == FaceSide::Back))
        .collect()
}

/// The sheet faces of a shell, each once (a sheet face comes once per side, in face id order),
/// with its natural normal.
fn sheet_faces(sh: Shell<'_>) -> Vec<FaceItem<'_>> {
    let mut out: Vec<FaceItem<'_>> = Vec::new();
    for (f, _) in sh.faces().filter(|(f, _)| sheet(*f)) {
        if out.last().map(|(l, _)| l.id()) != Some(f.id()) {
            out.push((f, true));
        }
    }
    out
}

/// An independent, named entity, coloured `colour`: its name as a name property (406 form 15).
fn top_level(
    w: &mut W,
    typ: u32,
    form: u32,
    mut params: Vec<String>,
    name: &str,
    colour: Option<&Colour>,
) {
    let np = w.add(406, 15, vec!["1".into(), holl(name)]);
    params.extend(["0".into(), "1".into(), whole(np)]);
    let d = w.add(typ, form, params);
    if let Some(c) = colour {
        w.paint(d, c);
    }
    if let Some(ent) = w.get_mut(d) {
        ent.dependent = false;
        ent.label = name
            .chars()
            .filter(char::is_ascii_alphanumeric)
            .take(8)
            .collect();
    }
}

/// IGES 5.3 text, in millimetres, for `bodies`: each body's solid regions as manifold solid
/// B-reps (186), its sheets as open shells (514 form 2) and its closed surfaces as closed
/// shells (514 form 1).
///
/// `cx` serves the volume sign that tells a solid's outer shell from its voids' (only where a
/// region has several shells).
///
/// # Errors
///
/// [`IgesError::Nothing`] when no body has a face; [`IgesError::Body`] for a body that does not
/// write: a shell of wires or lone vertices, a surface or curve with no form (a blend's
/// wall, a parabola), a value that is not finite, or a region whose outer shell is not
/// certified. A body that is not certified is written, and [`Written::provenance`] says so.
pub fn write_bodies(
    bodies: &[Body<'_>],
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Written, IgesError> {
    let mut w = W {
        ents: Vec::new(),
        max_coord: 1.0,
        not_finite: false,
        colours: BTreeMap::new(),
    };
    let mut budget = cx.budget();
    let mut provenance = Provenance::default();
    for (i, eb) in bodies.iter().enumerate() {
        let fail = |cause| IgesError::Body { body: i, cause };
        let b = eb.body;
        if let Some((f, _)) = eb.faces.iter().find(|(f, _)| b.face(*f).is_none()) {
            return Err(fail(BodyCause::NotItsFace {
                at: BrepEntity::Face(*f),
            }));
        }
        let items = layout(b, &mut budget, cx.stop).map_err(fail)?;
        // the first colour named for a face is its own
        let mut painted: BTreeMap<FaceId, &Colour> = BTreeMap::new();
        for (f, c) in eb.faces {
            painted.entry(*f).or_insert(c);
        }
        for (outer, voids) in items.solids {
            let params = shell(&mut w, b, &solid_faces(outer), &painted).map_err(fail)?;
            let outer = w.add(514, 1, params);
            let mut p = vec![whole(outer), "1".into(), whole(voids.len())];
            for v in voids {
                let params = shell(&mut w, b, &solid_faces(v), &painted).map_err(fail)?;
                p.extend([whole(w.add(514, 1, params)), "1".into()]);
            }
            top_level(&mut w, 186, 0, p, eb.name, eb.colour);
        }
        for sh in items.sheets {
            let params = shell(&mut w, b, &sheet_faces(sh), &painted).map_err(fail)?;
            top_level(&mut w, 514, 2, params, eb.name, eb.colour);
        }
        for piece in items.pieces {
            let faces: Vec<FaceItem<'_>> = piece
                .faces
                .iter()
                .map(|&(f, side)| (f, side == FaceSide::Back))
                .collect();
            let params = shell(&mut w, b, &faces, &painted).map_err(fail)?;
            let form = if piece.closed { 1 } else { 2 };
            top_level(&mut w, 514, form, params, eb.name, eb.colour);
        }
        if w.not_finite {
            return Err(fail(BodyCause::NotFinite));
        }
        // What the body owes: every edge and vertex, written or not (a collapsed pole edge has
        // no IGES form, but its records are the body's). No net is written: a turned or an
        // extruded wall goes out as its definition, and any other procedural surface is refused.
        provenance.mark_body(b);
    }
    if w.ents.is_empty() {
        return Err(IgesError::Nothing);
    }
    let start = provenance.lines_within(72);
    Ok(Written {
        text: file_text(&w, &opts.file_name, &start),
        provenance,
    })
}

/// The global section's time stamp, `YYYYMMDD.HHNNSS`, from an ISO 8601 one.
fn stamp(t: &str) -> String {
    let t: String = t.chars().filter(char::is_ascii_digit).collect();
    match (t.get(..8), t.get(8..14)) {
        (Some(d), Some(h)) => format!("{d}.{h}"),
        _ => "20000101.000000".to_owned(),
    }
}

/// The file: start (its first line, then `start`'s), global, directory and parameter sections
/// and terminator.
fn file_text(w: &W, header: &FileName, start: &[String]) -> String {
    let mut out = String::new();
    let line = |out: &mut String, data: &str, sect: char, seq: usize| {
        writeln!(out, "{data:<72}{sect}{seq:>7}").ok();
    };
    line(&mut out, "solidcorex IGES export", 'S', 1);
    for (k, l) in start.iter().enumerate() {
        line(&mut out, l, 'S', k + 2);
    }
    let stamp = stamp(&header.time_stamp);
    let system = if header.originating_system.is_empty() {
        "solidcorex"
    } else {
        header.originating_system.as_str()
    };
    let g = [
        "1H,".to_owned(),
        "1H;".to_owned(),
        holl(system),
        holl(&header.name),
        holl(system),
        holl("solidcorex IGES 5.3"),
        "32".into(),
        "38".into(),
        "6".into(),
        "308".into(),
        "15".into(),
        holl(&header.name),
        real(1.0),
        "2".into(),
        holl("MM"),
        "1".into(),
        real(1.0),
        holl(&stamp),
        real(1e-6),
        real(w.max_coord),
        holl(&header.author.join(" ")),
        holl(&header.organization.join(" ")),
        "11".into(),
        "0".into(),
        holl(&stamp),
    ];
    let mut gseq = 0;
    for chunk in wrap(&g, ',', ';', 72) {
        gseq += 1;
        line(&mut out, &chunk, 'G', gseq);
    }
    let pdata: Vec<Vec<String>> = w
        .ents
        .iter()
        .map(|e| {
            let mut fields = vec![e.typ.to_string()];
            fields.extend(e.params.iter().cloned());
            wrap(&fields, ',', ';', 64)
        })
        .collect();
    let mut next = 1;
    let f8 = |x: usize| format!("{x:>8}");
    for (k, (e, p)) in w.ents.iter().zip(&pdata).enumerate() {
        // Status (IGES 5.3 §2.2.4.4.9): blank, subordinate switch, entity use, hierarchy. A
        // colour definition (314) is an independent entity with use flag 02, "definition"
        // (§4.76).
        let status = match (e.typ, e.dependent) {
            (314, _) => "00000200",
            (_, true) => "00010000",
            (_, false) => "00000000",
        };
        let typ = e.typ as usize;
        let a = format!(
            "{}{}{}{}{}{}{}{}{status}",
            f8(typ),
            f8(next),
            f8(0),
            f8(0),
            f8(0),
            f8(0),
            f8(e.xform),
            f8(0)
        );
        let colour = e.colour.map_or_else(|| "0".to_owned(), |d| format!("-{d}"));
        let b = format!(
            "{}{}{colour:>8}{}{}{}{}{:>8}{}",
            f8(typ),
            f8(0),
            f8(p.len()),
            f8(e.form as usize),
            f8(0),
            f8(0),
            e.label,
            f8(0)
        );
        line(&mut out, &a, 'D', 2 * k + 1);
        line(&mut out, &b, 'D', 2 * k + 2);
        next += p.len();
    }
    let mut pseq = 0;
    for (k, p) in pdata.iter().enumerate() {
        for l in p {
            pseq += 1;
            line(&mut out, &format!("{l:<64}{:>8}", 2 * k + 1), 'P', pseq);
        }
    }
    line(
        &mut out,
        &format!(
            "S{:>7}G{:>7}D{:>7}P{:>7}",
            1 + start.len(),
            gseq,
            2 * w.ents.len(),
            pseq
        ),
        'T',
        1,
    );
    out
}
