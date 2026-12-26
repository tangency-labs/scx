// Written for solidcorex. Apache-2.0.
//! Result relations (MR1, research 74; docs/02-testing.md §5, research 69 §6 P5): checks
//! that relate one result to another where no closed form says what either should be.
//!
//! A relation proves consistency, not correctness, so each one here is judged on bodies that
//! also pass the checker, and every tolerance comes from the bodies' own recorded accuracy
//! (never a loosening picked to pass):
//!
//! - **Equivariance** ([`equivariant`]): an operation on a moved, mirrored or scaled input
//!   gives the moved, mirrored or scaled result; on the way, the map itself must scale the
//!   volume by `s³`, the area by `s²` and carry the centroid ([`Map`], [`maps`]).
//! - **Order and idempotence** ([`all_same`], [`idempotent`]).
//! - **Cut then join** ([`cut_then_join`]): `(A − T) ∪ (A ∩ T)` is `A`, counts included.
//! - **Offset to first order** ([`offset_first_order`]): moving every boundary point by `d`
//!   along its normal changes the volume by `∫₀^d A(t) dt`, between `d A(0)` and `d A(d)`.
//! - **Round trips** ([`round_trip`]): save and load, export and import.
//! - **Split then stitch** ([`split_then_stitch`]): a body's faces as separate sheets,
//!   stitched, are the body.
//! - **Jitter** ([`jitter`]): a change of an input by `ε` changes the volume continuously.
//!
//! **The tolerance** ([`agree`]). Two bodies standing for one result each lie within their
//! accuracy `δ` of it: the largest recorded accuracy of a face (its uses, edges and
//! vertices) or the resolution's zone, whichever is larger. So they differ by at most
//! `δ = δa + δb` (plus any stated displacement: a map's rounding, a jitter) anywhere on the
//! boundary, and to first order:
//!
//! - volume by `A δ` (the boundary area swept by the displacement);
//! - area by `2 A δ / ρ`, the Steiner rate `dA/dδ = 2 ∫ H dA` of a ball with the body's
//!   volume-to-area ratio, `ρ = 3 V / A` (for a sheet, a disc's `ρ = √(A / π)`);
//! - centroid by `2 R A δ / V`, `R` the reach from the centroid to the box's far corner (the
//!   moment of the displaced layer, and the volume's change, both at most `R A δ`);
//!
//! each plus the integrals' own stated errors. Face, edge, vertex, solid-region and shell
//! counts must match exactly unless the relation says the topology may change.
//!
//! Every function returns an [`Outcome`]: an operation that refuses the base case means the
//! relation is not judged ([`Outcome::NotJudged`]); one that builds the base case and then
//! refuses a moved copy of it is a finding ([`Outcome::Broken`]), as is a result the
//! checker refuses.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeShape, Face, FaceId, LoopRecord, RegionId, ShellRecord,
    UseGeom, VertexId,
};
use scx_check::{Contacts, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface};

/// The integrals' relative accuracy: far tighter than any band, so their stated error
/// never decides a verdict.
pub const REL: f64 = 1e-9;

/// What a relation came to.
#[derive(Debug, Clone, PartialEq)]
pub enum Outcome {
    /// The relation holds.
    Holds,
    /// Not judged: the operation refused the base case (by the reason given).
    NotJudged(String),
    /// A finding: the relation fails, a moved copy is refused, or a result is invalid.
    Broken(String),
}

impl Outcome {
    /// Whether it is [`Outcome::Broken`].
    #[must_use]
    pub const fn is_broken(&self) -> bool {
        matches!(self, Self::Broken(_))
    }
}

impl fmt::Display for Outcome {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Holds => write!(f, "holds"),
            Self::NotJudged(s) => write!(f, "not judged: {s}"),
            Self::Broken(s) => write!(f, "BROKEN: {s}"),
        }
    }
}

/// What a body measures, for comparing with another.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measures {
    /// The volume of the solid regions (0 for a sheet) and its stated error.
    pub volume: f64,
    /// The volume's stated error.
    pub volume_err: f64,
    /// The boundary's area and its stated error.
    pub area: f64,
    /// The area's stated error.
    pub area_err: f64,
    /// The volume's centroid for a body with volume, else the area's.
    pub centroid: Point3,
    /// The centroid's stated error (the moments' and the measure's, propagated).
    pub centroid_err: f64,
    /// Faces.
    pub faces: usize,
    /// Edges.
    pub edges: usize,
    /// Vertices.
    pub vertices: usize,
    /// Solid regions.
    pub solids: usize,
    /// Shells of the solid regions.
    pub shells: usize,
    /// `δ`: the largest recorded accuracy of a face, or the zone, mm.
    pub accuracy: f64,
    /// The distance from the centroid to the far corner of the body's box, mm.
    pub reach: f64,
}

impl Measures {
    /// Whether the body has volume.
    #[must_use]
    pub fn is_solid(&self) -> bool {
        self.solids > 0 && self.volume != 0.0
    }

    /// The measures of this body moved by `map`: volume by `|s|³`, area by `s²`, the
    /// centroid mapped, every length and error scaled.
    #[must_use]
    pub fn mapped(&self, map: &Map) -> Self {
        let s = map.scale;
        Self {
            volume: self.volume * s * s * s,
            volume_err: self.volume_err * s * s * s,
            area: self.area * s * s,
            area_err: self.area_err * s * s,
            centroid: map.affine.apply(self.centroid),
            centroid_err: self.centroid_err * s,
            accuracy: self.accuracy * s,
            reach: self.reach * s,
            ..*self
        }
    }
}

fn doc_of(body: &Brep) -> Document {
    Document::with_resolution(body.resolution())
}

/// Whether `body` passes the checker: [`scx_check::check`] at [`Scope::Import`] with no
/// finding and nothing undecided, and, with a solid region, [`scx_check::contract`] (a
/// shell whose sign the enclosure cannot settle is judged on by its measure, as the Boolean
/// algebra suite does).
///
/// # Errors
///
/// What the checker found.
pub fn valid(body: &Brep) -> Result<(), String> {
    if body.faces().len() == 0 {
        return Ok(());
    }
    let doc = doc_of(body);
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found =
        scx_check::check(body, &mut cx, Scope::Import).map_err(|e| format!("check: {e:?}"))?;
    if !found.list.is_empty() || !found.undecided.is_empty() {
        return Err(format!(
            "check: {} findings ({:?}), {} undecided ({:?})",
            found.list.len(),
            found.list.first(),
            found.undecided.len(),
            found.undecided.first()
        ));
    }
    if body.regions().any(scx_brep::Region::is_solid) {
        match scx_check::contract(body, &mut cx, Contacts::Radial) {
            Ok(_)
            | Err(scx_check::ContractError::Mass(scx_mass::MassError::Unsupported(
                scx_mass::MassUnsupported::SignUndecided { .. },
            ))) => {}
            Err(e) => return Err(format!("contract: {e:?}")),
        }
    }
    Ok(())
}

/// `δ`: the largest recorded accuracy of `body`'s faces, or its zone.
#[must_use]
pub fn accuracy(body: &Brep) -> f64 {
    body.faces()
        .filter_map(Face::accuracy)
        .map(|a| a.length().mm())
        .fold(body.resolution().zone().mm(), f64::max)
}

fn extent(body: &Brep) -> Option<Extent3d> {
    let mut boxes = body.faces().filter_map(Face::bounding_box);
    let first = boxes.next()?;
    Some(boxes.fold(first, Extent3d::union))
}

fn norm(v: Vec3) -> f64 {
    (v.x * v.x + v.y * v.y + v.z * v.z).sqrt()
}

/// `body`'s measures, after [`valid`].
///
/// # Errors
///
/// The checker's finding, or the integrals' refusal.
pub fn measure(body: &Brep) -> Result<Measures, String> {
    valid(body)?;
    let solids: Vec<_> = body.regions().filter(|r| r.is_solid()).collect();
    let (faces, edges, vertices) = (
        body.faces().len(),
        body.edges().len(),
        body.vertices().count(),
    );
    let shells = solids.iter().map(|r| r.shells().count()).sum::<usize>();
    let accuracy = accuracy(body);
    if faces == 0 {
        return Ok(Measures {
            volume: 0.0,
            volume_err: 0.0,
            area: 0.0,
            area_err: 0.0,
            centroid: Point3::ORIGIN,
            centroid_err: 0.0,
            faces,
            edges,
            vertices,
            solids: solids.len(),
            shells,
            accuracy,
            reach: 0.0,
        });
    }
    let acc = RelAccuracy::new(REL).map_err(|e| format!("mass: {e:?}"))?;
    let m = scx_mass::mass(
        body,
        &MassSpec::new(acc),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("mass: {e:?}"))?;
    let solid = !solids.is_empty() && m.volume != 0.0;
    let (centroid, centroid_err, about_err) = if solid {
        let c = m.about + m.first / m.volume;
        (
            c,
            norm(m.error.first) / m.volume.abs(),
            m.error.volume / m.volume.abs(),
        )
    } else if m.area != 0.0 {
        let c = m.about + m.area_first / m.area;
        (c, norm(m.error.area_first) / m.area, m.error.area / m.area)
    } else {
        (m.about, 0.0, 0.0)
    };
    let reach = extent(body).map_or(0.0, |e| {
        let (lo, hi) = (e.min(), e.max());
        let far = Vec3::new(
            (centroid.x - lo.x).abs().max((hi.x - centroid.x).abs()),
            (centroid.y - lo.y).abs().max((hi.y - centroid.y).abs()),
            (centroid.z - lo.z).abs().max((hi.z - centroid.z).abs()),
        );
        norm(far)
    });
    Ok(Measures {
        volume: m.volume,
        volume_err: m.error.volume,
        area: m.area,
        area_err: m.error.area,
        centroid,
        // c = about + first / V: the first moment's error over V, and V's error moving
        // `first / V` by at most its share of the reach.
        centroid_err: centroid_err + about_err * reach,
        faces,
        edges,
        vertices,
        solids: solids.len(),
        shells,
        accuracy,
        reach,
    })
}

/// The bands two measures of one result may differ by, with `slack` mm of displacement
/// besides their accuracies (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bands {
    /// Volume, mm³.
    pub volume: f64,
    /// Area, mm².
    pub area: f64,
    /// Centroid, mm.
    pub centroid: f64,
}

/// The bands for `a` against `b` (module docs).
#[must_use]
pub fn bands(a: &Measures, b: &Measures, slack: f64) -> Bands {
    let delta = a.accuracy + b.accuracy + slack;
    let area = a.area.max(b.area);
    let volume = a.volume.abs().max(b.volume.abs());
    let solid = a.is_solid() || b.is_solid();
    let rho = if solid && area > 0.0 {
        3.0 * volume / area
    } else {
        (area / core::f64::consts::PI).sqrt()
    };
    let reach = a.reach.max(b.reach);
    let steiner = if rho > 0.0 {
        2.0 * area * delta / rho
    } else {
        0.0
    };
    let centroid_shift = if solid && volume > 0.0 {
        2.0 * reach * area * delta / volume
    } else if area > 0.0 {
        2.0 * reach * steiner / area
    } else {
        0.0
    };
    Bands {
        volume: area * delta + a.volume_err + b.volume_err,
        area: steiner + a.area_err + b.area_err,
        centroid: centroid_shift + a.centroid_err + b.centroid_err,
    }
}

/// Whether `a` and `b` measure one result: volume, area and centroid within [`bands`] with
/// `slack`, and, with `topology`, the same counts.
///
/// # Errors
///
/// The first difference, with its band.
pub fn agree(a: &Measures, b: &Measures, slack: f64, topology: bool) -> Result<(), String> {
    let band = bands(a, b, slack);
    let dv = (a.volume - b.volume).abs();
    if dv > band.volume || !dv.is_finite() {
        return Err(format!(
            "volume {} vs {} (differ {dv:.3e}, band {:.3e})",
            a.volume, b.volume, band.volume
        ));
    }
    let da = (a.area - b.area).abs();
    if da > band.area || !da.is_finite() {
        return Err(format!(
            "area {} vs {} (differ {da:.3e}, band {:.3e})",
            a.area, b.area, band.area
        ));
    }
    let dc = norm(a.centroid - b.centroid);
    if dc > band.centroid || !dc.is_finite() {
        return Err(format!(
            "centroid {:?} vs {:?} (differ {dc:.3e}, band {:.3e})",
            a.centroid, b.centroid, band.centroid
        ));
    }
    if topology {
        let counts = |m: &Measures| (m.faces, m.edges, m.vertices, m.solids, m.shells);
        if counts(a) != counts(b) {
            return Err(format!(
                "counts (faces, edges, vertices, solids, shells) {:?} vs {:?}",
                counts(a),
                counts(b)
            ));
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------
// Maps

/// A similarity to move a case by: an affine map with its uniform scale.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Map {
    /// Its name in a report.
    pub name: &'static str,
    /// The map.
    pub affine: Affine,
    /// Its scale `s > 0` (a mirror has scale 1).
    pub scale: f64,
}

impl Map {
    /// The identity.
    pub const IDENTITY: Self = Self {
        name: "identity",
        affine: Affine::IDENTITY,
        scale: 1.0,
    };

    /// A point's image.
    #[must_use]
    pub fn point(&self, p: Point3) -> Point3 {
        self.affine.apply(p)
    }

    /// A direction's image (not normalised; a similarity scales it by `s`).
    #[must_use]
    pub fn vector(&self, v: Vec3) -> Vec3 {
        self.affine.apply_vec(v)
    }

    /// A length's image, mm.
    #[must_use]
    pub fn length(&self, l: f64) -> f64 {
        l * self.scale
    }

    /// Whether the map reverses orientation.
    #[must_use]
    pub fn mirrors(&self) -> bool {
        let (x, y, z) = (
            self.affine.x_axis(),
            self.affine.y_axis(),
            self.affine.z_axis(),
        );
        x.dot(y.cross(z)) < 0.0
    }

    /// How far rounding in the map may move a point of a body measured `m`: each image
    /// coordinate is three products and a sum, so a few units of rounding of the largest
    /// magnitude the image reaches.
    #[must_use]
    pub fn rounding(&self, m: &Measures) -> f64 {
        let c = m.centroid;
        let far = norm(Vec3::new(c.x, c.y, c.z)) + m.reach;
        let reach = self.scale * far + norm(self.affine.translation_part());
        4.0 * f64::EPSILON * reach
    }
}

/// A rotation by 0.7 rad about an oblique axis through `(1, -2, 3)`, then a translation.
///
/// # Panics
///
/// Never: the maps are fixed and regular.
#[must_use]
#[allow(clippy::missing_panics_doc)]
pub fn turned() -> Map {
    let r = Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7)
        .unwrap_or(Affine::IDENTITY);
    Map {
        name: "turned",
        affine: Affine::translation(Vec3::new(3.0, -4.0, 5.0)) * r,
        scale: 1.0,
    }
}

/// A reflection in the oblique plane through `(1, 2, -1)` with normal `(1, 1, 2)`.
#[must_use]
pub fn mirrored() -> Map {
    Map {
        name: "mirrored",
        affine: Affine::reflection(Point3::new(1.0, 2.0, -1.0), Vec3::new(1.0, 1.0, 2.0))
            .unwrap_or(Affine::IDENTITY),
        scale: 1.0,
    }
}

/// A uniform scaling by `factor` about `(1, 2, 3)`.
#[must_use]
pub fn scaled(name: &'static str, factor: f64) -> Map {
    Map {
        name,
        affine: Affine::uniform_scaling(Point3::new(1.0, 2.0, 3.0), factor)
            .unwrap_or(Affine::IDENTITY),
        scale: factor,
    }
}

/// A translation a million millimetres out on each axis, after [`turned`].
#[must_use]
pub fn far() -> Map {
    let t = turned();
    Map {
        name: "far",
        affine: Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6)) * t.affine,
        scale: 1.0,
    }
}

/// The maps of the fast tier: turned, mirrored, scaled by 3 and by 0.3.
#[must_use]
pub fn maps() -> Vec<Map> {
    vec![
        turned(),
        mirrored(),
        scaled("scaled x3", 3.0),
        scaled("scaled x0.3", 0.3),
    ]
}

/// The wide sweeps' maps: [`maps`] and [`far`].
#[must_use]
pub fn wide_maps() -> Vec<Map> {
    let mut m = maps();
    m.push(far());
    m
}

/// `body` moved by `map`, in its own resolution.
///
/// # Errors
///
/// The transform's or the finish's refusal.
pub fn moved(body: &Brep, map: &Map) -> Result<Brep, String> {
    let doc = doc_of(body);
    let mut d = body.edit();
    d.transform(&map.affine, &doc)
        .map_err(|e| format!("transform: {e:?}"))?;
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish after transform: {:?}", u.cause))
}

/// `body` with the frame of every cylinder slid `by` along its axis, and the trims written again: the
/// same solid, its walls' heights counted from elsewhere.
///
/// # Errors
///
/// A frame's, a trim's fit's or the finish's refusal.
pub fn walls_from_afar(body: &Brep, by: f64) -> Result<Brep, String> {
    let doc = doc_of(body);
    let mut d = body.edit();
    for face in body.faces() {
        let Surface::Cylinder(c) = face.surface() else {
            continue;
        };
        let (at, z) = (c.frame(), c.frame().z().as_vec());
        let frame = Frame::new(at.origin() + z * by, z, at.x().as_vec()).ok_or("frame")?;
        let wall = Cylinder::new(frame, c.radius(), c.sense()).map_err(|x| format!("{x:?}"))?;
        let wall = Surface::Cylinder(wall);
        let written = trims_on(&d, face, &wall, doc)?;
        let record = d.face_mut(face.id()).ok_or("face")?;
        record.surface = wall;
        record.loops = written;
        record.made_over = None;
    }
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish from afar: {:?}", u.cause))
}

/// `body` with every cylinder's seam at unit speed on a line that starts `by` before it, and the trims
/// written again: the same solid, the places on its seams told by parameters from `by` up.
///
/// # Errors
///
/// A line's, a trim's fit's or the finish's refusal.
pub fn seams_from_afar(body: &Brep, by: f64) -> Result<Brep, String> {
    let doc = doc_of(body);
    let mut d = body.edit();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in body.edges() {
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = e.shape()
        else {
            continue;
        };
        let on: BTreeSet<FaceId> = e.uses().map(|u| u.face().id()).collect();
        let wall = |&f: &FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
        };
        if on.len() != 1 || !on.iter().all(wall) {
            continue;
        }
        let speed = l.direction().length();
        let along = l.direction() / speed;
        let line = Line::new(l.point(interval.min()) - along * by, along)
            .map_err(|x| format!("line: {x:?}"))?;
        let length = (interval.max() - interval.min()) * speed;
        let interval = Extent1d::new(by, by + length).ok_or("interval")?;
        d.edge_mut(e.id()).ok_or("edge")?.shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        };
        faces.extend(on);
    }
    for id in faces {
        let face = body.face(id).ok_or("face")?;
        let written = trims_on(&d, face, face.surface(), doc)?;
        d.face_mut(id).ok_or("face")?.loops = written;
    }
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish from afar: {:?}", u.cause))
}

/// The loops of `face` with their trims written on `surface`.
fn trims_on(
    d: &Draft,
    face: Face<'_>,
    surface: &Surface,
    doc: Document,
) -> Result<Vec<LoopRecord>, String> {
    let loops: Vec<Vec<_>> = face
        .loops()
        .map(|l| l.uses().map(|u| (u.edge().id(), u.sense())).collect())
        .collect();
    d.fitted_loops(
        surface,
        &loops,
        &[],
        &doc,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(written, _)| written)
    .map_err(|x| format!("trims: {x:?}"))
}

/// `body` with every edge on an arc stored as its exact rational net, over the same interval, and
/// the trims beside it written again.
///
/// # Errors
///
/// The net's, a trim's fit's or the finish's refusal.
pub fn arcs_as_nets(body: &Brep) -> Result<Brep, String> {
    let doc = doc_of(body);
    let mut d = body.edit();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !matches!(curve, Curve::Circle(_)) {
            continue;
        }
        let net = curve
            .nurbs_over(*interval)
            .map_err(|x| format!("net: {x:?}"))?;
        let geom = d.edge_mut(e.id()).ok_or("edge")?;
        geom.shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(net)),
            interval: *interval,
        };
        faces.extend(e.uses().map(|u| u.face().id()));
    }
    for id in faces {
        let face = body.face(id).ok_or("face")?;
        let written = trims_on(&d, face, face.surface(), doc)?;
        d.face_mut(id).ok_or("face")?.loops = written;
    }
    d.finish(&doc)
        .map(|(b, _)| b)
        .map_err(|u| format!("finish as nets: {:?}", u.cause))
}

/// The scaling relation of `map` on `body` alone: the moved body is valid and measures
/// `|s|³ V`, `s² A`, the centroid mapped, counts kept. Returns the moved body's measures.
///
/// # Errors
///
/// The finding.
pub fn scales(body: &Brep, m: &Measures, map: &Map) -> Result<(Brep, Measures), String> {
    let b = moved(body, map)?;
    let mb = measure(&b).map_err(|e| format!("moved body: {e}"))?;
    let want = m.mapped(map);
    agree(&want, &mb, map.rounding(m), true)
        .map_err(|e| format!("{} map of a body: {e}", map.name))?;
    Ok((b, mb))
}

/// Equivariance: `op` on `x` moved by `map` gives `op(x)` moved by `map`, and both are
/// valid. `op` takes the map so it can carry its parameters (a radius scales; a point picks
/// its image); ids survive a transform, so asks by id need nothing.
pub fn equivariant<F>(x: &Brep, map: &Map, op: F) -> Outcome
where
    F: Fn(&Brep, &Map) -> Result<Brep, String>,
{
    placed(map, |m| {
        if m == &Map::IDENTITY {
            op(x, m)
        } else {
            let xm = moved(x, m).map_err(|e| format!("{} input: {e}", m.name))?;
            op(&xm, m)
        }
    })
}

/// Equivariance of a construction: `build(map)` (its frame, points and sizes carried by
/// `map`) is `build(identity)` moved by `map`. A `build` that cannot carry a map (a
/// constructor's frame is right-handed, so a mirror has no image) answers `None` for it:
/// not judged.
pub fn placed<F>(map: &Map, build: F) -> Outcome
where
    F: Fn(&Map) -> Result<Brep, String>,
{
    let r0 = match build(&Map::IDENTITY) {
        Ok(b) => b,
        Err(e) => return Outcome::NotJudged(format!("base refused: {e}")),
    };
    let m0 = match measure(&r0) {
        Ok(m) => m,
        Err(e) => return Outcome::Broken(format!("base result: {e}")),
    };
    let r1 = match build(map) {
        Ok(b) => b,
        Err(e) if e.starts_with(NO_IMAGE) => return Outcome::NotJudged(e),
        Err(e) => {
            return Outcome::Broken(format!(
                "refused on the {} copy of a case that builds: {e}",
                map.name
            ));
        }
    };
    let m1 = match measure(&r1) {
        Ok(m) => m,
        Err(e) => return Outcome::Broken(format!("{} result: {e}", map.name)),
    };
    let mr = match scales(&r0, &m0, map) {
        Ok((_, m)) => m,
        Err(e) => return Outcome::Broken(e),
    };
    match agree(&mr, &m1, map.rounding(&m0), true) {
        Ok(()) => Outcome::Holds,
        Err(e) => Outcome::Broken(format!("op({} x) vs {} op(x): {e}", map.name, map.name)),
    }
}

/// The start of the refusal a [`placed`] build gives for a map it cannot carry.
pub const NO_IMAGE: &str = "no image under this map";

/// Every result is the same body (by [`agree`], counts included): an order of the asks
/// that should not matter, an operation's repeat. `NotJudged` when every one refuses;
/// `Broken` when some refuse and others build.
pub fn all_same(results: &[(&str, Result<Brep, String>)]) -> Outcome {
    let mut built: Vec<(&str, Measures)> = Vec::new();
    let mut refused: Vec<String> = Vec::new();
    for (name, r) in results {
        match r {
            Ok(b) => match measure(b) {
                Ok(m) => built.push((name, m)),
                Err(e) => return Outcome::Broken(format!("{name}: {e}")),
            },
            Err(e) => refused.push(format!("{name}: {e}")),
        }
    }
    let Some(&(first, ref m0)) = built.first() else {
        return Outcome::NotJudged(refused.join("; "));
    };
    if !refused.is_empty() {
        return Outcome::Broken(format!(
            "{first} builds, but refused: {}",
            refused.join("; ")
        ));
    }
    for (name, m) in built.iter().skip(1) {
        if let Err(e) = agree(m0, m, 0.0, true) {
            return Outcome::Broken(format!("{first} vs {name}: {e}"));
        }
    }
    Outcome::Holds
}

/// Idempotence: `op(op(x))` is `op(x)`.
pub fn idempotent<F>(x: &Brep, op: F) -> Outcome
where
    F: Fn(&Brep) -> Result<Brep, String>,
{
    let once = match op(x) {
        Ok(b) => b,
        Err(e) => return Outcome::NotJudged(format!("base refused: {e}")),
    };
    let twice = op(&once);
    all_same(&[("once", Ok(once)), ("twice", twice)])
}

/// Cut then join: `join(cut(a, t), common(a, t))` is `a`, volume, area, centroid and counts
/// (69 P5: the face count as well as the volume).
pub fn cut_then_join<B>(a: &Brep, tool: &Brep, cut: B, common: B, join: B) -> Outcome
where
    B: Fn(&Brep, &Brep) -> Result<Brep, String>,
{
    let ma = match measure(a) {
        Ok(m) => m,
        Err(e) => return Outcome::Broken(format!("input: {e}")),
    };
    let (outside, inside) = match (cut(a, tool), common(a, tool)) {
        (Ok(o), Ok(i)) => (o, i),
        (Err(e), _) | (_, Err(e)) => return Outcome::NotJudged(format!("parts refused: {e}")),
    };
    let whole = match join(&outside, &inside) {
        Ok(b) => b,
        Err(e) => {
            return Outcome::Broken(format!("the parts build but their join refused: {e}"));
        }
    };
    match measure(&whole) {
        Ok(mw) => match agree(&ma, &mw, 0.0, true) {
            Ok(()) => Outcome::Holds,
            Err(e) => Outcome::Broken(format!("joined vs input: {e}")),
        },
        Err(e) => Outcome::Broken(format!("joined: {e}")),
    }
}

/// The offset relation: `off(x, d)` moves every boundary point `d` along its normal, so
/// `V(d) − V(0) = ∫₀^d A(t) dt` lies between `d A(0)` and `d A(d)` (with `A(t)` monotone
/// over the step, which a small step gives), widened by both bodies' accuracies.
pub fn offset_first_order<F>(x: &Brep, d: f64, off: F) -> Outcome
where
    F: Fn(&Brep, f64) -> Result<Brep, String>,
{
    let m0 = match measure(x) {
        Ok(m) => m,
        Err(e) => return Outcome::Broken(format!("input: {e}")),
    };
    let moved = match off(x, d) {
        Ok(b) => b,
        Err(e) => return Outcome::NotJudged(format!("offset refused: {e}")),
    };
    let m1 = match measure(&moved) {
        Ok(m) => m,
        Err(e) => return Outcome::Broken(format!("offset result: {e}")),
    };
    let grown = m1.volume - m0.volume;
    let (lo, hi) = {
        let (p, q) = (d * m0.area, d * m1.area);
        (p.min(q), p.max(q))
    };
    // Each body within its accuracy of the true one: a volume band of A δ each, plus the
    // areas' errors carried by d and the volumes' own.
    let slack = m0.area * m0.accuracy
        + m1.area * m1.accuracy
        + d.abs() * (m0.area_err + m1.area_err)
        + m0.volume_err
        + m1.volume_err;
    if grown < lo - slack || grown > hi + slack {
        return Outcome::Broken(format!(
            "offset {d}: volume grew {grown} outside [{lo}, {hi}] ± {slack:.3e} (areas {} to {})",
            m0.area, m1.area
        ));
    }
    Outcome::Holds
}

/// A round trip: `back(x)` (written and read, saved and loaded) is `x`.
pub fn round_trip<F>(x: &Brep, back: F) -> Outcome
where
    F: Fn(&Brep) -> Result<Brep, String>,
{
    let m0 = match measure(x) {
        Ok(m) => m,
        Err(e) => return Outcome::Broken(format!("input: {e}")),
    };
    let y = match back(x) {
        Ok(b) => b,
        Err(e) => return Outcome::Broken(format!("round trip refused: {e}")),
    };
    match measure(&y) {
        Ok(m1) => match agree(&m0, &m1, 0.0, true) {
            Ok(()) => Outcome::Holds,
            Err(e) => Outcome::Broken(format!("round trip: {e}")),
        },
        Err(e) => Outcome::Broken(format!("read back: {e}")),
    }
}

/// `body`'s faces, each its own sheet body (one shell in the outside on both sides), in
/// face order, sharing nothing.
///
/// # Errors
///
/// A draft's refusal.
pub fn explode(body: &Brep) -> Result<Vec<Brep>, String> {
    let doc = doc_of(body);
    body.faces()
        .map(|f| {
            let mut d = Draft::new();
            let shell = d
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(|e| format!("{e:?}"))?;
            let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
            let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
            let mut rec = f.record().clone();
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                let e = u.edge;
                if let Some(&x) = es.get(&e) {
                    u.edge = x;
                    continue;
                }
                let mut g = body
                    .edge(e)
                    .ok_or_else(|| format!("no edge {e:?}"))?
                    .geometry()
                    .clone();
                for end in &mut g.ends {
                    let v = *end;
                    let x = if let Some(&x) = vs.get(&v) {
                        x
                    } else {
                        let r = body
                            .vertex(v)
                            .ok_or_else(|| format!("no vertex {v:?}"))?
                            .record()
                            .clone();
                        let x = d.add_vertex(r).map_err(|e| format!("{e:?}"))?;
                        vs.insert(v, x);
                        x
                    };
                    *end = x;
                }
                let x = d.add_edge(g).map_err(|e| format!("{e:?}"))?;
                es.insert(e, x);
                u.edge = x;
            }
            rec.sides = [shell, shell];
            d.add_face(rec).map_err(|e| format!("{e:?}"))?;
            d.finish(&doc)
                .map(|(b, _)| b)
                .map_err(|u| format!("sheet: {:?}", u.cause))
        })
        .collect()
}

/// Split then stitch: `body`'s faces as separate sheets ([`explode`]), stitched, are `body`.
pub fn split_then_stitch<F>(body: &Brep, stitch: F) -> Outcome
where
    F: Fn(&[Brep]) -> Result<Brep, String>,
{
    let sheets = match explode(body) {
        Ok(s) => s,
        Err(e) => return Outcome::Broken(format!("explode: {e}")),
    };
    round_trip(body, |_| stitch(&sheets))
}

/// Jitter: `build(ε)` against `build(0)`, where `ε` moves no boundary point more than
/// `moves` mm: the volume, area and centroid change within that displacement and the
/// bodies' accuracies (the topology may change where a contact appears, so counts are not
/// asked). A refusal of one side only is a finding.
pub fn jitter<F>(build: F, eps: f64, moves: f64) -> Outcome
where
    F: Fn(f64) -> Result<Brep, String>,
{
    let (a, b) = (build(0.0), build(eps));
    match (&a, &b) {
        (Err(e), Err(_)) => return Outcome::NotJudged(format!("both refused: {e}")),
        (Ok(_), Err(e)) => return Outcome::Broken(format!("jittered by {eps} refused: {e}")),
        (Err(e), Ok(_)) => {
            return Outcome::Broken(format!("refused unjittered, builds jittered: {e}"));
        }
        (Ok(_), Ok(_)) => {}
    }
    let (Ok(a), Ok(b)) = (a, b) else {
        return Outcome::NotJudged(String::new());
    };
    let (ma, mb) = match (measure(&a), measure(&b)) {
        (Ok(x), Ok(y)) => (x, y),
        (Err(e), _) => return Outcome::Broken(format!("unjittered: {e}")),
        (_, Err(e)) => return Outcome::Broken(format!("jittered: {e}")),
    };
    match agree(&ma, &mb, moves, false) {
        Ok(()) => Outcome::Holds,
        Err(e) => Outcome::Broken(format!("jitter {eps}: {e}")),
    }
}

/// A resolution's zone, mm (for callers stating a jitter's displacement in zones).
#[must_use]
pub fn zone(res: Resolution) -> f64 {
    res.zone().mm()
}

// ---------------------------------------------------------------------------------------
// Shapes

fn e(x: impl fmt::Debug) -> String {
    format!("{x:?}")
}

/// The relations' stock solids, each from a constructor ([`crate::bodies::made`]) at an
/// oblique frame: a block, a cylinder, a cone's frustum, a sphere, a torus, and an extruded
/// slot (lines and arcs) with a round hole.
///
/// # Errors
///
/// A constructor's refusal (none, for these sizes).
pub fn shapes(doc: &Document) -> Result<Vec<(&'static str, Brep)>, String> {
    use crate::bodies::made::{self, Region, Segment, Span};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    let mm = Length::from_mm;
    let f = Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.2, -0.3, 1.0),
        Vec3::new(1.0, 0.4, 0.1),
    )
    .ok_or("frame")?;
    let p = Point2::new;
    let slot = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(10.0, 3.0), p(10.0, 0.0), p(10.0, 6.0), Sense::Forward),
            Segment::line(p(10.0, 6.0), p(0.0, 6.0)),
            Segment::arc(p(0.0, 3.0), p(0.0, 6.0), p(0.0, 0.0), Sense::Forward),
        ],
        vec![vec![Segment::circle(p(5.0, 3.0), 1.5, Sense::Reversed)]],
        doc.resolution(),
    )
    .map_err(e)?;
    Ok(vec![
        (
            "block",
            made::block(&f, [mm(10.0), mm(6.0), mm(4.0)], doc)
                .map_err(e)?
                .body,
        ),
        (
            "cylinder",
            made::cylinder(&f, mm(3.0), mm(7.0), doc).map_err(e)?.body,
        ),
        (
            "frustum",
            made::cone(&f, [mm(4.0), mm(2.0)], mm(5.0), doc)
                .map_err(e)?
                .body,
        ),
        ("sphere", made::sphere(&f, mm(3.5), doc).map_err(e)?.body),
        (
            "torus",
            made::torus(&f, mm(6.0), mm(1.5), doc).map_err(e)?.body,
        ),
        (
            "slot",
            made::extrude(&slot, &f, Span::new(mm(0.0), mm(3.0)), doc)
                .map_err(e)?
                .body,
        ),
    ])
}

// ---------------------------------------------------------------------------------------
// Sweeps with known failures

/// A known failure: the cases it covers, its cause and the row that fixes it.
#[derive(Debug, Clone, Copy)]
pub struct Known {
    /// The case labels it covers, as [`Sweep::case`] is given them: exact, or with one `*`
    /// standing for any run of characters.
    pub case: &'static str,
    /// Why it fails.
    pub cause: &'static str,
    /// The proposed row.
    pub row: &'static str,
}

impl Known {
    /// Whether it covers `label`.
    #[must_use]
    pub fn covers(&self, label: &str) -> bool {
        match self.case.split_once('*') {
            Some((head, tail)) => {
                label.len() >= head.len() + tail.len()
                    && label.starts_with(head)
                    && label.ends_with(tail)
            }
            None => self.case == label,
        }
    }
}

/// A sweep of relation cases: counts each outcome and reports every new break. A case a
/// [`Known`] covers still runs: its break is counted as known, and its holding is reported
/// as stale (the fix landed; take the entry out).
#[derive(Debug, Default)]
pub struct Sweep {
    /// Cases that held.
    pub held: usize,
    /// Cases not judged, with why.
    pub not_judged: Vec<(String, String)>,
    /// New breaks.
    pub broken: Vec<(String, String)>,
    /// Known breaks, with the row that fixes each.
    pub known: Vec<(String, &'static str)>,
    /// Known cases that now hold.
    pub stale: Vec<String>,
}

impl Sweep {
    /// Runs `case` under `label`, judged against `known`.
    pub fn case(&mut self, known: &[Known], label: &str, case: impl FnOnce() -> Outcome) {
        let k = known.iter().find(|k| k.covers(label));
        match (case(), k) {
            (Outcome::Holds, None) => self.held += 1,
            (Outcome::Holds, Some(_)) => self.stale.push(label.to_string()),
            (Outcome::NotJudged(s), _) => self.not_judged.push((label.to_string(), s)),
            (Outcome::Broken(_), Some(k)) => self.known.push((label.to_string(), k.row)),
            (Outcome::Broken(s), None) => self.broken.push((label.to_string(), s)),
        }
    }

    /// Whether nothing new broke and no known entry is stale.
    #[must_use]
    pub fn clean(&self) -> bool {
        self.broken.is_empty() && self.stale.is_empty()
    }

    /// The report: one line of counts, then each break, stale entry and case not judged.
    #[must_use]
    pub fn report(&self, name: &str) -> String {
        use fmt::Write as _;
        let mut s = format!(
            "{name}: {} held, {} broken, {} known, {} stale, {} not judged",
            self.held,
            self.broken.len(),
            self.known.len(),
            self.stale.len(),
            self.not_judged.len(),
        );
        for (l, w) in &self.broken {
            write!(s, "\n  BROKEN {l}: {w}").ok();
        }
        for l in &self.stale {
            write!(s, "\n  STALE known entry, now holds: {l}").ok();
        }
        for (l, r) in &self.known {
            write!(s, "\n  known {l} ({r})").ok();
        }
        for (l, w) in &self.not_judged {
            write!(s, "\n  not judged {l}: {w}").ok();
        }
        s
    }
}

/// How far into its face, of the way to the middle of its box, [`turn_at`] reads a normal: past
/// the rounding of the foot, which may put it on the other side of a knot at the joint.
const INSIDE: f64 = 1e-7;

/// The angle, in radians, between the normals of the two faces of `b` that meet in the edge from
/// `at` to `to` (either way round, each end within `near`), read at `at`; `None` where no edge of
/// two faces joins the two points, or a face has no normal there. A smooth joint kept as an edge
/// has none to speak of; a real crease has the angle its shape gives it.
#[must_use]
pub fn turn_at(b: &Brep, at: Point3, to: Point3, near: f64) -> Option<f64> {
    let is = |p: Point3, q: Point3| p.distance(q) <= near;
    let edge = b.edges().find(|e| {
        let (s, t) = (e.start().point(), e.end().point());
        (is(s, at) && is(t, to)) || (is(s, to) && is(t, at))
    })?;
    // the end of the edge itself, and of its use in each face: the place asked may be off by `near`,
    // past the joint on the next span of a net both faces share
    let first = is(edge.start().point(), at);
    let mut normals = edge.fins().map(|fin| {
        let face = b.face(fin.face)?;
        let surface = face.surface();
        let own = face.uses().find(|u| u.edge().id() == edge.id())?;
        let foot = match own.geom() {
            UseGeom::Pcurve { curve, interval } => curve.point(if first {
                interval.min()
            } else {
                interval.max()
            }),
            UseGeom::Point(p) => *p,
        };
        let foot = face
            .uv_box()
            .map_or(foot, |d| foot + (d.mid() - foot) * INSIDE);
        // from the face's own side of the joint: two faces may share one net that breaks there
        let side = |x: f64, d: Extent1d| {
            if x > d.mid() {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let sides = face.uv_box().map_or([Approach::Above; 2], |d| {
            [side(foot.x, d.x_interval()), side(foot.y, d.y_interval())]
        });
        Some(surface.normal(foot, sides)?.as_vec())
    });
    let (m, n) = (normals.next()??, normals.next()??);
    Some(m.cross(n).length())
}
