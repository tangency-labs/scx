// Written for solidcorex. Apache-2.0.
//! The measures of the pin's ops `measure` that are more than one read (#24278 era app
//! queries): which sides of a plane through a point enter material ([`material_sides_at`]),
//! points classified with the face and outward normal of those on the boundary
//! ([`classify_with_normals`]), a planar face's outward normal ([`face_plane_normal`]) and level
//! along a direction square to it ([`face_square_level`]), how
//! far a body reaches along a plane's normal ([`levels_along`]) and points inside an edge
//! ([`edge_points`]).
//!
//! | pin (ops `measure`) | here |
//! |---|---|
//! | `Body::material_sides_at` (`material_sides_in_body`) | [`material_sides_at`] |
//! | `Body::classify_points_with_normals` (`classify_with_normals`, `resolve_point_normal`, `find_point_normal`, `normal_from_boundary_hit`) | [`classify_with_normals`] |
//! | `Body::face_plane_normal` | [`face_plane_normal`] |
//! | `Body::face_square_level` (the kernel's `face_square_level` with the normal's bound) | [`face_square_level`]: the tilt against [`SQUARE_TILT`] alone, an scx plane's normal carrying no bound of its own |
//! | `Body::levels_along` | [`levels_along`] |
//! | `Body::edge_points` | [`edge_points`] |
//! | `Body::face_normal_at_point`, `face_normal_in_body` | [`face_normal_at`] |
//! | `distance_across_surface` (the kernel's `line_meeting` one) | [`distance_across_surface`] |
//! | `coaxial_overlap` (the kernel's `edge_turn` one: a thread's and a hole's engagement, #24278) | [`coaxial_overlap`]: a direction that is none is refused, not read as no overlap |
//! | `cone_radius` (`edge_turn`) | not needed: `from_apex * k`, `k` the cone's [`Cone::slope`](scx_surface::Cone::slope) |
//!
//! The pin's boundary band is the body's zone tolerance and a face's own; here it is the
//! body's coincidence and a face's ([`coincidence`]), as [`classify_point`] puts a point on
//! the boundary.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, recognize};

use crate::classify::{PointClass, classify_point};
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::face_pair::OutwardPlane;
use crate::geom::{ABOVE, coincidence, face_foot, rim_reach};
use crate::reach::{finite_point, unit3};
use crate::reads::faces_at;
use crate::tight::tight_body_box;

/// A face normal along the plane's normal by more than this (a dot product of unit vectors)
/// is not square to it: the pin's ops `SQUARE_NORMAL_TOL`.
const SQUARE_NORMAL: f64 = 1e-6;

/// How many bands past the boundary [`material_sides_at`] probes an undecided side: the
/// pin's `tol_mul(band, 8.0)`.
const PROBE_BANDS: f64 = 8.0;

/// The band the probe starts from, in the body's coincidence: the pin's `tol_mul(tol, 2.0)`.
const START_BANDS: f64 = 2.0;

/// The most points [`edge_points`] gives along one edge: the pin's `EDGE_POINTS_MAX`.
pub const EDGE_POINTS_MAX: usize = 64;

/// Which sides of the plane through a point enter material ([`material_sides_at`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct MaterialSides {
    /// Material lies at once on the `-normal` side.
    pub negative: bool,
    /// Material lies at once on the `+normal` side.
    pub positive: bool,
}

fn no_face(id: FaceId) -> BodyqError {
    BodyqError::Refused(BodyqRefusal::NoEntity {
        entity: Entity::Face(id),
    })
}

/// What a face has for a normal at a point ([`normal_on`]).
enum NormalOn {
    /// The point is not on the face's surface.
    Off,
    /// It is, where the surface has no normal.
    Singular,
    /// The unit normal and the face's band.
    Unit(Vec3, f64),
}

/// The normal of face `face` at `p`'s foot when `p` is on it, with the face's band: out of
/// its material when one side is solid, its surface's own when neither is (a sheet's upward
/// side). Refused for a face solid on both sides.
fn normal_on(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NormalOn, BodyqError> {
    let f = body.face(face).ok_or_else(|| no_face(face))?;
    let foot = face_foot(f, p, budget, stop)?;
    // The face's own accuracy, else the record of the edge or vertex of its rim `p` lies on
    // (a vertex off the surface by its record): a record counts where it is (research 98,
    // PF2329 S3).
    let own = coincidence(body, f.accuracy());
    let band = if foot.distance <= own {
        own
    } else {
        match rim_reach(body, f, p, budget, stop)? {
            Some(c) if foot.distance <= c => c,
            _ => return Ok(NormalOn::Off),
        }
    };
    let n = outward_at(f, foot.uv)?;
    Ok(n.map_or(NormalOn::Singular, |n| NormalOn::Unit(n, band)))
}

/// Face `f`'s normal at `uv` as [`normal_on`] turns it; `None` where the surface has none
/// proved.
fn outward_at(f: Face<'_>, uv: Point2) -> Result<Option<Vec3>, BodyqError> {
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front && back {
        let face = f.id();
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    let sign = if front { -1.0 } else { 1.0 };
    let surface = f.surface();
    Ok(surface
        .normal(uv, ABOVE)
        .filter(|n| proved_within_one(surface, uv, n.as_vec()))
        .map(|n| n.as_vec() * sign))
}

/// [`face_normal_at`] at the face's own corner `v`, read where the corner lies on its surface
/// ([`Face::uv_at_corner`]). `None` where the surface has no normal there or the face has no
/// such corner.
///
/// # Errors
///
/// Refused for a face the body does not have and one solid on both sides.
pub fn face_normal_at_corner(
    body: &Brep,
    face: FaceId,
    v: VertexId,
) -> Result<Option<Vec3>, BodyqError> {
    let f = body.face(face).ok_or_else(|| no_face(face))?;
    match f.uv_at_corner(v) {
        Some(uv) => outward_at(f, uv),
        None => Ok(None),
    }
}

/// Whether the exact unit normal of `surface` at `uv` is proved within 1 of `n`: the pin's
/// `query::normal::certify`, which `face_normal_at_point` asks for and which refuses a normal
/// whose bound is not below 1. A point a rounding away from a cone's apex or a pole, whose
/// evaluated normal points somewhere but whose exact one is not known to point anywhere near
/// it (`S_u x S_v` not proved apart from zero), has none, as at the pole itself. Where scx
/// has no enclosure of the surface's normal (some procedural kinds) the evaluated normal
/// stands, as before.
fn proved_within_one(surface: &Surface, uv: Point2, n: Vec3) -> bool {
    let Some(normal) = Extent2d::from_point(uv).and_then(|b| exact_normal(surface, b)) else {
        return true;
    };
    let length = (normal.x * normal.x + normal.y * normal.y + normal.z * normal.z).sqrt();
    let off = |v: f64, c: Ivl| {
        let d = Ivl::from(v) - c / length;
        d * d
    };
    let bound = (off(n.x, normal.x) + off(n.y, normal.y) + off(n.z, normal.z)).sqrt();
    bound.hi < 1.0
}

/// A box holding a positive multiple of `surface`'s exact normal over `uv`: a ball's is
/// its radius out to the point, the pin's exact sphere normal (`query::normal`
/// `exact_normal`), so a pole, where `S_u x S_v` vanishes but the ball is smooth, has its
/// own (the axis, PF4735); any other kind's is `S_u x S_v` ([`Surface::normal_over`]).
fn exact_normal(surface: &Surface, uv: Extent2d) -> Option<Vec3<Ivl>> {
    let Surface::Sphere(s) = surface else {
        return surface.normal_over(uv);
    };
    let at = surface.box_over(uv)?;
    let (lo, hi, c) = (at.min(), at.max(), s.frame().origin());
    let sign = Ivl::from(s.sense().sign());
    let r = |lo: f64, hi: f64, c: f64| (Ivl::new(lo, hi) - Ivl::from(c)) * sign;
    Some(Vec3 {
        x: r(lo.x, hi.x, c.x),
        y: r(lo.y, hi.y, c.y),
        z: r(lo.z, hi.z, c.z),
    })
}

/// The unit normal of face `face` at `p`, or `None` when `p` is not on the face's surface
/// within the face's coincidence (the pin's ops `Body::face_normal_at_point`, and
/// `Body::face_normal_at_edge` at an edge's middle). Out of its material when one side is
/// solid; a sheet's (neither side solid) is its surface's own, its upward side, as the pin's
/// upward face use. `None` too where the surface has no normal (a pole, an apex).
///
/// # Errors
///
/// Refused for a face the body does not have, a `p` that is not finite, or a face solid on
/// both sides ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)); those of the surface's
/// foot.
pub fn face_normal_at(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BodyqError> {
    let p = finite_point(p)?;
    Ok(match normal_on(body, face, p, budget, stop)? {
        NormalOn::Unit(n, _) => Some(n),
        NormalOn::Off | NormalOn::Singular => None,
    })
}

/// A stretch of an axis: a point of it, its direction (any length), and the span along it
/// from the point, in either order, in units of that direction made unit (mm).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisSpan {
    /// A point of the axis.
    pub origin: Point3,
    /// Its direction.
    pub dir: Vec3,
    /// The stretch, measured from `origin` along `dir` made unit.
    pub span: (f64, f64),
}

/// How far two stretches of one line overlap (mm): the pin's `query::edge_turn::coaxial_overlap`
/// (a screw's thread and a hole's along one axis, #24278). 0 when the axes are not one line
/// (the sine of the angle between their directions above `turn_tol`, or either origin farther
/// than `dist_tol` from the other's axis) or the stretches do not meet.
///
/// # Errors
///
/// [`BodyqRefusal::NoDirection`] for a direction that is zero or not finite (the pin reads it
/// as no overlap); [`BodyqRefusal::NotFinite`] for an origin or span that is not finite;
/// [`BodyqRefusal::Tolerance`] for a tolerance that is negative or not finite.
pub fn coaxial_overlap(
    a: &AxisSpan,
    b: &AxisSpan,
    dist_tol: f64,
    turn_tol: f64,
) -> Result<f64, BodyqError> {
    let refused = |r: BodyqRefusal| Err(BodyqError::Refused(r));
    if !(dist_tol.is_finite() && dist_tol >= 0.0 && turn_tol.is_finite() && turn_tol >= 0.0) {
        return refused(BodyqRefusal::Tolerance);
    }
    let finite = |s: &AxisSpan| {
        [s.origin.x, s.origin.y, s.origin.z, s.span.0, s.span.1]
            .iter()
            .all(|x| x.is_finite())
    };
    if !(finite(a) && finite(b)) {
        return refused(BodyqRefusal::NotFinite);
    }
    let (Some(ad), Some(bd)) = (a.dir.normalized(), b.dir.normalized()) else {
        return refused(BodyqRefusal::NoDirection);
    };
    let (ad, bd) = (ad.as_vec(), bd.as_vec());
    if ad.cross(bd).length() > turn_tol {
        return Ok(0.0);
    }
    // How far `p` lies from the axis through `o` along the unit `d`.
    let off = |o: Point3, d: Vec3, p: Point3| (p - o).cross(d).length();
    if off(a.origin, ad, b.origin) > dist_tol || off(b.origin, bd, a.origin) > dist_tol {
        return Ok(0.0);
    }
    // `b`'s ends on `a`'s axis.
    let on_a = |t: f64| (b.origin + bd * t - a.origin).dot(ad);
    let (b0, b1) = (on_a(b.span.0), on_a(b.span.1));
    let lo = a.span.0.min(a.span.1).max(b0.min(b1));
    let hi = a.span.0.max(a.span.1).min(b0.max(b1));
    let overlap = hi - lo;
    Ok(if overlap.is_finite() && overlap > 0.0 {
        overlap
    } else {
        0.0
    })
}

/// Below this squared length (mm squared) `point` is on the surface in
/// [`distance_across_surface`]: the pin's `1e-24`.
const ON_SURFACE_SQUARED: f64 = 1e-24;

/// How far `q` lies from `point` measured across a surface whose nearest point to `point` is
/// `foot`: along the direction `point` is off the surface when it is off it, else (`point` on
/// the surface) the plain distance (the pin's `query::line_meeting::distance_across_surface`,
/// which its ops `distance_across_surface` forwards).
#[must_use]
pub fn distance_across_surface(point: Point3, foot: Point3, q: Point3) -> f64 {
    let along = q - point;
    match (point - foot).length_and_unit() {
        Some((length, n)) if length * length > ON_SURFACE_SQUARED => along.dot(n.as_vec()).abs(),
        _ => along.length(),
    }
}

/// Whether face `face` has material on exactly one side.
fn solid_boundary(body: &Brep, face: FaceId) -> bool {
    body.face(face).is_some_and(|f| {
        f.shell(FaceSide::Front).region().is_solid() != f.shell(FaceSide::Back).region().is_solid()
    })
}

/// The faces of the boundary entity `e` a classification put a point on: the face itself,
/// an edge's faces, a vertex's edges' faces; in id order.
fn incident_faces(body: &Brep, e: Entity) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = match e {
        Entity::Face(f) => vec![f],
        Entity::Edge(id) => body.edge(id).map_or_else(Vec::new, |ed| {
            ed.uses().map(|u| u.lp().face().id()).collect()
        }),
        Entity::Vertex(id) => body.vertex(id).map_or_else(Vec::new, |v| {
            v.edges()
                .flat_map(|ed| ed.uses().map(|u| u.lp().face().id()))
                .collect()
        }),
        _ => Vec::new(),
    };
    out.sort_unstable();
    out.dedup();
    out
}

/// Which sides of the plane through `p` with normal `normal` enter `body`'s material at
/// once: `negative` for `-normal`, `positive` for `+normal` (the pin's ops
/// `Body::material_sides_at`).
///
/// A point inside material enters both sides and one outside neither. A point on the
/// boundary enters the side opposite the outward normals of the faces holding it that
/// separate material from air (the faces it lies on, then those of the vertex, edge or face
/// the classification named): all of them along `+normal` say `negative`, all along
/// `-normal` say `positive`. Where they disagree, are square to `normal` (a side wall), or
/// none is found, the point `8` bands each way along `normal` is classified, the band being
/// twice the body's coincidence or the widest face band read; a side whose probe is inside
/// enters, and one on the boundary enters only where every normal read was square.
///
/// # Errors
///
/// Refused for a `p` or `normal` that is not finite or a `normal` of no length; those of
/// [`classify_point`] and [`faces_at`].
pub fn material_sides_at(
    body: &Brep,
    p: Point3,
    normal: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<MaterialSides, BodyqError> {
    let p = finite_point(p)?;
    let n = unit3(normal)?;
    let solid = |r| body.region(r).is_some_and(scx_brep::Region::is_solid);
    let on = match classify_point(body, p, budget, stop)? {
        PointClass::In(r) => {
            let s = solid(r);
            return Ok(MaterialSides {
                negative: s,
                positive: s,
            });
        }
        PointClass::On(e) => e,
    };
    let (mut pos, mut neg, mut found) = (false, false, false);
    let mut band = START_BANDS * coincidence(body, None);
    let mut faces: Vec<FaceId> = faces_at(body, p, budget, stop)?
        .into_iter()
        .map(|(_, f)| f)
        .collect();
    for f in incident_faces(body, on) {
        if !faces.contains(&f) {
            faces.push(f);
        }
    }
    for f in faces {
        if !solid_boundary(body, f) {
            continue;
        }
        let NormalOn::Unit(normal, within) = normal_on(body, f, p, budget, stop)? else {
            continue;
        };
        found = true;
        band = band.max(within);
        let along = normal.dot(n);
        if along > SQUARE_NORMAL {
            pos = true;
        } else if along < -SQUARE_NORMAL {
            neg = true;
        }
    }
    if found {
        match (pos, neg) {
            // Outward normals along +n: the material is on the -n side.
            (true, false) => {
                return Ok(MaterialSides {
                    negative: true,
                    positive: false,
                });
            }
            (false, true) => {
                return Ok(MaterialSides {
                    negative: false,
                    positive: true,
                });
            }
            _ => {}
        }
    }
    // An undecided boundary (a grazing wall, a ridge or groove, no solid face): classify
    // just past the band each way, not scaled by the body's size.
    let accepts_boundary = found && !pos && !neg;
    let step = PROBE_BANDS * band;
    let mut enters = |q: Point3| -> Result<bool, BodyqError> {
        Ok(match classify_point(body, q, budget, stop)? {
            PointClass::In(r) => solid(r),
            PointClass::On(_) => accepts_boundary,
        })
    };
    Ok(MaterialSides {
        negative: enters(p - n * step)?,
        positive: enters(p + n * step)?,
    })
}

/// Which face gives the normals of the boundary points in [`classify_with_normals`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NormalFace {
    /// This face.
    Face(FaceId),
    /// The face this point is on, as [`classify_with_normals`] finds a boundary point's.
    At(Point3),
}

/// Where a point lies against a body and, on the boundary, the face and its normal there.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ClassifiedPoint {
    /// In material.
    Inside,
    /// In air, a cavity's too.
    Outside,
    /// On the boundary.
    On {
        /// The face.
        face: FaceId,
        /// Its unit normal there, out of its material (a sheet's: its surface's own); `None`
        /// where no face holding the point has one: a singular point of its surface (an apex,
        /// a pole, a side collapsed to a point) or a face with material on both sides.
        normal: Option<Vec3>,
    },
}

/// The face and normal at boundary point `p` on entity `hit`: the lowest face holding `p`
/// ([`faces_at`]) with a normal there, else the lowest face of `hit` with one; only `selected`
/// when given. Where none has a normal (the point is singular on each, or each is solid on both
/// sides), the first of those faces with no normal; `None` when no face holds the point.
fn point_normal(
    body: &Brep,
    p: Point3,
    hit: Entity,
    selected: Option<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, Option<Vec3>)>, BodyqError> {
    let mut on: Vec<FaceId> = faces_at(body, p, budget, stop)?
        .into_iter()
        .map(|(_, f)| f)
        .collect();
    on.sort_unstable();
    let mut first = None;
    for f in on.into_iter().chain(incident_faces(body, hit)) {
        if selected.is_some_and(|s| s != f) {
            continue;
        }
        match normal_on(body, f, p, budget, stop) {
            Ok(NormalOn::Unit(n, _)) => return Ok(Some((f, Some(n)))),
            // A face at the point's vertex or edge that the point itself is not on.
            Ok(NormalOn::Off) => {}
            Ok(NormalOn::Singular)
            | Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { .. })) => {
                first.get_or_insert(f);
            }
            Err(e) => return Err(e),
        }
    }
    Ok(first.map(|f| (f, None)))
}

/// Where each of `points` lies against `body`, in order, and for those on the boundary the
/// face and its normal there (the pin's ops `Body::classify_points_with_normals`). The face
/// is `face`'s when given (one face for every boundary point), else the lowest face holding
/// the point; the normal is out of its material, a sheet's its surface's own.
///
/// # Errors
///
/// Refused for a point that is not finite, a face the body does not have, a boundary point
/// no face (or not the given one) holds ([`NoEntity`](BodyqRefusal::NoEntity) naming the
/// given face, or the entity the point was put on); those of [`classify_point`]. A boundary
/// point where its face has no normal is answered, its normal `None`.
pub fn classify_with_normals(
    body: &Brep,
    points: &[Point3],
    face: Option<NormalFace>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ClassifiedPoint>, BodyqError> {
    for &p in points {
        finite_point(p)?;
    }
    let selected = match face {
        None => None,
        Some(NormalFace::Face(f)) => {
            body.face(f).ok_or_else(|| no_face(f))?;
            Some(f)
        }
        Some(NormalFace::At(p)) => {
            let p = finite_point(p)?;
            let hit = match classify_point(body, p, budget, stop)? {
                PointClass::On(e) => e,
                PointClass::In(r) => Entity::Region(r),
            };
            let (f, _) = point_normal(body, p, hit, None, budget, stop)?
                .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity { entity: hit }))?;
            Some(f)
        }
    };
    points
        .iter()
        .map(|&p| match classify_point(body, p, budget, stop)? {
            PointClass::In(r) if body.region(r).is_some_and(scx_brep::Region::is_solid) => {
                Ok(ClassifiedPoint::Inside)
            }
            PointClass::In(_) => Ok(ClassifiedPoint::Outside),
            PointClass::On(hit) => {
                let (face, normal) = point_normal(body, p, hit, selected, budget, stop)?
                    .ok_or_else(|| {
                        BodyqError::Refused(BodyqRefusal::NoEntity {
                            entity: selected.map_or(hit, Entity::Face),
                        })
                    })?;
                Ok(ClassifiedPoint::On { face, normal })
            }
        })
        .collect()
}

/// The unit normal of face `face` when it is planar, out of its material (a sheet's: its
/// surface's own); `None` for a face that is not (the pin's ops `Body::face_plane_normal`).
/// A plane is planar, and so is a NURBS surface [`recognize`] proves a plane over the face's
/// uv box within the face's accuracy (the pin's `IsPlanar` at the face's tolerance). The
/// normal is read where the face's first edge's middle drops onto it, as the pin reads it
/// at its first edge.
///
/// # Errors
///
/// Refused for a face the body does not have, one with no edge, or one solid on both sides
/// ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)); those of [`recognize`] and of the
/// surface's foot.
pub fn face_plane_normal(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BodyqError> {
    let f = body.face(face).ok_or_else(|| no_face(face))?;
    if read_plane(f, own_accuracy(body, f), budget, stop)?.is_none() {
        return Ok(None);
    }
    let first = f
        .uses()
        .find_map(|u| crate::comb::edge_middle(body, u.edge().id()))
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let foot = face_foot(f, first, budget, stop)?;
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front && back {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    let sign = if front { -1.0 } else { 1.0 };
    Ok(f.surface()
        .normal(foot.uv, ABOVE)
        .map(|n| n.as_vec() * sign))
}

/// The accuracy a face is read within: its own, or the body's resolution where none is recorded. Its
/// edges' and vertices' records are not about its surface (research 98, PF2329 S3).
fn own_accuracy(body: &Brep, f: Face<'_>) -> Accuracy {
    f.accuracy()
        .unwrap_or_else(|| Accuracy::new(body.resolution().zone()).unwrap_or(Accuracy::ZERO))
}

/// The plane a face is read as ([`read_plane`]).
struct ReadPlane {
    plane: Plane,
    /// The proved bound of the face's distance from it.
    off: Length,
    /// Whether its normal is proved to be on the face's own side.
    sided: bool,
}

/// The plane a face lies in within `accuracy` (the pin's `IsPlanar`): its own, or the one its net is
/// recognized as over the face, with the proved bound of the net's distance from it.
fn read_plane(
    f: Face<'_>,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ReadPlane>, BodyqError> {
    let flat = |surface: &Surface, over: &Extent2d, budget: &mut Budget| {
        let read = recognize(surface, over, accuracy, budget, stop)
            .map_err(|e| BodyqError::of_surface(e, f.id()))?;
        Ok(read.and_then(|r| match r.surface {
            Surface::Plane(plane) => Some(ReadPlane {
                plane,
                off: r.deviation,
                sided: r.owed.is_empty(),
            }),
            _ => None,
        }))
    };
    match f.surface() {
        Surface::Plane(plane) => Ok(Some(ReadPlane {
            plane: *plane,
            off: Length::from_mm(0.0),
            sided: true,
        })),
        s @ Surface::Nurbs(_) => match f.uv_box() {
            Some(over) => flat(s, &over, budget),
            None => Ok(None),
        },
        // A revolution, extrusion or blend (SolidCraft's revolved and blend records): its
        // exact NURBS image over the face, in the same uv, recognized as a NURBS surface is
        // (KC-6, SolidCraft's `sketch_plane_of_face` asks the pin's `IsPlanar` of these too).
        // A procedural surface whose net is a fit (a sweep, an offset or in-volume image) is
        // not planar.
        Surface::Procedural(_) => match crate::iso_line::exact_image(f)? {
            // Read over the box the image holds: the face's, or the surface's whole period
            // where the face's is longer than one.
            Some(net) => {
                let over = net.domain();
                flat(&Surface::Nurbs(Arc::new(net)), &over, budget)
            }
            None => Ok(None),
        },
        _ => Ok(None),
    }
}

/// The plane every point of face `face` is proved to lie within the body's resolution of, its z out
/// of the face's material; `None` for a face that is not proved to. A plane's own, or the one its net
/// is recognized as: that plane's normal, not the net's at some point of it as
/// [`face_plane_normal`] reads, which a net that waves within the resolution turns.
///
/// # Errors
///
/// As [`face_plane_normal`].
pub fn face_plane_within(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Frame>, BodyqError> {
    let f = body.face(face).ok_or_else(|| no_face(face))?;
    let zone = body.resolution().zone();
    let within = Accuracy::new(zone).unwrap_or(Accuracy::ZERO);
    let Some(read) = read_plane(f, within, budget, stop)? else {
        return Ok(None);
    };
    // Where the net's side is not proved the plane's may be the other.
    if read.off.mm() > zone.mm() || !read.sided {
        return Ok(None);
    }
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid());
    if front && back {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    // A recognized surface keeps the side of the one it is read from.
    let on = read.plane.frame();
    let z = Vec3::from(on.z()) * if front { -1.0 } else { 1.0 };
    Ok(Frame::new(on.origin(), z, on.x().as_vec()))
}

/// The plane a sketch on face `face` lies in when the face is flat: a point of the face (the
/// vertex its first edge use starts at) and its unit normal out
/// of its material ([`face_plane_normal`]); `None` for a face that is not flat. A flat
/// revolution or extrusion (a disc revolved about its axis) is a sketch plane as a plane is
/// (row KC-6, SolidCraft's `Body::sketch_plane_of_face`, which asks the pin's ops
/// `face_plane_normal` of a blend or revolved face and takes its first vertex).
///
/// # Errors
///
/// Those of [`face_plane_normal`].
pub fn face_sketch_plane(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OutwardPlane>, BodyqError> {
    let Some(normal) = face_plane_normal(body, face, budget, stop)? else {
        return Ok(None);
    };
    let f = body.face(face).ok_or_else(|| no_face(face))?;
    let point = f
        .uses()
        .next()
        .map(|u| u.start().point())
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    Ok(Some(OutwardPlane {
        point,
        outward: normal,
    }))
}

/// The tilt below which a planar face's normal is taken for parallel to a direction (the
/// pin's `MODEL_TOL`, `NL_MTOL`): the length of their cross product.
pub const SQUARE_TILT: f64 = 1.0e-7;

/// Where a planar face lies along a direction square to it ([`face_square_level`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SquareFaceLevel {
    /// The signed distance from the origin to the face's plane along the unit direction.
    pub level: f64,
    /// The face's coincidence: the distance within which a point is taken for on it.
    pub tolerance: f64,
}

/// Where face `face` lies along `direction` when it is a plane square to it (the pin's ops
/// `Body::face_square_level`): the signed distance from `origin` to the face's plane along the
/// unit `direction`, measured at a point of the face, and the face's coincidence. `None` for a
/// face that is not planar ([`face_plane_normal`]) or whose normal's cross with the unit
/// `direction` is longer than [`SQUARE_TILT`]. The point is where the face's first edge's middle
/// drops onto it (the pin measures at the face's centroid: on a plane, the same level).
///
/// # Errors
///
/// Refused for an `origin` or `direction` that is not finite, a `direction` of no length;
/// those of [`face_plane_normal`].
pub fn face_square_level(
    body: &Brep,
    face: FaceId,
    direction: Vec3,
    origin: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SquareFaceLevel>, BodyqError> {
    finite_point(origin)?;
    let d = unit3(direction)?;
    let Some(n) = face_plane_normal(body, face, budget, stop)? else {
        return Ok(None);
    };
    let tilt = n.cross(d).length();
    if !tilt.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    if tilt > SQUARE_TILT {
        return Ok(None);
    }
    let f = body.face(face).ok_or_else(|| no_face(face))?;
    let first = f
        .uses()
        .find_map(|u| crate::comb::edge_middle(body, u.edge().id()))
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    let on = face_foot(f, first, budget, stop)?.point;
    Ok(Some(SquareFaceLevel {
        level: (on - origin).dot(d),
        // The face's own coincidence: its plane's, not its rim's (research 98, PF2329 S3).
        tolerance: coincidence(body, f.accuracy()),
    }))
}

/// How far `body` reaches along the normal of the plane through `origin` with axes `x` and
/// `y` (`x` cross `y`), from that plane: its least and greatest level, `[low, high]` (the
/// pin's ops `Body::levels_along`). A copy is moved rigidly into the plane's frame
/// ([`Affine::into_plane_frame`]: the normal becomes Z) and its tight box read there
/// ([`tight_body_box`]), so the span is the body's own, not its world box's shadow; it
/// encloses the body, within its coincidence (the pin's exact box is the extrema, rounded).
///
/// # Errors
///
/// Refused for an entry that is not finite or axes that span no plane
/// ([`NoDirection`](BodyqRefusal::NoDirection)); [`Moved`](BodyqDefect::Moved) where the
/// moved copy does not finish (as `extent_in`); those of [`tight_body_box`].
pub fn levels_along(
    body: &Brep,
    origin: Point3,
    x: Vec3,
    y: Vec3,
    cx: &mut Cx<'_>,
) -> Result<[f64; 2], BodyqError> {
    finite_point(origin)?;
    if !(x.is_finite() && y.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let to_plane = Affine::into_plane_frame(origin, x, y)
        .map_err(|_| BodyqError::Refused(BodyqRefusal::NoDirection))?;
    let mut draft = body.edit();
    draft
        .transform(&to_plane, cx.doc)
        .map_err(|_| BodyqError::Defect(BodyqDefect::Moved))?;
    let (moved, _) = draft
        .finish(cx.doc)
        .map_err(|_| BodyqError::Defect(BodyqDefect::Moved))?;
    let b = tight_body_box(&moved, cx)?;
    Ok([b.min().z, b.max().z])
}

/// `count` points of edge `edge`'s curve inside the edge, never at its ends: at the
/// fractions `k / (count + 1)`, `k = 1 ..= count`, of its parameter interval, so even in
/// parameter, not in length (the pin's ops `Body::edge_points`). One point is
/// [`edge_middle`](crate::edge_middle)'s.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, a `count` of 0 or past
/// [`EDGE_POINTS_MAX`] ([`Items`](BodyqRefusal::Items)), or a point that is not finite.
pub fn edge_points(
    body: &Brep,
    edge: scx_brep::EdgeId,
    count: usize,
) -> Result<Vec<Point3>, BodyqError> {
    if !(1..=EDGE_POINTS_MAX).contains(&count) {
        return Err(BodyqError::Refused(BodyqRefusal::Items { given: count }));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let (lo, hi) = (interval.min(), interval.max());
    let n = count as f64 + 1.0;
    (1..=count)
        .map(|k| {
            let p = curve.point(lo + (hi - lo) * (k as f64 / n));
            finite_point(p)
        })
        .collect()
}
