// Written for solidcorex. Apache-2.0. Ported in idea from solidcore's `query/pull_side.rs`; the
// overhang search and the ruling test are new.
//! Facts about each face of a body against a pull and the plane square to it that the pull
//! starts from (a parting plane): [`pull_side_facts`] and [`faces_on_pull_plane`]; and whether a
//! face's normals turn past an angle from it anywhere ([`normals_past`]). What to do
//! with a face, its name and every draft threshold are the caller's; its surface is
//! [`face_surface`](crate::face_surface)'s.
//!
//! - **Normals.** The proved range of the outward normals' angles to the pull
//!   ([`face_normal_angle`]).
//! - **How it lies.** A surface along the pull, square to it, or with its axis in the plane, in
//!   closed form ([`Lie`]): a class of the face's surface, whatever its trim.
//! - **One plane.** Faces whose planes lie within a tolerance of each other everywhere in the
//!   body's box share the first face of their group, and each lies on that face's plane: never
//!   a chain of near matches (the pin's `plane_groups`).
//! - **Tangent faces.** A cylinder and a plane along its side, a torus and the coaxial cylinder
//!   or the square plane its tube touches, in closed form at the pin's tolerances
//!   ([`SQUARE`], [`TOUCH`]), on the surfaces: such faces need not meet. A spline net or a
//!   blend has no such form (a round of an opened body is often stored as its net): it is
//!   tangent to a plane, a cylinder, a torus or another net it shares an edge with where the
//!   two are proved to meet within [`SMOOTH`] all along that edge ([`tangent_all_along`]). One
//!   whole shared edge is enough for a pair; they may meet at an angle along another.
//! - **What an unlisted face means.** Of two faces that share an edge, one of them a net, the
//!   pair is listed as tangent, or each edge that could not be told is in
//!   [`PullFacts::unresolved`], or they are proved to meet at an angle somewhere on every edge
//!   they share. A net that touches a face without an edge between them is in neither list. Of
//!   two faces with closed forms the list says only what those forms say: a cone, a sphere, two
//!   pieces of one torus or a cylinder run into a bent tube are not read, and nothing marks it.
//!   Two nets that are pieces of one round are listed.
//! - **Catches** ([`Catch`]). A bore is told by the side its material lies on. A boss across
//!   the pull faces straight back where the ruling whose normal is against the pull runs on
//!   the trimmed face; the pin tests one station of it.
//! - **Overhang.** A plane that faces back at the parting plane, with material between the two.
//!   The space right under it is air, so any material lower down shows a *floor*: a face
//!   looking up along the pull, above the parting plane and under a piece of the plane. The
//!   pin sends one ray and misses a face only partly over material. Here cells of the face are
//!   paired with cells of the possible floors, widest first. A pair is dropped when proved
//!   apart across the pull, off either trim, or not between the two planes. The cells' ranges
//!   across the pull are widened by how far the pull itself may carry a point across them
//!   between the two faces. A pair that overlaps by no more than the body's coincidence is put
//!   aside as a strip: strips of one face, over all its floors, that together hold no square
//!   wider than that are contact along lines and no floor ([`Strips::are_narrow`]), and wider
//!   ones leave the face undecided, as narrow pieces side by side can be one wide floor. The
//!   witness is a point of the floor with the face straight above it along the pull, both read
//!   on the faces' own planes and trims, with a square of the coincidence about it on the face
//!   and on a flat floor; on a curved floor the point alone is proved inside. A search that ends
//!   at neither within [`PAIRS`] is [`Catch::Undecided`].

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{Brep, EdgeId, Entity, Face, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::eft::two_sum;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, Cylinder, NormalPast, Plane, Surface, SurfaceError, Trim};

use crate::comb::Running;
use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::{ABOVE, coincidence};
use crate::iso_line::iso_pieces;
use crate::range_along::box_along;
use crate::reach::{finite, finite_point, unit3};
use crate::reads::face_normal_angle;
use crate::tangent::{Tangency, tangent_all_along};

/// The sine of the angle within which a surface is square to the pull or along it (the pin's
/// `SQUARE`), and the least part along the pull of a floor's normal.
const SQUARE: f64 = 1e-6;

/// How near two lengths are for surfaces to touch, relative to the length past 1 mm (the
/// pin's `near`), and one plane's tolerance relative to the body's size past 1 mm.
const TOUCH: f64 = 1e-7;

/// The angle (radians) within which a net meets a face it is tangent to: `acos(1 - TOUCH)` to
/// seven figures, that at which a plane along a cylinder of 1 mm radius or more cuts it
/// [`TOUCH`] of its radius short of touching it. It is that one case's angle and not the closed
/// forms' test, which also reads the axes' directions and places and is looser under 1 mm.
const SMOOTH: f64 = 4.472_136e-4;

/// The units the proof along one edge of a net may take; the one that would pass them ends it
/// and is charged too, 1025 in all, and the edge is [`Unresolved::Ceiling`]. The rims of a rod's
/// round, a torus as its net, take 43 and 67.
const ALONG_EDGE: u64 = 1024;

/// The most pairs of cells one face's overhang search reads for one possible floor; also the
/// most cells the ruling test reads for one face, over all its turns, and the most turns.
const PAIRS: usize = 4096;

/// The most millimetres a point of a cylinder moves for one of `u`: an arc's middle runs at
/// `8 tan(PI / 8) / PI`, under 1.055, times its mean speed.
const FASTEST: f64 = 1.06;

/// The most `u` between two points of a cylinder, a turn's wrap aside, for a millimetre
/// straight from one to the other: the way round is at most `PI / 2` of it, and slowest at a
/// quarter's ends, at `8 tan(PI / 8) cos(PI / 8)^2 / PI`, over 0.9003, times the mean speed.
const FARTHEST: f64 = 1.75;

/// A pull, and the plane square to it that it starts from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pull {
    /// A point on the plane.
    pub origin: Point3,
    /// The pull's direction, the plane's normal; of any length above zero.
    pub direction: Vec3,
    /// How far (mm) from the plane still counts as on it.
    pub on_plane: f64,
}

/// How a face's surface lies against a pull (the pin's `lie`). It is a class of the whole
/// surface and says nothing of the trimmed face: not that the face reaches the plane, nor that
/// it pulls free ([`PullFacts::normals`] and [`PullFacts::catch`] are the face's own).
///
/// - **Angles.** A plane's normal or a round's axis, either way round, is along the pull or
///   square to it where the sine of the angle it is off by is strictly below 1e-6.
/// - **Places.** A round is in the plane where one point of it is within [`Pull::on_plane`] of
///   the plane, the bound included: a cone's apex, wherever its frame is along its axis; a
///   sphere's or a torus's centre; for a cylinder, which has no such point, its frame's origin.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Lie {
    /// A plane along the pull, or a cylinder or cone about an axis along it.
    Along,
    /// A plane square to the pull.
    Across,
    /// A cylinder, cone or torus with its axis square to the pull, or a sphere, whose one point
    /// above (apex, centre or frame's origin) is within [`Pull::on_plane`] of the plane the pull
    /// starts from. That is said of the point alone: an axis a little off square leaves the
    /// plane away from it.
    CutThroughAxis,
    /// A cylinder whose axis is square to the pull, off that plane.
    RoundAcross,
    /// Any other: a plane or a round at a slant, a cone or torus with its axis square to the
    /// pull or a sphere, off that plane, a torus about an axis along the pull, a spline or a
    /// procedural surface.
    Other,
}

/// What keeps a face from pulling free.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Catch {
    /// None of the catches below, proved to the body's coincidence: a floor no higher than that
    /// above the parting plane or no lower than that under the face, or seen under it only in
    /// strips no wider, does not count, and a surface within 1e-6 of along the pull is a wall
    /// and no floor.
    Free,
    /// A plane square to the pull that faces back at the parting plane with material between
    /// the two.
    Overhang {
        /// A point of the face with the floor straight under it.
        at: Point3,
        /// A face under it that looks up along the pull.
        floor: FaceId,
        /// The point of that face under `at`.
        under: Point3,
    },
    /// A cylinder not along the pull with the material outside it: a hole or an inside round.
    Hole,
    /// A cylinder across the pull with the material inside it, whose face runs through the
    /// ruling that faces straight back at the plane.
    FacesBack {
        /// A point of the face within the body's coincidence of that ruling; at an end of the
        /// face it can lie off the ruling itself.
        at: Point3,
    },
    /// An overhang neither found nor ruled out.
    Undecided,
    /// A face this does not look for a catch on: a plane or an outside cylinder at a slant to
    /// the pull, any other surface, or a face with no outward side. Its normals' range is what
    /// is known.
    NotRead,
}

/// A face that another is tangent to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TangentFace {
    /// The face.
    pub face: FaceId,
    /// Whether the two share an edge; else only their surfaces are known to touch.
    pub shares_edge: bool,
}

/// Why it is not told whether a face is tangent to another along an edge they share.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Unresolved {
    /// The proof ended with neither a bound on the angle nor a place over it: the angle is too
    /// near the one asked, or a face has no normal there (a net's pole).
    Undecided {
        /// The edge curve's parameter where it could not be told.
        at: f64,
    },
    /// The proof took all the work it is given for one edge. [`tangent_all_along`] with a larger
    /// budget may still tell.
    Ceiling,
    /// The two are not read across that edge: the other is a cone, a sphere or another surface
    /// with neither a closed form read here nor a net, the edge has more than two faces (then
    /// every pair of them with a net in it), or it has no curve or no pcurve on the net.
    NotRead,
}

/// An edge a face shares with another along which it is not told whether the two are tangent.
/// It says neither that they are nor that they are not.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnresolvedFace {
    /// The other face.
    pub face: FaceId,
    /// The edge.
    pub edge: EdgeId,
    /// Why.
    pub why: Unresolved,
}

/// The facts about one face against a pull.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct PullFacts {
    /// The face.
    pub face: FaceId,
    /// How its surface lies against the pull.
    pub lie: Lie,
    /// The proved range `[lo, hi]` (radians, within `0..=PI`) of the angle between its outward
    /// normals and the pull; `None` where none is proved, or the face has no outward side.
    pub normals: Option<[f64; 2]>,
    /// What keeps it from pulling free.
    pub catch: Catch,
    /// The faces it is tangent to, in the body's order (module docs). A face that is not here is
    /// not thereby proved to meet it at an angle: see `unresolved`.
    pub tangent: Vec<TangentFace>,
    /// Where one of the two is a net or a blend: the edges it shares with a face not in
    /// `tangent` along which that could not be told, by face and edge id. A decision that rests
    /// on two faces not being tangent has to read this too.
    pub unresolved: Vec<UnresolvedFace>,
    /// For a plane, the first face on the same plane, itself when none comes before it.
    pub plane: Option<FaceId>,
    /// A cylinder tangent to two parallel planes on opposite sides of it that it meets along
    /// edges, itself or with the pieces of its surface it meets (a round split at its seam).
    pub full_round: bool,
}

/// A face in the plane a pull starts from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OnPullPlane {
    /// The face.
    pub face: FaceId,
    /// Whether its outward normal looks along the pull (`Some(true)`) or against it; `None`
    /// for a face with material on both sides or neither.
    pub along: Option<bool>,
}

/// Whether a face's outward normals turn more than an angle from a pull.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NormalsPast {
    /// They do about `point`, a point strictly inside the face, and all over a piece of it there.
    Somewhere {
        /// The surface parameters.
        uv: Point2,
        /// The point.
        point: Point3,
    },
    /// Nowhere on the face.
    Nowhere,
    /// Neither is proved ([`NormalPast::Unknown`]), or the face has no outward side.
    Unknown,
}

/// The face's trim, as [`Surface::normal_past_over`] asks it.
struct Sides<'a>(scx_brep::CellSides<'a>);

impl Trim for Sides<'_> {
    fn is_off(&mut self, cell: Extent2d) -> bool {
        self.0.side_of(cell) == Some(UvSide::Outside)
    }
    fn is_inside(&mut self, uv: Point2) -> bool {
        self.0.side_of_point(uv) == Some(UvSide::Inside)
    }
}

/// Whether the outward normals of each of `faces` turn more than `angle` (radians, within
/// `0..=PI`) from `direction` (of any length) anywhere on the trimmed face, in order: the pin's
/// `normals_past` (#36095).
///
/// # Errors
///
/// Refused for a face the body does not have, a direction not finite or of no length, or an
/// `angle` outside a half turn; Exhausted or Cancelled.
pub fn normals_past(
    body: &Brep,
    faces: &[FaceId],
    direction: Vec3,
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NormalsPast>, BodyqError> {
    let d = unit3(direction)?;
    if !(0.0..=PI).contains(&finite(angle)?) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let of = |id: &FaceId| {
        body.face(*id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(*id),
            }))
    };
    let faces = faces.iter().map(of).collect::<Result<Vec<_>, _>>()?;
    let mut out = Vec::with_capacity(faces.len());
    for f in faces {
        let (Some(o), Some(uv)) = (outward(f), f.uv_enclosure().or_else(|| f.uv_box())) else {
            out.push(NormalsPast::Unknown);
            continue;
        };
        let s = f.surface();
        let found = s
            .normal_past_over(uv, d * o, angle, &mut Sides(f.cell_sides()), budget, stop)
            .map_err(|e| BodyqError::of_surface(e, f.id()))?;
        out.push(match found {
            NormalPast::Somewhere(uv) => NormalsPast::Somewhere {
                uv,
                point: s.point(uv),
            },
            NormalPast::Nowhere => NormalsPast::Nowhere,
            NormalPast::Unknown => NormalsPast::Unknown,
        });
    }
    Ok(out)
}

/// A checked pull: its direction unit.
struct Given {
    origin: Point3,
    p: Vec3,
    on_plane: f64,
}

impl Given {
    fn of(pull: &Pull) -> Result<Self, BodyqError> {
        let on_plane = finite(pull.on_plane)?;
        if on_plane < 0.0 {
            return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
        }
        Ok(Self {
            origin: finite_point(pull.origin)?,
            p: unit3(pull.direction)?,
            on_plane,
        })
    }

    fn height(&self, q: Point3) -> f64 {
        (q - self.origin).dot(self.p)
    }
}

fn along(a: Vec3, p: Vec3) -> bool {
    a.cross(p).length() < SQUARE
}

fn across(a: Vec3, p: Vec3) -> bool {
    a.dot(p).abs() < SQUARE
}

/// Whether the apex of `c` is within `pull.on_plane` of the plane, the bound included.
///
/// The radius is `r + k v` at the height `v` along the axis `a` from the frame's origin `o`, with
/// `a` the frame's z turned by the cone's [`Sense`](scx_num::frame::Sense) and `k` the tangent of
/// the signed half-angle (above zero where the cone opens along `a`), so the apex is
/// `o - (r / k) a`. A small taper puts it far off, so it is not built: its height times
/// `k`, `k height(o) - r (a . p)`, is compared with `|k| on_plane`. The two terms can be large
/// and cancel, and `k` can be as small as a double goes, so both sides are exact
/// ([`Expansion`]) on the numbers as stored.
fn apex_in_plane(c: &Cone, pull: &Given) -> bool {
    let (o, q, a, p) = (
        c.frame().origin(),
        pull.origin,
        c.frame().z().as_vec() * c.sense().sign(),
        pull.p,
    );
    let of = Expansion::of;
    let dot_p = |[x, y, z]: [Expansion; 3]| {
        let xy = x.mul(&of(p.x)).add(&y.mul(&of(p.y)));
        xy.add(&z.mul(&of(p.z)))
    };
    let height = dot_p([
        Expansion::difference(o.x, q.x),
        Expansion::difference(o.y, q.y),
        Expansion::difference(o.z, q.z),
    ]);
    let lean = dot_p([of(a.x), of(a.y), of(a.z)]);
    let apex = of(c.slope())
        .mul(&height)
        .sub(&of(c.radius().mm()).mul(&lean));
    let reach = of(c.slope().abs()).mul(&of(pull.on_plane));
    reach.sub(&apex).sign() >= 0 && reach.add(&apex).sign() >= 0
}

/// How `s` lies against `pull` ([`Lie`]).
fn lie(s: &Surface, pull: &Given) -> Lie {
    let p = pull.p;
    let cut = |f: &Frame| pull.height(f.origin()).abs() <= pull.on_plane;
    let axis = |f: &Frame| f.z().as_vec();
    match s {
        Surface::Plane(s) if across(axis(s.frame()), p) => Lie::Along,
        Surface::Plane(s) if along(axis(s.frame()), p) => Lie::Across,
        Surface::Cylinder(c) if along(axis(c.frame()), p) => Lie::Along,
        Surface::Cylinder(c) if across(axis(c.frame()), p) => {
            if cut(c.frame()) {
                Lie::CutThroughAxis
            } else {
                Lie::RoundAcross
            }
        }
        Surface::Cone(c) if along(axis(c.frame()), p) => Lie::Along,
        Surface::Cone(c) if across(axis(c.frame()), p) && apex_in_plane(c, pull) => {
            Lie::CutThroughAxis
        }
        Surface::Torus(t) if across(axis(t.frame()), p) && cut(t.frame()) => Lie::CutThroughAxis,
        Surface::Sphere(b) if cut(b.frame()) => Lie::CutThroughAxis,
        _ => Lie::Other,
    }
}

/// `1` where the surface's own normal points out of the face's material, `-1` where into it;
/// `None` with material on both sides or neither.
fn outward(f: Face<'_>) -> Option<f64> {
    let front = f.shell(FaceSide::Front).region().is_solid();
    let back = f.shell(FaceSide::Back).region().is_solid();
    (front != back).then_some(if front { -1.0 } else { 1.0 })
}

/// The facts about each face of `body` against `pull`, in the body's face order (module docs).
///
/// Work: what [`face_normal_angle`] charges for each face, a unit for each pair of cells an
/// overhang search reads, for each edge of a net what [`tangent_all_along`] charges, and for
/// each boss across the pull a
/// unit for each turn of its ruling within the face, the pieces there and the cells about it.
///
/// # Errors
///
/// Refused for a pull with no direction, a number not finite or an `on_plane` below zero;
/// Exhausted or Cancelled; those of [`face_normal_angle`] and [`iso_pieces`].
pub fn pull_side_facts(
    body: &Brep,
    pull: &Pull,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<PullFacts>, BodyqError> {
    let pull = Given::of(pull)?;
    let faces: Vec<Face<'_>> = body.faces().collect();
    let mut normals = Vec::with_capacity(faces.len());
    for f in &faces {
        stop.check()?;
        normals.push(match outward(*f) {
            Some(_) => face_normal_angle(body, f.id(), pull.p, budget, stop)?,
            None => None,
        });
    }
    let planes = plane_groups(body, &faces);
    let mut nets = Nets::of(body, &faces, budget, stop)?;
    let tangents = tangent_faces(&faces, &nets.smooth, stop)?;
    let rounds = full_rounds(body, &faces, &tangents);
    let floors = Floors::of(body, &faces, &normals, &pull);
    let mut out = Vec::with_capacity(faces.len());
    let facts = normals.into_iter().zip(planes).zip(tangents).zip(rounds);
    for (f, (((normals, plane), tangent), full_round)) in faces.iter().zip(facts) {
        stop.check()?;
        out.push(PullFacts {
            face: f.id(),
            lie: lie(f.surface(), &pull),
            normals,
            catch: catch(body, *f, &pull, &floors, budget, stop)?,
            tangent,
            unresolved: nets.open.remove(&f.id()).unwrap_or_default(),
            plane,
            full_round,
        });
    }
    Ok(out)
}

/// The planar faces of `body` within `pull.on_plane` of the plane `pull` starts from everywhere
/// in the body's box, in the body's face order, with the way each looks.
///
/// # Errors
///
/// Refused as [`pull_side_facts`].
pub fn faces_on_pull_plane(body: &Brep, pull: &Pull) -> Result<Vec<OnPullPlane>, BodyqError> {
    let pull = Given::of(pull)?;
    let Some(bx) = body.bounding_box() else {
        return Ok(Vec::new());
    };
    let start = (pull.origin, pull.p);
    Ok(body
        .faces()
        .filter_map(|f| {
            let Surface::Plane(s) = f.surface() else {
                return None;
            };
            one_plane(plane_of(s), start, pull.on_plane, &bx).then(|| OnPullPlane {
                face: f.id(),
                along: outward(f).map(|o| s.frame().z().dot(pull.p) * o > 0.0),
            })
        })
        .collect())
}

fn plane_of(s: &Plane) -> (Point3, Vec3) {
    (s.frame().origin(), s.frame().z().as_vec())
}

/// Whether two planes (a point and a unit normal each, either way round) are within `tol` of
/// each other everywhere in `bx`: the difference of the heights over them is linear, so it is
/// largest at a corner of the box. The rounding of a corner's heights, which grows with the
/// distance from the plane's point, counts against it (the pin's `same_surface` on planes).
fn one_plane(a: (Point3, Vec3), b: (Point3, Vec3), tol: f64, bx: &Extent3d) -> bool {
    if a == b {
        return true;
    }
    let turn = if a.1.dot(b.1) < 0.0 { -1.0 } else { 1.0 };
    let (lo, hi) = (bx.min(), bx.max());
    [lo.x, hi.x].into_iter().all(|x| {
        [lo.y, hi.y].into_iter().all(|y| {
            [lo.z, hi.z].into_iter().all(|z| {
                let c = Point3::new(x, y, z);
                let (u, v) = (c - a.0, c - b.0);
                let rounding = gamma(8) * (u.length() + v.length());
                (u.dot(a.1) - v.dot(b.1) * turn).abs() + rounding <= tol
            })
        })
    })
}

/// For each planar face, the first face of its group (module docs).
fn plane_groups(body: &Brep, faces: &[Face<'_>]) -> Vec<Option<FaceId>> {
    let Some(bx) = body.bounding_box() else {
        return vec![None; faces.len()];
    };
    let plane = |f: &Face<'_>| match f.surface() {
        Surface::Plane(s) => Some(plane_of(s)),
        _ => None,
    };
    let planes: Vec<_> = faces.iter().map(plane).collect();
    let tol = TOUCH * bx.size().length().max(1.0);
    grouped(&planes, tol, &bx)
        .into_iter()
        .map(|g| Some(faces.get(g?)?.id()))
        .collect()
}

/// For each plane, the first of its group: the first that starts one and lies within `tol` of
/// it all over `bx`.
fn grouped(planes: &[Option<(Point3, Vec3)>], tol: f64, bx: &Extent3d) -> Vec<Option<usize>> {
    let mut firsts: Vec<(usize, (Point3, Vec3))> = Vec::new();
    planes
        .iter()
        .enumerate()
        .map(|(k, own)| {
            let own = (*own)?;
            let first = firsts.iter().find(|(_, q)| one_plane(own, *q, tol, bx));
            if let Some((g, _)) = first {
                return Some(*g);
            }
            firsts.push((k, own));
            Some(k)
        })
        .collect()
}

fn near(d: f64, r: f64) -> bool {
    (d - r).abs() < TOUCH * r.abs().max(1.0)
}

/// Whether two surfaces are tangent, of the pairs the module names.
fn tangent(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Cylinder(c), Surface::Plane(s)) | (Surface::Plane(s), Surface::Cylinder(c)) => {
            let (q, n) = plane_of(s);
            let f = c.frame();
            across(f.z().as_vec(), n) && near((f.origin() - q).dot(n).abs(), c.radius().mm())
        }
        (Surface::Torus(t), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Torus(t)) => {
            let axis = t.frame().z().as_vec();
            let off = c.frame().origin() - t.frame().origin();
            let major = t.major().mm();
            along(c.frame().z().as_vec(), axis)
                && (off - axis * off.dot(axis)).length() < TOUCH * major.max(1.0)
                && near((major - c.radius().mm()).abs(), t.minor().mm())
        }
        (Surface::Torus(t), Surface::Plane(s)) | (Surface::Plane(s), Surface::Torus(t)) => {
            let (q, n) = plane_of(s);
            let axis = t.frame().z().as_vec();
            along(n, axis) && near((q - t.frame().origin()).dot(axis).abs(), t.minor().mm())
        }
        _ => false,
    }
}

fn edges_of(f: Face<'_>) -> BTreeSet<EdgeId> {
    f.uses().map(|u| u.edge().id()).collect()
}

/// Whether `s` has no closed form that [`tangent`] could read.
const fn is_net(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// What the edges between a net and another face tell, each pair both ways round.
#[derive(Default)]
struct Nets {
    /// The faces proved to meet smoothly along an edge they share ([`SMOOTH`]).
    smooth: BTreeMap<FaceId, BTreeSet<FaceId>>,
    /// The edges that could not be told, of the pairs not in `smooth`, by face and edge.
    open: BTreeMap<FaceId, Vec<UnresolvedFace>>,
}

impl Nets {
    fn of(
        body: &Brep,
        faces: &[Face<'_>],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BodyqError> {
        let mut out = Self::default();
        let mut seen = BTreeSet::new();
        for f in faces.iter().filter(|f| is_net(f.surface())) {
            for id in edges_of(*f) {
                stop.check()?;
                let Some(edge) = body.edge(id).filter(|_| seen.insert(id)) else {
                    continue;
                };
                let at: Vec<Face<'_>> = edge
                    .fins()
                    .map(|fin| fin.face)
                    .collect::<BTreeSet<_>>()
                    .into_iter()
                    .filter_map(|g| body.face(g))
                    .collect();
                let read = |g: &Face<'_>| has_form(g.surface()) || is_net(g.surface());
                // the edge comes up once, so every pair on it does, those without `f` too
                for (i, a) in at.iter().enumerate() {
                    for b in at.iter().skip(i + 1) {
                        let net = is_net(a.surface()) || is_net(b.surface());
                        if !net || out.are_smooth(a.id(), b.id()) {
                            continue;
                        }
                        let found = if at.len() == 2 && read(a) && read(b) {
                            across_edge(body, id, budget, stop)?
                        } else {
                            Across::Open(Unresolved::NotRead)
                        };
                        out.record([a.id(), b.id()], id, found);
                    }
                }
            }
        }
        let Self { smooth, open } = &mut out;
        for (f, open) in open {
            // another edge of the pair may have been proved since
            if let Some(with) = smooth.get(f) {
                open.retain(|o| !with.contains(&o.face));
            }
            open.sort_by_key(|o| (o.face, o.edge));
        }
        Ok(out)
    }

    /// Writes what `edge` tells of a pair at both its faces.
    fn record(&mut self, [a, b]: [FaceId; 2], edge: EdgeId, found: Across) {
        for (of, face) in [(a, b), (b, a)] {
            match found {
                Across::Smooth => {
                    self.smooth.entry(of).or_default().insert(face);
                }
                Across::AtAnAngle => {}
                Across::Open(why) => {
                    let open = UnresolvedFace { face, edge, why };
                    self.open.entry(of).or_default().push(open);
                }
            }
        }
    }

    fn are_smooth(&self, f: FaceId, g: FaceId) -> bool {
        self.smooth.get(&f).is_some_and(|with| with.contains(&g))
    }
}

/// How the two faces of an edge meet along it.
#[derive(Clone, Copy)]
enum Across {
    /// Proved within [`SMOOTH`] at every point.
    Smooth,
    /// Proved over [`SMOOTH`] at some point.
    AtAnAngle,
    Open(Unresolved),
}

fn across_edge(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Across, BodyqError> {
    // perf: about 65 M instructions for a rim of a round, where a torus is read in closed form;
    // the range of the net's normals costs five times that already
    let mut own = Budget::new(ALONG_EDGE.min(budget.remaining()));
    let found = tangent_all_along(body, edge, SMOOTH, &mut own, stop);
    // runs out here where the caller's budget has, not where the edge's share has
    budget.charge(own.used())?;
    Ok(match found {
        Ok(Tangency::Tangent { .. }) => Across::Smooth,
        Ok(Tangency::NotTangent { .. }) => Across::AtAnAngle,
        Ok(Tangency::Undecided { at, .. }) => Across::Open(Unresolved::Undecided { at }),
        Err(BodyqError::Exhausted { .. }) => Across::Open(Unresolved::Ceiling),
        Err(BodyqError::Refused(_) | BodyqError::Unsupported(_)) => {
            Across::Open(Unresolved::NotRead)
        }
        Err(e) => return Err(e),
    })
}

/// Whether `s` is a kind [`tangent`] reads.
const fn has_form(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Torus(_)
    )
}

/// The faces each face is tangent to, `nets` the pairs with a net among them.
fn tangent_faces(
    faces: &[Face<'_>],
    nets: &BTreeMap<FaceId, BTreeSet<FaceId>>,
    stop: &Stop,
) -> Result<Vec<Vec<TangentFace>>, BodyqError> {
    let kind = |f: &&Face<'_>| has_form(f.surface()) || nets.contains_key(&f.id());
    let read: Vec<&Face<'_>> = faces.iter().filter(kind).collect();
    let mut out = Vec::with_capacity(faces.len());
    for f in faces {
        stop.check()?;
        let mut found = Vec::new();
        let mut mine = None;
        let smooth = nets.get(&f.id());
        for g in &read {
            if smooth.is_some_and(|with| with.contains(&g.id())) {
                found.push(TangentFace {
                    face: g.id(),
                    shares_edge: true,
                });
            } else if g.id() != f.id() && tangent(f.surface(), g.surface()) {
                let mine = mine.get_or_insert_with(|| edges_of(*f));
                found.push(TangentFace {
                    face: g.id(),
                    shares_edge: g.uses().any(|u| mine.contains(&u.edge().id())),
                });
            }
        }
        out.push(found);
    }
    Ok(out)
}

/// Whether each face is a full-round end ([`PullFacts::full_round`]).
fn full_rounds(body: &Brep, faces: &[Face<'_>], tangents: &[Vec<TangentFace>]) -> Vec<bool> {
    let tol = body
        .bounding_box()
        .map_or(TOUCH, |bx| TOUCH * bx.size().length().max(1.0));
    // the unit normal of each plane a face meets along an edge and is tangent to, turned away
    // from the axis of `c`
    let met = |c: &Cylinder, t: &[TangentFace]| -> Vec<Vec3> {
        t.iter()
            .filter(|t| t.shares_edge)
            .filter_map(|t| match body.face(t.face)?.surface() {
                Surface::Plane(s) => {
                    let (q, n) = plane_of(s);
                    let side = (q - c.frame().origin()).dot(n);
                    Some(n * side.signum())
                }
                _ => None,
            })
            .collect()
    };
    faces
        .iter()
        .zip(tangents)
        .map(|(f, own)| {
            let Surface::Cylinder(c) = f.surface() else {
                return false;
            };
            let mut planes = met(c, own);
            if planes.is_empty() {
                return false;
            }
            let mine = edges_of(*f);
            for (g, theirs) in faces.iter().zip(tangents) {
                if let Surface::Cylinder(d) = g.surface()
                    && g.id() != f.id()
                    && one_cylinder(c, d, tol)
                    && g.uses().any(|u| mine.contains(&u.edge().id()))
                {
                    planes.extend(met(c, theirs));
                }
            }
            // parallel planes on opposite sides look opposite ways from the axis
            planes.iter().enumerate().any(|(i, a)| {
                let rest = planes.iter().skip(i + 1);
                rest.into_iter().any(|b| along(*a, *b) && a.dot(*b) < 0.0)
            })
        })
        .collect()
}

/// Whether two cylinders that share an edge are one, within `tol`.
fn one_cylinder(a: &Cylinder, b: &Cylinder, tol: f64) -> bool {
    let (za, zb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let off = b.frame().origin() - a.frame().origin();
    along(za, zb)
        && (a.radius().mm() - b.radius().mm()).abs() <= tol
        && off.cross(za).length() <= tol
}

/// What keeps `f` from pulling free.
fn catch(
    body: &Brep,
    f: Face<'_>,
    pull: &Given,
    floors: &Floors<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Catch, BodyqError> {
    let Some(out) = outward(f) else {
        return Ok(Catch::NotRead);
    };
    match f.surface() {
        Surface::Plane(s) => {
            let n = s.frame().z().as_vec() * out;
            if across(n, pull.p) {
                return Ok(Catch::Free);
            }
            if !along(n, pull.p) {
                return Ok(Catch::NotRead);
            }
            if n.dot(pull.p) > 0.0 {
                return Ok(Catch::Free);
            }
            floors.under(body, f, s, pull, budget, stop)
        }
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            if along(axis, pull.p) {
                Ok(Catch::Free)
            } else if out * c.sense().sign() < 0.0 {
                Ok(Catch::Hole)
            } else if across(axis, pull.p) {
                faces_back(body, f, c, pull, budget, stop)
            } else {
                Ok(Catch::NotRead)
            }
        }
        _ => Ok(Catch::NotRead),
    }
}

/// Whether the ruling of the outside cylinder `c`, across the pull, whose normal is against the
/// pull runs on face `f`.
fn faces_back(
    body: &Brep,
    f: Face<'_>,
    c: &Cylinder,
    pull: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Catch, BodyqError> {
    // the ruling is looked for over all that may hold the face, and read on what it reaches
    let (Some(uv), Some(reach)) = (f.uv_enclosure(), f.uv_extent()) else {
        return Ok(Catch::Undecided);
    };
    let (lo, hi) = (uv.min().x, uv.max().x);
    let (x, y) = (c.frame().x().dot(pull.p), c.frame().y().dot(pull.p));
    let turn = c.arcs().length();
    // `u` is a length: a ruling within coincidence of the face's end is on it
    let near = coincidence(body, f.accuracy());
    let ruling = c.arcs().of_direction(-x, -y);
    // every turn with a point of the face within coincidence of the ruling, and more
    let ends = near * FARTHEST;
    let Some((slack, lifts)) = lifts(ruling, [lo - ends, hi + ends], turn) else {
        return Ok(Catch::Undecided);
    };
    let mut undecided = false;
    // of the strips of all the lifts together
    let mut read = 0;
    for lift in lifts {
        stop.check()?;
        budget.charge(1)?;
        // the straight way decides: `u` runs slower at an arc's ends than at its middle, and
        // which of them the ruling is at is the cylinder's frame's doing
        if ruling_gap(c, pull.p, lift.clamp(lo, hi), slack).lo > near {
            continue;
        }
        let u = lift.clamp(reach.min().x, reach.max().x);
        if is_on_ruling(u, lift, slack, near) || ruling_gap(c, pull.p, u, slack).hi <= near {
            let pieces = iso_pieces(body, f.id(), Running::V, u, budget, stop)?;
            let widest = pieces
                .iter()
                .map(|p| p.span)
                .max_by(|a, b| a.length().total_cmp(&b.length()));
            if let Some(span) = widest
                && span.length() > near
            {
                return Ok(Catch::FacesBack {
                    at: c.point(Point2::new(u, span.mid())),
                });
            }
        }
        // no piece found is no proof: the strip the ruling lies in, for its rounding, is off
        // the face but for lengths within coincidence
        let strip = [lift.min(u) - slack, lift.max(u) + slack];
        let v = [uv.min().y, uv.max().y];
        undecided |= !is_strip_off(f, strip, v, near, &mut read, budget, stop)?;
    }
    Ok(if undecided {
        Catch::Undecided
    } else {
        Catch::Free
    })
}

/// The distance from the points of `c` at `u` to its ruling whose normal is against `p`, for an
/// error of `u` within `slack`; whole turns of `u` do not count.
fn ruling_gap(c: &Cylinder, p: Vec3, u: f64, slack: f64) -> Ivl {
    let a = c.arcs();
    let (cu, su) = a.cos_sin(Ivl::from(u), a.piece(u, Approach::Above));
    let (x, y) = (
        dot(c.frame().x().as_vec(), p),
        dot(c.frame().y().as_vec(), p),
    );
    let long = (x.square() + y.square()).sqrt();
    // the ruling is at `-(x, y) / long`
    let chord = ((cu + x / long).square() + (su + y / long).square()).sqrt();
    let off = FASTEST * slack * (1.0 + gamma(4));
    Ivl::from(c.radius().mm()) * chord + Ivl::new(-off, off)
}

/// Whether the points at `u` are proved within `near` of the true ruling, which lies within
/// `slack` of `lift`, by the fastest a point moves with `u`: enough, and never needed
/// ([`ruling_gap`]).
fn is_on_ruling(u: f64, lift: f64, slack: f64, near: f64) -> bool {
    FASTEST * ((u - lift).abs() + slack) * (1.0 + gamma(4)) <= near
}

/// `u` plus every whole number of turns that brings it within `[lo, hi]`, ascending, with a
/// bound on the error of each, that of `u` included; one past an end by that error may be among
/// them, so each is a candidate only. `None` where they are not told apart or are more than
/// [`PAIRS`]: nothing is known then.
fn lifts(u: f64, [lo, hi]: [f64; 2], turn: f64) -> Option<(f64, impl Iterator<Item = f64>)> {
    let slack = gamma(32) * (u.abs() + lo.abs() + hi.abs() + turn);
    // With this, each lift passes the one before by over half a turn, and the counts, under
    // `1 / gamma(32)`, are whole numbers that a step of 1 moves. False for a NaN.
    let told_apart = slack < 0.25 * turn;
    if !told_apart {
        return None;
    }
    // one more at each end, for the rounding of the count
    let first = ((lo - u) / turn).ceil() - 1.0;
    let last = ((hi - u) / turn).floor() + 1.0;
    #[allow(clippy::cast_precision_loss)]
    let most = PAIRS as f64;
    if last - first > most {
        return None;
    }
    let counts = core::iter::successors(Some(first), move |k| (*k < last).then_some(k + 1.0));
    let within = move |x: &f64| lo - slack <= *x && *x <= hi + slack;
    Some((slack, counts.map(move |k| u + k * turn).filter(within)))
}

/// Whether the strip `u` of the parameters of `f` over `v` is proved off the face but for
/// stretches of `v` no longer than `near` once those that touch are joined. `read` counts the
/// cells, those of earlier strips included: past [`PAIRS`] nothing is proved.
fn is_strip_off(
    f: Face<'_>,
    u: [f64; 2],
    v: [f64; 2],
    near: f64,
    read: &mut usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut sides = f.cell_sides();
    let mut left = Vec::new();
    let mut todo = VecDeque::from([v]);
    while let Some([a, b]) = todo.pop_front() {
        stop.check()?;
        budget.charge(1)?;
        *read += 1;
        let Some(cell) = Extent2d::from_bounds(u[0], a, u[1], b) else {
            return Ok(false);
        };
        if *read > PAIRS {
            return Ok(false);
        }
        match sides.side_of(cell) {
            Some(UvSide::Outside) => {}
            Some(UvSide::Inside) => return Ok(false),
            _ if b - a <= 0.25 * near => left.push([a, b]),
            _ => {
                let m = 0.5 * a + 0.5 * b;
                todo.extend([[a, m], [m, b]]);
            }
        }
    }
    Ok(longest(&mut left) <= near)
}

/// An upper bound on `hi - lo`: the difference itself where that is a float.
fn length_above(lo: f64, hi: f64) -> f64 {
    let (d, rest) = two_sum(hi, -lo);
    if d.is_nan() {
        f64::INFINITY
    } else if rest > 0.0 {
        d.next_up()
    } else {
        d
    }
}

/// An upper bound on the length of the longest interval the union of `parts` holds
/// ([`length_above`]); zero for none.
fn longest(parts: &mut [[f64; 2]]) -> f64 {
    parts.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut most = 0.0_f64;
    let mut run: Option<[f64; 2]> = None;
    for &mut [a, b] in parts {
        let joined = match run {
            Some([lo, hi]) if a <= hi => [lo, hi.max(b)],
            _ => [a, b],
        };
        most = most.max(length_above(joined[0], joined[1]));
        run = Some(joined);
    }
    most
}

/// Ranges across the pull (two square directions) and along it.
type Ranges = [Ivl; 3];

/// A face that may look up along the pull somewhere above the parting plane.
struct Floor<'a> {
    face: Face<'a>,
    /// Holds the face's region.
    uv: Option<Extent2d>,
    ranges: Ranges,
}

/// The possible floors of a body for a pull.
struct Floors<'a> {
    /// Two directions square to the pull, to rounding, and the pull.
    axes: [Vec3; 3],
    /// The most each of the first two changes along the pull, for one of height.
    drift: [f64; 2],
    /// The parting plane's height along the pull.
    base: Ivl,
    all: Vec<Floor<'a>>,
}

/// The overlap of two ranges; `None` where they are proved apart.
fn overlap(a: Ivl, b: Ivl) -> Option<[f64; 2]> {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    (lo <= hi).then_some([lo, hi])
}

/// Where cells of a face and of its floors overlap by no more than coincidence one way across
/// the pull: the narrow ranges, by that way.
#[derive(Default)]
struct Strips([Vec<[f64; 2]>; 2]);

impl Strips {
    /// Whether the overlap `at` is no wider than `near` one way; it is then kept.
    fn takes(&mut self, at: [[f64; 2]; 2], near: f64) -> bool {
        for (kept, [lo, hi]) in self.0.iter_mut().zip(at) {
            if length_above(lo, hi) <= near {
                kept.push([lo, hi]);
                return true;
            }
        }
        false
    }

    /// Whether no square wider than `near` fits in the strips together. Each lies in a band
    /// across `x` or one across `y`; with the bands that touch joined and none wider than
    /// `near`, a wider square has an `x` in none of the first and a `y` in none of the second,
    /// and that point of it is in no strip.
    fn are_narrow(&mut self, near: f64) -> bool {
        self.0.iter_mut().all(|parts| longest(parts) <= near)
    }
}

/// What is known of a pair of cells.
enum Pair {
    /// Nothing of the floor's cell is under the face's, but for a strip kept.
    Apart,
    /// A point of the floor, and the face's point over it.
    Found(Point3, Point3),
    /// Neither yet; whether the face's cell is the wider.
    Open(bool),
}

/// A face that looks back at the parting plane, on its plane.
struct Ceiling<'a> {
    face: Face<'a>,
    plane: &'a Plane,
    /// The face's ranges.
    ranges: Ranges,
    /// The body's coincidence at it.
    near: f64,
}

/// The unit direction square to `p` nearest to `v`'s; `v` is not along `p`.
fn square_to(v: Vec3, p: Vec3) -> Vec3 {
    let x = v - p * v.dot(p);
    let x = x * (1.0 / x.length());
    // once more, for what the first left when `v` is near `p`
    let x = x - p * x.dot(p);
    x * (1.0 / x.length())
}

fn dot(a: Vec3, b: Vec3) -> Ivl {
    let part = |x: f64, y: f64| Ivl::from(x) * Ivl::from(y);
    part(a.x, b.x) + part(a.y, b.y) + part(a.z, b.z)
}

/// The point of plane `s` straight along `p` from `from`, with its parameters. Read from the
/// plane itself, whose own point may be far from the face: a plane square to the pull within
/// [`SQUARE`] is there at another height.
fn on_plane_along(s: &Plane, from: Point3, p: Vec3) -> Option<(Point2, Point3)> {
    let (o, n) = plane_of(s);
    let t = (o - from).dot(n) / n.dot(p);
    let off = (from + p * t) - o;
    let frame = s.frame();
    let uv = Point2::new(off.dot(frame.x().as_vec()), off.dot(frame.y().as_vec()));
    (uv.x.is_finite() && uv.y.is_finite()).then(|| (uv, s.point(uv)))
}

/// Whether the square of side `side` about `uv` is proved inside `f`: a cell that holds it, its
/// sides rounded outward, is.
fn holds_square(f: Face<'_>, uv: Point2, side: f64) -> bool {
    let h = 0.5 * side;
    let (lo, hi) = (|x: f64| (x - h).next_down(), |x: f64| (x + h).next_up());
    Extent2d::from_bounds(lo(uv.x), lo(uv.y), hi(uv.x), hi(uv.y))
        .is_some_and(|c| f.side_of_cell(c) == Some(UvSide::Inside))
}

impl<'a> Floors<'a> {
    fn of(body: &Brep, faces: &[Face<'a>], normals: &[Option<[f64; 2]>], pull: &Given) -> Self {
        let p = pull.p;
        // a wall's normal, when the body has one, lines the ranges up with its sides
        let wall = faces.iter().find_map(|f| match f.surface() {
            Surface::Plane(s) => Some(s.frame().z().as_vec()).filter(|n| across(*n, p)),
            _ => None,
        });
        let x = wall.unwrap_or_else(|| {
            let least = p.x.abs().min(p.y.abs()).min(p.z.abs());
            if p.x.abs() <= least {
                Vec3::X
            } else if p.y.abs() <= least {
                Vec3::Y
            } else {
                Vec3::Z
            }
        });
        let x = square_to(x, p);
        let axes = [x, square_to(p.cross(x), p), p];
        // a step `t` along `p` rises by `t p . p` and goes across by `t` times these
        let drift = [axes[0], axes[1]].map(|a| dot(a, p).mag() * (1.0 + gamma(16)));
        let base = dot(pull.origin.to_vec(), p);
        let mut out = Self {
            axes,
            drift,
            base,
            all: Vec::new(),
        };
        for (f, n) in faces.iter().zip(normals) {
            // a sheet's face bounds no material; one with every normal square to the pull or
            // back from it is no floor
            if outward(*f).is_none() || n.is_some_and(|[lo, _]| lo >= FRAC_PI_2 - SQUARE) {
                continue;
            }
            let uv = f.uv_enclosure();
            let ranges = out.of_face(body, *f, uv);
            out.all.push(Floor {
                face: *f,
                uv,
                ranges,
            });
        }
        out
    }

    /// The ranges of the whole of `f`, whose region `uv` holds.
    fn of_face(&self, body: &Brep, f: Face<'_>, uv: Option<Extent2d>) -> Ranges {
        let bx = f.surface_box().or_else(|| body.bounding_box());
        let boxed = bx.map_or([Ivl::whole(); 3], |bx| self.axes.map(|d| box_along(bx, d)));
        uv.map_or(boxed, |uv| self.cell(f, uv, &boxed))
    }

    /// Whether plane `s` of face `f`, which faces back along the pull, is over a floor.
    fn under<'b>(
        &self,
        body: &Brep,
        f: Face<'b>,
        s: &'b Plane,
        pull: &Given,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Catch, BodyqError> {
        let near = coincidence(body, f.accuracy());
        let Some(uv) = f.uv_enclosure() else {
            return Ok(Catch::Undecided);
        };
        let ceiling = Ceiling {
            face: f,
            plane: s,
            ranges: self.of_face(body, f, Some(uv)),
            near,
        };
        // the face's own heights: its plane's point may be far from it
        if ceiling.ranges[2].hi <= self.start(pull, near) {
            return Ok(Catch::Free);
        }
        let mut strips = Strips::default();
        let mut undecided = false;
        for floor in &self.all {
            if floor.face.id() == f.id() {
                continue;
            }
            let Some(at) = self.meet(&ceiling.ranges, &floor.ranges, pull, near) else {
                continue;
            };
            if strips.takes(at, near) {
                continue;
            }
            let Some(their) = floor.uv else {
                undecided = true;
                continue;
            };
            let mut todo = VecDeque::from([(uv, their)]);
            let mut read = 0;
            while let Some((a, b)) = todo.pop_front() {
                stop.check()?;
                budget.charge(1)?;
                read += 1;
                if read > PAIRS {
                    undecided = true;
                    break;
                }
                match self.pair((&ceiling, a), (floor, b), pull, &mut strips, budget, stop)? {
                    Pair::Apart => {}
                    Pair::Found(under, at) => {
                        return Ok(Catch::Overhang {
                            at,
                            floor: floor.face.id(),
                            under,
                        });
                    }
                    // the wider of the two cells is quartered
                    Pair::Open(true) => todo.extend(quarters(a).map(|a| (a, b))),
                    Pair::Open(false) => todo.extend(quarters(b).map(|b| (a, b))),
                }
            }
        }
        Ok(if undecided || !strips.are_narrow(near) {
            Catch::Undecided
        } else {
            Catch::Free
        })
    }

    /// The height at or below which a point is proved on the parting plane, to coincidence.
    fn start(&self, pull: &Given, near: f64) -> f64 {
        (self.base + Ivl::from(pull.on_plane.max(near))).lo
    }

    /// The overlap across the pull of a face's ranges and of a floor's as the pull carries them
    /// to it; `None` where nothing of the floor is under the face above the parting plane, but
    /// for coincidence.
    fn meet(
        &self,
        face: &Ranges,
        floor: &Ranges,
        pull: &Given,
        near: f64,
    ) -> Option<[[f64; 2]; 2]> {
        if length_above(floor[2].lo, face[2].hi) <= near || floor[2].hi <= self.start(pull, near) {
            return None;
        }
        // the floor's part that counts is between the parting plane and the face
        let start = floor[2].lo.max(self.base.lo);
        let rise = (Ivl::from(face[2].hi) - Ivl::from(start)).mag();
        let [x, y] = self.drift.map(|d| {
            let by = d * rise * (1.0 + gamma(4));
            // an unbounded rise is no bound
            let by = if by.is_nan() { f64::INFINITY } else { by };
            Ivl::new(-by, by)
        });
        Some([
            overlap(face[0], floor[0] + x)?,
            overlap(face[1], floor[1] + y)?,
        ])
    }

    /// The ranges of `f`'s surface over `uv`, met with `whole`, which holds the face's own.
    fn cell(&self, f: Face<'_>, uv: Extent2d, whole: &Ranges) -> Ranges {
        let mut out = self
            .axes
            .map(|d| f.surface().range_along(d, uv).unwrap_or_else(Ivl::whole));
        for (r, w) in out.iter_mut().zip(whole) {
            if w.lo <= r.hi && r.lo <= w.hi {
                *r = Ivl::new(r.lo.max(w.lo), r.hi.min(w.hi));
            }
        }
        out
    }

    /// The cell `a` of `over` against the cell `b` of `floor`.
    fn pair(
        &self,
        (over, a): (&Ceiling<'_>, Extent2d),
        (floor, b): (&Floor<'_>, Extent2d),
        pull: &Given,
        strips: &mut Strips,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Pair, BodyqError> {
        let (f, g, near) = (over.face, floor.face, over.near);
        let mine = self.cell(f, a, &over.ranges);
        let theirs = self.cell(g, b, &floor.ranges);
        let Some(at) = self.meet(&mine, &theirs, pull, near) else {
            return Ok(Pair::Apart);
        };
        if f.side_of_cell(a) == Some(UvSide::Outside)
            || g.side_of_cell(b) == Some(UvSide::Outside)
            || strips.takes(at, near)
        {
            return Ok(Pair::Apart);
        }
        if let Some((under, at)) = self.witness(over, g, b, at, pull) {
            return Ok(Pair::Found(under, at));
        }
        // a curved floor's cell may look back from the pull all over
        if let Some(out) = outward(g)
            && !matches!(g.surface(), Surface::Plane(_))
        {
            let looks = g
                .surface()
                .normal_angle_over(b, pull.p * out, &mut |_| false, budget, stop)
                .map_err(|e: SurfaceError| BodyqError::of_surface(e, g.id()))?;
            if looks.is_some_and(|[lo, _]| lo >= FRAC_PI_2 - SQUARE) {
                return Ok(Pair::Apart);
            }
        }
        let size = |r: &Ranges| (r[0].hi - r[0].lo).max(r[1].hi - r[1].lo);
        Ok(Pair::Open(size(&mine) > size(&theirs)))
    }

    /// A point of floor `g` that looks up along the pull, above the parting plane, and the point
    /// of the face straight over it, proved to have a square of the coincidence about it on the
    /// face. A flat floor's point is under the middle of the overlap `at` and has such a square
    /// too; a curved floor's is the middle of the cell `b`, and that point alone is proved
    /// inside its trim.
    fn witness(
        &self,
        over: &Ceiling<'_>,
        g: Face<'_>,
        b: Extent2d,
        at: [[f64; 2]; 2],
        pull: &Given,
    ) -> Option<(Point3, Point3)> {
        let (p, near) = (pull.p, over.near);
        let out = outward(g)?;
        let (uv, under) = match g.surface() {
            Surface::Plane(s) => {
                let [x, y] = at.map(|[lo, hi]| 0.5 * lo + 0.5 * hi);
                // from the face's height, where the overlap was read
                let level = over.ranges[2].hi;
                let from = self.axes[0] * x + self.axes[1] * y + p * level;
                on_plane_along(s, Point3::ORIGIN + from, p)?
            }
            s => (b.mid(), s.point(b.mid())),
        };
        let n = g.surface().normal(uv, ABOVE)?;
        if n.dot(p) * out <= SQUARE {
            return None;
        }
        let on_floor = match g.surface() {
            Surface::Plane(_) => holds_square(g, uv, near),
            _ => g.contains_uv(uv) == Some(UvSide::Inside),
        };
        let (st, above) = on_plane_along(over.plane, under, p)?;
        let clear = (above - under).dot(p) > near && pull.height(under) > pull.on_plane.max(near);
        (clear && on_floor && holds_square(over.face, st, near)).then_some((under, above))
    }
}

/// The four quarters of `r`.
fn quarters(r: Extent2d) -> impl Iterator<Item = Extent2d> {
    let (lo, hi, m) = (r.min(), r.max(), r.mid());
    [
        (lo.x, lo.y, m.x, m.y),
        (m.x, lo.y, hi.x, m.y),
        (lo.x, m.y, m.x, hi.y),
        (m.x, m.y, hi.x, hi.y),
    ]
    .into_iter()
    .filter_map(|(a, b, c, d)| Extent2d::from_bounds(a, b, c, d))
}

#[cfg(test)]
#[path = "pull_side_tests.rs"]
mod tests;
