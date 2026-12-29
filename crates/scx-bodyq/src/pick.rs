// Written for solidcorex. Apache-2.0.
//! [`pick`]: the faces, edges or vertices of a body within an aperture of a ray (research 74
//! §51), each place with its depth along the ray.
//!
//! The pin's ray picks took the nearest hit (`face_hit_by_ray`), a list of face hits without
//! an aperture (`face_hits_by_ray`), or the nearest edge to the ray (`edge_closest_to_ray`),
//! each with its own tolerance argument. Here every place within the aperture of the ray is
//! returned, sorted by (depth, id), and the caller chooses; it is [`pick_at`](crate::pick_at)
//! for a ray, with the same aperture and the same ordering rule. [`pick_first`] returns the
//! first face alone, without searching the faces that lie past it.
//!
//! **What is a hit.** The ray is the half-line from its origin, as far as the body's box
//! reaches. A face has a hit at each place the ray crosses or touches the face as trimmed
//! (distance zero), at the ray's depth there. A face the ray does not cross but passes within
//! the aperture of has one hit, at the depth of the ray's nearest approach to it. An edge has
//! one hit for each stretch of its curve within the aperture of the ray, at the nearest
//! approach. A vertex has one hit at its nearest approach. The aperture is widened by the
//! entity's coincidence, as `pick_at`'s is, and no hit is farther than that from the ray, whose
//! start is its nearest point to what lies behind it.
//!
//! **How an approach is found.** The edge's curve meets the thin cylinder of the aperture's
//! radius about the ray (`intersect_curve`, closed form on every analytic curve); the nearest
//! approach in each stretch between an entry and an exit is the least distance from the curve to the ray
//! there, searched with proved bounds ([`least`]): the curve may have several dips in it. Behind the
//! ray's start the cylinder gives way to the sphere about the start; a stretch may pass from one to
//! the other. A
//! face's nearest approach is its boundary edges' (a ray not crossing a trimmed plane or a
//! curved face's trim comes nearest on its boundary), or the ray's start's (a ray that starts
//! beside the face and leaves it), or, for a sphere, cylinder, cone or torus, the dip of the distance to the
//! surface inside the ray's crossing of the surface offset by the aperture (an offset of each
//! of those is a surface of the same kind). A ray that crosses a sphere or cylinder only outside
//! the face has no such dip: its nearest approach is its boundary edges' or one of its own ends',
//! the nearest of them. Of places equally near, as far as their distances are known
//! ([`Approach::nearest`]), the first along the ray is the face's. A distance is known to the
//! rounding of the point, of its displacement from the ray's start for a line, circle or ellipse
//! and of its coordinates for the other curves. Where that, or the search, leaves more than the
//! zone and another place may be as near, the pick is
//! [`RayUndecided`](BodyqUnsupported::RayUndecided).
//!
//! **Undecided places.** A place whose uv the face's boundary test cannot place is no hit and no
//! miss: where it would be the face's hit (a crossing, a dip, the nearest of a ray's ends, or
//! the end of a stretch along the face) the pick is
//! [`RayUndecided`](BodyqUnsupported::RayUndecided) naming the face.
//!
//! **Not covered.** A ray running parallel to a face at a standoff within the aperture, with
//! no crossing, is picked at its boundary edge's nearest approach (where it leaves the face),
//! not where it first comes over it. The dips of a cone or torus face are searched by golden
//! section, one for each place the ray enters or leaves the reach: of two so near each other that
//! they share one, the shallower may be the one found.
//!
//! **NURBS and procedural faces** (PT400). A crossing is the certified curve-surface search's
//! (research 77 §6.3), a procedural face read through its net within the zone. Where the ray
//! does not cross such a face, its dips are found by the same search run at the reach as its
//! tolerance, which reports every run of the ray within the reach of the net, each placed at
//! the least foot distance near it ([`free_form_dips`]). The search reports turning points, which
//! the ray's start is not: a ray that starts beside the face and leaves it is measured from there
//! as beside any other face, against the boundary's approaches. A box the search cannot prove is
//! [`BodyqUnsupported::RayUndecided`] naming the face or edge, never a sample; a procedural
//! face with no net within the zone, near the ray, is [`BodyqUnsupported::Nurbs`].
//!
//! **Edges and vertices of a face hit** (the pin's #22030, #23763). A ray through an edge or a
//! vertex picks every face there at the same depth: each face's own crossing, or, where its uv
//! test places the crossing just outside, the nearest approach of its boundary edge (distance
//! zero within coincidence). A face whose box, grown by the reach, the ray passes clear of is
//! skipped before any search, and an aperture that is not finite is refused.
//!
//! **A ray along a face** (the pin's `query::brep::face_hits`). Where the ray lies along a
//! face's surface (a plane it runs in, a cylinder's ruling), that face has no hit along the
//! stretch, its ends on its boundary included: a ray down a wall from the top's rim meets the
//! top there and the bottom where it leaves, never the wall, however rounding orders the
//! wall's stretch against the top's crossing, and a ray up a block's corner edge meets only the
//! bottom and the top. The exceptions are the pin's too: a stretch's end inside the face (a
//! curved face grazed: its ends are hits), and where the ray passes over one of the face's
//! edges onto another face it lies along (a rim grazed, coplanar faces). The pin's seam and
//! pole ends are not told apart here: an end on a seam is on the boundary.

use core::cmp::Ordering;
use core::f64::consts::PI;
use std::borrow::Cow;
use std::collections::BTreeSet;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, EntityKind, Face, FaceId, UvSide};
use scx_curve::{Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Cone, CurveSurfaceHit, Cylinder, Sphere, Surface, SurfaceError, Torus, TurnedHit, Turns,
    curve_within_nurbs, intersect_curve, read_as,
};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::geom::{FaceFoot, coincidence, face_foot, recorded, segment_distance, slab, uv_rank};
use crate::pick_at::faceless;
use crate::reach::{finite_point, unit3};

mod least;

/// A place on a ray within the aperture of an entity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RayPicked {
    /// The face, edge or vertex.
    pub entity: Entity,
    /// How far along the ray the place is, from its origin.
    pub depth: f64,
    /// The distance from the ray to the entity there: zero where the ray crosses a face.
    pub distance: f64,
    /// The point of the entity: where the ray crosses a face, else the entity's nearest point
    /// to the ray.
    pub at: Point3,
}

impl RayPicked {
    /// The order of hits: by depth, then by entity.
    fn along(&self, o: &Self) -> Ordering {
        self.depth
            .total_cmp(&o.depth)
            .then(self.entity.cmp(&o.entity))
    }
}

/// The ray: from `p` along the unit `d`, `t` in `[0, len]`.
#[derive(Clone, Copy)]
struct Ray {
    p: Point3,
    d: Vec3,
    len: f64,
}

impl Ray {
    fn at(&self, t: f64) -> Point3 {
        self.p + self.d * t
    }

    /// The distance from `q` to the ray and the depth of its nearest point.
    fn near(&self, q: Point3) -> (f64, f64) {
        segment_distance(self.p, self.d, self.len, q)
    }

    /// `curve`'s point at `s` from the ray's start.
    fn displacement(&self, curve: &Curve, s: f64) -> Vec3 {
        match curve {
            // The same value: no kind but the conics and lines has a point about another.
            Curve::Nurbs(_) => curve.point(s) - self.p,
            _ => curve.point_about(s, self.p),
        }
    }

    /// The direction, enclosed: making it unit took fewer than eight operations a component.
    fn enclosed_direction(&self) -> Vec3<Ivl> {
        self.d.map(enclosed_unit)
    }

    /// The displacement from the ray's nearest point to the point at `w` from its start,
    /// enclosed. Every rounding is of `w`'s own components: where the ray starts does not enter.
    fn off(&self, w: Vec3<Ivl>) -> Vec3<Ivl> {
        let d = self.enclosed_direction();
        let t = w.dot(d);
        w - d * Ivl::new(t.lo.clamp(0.0, self.len), t.hi.clamp(0.0, self.len))
    }

    /// The distance from the ray to the point at `w` from its start, enclosed.
    fn gap(&self, w: Vec3<Ivl>) -> Ivl {
        self.off(w).norm()
    }

    /// The distance to the ray from the point at `w` from its start.
    fn away(&self, w: Vec3) -> f64 {
        (w - self.d * w.dot(self.d).clamp(0.0, self.len)).length()
    }

    /// The sphere of radius `r` about the ray's start, whole: behind the start it bounds what is
    /// within `r` of the ray, as the [`tube`](Self::tube) does before it.
    fn ball(&self, r: f64) -> Result<(Surface, Extent2d), BodyqError> {
        let ray = BodyqError::Defect(BodyqDefect::Ray);
        let frame = Frame::new(self.p, Vec3::Z, Vec3::X).ok_or(ray)?;
        let ball = Sphere::new(frame, Length::from_mm(r), Sense::Forward).map_err(|_| ray)?;
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).ok_or(ray)?;
        Ok((Surface::Sphere(ball), se))
    }

    /// The thin cylinder of radius `r` about the ray's line, with the uv box that spans the ray
    /// and `r` more at either end.
    fn tube(&self, r: f64) -> Result<(Surface, Extent2d), BodyqError> {
        let ray = BodyqError::Defect(BodyqDefect::Ray);
        // The axis the ray runs least along is a hint well off it.
        let hint = if self.d.x.abs() <= self.d.y.abs() && self.d.x.abs() <= self.d.z.abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if self.d.y.abs() <= self.d.z.abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let frame = Frame::new(self.p, self.d, hint).ok_or(ray)?;
        let cyl = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).map_err(|_| ray)?;
        let se = Extent2d::from_bounds(0.0, -r, 2.0 * PI * r, self.len + r).ok_or(ray)?;
        Ok((Surface::Cylinder(cyl), se))
    }
}

/// A ray cast at a body: the ray as far as the body's box reaches, and how near an entity's box
/// it must come for the entity to be searched.
struct Cast {
    ray: Ray,
    aperture: f64,
    /// The aperture and the body's coincidence.
    reach: f64,
    /// The box of the ray, grown by the reach.
    window: Extent3d,
}

impl Cast {
    /// `None` where nothing of the body can be near the ray.
    fn new(
        body: &Brep,
        origin: Point3,
        direction: Vec3,
        aperture: Length,
    ) -> Result<Option<Self>, BodyqError> {
        let aperture = aperture.mm();
        if !aperture.is_finite() || aperture < 0.0 {
            return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
        }
        finite_point(origin)?;
        let d = unit3(direction)?;
        let Some(bx) = body.bounding_box() else {
            return Ok(None);
        };
        let len = (bx.max_distance_to_point(origin) + aperture) * 1.0625 + 1.0;
        let ray = Ray { p: origin, d, len };
        let reach = aperture + coincidence(body, None);
        let window = Extent3d::spanning(origin, ray.at(len)).and_then(|b| b.expanded(reach));
        Ok(window.map(|window| Self {
            ray,
            aperture,
            reach,
            window,
        }))
    }

    /// Whether the ray comes within the reach of an entity's box; an unbounded one is near.
    fn comes_near(&self, bx: Option<Extent3d>) -> bool {
        bx.and_then(|b| b.expanded(self.reach))
            .is_none_or(|b| slab(&b, self.ray.p, self.ray.d, self.ray.len).is_some())
    }

    /// The faces whose boxes the ray comes near, each with its box, in id order.
    fn faces<'a>(&self, body: &'a Brep) -> impl Iterator<Item = (Face<'a>, Option<Extent3d>)> {
        body.faces_meeting(self.window)
            .map(|f| (f, f.bounding_box()))
            .filter(|&(_, bx)| self.comes_near(bx))
    }

    /// A depth no hit of `face` lies before: where the ray enters `bx`, the face's box, rounded
    /// down, or 0 where that is not known.
    ///
    /// The box holds the face grown by its rim's records and the resolution. It is grown here by
    /// the aperture and by as much once more, as a hit may lie within them of an edge that lies
    /// within them of the surface. The depth's rounding, and that of the hits', is a rounding of
    /// the ray's points, so it is taken as a growth of the box too.
    fn entry(&self, face: Face<'_>, bx: Option<Extent3d>) -> f64 {
        let Ray { p, d, len } = self.ray;
        let size = len + p.x.abs().max(p.y.abs()).max(p.z.abs());
        // perf: how far the box was grown is read off it: the records themselves are found by a
        // walk of the rim, which on a face of many edges costs more than its search.
        bx.zip(face.surface_box())
            .and_then(|(b, own)| {
                let grown = own.x_min() - b.x_min();
                b.expanded(self.aperture + grown + rounding_of_copies(size).mm())
            })
            .and_then(|b| slab(&b, p, d, len))
            .map_or(0.0, |(entry, _)| entry)
    }
}

/// A unit direction's component as computed from a vector, enclosed about the exact one: fewer
/// than eight operations made it.
fn enclosed_unit(x: f64) -> Ivl {
    let off = gamma(8) * x.abs();
    Ivl::new(x - off, x + off)
}

/// Every face, edge or vertex of `body` (as `want` says) whose distance from the ray from
/// `origin` along `direction` is within `aperture` of it (plus the entity's coincidence),
/// sorted by (depth, id). See the module for what a hit is.
///
/// Work is charged to `budget` and `stop` is checked before each entity; the same body and
/// ray charge the same work every time. A ray that picks nothing is an empty answer.
///
/// # Errors
///
/// - [`BodyqError::Refused`]: an origin or direction with a coordinate that is not finite
///   ([`NotFinite`](BodyqRefusal::NotFinite)); a direction of no length
///   ([`NoDirection`](BodyqRefusal::NoDirection)); an aperture that is not finite or is
///   negative ([`Tolerance`](BodyqRefusal::Tolerance)); `want` a region or shell
///   ([`NotPickable`](BodyqRefusal::NotPickable)).
/// - [`BodyqError::Unsupported`]: [`RayUndecided`](BodyqUnsupported::RayUndecided), naming
///   the face or edge, where the certified search against a NURBS or procedural face or a
///   NURBS edge within the ray's reach could not prove a box, or where it is not known which
///   place of an edge is the first of its nearest; [`Nurbs`](BodyqUnsupported::Nurbs)
///   for a procedural face with no net within the zone that the ray comes within reach of.
/// - [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`]; neither leaves anything behind.
/// - [`BodyqError::Defect`] on a body whose faces the method should take and cannot.
pub fn pick(
    body: &Brep,
    origin: Point3,
    direction: Vec3,
    want: EntityKind,
    aperture: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RayPicked>, BodyqError> {
    if !matches!(
        want,
        EntityKind::Face | EntityKind::Edge | EntityKind::Vertex
    ) {
        return Err(BodyqError::Refused(BodyqRefusal::NotPickable {
            kind: want,
        }));
    }
    let Some(cast) = Cast::new(body, origin, direction, aperture)? else {
        return Ok(Vec::new());
    };
    let (ray, aperture) = (cast.ray, cast.aperture);
    let mut hits: Vec<RayPicked> = Vec::new();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for (face, _) in cast.faces(body) {
        stop.check()?;
        if want == EntityKind::Face {
            face_hits(body, face, &ray, aperture, &mut hits, budget, stop)?;
        } else {
            edges.extend(face.uses().map(|u| u.edge().id()));
        }
    }
    if want != EntityKind::Face {
        let (wires, mut vertices) = faceless(body, want);
        edges.extend(wires);
        for id in edges {
            let Some(edge) = body.edge(id) else { continue };
            if !cast.comes_near(edge.bounding_box()) {
                continue;
            }
            stop.check()?;
            if want == EntityKind::Vertex {
                vertices.extend(edge.ends());
                continue;
            }
            for (place, _) in edge_approaches(body, edge, &ray, aperture, budget, stop)? {
                let Place {
                    depth,
                    distance,
                    at,
                } = place;
                hits.push(RayPicked {
                    entity: Entity::Edge(id),
                    depth,
                    distance,
                    at,
                });
            }
        }
        for id in vertices {
            let Some(v) = body.vertex(id) else { continue };
            let (distance, depth) = ray.near(v.point());
            if distance <= aperture + coincidence(body, recorded(v.accuracy())) {
                hits.push(RayPicked {
                    entity: Entity::Vertex(id),
                    depth,
                    distance,
                    at: v.point(),
                });
            }
        }
    }
    hits.sort_by(RayPicked::along);
    Ok(hits)
}

/// The first face of `body` along the ray from `origin` along `direction`, within `aperture` of
/// it: the hit [`pick`] of faces puts first, the same to the bit and the same face where several
/// tie, or `None` where it finds none.
///
/// Faces are searched in the order the ray enters their boxes, until a hit found lies before the
/// ray enters any box left. A face entered at or before that hit is always searched, so a tie or
/// a touch at a shared edge is not missed.
///
/// **What differs from [`pick`].** A face that cannot be decided refuses the ray only where the
/// ray enters its box at or before the first hit; `pick` refuses wherever along the ray it lies.
/// One wholly past the first hit cannot change the answer and is not searched.
///
/// Work is charged to `budget` and `stop` is checked before each face searched; the same body
/// and ray charge the same work every time.
///
/// # Errors
///
/// As [`pick`] of faces, but for the difference above.
pub fn pick_first(
    body: &Brep,
    origin: Point3,
    direction: Vec3,
    aperture: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RayPicked>, BodyqError> {
    let Some(cast) = Cast::new(body, origin, direction, aperture)? else {
        return Ok(None);
    };
    let mut faces: Vec<_> = cast
        .faces(body)
        .map(|(f, bx)| (cast.entry(f, bx), f))
        .collect();
    faces.sort_by(|(a, f), (b, g)| a.total_cmp(b).then(f.id().cmp(&g.id())));
    let mut first: Option<RayPicked> = None;
    let mut hits: Vec<RayPicked> = Vec::new();
    for (entry, face) in faces {
        if first.is_some_and(|h| h.depth < entry) {
            break;
        }
        stop.check()?;
        face_hits(
            body,
            face,
            &cast.ray,
            cast.aperture,
            &mut hits,
            budget,
            stop,
        )?;
        first = first
            .into_iter()
            .chain(hits.drain(..))
            .min_by(RayPicked::along);
    }
    Ok(first)
}

/// The hits of one face: each crossing, else the nearest approach.
fn face_hits(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    aperture: f64,
    out: &mut Vec<RayPicked>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    let entity = Entity::Face(face.id());
    let reach = aperture + coincidence(body, face.accuracy());
    let found = ray_meets(body, face, ray, budget, stop)?;
    let crossed = found.iter().any(|h| matches!(h, TurnedHit::Point { .. }));
    let before = out.len();
    let mut runs: Vec<Extent1d> = Vec::new();
    for h in found {
        match h {
            TurnedHit::Point { t, uv, point, .. } => {
                if on_region(face.id(), face.contains_uv(uv))? {
                    out.push(RayPicked {
                        entity,
                        depth: t,
                        distance: 0.0,
                        at: point,
                    });
                }
            }
            TurnedHit::Overlap { t } => runs.push(t),
        }
    }
    if !runs.is_empty() {
        // The ray lies along the face: no hit along the stretch, its ends included, but where
        // it goes into or out of the face inside it (a curved face grazed), or passes onto a
        // face it lies along too (the pin's `query::brep::face_hits`).
        let edge_room = coincidence(body, None);
        for t in runs {
            for end in [t.min(), t.max()] {
                if end <= edge_room || end >= ray.len - edge_room {
                    continue;
                }
                let foot = face_foot(face, ray.at(end), budget, stop)?;
                if foot.distance <= reach && stretch_ends_inside(face.id(), foot.side)? {
                    out.push(RayPicked {
                        entity,
                        depth: end,
                        distance: foot.distance,
                        at: foot.point,
                    });
                }
            }
        }
        return rim_grazed(body, face, ray, aperture, out, budget, stop);
    }
    if out.len() > before {
        return Ok(());
    }
    // No crossing inside the face: the ray's dips toward the surface itself, else its nearest
    // approach to the boundary. A line meets a sphere or a cylinder at most twice and lies
    // inside it between, so a ray that crosses it comes nearest the surface only at those
    // crossings, which lie outside the face, or at its own ends. Outside the crossings' trim the
    // face is nearest at its boundary or at one of the ray's ends, whichever is nearer, the
    // first along the ray where they are as near.
    // perf: the dip search is skipped for these kinds; a cone or torus face keeps it.
    let convex = matches!(face.surface(), Surface::Sphere(_) | Surface::Cylinder(_));
    let zone = body.resolution().zone().mm();
    let dips = if convex && crossed {
        Some(Vec::new())
    } else {
        dip_toward_surface(body, face, ray, (reach, false), budget, stop)?
    };
    let unmet = dips.is_none();
    if let Some(dips) = dips.filter(|d| !d.is_empty()) {
        out.extend(dips.into_iter().map(|(depth, distance, at)| RayPicked {
            entity,
            depth,
            distance,
            at,
        }));
        return Ok(());
    }
    let mut near = ends_by_face(body, face, ray, reach, budget, stop)?;
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for u in face.uses() {
        let edge = u.edge();
        if !seen.insert(edge.id()) {
            continue;
        }
        stop.check()?;
        let known = recorded(edge.accuracy());
        for (place, within) in edge_approaches(body, edge, ray, aperture, budget, stop)? {
            near.push(Approach::new(
                place,
                within,
                known,
                Some(UvSide::Near),
                zone,
            ));
        }
    }
    // The ray may have come within the reach of the surface off the face, or have started there,
    // and dip toward it over the face: then its start or an edge is within the reach too. Where
    // the surface has no offset, nothing has told yet whether the ray dips toward it.
    let least = near.iter().map(|a| a.place.distance).min_by(f64::total_cmp);
    let least = least.or_else(|| unmet.then_some(f64::INFINITY));
    if let Some(least) = least.filter(|_| !(convex && crossed)) {
        let dips = dip_toward_surface(body, face, ray, (reach, true), budget, stop)?;
        let dips = dips.unwrap_or_default();
        let nearer = dips.into_iter().filter(|d| d.1 < least - zone);
        if let Some((depth, distance, at)) = nearer.min_by(|a, b| a.1.total_cmp(&b.1)) {
            out.push(RayPicked {
                entity,
                depth,
                distance,
                at,
            });
            return Ok(());
        }
    }
    if let Some(p) = Approach::nearest(face.id(), &near)? {
        out.push(RayPicked {
            entity,
            depth: p.depth,
            distance: p.distance,
            at: p.at,
        });
    }
    Ok(())
}

/// Where a place of `face`'s surface lies against its loops;
/// [`RayUndecided`](BodyqUnsupported::RayUndecided) where they could not place it.
fn decided(face: FaceId, side: Option<UvSide>) -> Result<UvSide, BodyqError> {
    side.ok_or(BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
        at: Entity::Face(face),
    }))
}

/// Whether a place of `face`'s surface whose uv lies on `side` of its loops is on the face.
fn on_region(face: FaceId, side: Option<UvSide>) -> Result<bool, BodyqError> {
    Ok(decided(face, side)? != UvSide::Outside)
}

/// Whether a stretch of the ray along `face` that ends on `side` of its loops ends inside it,
/// which is a hit: an end on the boundary is none.
fn stretch_ends_inside(face: FaceId, side: Option<UvSide>) -> Result<bool, BodyqError> {
    Ok(decided(face, side)? == UvSide::Inside)
}

/// A place where a ray comes near a curve or a face.
#[derive(Debug, Clone, Copy)]
struct Place {
    depth: f64,
    distance: f64,
    /// The curve's or the surface's point.
    at: Point3,
}

impl Place {
    /// The order of places as near as each other: the first along the ray, then the lesser
    /// distance, then the point.
    fn along(&self, o: &Self) -> Ordering {
        let key = |p: &Self| [p.depth, p.distance, p.at.x, p.at.y, p.at.z];
        key(self)
            .iter()
            .zip(key(o))
            .map(|(x, y)| x.total_cmp(&y))
            .find(|o| o.is_ne())
            .unwrap_or(Ordering::Equal)
    }
}

/// One of the places a face's one hit is chosen from.
#[derive(Debug, Clone, Copy)]
struct Approach {
    place: Place,
    /// Where the true distance lies.
    within: Ivl,
    /// Whether the distance from the recorded curve or surface is known to the zone.
    known: bool,
    /// Where the place lies against the face's loops.
    side: Option<UvSide>,
}

impl Approach {
    /// A place whose distance from the recorded curve or surface lies in `gap`, that curve or
    /// surface itself known to its recorded `accuracy`.
    fn new(
        place: Place,
        gap: Ivl,
        accuracy: Option<Accuracy>,
        side: Option<UvSide>,
        zone: f64,
    ) -> Self {
        let off = accuracy.map_or(0.0, |a| a.length().mm());
        Self {
            place,
            within: Ivl::new(gap.lo - off, gap.hi + off),
            known: gap.hi - gap.lo <= zone,
            side,
        }
    }

    /// The nearest of `all` to `face`: the one of least distance, and among those whose distance
    /// is not known to be more than another's the first ([`Place::along`]), whatever order they
    /// come in. [`RayUndecided`](BodyqUnsupported::RayUndecided) where the loops could not place
    /// it, or where two may be the nearest and the distance of one of them is not known to the
    /// zone.
    fn nearest(face: FaceId, all: &[Self]) -> Result<Option<Place>, BodyqError> {
        let least = all
            .iter()
            .map(|a| a.within.hi)
            .fold(f64::INFINITY, f64::min);
        let may_be: Vec<&Self> = all.iter().filter(|a| a.within.lo <= least).collect();
        let resolved = may_be.len() < 2 || may_be.iter().all(|a| a.known);
        let Some(first) = may_be.iter().min_by(|a, b| a.place.along(&b.place)) else {
            return Ok(None);
        };
        let side = first.side.filter(|_| resolved);
        Ok(on_region(face, side)?.then_some(first.place))
    }
}

/// What the ray meets for `face` over its box `se`: a procedural face's net and its proved gap
/// ([`read_as`]: a pick is told no mode and is certified, so an estimate is proved first), any
/// other surface as it is.
fn through_net<'a>(
    body: &Brep,
    face: Face<'a>,
    se: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Cow<'a, Surface>, f64), BodyqError> {
    let zone = body.resolution().zone().mm();
    read_as(face.surface(), se, zone, Proofs::Prove, budget, stop).map_err(|e| face_error(e, face))
}

/// Where the ray meets `face`'s surface over the face's uv box: crossings and stretches along
/// it. A procedural face is read through its net (`BO32f`), as the ray cast reads it: a
/// crossing is the net's, within its bound of the definition.
fn ray_meets(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<TurnedHit>, BodyqError> {
    let ray_err = BodyqError::Defect(BodyqDefect::Ray);
    let curve = Curve::Line(Line::new(ray.p, ray.d).map_err(|_| ray_err)?);
    let ce = Extent1d::new(0.0, ray.len).ok_or(ray_err)?;
    let se = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    let turns = Turns::of(face.surface(), &se).map_err(|e| face_error(e, face))?;
    let se = turns.window();
    let (target, _gap) = through_net(body, face, se, budget, stop)?;
    intersect_curve(&curve, &ce, &target, se, body.resolution(), budget, stop)
        .and_then(|found| turns.hits(found, body.resolution(), |uv| uv_rank(face, uv)))
        .map_err(|e| face_error(e, face))
}

/// The hits on its boundary of a face the ray lies along (the pin's `query::brep::face_hits`):
/// none (a ray down a wall from the top's rim meets the top face there, not the wall), except
/// where the ray passes over one of the face's edges onto another face it lies along too (a
/// rim grazed, two coplanar faces): a hit of this face there. An edge running along the ray
/// is no such place (its end is a vertex, which the pin passes over too).
fn rim_grazed(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    aperture: f64,
    out: &mut Vec<RayPicked>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    for u in face.uses() {
        let edge = u.edge();
        if !seen.insert(edge.id()) {
            continue;
        }
        stop.check()?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let reach = aperture + coincidence(body, recorded(edge.accuracy()));
        let runs_along = [interval.min(), interval.max()]
            .into_iter()
            .all(|s| ray.near(curve.point(s)).0 <= reach);
        if runs_along {
            continue;
        }
        let mut others: BTreeSet<_> = edge.fins().map(|f| f.face).collect();
        others.remove(&face.id());
        let mut onto = false;
        for id in others {
            let Some(other) = body.face(id) else { continue };
            if ray_meets(body, other, ray, budget, stop)?
                .iter()
                .any(|h| matches!(h, TurnedHit::Overlap { .. }))
            {
                onto = true;
                break;
            }
        }
        if !onto {
            continue;
        }
        for (place, _) in edge_approaches(body, edge, ray, aperture, budget, stop)? {
            out.push(RayPicked {
                entity: Entity::Face(face.id()),
                depth: place.depth,
                distance: place.distance,
                at: place.at,
            });
        }
    }
    Ok(())
}

/// Whether the ray stays farther than `reach` from every Bezier hull of a procedural
/// `surface` (false where it has none). A hull is cleared by a direction square to the ray
/// along which its range lies farther than `reach` from the ray's constant value there:
/// any direction proves, so sixteen about the ray are tried. The hulls hold the definition
/// (the net's bound added).
fn misses_hulls(surface: &Surface, ray: &Ray, reach: f64) -> bool {
    let Some(hulls) = surface.hulls() else {
        return false;
    };
    let dirs = square_to(ray.d);
    (0..).map_while(|k| hulls.get(k)).all(|h| {
        dirs.iter().any(|&n| {
            let at = n.dot(ray.p - Point3::ORIGIN);
            let r = h.range_along(n);
            // The rounding of the dot and of the direction being square to the ray is far below the slack.
            let slack = reach + 1e-9 * (1.0 + at.abs() + r.lo.abs().max(r.hi.abs()));
            r.lo > at + slack || r.hi < at - slack
        })
    })
}

/// Sixteen unit directions square to the unit `d`.
fn square_to(d: Vec3) -> Vec<Vec3> {
    let hint = if d.x.abs() <= d.y.abs() && d.x.abs() <= d.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if d.y.abs() <= d.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let e = d.cross(hint);
    let e = e * (1.0 / e.dot(e).sqrt());
    let f = d.cross(e);
    (0..16)
        .map(|k| {
            let a = core::f64::consts::TAU * f64::from(k) / 16.0;
            e * scx_num::fmath::cos(a) + f * scx_num::fmath::sin(a)
        })
        .collect()
}

/// The distance from the ray's point at depth `t` to `surface`, enclosed: a closed form of the
/// point's displacement from the frame's origin, so no search and no far coordinate enters.
/// `None` for a surface with none.
fn gap_at(surface: &Surface, ray: &Ray, t: f64) -> Option<Ivl> {
    let frame = match surface {
        Surface::Plane(s) => s.frame(),
        Surface::Sphere(s) => s.frame(),
        Surface::Cylinder(s) => s.frame(),
        Surface::Cone(s) => s.frame(),
        Surface::Torus(s) => s.frame(),
        _ => return None,
    };
    let start = ray.p.map(Ivl::from) - frame.origin().map(Ivl::from);
    let q = start + ray.enclosed_direction() * Ivl::from(t);
    let along = |v: Vec3| q.dot(v.map(enclosed_unit));
    let norm = |x, y| Vec3::new(x, y, Ivl::from(0.0)).norm();
    let height = || along(frame.z().as_vec());
    let from_axis = || norm(along(frame.x().as_vec()), along(frame.y().as_vec()));
    let off = match surface {
        Surface::Sphere(s) => q.norm() - Ivl::from(s.radius().mm()),
        Surface::Cylinder(s) => from_axis() - Ivl::from(s.radius().mm()),
        Surface::Cone(s) => {
            let (sin, cos) = scx_num::fmath::sin_cos(s.half_angle());
            let (sin, cos) = (enclosed_unit(sin), enclosed_unit(cos));
            // The cone's own axis is its frame's z in its sense: a mirrored cone's runs down it.
            let z = height() * Ivl::from(s.sense().sign());
            let (radius, rho) = (Ivl::from(s.radius().mm()), from_axis());
            let side = (rho - radius) * cos - z * sin;
            // The axis radius of the foot on the side: past the tip the tip is the foot.
            let foot = ((rho - radius) * sin + z * cos) * sin + radius;
            if foot.lo >= 0.0 {
                side
            } else {
                let tip = norm(rho, z + radius * cos / sin);
                if foot.hi < 0.0 { tip } else { side.hull(tip) }
            }
        }
        Surface::Torus(s) => {
            norm(from_axis() - Ivl::from(s.major().mm()), height()) - Ivl::from(s.minor().mm())
        }
        _ => height(),
    };
    Some(Ivl::new(off.mig(), off.mag()))
}

/// The ray's ends within `reach` of `face`, their feet not off its region: a ray that starts
/// beside the face and leaves it comes nearest there. A NURBS or procedural face's certified
/// search ([`free_form_dips`]) reports turning points of the distance, and an end is none.
fn ends_by_face(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Approach>, BodyqError> {
    let zone = body.resolution().zone().mm();
    let mut out = Vec::new();
    // perf: most rays start clear of the face, which its box tells without a foot.
    let bx = face.bounding_box();
    let clear = |p: Point3| bx.is_some_and(|b| b.min_distance_to_point(p) > reach);
    for t in [0.0, ray.len] {
        let gap = gap_at(face.surface(), ray, t);
        if gap.is_some_and(|g| g.lo > reach) || clear(ray.at(t)) {
            continue;
        }
        let (foot, gap) = match gap {
            Some(gap) => (face_foot(face, ray.at(t), budget, stop)?, gap),
            None => free_form_foot(body, face, ray.at(t), budget, stop)?,
        };
        if foot.side != Some(UvSide::Outside) && foot.distance <= reach {
            let place = Place {
                depth: t,
                distance: foot.distance,
                at: foot.point,
            };
            out.push(Approach::new(place, gap, face.accuracy(), foot.side, zone));
        }
    }
    Ok(out)
}

/// The foot of `p` on a NURBS or procedural face, and where the distance to its surface lies: the
/// foot's on the net the ray is met with ([`through_net`]), less what the net's certified search
/// leaves open, and the net's own bound either way.
fn free_form_foot(
    body: &Brep,
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceFoot, Ivl), BodyqError> {
    let se = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    let (target, bound) = through_net(body, face, &se, budget, stop)?;
    let (foot, open) = target
        .invert_gapped(p, None, Some(&se), budget, stop)
        .map_err(|e| face_error(e, face))?
        .ok_or_else(|| {
            BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Face(face.id()),
            })
        })?;
    let foot = foot.into_foot();
    let within = Ivl::new(
        (foot.distance - open - bound).max(0.0),
        foot.distance + bound,
    );
    let foot = FaceFoot {
        uv: foot.at,
        point: foot.point,
        distance: foot.distance,
        side: face.contains_uv(foot.at),
    };
    Ok((foot, within))
}

/// A dip of a face's distance along the ray: the depth, the distance and the face's point.
type Dip = (f64, f64, Point3);

/// The ray's nearest approaches to a sphere, cylinder, cone or torus face's own surface, where
/// the ray does not cross it, inside the face: each dip of the foot's distance where the ray
/// meets the surface offset by `reach`. None for a plane (a ray not crossing a trimmed plane
/// comes nearest on its boundary) or where a dip's foot is outside the face. A NURBS or
/// procedural face is [`free_form_dips`]'. With `anywhere` a ray that does not meet the offset
/// surface over the face is searched whole. `None`, without `anywhere`, where the offset is no
/// surface (a torus whose tube grows past its ring): it tells nothing of the ray, whose one search
/// then has to be compared with the edges.
fn dip_toward_surface(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    (reach, anywhere): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Dip>>, BodyqError> {
    let offset = match face.surface() {
        Surface::Sphere(s) => Sphere::new(
            *s.frame(),
            Length::from_mm(s.radius().mm() + reach),
            s.sense(),
        )
        .map(Surface::Sphere),
        Surface::Cylinder(s) => Cylinder::new(
            *s.frame(),
            Length::from_mm(s.radius().mm() + reach),
            s.sense(),
        )
        .map(Surface::Cylinder),
        Surface::Cone(s) => Cone::new(
            *s.frame(),
            Length::from_mm(s.radius().mm() + reach / scx_num::fmath::cos(s.half_angle())),
            s.half_angle(),
            s.sense(),
        )
        .map(Surface::Cone),
        Surface::Torus(s) => Torus::new(
            *s.frame(),
            s.major(),
            Length::from_mm(s.minor().mm() + reach),
            s.sense(),
        )
        .map(Surface::Torus),
        Surface::Plane(_) => return Ok(Some(Vec::new())),
        // A NURBS or procedural face has no offset surface of its kind to meet: its dips are
        // found by the certified search at the reach (PT400).
        Surface::Nurbs(_) | Surface::Procedural(_) if anywhere => {
            return Ok(Some(Vec::new()));
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => {
            return free_form_dips(body, face, ray, reach, budget, stop).map(Some);
        }
        _ => {
            return Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Face(face.id()),
            }));
        }
    };
    let mut ts: Vec<f64> = match offset {
        Ok(offset) => meets_offset(body, face, ray, &offset, budget, stop)?,
        Err(_) if !anywhere => return Ok(None),
        Err(_) => Vec::new(),
    };
    if ts.is_empty() && anywhere {
        ts.push(0.0);
    }
    let mut out: Vec<Dip> = Vec::new();
    for (a, b, inner) in brackets(&ts, 0.0, ray.len) {
        let (t, _) = minimize(
            a,
            b,
            |t| Ok(face_foot(face, ray.at(t), budget, stop)?.distance),
            inner,
        )?;
        let Some(t) = t else { continue };
        let foot = face_foot(face, ray.at(t), budget, stop)?;
        if foot.distance <= reach && on_region(face.id(), foot.side)? {
            out.push((t, foot.distance, foot.point));
        }
    }
    merge_equal(&mut out, |h| h.2);
    one_per_dip(body, face, ray, &mut out, budget, stop)?;
    Ok(Some(out))
}

/// Where the ray meets `offset`, `face`'s surface moved out, over the face's box, in the order
/// along the ray.
fn meets_offset(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    offset: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BodyqError> {
    let ray_err = BodyqError::Defect(BodyqDefect::Ray);
    let curve = Curve::Line(Line::new(ray.p, ray.d).map_err(|_| ray_err)?);
    let ce = Extent1d::new(0.0, ray.len).ok_or(ray_err)?;
    let mut se = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    if let (Surface::Cylinder(own), Surface::Cylinder(out)) = (face.surface(), offset) {
        // A cylinder's u is its arc length, which grows with the radius.
        let by = out.radius().mm() / own.radius().mm();
        se = Extent2d::from_bounds(se.x_min() * by, se.y_min(), se.x_max() * by, se.y_max())
            .ok_or(ray_err)?;
    }
    let found = intersect_curve(&curve, &ce, offset, &se, body.resolution(), budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face.id()))?;
    let mut ts: Vec<f64> = found
        .iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Point { t, .. } => Some(*t),
            CurveSurfaceHit::Overlap { .. } => None,
        })
        .collect();
    ts.sort_by(f64::total_cmp);
    Ok(ts)
}

/// An intersection's error at `face`: a search that could not prove a box near the face is
/// [`RayUndecided`](BodyqUnsupported::RayUndecided), never an empty answer.
fn face_error(e: SurfaceError, face: Face<'_>) -> BodyqError {
    match e {
        SurfaceError::Undecided { .. } => BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
            at: Entity::Face(face.id()),
        }),
        e => BodyqError::of_surface(e, face.id()),
    }
}

/// The ray's nearest approaches to a NURBS or procedural face's own surface, where the ray
/// does not cross it, inside the face (PT400): the analytic kinds' method with the band
/// found by search instead of an offset surface.
///
/// **Complete.** A procedural face is read through its net within the zone (`BO32f`,
/// `read_as`), `gap` the net's bound; a NURBS face is its own net with `gap` 0. Every place
/// where the ray comes within `reach` of the definition comes within `reach + gap` of the
/// net. A ray that stays farther than that from every certified Bezier hull of the net has
/// no dip here. Otherwise the certified curve-surface search at the tolerance `reach + gap`,
/// its boxes cut to the body's zone (`scx_surface::curve_within_nurbs`, the search of
/// research 77 §6.3) reports every run of the ray within
/// that tolerance of the net: a crossing, a turning point (`Contact::Tangent`, at the run's
/// least distance) or an overlap's two ends. A box it cannot prove is
/// [`RayUndecided`](BodyqUnsupported::RayUndecided): the face is refused, never sampled.
///
/// **Placed.** Each reported place starts a bracket between the middles to its neighbours
/// (as the offset crossings do for the analytic kinds), clipped to the ray's stretch through
/// the face's box grown by `reach`, and the least of the face's foot distance there is found
/// by golden section ([`minimize`]). The reported place's own foot is kept where it is
/// nearer, so a dip the search proved within `reach` is never lost to the section's
/// search. A dip is a hit where its foot is not outside the face and is within `reach`
/// (`face_foot`, a certified inversion).
///
/// A procedural face whose net is not within the zone, and whose hulls the ray comes within
/// `reach` of, is [`Nurbs`](BodyqUnsupported::Nurbs): no net bounds its definition.
fn free_form_dips(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Dip>, BodyqError> {
    let se = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    let (target, gap) = through_net(body, face, &se, budget, stop)?;
    let band = reach + gap;
    if misses_hulls(&target, ray, band) {
        return Ok(Vec::new());
    }
    if !matches!(&*target, Surface::Nurbs(_)) {
        return Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs {
            at: Entity::Face(face.id()),
        }));
    }
    let ray_err = BodyqError::Defect(BodyqDefect::Ray);
    let curve = Curve::Line(Line::new(ray.p, ray.d).map_err(|_| ray_err)?);
    let ce = Extent1d::new(0.0, ray.len).ok_or(ray_err)?;
    let found = curve_within_nurbs(
        &curve,
        &ce,
        &target,
        &se,
        Length::from_mm(band),
        body.resolution(),
        budget,
        stop,
    )
    .map_err(|e| face_error(e, face))?;
    let mut ts: Vec<f64> = Vec::new();
    for h in found {
        match h {
            CurveSurfaceHit::Point { t, .. } => ts.push(t),
            CurveSurfaceHit::Overlap { t } => {
                ts.push(t.min());
                ts.push(t.max());
            }
        }
    }
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    let (lo, hi) = face
        .bounding_box()
        .and_then(|b| b.expanded(reach))
        .and_then(|b| slab(&b, ray.p, ray.d, ray.len))
        .unwrap_or((0.0, ray.len));
    let mut out: Vec<Dip> = Vec::new();
    for (&t0, (a, b, inner)) in ts.iter().zip(brackets(&ts, lo, hi)) {
        stop.check()?;
        let t0 = t0.clamp(lo, hi);
        let (a, b) = (a.clamp(lo, t0), b.clamp(t0, hi));
        let at_t0 = face_foot(face, ray.at(t0), budget, stop)?.distance;
        let (t, d) = minimize(
            a,
            b,
            |t| Ok(face_foot(face, ray.at(t), budget, stop)?.distance),
            inner,
        )?;
        let t = match t {
            Some(t) if d < at_t0 => t,
            _ => t0,
        };
        let foot = face_foot(face, ray.at(t), budget, stop)?;
        if foot.distance <= reach && on_region(face.id(), foot.side)? {
            out.push((t, foot.distance, foot.point));
        }
    }
    merge_equal(&mut out, |h| h.2);
    one_per_dip(body, face, ray, &mut out, budget, stop)?;
    Ok(out)
}

/// Each stretch of `edge` within `aperture` (plus its coincidence) of the ray: its nearest
/// approach, and where the least distance there lies. A collapsed edge has none (its vertex
/// does). [`RayUndecided`](BodyqUnsupported::RayUndecided) where the nearest approach could not be
/// bounded to the zone.
fn edge_approaches(
    body: &Brep,
    edge: Edge<'_>,
    ray: &Ray,
    aperture: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Place, Ivl)>, BodyqError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Vec::new());
    };
    let reach = aperture + coincidence(body, recorded(edge.accuracy()));
    let zone = body.resolution().zone().mm();
    let at = Entity::Edge(edge.id());
    let undecided = BodyqError::Unsupported(BodyqUnsupported::RayUndecided { at });
    let meets = |(target, se): (Surface, Extent2d), budget: &mut Budget| {
        let found = intersect_curve(
            curve,
            interval,
            &target,
            &se,
            body.resolution(),
            budget,
            stop,
        );
        found.map_err(|e| match e {
            SurfaceError::Exhausted(x) => BodyqError::of_budget(x),
            SurfaceError::Stopped => BodyqError::Cancelled,
            SurfaceError::Undecided { .. } => undecided,
            SurfaceError::NurbsIntersection => {
                BodyqError::Unsupported(BodyqUnsupported::Nurbs { at })
            }
            _ => BodyqError::Defect(BodyqDefect::Ray),
        })
    };
    let place = |s: f64| ray.displacement(curve, s);
    // Behind the start the reach ends at the ball about it, not at the tube. The reach is the whole
    // of it: with no aperture an edge's own record may still be far wider than the resolution.
    let behind = edge.bounding_box().is_none_or(|b| {
        b.min_distance_to_point(ray.p) <= reach && b.span_along(ray.p, ray.d)[0] < 0.0
    });
    let mut met: Vec<[f64; 2]> = Vec::new();
    let tube = meets(ray.tube(reach)?, budget)?;
    let of_tube = |s| !behind || ray.away(place(s)) <= reach + zone;
    take_met(tube, of_tube, &mut met, budget, stop)?;
    if behind {
        let ball = meets(ray.ball(reach)?, budget)?;
        let of_ball = |s| place(s).dot(ray.d) <= zone;
        take_met(ball, of_ball, &mut met, budget, stop)?;
    }
    // An end within the reach has no entry or exit there.
    let ends = [interval.min(), interval.max()].into_iter();
    met.extend(
        ends.filter(|&s| ray.away(place(s)) <= reach)
            .map(|s| [s, s]),
    );
    met.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let runs = stretches(ray, curve, &met, reach, budget, stop)?;
    let near = stretch_approaches(ray, curve, interval, &runs, zone, budget, stop)?;
    let mut near = near.ok_or(undecided)?;
    // A place the solver met may lie outside by its tolerance, and nothing near it within.
    near.retain(|(place, _)| place.distance <= reach);
    Ok(near)
}

/// Adds to `met` the places `found`, an overlap by its two ends, a place alone only where `keep` says
/// so. Each is paid for before it is looked at, whether it is kept or not.
fn take_met(
    found: Vec<CurveSurfaceHit>,
    mut keep: impl FnMut(f64) -> bool,
    met: &mut Vec<[f64; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    for h in found {
        stop.check()?;
        budget.charge(1)?;
        match h {
            CurveSurfaceHit::Overlap { t } => met.push([t.min(), t.max()]),
            CurveSurfaceHit::Point { t, .. } if keep(t) => met.push([t, t]),
            CurveSurfaceHit::Point { .. } => {}
        }
    }
    Ok(())
}

/// The connected stretches of `curve` within `reach` of the ray, in order, from the places `met`
/// in order where it goes in or out and its ends that are within: between two of them it is
/// all within or all outside, as its middle there is. A stretch the curve runs along the bound of
/// is one of `met` itself. The solver gives an entry and an exit nearer each other than its
/// tolerance as one place: that is a stretch of its own.
fn stretches(
    ray: &Ray,
    curve: &Curve,
    met: &[[f64; 2]],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, BodyqError> {
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for &[a, b] in met {
        budget.charge(1)?;
        stop.check()?;
        let within = |s: f64| ray.away(ray.displacement(curve, s)) <= reach;
        match runs.last_mut() {
            Some(last) if a <= last[1] || within(0.5 * (last[1] + a)) => last[1] = b.max(last[1]),
            _ => runs.push([a, b]),
        }
    }
    Ok(runs)
}

/// The nearest approach of `curve` over `interval` in each of the connected stretches `runs`, each
/// searched as far as the middle to its neighbours: what lies between is farther. The first and the
/// last of a closed curve are one where they meet at its ends. `None` where one could not be bounded
/// to `zone`.
fn stretch_approaches(
    ray: &Ray,
    curve: &Curve,
    interval: &Extent1d,
    runs: &[[f64; 2]],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(Place, Ivl)>>, BodyqError> {
    let (lo, hi) = (interval.min(), interval.max());
    let mut found: Vec<(Place, Ivl)> = Vec::with_capacity(runs.len());
    for (i, &[from, to]) in runs.iter().enumerate() {
        let before = i.checked_sub(1).and_then(|j| runs.get(j));
        let after = runs.get(i + 1);
        let a = before.map_or(lo, |r| 0.5 * (r[1] + from));
        let b = after.map_or(hi, |r| 0.5 * (to + r[0]));
        budget.charge(1)?;
        let Some(l) = least::least(ray, curve, [a, b], zone, budget, stop)? else {
            return Ok(None);
        };
        found.push((l.place, l.within));
    }
    let round = matches!(runs, [first, .., last] if first[0] <= lo && last[1] >= hi)
        && curve.point(lo).distance(curve.point(hi)) <= MERGE;
    // Two runs at the least, so taking the last leaves the first.
    if round
        && let Some(last) = found.pop()
        && let Some(first) = found.first_mut()
    {
        let Some(one) = nearer_of(*first, last, zone) else {
            return Ok(None);
        };
        *first = one;
    }
    Ok(Some(found))
}

/// The nearest place of two pieces of one stretch, from each piece's own and where its distance and
/// the least of its piece lie: the first along the ray where it is not known which is nearer, as
/// [`least::least`] has it. What is given holds the place's own distance and the least of both.
/// `None` where that is wider than the zone and the two are apart along the ray; where they are
/// not, the one of the lesser upper bound serves.
fn nearer_of(a: (Place, Ivl), b: (Place, Ivl), zone: f64) -> Option<(Place, Ivl)> {
    if a.1.hi < b.1.lo {
        return Some(a);
    }
    if b.1.hi < a.1.lo {
        return Some(b);
    }
    let low = a.1.lo.min(b.1.lo);
    let first = if b.0.along(&a.0).is_lt() { b } else { a };
    let within = Ivl::new(low, first.1.hi);
    if within.hi - within.lo <= zone {
        return Some((first.0, within));
    }
    if (a.0.depth - b.0.depth).abs() > zone {
        return None;
    }
    let tight = if b.1.hi < a.1.hi { b } else { a };
    Some((tight.0, Ivl::new(low, tight.1.hi)))
}

/// Where a dip of a distance may lie, for each of the places `ts` where it met a thin tube:
/// the bracket from the middle before it to the middle after (the ends `lo` and `hi` outside
/// the first and last), and the two flags that say whether each end is such a middle. The
/// solver gives an entry and an exit as two places or, where the tube is thinner than its
/// tolerance, as one, so no pairing is assumed: a dip lies in exactly one bracket, and a
/// bracket whose least is at a middle holds no dip (its neighbour's has it).
fn brackets(ts: &[f64], lo: f64, hi: f64) -> Vec<(f64, f64, [bool; 2])> {
    ts.iter()
        .enumerate()
        .map(|(i, &t)| {
            let before = i.checked_sub(1).and_then(|j| ts.get(j));
            let after = ts.get(i + 1);
            let a = before.map_or(lo, |b| 0.5 * (b + t));
            let b = after.map_or(hi, |n| 0.5 * (n + t));
            (a, b, [before.is_some(), after.is_some()])
        })
        .collect()
}

/// The steps of [`minimize`], and what each leaves of its bracket.
const STEPS: i32 = 60;
const INV_PHI: f64 = 0.618_033_988_749_894_9;

/// The least of `f` over `[a, b]`: its place and value, golden-section search for a fixed
/// number of steps (so the work is the same every time), the ends tried too. The place is
/// `None` when the least is at an end that `inner` says is shared with a neighbouring
/// bracket and is not a dip there. A dip exactly on the shared end is found by both brackets,
/// so the caller merges equal places.
fn minimize<F>(a: f64, b: f64, mut f: F, inner: [bool; 2]) -> Result<(Option<f64>, f64), BodyqError>
where
    F: FnMut(f64) -> Result<f64, BodyqError>,
{
    let (mut lo, mut hi) = (a, b);
    let mut c = hi - INV_PHI * (hi - lo);
    let mut d = lo + INV_PHI * (hi - lo);
    let (mut fc, mut fd) = (f(c)?, f(d)?);
    for _ in 0..STEPS {
        if fc <= fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - INV_PHI * (hi - lo);
            fc = f(c)?;
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + INV_PHI * (hi - lo);
            fd = f(d)?;
        }
    }
    let mut best = if fc <= fd { (c, fc) } else { (d, fd) };
    for s in [a, b] {
        let v = f(s)?;
        if v < best.1 {
            best = (s, v);
        }
    }
    // At an end shared with a neighbour the least may be that neighbour's dip seen from the
    // side: it is a dip of this bracket only if the distance rises on both sides of it.
    let slack = 1e-6 * (b - a);
    let step = 1e-4 * (b - a);
    let mut at_shared = false;
    for (shared, end) in [(inner[0], a), (inner[1], b)] {
        if shared && (best.0 - end).abs() <= slack {
            let rises = f(best.0 - step)? >= best.1 && f(best.0 + step)? >= best.1;
            at_shared = !rises;
        }
    }
    Ok(((!at_shared).then_some(best.0), best.1))
}

/// How close two places are to be one: a dip of a distance is flat at its least, so two
/// searches of it agree only to about the square root of the rounding.
const MERGE: f64 = 1e-6;

/// Dips of one face that are one dip: two neighbours along the ray with no rise of the foot's
/// distance between them (at their middle not above the larger by more than the zone) are
/// the same approach, found from both brackets about a pair of near crossings of the band;
/// the nearer is kept. Distinct dips have a rise between them, so none is lost.
fn one_per_dip(
    body: &Brep,
    face: Face<'_>,
    ray: &Ray,
    out: &mut Vec<Dip>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    if out.len() < 2 {
        return Ok(());
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    let zone = body.resolution().zone().mm();
    let mut kept: Vec<Dip> = Vec::with_capacity(out.len());
    for h in out.drain(..) {
        if let Some(last) = kept.last_mut() {
            let mid = face_foot(face, ray.at(0.5 * (last.0 + h.0)), budget, stop)?.distance;
            if mid <= last.1.max(h.1) + zone {
                if h.1 < last.1 {
                    *last = h;
                }
                continue;
            }
        }
        kept.push(h);
    }
    *out = kept;
    Ok(())
}

/// Drops each place that is the same point as the one before it (two brackets found one dip
/// on their shared end).
fn merge_equal<T>(v: &mut Vec<T>, point: impl Fn(&T) -> Point3) {
    let mut kept: Vec<T> = Vec::with_capacity(v.len());
    for h in v.drain(..) {
        if kept.iter().all(|k| point(k).distance(point(&h)) > MERGE) {
            kept.push(h);
        }
    }
    *v = kept;
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_brep::Document;
    use scx_curve::{Circle, Ellipse};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    /// The ray up from `(x, 0, 0)`.
    fn up_from(x: f64) -> Ray {
        Ray {
            p: Point3::new(x, 0.0, 0.0),
            d: Vec3::Z,
            len: 100.0,
        }
    }

    const ZONE: f64 = 1e-5;
    const FACE: FaceId = FaceId::from_raw(7);

    /// The place at the point `at`, known exactly.
    fn place(ray: &Ray, at: Point3, side: Option<UvSide>) -> Approach {
        let (distance, depth) = ray.near(at);
        let gap = ray.gap(at.map(Ivl::from) - ray.p.map(Ivl::from));
        assert!(gap.lo <= distance && distance <= gap.hi, "{gap:?}");
        let place = Place {
            depth,
            distance,
            at,
        };
        Approach::new(place, gap, None, side, ZONE)
    }

    /// The nearest place of `curve` over the bracket `[a, b]`.
    fn on_curve(ray: &Ray, curve: &Curve, [a, b]: [f64; 2]) -> Approach {
        let l = least::least(
            ray,
            curve,
            [a, b],
            ZONE,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let l = l.unwrap().unwrap();
        Approach::new(l.place, l.within, None, Some(UvSide::Near), ZONE)
    }

    /// The depth of the place chosen of two, in both orders; `None` for undecided.
    fn chosen(a: Approach, b: Approach) -> [Option<f64>; 2] {
        [[a, b], [b, a]].map(|all| match Approach::nearest(FACE, &all) {
            Ok(p) => Some(p.unwrap().depth),
            Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
                at: Entity::Face(FACE),
            })) => None,
            Err(e) => panic!("{e:?}"),
        })
    }

    /// Two places as near as rounding can tell: the first along the ray, in either order. One
    /// nearer by a millionth of a mm wins at any depth. An undecided place is chosen by the same
    /// rule, and refuses.
    #[test]
    fn the_nearest_approach_does_not_depend_on_the_order() {
        let ray = up_from(0.0);
        let at =
            |depth: f64, distance: f64, side| place(&ray, Point3::new(distance, 0.0, depth), side);
        let near = Some(UvSide::Near);
        let first = at(0.05, 0.03, near);
        let tie = at(28.0, 0.03_f64.next_down(), near);
        let nearer = at(28.0, 0.03 - 1e-6, near);
        assert_eq!(chosen(first, tie), [Some(0.05); 2]);
        assert_eq!(chosen(first, nearer), [Some(28.0); 2]);
        let unknown = at(0.0, 0.03, None);
        assert_eq!(chosen(first, unknown), [None; 2]);
        assert_eq!(chosen(unknown, nearer), [Some(28.0); 2]);
        assert!(Approach::nearest(FACE, &[]).unwrap().is_none());
    }

    /// Places 0.00015 off at depth 1 and 0.00005 off at depth 2: the second is nearer by ten
    /// zones, and wins as well 1e10 mm out along x, where a double's step is 2e-6 mm. As points;
    /// as the ends of lines, off across x; and on circles, off along x. Two circles alike are
    /// as near, and the first along the ray wins, near the origin and far out.
    #[test]
    fn a_nearer_place_wins_however_far_out_the_ray_is() {
        let near = Some(UvSide::Near);
        for x in [0.0, 1e10] {
            let ray = up_from(x);
            let point = |off: f64, z: f64| place(&ray, Point3::new(x, off, z), near);
            assert_eq!(
                chosen(point(1.5e-4, 1.0), point(5e-5, 2.0)),
                [Some(2.0); 2],
                "points, x {x}"
            );
            let line = |off: f64, z: f64| {
                let l = Line::new(Point3::new(x, off, z), Vec3::Y).unwrap();
                on_curve(&ray, &Curve::Line(l), [0.0, 1.0])
            };
            assert_eq!(
                chosen(line(1.5e-4, 1.0), line(5e-5, 2.0)),
                [Some(2.0); 2],
                "lines, x {x}"
            );
            let circle = |off: f64, z: f64| {
                let f = Frame::new(Point3::new(x - 1.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
                let c = Circle::new(f, Length::from_mm(1.0 - off), Sense::Forward).unwrap();
                on_curve(&ray, &Curve::Circle(c), [-1.0, 1.0])
            };
            assert_eq!(
                chosen(circle(1.5e-4, 1.0), circle(5e-5, 2.0)),
                [Some(2.0); 2],
                "circles, x {x}"
            );
            assert_eq!(
                chosen(circle(5e-5, 1.0), circle(5e-5, 2.0)),
                [Some(1.0); 2],
                "circles alike, x {x}"
            );
        }
    }

    /// A polyline at height `1 + t`, `x` out along x, with two dips toward the ray up from
    /// `(x, 0, 0)`: 0.1 off at 1.05 and 0.3 off at 1.31.
    fn two_dips(x: f64) -> Curve {
        let at = [
            (0.0, 0.5),
            (0.05, 0.1),
            (0.1, 0.5),
            (0.31, 0.3),
            (0.5, 0.5),
            (1.0, 0.6),
        ];
        let mut knots = vec![0.0];
        knots.extend(at.iter().map(|a| a.0));
        knots.push(1.0);
        let points = at.iter().map(|&(t, o)| [x + o, 0.0, 1.0 + t]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// The places of `curve` over `[0, 1]`, all of it within the tube, as a face takes them.
    fn all_within(ray: &Ray, curve: &Curve) -> Vec<Approach> {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        stretch_approaches(
            ray,
            curve,
            &over,
            &[[0.0, 1.0]],
            ZONE,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap()
        .into_iter()
        .map(|(p, within)| Approach::new(p, within, None, Some(UvSide::Near), ZONE))
        .collect()
    }

    /// A curve all within the aperture has only its ends to start from, and its first bracket
    /// holds two dips: golden section keeps the shallow one (at its first two places, 0.191 and
    /// 0.309, the curve is 0.41 and 0.30 off), and a place 0.2 off would win. The deep one wins, in
    /// either order, and moved 1e6 and 1e12 mm out along x, where a double's step is 1e-10 and
    /// 1e-4 mm. There a place as near as the deep one, as far as that step tells, is not decided;
    /// near the origin the first along the ray wins.
    #[test]
    fn no_dip_of_a_curve_in_one_bracket_is_lost() {
        let near = Some(UvSide::Near);
        for x in [0.0, 1e6, 1e12] {
            let ray = Ray {
                len: 3.0,
                ..up_from(x)
            };
            let dips = all_within(&ray, &two_dips(x));
            let deep = *dips
                .iter()
                .min_by(|a, b| a.place.distance.total_cmp(&b.place.distance))
                .unwrap();
            assert!((deep.place.depth - 1.05).abs() < 1e-12, "x {x}");
            for z in [0.5, 2.5] {
                let other = place(&ray, Point3::new(x + 0.2, 0.0, z), near);
                let mut all = dips.clone();
                all.push(other);
                for _ in 0..2 {
                    let won = Approach::nearest(FACE, &all).unwrap().unwrap();
                    assert!((won.depth - 1.05).abs() < 1e-12, "{won:?}, x {x}");
                    all.reverse();
                }
                assert_eq!(chosen(deep, other), [Some(deep.place.depth); 2], "x {x}");
            }
            let alike = place(&ray, Point3::new(x + 0.1, 0.0, 0.5), near);
            let first = if x < 1e12 { Some(0.5) } else { None };
            assert_eq!(chosen(deep, alike), [first; 2], "x {x}");
        }
    }

    /// A line across the ray, 3 off it, entered and left 1.8 each side of the foot: one stretch, its
    /// place at the foot to rounding. Within a reach of 2 the same two places are apart.
    #[test]
    fn an_entry_and_an_exit_are_one_stretch_where_the_curve_between_is_within() {
        let ray = up_from(0.0);
        let line = Line::new(Point3::new(-5.0, 3.0, 2.0), Vec3::X).unwrap();
        let curve = Curve::Line(line);
        let (met, stop) = ([[3.2, 3.2], [6.8, 6.8]], Stop::new());
        let runs = |reach| {
            let mut w = Budget::unlimited();
            stretches(&ray, &curve, &met, reach, &mut w, &stop).unwrap()
        };
        assert_eq!(runs(2.0), met);
        let one = runs(12.24_f64.sqrt());
        assert_eq!(one, [[3.2, 6.8]]);
        let got = stretch_approaches(
            &ray,
            &curve,
            &Extent1d::new(0.0, 10.0).unwrap(),
            &one,
            ZONE,
            &mut Budget::unlimited(),
            &stop,
        );
        let got = got.unwrap().unwrap();
        assert_eq!(got.len(), 1, "{got:?}");
        assert!(got[0].0.at.x.abs() < 1e-14 && got[0].0.distance == 3.0);
    }

    /// Of two places not known apart the first along the ray is taken, with its own upper bound and
    /// the lesser lower one, in either order; none where that is wider than the zone, unless the two
    /// are as deep. In zones above a distance of 5.
    #[test]
    fn a_place_taken_of_two_keeps_its_own_bound() {
        let at = |depth: f64, [lo, hi]: [f64; 2], off: f64| {
            let place = Place {
                depth,
                distance: 5.0 + off * ZONE,
                at: Point3::new(5.0 + off * ZONE, 0.0, depth),
            };
            (place, Ivl::new(5.0 + lo * ZONE, 5.0 + hi * ZONE))
        };
        let of = |a: (Place, Ivl), b: (Place, Ivl)| {
            let both = [nearer_of(a, b, ZONE), nearer_of(b, a, ZONE)];
            both.map(|r| r.map(|(p, w)| (p.depth, w.lo, w.hi)))
        };
        let deep = at(2.0, [0.0, 0.8], 0.4);
        // The shallower may be 1.3 zones off, 1.3 more than the least may be.
        assert_eq!(of(deep, at(1.0, [0.5, 1.3], 1.2)), [None; 2]);
        // As much within the zone: its own 0.9, not the other's 0.8.
        let near = at(1.0, [0.5, 0.9], 0.85);
        assert_eq!(of(deep, near), [Some((1.0, deep.1.lo, near.1.hi)); 2]);
        assert!(near.1.hi > deep.1.hi);
        // Known apart: the nearer alone.
        let far = at(1.0, [0.9, 1.3], 1.2);
        assert_eq!(of(deep, far), [Some((2.0, deep.1.lo, deep.1.hi)); 2]);
        // As deep: the one better known.
        let beside = at(2.0 - 0.5 * ZONE, [0.5, 1.3], 0.6);
        assert_eq!(of(deep, beside), [Some((2.0, deep.1.lo, deep.1.hi)); 2]);
    }

    /// A wire that starts by the ray's start and then turns across the tube behind it, always
    /// outside the ball: no meeting of it is kept, and each is paid for and the stop read before
    /// the wire is looked at there.
    #[test]
    fn a_meeting_is_paid_for_before_it_is_looked_at() {
        let turns = 3200;
        let mut at = vec![[0.0, 0.1, -0.1]];
        at.extend((0..=turns).map(|k| {
            let k = f64::from(k);
            let x = if k % 2.0 == 0.0 { 0.9 } else { 1.1 };
            [1.0 + k, x, -0.75 - 0.1 * k / f64::from(turns)]
        }));
        let (ray, curve) = (up_from(0.0), polyline(&at));
        let over = Extent1d::new(0.0, 1.0 + f64::from(turns)).unwrap();
        let ((tube, se), res) = (ray.tube(1.0).unwrap(), Document::default().resolution());
        let mut w = Budget::unlimited();
        let found = intersect_curve(&curve, &over, &tube, &se, res, &mut w, &Stop::new()).unwrap();
        assert!(found.len() >= 3200, "{}", found.len());
        let walk = |grant: u64, stop_at: u64| {
            let mut looked = 0_u64;
            let (mut budget, stop, mut met) = (Budget::new(grant), Stop::new(), Vec::new());
            let keep = |s: f64| {
                looked += 1;
                if looked == stop_at {
                    stop.set();
                }
                ray.away(ray.displacement(&curve, s)) <= 1.0 + ZONE
            };
            let end = take_met(found.clone(), keep, &mut met, &mut budget, &stop);
            assert!(met.is_empty(), "{met:?}");
            (end, looked)
        };
        let all = found.len() as u64;
        assert_eq!(walk(all, 0), (Ok(()), all));
        let (end, seen) = walk(10, 0);
        assert!(matches!(end, Err(BodyqError::Exhausted { .. })), "{end:?}");
        assert_eq!(seen, 10);
        assert_eq!(walk(all, 7), (Err(BodyqError::Cancelled), 7));
    }

    /// The polyline through `at`, each a parameter, how far out along x, and a depth.
    fn polyline(at: &[[f64; 3]]) -> Curve {
        let mut knots = vec![at[0][0]];
        knots.extend(at.iter().map(|a| a[0]));
        knots.push(at[at.len() - 1][0]);
        let points = at.iter().map(|&[_, x, z]| [x, 0.0, z]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// `at` run the other way over `[0, 1]`.
    fn reversed(at: &[[f64; 3]]) -> Vec<[f64; 3]> {
        at.iter().rev().map(|&[t, x, z]| [1.0 - t, x, z]).collect()
    }

    /// Two dips of one bracket 0.125 off, at depths 2.75 and 1. The control points' boxes give
    /// that distance at once, with only the bracket's ends met, one of them the deeper dip: the
    /// pick is the first along the ray, whichever way the curve runs.
    #[test]
    fn of_two_dips_as_near_in_one_bracket_the_first_along_the_ray_wins() {
        let at = [
            [0.0, 0.125, 2.75],
            [0.125, 0.5, 2.0],
            [0.25, 0.125, 1.0],
            [0.5, 0.5, 0.75],
            [1.0, 0.75, 0.5],
        ];
        let ray = Ray {
            len: 3.0,
            ..up_from(0.0)
        };
        for (at, stretch) in [(at.to_vec(), [0.0, 0.5]), (reversed(&at), [0.5, 1.0])] {
            let curve = polyline(&at);
            let got = on_curve(&ray, &curve, stretch);
            assert_eq!((got.place.depth, got.place.distance), (1.0, 0.125));
            assert!(got.known && got.within.lo <= 0.125 && 0.125 <= got.within.hi);
            let all = all_within(&ray, &curve);
            assert_eq!(all.len(), 1, "{all:?}");
            assert_eq!(all[0].place.depth, 1.0);
        }
    }

    /// Out across the ray 2^-17 off it and back 2^-16 off it, there at a weight so small that
    /// the offset is stored as zero: the curve meets the ray on its way back. The control points'
    /// box ruled that way out, and the distance was given as 2^-17 (row PF8613).
    #[test]
    fn a_span_whose_numerators_underflow_is_not_ruled_out() {
        let (out, back) = (1.0 / 131_072.0, 1.0 / 65_536.0);
        let w = f64::from_bits(1 << 14);
        let at = [
            [-1.0, out, 1.0],
            [1.0, out, 1.0],
            [5.0, 0.0, 2.0],
            [1.0, back, 4.0],
            [-1.0, back, 4.0],
        ];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let weights = vec![1.0, 1.0, 1.0, w, w];
        let curve = NurbsCurve::new(knots, at.to_vec(), Some(weights)).unwrap();
        let curve = Curve::Nurbs(curve.into());
        assert_eq!(curve.point(3.5), Point3::new(0.0, 0.0, 4.0));
        let mut budget = Budget::unlimited();
        let got = least::least(
            &up_from(0.0),
            &curve,
            [0.0, 4.0],
            ZONE,
            &mut budget,
            &Stop::new(),
        );
        let got = got.unwrap();
        assert!(
            got.as_ref().is_none_or(|l| l.within.lo == 0.0),
            "{:?}",
            got.map(|l| l.within)
        );
    }

    /// Beside the ray over depths 1 to 1.001, its control points a rounding nearer at the far end:
    /// at weight 0.5005 both `x` are stored as one number, and the curve is as near all along. The
    /// first place is its start, not the far end the control points come down to (row PF8613).
    #[test]
    fn a_stretch_as_near_all_along_as_stored_is_picked_at_its_start() {
        let (x, w) = (1.9995_f64, 0.5005);
        assert_eq!(x.next_up() * w, x * w);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = vec![[x.next_up(), 0.0, 1.0], [x, 0.0, 1.001]];
        let curve = NurbsCurve::new(knots, at, Some(vec![w; 2])).unwrap();
        let curve = Curve::Nurbs(curve.into());
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let got = least::least(&up_from(0.0), &curve, [0.0, 1.0], ZONE, &mut budget, &stop);
        let got = got.unwrap().unwrap();
        assert!((got.place.depth - 1.0).abs() < 1e-12, "{:?}", got.place);
        assert!(got.within.lo <= x && x <= got.within.hi, "{:?}", got.within);
        assert!(got.within.hi - got.within.lo < 1e-13, "{:?}", got.within);
    }

    /// Two dips as near, as far as a double's step 1e12 mm out tells (1e-4 mm): which is the first
    /// of the nearest is not known, and neither is taken.
    #[test]
    fn two_dips_not_known_apart_far_out_are_undecided() {
        let x = 1e12;
        let at = [
            [0.0, x + 0.5, 1.0],
            [0.25, x + 0.125, 2.0],
            [0.5, x + 0.5, 3.0],
            [0.75, x + 0.125, 4.0],
            [1.0, x + 0.5, 5.0],
        ];
        for at in [at.to_vec(), reversed(&at)] {
            let got = least::least(
                &up_from(x),
                &polyline(&at),
                [0.0, 1.0],
                ZONE,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert!(got.unwrap().is_none());
        }
    }

    /// The rim of a cylinder of radius 1 cut aslant, `z = 2 + x / 2`, about the ray: as near all
    /// round, and first met at depth 1.5, inside the stretch. As an ellipse and as its NURBS form.
    #[test]
    fn a_slanting_rim_about_the_ray_is_picked_where_the_ray_first_passes_it() {
        let ray = up_from(0.0);
        let long = 1.25_f64.sqrt();
        let x = Vec3::new(1.0 / long, 0.0, 0.5 / long);
        let frame = Frame::new(Point3::new(0.0, 0.0, 2.0), x.cross(Vec3::Y), x).unwrap();
        let [a, b] = [long, 1.0].map(Length::from_mm);
        let rim = Curve::Ellipse(Ellipse::new(frame, a, b, Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 4.0).unwrap();
        let form = rim.nurbs_form(over).unwrap();
        let all = form.curve.domain();
        for (curve, over) in [(&rim, over), (&Curve::Nurbs(form.curve), all)] {
            let stretch = [over.min(), over.max()];
            let mut budget = Budget::unlimited();
            let l = least::least(&ray, curve, stretch, ZONE, &mut budget, &Stop::new());
            let l = l.unwrap().unwrap();
            assert!((l.place.depth - 1.5).abs() <= ZONE, "{:?}", l.place);
            assert!((l.place.distance - 1.0).abs() < 1e-12, "{:?}", l.place);
            assert!(l.within.hi - l.within.lo <= ZONE, "{:?}", l.within);
            assert!(budget.used() < 2000, "{}", budget.used());
        }
    }

    /// Five thousand spans, straight beside the ray and zigzag to 0.125 off it: all of the first,
    /// and half the ends of the second, are as near, and the first along the ray wins, from either
    /// end. The spans' boxes show it: few pieces are looked into. One unit of work less runs out,
    /// and a stopped search says so.
    #[test]
    fn of_many_spans_as_near_the_first_along_the_ray_wins() {
        let ray = up_from(0.0);
        let n = 5000_u32;
        for zigzag in [false, true] {
            let at: Vec<_> = (0..=n)
                .map(|i| {
                    let t = f64::from(i) / f64::from(n);
                    let far = zigzag && i % 2 == 0;
                    [t, if far { 0.5 } else { 0.125 }, 1.0 + 8.0 * t]
                })
                .collect();
            let depth = at[usize::from(zigzag)][2];
            for at in [reversed(&at), at] {
                let curve = polyline(&at);
                let work = |budget: &mut Budget, stop: &Stop| {
                    least::least(&ray, &curve, [0.0, 1.0], ZONE, budget, stop)
                };
                let mut budget = Budget::unlimited();
                let l = work(&mut budget, &Stop::new()).unwrap().unwrap();
                assert_eq!((l.place.depth, l.place.distance), (depth, 0.125));
                assert!(budget.used() < 170, "{}", budget.used());
                let mut short = Budget::new(budget.used() - 1);
                let ran_out = work(&mut short, &Stop::new());
                assert!(matches!(ran_out, Err(BodyqError::Exhausted { .. })));
                let stop = Stop::new();
                stop.set();
                let stopped = work(&mut Budget::unlimited(), &stop);
                assert!(matches!(stopped, Err(BodyqError::Cancelled)));
            }
        }
    }

    /// The least distance of a wavy cubic over each of several stretches is no more than any of
    /// 20000 places' along it, to rounding, and is enclosed to 1e-12.
    #[test]
    fn the_least_of_a_smooth_curve_is_below_every_place_of_it() {
        let xs = [0.9, -0.3, 1.1, 0.2, 0.8, 0.35, 0.7, 0.1, 0.9, 0.4];
        let ys = [0.5, 0.6, -0.2, 0.7, 0.3, 0.45, 0.6, 0.55, 0.2, 0.5];
        let mut knots = vec![0.0; 4];
        knots.extend((1..7).map(|i| f64::from(i) / 7.0));
        knots.extend([1.0; 4]);
        let points: Vec<_> = (0_u32..)
            .zip(xs.iter().zip(ys))
            .map(|(i, (&x, y))| [x, y, 1.0 + 0.3 * f64::from(i)])
            .collect();
        let knots = KnotVector::new(3, knots).unwrap();
        let curve = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
        let ray = Ray {
            len: 3.0,
            ..up_from(0.0)
        };
        for [a, b] in [[0.0, 1.0], [0.0, 0.5], [0.3, 0.8], [0.55, 1.0]] {
            let got = on_curve(&ray, &curve, [a, b]);
            let seen = (0..=20_000)
                .map(|i| a + (b - a) * f64::from(i) / 20_000.0)
                .map(|s| ray.near(curve.point(s)).0)
                .fold(f64::INFINITY, f64::min);
            assert!(
                got.within.lo <= seen + 1e-15 && got.within.hi <= seen + 1e-12,
                "[{a}, {b}]: {:?}, {seen}",
                got.within
            );
            assert!(got.within.hi - got.within.lo < 1e-12, "{:?}", got.within);
        }
    }

    /// Down a circle's axis the distance is the same all the way round: a circle's own form
    /// settles it in a few pieces, to rounding, and a NURBS curve of the same circle is brought
    /// within the zone. The pieces are charged, and a search that runs out of work or is stopped
    /// says so.
    #[test]
    fn a_circle_about_the_ray_is_as_near_all_round_and_its_pieces_are_charged() {
        let ray = up_from(0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let circle = Curve::Circle(circle);
        let over = Extent1d::new(0.0, 3.0).unwrap();
        let form = circle.nurbs_form(over).unwrap();
        let all = form.curve.domain();
        let spline = Curve::Nurbs(form.curve);
        for (curve, over, most, wide) in [(&circle, over, 4, 1e-14), (&spline, all, 2000, ZONE)] {
            let work = |curve: &Curve, budget: &mut Budget, stop: &Stop| {
                least::least(&ray, curve, [over.min(), over.max()], ZONE, budget, stop)
            };
            let mut budget = Budget::unlimited();
            let l = work(curve, &mut budget, &Stop::new()).unwrap().unwrap();
            assert!(l.within.lo <= 1.0 && 1.0 <= l.within.hi, "{:?}", l.within);
            assert!(l.within.hi - l.within.lo <= wide, "{:?}", l.within);
            assert!((1..=most).contains(&budget.used()), "{}", budget.used());
            let mut short = Budget::new(budget.used() - 1);
            assert!(matches!(
                work(curve, &mut short, &Stop::new()),
                Err(BodyqError::Exhausted { .. })
            ));
            let stop = Stop::new();
            stop.set();
            assert!(matches!(
                work(curve, &mut Budget::unlimited(), &stop),
                Err(BodyqError::Cancelled)
            ));
        }
    }

    /// The ray's start off a ball and off a cylinder, by the closed form: 0.25 inside a radius of
    /// 10, near the origin and 1e10 mm out, enclosed to a rounding of its size.
    #[test]
    fn a_rays_end_is_as_far_from_a_round_wherever_they_stand() {
        for x in [0.0, 1e10] {
            let ray = up_from(x);
            let frame = Frame::new(Point3::new(x - 9.75, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
            let mm = Length::from_mm;
            for surface in [
                Surface::Sphere(Sphere::new(frame, mm(10.0), Sense::Forward).unwrap()),
                Surface::Cylinder(Cylinder::new(frame, mm(10.0), Sense::Forward).unwrap()),
                Surface::Torus(Torus::new(frame, mm(7.0), mm(3.0), Sense::Forward).unwrap()),
            ] {
                let g = gap_at(&surface, &ray, 0.0).unwrap();
                assert!(g.lo <= 0.25 && 0.25 <= g.hi && g.hi - g.lo < 1e-13, "{g:?}");
            }
            // Its foot on a plane square to x, and on a cone of 45 degrees about the same axis.
            let square = Frame::new(Point3::new(x - 9.75, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            let plane = Surface::Plane(Plane::new(square));
            let cone = Cone::new(frame, mm(10.0), 0.25 * PI, Sense::Forward).unwrap();
            for (surface, off) in [(plane, 9.75), (Surface::Cone(cone), 0.25 / 2.0_f64.sqrt())] {
                let g = gap_at(&surface, &ray, 0.0).unwrap();
                assert!(g.lo - 1e-14 <= off && off <= g.hi + 1e-14, "{g:?}");
                assert!(g.hi - g.lo < 1e-13, "{g:?}");
            }
        }
    }

    /// The enclosed distance holds the one to the surface's own nearest point ([`Cone::closest`] and
    /// its like) for every kind in either sense (a mirrored body's are reversed), on a frame turned
    /// or not, a cone that narrows along its axis and a torus whose tube reaches it among them; and
    /// it is no wider than rounding.
    #[test]
    fn the_distance_is_that_to_the_surfaces_own_nearest_point() {
        use scx_surface::Closest;
        type Nearest = Box<dyn Fn(Point3) -> Closest>;
        let off = |c: Closest| match c {
            Closest::One(foot) => foot.distance,
            Closest::AlongU { distance, .. }
            | Closest::AlongV { distance, .. }
            | Closest::Every { distance } => distance,
        };
        let mm = Length::from_mm;
        let turned = Vec3::new(0.3, -0.5, 0.81);
        let o = Point3::new(3.1, -2.7, 1.9);
        let frames = [
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            Frame::new(o, turned, Vec3::new(1.0, 0.2, 0.0)).unwrap(),
        ];
        let mut judged = 0;
        for frame in frames {
            for sense in [Sense::Forward, Sense::Reversed] {
                let mut all: Vec<(Surface, Nearest)> = Vec::new();
                let s = Plane::new(frame);
                all.push((Surface::Plane(s), Box::new(move |p| s.closest(p))));
                let s = Sphere::new(frame, mm(2.0), sense).unwrap();
                all.push((Surface::Sphere(s), Box::new(move |p| s.closest(p))));
                let s = Cylinder::new(frame, mm(2.0), sense).unwrap();
                all.push((Surface::Cylinder(s), Box::new(move |p| s.closest(p))));
                for (radius, angle) in [(2.0, 0.3), (2.0, -0.3), (1.0, 1.2), (0.0, 0.5)] {
                    let s = Cone::new(frame, mm(radius), angle, sense).unwrap();
                    all.push((Surface::Cone(s), Box::new(move |p| s.closest(p))));
                }
                let s = Torus::new(frame, mm(3.0), mm(1.0), sense).unwrap();
                all.push((Surface::Torus(s), Box::new(move |p| s.closest(p))));
                let s = Torus::horn(frame, mm(2.0), sense).unwrap();
                all.push((Surface::Torus(s), Box::new(move |p| s.closest(p))));
                for (surface, closest) in all {
                    for k in 0..343_i32 {
                        let at = |k: i32| 1.7 * f64::from(k % 7 - 3) + 0.1;
                        let to = Vec3::new(at(k), at(k / 7), at(k / 49));
                        let ray = Ray {
                            p: frame.origin() + to,
                            d: Vec3::X,
                            len: 1.0,
                        };
                        for t in [0.0, ray.len] {
                            let want = off(closest(ray.at(t)));
                            let g = gap_at(&surface, &ray, t).unwrap();
                            assert!(
                                g.lo - 1e-13 <= want && want <= g.hi + 1e-13 && g.hi - g.lo < 1e-12,
                                "{surface:?} from {to:?} at {t}: {g:?}, not {want}"
                            );
                            judged += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(judged, 2 * 2 * 9 * 343 * 2);
    }

    /// Past a cone's tip the distance is to the tip, not to its side drawn on. A cone of 45 degrees
    /// up from (0, 0, 0), as its tip and as a radius of 3 at z = 3.
    #[test]
    fn past_a_cones_tip_the_distance_is_to_the_tip() {
        let half = 0.5_f64.sqrt();
        for (radius, z) in [(0.0, 0.0), (3.0, 3.0)] {
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let cone = Cone::new(frame, Length::from_mm(radius), 0.25 * PI, Sense::Forward);
            let Ok(cone) = cone else { continue };
            for (at, off) in [
                ([0.0, 0.0, -2.0], 2.0),
                ([1.0, 0.0, -2.0], 5.0_f64.sqrt()),
                ([1.0, 0.0, -0.5], half * 1.5),
                ([2.0, 0.0, 0.0], half * 2.0),
                ([0.0, 0.0, 2.0], half * 2.0),
            ] {
                let ray = Ray {
                    p: Point3::new(at[0], at[1], at[2]),
                    d: Vec3::Y,
                    len: 1.0,
                };
                let g = gap_at(&Surface::Cone(cone), &ray, 0.0).unwrap();
                assert!(g.lo - 1e-14 <= off && off <= g.hi + 1e-14, "{at:?} {g:?}");
                assert!(g.hi - g.lo < 1e-13, "{at:?} {g:?}");
            }
        }
    }

    /// A stretch of the ray along a face is a hit at an end inside the face and at none on its
    /// boundary; an end the loops cannot place refuses the pick, naming the face.
    #[test]
    fn a_stretch_end_the_loops_cannot_place_is_undecided() {
        let face = FaceId::from_raw(7);
        for (side, hit) in [
            (UvSide::Inside, true),
            (UvSide::Near, false),
            (UvSide::Outside, false),
        ] {
            assert_eq!(stretch_ends_inside(face, Some(side)).unwrap(), hit);
        }
        assert!(matches!(
            stretch_ends_inside(face, None),
            Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
                at: Entity::Face(f)
            })) if f == face
        ));
    }
}
