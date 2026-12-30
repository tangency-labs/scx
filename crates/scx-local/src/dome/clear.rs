// Written for solidcorex. Apache-2.0.
//! Whether a hollow stays in the material (scx issue 3411): an inward dome is right only where
//! the space it takes away was all material, so where no other face of the body comes into it or
//! nearer to its cap than the resolution.
//!
//! **The hollow in closed form.** With `C` the outline's centroid and `n` the outward normal, the
//! hollow's section at a depth `0 < y < h` is the face scaled about `C` by the meridian's
//! `x(y)`: `sqrt(1 - (y / h)^2)` for the elliptical one, and for the spherical one, on a circle of
//! radius `r`, `sqrt(R^2 - (y - h + R)^2) / r` with `R = (r^2 + h^2) / (2 h)`. So a point is in the
//! hollow exactly where, scaled back by `1 / x(y)`, it is in the face ([`Hollow::holds`]).
//!
//! **The proof.** A face that meets neither the cap nor the domed face is wholly in the hollow or
//! wholly out of it, so one point of it tells which. That is asked first, on the body as it was
//! ([`swallowed`]): a point in the hollow refuses, whatever else is so. Then, on the body made
//! ([`reached`]):
//! - a face with no vertex of the outline is asked how near it comes to the cap
//!   ([`faces_contact`]): it refuses within the resolution;
//! - a face at the outline touches the cap there, so it is asked first whether the two cross
//!   ([`scx_check::faces_cross_of`]), then how near it comes to the cap less a strip along the
//!   outline ([`returns`]): a waist in a wall may touch the cap far below the face and not cross it.
//!
//! **Upright walls.** Every section of an elliptical hollow, and of a spherical one no deeper than
//! its radius, is the outline made smaller about its centroid. Where the outline is convex it lies
//! inside the outline, clear of it at every depth but none, so a wall square to the face that goes
//! straight down from an edge of the outline is met there alone. A round wall whose circle holds the
//! whole outline is met there alone however far round it goes: a shaft end with a flat has one. That
//! settles most bodies with no search ([`Hollow::keeps_inside`]), and the walls the cap is tangent
//! to, where a search is slow.
//!
//! **The strip.** At the depth `t h` an elliptical cap is `a t^2 / 2` from an upright line, `a` the
//! outline's distance from its centroid. The strip ends where that is [`CLEAR`] resolutions: for a
//! radius of 10 at the default resolution, 2 % of the depth. A gap within the resolution past
//! the strip is owed while the wall leaves the cap at a small angle, and refuses where it is still
//! so [`PAST`] strips on (a half ball hollowed as deep as it is round). In the strip itself
//! nearness is not told from the faces' own meeting, and only a crossing is asked.
//!
//! What is not decided is owed on the body ([`Owed::EditPairs`](scx_num::cert::Owed)), never
//! passed over. Faces are asked, and with them their edges: a loose edge or vertex in the material
//! is not.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, BoundaryGap, ContactError, faces_contact};
use scx_brep::op::Cx;
use scx_brep::{Brep, Entity, Face, FaceId, UvSide, VertexId};
use scx_check::{CheckError, Finding};
use scx_curve::CurveError;
use scx_make::Bound;
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Cylinder, Short, Surface};

use super::outline::Outline;
use super::{DomeRefusal, Profile};
use crate::error::{LocalDefect, LocalError};

/// The width, as a share of the resolution, at which a gap that is the resolution to rounding
/// is read as within it.
const WIDTH: f64 = 1e-3;

/// The rounding of an angle or a length read here, in radians or millimetres.
const ROUND: f64 = 1e-9;

/// How many resolutions an upright line is from the cap where the strip along the outline ends.
const CLEAR: f64 = 100.0;

/// The most work one part of the cap may take of the search for a wall that comes back to it. Past
/// it the question is owed: a cap that stands off its wall by little all the way down (an
/// ellipsoid nearly as deep as a half ball is round) takes many times this to prove.
const MOST: u64 = 100_000;

/// How many strips from the outline a gap within the resolution is no longer the wall leaving it.
const PAST: f64 = 4.0;

/// The space an inward dome takes away.
pub(super) struct Hollow<'a> {
    /// The domed face.
    pub face: FaceId,
    pub outline: &'a Outline,
    pub profile: Profile,
    /// Its depth, above zero.
    pub depth: f64,
}

impl Hollow<'_> {
    /// Whether `p` is in the hollow of `body`; `None` where it is too near its boundary to tell.
    fn holds(&self, body: &Brep, p: Point3) -> Option<bool> {
        let face = body.face(self.face)?;
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let (c, n) = (self.outline.centre, self.outline.normal);
        let from = [p.x - c[0], p.y - c[1], p.z - c[2]];
        let y = self.below(p);
        if y <= 0.0 || y >= self.depth {
            return Some(false);
        }
        let scale = self.section(y)?;
        // back onto the face: off the normal, and out from the centroid by 1 / scale
        let back =
            |i: usize| -> Option<f64> { Some(c.get(i)? + (from.get(i)? + y * n.get(i)?) / scale) };
        let on = plane
            .frame()
            .to_local(Point3::new(back(0)?, back(1)?, back(2)?));
        match face.contains_uv(Point2::new(on.x, on.y))? {
            UvSide::Inside => Some(true),
            UvSide::Outside => Some(false),
            UvSide::Near => None,
        }
    }

    /// A box the hollow is in; `None` where the numbers give none.
    fn space(&self) -> Option<Extent3d> {
        let n = Vec3::from_array(self.outline.normal);
        let rim = (self.outline.pieces.iter())
            .flat_map(|p| p.run.points())
            .map(|p| Point3::from_array(*p));
        match self.profile {
            // every section is the outline made smaller about its centroid, moved down
            Profile::Elliptical => Extent3d::hull(rim.flat_map(|p| [p, p - n * self.depth])),
            // in its ball, whose lowest point is the apex
            Profile::Spherical => {
                let r = self.outline.circle_radius?;
                let big = (r * r + self.depth * self.depth) / (2.0 * self.depth);
                let mid = Point3::from_array(self.outline.centre) - n * (self.depth - big);
                let out = Vec3::new(big, big, big);
                Extent3d::hull([mid - out, mid + out])
            }
        }
    }

    /// Whether `wall` goes straight down from an edge of a convex outline, square to the face, and
    /// every section of the hollow is no wider than the outline: the module notes' upright walls.
    fn keeps_inside(&self, wall: Face<'_>, zone: f64) -> bool {
        let n = Vec3::from_array(self.outline.normal);
        // what a lean of the wall comes to over the whole depth
        let small = WIDTH * zone / self.depth;
        let narrows = match self.profile {
            Profile::Elliptical => true,
            Profile::Spherical => self.outline.circle_radius.is_some_and(|r| self.depth <= r),
        };
        if !narrows || !self.is_convex() {
            return false;
        }
        let mut on = self
            .outline
            .pieces
            .iter()
            .filter(|p| wall.uses().any(|u| u.edge().id() == p.edge));
        match wall.surface() {
            Surface::Plane(p) => {
                let m = p.normal(Point2::new(0.0, 0.0)).as_vec();
                on.next().is_some() && m.dot(n).abs() <= small
            }
            Surface::Cylinder(c) => {
                if c.frame().z().as_vec().cross(n).length() > small {
                    return false;
                }
                // no wider round than the edge it goes down from: its u is the arc's length
                let straight = matches!((on.next(), on.next()), (Some(piece), None)
                    if wall
                        .uv_box()
                        .is_some_and(|b| b.x_interval().length() <= piece.length + ROUND));
                straight || self.in_circle(wall, c)
            }
            _ => false,
        }
    }

    /// Whether the whole outline is in the circle of `wall`, a cylinder on `c` square to the face:
    /// its edges on the wall lie on that circle, and the others' control polygons are in it.
    fn in_circle(&self, wall: Face<'_>, c: &Cylinder) -> bool {
        (self.outline.pieces.iter())
            .filter(|p| !wall.uses().any(|u| u.edge().id() == p.edge))
            .flat_map(|p| p.run.points())
            .all(|p| {
                let at = c.frame().to_local(Point3::from_array(*p));
                fmath::hypot(at.x, at.y) <= c.radius().mm() + ROUND
            })
    }

    /// Whether the outline is convex, by its control polygon: it goes round the centroid once (the
    /// star proof), and never turns right.
    fn is_convex(&self) -> bool {
        let n = Vec3::from_array(self.outline.normal);
        let points: Vec<Vec3> = self
            .outline
            .pieces
            .iter()
            .flat_map(|p| p.run.points())
            .map(|p| Vec3::from_array(*p))
            .collect();
        let steps: Vec<Vec3> = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(a, b)| *b - *a)
            .filter(|s| s.length() > ROUND)
            .collect();
        steps
            .iter()
            .zip(steps.iter().cycle().skip(1))
            .all(|(a, b)| a.cross(*b).dot(n) >= -ROUND * a.length() * b.length())
    }

    /// How far `p` is below the domed face.
    fn below(&self, p: Point3) -> f64 {
        let (c, n) = (self.outline.centre, self.outline.normal);
        -((p.x - c[0]) * n[0] + (p.y - c[1]) * n[1] + (p.z - c[2]) * n[2])
    }

    /// The share of the meridian's parameter the strip along the outline takes: where an upright
    /// wall is [`CLEAR`] times `zone` from an elliptical cap; `None` for an outline too small for
    /// one.
    fn strip(&self, zone: f64) -> Option<f64> {
        let c = Point3::from_array(self.outline.centre);
        let near = self
            .outline
            .pieces
            .iter()
            .flat_map(|p| p.run.points())
            .map(|p| (Point3::from_array(*p) - c).length())
            .fold(f64::INFINITY, f64::min);
        let share = (2.0 * CLEAR * zone / near).sqrt();
        (share < 0.1).then_some(share)
    }

    /// The section's scale at the depth `y`, above zero and below the hollow's; `None` where it
    /// is zero to rounding.
    fn section(&self, y: f64) -> Option<f64> {
        let h = self.depth;
        let scale = match self.profile {
            Profile::Elliptical => {
                let t = y / h;
                ((1.0 - t) * (1.0 + t)).sqrt()
            }
            Profile::Spherical => {
                let r = self.outline.circle_radius?;
                // R^2 - (y - h + R)^2 = (h - y) (2 R - h + y), and 2 R - h = r^2 / h
                ((h - y) * (r * r / h + y)).sqrt() / r
            }
        };
        (scale > 0.0 && scale.is_finite()).then_some(scale)
    }
}

/// The faces of `body` but the domed one, each asked by a point of it whether it lies in the
/// hollow; one whose box is clear of the hollow's is not. Answers whether every one was decided.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a face with a point in the hollow, a spent budget and the
/// stop.
pub(super) fn swallowed(
    body: &Brep,
    hollow: &Hollow<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let space = hollow.space();
    let mut decided = true;
    for f in body.faces().filter(|f| f.id() != hollow.face) {
        let look = |work: u64| -> Result<(), LocalError> {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            Ok(budget.charge(work).map_err(CurveError::Exhausted)?)
        };
        let own = f.bounding_box();
        if let (Some(space), Some(own)) = (&space, &own)
            && space.are_disjoint(own, zone)
        {
            continue;
        }
        let point = f.inner_point_by(look)?;
        match point.and_then(|p| hollow.holds(body, p)) {
            Some(true) => return Err(DomeRefusal::HollowReaches { face: f.id() }.into()),
            Some(false) => {}
            None => decided = false,
        }
    }
    Ok(decided)
}

/// The faces of `made`, the dome of `body`, beside the cap's own, `caps`, asked how near they come
/// to it. Answers whether every one was decided.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a face the cap crosses or comes within the resolution of,
/// a spent budget and the stop.
pub(super) fn reached(
    [body, made]: [&Brep; 2],
    caps: &[FaceId],
    hollow: &Hollow<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = made.resolution().zone().mm();
    let rim: BTreeSet<VertexId> = hollow.outline.pieces.iter().map(|p| p.from).collect();
    let boxes: Vec<_> = caps
        .iter()
        .map(|&c| made.face(c).and_then(Face::bounding_box))
        .collect();
    let mut beside = BTreeSet::new();
    let mut at_outline = Vec::new();
    let mut others = Vec::new();
    for f in made.faces().filter(|f| !caps.contains(&f.id())) {
        let own = f.bounding_box();
        let near = |cap: &Option<Extent3d>| match (cap, &own) {
            (Some(cap), Some(own)) => !cap.are_disjoint(own, zone),
            _ => true,
        };
        if !boxes.iter().any(near) {
            continue;
        }
        let at_rim = f.uses().any(|u| {
            let e = u.edge();
            rim.contains(&e.start().id()) || rim.contains(&e.end().id())
        });
        if at_rim {
            // read as it was: the edge's new form gives the wall a wider box
            let was = body.face(f.id());
            if !was.is_some_and(|f| hollow.keeps_inside(f, zone)) {
                at_outline.push(f.id());
            }
            beside.extend(caps.iter().map(|&c| (c.min(f.id()), c.max(f.id()))));
        } else {
            others.push(f.id());
        }
    }
    let apart = others.is_empty() || apart(made, caps, &others, zone, budget, cx)?;
    let uncrossed = beside.is_empty() || uncrossed(made, caps, &beside, budget, cx)?;
    let returned = at_outline.is_empty() || returns(made, caps, &at_outline, hollow, budget, cx)?;
    Ok(apart && uncrossed && returned)
}

/// Whether the faces `others` are proved further than `zone` from the cap.
fn apart(
    made: &Brep,
    caps: &[FaceId],
    others: &[FaceId],
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    let width = WIDTH * zone;
    let aim = Aim::Decide {
        allowance: zone,
        width,
    };
    let near = match faces_contact(made, caps, made, others, aim, budget, cx.stop) {
        Ok(near) => near,
        Err(ContactError::Short { reached, why }) => match why {
            Short::Stopped => return Err(LocalError::Stopped),
            Short::Exhausted(e) => return Err(CurveError::Exhausted(e).into()),
            // as near as the numbers tell: the bracket stands
            _ => reached,
        },
        Err(ContactError::Query(e)) => return Err(query(e)),
    };
    if near.gap.lower() > zone {
        return Ok(true);
    }
    if near.gap.upper() > zone + width {
        return Ok(false);
    }
    // a witness always names one; without it any of them would be a guess, so it is owed
    let face = near.witness.and_then(|w| face_at(made, w.b.entity, others));
    face.map_or(Ok(false), |face| {
        Err(DomeRefusal::HollowReaches { face }.into())
    })
}

/// The face of `among` that `on`, a place of `made`, is or lies on.
fn face_at(made: &Brep, on: Entity, among: &[FaceId]) -> Option<FaceId> {
    match on {
        Entity::Face(f) => Some(f),
        Entity::Edge(e) => made.edge_faces(e).into_iter().find(|f| among.contains(f)),
        Entity::Vertex(v) => made
            .vertex(v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
            .flat_map(|e| made.edge_faces(e.id()))
            .find(|f| among.contains(f)),
        _ => None,
    }
}

/// Whether the faces `walls`, at the outline, are proved further than the resolution from the cap
/// past its strip along the outline.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a wall within the resolution of the cap further than
/// [`PAST`] strips from the outline, and the stop. A search that runs out of its share of the
/// budget leaves the question open.
fn returns(
    made: &Brep,
    caps: &[FaceId],
    walls: &[FaceId],
    hollow: &Hollow<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let zone = made.resolution().zone().mm();
    let Some(strip) = hollow.strip(zone) else {
        return Ok(false);
    };
    let mut clear = true;
    for &cap in caps {
        for half in [[0.0, 0.5], [0.5, 1.0]] {
            let near = beyond(made, (cap, half, strip), walls, budget, cx)?;
            if near.is_some_and(|n| n.gap.lower() > zone) {
                continue;
            }
            clear = false;
            let within = |n: &BoundaryGap| n.gap.upper() <= zone * (1.0 + WIDTH);
            if !near.as_ref().is_some_and(within) {
                continue;
            }
            // near the outline that is the wall leaving at a small angle; is it so further on?
            let near = beyond(made, (cap, half, PAST * strip), walls, budget, cx)?;
            let Some(near) = near.filter(within) else {
                continue;
            };
            if let Some(face) = near.witness.and_then(|w| face_at(made, w.b.entity, walls)) {
                return Err(DomeRefusal::HollowReaches { face }.into());
            }
        }
    }
    Ok(clear)
}

/// How near the faces `walls` come to the cap face `cap` over the share `half` of its outline
/// (a closed cap face is made in two: one round a seam is not made as a sheet), from the share
/// `from` of its meridian on to the apex. `None` where the part is not made or the search ran
/// out of its share of the budget.
fn beyond(
    made: &Brep,
    (cap, half, from): (FaceId, [f64; 2], f64),
    walls: &[FaceId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<BoundaryGap>, LocalError> {
    let Some(Surface::Nurbs(net)) = made.face(cap).map(|f| f.surface().clone()) else {
        return Ok(None);
    };
    let all = net.domain();
    let (u, v) = (all.x_interval(), all.y_interval());
    let at = |i: Extent1d, share: f64| i.min() + i.length() * share;
    let [Some(u), Some(v)] = [
        Extent1d::new(at(u, half[0]), at(u, half[1])),
        Extent1d::new(at(v, from), v.max()),
    ] else {
        return Ok(None);
    };
    let bound = Bound::Box(Extent2d::from_intervals(u, v));
    let part = cx.metered(budget, |cx| {
        scx_make::face(&Surface::Nurbs(net), &bound, cx)
    });
    let Ok(part) = part else {
        return Ok(None);
    };
    let zone = made.resolution().zone().mm();
    let aim = Aim::Decide {
        allowance: zone,
        width: WIDTH * zone,
    };
    let mut own = Budget::new(MOST.min(budget.remaining() / 2));
    let near = faces_contact(
        &part.body,
        &[part.faces],
        made,
        walls,
        aim,
        &mut own,
        cx.stop,
    );
    budget.record(own.used());
    match near {
        Ok(near) => Ok(Some(near)),
        Err(ContactError::Short {
            why: Short::Stopped,
            ..
        }) => Err(LocalError::Stopped),
        Err(ContactError::Short { reached, .. }) => Ok(Some(reached)),
        Err(ContactError::Query(BodyqError::Exhausted { .. })) => Ok(None),
        Err(ContactError::Query(e)) => Err(query(e)),
    }
}

/// Whether the pairs `beside`, a cap face and a face at the outline each, are proved not to
/// cross.
fn uncrossed(
    made: &Brep,
    caps: &[FaceId],
    beside: &BTreeSet<(FaceId, FaceId)>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let limit = budget.limit();
    let spent = || LocalError::from(CurveError::Exhausted(Exhausted { limit }));
    let found = cx
        .metered(budget, |cx| scx_check::faces_cross_of(made, beside, cx))
        .map_err(|e| match e {
            CheckError::Exhausted { .. } => spent(),
            _ => LocalError::Stopped,
        })?;
    for f in &found.list {
        if let Finding::FacesCross { a, b, .. } = *f {
            let face = if caps.contains(&a) { b } else { a };
            return Err(DomeRefusal::HollowReaches { face }.into());
        }
    }
    if found.ran_short() || budget.used() > limit {
        return Err(spent());
    }
    // Any open answer is owed, of whatever kind, and a pair taken on samples too. An open touch
    // (`ShellsTouch`) isn't given here, as `faces_cross_of` doesn't ask for touches; were it
    // given, it would be what `returns` is to rule out.
    Ok(found.is_proved())
}

/// A body query's error as the operation's.
fn query(e: BodyqError) -> LocalError {
    match e {
        BodyqError::Cancelled => LocalError::Stopped,
        BodyqError::Exhausted { limit } => CurveError::Exhausted(Exhausted { limit }).into(),
        e => LocalDefect::Query(e).into(),
    }
}
