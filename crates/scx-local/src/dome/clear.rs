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
//!   ([`faces_contact`]): it refuses nearer than the resolution, and what is exactly that far
//!   stays ([`Least`]). A flat floor is told from the cap's depth alone, either way
//!   ([`Hollow::is_over`], [`is_thin_at_apex`]);
//! - a face at the outline touches the cap there, so it is asked first whether the two cross
//!   ([`scx_check::faces_cross_each`]), then how near it comes to the cap less a strip along the
//!   outline ([`returns`]): a waist in a wall may touch the cap far below the face and not cross it.
//!
//! **Upright walls.** Every section of an elliptical hollow, and of a spherical one no deeper than
//! its radius, is the outline made smaller about its centroid, which sees all of it (the star
//! proof). So at every depth but none it lies strictly inside the outline, and what stands right
//! under the outline is met at the outline alone:
//! - a wall square to the face that goes straight down from one edge of it, no wider than the edge:
//!   flat, round or ruled over a spline;
//! - where the outline is convex, any flat wall square to the face under an edge of it;
//! - a round wall square to the face whose circle holds the whole outline, however far round it
//!   goes: a shaft end with a flat has one.
//!
//! Such a wall is asked nothing more ([`Rim::keeps_inside`]). The cap is tangent to it, where a
//! search is slow and leaves a deep hollow undecided; the full check does so too (scx issue 3836).
//!
//! **The strip.** At the depth `t h` an elliptical cap is `a t^2 / 2` from an upright line, `a` the
//! outline's distance from its centroid. The strip ends where that is [`CLEAR`] resolutions: for a
//! radius of 10 at the default resolution, 2 % of the depth. A gap within the resolution past
//! the strip is owed while the wall leaves the cap at a small angle, and refuses where it is still
//! so [`PAST`] strips on (a half ball hollowed as deep as it is round). In the strip itself
//! nearness is not told from the faces' own meeting, and only a crossing is asked. Of a face that
//! has an edge of the outline that is all, and a touch there that is no crossing is not found; a
//! face that has only a corner of it makes the body owe the question.
//!
//! **Rounding.** A gap drawn as the resolution is stored a rounding over or under it. How much is read
//! off the places the gap is between and only along the gap ([`rounding`]): a body moved sideways
//! has the same floor, however far it goes. Under the cap's lowest point the gap is one measure. What
//! a search answers has more rounding in it far from the origin, so there a gap near the resolution
//! is owed rather than told.
//!
//! **How a face is written.** The origin of a plane, or of an axis, may stand anywhere along it and
//! says nothing about the solid. So a flat floor's depth is read at its own corners and not at its
//! plane's origin ([`Hollow::is_over`]). What such an origin adds is only the rounding of the
//! surface's places along the gap. Where that is more than the hollow's own places have it is a
//! doubt ([`Reading`]): it never makes a gap wide enough, and what it leaves open is owed.
//!
//! **Work.** Every walk, table and search is paid for from the operation's one budget before it is
//! made, and polls the stop.
//!
//! What is not decided is owed on the body ([`Owed::EditPairs`](scx_num::cert::Owed)), never
//! passed over. Faces are asked, and with them their edges, and then the loose edges and vertices in
//! the material, those no face uses ([`loose`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{
    BodyqError, BoundaryGap, ContactError, closest_to_point, curve_contact, faces_contact,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, ShellId, UvSide, VertexId};
use scx_check::{CheckError, Finding};
use scx_curve::{Curve, CurveError};
use scx_make::Bound;
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Aim, Bracket, Cylinder, Definition, Short, Surface};

use super::outline::{Outline, Piece};
use super::{DomeRefusal, Profile};
use crate::error::{LocalDefect, LocalError};
use crate::paid;
use crate::runs_on::Meter;
use crate::touch_edges::blocks;

/// The lean of a wall that is still square to the face, as a share of the resolution over the
/// hollow's depth.
const WIDTH: f64 = 1e-3;

/// How many roundings of the hollow's own size a searched gap may be short of the resolution and still
/// be the resolution, whatever way it goes ([`Least::sure`]).
const SHORT: f64 = 64.0;

/// The most that may be, as a share of the resolution: a hollow kilometres wide has no thinner walls.
const SHARE: f64 = 1e-6;

/// How many control points are read from one payment, and poll of the stop, to the next.
const BLOCK: usize = 256;

/// The rounding of an angle or a length read here, in radians or millimetres.
const ROUND: f64 = 1e-9;

/// How many resolutions an upright line is from the cap where the strip along the outline ends.
const CLEAR: f64 = 100.0;

/// How many times the rounding of the hollow's own places a reading may be off and still be read as
/// one of them: the corner, the plane's origin and the subtractions of the two.
const ALIKE: f64 = 4.0;

/// The most work one part of the cap may take of the search for a wall that comes back to it. Past
/// it the question is owed: a cap that stands off its wall by little all the way down (an
/// ellipsoid nearly as deep as a half ball is round) takes many times this to prove.
const MOST: u64 = 100_000;

/// The most work the search for the nearest face away from the outline may take, for the same reason:
/// a round face whose gap is the resolution to a rounding is told from it only in boxes so small that
/// there are millions. The dearest answer seen took 1.4 million.
const MOST_APART: u64 = 2_000_000;

/// The most work each pair asked whether it crosses may take. The check shares it out over its steps,
/// so every pair is given the same whatever the operation has left, and the operation pays for the
/// work done ([`scx_check::faces_cross_each`]). What a pair leaves open on it is owed. The dearest
/// pair seen to be decided took 216 thousand.
const MOST_CROSSING: u64 = 1 << 20;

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

/// How far off a gap between `a` and `b` along the unit way `m` may be read, by the rounding of its
/// ends: at most four roundings of each place, what storing them, a turn of the body and the
/// subtraction come to. Only what lies along `m` counts: how far to the side the two are says
/// nothing about the gap.
fn rounding(m: Vec3, a: Point3, b: Point3) -> f64 {
    let ends = (a.to_array().into_iter()).zip(b.to_array());
    let along = (m.to_array().into_iter()).zip(ends);
    2.0 * f64::EPSILON
        * along
            .map(|(m, (a, b))| m.abs() * (a.abs() + b.abs()))
            .sum::<f64>()
}

/// `v` less what of it runs along `way`.
fn across(v: Vec3, way: Vec3) -> Vec3 {
    way.normalized().map_or(v, |w| v - *w * v.dot(*w))
}

/// How far off along the unit way `m` the place `p` of `on`, a face or an edge of `body`, may be read
/// by the rounding of the origin its surface or curve is written from. Zero where it is written by
/// its own places (a spline, a vertex); without bound for a kind not known here.
fn written(body: &Brep, on: Entity, m: Vec3, p: Point3) -> f64 {
    match on {
        Entity::Face(f) => match body.face(f).map(|f| f.surface().clone()) {
            // the sideways place on a plane or along an axis is no part of the distance to it
            Some(Surface::Plane(s)) => rounding(*s.frame().z(), p, s.frame().origin()),
            Some(Surface::Cylinder(s)) => {
                let m = across(m, *s.frame().z());
                rounding(m, p, s.frame().origin())
            }
            Some(Surface::Cone(s)) => {
                let o = s.frame().origin();
                // the radius at `p` is the one at the origin and the slope's share of the way there
                let way = (p - o).dot(*s.frame().z()).abs();
                let round = s.radius().mm().abs() + fmath::tan(s.half_angle()).abs() * way;
                rounding(m, p, o) + 4.0 * f64::EPSILON * round
            }
            Some(Surface::Sphere(s)) => rounding(m, p, s.frame().origin()),
            Some(Surface::Torus(s)) => rounding(m, p, s.frame().origin()),
            Some(Surface::Nurbs(_) | Surface::Procedural(_)) | None => 0.0,
            Some(_) => f64::INFINITY,
        },
        Entity::Edge(e) => match body.edge(e).map(|e| e.geometry().shape.clone()) {
            Some(EdgeShape::Curve { curve, .. }) => written_curve(&curve, m, p),
            _ => 0.0,
        },
        _ => 0.0,
    }
}

/// [`written`] for a curve.
fn written_curve(curve: &Curve, m: Vec3, p: Point3) -> f64 {
    let origin = match curve {
        Curve::Line(l) => return rounding(across(m, l.direction()), p, l.origin()),
        Curve::Circle(c) => c.frame().origin(),
        Curve::Ellipse(c) => c.frame().origin(),
        Curve::Parabola(c) => c.frame().origin(),
        Curve::Hyperbola(c) => c.frame().origin(),
        Curve::Nurbs(_) => return 0.0,
        _ => return f64::INFINITY,
    };
    rounding(m, p, origin)
}

/// Whether the cap's lowest point is nearer than the resolution to `on`, a face or an edge of `body`:
/// one measure, where a search far from the origin leaves a gap near the resolution open. What the
/// measure does not take, and what is short by no more than `doubt`, is left to the search.
fn is_thin_at_apex(
    hollow: &Hollow<'_>,
    body: &Brep,
    (on, doubt): (Entity, f64),
    least: &Least,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    meter.spend(1)?;
    let (face, edge) = match on {
        Entity::Face(f) => (Some(f), None),
        Entity::Edge(e) => (None, Some(e)),
        _ => return Ok(false),
    };
    let apex = hollow.apex();
    let (budget, stop) = meter.parts();
    match closest_to_point(body, face.as_slice(), edge.as_slice(), apex, budget, stop) {
        Ok(near) => Ok(near.is_some_and(|n| {
            least.is_thinner(n.distance.mm() + doubt, Some([apex, n.point]), |m| {
                written(body, n.member, m, n.point)
            })
        })),
        Err(e @ (BodyqError::Cancelled | BodyqError::Exhausted { .. })) => Err(query(e)),
        Err(_) => Ok(false),
    }
}

impl Hollow<'_> {
    /// Pays for reading the domed face's region, which [`Hollow::holds`] asks.
    pub(super) fn read_face(&self, body: &Brep, meter: &mut Meter<'_>) -> Result<(), LocalError> {
        if let Some(face) = body.face(self.face) {
            let (budget, stop) = meter.parts();
            face.read_region_within(budget, stop)?;
        }
        Ok(())
    }

    /// Whether `p` is in the hollow of `body`; `None` where it is too near its boundary to tell.
    /// The domed face's region is read before ([`Hollow::read_face`]).
    fn holds(
        &self,
        body: &Brep,
        p: Point3,
        meter: &mut Meter<'_>,
    ) -> Result<Option<bool>, LocalError> {
        let Some(face) = body.face(self.face) else {
            return Ok(None);
        };
        let Surface::Plane(plane) = face.surface() else {
            return Ok(None);
        };
        let c = Point3::from_array(self.outline.centre);
        let n = Vec3::from_array(self.outline.normal);
        let y = -(p - c).dot(n);
        if y <= 0.0 || y >= self.depth {
            return Ok(Some(false));
        }
        let Some(scale) = self.section(y) else {
            return Ok(None);
        };
        // back onto the face: off the normal, and out from the centroid by 1 / scale
        let on = plane.frame().to_local(c + ((p - c) + n * y) / scale);
        let side = face.contains_uv_by(Point2::new(on.x, on.y), |work| meter.pay(work))?;
        Ok(match side {
            Some(UvSide::Inside) => Some(true),
            Some(UvSide::Outside) => Some(false),
            Some(UvSide::Near) | None => None,
        })
    }

    /// Whether the cap bends tighter than the resolution somewhere on the meridian of a corner of
    /// the outline or of an edge's middle, `a` from the centroid: the ellipse's least radii are
    /// `h^2 / a` at the outline and `a^2 / h` at the apex. One of exactly the resolution stays.
    ///
    /// A screen, not a proof: a spline edge may be nearer to the centroid or further from it
    /// between those places, and bend the cap tighter there. Nothing is said of that here.
    pub(super) fn is_too_tight(
        &self,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        if self.profile != Profile::Elliptical {
            return Ok(false);
        }
        let c = Point3::from_array(self.outline.centre);
        let (h, least) = (self.depth, zone * (1.0 - ROUND));
        let tight = |p: Point3| {
            let a = (p - c).length();
            h * h / a < least || a * a / h < least
        };
        let middle = |p: &Piece| {
            let over = p.run.domain();
            let at = over.min() + over.length() / 2.0;
            (p.run.point(at, Approach::Above).ok()).map(Point3::from_array)
        };
        for p in &self.outline.pieces {
            meter.spend(1)?;
            let start = p.run.points().first();
            if start.is_some_and(|s| tight(Point3::from_array(*s))) || middle(p).is_some_and(tight)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The cap's lowest point.
    fn apex(&self) -> Point3 {
        let down = -Vec3::from_array(self.outline.normal);
        Point3::from_array(self.outline.centre) + down * self.depth
    }

    /// Whether `p` is the resolution or more deeper than the cap goes anywhere. `off` is how far off `p` itself may be read along the depth.
    fn is_under(&self, p: Point3, off: f64, least: &Least) -> Depth {
        let c = Point3::from_array(self.outline.centre);
        let down = -Vec3::from_array(self.outline.normal);
        let read = least.read(rounding(down, c, self.apex()), rounding(down, p, c) + off);
        least.depth((p - c).dot(down) - self.depth, read)
    }

    /// Whether the depth alone tells that `floor`, a face with no vertex of the outline, is the
    /// resolution or more below the cap.
    ///
    /// No point of the cap is deeper than `h` or further from the axis than `far`. So with a plane's
    /// unit normal `m` on the side away from the hollow, a corner `q` of the floor and `s` the sine
    /// between `m` and the axis, the cap is at least `(q - C) . m - h - far s` off the whole plane. A
    /// corner off its plane, or not told to be on it, is in doubt by as much. Each corner tells that
    /// for itself, so one is enough. A flat net lies in the hull of its control points, so it is as
    /// deep as the least deep of them.
    fn is_over(
        &self,
        floor: Face<'_>,
        far: f64,
        least: &Least,
        meter: &mut Meter<'_>,
    ) -> Result<Depth, LocalError> {
        let plane = match floor.surface() {
            Surface::Plane(plane) => plane,
            Surface::Nurbs(net) => {
                // on its net alone: past an end of it the control points say nothing
                if (meter.flat(floor)?).is_none_or(|(_, _, past)| past > 0.0) {
                    return Ok(Depth::Less(0.0));
                }
                let mut least_deep = Depth::Enough;
                for block in net.points().points().chunks(BLOCK) {
                    meter.spend(block.len())?;
                    for p in block {
                        let one = self.is_under(Point3::from_array(*p), 0.0, least);
                        least_deep = least_deep.max(one);
                    }
                }
                return Ok(least_deep);
            }
            _ => return Ok(Depth::Less(0.0)),
        };
        let down = -Vec3::from_array(self.outline.normal);
        let m = plane.normal(Point2::new(0.0, 0.0)).as_vec();
        let m = if m.dot(down) < 0.0 { -m } else { m };
        let c = Point3::from_array(self.outline.centre);
        let far = match self.profile {
            Profile::Spherical if self.depth > far => {
                (far * far + self.depth * self.depth) / (2.0 * self.depth)
            }
            _ => far,
        };
        let o = plane.frame().origin();
        let below = self.depth + far * m.cross(down).length();
        let own = rounding(m, c, self.apex());
        let mut told: Option<Depth> = None;
        pay_uses(floor, meter)?;
        for u in floor.uses() {
            let q = u.start().point();
            let beside = (q - o).dot(m).abs() + rounding(m, q, o);
            let read = least.read(own, rounding(m, q, c) + beside);
            let one = least.depth((q - c).dot(m) - below, read);
            told = Some(told.map_or(one, |t| t.min(one)));
        }
        Ok(told.unwrap_or(Depth::Less(0.0)))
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

/// The outline as the body's faces are asked against it, read once.
pub(super) struct Rim<'h, 'a> {
    hollow: &'h Hollow<'a>,
    /// Its pieces by their edges.
    on: BTreeMap<EdgeId, &'a Piece>,
    from: BTreeSet<VertexId>,
    /// How near its control points come to the centroid, and how far they go from it.
    reach: [f64; 2],
    /// A box the hollow is in; `None` where the numbers give none.
    space: Option<Extent3d>,
    /// Whether every section of the hollow is no wider than it.
    narrows: bool,
    /// Whether it is convex, by its control polygon: it goes round the centroid once (the star
    /// proof), and never turns right.
    convex: bool,
}

impl<'h, 'a> Rim<'h, 'a> {
    /// Reads the outline of `hollow`: a unit for each piece and each control point, paid before.
    pub(super) fn of(hollow: &'h Hollow<'a>, meter: &mut Meter<'_>) -> Result<Self, LocalError> {
        let outline = hollow.outline;
        let n = Vec3::from_array(outline.normal);
        let c = Point3::from_array(outline.centre);
        let (mut on, mut from) = (BTreeMap::new(), BTreeSet::new());
        let mut reach = [f64::INFINITY, 0.0];
        let mut space: Option<Extent3d> = None;
        // the polygon's first point and step, and the last of each so far
        let (mut first, mut last): ([Option<Vec3>; 2], [Option<Vec3>; 2]) = ([None; 2], [None; 2]);
        let mut convex = true;
        let mut turn = |to: Vec3, last: &mut [Option<Vec3>; 2], first: &mut [Option<Vec3>; 2]| {
            let step = last[0].map(|p| to - p);
            if step.is_none_or(|s| s.length() > ROUND) {
                if let (Some(a), Some(b)) = (last[1], step) {
                    convex &= a.cross(b).dot(n) >= -ROUND * a.length() * b.length();
                }
                first[0] = first[0].or(Some(to));
                first[1] = first[1].or(step);
                *last = [Some(to), step];
            }
        };
        for piece in &outline.pieces {
            meter.spend(1)?;
            on.insert(piece.edge, piece);
            from.insert(piece.from);
            for block in piece.run.points().chunks(BLOCK) {
                meter.spend(block.len())?;
                let block = || block.iter().map(|p| Point3::from_array(*p));
                for p in block() {
                    let off = (p - c).length();
                    reach = [reach[0].min(off), reach[1].max(off)];
                    turn(p - c, &mut last, &mut first);
                }
                // every section is the outline made smaller about its centroid, moved down
                let own = Extent3d::hull(block().flat_map(|p| [p, p - n * hollow.depth]));
                space = match (space, own) {
                    (Some(a), Some(b)) => Some(a.union(b)),
                    (a, b) => a.or(b),
                };
            }
        }
        // round to the first point, and on along the first step
        if let [Some(p), Some(step)] = first {
            turn(p, &mut last, &mut first);
            turn(p + step, &mut last, &mut first);
        }
        let (space, narrows) = match hollow.profile {
            Profile::Elliptical => (space, true),
            // in its ball, whose lowest point is the apex
            Profile::Spherical => {
                let ball = outline.circle_radius.and_then(|r| {
                    let big = (r * r + hollow.depth * hollow.depth) / (2.0 * hollow.depth);
                    let mid = c - n * (hollow.depth - big);
                    let out = Vec3::new(big, big, big);
                    Extent3d::hull([mid - out, mid + out])
                });
                let narrows = outline.circle_radius.is_some_and(|r| hollow.depth <= r);
                (ball, narrows)
            }
        };
        Ok(Self {
            hollow,
            on,
            from,
            reach,
            space,
            narrows,
            convex,
        })
    }

    /// The share of the meridian's parameter the strip along the outline takes: where an upright
    /// wall is [`CLEAR`] times `zone` from an elliptical cap; `None` for an outline too small for
    /// one.
    fn strip(&self, zone: f64) -> Option<f64> {
        let share = (2.0 * CLEAR * zone / self.reach[0]).sqrt();
        (share < 0.1).then_some(share)
    }

    /// Whether `wall` is one of the module notes' upright walls, which the hollow meets at the
    /// outline alone.
    fn keeps_inside(
        &self,
        wall: Face<'_>,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let n = Vec3::from_array(self.hollow.outline.normal);
        // what a lean of the wall comes to over the whole depth
        let small = WIDTH * zone / self.hollow.depth;
        if !self.narrows {
            return Ok(false);
        }
        pay_uses(wall, meter)?;
        let mut on = wall.uses().filter_map(|u| self.on.get(&u.edge().id()));
        match wall.surface() {
            Surface::Plane(p) => {
                let m = p.normal(Point2::new(0.0, 0.0)).as_vec();
                let one = on.next();
                let Some(piece) = one.filter(|_| m.dot(n).abs() <= small) else {
                    return Ok(false);
                };
                Ok(self.convex || (on.next().is_none() && Self::under(wall, piece, n, meter)?))
            }
            Surface::Cylinder(c) => {
                if c.frame().z().as_vec().cross(n).length() > small {
                    return Ok(false);
                }
                // no wider round than the edge it goes down from: its u is the arc's length, and
                // under an edge that is the whole outline it goes round once as that does
                let straight = match (on.next(), on.next()) {
                    (Some(_), None) if self.on.len() == 1 => true,
                    (Some(piece), None) => paid::uv_box(wall, &mut |n| meter.spend(n))?
                        .is_some_and(|b| b.x_interval().length() <= piece.length + ROUND),
                    _ => false,
                };
                if straight || !self.convex {
                    return Ok(straight);
                }
                self.in_circle(wall, c, meter)
            }
            Surface::Nurbs(net) => {
                let (Some(piece), None) = (on.next(), on.next()) else {
                    return Ok(false);
                };
                meter.spend(net.points().points().len())?;
                match ruled_along(net, n, small) {
                    Some(u) => Self::over(wall, piece, u, (n, zone), meter),
                    None => Ok(false),
                }
            }
            Surface::Procedural(swept) => {
                let (Some(piece), None, Definition::Extrusion(e)) =
                    (on.next(), on.next(), swept.definition())
                else {
                    return Ok(false);
                };
                let along = e.along();
                Ok(along.cross(n).length() <= small * along.length()
                    && Self::over(wall, piece, ParamAxis::U, (n, zone), meter)?)
            }
            _ => Ok(false),
        }
    }

    /// Whether `wall`, ruled along `n` and with `across` its other parameter, is no wider than its
    /// edge `piece` of the outline: seen along `n` it is one curve, and the wall's ends of it are
    /// the edge's.
    fn over(
        wall: Face<'_>,
        piece: &Piece,
        across: ParamAxis,
        (n, zone): (Vec3, f64),
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        let Some(b) = paid::uv_box(wall, &mut |n| meter.spend(n))? else {
            return Ok(false);
        };
        let (min, max) = (b.min(), b.max());
        let far = match across {
            ParamAxis::U => Point2::new(max.x, min.y),
            ParamAxis::V => Point2::new(min.x, max.y),
        };
        let ends = [piece.run.points().first(), piece.run.points().last()];
        let [Some(a), Some(b)] = ends.map(|p| p.map(|p| Point3::from_array(*p))) else {
            return Ok(false);
        };
        let [p, q] = [min, far].map(|uv| wall.surface().point(uv));
        let same = |p: Point3, q: Point3| (p - q).cross(n).length() <= WIDTH * zone;
        Ok((same(p, a) && same(q, b)) || (same(p, b) && same(q, a)))
    }

    /// Whether `wall`, flat and square to the face, is no wider than its edge `piece` of the
    /// outline, by its corners: all its edges are straight.
    fn under(
        wall: Face<'_>,
        piece: &Piece,
        n: Vec3,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        pay_uses(wall, meter)?;
        let ends = [piece.run.points().first(), piece.run.points().last()];
        let [Some(a), Some(b)] = ends.map(|p| p.map(|p| Point3::from_array(*p))) else {
            return Ok(false);
        };
        let along = (b - a) - n * (b - a).dot(n);
        let long = along.length();
        Ok(wall.uses().all(|u| {
            let e = u.edge();
            let straight = matches!(
                &e.geometry().shape,
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            let at = (e.start().point() - a).dot(along) / long;
            let to = (e.end().point() - a).dot(along) / long;
            straight && at.min(to) >= -ROUND && at.max(to) <= long + ROUND
        }))
    }

    /// Whether the whole outline is in the circle of `wall`, a cylinder on `c` square to the face:
    /// its edges on the wall lie on that circle, and the others' control polygons are in it.
    fn in_circle(
        &self,
        wall: Face<'_>,
        c: &Cylinder,
        meter: &mut Meter<'_>,
    ) -> Result<bool, LocalError> {
        pay_uses(wall, meter)?;
        let own: BTreeSet<EdgeId> = wall.uses().map(|u| u.edge().id()).collect();
        for p in &self.hollow.outline.pieces {
            meter.spend(1)?;
            if own.contains(&p.edge) {
                continue;
            }
            for block in p.run.points().chunks(BLOCK) {
                meter.spend(block.len())?;
                let inside = |p: &[f64; 3]| {
                    let at = c.frame().to_local(Point3::from_array(*p));
                    fmath::hypot(at.x, at.y) <= c.radius().mm() + ROUND
                };
                if !block.iter().all(inside) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// Pays for one walk over the uses of `f`: a unit a loop and one a use.
fn pay_uses(f: Face<'_>, meter: &mut Meter<'_>) -> Result<(), LocalError> {
    f.loops().try_for_each(|l| meter.spend(1 + l.len()))
}

/// Pays for a walk over the faces of `body` and makes it, the empty slots with it.
fn faces_of<'b>(body: &'b Brep, meter: &mut Meter<'_>) -> Result<Vec<Face<'b>>, LocalError> {
    let mut faces = Vec::new();
    for block in blocks(body.face_slots()) {
        meter.spend(block.len())?;
        faces.extend(block.filter_map(|i| body.face(FaceId::from_raw(i))));
    }
    Ok(faces)
}

/// The parameter across the rulings of `net` where it is ruled along `n`: of degree one with two
/// rows of points that lean by no more than `small`, each pair of one weight.
fn ruled_along(net: &NurbsSurface<3>, n: Vec3, small: f64) -> Option<ParamAxis> {
    let points = net.points();
    let up = |p: &[f64; 3], q: &[f64; 3]| {
        let d = Point3::from_array(*q) - Point3::from_array(*p);
        d.cross(n).length() <= small * d.length()
    };
    let level = |a: &f64, b: &f64| (a - b).abs() <= ROUND * a.abs();
    if points.nrows() == 2 && net.degree(ParamAxis::U) == 1 {
        let (a, b) = (points.row(0)?, points.row(1)?);
        let weighed = net.weights().is_none_or(|w| {
            let rows = w.row(0).zip(w.row(1));
            rows.is_some_and(|(a, b)| a.iter().zip(b).all(|(a, b)| level(a, b)))
        });
        return (weighed && a.iter().zip(b).all(|(p, q)| up(p, q))).then_some(ParamAxis::V);
    }
    if points.ncols() == 2 && net.degree(ParamAxis::V) == 1 {
        let weighed = net
            .weights()
            .is_none_or(|w| w.rows().all(|r| matches!(r, [a, b] if level(a, b))));
        let up = points.rows().all(|r| matches!(r, [p, q] if up(p, q)));
        return (weighed && up).then_some(ParamAxis::U);
    }
    None
}

/// The least gap that stays, the resolution, as the aim of a search. What a search leaves on both
/// sides of it, [`WIDTH`] of the resolution wide, is owed: the body is made. The flat floor under
/// a hollow, where a gap is most often drawn as the resolution, needs no search
/// ([`Hollow::is_over`]).
struct Least {
    /// [`SHORT`] roundings of the hollow's own size.
    size: f64,
    aim: Aim,
    /// What is proved wider than this is the resolution or more: the resolution less [`SHORT`]
    /// roundings of the hollow's own size, which no move of the body changes. A search's lower end
    /// has the rounding of the body's places taken off already.
    sure: f64,
    zone: f64,
}

impl Least {
    /// For a hollow `size` deep and wide.
    fn of(zone: f64, size: f64) -> Self {
        let size = SHORT * f64::EPSILON * size;
        let sure = zone - size.min(SHARE * zone);
        Self {
            size,
            // closer to the resolution than this a search costs far more than the answer is worth
            aim: Aim::Decide {
                allowance: sure,
                width: WIDTH * zone,
            },
            sure,
            zone,
        }
    }

    fn is_wider(&self, near: Bracket) -> bool {
        near.lower() > self.sure
    }

    /// What a depth read `off` by the rounding of its places says, `own` being the rounding of the
    /// hollow's: like that, it may be short by it, and by no more than [`SHARE`] of the resolution
    /// past it; else it is in doubt.
    fn read(&self, own: f64, off: f64) -> Reading {
        let share = SHARE * self.zone;
        if off <= ALIKE * own + share {
            // where the numbers hold no resolution any more, no less than half of it
            let short = (own + (off + self.size).min(share)).min(self.zone / 2.0);
            Reading { short, doubt: 0.0 }
        } else {
            Reading {
                short: 0.0,
                doubt: off,
            }
        }
    }

    /// What a `gap` read so says.
    fn depth(&self, gap: f64, read: Reading) -> Depth {
        if gap - read.doubt >= self.zone - read.short {
            Depth::Enough
        } else if read.doubt <= self.zone / 2.0 && gap + read.doubt >= self.zone {
            Depth::Doubt
        } else {
            Depth::Less(read.doubt)
        }
    }

    /// Whether a gap no longer than `upper`, found between `ends`, is thinner than the resolution by
    /// more than those are rounded, and than the doubt in `written`, how far off the second end may be
    /// along the way between them by how its face or edge is written; not told without the ends.
    fn is_thinner(
        &self,
        upper: f64,
        ends: Option<[Point3; 2]>,
        written: impl FnOnce(Vec3) -> f64,
    ) -> bool {
        ends.is_some_and(|[a, b]| {
            let way = (b - a).normalized();
            // two that meet have no way: every one, then
            let m = way.map_or(Vec3::new(1.0, 1.0, 1.0), |m| *m);
            let own = rounding(m, a, b);
            let off = written(m);
            // where the places are as coarse themselves, it is in `own`
            let off = if off <= SHARE * self.zone {
                off
            } else {
                self.read(own, off).doubt
            };
            upper + own.min(self.zone / 2.0) + off.min(self.zone / 2.0) < self.zone
        })
    }

    /// [`Least::is_thinner`] of two sets of faces, the second of them of `made`.
    fn are_thinner(&self, near: &BoundaryGap, made: &Brep) -> bool {
        self.is_thinner(
            near.gap.upper(),
            near.witness.map(|w| [w.a.point, w.b.point]),
            |m| (near.witness).map_or(0.0, |w| written(made, w.b.entity, m, w.b.point)),
        )
    }
}

/// What the depth of a floor, a point or a straight edge under the cap tells, the best first.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
enum Depth {
    /// It is the resolution or more below the cap.
    Enough,
    /// It is, or is not, by less than the doubt it is read with: no search reads it better, so it is
    /// owed.
    Doubt,
    /// Not told: the doubt.
    Less(f64),
}

impl Depth {
    fn min(self, other: Self) -> Self {
        if other < self { other } else { self }
    }

    fn max(self, other: Self) -> Self {
        if other > self { other } else { self }
    }
}

/// How a depth is read ([`Least::read`]).
#[derive(Clone, Copy, Debug)]
struct Reading {
    /// How much short of the resolution it may be and still be it.
    short: f64,
    /// How far off it may be either way, where that is more than the hollow's own places are.
    doubt: f64,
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
    rim: &Rim<'_, '_>,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let hollow = rim.hollow;
    let zone = body.resolution().zone().mm();
    let mut decided = true;
    for f in faces_of(body, meter)? {
        if f.id() == hollow.face {
            continue;
        }
        let own = paid::bounding_box(f, &mut |n| meter.spend(n))?;
        if let (Some(space), Some(own)) = (&rim.space, &own)
            && space.are_disjoint(own, zone)
        {
            continue;
        }
        let point = f.inner_point_by(|work| meter.pay(work))?;
        let held = match point {
            Some(p) => hollow.holds(body, p, meter)?,
            None => None,
        };
        match held {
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
    rim: &Rim<'_, '_>,
    meter: &mut Meter<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    let hollow = rim.hollow;
    let zone = made.resolution().zone().mm();
    let [_, far] = rim.reach;
    let least = Least::of(zone, hollow.depth + far);
    let mut boxes: Vec<(FaceId, Option<Extent3d>)> = Vec::with_capacity(caps.len());
    for &c in caps {
        meter.spend(1)?;
        let own = match made.face(c) {
            Some(f) => paid::bounding_box(f, &mut |n| meter.spend(n))?,
            None => None,
        };
        boxes.push((c, own));
    }
    let whole: Option<Vec<Extent3d>> = boxes.iter().map(|(_, b)| *b).collect();
    let whole = whole.and_then(|b| b.into_iter().reduce(Extent3d::union));
    let clear = |cap: &Option<Extent3d>, own: &Option<Extent3d>| matches!((cap, own), (Some(cap), Some(own)) if cap.are_disjoint(own, zone));
    let own: BTreeSet<FaceId> = caps.iter().copied().collect();
    let mut beside = BTreeSet::new();
    let mut at_outline: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut others = Vec::new();
    let mut told = true;
    for f in faces_of(made, meter)? {
        if own.contains(&f.id()) {
            continue;
        }
        let own = paid::bounding_box(f, &mut |n| meter.spend(n))?;
        if clear(&whole, &own) {
            continue;
        }
        meter.spend(boxes.len())?;
        let mut near = (boxes.iter()).filter_map(|(c, b)| (!clear(b, &own)).then_some(*c));
        pay_uses(f, meter)?;
        let at_rim = f.uses().any(|u| {
            let e = u.edge();
            rim.from.contains(&e.start().id()) || rim.from.contains(&e.end().id())
        });
        if !at_rim {
            if near.next().is_some() {
                match hollow.is_over(f, far, &least, meter)? {
                    Depth::Enough => {}
                    Depth::Doubt => told = false,
                    Depth::Less(doubt) => {
                        let on = (Entity::Face(f.id()), doubt);
                        if is_thin_at_apex(hollow, made, on, &least, meter)? {
                            return Err(DomeRefusal::HollowReaches { face: f.id() }.into());
                        }
                        others.push(f.id());
                    }
                }
            }
            continue;
        }
        let near: Vec<FaceId> = near.collect();
        // read as it was: the edge's new form gives the wall a wider box
        let inside = match body.face(f.id()) {
            Some(was) => rim.keeps_inside(was, zone, meter)?,
            None => false,
        };
        if !inside {
            beside.extend(near.iter().map(|&c| (c.min(f.id()), c.max(f.id()))));
            // what has only a corner there may touch the cap beside it in the strip
            pay_uses(f, meter)?;
            told &= near.is_empty() || f.uses().any(|u| rim.on.contains_key(&u.edge().id()));
            for c in near {
                at_outline.entry(c).or_default().push(f.id());
            }
        }
    }
    let apart = others.is_empty() || apart(made, caps, &others, &least, meter)?;
    let uncrossed = beside.is_empty() || uncrossed(made, &own, &beside, meter)?;
    let returned = returns(made, &at_outline, rim, &least, meter, cx)?;
    let free = loose([body, made], caps, rim, &least, meter)?;
    Ok(told && apart && uncrossed && returned && free)
}

/// Whether the loose edges and vertices in the material of `body`, those no face uses, are proved
/// outside the hollow and further than the resolution from the cap.
///
/// # Errors
///
/// [`DomeRefusal::HollowReachesEdge`] and [`DomeRefusal::HollowReachesVertex`] for one that is not,
/// a spent budget and the stop.
fn loose(
    [body, made]: [&Brep; 2],
    caps: &[FaceId],
    rim: &Rim<'_, '_>,
    least: &Least,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let hollow = rim.hollow;
    let mut clear = true;
    let mut shells = Vec::new();
    for block in blocks(body.shell_slots()) {
        meter.spend(block.len())?;
        shells.extend(block.filter_map(|i| body.shell(ShellId::from_raw(i))));
    }
    for shell in shells {
        if !shell.region().is_solid() {
            continue;
        }
        for edge in shell.wires() {
            meter.spend(1)?;
            let refused = || LocalError::from(DomeRefusal::HollowReachesEdge { edge: edge.id() });
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                clear = false;
                continue;
            };
            let deep = |t: f64| {
                let p = curve.point(t);
                let down = -Vec3::from_array(hollow.outline.normal);
                hollow.is_under(p, written_curve(curve, down, p), least)
            };
            if matches!(curve, Curve::Line(_)) {
                let deep = deep(interval.min()).max(deep(interval.max()));
                if !matches!(deep, Depth::Less(_)) {
                    clear &= deep == Depth::Enough;
                    continue;
                }
            }
            if is_thin_at_apex(hollow, body, (Entity::Edge(edge.id()), 0.0), least, meter)? {
                return Err(refused());
            }
            // one that starts at the outline meets the cap there, so its nearness tells nothing
            let ends = [edge.start().id(), edge.end().id()];
            if ends.iter().any(|v| rim.from.contains(v)) {
                clear = false;
                continue;
            }
            let mid = curve.point(interval.min() + interval.length() / 2.0);
            match hollow.holds(body, mid, meter)? {
                Some(true) => return Err(refused()),
                Some(false) => {}
                None => clear = false,
            }
            meter.spend(caps.len())?;
            let (budget, stop) = meter.parts();
            let near = curve_contact(curve, *interval, made, caps, &[], least.aim, budget, stop);
            let near = match near {
                Ok(near) => near,
                Err(ContactError::Short { reached, why }) => {
                    ended(why)?;
                    reached
                }
                Err(ContactError::Query(e)) => return Err(query(e)),
            };
            let ends = near.witness.map(|w| [w.on_body.point, w.on_curve]);
            let off = |m| {
                near.witness
                    .map_or(0.0, |w| written_curve(curve, m, w.on_curve))
            };
            if least.is_thinner(near.gap.upper(), ends, off) {
                return Err(refused());
            }
            clear &= least.is_wider(near.gap);
        }
        for vertex in shell.lone_vertices() {
            meter.spend(1)?;
            let p = vertex.point();
            let deep = hollow.is_under(p, 0.0, least);
            if !matches!(deep, Depth::Less(_)) {
                clear &= deep == Depth::Enough;
                continue;
            }
            meter.spend(caps.len())?;
            let (budget, stop) = meter.parts();
            let near = closest_to_point(made, caps, &[], p, budget, stop).map_err(query)?;
            let thin = near
                .as_ref()
                .is_some_and(|n| least.is_thinner(n.distance.mm(), Some([p, n.point]), |_| 0.0));
            let held = hollow.holds(body, p, meter)?;
            if held == Some(true) || thin {
                let vertex = vertex.id();
                return Err(DomeRefusal::HollowReachesVertex { vertex }.into());
            }
            clear &= held == Some(false) && near.is_some_and(|n| n.exact);
        }
    }
    Ok(clear)
}

/// Whether a search that ended for `why` may be read as far as it came: the stop and a spent budget
/// are the operation's; where the numbers tell no more, the bracket stands.
fn ended(why: Short) -> Result<(), LocalError> {
    match why {
        Short::Stopped => Err(LocalError::Stopped),
        Short::Exhausted(e) => Err(CurveError::Exhausted(e).into()),
        _ => Ok(()),
    }
}

/// How near the faces `on` of `a` come to the faces `faces` of `made`, on at most `most` of the
/// budget. `None` where that ran out with nothing found; what it had found where it had.
///
/// # Errors
///
/// The stop, and the operation's own budget where less than `most` was left of it: that is what
/// ran out, not the search's share.
fn near_on(
    most: u64,
    (a, on): (&Brep, &[FaceId]),
    (made, faces): (&Brep, &[FaceId]),
    least: &Least,
    meter: &mut Meter<'_>,
) -> Result<Option<BoundaryGap>, LocalError> {
    meter.spend(on.len() + faces.len())?;
    let (budget, stop) = meter.parts();
    let left = budget.remaining();
    let mut own = Budget::new(most.min(left));
    let near = faces_contact(a, on, made, faces, least.aim, &mut own, stop);
    budget.record(own.used());
    let whole = left >= most;
    match near {
        Ok(near) => Ok(Some(near)),
        Err(ContactError::Short {
            reached,
            why: Short::Exhausted(_),
        }) if whole => Ok(Some(reached)),
        Err(ContactError::Query(BodyqError::Exhausted { .. })) if whole => Ok(None),
        Err(
            ContactError::Short {
                why: Short::Exhausted(_),
                ..
            }
            | ContactError::Query(BodyqError::Exhausted { .. }),
        ) => Err(spent(budget)),
        Err(ContactError::Short { reached, why }) => ended(why).map(|()| Some(reached)),
        Err(ContactError::Query(e)) => Err(query(e)),
    }
}

/// Whether the faces `others` are proved no nearer to the cap than the resolution.
fn apart(
    made: &Brep,
    caps: &[FaceId],
    others: &[FaceId],
    least: &Least,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let Some(near) = near_on(MOST_APART, (made, caps), (made, others), least, meter)? else {
        return Ok(false);
    };
    if least.is_wider(near.gap) {
        return Ok(true);
    }
    if !least.are_thinner(&near, made) {
        return Ok(false);
    }
    // a witness always names one; without it any of them would be a guess, so it is owed
    face_at(made, &near, others, meter)?.map_or(Ok(false), |face| {
        Err(DomeRefusal::HollowReaches { face }.into())
    })
}

/// The face of `among`, in id order, that the second foot of `near`, a place of `made`, is or lies on.
fn face_at(
    made: &Brep,
    near: &BoundaryGap,
    among: &[FaceId],
    meter: &mut Meter<'_>,
) -> Result<Option<FaceId>, LocalError> {
    let edges: Vec<EdgeId> = match near.witness.map(|w| w.b.entity) {
        Some(Entity::Face(f)) => return Ok(Some(f)),
        Some(Entity::Edge(e)) => vec![e],
        Some(Entity::Vertex(v)) => {
            let edges = made.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
            edges.map(scx_brep::Edge::id).collect()
        }
        _ => Vec::new(),
    };
    for e in edges {
        meter.spend(1)?;
        let faces = made.edge_faces(e);
        if let Some(&f) = (faces.iter()).find(|f| among.binary_search(f).is_ok()) {
            return Ok(Some(f));
        }
    }
    Ok(None)
}

/// Whether the faces at the outline are proved further than the resolution from the cap past its
/// strip along the outline: `walls` has those that come near it by the cap face they come near.
///
/// # Errors
///
/// [`DomeRefusal::HollowReaches`] for a wall within the resolution of the cap further than
/// [`PAST`] strips from the outline, and the stop. A search that runs out of its share of the
/// budget leaves the question open.
fn returns(
    made: &Brep,
    walls: &BTreeMap<FaceId, Vec<FaceId>>,
    rim: &Rim<'_, '_>,
    least: &Least,
    meter: &mut Meter<'_>,
    cx: &mut Cx<'_>,
) -> Result<bool, LocalError> {
    if walls.is_empty() {
        return Ok(true);
    }
    let Some(strip) = rim.strip(least.zone) else {
        return Ok(false);
    };
    let mut clear = true;
    for (&cap, walls) in walls {
        for half in [[0.0, 0.5], [0.5, 1.0]] {
            let near = beyond(made, (cap, half, strip), walls, least, meter, cx)?;
            if near.is_some_and(|n| least.is_wider(n.gap)) {
                continue;
            }
            clear = false;
            let within = |n: &BoundaryGap| least.are_thinner(n, made);
            if !near.as_ref().is_some_and(within) {
                continue;
            }
            // near the outline that is the wall leaving at a small angle; is it so further on?
            let near = beyond(made, (cap, half, PAST * strip), walls, least, meter, cx)?;
            let Some(near) = near.filter(within) else {
                continue;
            };
            if let Some(face) = face_at(made, &near, walls, meter)? {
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
    least: &Least,
    meter: &mut Meter<'_>,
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
    let (budget, _) = meter.parts();
    let part = cx.metered(budget, |cx| {
        scx_make::face(&Surface::Nurbs(net), &bound, cx)
    });
    let part = match part {
        Ok(part) => part,
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(LocalError::Stopped),
        Err(e) if e.kind() == ErrorKind::Exhausted => return Err(spent(budget)),
        Err(_) => return Ok(None),
    };
    near_on(
        MOST,
        (&part.body, &[part.faces]),
        (made, walls),
        least,
        meter,
    )
}

/// `budget` ran out.
fn spent(budget: &Budget) -> LocalError {
    let limit = budget.limit();
    CurveError::Exhausted(Exhausted { limit }).into()
}

/// Whether the pairs `beside`, a cap face and a face at the outline each, are proved not to
/// cross.
fn uncrossed(
    made: &Brep,
    caps: &BTreeSet<FaceId>,
    beside: &BTreeSet<(FaceId, FaceId)>,
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let (budget, stop) = meter.parts();
    let found = scx_check::faces_cross_each(made, beside, MOST_CROSSING, budget, stop);
    let (list, open, owed) = match found {
        Ok(found) => found,
        Err(CheckError::Exhausted { .. }) => return Err(spent(budget)),
        Err(_) => return Err(LocalError::Stopped),
    };
    for f in &list {
        if let Finding::FacesCross { a, b, .. } = *f {
            let face = if caps.contains(&a) { b } else { a };
            return Err(DomeRefusal::HollowReaches { face }.into());
        }
    }
    // Any open answer is owed, of whatever kind, and a pair taken on samples too. An open touch
    // (`ShellsTouch`) isn't given here, as `faces_cross_each` doesn't ask for touches; were it
    // given, it would be what `returns` is to rule out.
    Ok(open.is_empty() && owed.is_empty())
}

/// A body query's error as the operation's.
fn query(e: BodyqError) -> LocalError {
    match e {
        BodyqError::Cancelled => LocalError::Stopped,
        BodyqError::Exhausted { limit } => CurveError::Exhausted(Exhausted { limit }).into(),
        e => LocalDefect::Query(e).into(),
    }
}
