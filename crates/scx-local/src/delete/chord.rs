// Written for solidcorex. Apache-2.0.
//! Faces the heal of a straight round never reaches (row PF7800, pin #37215): a sheet's bend has a
//! round on each side, their boxes one inside the other, and one of them is deleted.
//!
//! A cylinder round between two planes tangent to it heals to the two planes' meeting line. All
//! the heal adds lies on those two planes and on the planes its ends stand on, between the
//! round's arc and that line: outside the round's cylinder, and past the plane through its two
//! rails. So a face strictly inside the cylinder, or strictly on the near side of the rails'
//! plane, is clear of it, and so is one whose part under both planes is.
//!
//! Rounds deleted together that meet in a mitre are read one by one (row PF9433). Two that share a
//! plane heal to the planes they stand on, meeting in one corner: every point the heal adds on
//! those is past the rails of one round or the other and outside its cylinder, however far along
//! its axis. So a face clear of each round's heal is clear of the run's, though a box over the run
//! holds the middle of the plane the rounds go round, and what stands there.
//!
//! A round can also end on a cylinder that stays (an upright round of the block). What that face
//! grows by is bounded by the round's arc and by curves on the two planes. From a point between
//! them a ruling of the cylinder leads to those bounds, and neither the distance from the round's
//! axis nor that along the way out grows on it, but for what one plane's normal leans along the
//! ruling against the other's. That is bounded and taken off the clearance
//! ([`Fill::resting_on`]).
//!
//! A face is held by its box first. One whose box reaches past those bounds though the face does not
//! (a chamfer or a round at the mouth of a hole inside a plate's rounded corner) is read piece by
//! piece on the exact net of its surface, each piece held by its control points and halved until they
//! tell ([`clear_by_pieces`], row PF14096). That asks nothing of the face's kind. The deleted
//! rounds and the flats beside them may be nets too there, proved a cylinder and planes; how far they
//! may stand off those is taken off the clearance.
//!
//! Both are shown over the real extent, in intervals from the edges' evaluated points and the held
//! box on: a surface's own origin may lie far
//! from the faces, where an angle too small to see at the origin is a distance.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::bezier::patch_on;
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Definition, Plane, RecognizeKinds, Surface, recognize_kinds};

use super::held::Held;
use super::{Covered, Work, absent, covered, pay, pay_uses};
use crate::error::LocalError;

/// The analytic surfaces nets are proved to be, by face, and how far each net may stand off its own.
type Read = BTreeMap<FaceId, (Surface, f64)>;

/// The surface of the face `f` and how far the face may stand off it: as `read`, else its own.
fn surface_of<'a>(body: &'a Brep, read: &'a Read, f: FaceId) -> Option<(&'a Surface, f64)> {
    match read.get(&f) {
        Some((s, off)) => Some((s, *off)),
        None => Some((body.face(f)?.surface(), 0.0)),
    }
}

/// How far a unit direction may lean on the round's axis and still be taken to run square to it.
/// It only tells the planes beside the round from those across its ends: what the lean moves over
/// the faces' extent is in the bounds.
const SQUARE: f64 = 1e-12;

/// `p`, enclosed.
fn over(p: Point3) -> Vec3<Ivl> {
    p.to_vec().map(Ivl::from)
}

/// `scale` times `v`.
fn times(v: Vec3<Ivl>, scale: Ivl) -> Vec3<Ivl> {
    v.map(|x| x * scale)
}

/// The least interval holding all of `x`; `None` for none, or where one is not finite.
fn hull(x: impl IntoIterator<Item = Ivl>) -> Option<Ivl> {
    x.into_iter()
        .reduce(Ivl::hull)
        .filter(|all| all.is_finite())
}

/// A line, enclosed: a cylinder's axis.
struct Axis {
    origin: Vec3<Ivl>,
    along: Vec3<Ivl>,
}

impl Axis {
    fn of(c: &Cylinder) -> Self {
        Self {
            origin: over(c.frame().origin()),
            along: c.frame().z().as_vec().map(Ivl::from),
        }
    }

    /// The parameter of `p`'s foot on it.
    fn foot(&self, p: Vec3<Ivl>) -> Ivl {
        (p - self.origin).dot(self.along) / self.along.norm_squared()
    }

    fn at(&self, t: Ivl) -> Vec3<Ivl> {
        self.origin + times(self.along, t)
    }

    /// The most any of `points` lies from it.
    fn farthest(&self, points: &[Vec3<Ivl>]) -> Option<f64> {
        let off = |p: &Vec3<Ivl>| (*p - self.origin).cross(self.along).norm() / self.along.norm();
        hull(points.iter().map(off)).map(|d| d.hi)
    }
}

/// A plane beside the round.
struct Side {
    /// Its unit normal, away from the round's axis.
    normal: Vec3<Ivl>,
    /// A point of it.
    origin: Vec3<Ivl>,
}

impl Side {
    /// How far the plane lies from the point of `axis` at `t`.
    fn height(&self, axis: &Axis, t: Ivl) -> Ivl {
        (self.origin - axis.at(t)).dot(self.normal)
    }
}

/// What bounds the heal of one deleted round.
struct Fill {
    axis: Axis,
    radius: f64,
    sides: [Side; 2],
    /// Unit, the two planes' normals' sum: every point of the edge the heal makes is equally far
    /// along it, however the planes lean.
    out: Vec3<Ivl>,
    /// A point of a rail, from which distances along `out` are taken.
    from: Vec3<Ivl>,
    /// Nothing the heal adds lies less far along `out`, but for `give`.
    rails: f64,
    /// How much nearer than its bounds the heal may come on the cylinders its ends rest on.
    give: f64,
}

impl Fill {
    /// The heal's bounds where the deleted face `g` is such a round, else `None`.
    fn of(body: &Brep, g: FaceId, gone: &[FaceId], read: &Read, tol: f64) -> Option<Self> {
        let face = body.face(g)?;
        let (Surface::Cylinder(c), own) = surface_of(body, read, g)? else {
            return None;
        };
        let mut off = Ivl::from(own);
        let axis = c.frame().z().as_vec();
        let (mut beside, mut across) = (Vec::new(), Vec::new());
        let mut ends = Vec::new();
        for u in face.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let [lo, mid, hi] =
                [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
            for n in e.fins().map(|x| x.face).filter(|&n| n != g) {
                let (surface, by) = surface_of(body, read, n)?;
                let p = match surface {
                    Surface::Cylinder(_) if gone.contains(&n) => {
                        if !share_a_plane(body, g, n, gone, read)? {
                            return None;
                        }
                        across.push([lo, mid, hi]);
                        continue;
                    }
                    _ if gone.contains(&n) => return None,
                    Surface::Cylinder(end) => {
                        off = off + Ivl::from(by);
                        ends.push(end.frame().z().as_vec());
                        across.push([lo, mid, hi]);
                        continue;
                    }
                    Surface::Plane(p) => p,
                    _ => return None,
                };
                off = off + Ivl::from(by);
                if p.frame().z().as_vec().dot(axis).abs() > SQUARE {
                    across.push([lo, mid, hi]);
                } else if matches!(curve, Curve::Line(_)) {
                    beside.push((p, [lo, hi]));
                } else {
                    return None;
                }
            }
        }
        let fill = Self::between(c, &beside, &across, (Ivl::from(tol) + off).hi)?;
        ends.into_iter()
            .try_fold(fill, Self::resting_on)?
            .standing_off(off)
    }

    /// These bounds where the faces they are read from stand up to `off` in all from the surfaces read:
    /// the heal stands as far from where it was bounded. The edge it makes is where both planes are, so
    /// along `out` it is moved by that much over the length of the two normals' sum besides.
    fn standing_off(mut self, off: Ivl) -> Option<Self> {
        if off.hi > 0.0 {
            let [a, b] = &self.sides;
            let moved = off + off / (a.normal + b.normal).norm();
            self.give = (Ivl::from(self.give) + moved).hi;
        }
        self.give.is_finite().then_some(self)
    }

    /// These bounds where the round ends on a kept cylinder along `end`; `None` where neither
    /// plane's normal is seen to lean along it, as where the two axes are parallel.
    ///
    /// Let `a` and `b` be the leans of the two normals, `a` the greater. Follow the ruling
    /// against `a`: the way out, and the way from the round's axis, are sums of the two normals
    /// with no negative weight, none over one by the normals' cross product, so neither distance
    /// grows by more than that weight of what `b` has against `a`, for each step. The heal is less
    /// than two diameters thick along the first normal, which ends the walk within that over `a`.
    fn resting_on(mut self, end: Vec3) -> Option<Self> {
        let end = end.map(Ivl::from);
        let along = self.axis.along;
        let normals = self.sides.each_ref().map(|s| s.normal);
        // the way from the axis is square to it, which the normals are to `SQUARE` only
        let square = normals.map(|n| n - times(along, n.dot(along) / along.norm_squared()));
        for [m, n] in [normals, square] {
            let (a, b) = (m.dot(end), n.dot(end));
            let (a, b) = if a.mig() >= b.mig() { (a, b) } else { (b, a) };
            if a.mig() <= SQUARE {
                return None;
            }
            let opposed = if a.lo > 0.0 { -b.lo } else { b.hi };
            let weight = Ivl::from(1.0) / m.cross(n).norm();
            let walk = Ivl::from(self.radius) * Ivl::from(4.0) / Ivl::from(a.mig());
            let give = (weight * walk * Ivl::from(opposed.max(0.0))).hi;
            if !give.is_finite() {
                return None;
            }
            self.give = self.give.max(give);
        }
        Some(self)
    }

    /// The bounds of a round `c` with the planes `beside` it, each with its rail's ends, and the
    /// ends and middles of its edges `across`.
    fn between(
        c: &Cylinder,
        beside: &[(&Plane, [Point3; 2])],
        across: &[[Point3; 3]],
        tol: f64,
    ) -> Option<Self> {
        let (axis, radius) = (Axis::of(c), c.radius().mm());
        let mut sides: Vec<(&Plane, Side)> = Vec::new();
        for (p, rail) in beside {
            let [x, y] = [p.frame().x(), p.frame().y()].map(|v| v.as_vec().map(Ivl::from));
            let mut side = Side {
                normal: x.cross(y).unit()?,
                origin: over(p.frame().origin()),
            };
            let heights = rail.map(|q| side.height(&axis, axis.foot(over(q))));
            let h = hull(heights)?;
            if h.hi < 0.0 {
                side.normal = times(side.normal, Ivl::from(-1.0));
            }
            // tangent along the whole rail
            if !(h.mig() >= radius - tol && h.mag() <= radius + tol) {
                return None;
            }
            if sides.iter().all(|(q, _)| q != p) {
                sides.push((p, side));
            }
        }
        let sides: [Side; 2] = sides
            .into_iter()
            .map(|(_, s)| s)
            .collect::<Vec<_>>()
            .try_into()
            .ok()?;
        let [a, b] = &sides;
        let out = (a.normal + b.normal).unit()?;
        if (a.normal.dot(out) * Ivl::from(radius)).lo <= tol {
            return None;
        }
        let from = over(beside.first()?.1[0]);
        let along = |p: Vec3<Ivl>| (p - from).dot(out);
        let ends = hull(beside.iter().flat_map(|(_, r)| r.map(|q| along(over(q)))))?;
        // the edges' middles tell which arc the face is: the one towards that edge
        let near = across
            .iter()
            .all(|[_, mid, _]| along(over(*mid)).lo > ends.hi);
        if !near || across.is_empty() {
            return None;
        }
        // the edge `a . q = da, b . q = db`: `(a + b) . q` is `da + db` all along it
        let edge = ((a.origin - from).dot(a.normal) + (b.origin - from).dot(b.normal))
            / (a.normal + b.normal).norm();
        // The added faces lie in the hull of the round's own edges and that edge; an arc of less
        // than half a turn about `out` is nowhere less far along it than at its ends.
        let arcs = across.iter().flat_map(|[lo, _, hi]| [*lo, *hi]);
        let rails = hull(arcs.map(|q| along(over(q))).chain([ends, edge]))?.lo;
        Some(Self {
            axis,
            radius,
            sides,
            out,
            from,
            rails,
            give: 0.0,
        })
    }

    /// Whether a face on `surface`, held by the box with `corners`, is clear of the heal. Its rim
    /// stands at most `off` from the surface, which the box is grown by already.
    fn clears(&self, surface: &Surface, corners: &[Vec3<Ivl>], off: f64, tol: f64) -> bool {
        self.holds(Some(surface), corners, off, tol)
            || self.stops_short(surface, off, self.short_of(self.rails, tol))
    }

    /// Whether the hull of `points` is clear of the heal, or with `surface` what of it lies in the hull
    /// ([`Self::clears`]).
    fn holds(&self, surface: Option<&Surface>, points: &[Vec3<Ivl>], off: f64, tol: f64) -> bool {
        let near = self.short_of(self.rails, tol);
        self.inside(surface, points, off, tol) == Some(true)
            || points
                .iter()
                .all(|p| (*p - self.from).dot(self.out).hi < near)
            || self.under(points).is_some_and(|x| x < near)
    }

    /// The whole ball or torus can stop short of the rails even where
    /// its held box reaches past them. In the surface frame a point is
    /// the centre, a major circle in xy (zero for a ball), and a vector
    /// of length r. Bound the two projections separately. Using the three
    /// axes as stored also encloses any departure from a square frame.
    /// The face's rim can stand `off` the surface, so that is added.
    fn stops_short(&self, surface: &Surface, off: f64, near: f64) -> bool {
        let (f, major, r) = match surface {
            Surface::Torus(t) => (t.frame(), t.major().mm(), t.minor().mm()),
            Surface::Sphere(s) => (s.frame(), 0., s.radius().mm()),
            _ => return false,
        };
        let [x, y, z] = [f.x(), f.y(), f.z()].map(|v| v.as_vec().map(Ivl::from).dot(self.out));
        let reach = (over(f.origin()) - self.from).dot(self.out)
            + Ivl::from(major) * Vec3::new(x, y, Ivl::from(0.)).norm()
            + Ivl::from(r) * Vec3::new(x, y, z).norm()
            + Ivl::from(off);
        reach.is_finite() && reach.hi < near
    }

    /// The farthest along `out` that the part of the box with `corners` under both planes reaches.
    /// The heal lies there, so a pin that stands on one of the planes and goes on over it is read
    /// up to that plane alone.
    fn under(&self, corners: &[Vec3<Ivl>]) -> Option<f64> {
        let [a, b] = &self.sides;
        let up_to = |s: &Side| {
            let top = hull(corners.iter().map(|p| (*p - self.from).dot(s.normal)))?.hi;
            Some(top.min((s.origin - self.from).dot(s.normal).hi))
        };
        let sum = Ivl::from(up_to(a)?) + Ivl::from(up_to(b)?);
        Some((sum / (a.normal + b.normal).norm()).hi)
    }

    /// Whether it lies nearer the round's axis than anything the heal adds beside it. At the
    /// heights of the corners the heal is outside the cylinder and on the far side of what the two
    /// planes, leaning, take off it.
    fn inside(
        &self,
        surface: Option<&Surface>,
        corners: &[Vec3<Ivl>],
        off: f64,
        tol: f64,
    ) -> Option<bool> {
        let run = hull(corners.iter().map(|p| self.axis.foot(*p)))?;
        // a plane's height over the axis is linear: least at an end
        let heights = self
            .sides
            .iter()
            .flat_map(|s| [run.lo, run.hi].map(|t| s.height(&self.axis, Ivl::from(t))));
        let within = hull(heights)?.lo.min(self.radius);
        let boxed = self.axis.farthest(corners)?;
        let reach = match surface {
            // The distance from a line is convex: on the stretch of the other axis beside the
            // box it is greatest at an end, and the surface is its radius from there, the face's
            // rim `off` more.
            Some(Surface::Cylinder(c)) => {
                let other = Axis::of(c);
                let beside = hull(corners.iter().map(|p| other.foot(*p)))?;
                let ends = [beside.lo, beside.hi].map(|t| other.at(Ivl::from(t)));
                let round = Ivl::from(self.axis.farthest(&ends)?) + Ivl::from(c.radius().mm());
                let round = round + Ivl::from(off);
                boxed.min(round.hi)
            }
            _ => boxed,
        };
        Some(reach < self.short_of(within, tol))
    }

    /// `d` less what the round's end gives and `tol`, rounded down.
    fn short_of(&self, d: f64, tol: f64) -> f64 {
        (Ivl::from(d) - Ivl::from(self.give) - Ivl::from(tol)).lo
    }
}

/// Whether the deleted rounds `g` and `n` stand on one plane face that stays.
fn share_a_plane(body: &Brep, g: FaceId, n: FaceId, gone: &[FaceId], read: &Read) -> Option<bool> {
    let rails = |id: FaceId| -> Option<BTreeSet<FaceId>> {
        let face = body.face(id)?;
        let (Surface::Cylinder(c), _) = surface_of(body, read, id)? else {
            return None;
        };
        let axis = c.frame().z().as_vec();
        let beside = |f: &FaceId| {
            matches!(surface_of(body, read, *f), Some((Surface::Plane(p), _))
                if p.frame().z().as_vec().dot(axis).abs() <= SQUARE)
        };
        let all = face.uses().flat_map(|u| u.edge().fins()).map(|x| x.face);
        Some(all.filter(|f| !gone.contains(f) && beside(f)).collect())
    };
    let other = rails(n)?;
    Some(rails(g)?.iter().any(|f| other.contains(f)))
}

/// Of `near`, the faces clear of all that healing over the deleted faces `faces` adds, where each
/// of those is a straight round between planes, alone or in a mitred run (module docs); none
/// otherwise.
pub(super) fn clear_of_rounds(
    body: &Brep,
    near: &[FaceId],
    faces: &[FaceId],
    held: Held,
    zone: f64,
    tol: f64,
) -> Vec<FaceId> {
    if near.is_empty() {
        return Vec::new();
    }
    let fills: Option<Vec<Fill>> = faces
        .iter()
        .map(|&g| Fill::of(body, g, faces, &Read::new(), tol))
        .collect();
    let Some(fills) = fills else {
        return Vec::new();
    };
    let clear = |f: FaceId| {
        let face = body.face(f)?;
        let corners = held.corners_over(&held.face(face, zone)?);
        let off = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
        Some(
            fills
                .iter()
                .all(|x| x.clears(face.surface(), &corners, off, tol)),
        )
    };
    near.iter()
        .copied()
        .filter(|&f| clear(f) == Some(true))
        .collect()
}

/// Of `near`, the faces clear of all that healing over the straight rounds `faces` adds, as
/// [`clear_of_rounds`], read piece by piece (module docs); none where `faces` are not such rounds. `wide`
/// are the nets beside them as the heal runs them on.
///
/// perf: for each face a box names and no bound of its whole tells: a unit for each piece of its net and
/// each round. The walks of a rim and the scans and copies of a net before that are paid too, by the use and
/// by the control point. All of it is paid before it is read.
///
/// # Errors
///
/// Stopped or exhausted.
pub(super) fn clear_by_pieces(
    work: &mut Work<'_, '_>,
    near: &[FaceId],
    faces: &[FaceId],
    wide: &BTreeMap<FaceId, Surface>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut clear = BTreeSet::new();
    if near.is_empty() {
        return Ok(clear);
    }
    let Some(read) = read_round(work, faces, wide)? else {
        return Ok(clear);
    };
    let mut fills = Vec::new();
    for &g in faces {
        pay_fill(work, g, faces)?;
        let Some(fill) = Fill::of(work.body, g, faces, &read, work.tol) else {
            return Ok(clear);
        };
        fills.push(fill);
    }
    for &f in near {
        if pieces_clear(work, &fills, f)? {
            clear.insert(f);
        }
    }
    Ok(clear)
}

/// Pays for [`Fill::of`] of the deleted face `g`: a unit for each use of it and each of `faces` the face across
/// is looked up in, and where that is one of them, the same for the uses of both ([`share_a_plane`]).
fn pay_fill(work: &mut Work<'_, '_>, g: FaceId, faces: &[FaceId]) -> Result<(), LocalError> {
    pay(work, 1)?;
    let body = work.body;
    for u in body.face(g).into_iter().flat_map(Face::uses) {
        pay(work, faces.len())?;
        for n in u.edge().fins().map(|x| x.face) {
            if n == g || !faces.contains(&n) {
                continue;
            }
            for f in [g, n].into_iter().filter_map(|f| body.face(f)) {
                pay_uses(work, f, faces.len())?;
            }
        }
    }
    Ok(())
}

/// How often the rim of a face is walked for the parameters and the accuracies that hold it.
const WALKS: usize = 3;

/// Pays a unit for each control point of `net`, for a scan or a copy of it.
fn pay_points(work: &mut Work<'_, '_>, net: &NurbsSurface<3>) -> Result<(), LocalError> {
    pay(work, net.points().points().len())
}

/// What of its own `net` the face lies over ([`covered`]), paid for before it is read.
fn cover(
    work: &mut Work<'_, '_>,
    face: Face<'_>,
    net: &NurbsSurface<3>,
) -> Result<Option<Covered>, LocalError> {
    pay_uses(work, face, WALKS)?;
    pay_points(work, net)?;
    #[cfg(test)]
    super::tests::visits(net.points().points().len());
    Ok(covered(face, net))
}

/// The nets among the deleted faces `faces` and the faces across their edges, as the cylinders and planes
/// they are proved to be: a deleted one over its face, one that stays all over the net it is on once the
/// heal has run it on. `None` where a deleted face is neither a cylinder nor proved one, or a net beside
/// them is not read.
fn read_round(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    wide: &BTreeMap<FaceId, Surface>,
) -> Result<Option<Read>, LocalError> {
    let body = work.body;
    let mut read = Read::new();
    let mut beside = BTreeSet::new();
    for &g in faces {
        pay(work, 1)?;
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        match face.surface() {
            Surface::Cylinder(_) => {}
            Surface::Nurbs(n) => {
                let Some(c) = cover(work, face, n)? else {
                    return Ok(None);
                };
                let kinds = RecognizeKinds::Cylinder;
                let Some(x) = proved(work, face.surface(), &c.over, kinds, c.off)? else {
                    return Ok(None);
                };
                read.insert(g, x);
            }
            _ => return Ok(None),
        }
        for u in face.uses() {
            pay(work, 1)?;
            beside.extend(u.edge().fins().map(|x| x.face));
        }
    }
    for f in beside {
        pay(work, faces.len())?;
        if faces.contains(&f) {
            continue;
        }
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let Surface::Nurbs(own) = face.surface() else {
            continue;
        };
        let on = wide.get(&f).unwrap_or_else(|| face.surface());
        let Surface::Nurbs(n) = on else {
            continue;
        };
        let Some(c) = cover(work, face, own)? else {
            return Ok(None);
        };
        let Some(x) = proved(work, on, &n.domain(), RecognizeKinds::UpToCylinder, c.off)? else {
            return Ok(None);
        };
        read.insert(f, x);
    }
    Ok(Some(read))
}

/// The surface of `kinds` that `net` is proved to be over `over`, and how far off it a face `off` from the
/// net may stand.
fn proved(
    work: &mut Work<'_, '_>,
    net: &Surface,
    over: &Extent2d,
    kinds: RecognizeKinds,
    off: f64,
) -> Result<Option<(Surface, f64)>, LocalError> {
    // (it cuts a copy out of the net before it charges a unit of its own)
    if let Surface::Nurbs(n) = net {
        pay_points(work, n)?;
        #[cfg(test)]
        super::tests::visits(n.points().points().len());
    }
    let within = work.res.zone_accuracy();
    let known = recognize_kinds(net, over, within, kinds, work.budget, work.stop)?;
    Ok(known.map(|k| {
        let off = (Ivl::from(k.deviation.mm()) + Ivl::from(off)).hi;
        (k.surface, off)
    }))
}

/// Whether the face `f` is shown clear of every one of `fills`, piece by piece on the exact net of its
/// surface. A piece's control points hold it. One they do not show clear is halved both ways, until the
/// face's own point in its middle is not clear or it is no wider than the zone.
fn pieces_clear(work: &mut Work<'_, '_>, fills: &[Fill], f: FaceId) -> Result<bool, LocalError> {
    let face = work.body.face(f).ok_or_else(|| absent(f.into()))?;
    let Some((net, range, off)) = net_of(work, face)? else {
        return Ok(false);
    };
    let spans = |axis: ParamAxis, lo: f64, hi: f64| -> Vec<(usize, [f64; 2])> {
        let t = net.knots(axis);
        t.iter()
            .zip(t.iter().skip(1))
            .enumerate()
            .map(|(k, (a, b))| (k, [a.max(lo), b.min(hi)]))
            .filter(|(_, [a, b])| a < b)
            .collect()
    };
    pay(
        work,
        net.knots(ParamAxis::U).len() + net.knots(ParamAxis::V).len(),
    )?;
    let us = spans(ParamAxis::U, range.x_min(), range.x_max());
    let vs = spans(ParamAxis::V, range.y_min(), range.y_max());
    let (zone, tol) = (work.res.zone().mm(), work.tol);
    let clear = |points: &[Vec3<Ivl>]| {
        let by = (Ivl::from(tol) + Ivl::from(off)).hi;
        fills.iter().all(|x| x.holds(None, points, 0.0, by))
    };
    for &(su, u) in &us {
        for &(sv, v) in &vs {
            let mut todo = vec![(u, v)];
            while let Some(([u0, u1], [v0, v1])) = todo.pop() {
                pay(work, fills.len())?;
                let (lo, hi) = (Point2::new(u0, v0), Point2::new(u1, v1));
                let Some(held) = patch_on(&net, su, sv, lo, hi).and_then(|p| Hull::of(&p, 0.0))
                else {
                    return Ok(false);
                };
                let points: Vec<Vec3<Ivl>> = (held.points().iter())
                    .map(|&p| Vec3::from_array(p))
                    .collect();
                if clear(&points) {
                    continue;
                }
                let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
                let middle = over(face.surface().point(Point2::new(um, vm)));
                let small = (points.iter()).all(|p| (*p - middle).norm().hi <= zone);
                // (a span no number parts any more is not told either)
                let parted = u0 < um && um < u1 && v0 < vm && vm < v1;
                if small || !parted || !clear(&[middle]) {
                    return Ok(false);
                }
                for u in [[u0, um], [um, u1]] {
                    todo.extend([[v0, vm], [vm, v1]].map(|v| (u, v)));
                }
            }
        }
    }
    Ok(!us.is_empty() && !vs.is_empty())
}

/// The control points of a turn's net where it is built over the quarters a box meets: no more than two
/// turns' ([`Surface::to_nurbs`]).
const ROUND: usize = 17;

/// The most control points of the net a surface that is none is turned into
/// over at most one turn, known without making it: the net a procedural surface stores, or the one built
/// anew where the box leaves that one's parameters. 0 for an analytic kind, whose net has a few whatever it
/// is.
fn most_points(s: &Surface) -> usize {
    let Surface::Procedural(p) = s else {
        return 0;
    };
    let anew = match p.definition() {
        // (a conic generator is built over its own quarters too)
        Definition::Revolution(r) => r.generator_points().max(ROUND).saturating_mul(ROUND),
        Definition::Extrusion(_) => 2 * ROUND,
        _ => 0,
    };
    anew.max(p.net().points().points().len())
}

/// The exact net of the surface of `face`, the parameters that hold the face, and how far the face and
/// its rim may stand off it there. `None` where the surface has none or the parameters are not bounded.
/// Paid for before it is read.
fn net_of(
    work: &mut Work<'_, '_>,
    face: Face<'_>,
) -> Result<Option<(NurbsSurface<3>, Extent2d, f64)>, LocalError> {
    let held = if let Surface::Nurbs(n) = face.surface() {
        let held = cover(work, face, n)?.map(|c| (c.over, c.off));
        pay_points(work, n)?;
        #[cfg(test)]
        super::tests::visits(n.points().points().len());
        held
    } else {
        pay_uses(work, face, WALKS)?;
        let over = face.uv_cover();
        let most = most_points(face.surface());
        pay(work, most)?;
        #[cfg(test)]
        super::tests::visits(most);
        over.map(|o| (crate::blend::one_turn(face.surface(), o), 0.0))
    };
    let Some((over, off)) = held else {
        return Ok(None);
    };
    let Ok(net) = face.surface().to_nurbs(&over) else {
        return Ok(None);
    };
    let rim = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
    let over = over.intersect(net.domain());
    Ok(over.map(|o| (net, o, (Ivl::from(rim) + Ivl::from(off)).hi)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    use super::*;

    const TOL: f64 = 1e-7;
    /// Where the far frames have their origin.
    const FAR: f64 = -7.5e8;

    fn frame(origin: [f64; 3], z: [f64; 3], x: Vec3) -> Frame {
        Frame::new(origin.into(), z.into(), x).unwrap()
    }

    fn cylinder(origin: [f64; 3], z: [f64; 3], r: f64) -> Cylinder {
        Cylinder::new(
            frame(origin, z, Vec3::X),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap()
    }

    /// The quarter of a cylinder of 10 about Z, from -1 to 1, between `x` and `y = 10`.
    fn quarter(x: &Plane) -> Option<Fill> {
        let y = Plane::new(frame([0.0, 10.0, 0.0], [0.0, 1.0, 0.0], Vec3::X));
        let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
        let rails = [
            (x, [at(10.0, 0.0, -1.0), at(10.0, 0.0, 1.0)]),
            (&y, [at(0.0, 10.0, -1.0), at(0.0, 10.0, 1.0)]),
        ];
        let half = 50.0_f64.sqrt();
        let arc = |z: f64| [at(10.0, 0.0, z), at(half, half, z), at(0.0, 10.0, z)];
        Fill::between(
            &cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0),
            &rails,
            &[arc(-1.0), arc(1.0)],
            TOL,
        )
    }

    fn upright() -> Plane {
        Plane::new(frame([10.0, 0.0, 0.0], [1.0, 0.0, 0.0], Vec3::Y))
    }

    #[test]
    fn only_a_strict_gap_past_tolerance_clears_the_rails() {
        use scx_surface::{Sphere, Torus};

        let fill = quarter(&upright()).unwrap();
        let near = fill.short_of(fill.rails, TOL);
        // The chord x + y = 10 is sqrt(50) from the origin. Both
        // equators reach that far at contact.
        let at = frame([0.; 3], [0., 0., 1.], Vec3::X);
        let mm = Length::from_mm;
        for (gap, clear) in [
            (3. * TOL, true),
            (0.5 * TOL, false),
            (0., false),
            (-TOL, false),
        ] {
            let r = 50.0_f64.sqrt() - gap;
            let ball = Sphere::new(at, mm(r), Sense::Forward).unwrap();
            let ring = Torus::new(at, mm(r - 1.), mm(1.), Sense::Reversed).unwrap();
            assert_eq!(fill.stops_short(&Surface::Sphere(ball), 0., near), clear);
            assert_eq!(fill.stops_short(&Surface::Torus(ring), 0., near), clear);
        }
    }

    /// A face's rim may be recorded as standing off its surface. The box is grown by that, and so
    /// are the ball's, the ring's and the cylinder's own bounds.
    #[test]
    fn a_rim_off_its_surface_takes_that_off_the_gap() {
        use scx_surface::{Sphere, Torus};

        let fill = quarter(&upright()).unwrap();
        let mm = Length::from_mm;
        let at = frame([0.; 3], [0., 0., 1.], Vec3::X);
        // 0.01 short of the rails' plane
        let r = 50.0_f64.sqrt() - 0.01;
        let ball = Surface::Sphere(Sphere::new(at, mm(r), Sense::Forward).unwrap());
        let ring = Surface::Torus(Torus::new(at, mm(r - 1.), mm(1.), Sense::Forward).unwrap());
        // 0.01 inside the round, in a box that reaches out of it
        let bar = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 9.99));
        let round = corners([-9.99, -9.99, -1.], [9.99, 9.99, 1.]);
        for s in [ball, ring, bar] {
            assert!(fill.clears(&s, &round, 0.009, TOL), "{s:?}");
            assert!(!fill.clears(&s, &round, 0.011, TOL), "{s:?}");
        }
    }

    /// No point of the surface lies past the bound, and the bound is the farthest one's, whatever
    /// the frame: tilted, turned, mirrored, axes a few roundings from square, origin far off.
    #[test]
    fn the_bound_is_the_farthest_point_of_a_ball_or_a_ring() {
        use scx_num::vector2d::Point2;
        use scx_surface::{Sphere, Torus};

        let fill = quarter(&upright()).unwrap();
        let mm = Length::from_mm;
        let way = fill.out.map(Ivl::mid);
        let from = fill.from.map(Ivl::mid);
        let skewed = Frame::from_axes(
            Point3::new(1., 2., 3.),
            Vec3::new(1., 0., 8. * f64::EPSILON),
            Vec3::Z,
        )
        .unwrap();
        let mut frames = vec![skewed, frame([FAR, 0., 0.], [0.3, -0.2, 0.9], Vec3::Y)];
        for z in [
            [0., 0., 1.],
            [1., 1., 0.],
            [-1., 1., 0.],
            [0.3, -0.2, 0.9],
            [-0.7, 0.1, -0.4],
        ] {
            for x in [Vec3::new(0.1, 0.9, 0.5), Vec3::new(-0.8, 0.3, 0.2)] {
                frames.push(frame([3., -40., 8.], z, x));
            }
        }
        for at in frames {
            let far = at.origin().to_vec().length();
            let room = 1e-9 + 8. * f64::EPSILON * far;
            for (major, minor) in [(7., 2.), (3., 2.999), (100., 0.01), (0., 5.)] {
                for sense in [Sense::Forward, Sense::Reversed] {
                    let (surface, point): (Surface, Box<dyn Fn(Point2) -> Point3>) = if major > 0. {
                        let t = Torus::new(at, mm(major), mm(minor), sense).unwrap();
                        (Surface::Torus(t), Box::new(move |uv| t.point(uv)))
                    } else {
                        let s = Sphere::new(at, mm(minor), sense).unwrap();
                        (Surface::Sphere(s), Box::new(move |uv| s.point(uv)))
                    };
                    let n = 256;
                    let mut top = f64::NEG_INFINITY;
                    for i in 0..n {
                        for j in 0..=n {
                            let of = |k: i32| f64::from(k) / f64::from(n);
                            let p = point(Point2::new(of(i), of(j))).to_vec();
                            top = top.max((p - from).dot(way));
                        }
                    }
                    assert!(!fill.stops_short(&surface, 0., top - room), "{surface:?}");
                    // the grid misses the farthest point by at most half a step each way
                    let step = core::f64::consts::PI / f64::from(n);
                    let missed = (major + 2. * minor) * step * step + room;
                    assert!(fill.stops_short(&surface, 0., top + missed), "{surface:?}");
                    assert!(!fill.stops_short(&surface, 0., f64::NAN));
                }
            }
        }
    }

    /// The corners of the box from `lo` to `hi`.
    fn corners(lo: [f64; 3], hi: [f64; 3]) -> Vec<Vec3<Ivl>> {
        (0..8)
            .map(|k| {
                let pick = |i: usize| if k >> i & 1 == 0 { lo[i] } else { hi[i] };
                over(Point3::new(pick(0), pick(1), pick(2)))
            })
            .collect()
    }

    /// Beside a round of 10, a patch of a cylinder whose axis leans 8e-13 on the round's and
    /// passes 0.0006 from it there. Of radius 9.9999 the patch crosses the plane `x = 10` the round
    /// heals to, of 9.99 it stays inside the round; either way whether its frame's origin is
    /// beside the patch or 7.5e8 down the axis, where the two axes meet.
    #[test]
    fn a_leaning_cylinder_is_read_beside_the_patch_wherever_its_origin_is() {
        let fill = quarter(&upright()).unwrap();
        let lean = [8e-13, 0.0, 1.0];
        for (r, clear) in [(9.9999, false), (9.99, true)] {
            let [a, b] = [0.008_f64, 0.012].map(|t| (6e-4 + r * fmath::cos(t), r * fmath::sin(t)));
            assert_eq!(
                a.0 > 10.0,
                !clear,
                "the patch crosses the plane or it does not"
            );
            let patch = corners([b.0, a.1, -0.5], [a.0, b.1, 0.5]);
            for origin in [[0.0, 0.0, FAR], [6e-4, 0.0, 0.0]] {
                let other = Surface::Cylinder(cylinder(origin, lean, r));
                assert_eq!(
                    fill.clears(&other, &patch, 0., TOL),
                    clear,
                    "{r} from {origin:?}"
                );
            }
        }
    }

    /// A plane leaning 8e-13 that touches the round at its own far origin is 0.0006 inside it at
    /// the round: no such round, nor with the same plane's origin beside it. One that touches it
    /// at the round is, from either origin, and a face inside is clear.
    #[test]
    fn a_leaning_plane_is_read_at_the_round_wherever_its_origin_is() {
        let normal = [1.0, 0.0, 8e-13];
        let plane = |x: f64, z: f64| Plane::new(frame([x, 0.0, z], normal, Vec3::Y));
        for (x, z) in [(10.0, FAR), (10.0 - 6e-4, 0.0)] {
            assert!(quarter(&plane(x, z)).is_none(), "{x} at {z}");
        }
        let inner = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 9.0));
        let patch = corners([6.0, 6.0, -0.5], [6.5, 6.5, 0.5]);
        assert!(
            quarter(&plane(10.0, 0.0))
                .unwrap()
                .clears(&inner, &patch, 0., TOL)
        );
        // from afar the rounding of its origin may leave the round to the other checks
        if let Some(fill) = quarter(&plane(10.0 + 6e-4, FAR)) {
            assert!(fill.clears(&inner, &patch, 0., TOL));
        }
    }

    /// A round that ends on a kept cylinder, along either sense of its axis: read where the axis
    /// is square to one of the planes' normals, to rounding too: a lean of -1e-16 can admit a normal
    /// between the two, and is read, with room to spare. Not where one normal leans against the
    /// other by more than the room allows, however little both lean, nor along the round's own axis.
    #[test]
    fn a_cylinder_the_round_ends_on_has_no_normal_between_the_planes() {
        let inner = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 9.0));
        let patch = corners([6.0, 6.0, -0.5], [6.5, 6.5, 0.5]);
        for (end, clear) in [
            ([1.0, 0.0, 0.0], true),
            ([0.0, 1.0, 0.0], true),
            ([1.0, 1.0, 0.0], true),
            ([1.0, -1e-16, 0.0], true),
            ([1.5e-12, 0.75e-12, 1.0], true),
            ([1.5e-12, -0.75e-12, 1.0], false),
            ([-0.75e-12, 1.5e-12, 1.0], false),
            ([1.0, -1.0, 0.0], false),
            ([0.0, 0.0, 1.0], false),
        ] {
            for sense in [1.0, -1.0] {
                let way = Vec3::from(end.map(|x| sense * x));
                let fill = quarter(&upright()).unwrap().resting_on(way);
                assert_eq!(
                    fill.is_some_and(|f| f.clears(&inner, &patch, 0., TOL)),
                    clear,
                    "{way:?}"
                );
            }
        }
    }

    /// What the end leans is taken off the clearance: a cylinder 1e-5 thinner than the round is
    /// clear of it where the end is square, and not where one normal leans 1e-6 against the other.
    #[test]
    fn what_the_end_leans_is_taken_off_the_clearance() {
        let inner = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0 - 1e-5));
        let face = corners([9.0, 0.0, 0.0], [10.0, 4.0, 1.0]);
        for (lean, clear) in [(0.0, true), (1e-6, true), (-1e-6, false)] {
            let fill = quarter(&upright()).unwrap();
            let fill = fill.resting_on(Vec3::new(1.0, lean, 0.0)).unwrap();
            assert_eq!(fill.clears(&inner, &face, 0., TOL), clear, "{lean}");
        }
    }

    /// The plane touches the round and leans 9e-13 into it: 1e6 up it has taken 9e-7 off the
    /// round, and a cylinder 5e-7 thinner than the round, clear of it beside the round, is not
    /// there.
    #[test]
    fn what_a_leaning_plane_takes_off_the_round_counts_over_the_face_s_extent() {
        let leaning = Plane::new(frame([10.0, 0.0, 0.0], [1.0, 0.0, 9e-13], Vec3::Y));
        let fill = quarter(&leaning).unwrap();
        let inner = Surface::Cylinder(cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0 - 5e-7));
        for (up, clear) in [(1.0, true), (1e6, false)] {
            let face = corners([9.0, 0.0, 0.0], [10.0, 4.0, up]);
            assert_eq!(fill.clears(&inner, &face, 0., TOL), clear, "{up} up");
        }
    }
}
