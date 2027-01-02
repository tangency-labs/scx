// Written for solidcorex. Apache-2.0.
//! The dome or the tip of a pin deleted: the pin ends flat where the deleted faces met it
//! (the pin's `heal_by_flat_cap` over `solidcore-local/src/flat_cap.rs`, row `PF14092`).
//!
//! A cylinder runs on without end past the dome on it, so the neighbours close nothing. Where the
//! deleted faces stand on one closed rim in a plane, they are cut off there: the rim keeps its edges
//! and takes a flat face ([`Rebuild::PlanarCap`]). Asked only once the neighbours are refused, as the
//! pin asks: a cone that narrows still runs on to its point, and a flat rim round the dome still
//! covers it.
//!
//! Not cut off, each keeping the refusal it had:
//!
//! - a deleted face in the rim's plane: the flat top of a pin would come back as it was;
//! - a kept face beside the rim in that plane, which the flat would only run on;
//! - deleted faces on both sides of the plane;
//! - a hollow: the round end of a blind hole. The flat would fill it and not cut anything off.
//!
//! - a kept face that the flat is not shown to clear: the round end of a blind bore that comes up
//!   from below to the flat, or anything kept in the part that is cut off ([`Cut::clears`]).
//!
//! Which picks the rule is for is read at the corners and at a few points inside each face
//! ([`FaceRecord::inner_uvs_by`](scx_brep::FaceRecord::inner_uvs_by)); the pin reads the corners and
//! one point. That is no part of the closed body, whose flat lies in a plane proved to hold the rim.
//!
//! **Clearance.** The gate every cap passes takes an overlap of a few zones for a touch, as two faces
//! that end on each other have one. Here the flat is new inside the material, where such an overlap is
//! a crossing. So once it is built, every other face of the result, of any lump or void, is shown by
//! enclosures to keep the resolution from it. Exactly the resolution stays (D190), and what is thinner
//! by more than the rounding of its coordinates is refused. A face that ends on the flat is shown to
//! stay on one side of it and to meet it at the rim only ([`one_side`](super::one_side)).
//!
//! The pin cuts with a box over the rim, so it refuses where the deleted faces reach more than a
//! hundredth of the rim past it. Nothing is cut here, so a ball wider than its pin goes too. And it
//! takes one rim; here each of several picked domes has its own.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, EdgeUse, Face, FaceId};
use scx_curve::CurveError;
use scx_curve::plane_of::{PlaneOf, plane_of};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

use super::held::spacing;
use super::{
    Bound, DeleteUnsupported, Deleted, Distances, Facing, Flats, Held, Rebuild, Work, bound_use,
    bounds, counted, cycles, delete_facing, edges_box, face_points, gap_face, interrupted,
    misses_boxes, net_apart, nth, one_side::OneSide, pieces, planning, ruled, underside,
};
use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::replace::absent;

/// The share of the resolution that the rounding of a gap may be for the gap to be told from a thinner one.
const TOLD: f64 = 1.0 / 1024.0;

/// One closed rim some of the picks stand on, and the way from it to them.
struct Rim {
    /// An edge of it.
    edge: EdgeId,
    /// The deleted faces that stand on it.
    on: Vec<FaceId>,
    /// The unit normal of its plane toward them.
    toward: Vec3,
}

/// `body` less `faces`, whose deletion was `refused`: where what is refused is a dome or a tip that
/// stands on one closed rim in a plane, it is cut off there and the rim takes a flat face (module
/// docs). Of several groups of picks that meet nowhere, each is closed by its neighbours where they
/// close it and cut off flat where they don't.
///
/// It goes on with what is left of the operation's grant since the scratch had `charged` and
/// `unreported` units ([`Cx::left_since`]), and the report's work is that of both attempts.
///
/// For a person's picks, after every other closure: an operation built on a deletion reads its
/// refusal instead. The result owes [`Owed::PinRetry`], as the pin asks this after its own refusal.
///
/// # Errors
///
/// `refused` itself where no such rim is there or the flat does not fit;
/// [`LocalError::Stopped`], a spent budget or a defect of this closure as it is.
pub fn delete_cut_flat(
    body: &Brep,
    faces: &[FaceId],
    refused: LocalError,
    (charged, unreported): (u64, u64),
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let of_the_gap = match &refused {
        // an end of a chamfer that is not shown to close stays, whatever closure is found
        LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::BevelEndStays {
            ..
        })) => false,
        LocalError::Unsupported(LocalCause::Delete(_))
        | LocalError::Refused(LocalRefusal::Delete(_)) => true,
        _ => false,
    };
    if !of_the_gap {
        return Err(refused);
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget = (cx.left_since(charged, unreported)).map_err(CurveError::Exhausted)?;
    let found = match counted(&mut budget, cx, |b, stop| rims(body, faces, b, stop)) {
        Ok(found) => found,
        Err(e) if e.refused() => return Err(refused),
        Err(e) => return Err(e),
    };
    let Some((mut found, groups)) = found else {
        return Err(refused);
    };
    let mark = cx.scratch.owed_mark();
    if groups > 1 {
        // `refused` tells of one group at the most, so each is asked on its own.
        // perf: one deletion more for each of them.
        let mut open = Vec::with_capacity(found.len());
        for rim in found {
            let tried = heal(body, &rim.on, &[], &mut budget, cx);
            cx.scratch.take_owed(mark);
            match tried {
                Ok(_) => {}
                Err(e) if e.refused() => open.push(rim),
                Err(e) => return Err(e),
            }
        }
        found = open;
    }
    if found.is_empty() {
        return Err(refused);
    }
    let caps: Vec<(EdgeId, Rebuild)> = (found.iter())
        .map(|r| (r.edge, Rebuild::PlanarCap))
        .collect();
    let mut done = match heal(body, faces, &caps, &mut budget, cx) {
        Ok(done) => done,
        Err(e) if e.refused() => {
            cx.scratch.take_owed(mark);
            return Err(refused);
        }
        Err(e) => return Err(e),
    };
    let cut = counted(&mut budget, cx, |b, stop| {
        cut_off(body, &done, &found, b, stop)
    });
    let cut = match cut {
        Err(e) if e.refused() => false,
        cut => cut?,
    };
    if !cut {
        cx.scratch.take_owed(mark);
        return Err(refused);
    }
    // retry: the pin's flat cap after its other heals refused (RD116)
    cx.scratch.owe(Owed::PinRetry, None);
    done.report.work = budget.used();
    done.settle(cx.scratch, mark);
    Ok(done)
}

/// Whether the flat on every one of `rims` looks toward the faces that stood there, so that they were
/// cut off and no hollow was filled, and clears every other face of the result ([`Cut::clears`]).
// perf: each flat reads every face of the result.
fn cut_off(
    body: &Brep,
    done: &Done<Deleted>,
    rims: &[Rim],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let kept = done.changes.edges.kept_index(|n| pay(budget, stop, n))?;
    for rim in rims {
        pay(budget, stop, 1)?;
        // where a seam of the deleted faces cut the rim, its pieces are one edge now
        let flat = (kept.of(rim.edge))
            .filter_map(|e| done.body.edge(e))
            .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
            .find(|&f| body.face(f).is_none());
        let Some(flat) = flat.and_then(|f| done.body.face(f)) else {
            return Ok(false);
        };
        let up = match underside::outward(&done.body, flat.id()) {
            Some((_, n)) if n.dot(rim.toward) > 0.0 => n,
            _ => return Ok(false),
        };
        if !Cut::new(body, flat, rim, up, budget, stop)?.clears(&done.body, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A flat of the result with what was cut off on it.
struct Cut<'a> {
    flat: Face<'a>,
    /// Its normal, out of the material.
    up: Vec3,
    /// Its sides.
    sides: Vec<EdgeUse>,
    /// The deleted faces that stood on it.
    off: Vec<Face<'a>>,
    /// A corner of it, which every frame it is read in is about.
    from: Point3,
}

impl<'a> Cut<'a> {
    fn new(
        was: &'a Brep,
        flat: Face<'a>,
        rim: &Rim,
        up: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, LocalError> {
        let mut sides = Vec::new();
        for u in flat.uses() {
            pay(budget, stop, 1)?;
            sides.push(u.record().clone());
        }
        let from = (flat.uses().next()).ok_or(LocalDefect::Boundary)?;
        let from = from.start().point();
        let mut off = Vec::with_capacity(rim.on.len());
        for &f in &rim.on {
            pay(budget, stop, 1)?;
            off.push(was.face(f).ok_or_else(|| absent(f.into()))?);
        }
        Ok(Self {
            flat,
            up,
            sides,
            off,
            from,
        })
    }

    /// Whether every other face of `body`, the result, is shown to keep the resolution or more from
    /// the flat and from what was cut off: nothing kept may stand in there either, where no
    /// material is left round it. Shown where a face
    ///
    /// - lies wholly below the flat's plane;
    /// - or is parted from the flat and the deleted faces by a box, along the flat's own axes or along
    ///   the line to the face;
    /// - or lies on a plane, cylinder, sphere or net that misses that box.
    ///
    /// The faces at the rim touch it, so they are asked something else ([`Self::meets_at_rim`]).
    fn clears(&self, body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<bool, LocalError> {
        let res = body.resolution();
        let mut work = planning(
            body,
            (res, res.xsect().mm()),
            budget,
            stop,
            Distances::Shorter,
        );
        let work = &mut work;
        let (mut beside, mut at_rim) = (BTreeSet::new(), BTreeSet::new());
        for u in self.flat.uses() {
            interrupted::pay(work)?;
            beside.extend(u.edge().fins().map(|fin| fin.face));
            for e in u.start().edges() {
                interrupted::pay(work)?;
                at_rim.extend(e.fins().map(|fin| fin.face));
            }
        }
        beside.remove(&self.flat.id());
        let [_, x, y] =
            (self.up.make_unit_ortho_vectors(None)).map_err(|_| LocalDefect::Boundary)?;
        let held = Held::about(self.from, [x.as_vec(), y.as_vec(), self.up]);
        let (flat, whole) = self.boxes(held, work)?;
        let Surface::Plane(plane) = self.flat.surface() else {
            return Ok(false);
        };
        let level = held.point(plane.frame().origin()).z;
        for f in body.faces().filter(|f| f.id() != self.flat.id()) {
            interrupted::pay_box(work, f.id())?;
            let own = tight(body, held, f)?;
            if at_rim.contains(&f.id()) {
                let next = beside.contains(&f.id());
                // a face that has a corner of the rim only, and lies past an upright plane there
                if !next && self.past_corner(f, held, (&own, &whole), work)? {
                    continue;
                }
                let alone = next && beside.len() == 1;
                if !self.meets_at_rim(f, (held, &own, &flat), alone, work)? {
                    return Ok(false);
                }
                continue;
            }
            let need = |h: Held, a: &Extent3d, b: &Extent3d| least(res.zone().mm(), h, f, a, b);
            let by = need(held, &own, &whole);
            if own.max().z < level - by.z || parted(&own, &whole, by) {
                continue;
            }
            // toward the face, as two round pins stand apart along the line between them
            if let Some(held) = self.toward(held, &own, &whole) {
                interrupted::pay_box(work, f.id())?;
                let (_, whole) = self.boxes(held, work)?;
                let own = tight(body, held, f)?;
                if parted(&own, &whole, need(held, &own, &whole)) {
                    continue;
                }
            }
            work.held = held;
            // these tell no one axis, so the one with the least taken off counts
            let by = by.x.max(by.y).max(by.z);
            if !misses_boxes(f.surface(), held, &[whole], by)
                && !net_apart(work, f.id(), &[whole], by)?
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The frame along the line from the middle of `whole` to that of `own`, two boxes of `held`, and
    /// along the flat; `None` where the one stands over the other.
    fn toward(&self, held: Held, own: &Extent3d, whole: &Extent3d) -> Option<Held> {
        let way = held.world(own.mid()) - held.world(whole.mid());
        let x = (way - self.up * way.dot(self.up)).normalized()?.as_vec();
        Some(Held::about(self.from, [x, self.up.cross(x), self.up]))
    }

    /// Whether `f`, which has a corner of the rim and no edge of it, lies past an upright plane that
    /// the flat and what was cut off do not pass: two pins that touch along a line. `own` and `whole`
    /// are the boxes of `f` and of those in the frame `held`.
    fn past_corner(
        &self,
        f: Face<'_>,
        held: Held,
        (own, whole): (&Extent3d, &Extent3d),
        work: &mut Work<'_, '_>,
    ) -> Result<bool, LocalError> {
        let Some(held) = self.toward(held, own, whole) else {
            return Ok(false);
        };
        interrupted::pay_face(work, f)?;
        let (_, whole) = self.boxes(held, work)?;
        let own = tight(work.body, held, f)?;
        let [slack, ..] = held.slack(reach(&own, &whole), stored(held, f, &own));
        Ok(own.min().x >= whole.max().x - slack)
    }

    /// Whether face `f`, which touches the rim, meets the flat nowhere else, `own` and `flat` the two
    /// boxes in the frame `held`. A cylinder, a cone's nappe and a sphere meet a plane in one curve at
    /// most, which is the rim where the face is the only one beside it (`alone`). Any other face is
    /// shown to stay on one side of the flat and to touch it at the rim only ([`OneSide`]), whatever
    /// its kind, or it is a plane with all of the flat on one side of it.
    fn meets_at_rim(
        &self,
        f: Face<'_>,
        (held, own, flat): (Held, &Extent3d, &Extent3d),
        alone: bool,
        work: &mut Work<'_, '_>,
    ) -> Result<bool, LocalError> {
        let one = matches!(
            f.surface(),
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
        );
        if alone && one {
            return Ok(true);
        }
        let over = own.max().z - flat.max().z > flat.min().z - own.min().z;
        let side = OneSide {
            flat: self.flat,
            up: if over { -self.up } else { self.up },
            held,
            need: least(work.res.zone().mm(), held, f, own, flat).z,
        };
        if side.holds(f, work)? {
            return Ok(true);
        }
        let Surface::Plane(p) = f.surface() else {
            return Ok(false);
        };
        let m = p.frame().z().as_vec();
        let along = (self.up - m * self.up.dot(m)).normalized();
        let Some(y) = along.map(UnitVec3::as_vec) else {
            return Ok(false);
        };
        let held = Held::about(self.from, [m, y, m.cross(y)]);
        self.pay(work)?;
        let flat = edges_box(work.body, held, &self.sides)?;
        let [mut slack, ..] = held.slack(reach(&flat, &flat), spacing(p.frame().origin().to_vec()));
        for u in &self.sides {
            interrupted::pay(work)?;
            let e = work
                .body
                .edge(u.edge)
                .ok_or_else(|| absent(u.edge.into()))?;
            slack = slack
                .max(2.0 * e.accuracy().map_or(0.0, |a| a.acc.length().mm()))
                .max(2.0 * u.bound.as_deref().map_or(0.0, |a| a.acc.length().mm()));
        }
        let at = held.point(p.frame().origin()).x;
        Ok(flat.min().x >= at - slack || flat.max().x <= at + slack)
    }

    /// The box of the flat in the frame `held`, and that of the flat and what was cut off on it.
    fn boxes(
        &self,
        held: Held,
        work: &mut Work<'_, '_>,
    ) -> Result<(Extent3d, Extent3d), LocalError> {
        self.pay(work)?;
        // a flat lies in the hull of its sides
        let flat = edges_box(work.body, held, &self.sides)?;
        let mut whole = flat;
        for &f in &self.off {
            interrupted::pay_face(work, f)?;
            whole = whole.union(face_box(held, f)?);
        }
        Ok((flat, whole))
    }

    /// Pays for one reading of the flat's sides.
    fn pay(&self, work: &mut Work<'_, '_>) -> Result<(), LocalError> {
        interrupted::pay_face(work, self.flat)
    }
}

/// The box of `f` in the frame `held`, with no zone round it: it is asked how far the face is.
fn tight(body: &Brep, held: Held, f: Face<'_>) -> Result<Extent3d, LocalError> {
    let own = face_box(held, f)?;
    if !ruled(f.surface()) {
        return Ok(own);
    }
    let uses: Vec<EdgeUse> = f.uses().map(|u| u.record().clone()).collect();
    let edges = edges_box(body, held, &uses)?;
    Ok(edges.intersect(own).unwrap_or(own))
}

/// The box of `f` in the frame `held`, a ball's no wider than the whole ball's: in a turned frame the
/// box of its part is up to a quarter wider.
fn face_box(held: Held, f: Face<'_>) -> Result<Extent3d, LocalError> {
    let own = held.face(f, 0.0).ok_or(LocalDefect::NoBox)?;
    let Surface::Sphere(s) = f.surface() else {
        return Ok(own);
    };
    let reach = s.radius().mm() + f.accuracy().map_or(0.0, |a| a.length().mm());
    let whole = (held.hull([s.frame().origin()])).and_then(|c| c.expanded(reach));
    Ok(whole.and_then(|w| w.intersect(own)).unwrap_or(own))
}

/// What the box `a` of `f` and the box `b`, both of the frame `held`, stand apart by at least along each axis where what
/// they hold is `zone` apart there: less by the rounding of the numbers that axis is read from
/// ([`Held::slack`]), some 1e-13 mm on a part of a few centimetres. Where that rounding is no small part
/// of the resolution the gap is not told from a thinner one, and the rounding is asked on top.
fn least(zone: f64, held: Held, f: Face<'_>, a: &Extent3d, b: &Extent3d) -> Vec3 {
    let [x, y, z] = held
        .slack(reach(a, b), stored(held, f, a))
        .map(|s| if s <= zone * TOLD { zone - s } else { zone + s });
    Vec3::new(x, y, z)
}

/// The spacing of the doubles at the coordinates `f` is stored by, whose box in the frame `held` is `own`:
/// at the origin of its surface, and no more than where its box is farthest out, as a wall's origin may
/// lie far along it. A surface with no such origin is stored by points round it, so there it is the
/// spacing where the box is nearest to zero.
fn stored(held: Held, f: Face<'_>, own: &Extent3d) -> Vec3 {
    let corners = held.corners(own).map(|p| spacing(p.to_vec()));
    let of = |pick: fn(f64, f64) -> f64| {
        corners
            .into_iter()
            .reduce(|a, b| Vec3::new(pick(a.x, b.x), pick(a.y, b.y), pick(a.z, b.z)))
    };
    let origin = match f.surface() {
        Surface::Plane(s) => s.frame().origin(),
        Surface::Cylinder(s) => s.frame().origin(),
        Surface::Cone(s) => s.frame().origin(),
        Surface::Sphere(s) => s.frame().origin(),
        Surface::Torus(s) => s.frame().origin(),
        _ => return of(f64::min).unwrap_or(Vec3::new(0.0, 0.0, 0.0)),
    };
    let (at, far) = (spacing(origin.to_vec()), of(f64::max));
    far.map_or(at, |far| {
        Vec3::new(at.x.min(far.x), at.y.min(far.y), at.z.min(far.z))
    })
}

/// Whether `a` and `b` stand apart by `by` along one axis, each measured with its own.
fn parted(a: &Extent3d, b: &Extent3d, by: Vec3) -> bool {
    let along = |a0: f64, a1: f64, b0: f64, b1: f64, by: f64| a0 > b1 + by || b0 > a1 + by;
    let ([p, q], [r, s]) = ([a.min(), a.max()], [b.min(), b.max()]);
    along(p.x, q.x, r.x, s.x, by.x)
        || along(p.y, q.y, r.y, s.y, by.y)
        || along(p.z, q.z, r.z, s.z, by.z)
}

/// The greatest size of a coordinate of `a` and `b`, axis by axis.
fn reach(a: &Extent3d, b: &Extent3d) -> Vec3 {
    let of = |f: fn(Point3) -> f64| {
        [a.min(), a.max(), b.min(), b.max()]
            .into_iter()
            .fold(0.0, |m: f64, p| m.max(f(p).abs()))
    };
    Vec3::new(of(|p| p.x), of(|p| p.y), of(|p| p.z))
}

/// The deletion of `faces` with the rims of `caps` capped and every other closed by its neighbours.
fn heal(
    body: &Brep,
    faces: &[FaceId],
    caps: &[(EdgeId, Rebuild)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let way = (Facing::Out, Distances::Shorter, Flats::Read);
    let rebuild = (Rebuild::Extend, caps);
    cx.metered(budget, |cx| {
        delete_facing(body, faces, &BTreeMap::new(), true, rebuild, way, cx)
    })
    .map(|(done, _)| done)
}

/// The rims of `faces` that a flat may close, and how many groups joined by shared edges `faces` are in;
/// `None` for no such rim.
fn rims(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<Rim>, usize)>, LocalError> {
    let mut gone = BTreeSet::new();
    for &f in faces {
        pay(budget, stop, 1)?;
        gone.insert(f);
    }
    // what the walks below read: each pick's uses with the faces across them, twice, and every use of
    // the faces beside
    let mut beside = BTreeSet::new();
    for &f in &gone {
        for u in body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
            pay(budget, stop, 2)?;
            for fin in u.edge().fins() {
                pay(budget, stop, 2)?;
                if !gone.contains(&fin.face) {
                    beside.insert(fin.face);
                }
            }
        }
    }
    for &f in &beside {
        for u in body.face(f).ok_or_else(|| absent(f.into()))?.uses() {
            pay(budget, stop, 1 + u.edge().fins().len())?;
        }
    }
    let group = pieces(body, &gone)?;
    let mut picks: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (&f, &p) in &group {
        pay(budget, stop, 1)?;
        picks.entry(p).or_default().push(f);
    }
    let res = body.resolution();
    let bounds = {
        let tol = res.xsect().mm();
        let work = planning(body, (res, tol), budget, stop, Distances::Shorter);
        bounds(&work, &gone)?.0
    };
    for _ in &bounds {
        pay(budget, stop, 2)?;
    }
    let mut by_group: BTreeMap<usize, Vec<Vec<Bound>>> = BTreeMap::new();
    for c in cycles(&bounds)? {
        pay(budget, stop, 1)?;
        let g = gap_face(body, &gone, *nth(&c, 0)?)?;
        let p = *group.get(&g).ok_or_else(|| absent(g.into()))?;
        by_group.entry(p).or_default().push(c);
    }
    let groups = by_group.len();
    let mut found = Vec::new();
    for (p, cycles) in &by_group {
        pay(budget, stop, 1)?;
        let [c] = cycles.as_slice() else { continue };
        let on = picks.remove(p).unwrap_or_default();
        found.extend(rim(body, c, on, budget, stop)?);
    }
    Ok((!found.is_empty()).then_some((found, groups)))
}

/// The rim `c` the deleted faces `on` stand on, where a flat may close it (module docs).
fn rim(
    body: &Brep,
    c: &[Bound],
    on: Vec<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Rim>, LocalError> {
    let mut curves = Vec::with_capacity(c.len());
    for b in c {
        pay(budget, stop, 1)?;
        let e = bound_use(body, b)?.edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        if let EdgeShape::Curve {
            curve, interval, ..
        } = edge.shape()
        {
            curves.push((curve, *interval));
        }
    }
    let Ok(Some(plane)) = plane_of(&curves, body.resolution().xsect().mm()) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let beside: BTreeSet<FaceId> = c.iter().map(|b| b.face).collect();
    for f in beside {
        let (lo, hi) = heights(body, f, &plane, budget, stop)?;
        if lo >= -zone && hi <= zone {
            return Ok(None);
        }
    }
    let (mut above, mut below) = (false, false);
    for &f in &on {
        let (lo, hi) = heights(body, f, &plane, budget, stop)?;
        if lo >= -zone && hi <= zone {
            return Ok(None);
        }
        above |= hi > zone;
        below |= lo < -zone;
    }
    if above == below {
        return Ok(None);
    }
    let n = plane.normal.as_vec();
    Ok(Some(Rim {
        edge: bound_use(body, nth(c, 0)?)?.edge,
        on,
        toward: if above { n } else { -n },
    }))
}

/// The least and the greatest height over `plane` of the corners of face `f` and of a few points
/// inside it.
fn heights(
    body: &Brep,
    f: FaceId,
    plane: &PlaneOf,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    for _ in face.uses() {
        pay(budget, stop, 1)?;
    }
    face.read_region_within(budget, stop)?;
    let inside = face.record().inner_uvs_by(|units| {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(units).map_err(CurveError::Exhausted)?;
        Ok::<(), LocalError>(())
    })?;
    let inside = inside.into_iter().map(|uv| face.surface().point(uv));
    let n = plane.normal.as_vec();
    Ok(face_points(body, f)?
        .into_iter()
        .chain(inside)
        .map(|p| (p - plane.origin).dot(n))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
            (lo.min(h), hi.max(h))
        }))
}

/// `units` of work, the stop read first.
fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    budget.charge(units as u64).map_err(CurveError::Exhausted)?;
    Ok(())
}
