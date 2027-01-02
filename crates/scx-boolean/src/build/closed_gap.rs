// Written for solidcorex. Apache-2.0.
//! Flat faces that run on through a closed gap, parted there (#3608).
//!
//! A union closes the gap beside two walls that touch along a line where their solids are joined
//! elsewhere ([`crate::mouth`]): the two walls meet in two lines a hair apart, and what lies between
//! is filled. The union keeps the two sides' faces in one plane apart ([`crate::mouth::crevice_ends`]).
//! But a later cut across the gap, or a common part with a slab, makes one flat face over both sides,
//! joined through the filled gap alone: past the resolution its two parts share the touch's point.
//!
//! So each flat face whose boundary passes both lines of a gap and that lies on both sides of the way
//! between them is cut from the one to the other. Where that parts it, each part is a face of its own
//! with the holes in it; where a way round is left (a ring of bosses, two of which overlap), the cut
//! goes again. A way that meets the boundary anywhere but at its two ends, as where a small hole was
//! drilled at the touch, is not cut: the face stays one.
//!
//! The gap is read off the body, whichever step closed it: a straight edge between two walls that
//! touch within the resolution, beside the line they touch along. The edge of a round along its flat
//! neighbour lies on that line, and is none.
//!
//! A curved face over both sides, left by a later cut with a curved tool, stays one face.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Draft, Drafting, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceId, FaceRecord, LoopRecord,
    PaidRegion, UseGeom, UvSide, VertexId,
};
use scx_curve::{Curve, Curve2, CurveError, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{defect, use_end};
use crate::classify::step;
use crate::error::BooleanError;
use crate::geom::Side;
use crate::imprint::on_loop;
use crate::imprint_curves::uv::spans_read;
use crate::pinch;

/// How many straight edges between a cylinder and another wall are looked at for one unit, which is the
/// distance of the two, and how many edges of any kind are read for one, the first as many free: reading
/// one is three fins and two faces at most. An edge of two walls that touch is paid for by itself.
const BLOCK: usize = 64;

/// A wall, the same for each piece of it: its kind, axis or normal, a point of it and its radius,
/// to the bit.
type Wall = [u64; 7];

/// Two walls that touch, and the side of the touch line a vertex is on.
type Beside = ([Wall; 2], bool);

/// A kept face as it lay before the merge that made one face of several: its id, the operand face it is
/// a piece of, and its record.
pub(super) struct Share {
    pub(super) id: FaceId,
    pub(super) of: (Side, FaceId),
    pub(super) rec: FaceRecord,
}

/// The shares of each flat face a merge made, by the face that stayed, which is one of them.
pub(super) type Shares = BTreeMap<FaceId, Vec<Share>>;

/// A face that was parted.
pub(super) struct Parted {
    /// The faces it is now, itself first.
    pub(super) faces: Vec<FaceId>,
    /// For each of its [`Shares`], in their order, whether some of it lies in each of `faces`.
    pub(super) held: Vec<Vec<bool>>,
}

/// Cuts the flat faces of `draft` at the gaps they run through (module docs). Gives each face that was
/// parted. One that a merge made keeps its id on a part where its own share lies.
// perf: a look at the two walls of each straight edge beside a cylinder, in blocks, for a part of many
// steps passes all its edges at each; and at each use of a flat face where a gap is found.
pub(super) fn part(
    draft: &mut Draft,
    shares: &Shares,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Parted>, BooleanError> {
    let beside = lines(draft, zone.mm(), budget, stop)?;
    let mut out = Vec::new();
    if beside.is_empty() {
        return Ok(out);
    }
    let faces: Vec<FaceId> = draft.faces().map(Face::id).collect();
    for f in faces {
        step(budget, stop)?;
        let ends = through(draft, f, &beside, zone.mm(), budget, stop)?;
        if ends.is_empty() {
            continue;
        }
        pay(
            draft.face(f).ok_or_else(defect)?.uses().count(),
            budget,
            stop,
        )?;
        let mut loops = (draft.face(f).ok_or_else(defect)?.record().loops).clone();
        let mut cuts = BTreeSet::new();
        for [a, b] in ends {
            pay(loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
            cuts.insert(cut(draft, f, &mut loops, [a, b])?);
        }
        let Some(mut parts) = regions(draft, f, loops, budget, stop)? else {
            for e in cuts {
                draft.remove_edge(e).ok_or_else(defect)?;
            }
            continue;
        };
        let (surface, sides, over) = {
            let rec = draft.face(f).ok_or_else(defect)?.record();
            (rec.surface.clone(), rec.sides, rec.made_box())
        };
        let shares = shares.get(&f).map_or(&[][..], Vec::as_slice);
        let mut held = Vec::with_capacity(shares.len());
        for share in shares {
            held.push(lies_in(share, &surface, &parts, budget, stop)?);
        }
        let own = (shares.iter().zip(&held))
            .find(|(s, _)| s.id == f)
            .and_then(|(_, on)| on.iter().position(|&x| x));
        if let Some(own) = own {
            parts.swap(0, own);
            for on in &mut held {
                on.swap(0, own);
            }
        }
        let mut now = vec![f];
        for (i, part) in parts.into_iter().enumerate() {
            let loops = part.into_loops();
            if i == 0 {
                draft.edit_face(f, |r| r.loops = loops).ok_or_else(defect)?;
                continue;
            }
            pay(loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
            let edges: Vec<EdgeId> = (loops.iter().flat_map(|l| &l.uses))
                .map(|u| u.edge)
                .collect();
            let rec = FaceRecord::new(surface.clone(), sides, loops).made_on(over);
            now.push(draft.add_face(rec).map_err(|_| defect())?);
            // a use that goes to another face is the last of its edge's: about a touch they are ordered
            for e in edges {
                step(budget, stop)?;
                if draft.edge(e).is_some_and(|x| x.fins().len() > 2) {
                    pinch::order_fins(draft, e, false, zone.mm())?;
                }
            }
        }
        // a cut with one face on both sides parts nothing
        draft.take_out_slits(cuts, zone);
        out.push(Parted { faces: now, held });
    }
    Ok(out)
}

/// In which of `parts`, those of a face on `surface`, some of `share` lies. Its points are asked until
/// one of them tells each part: one inside a part, or on that part's boundary and outside all others.
/// Every part, where none tells any.
fn lies_in(
    share: &Share,
    surface: &Surface,
    parts: &[Region],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<bool>, BooleanError> {
    let Surface::Plane(plane) = surface else {
        return Err(defect());
    };
    let mut on = vec![false; parts.len()];
    for lp in &share.rec.loops {
        pay(lp.uses.len(), budget, stop)?;
        for p in on_loop(lp) {
            let at = plane.frame().to_local(share.rec.surface.point(p));
            let mut of = None;
            let mut told = true;
            for (i, part) in parts.iter().enumerate() {
                match part.side(Point2::new(at.x, at.y), budget, stop)? {
                    Some(UvSide::Outside) => {}
                    Some(_) if of.is_none() => of = Some(i),
                    _ => told = false,
                }
            }
            if let Some(x) = of.filter(|_| told).and_then(|i| on.get_mut(i)) {
                *x = true;
            }
            if on.iter().all(|&x| x) {
                return Ok(on);
            }
        }
    }
    if !on.contains(&true) {
        on.fill(true);
    }
    Ok(on)
}

/// `n` units, before the work they are for.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    Ok(budget.charge(u64::try_from(n).unwrap_or(u64::MAX))?)
}

/// The edges of `draft` that part two faces at the end of a gap closed before: those from the one line
/// of the gap to the other. (The rest of a wall's own rim goes the same way, between other faces.)
pub(super) fn ends(
    draft: &Draft,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, BooleanError> {
    let beside = lines(draft, zone.mm(), budget, stop)?;
    let mut out = BTreeSet::new();
    if beside.is_empty() {
        return Ok(out);
    }
    for e in draft.edges() {
        step(budget, stop)?;
        let [a, b] = e.ends().map(|v| beside.get(&v));
        if let (Some(a), Some(b)) = (a, b) {
            pay(a.len() * b.len(), budget, stop)?;
            if a.iter().any(|(w, side)| b.contains(&(*w, !side))) {
                out.insert(e.id());
            }
        }
    }
    Ok(out)
}

/// The vertices of the lines two touching walls meet in beside their touch, each with the walls and
/// its side of it.
fn lines(
    draft: &Draft,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<VertexId, Vec<Beside>>, BooleanError> {
    let mut out: BTreeMap<VertexId, Vec<Beside>> = BTreeMap::new();
    let mut looks = 0_usize;
    for (i, e) in draft.edges().enumerate() {
        if i == 0 {
            stop.check()?;
        } else if i.is_multiple_of(BLOCK) {
            step(budget, stop)?;
        }
        let Some(EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        }) = e.shape()
        else {
            continue;
        };
        let mut fins = e.fins().map(|f| f.face);
        let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        // a wall's own seam
        if f == g {
            continue;
        }
        let (Some(f), Some(g)) = (draft.face(f), draft.face(g)) else {
            continue;
        };
        let pair = [f.surface(), g.surface()];
        if !pair.iter().any(|s| matches!(s, Surface::Cylinder(_))) {
            continue;
        }
        if looks.is_multiple_of(BLOCK) {
            step(budget, stop)?;
        }
        looks += 1;
        let along = line.direction() * interval.length();
        let Some((walls, at, across)) = touch(pair, along, zone) else {
            continue;
        };
        step(budget, stop)?;
        let off = (line.point(interval.mid()) - at).dot(across);
        if off.abs() > zone {
            let here = (walls, off > 0.0);
            for v in e.ends() {
                let of_v = out.entry(v).or_default();
                if !of_v.contains(&here) {
                    of_v.push(here);
                }
            }
        }
    }
    Ok(out)
}

/// Where the walls `s` and `t`, two cylinders or a cylinder and a plane, touch within `zone` along a
/// line that runs as `along`: the two in one order, a point of the line and the way across it.
// Not `touch_of` in scx-local's `crevice.rs`, and meant so: that one takes two cylinders, `a` first, and
// gives the foot on each; this one takes a plane too, and its way across is the same whichever comes first.
fn touch([s, t]: [&Surface; 2], along: Vec3, zone: f64) -> Option<([Wall; 2], Point3, Vec3)> {
    let key = |s: &Surface| -> Option<Wall> {
        let (kind, frame, r) = match s {
            Surface::Cylinder(k) => (1, k.frame(), k.radius().mm()),
            Surface::Plane(p) => (0, p.frame(), 0.0),
            _ => return None,
        };
        let (o, z) = (frame.origin(), frame.z().as_vec());
        // the kind in the radius: a plane has none
        let last = if kind == 0 { u64::MAX } else { r.to_bits() };
        let [a, b, c] = [o.x, o.y, o.z].map(f64::to_bits);
        let [d, e, f] = [z.x, z.y, z.z].map(f64::to_bits);
        Some([last, a, b, c, d, e, f])
    };
    let (ks, kt) = (key(s)?, key(t)?);
    // in one order, so the way across is one for every edge of the two
    let (first, second, walls) = if ks <= kt {
        (s, t, [ks, kt])
    } else {
        (t, s, [kt, ks])
    };
    let square = |z: Vec3| z.cross(along).length() <= zone;
    let (at, out, axis) = match (first, second) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            let (z, w) = (a.frame().z().as_vec(), b.frame().z().as_vec());
            let to = b.frame().origin() - a.frame().origin();
            let to = to - z * to.dot(z);
            let (d, ra, rb) = (to.length(), a.radius().mm(), b.radius().mm());
            // side by side, the second in the first, the first in the second
            let way = [(d - ra - rb, 1.0), (ra - rb - d, 1.0), (rb - ra - d, -1.0)];
            let (_, turn) = way.into_iter().find(|(gap, _)| gap.abs() <= zone)?;
            if d <= zone || !square(z) || !square(w) {
                return None;
            }
            let out = to / d * turn;
            (a.frame().origin() + out * ra, out, z)
        }
        (Surface::Cylinder(k), Surface::Plane(p)) | (Surface::Plane(p), Surface::Cylinder(k)) => {
            let (z, n) = (k.frame().z().as_vec(), p.frame().z().as_vec());
            let d = (p.frame().origin() - k.frame().origin()).dot(n);
            let near = (d.abs() - k.radius().mm()).abs() <= zone;
            if !near || !square(z) || (n.dot(along)).abs() > zone {
                return None;
            }
            (k.frame().origin() + n * d, n, z)
        }
        _ => return None,
    };
    Some((walls, at, out.cross(axis)))
}

/// The places where the flat face `f` runs through a gap: the two vertices of its boundary, one on either
/// line, with the face on both sides of the chord between them and nothing of its boundary on it.
fn through(
    draft: &Draft,
    f: FaceId,
    beside: &BTreeMap<VertexId, Vec<Beside>>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[VertexId; 2]>, BooleanError> {
    let face = draft.face(f).ok_or_else(defect)?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(Vec::new());
    }
    let mut found: BTreeMap<[Wall; 2], [Vec<(VertexId, Point2)>; 2]> = BTreeMap::new();
    for u in face.uses() {
        step(budget, stop)?;
        let v = u.start().ok_or_else(defect)?.id();
        for (walls, side) in beside.get(&v).into_iter().flatten() {
            let [off, on] = found.entry(*walls).or_default();
            let at = use_end(u.record(), false);
            let of_side = if *side { on } else { off };
            of_side.push((v, at));
        }
    }
    let mut out: Vec<[(VertexId, Point2); 2]> = Vec::new();
    if !found.is_empty() {
        face.read_region_within(budget, stop).map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::from(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => defect(),
        })?;
    }
    for [off, on] in found.into_values() {
        let ([(a, p)], [(b, q)]) = (&off[..], &on[..]) else {
            continue;
        };
        // The face runs on either way across the chord, past the resolution: not where the rim of one
        // side alone, or an edge between the two, runs beside it. A plane's uv is its own lengths.
        let (mid, chord) = (*p + (*q - *p) * 0.5, *q - *p);
        let way = Vec2::new(-chord.y, chord.x) * 0.25;
        let ends = [(*a, *p), (*b, *q)];
        let mut within = true;
        for at in [mid - way, mid + way] {
            let mut charge = |n: u64| -> Result<(), BooleanError> {
                stop.check()?;
                Ok(budget.charge(n)?)
            };
            within &= face.contains_uv_by(at, &mut charge)? == Some(UvSide::Inside);
        }
        if within && is_clear(face, ends, &out, zone, budget, stop)? {
            out.push(ends);
        }
    }
    Ok(out.into_iter().map(|ends| ends.map(|(v, _)| v)).collect())
}

/// Whether the straight way between `ends` meets nothing but at its ends: no edge of the flat `face`,
/// no point of it and none of the ways in `others`. `false` also where that is not proved of a stretch
/// down to `zone`.
fn is_clear(
    face: Face<'_, Drafting<'_>>,
    ends: [(VertexId, Point2); 2],
    others: &[[(VertexId, Point2); 2]],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let [(a, p), (b, q)] = ends;
    let Some((length, along)) = (q - p).length_and_unit() else {
        return Ok(false);
    };
    let way = Way {
        from: p,
        along: along.as_vec(),
        length,
        zone,
    };
    // the way out of the one end is back along it, out of the other on along it
    let out_of = |v: VertexId| match v {
        v if v == a => Some(-1.0),
        v if v == b => Some(1.0),
        _ => None,
    };
    for u in face.uses() {
        let at = (u.edge().ok_or_else(defect)?.geometry()).ends;
        let clear = match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                way.is_clear_of(curve, *interval, at.map(out_of), budget, stop)?
            }
            UseGeom::Point(x) => way.is_clear_of_point(*x),
        };
        if !clear {
            return Ok(false);
        }
    }
    for &[(c, from), (d, to)] in others {
        let line = Curve2::Line(Line2::through(from, to).map_err(|_| defect())?);
        let over = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
        if !way.is_clear_of(&line, over, [c, d].map(out_of), budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A straight way in the uv of a plane, `length` long.
struct Way {
    from: Point2,
    /// Its direction, of length 1.
    along: Vec2,
    length: f64,
    /// A stretch of a curve no larger than this that is not clear of the way is taken to meet it.
    zone: f64,
}

impl Way {
    /// `v` along the way and across it.
    fn turned(&self, v: Vec2<Ivl>) -> [Ivl; 2] {
        let [x, y] = [self.along.x, self.along.y].map(Ivl::from);
        [v.x * x + v.y * y, v.y * x - v.x * y]
    }

    /// Whether `curve` over `over` is proved to keep off the way. `out` says of either end of it whether
    /// it is an end of the way too, and which way along is then out of the way: there it has to leave, to
    /// one side or outward, and not come back. The curve's own end need not be the way's to the bit: what it
    /// meets of the way within the zone of that end counts as the end ([`Way::leaves`]).
    ///
    /// The curve is halved until each part has a box clear of the way, or is proved to leave a shared end.
    fn is_clear_of(
        &self,
        curve: &Curve2,
        over: Extent1d,
        out: [Option<f64>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let [first, last] = out;
        let from = Vec2::new(Ivl::from(self.from.x), Ivl::from(self.from.y));
        let mut parts = vec![[over.min(), over.max()]];
        while let Some([s, t]) = parts.pop() {
            pay(spans_read(curve, [s, t]), budget, stop)?;
            let jet = curve.enclose_jet_over(s, t);
            let off = Vec2::new(jet.point.x - from.x, jet.point.y - from.y);
            let [x, y] = self.turned(off);
            if x.hi < 0.0 || x.lo > self.length || y.hi < 0.0 || y.lo > 0.0 {
                continue;
            }
            let [d] = jet.d;
            let d = self.turned(d);
            // each end of the curve this part reaches, and the sense of the parameter away from it
            let reached = [
                (first, s <= over.min(), s, 1.0),
                (last, t >= over.max(), t, -1.0),
            ];
            let mut left = false;
            for (out, here, at, on) in reached {
                let Some(out) = out.filter(|_| here && !left) else {
                    continue;
                };
                pay(spans_read(curve, [at, at]), budget, stop)?;
                let p = curve.point_over(Ivl::from(at));
                let p = self.turned(Vec2::new(p.x - from.x, p.y - from.y));
                left = self.leaves(out, p, d.map(|d| d * Ivl::from(on)));
            }
            if left {
                continue;
            }
            let mid = 0.5 * (s + t);
            let small = x.hi - x.lo <= self.zone && y.hi - y.lo <= self.zone;
            if small || !(s < mid && mid < t) {
                return Ok(false);
            }
            parts.extend([[mid, t], [s, mid]]);
        }
        Ok(true)
    }

    /// Whether a curve that starts at `(x, y)`, beside the end of the way from which `out` is the sense along and
    /// out of it, and runs on with a derivative in `(dx, dy)`, meets the way within the zone of that end or not at
    /// all. Both are along the way and across it.
    ///
    /// It runs outward all the way, or its distance across grows or falls all the way. Then it meets the line
    /// of the way once at most: where what it starts off on the other side is used up.
    fn leaves(&self, out: f64, [x, y]: [Ivl; 2], [dx, dy]: [Ivl; 2]) -> bool {
        // how far into the way from the end, and how fast further in
        let inward = if out < 0.0 {
            x
        } else {
            Ivl::from(self.length) - x
        };
        let speed = dx * Ivl::from(-out);
        if speed.hi < 0.0 && inward.hi <= self.zone {
            return true;
        }
        let zero = Ivl::from(0.0);
        let (y, dy) = if dy.hi < 0.0 {
            (zero - y, zero - dy)
        } else {
            (y, dy)
        };
        if dy.lo <= 0.0 {
            return false;
        }
        let back = Ivl::new(0.0, (-y.lo).max(0.0));
        let reach = inward + back / dy * Ivl::new(0.0, speed.hi.max(0.0));
        y.lo > 0.0 || reach.hi <= self.zone
    }

    /// Whether `p` is further than the zone from the way.
    fn is_clear_of_point(&self, p: Point2) -> bool {
        let v = p - self.from;
        let on = self.along * v.dot(self.along).clamp(0.0, self.length);
        (v - on).length() > self.zone
    }
}

/// Cuts `loops`, those of the flat face `f`, from vertex `a` to `b` by a new straight edge: one loop
/// that passes both is two, and two loops are one.
// Not `split_lobes` in scx-local's `crevice.rs`, and meant so: that one parts a loop at a vertex it passes
// twice and makes no edge.
fn cut(
    draft: &mut Draft,
    f: FaceId,
    loops: &mut Vec<LoopRecord>,
    [a, b]: [VertexId; 2],
) -> Result<EdgeId, BooleanError> {
    let find = |loops: &[LoopRecord], v: VertexId| {
        loops.iter().enumerate().find_map(|(l, lp)| {
            let at = |u: &EdgeUse| {
                draft
                    .edge(u.edge)
                    .is_some_and(|e| e.geometry().start(u.sense) == v)
            };
            lp.uses.iter().position(at).map(|p| (l, p))
        })
    };
    let (l, p) = find(loops, a).ok_or_else(defect)?;
    let (k, q) = find(loops, b).ok_or_else(defect)?;
    let uv = |loops: &[LoopRecord], (l, p): (usize, usize)| {
        loops.get(l)?.uses.get(p).map(|u| use_end(u, false))
    };
    let from = uv(loops, (l, p)).ok_or_else(defect)?;
    let to = uv(loops, (k, q)).ok_or_else(defect)?;
    let surface = draft.face(f).ok_or_else(defect)?.surface();
    let line = Line::through(surface.point(from), surface.point(to)).map_err(|_| defect())?;
    let image = Line2::through(from, to).map_err(|_| defect())?;
    let interval = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
    let curve = Curve::Line(line);
    let edge = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [a, b]);
    let e = draft.add_edge(edge).map_err(|_| defect())?;
    let along = |sense: Sense| {
        let curve = Curve2::Line(image);
        EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval })
    };
    let first = loops.get_mut(l).ok_or_else(defect)?;
    // from `a` round
    first.uses.rotate_left(p);
    if l == k {
        let turn = first.uses.len();
        let mut back = first.uses.split_off((q + turn - p) % turn);
        first.uses.push(along(Sense::Reversed));
        back.push(along(Sense::Forward));
        loops.push(LoopRecord::new(back));
    } else {
        let mut other = core::mem::take(&mut loops.get_mut(k).ok_or_else(defect)?.uses);
        other.rotate_left(q);
        let first = loops.get_mut(l).ok_or_else(defect)?;
        first.uses.push(along(Sense::Forward));
        first.uses.append(&mut other);
        first.uses.push(along(Sense::Reversed));
        loops.remove(k);
    }
    Ok(e)
}

/// A region of a flat face: its outer loop and the holes in it, each read.
struct Region {
    outer: PaidRegion,
    holes: Vec<PaidRegion>,
}

impl Region {
    /// Where `p` lies against the region. Another one may lie in a hole of it, as a rod's end in its bore.
    fn side(
        &self,
        p: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<UvSide>, BooleanError> {
        let mut charge = |n| crate::geom::pay(n, budget, stop);
        // what a hole's loop alone bounds is all that is not in the hole
        for lp in core::iter::once(&self.outer).chain(&self.holes) {
            let side = lp.side(p, &mut charge)?;
            if side != Some(UvSide::Inside) {
                return Ok(side);
            }
        }
        Ok(Some(UvSide::Inside))
    }

    /// Its loops, the outer one first.
    fn into_loops(self) -> Vec<LoopRecord> {
        (core::iter::once(self.outer).chain(self.holes))
            .flat_map(|lp| lp.into_record().loops)
            .collect()
    }
}

/// Whether the loop `inner` lies inside the outer loop `outer`, which it does not cross: where the first
/// of its points does that is not on it. `None` where no point tells.
fn lies_inside(
    inner: &PaidRegion,
    outer: &PaidRegion,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BooleanError> {
    for lp in &inner.record().loops {
        pay(lp.uses.len(), budget, stop)?;
        for p in on_loop(lp) {
            let side = outer.side(p, &mut |n| crate::geom::pay(n, budget, stop))?;
            if let Some(side @ (UvSide::Inside | UvSide::Outside)) = side {
                return Ok(Some(side == UvSide::Inside));
            }
        }
    }
    Ok(None)
}

/// `loops` on the flat face `f` shared out to the two or more regions they bound; `None` where they
/// bound one alone, or where a loop's turn or place is not proved. Each loop's boundary is read on the
/// budget, and each look at where a hole lies.
// Not `parted` in scx-blend's `insert/chained.rs`, which this crate is under: that one proves each hole
// clear of every outer loop first. Here the loops are a face's own and a chord that meets none of them.
fn regions(
    draft: &Draft,
    f: FaceId,
    loops: Vec<LoopRecord>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Region>>, BooleanError> {
    let rec = draft.face(f).ok_or_else(defect)?.record();
    let (mut outer, mut holes) = (Vec::new(), Vec::new());
    for lp in loops {
        let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp]);
        let alone = PaidRegion::read(alone, &mut |n| crate::geom::pay(n, budget, stop))?;
        match alone.is_bounded() {
            Some(true) => outer.push(Region {
                outer: alone,
                holes: Vec::new(),
            }),
            Some(false) => holes.push(alone),
            None => return Ok(None),
        }
    }
    if outer.len() < 2 {
        return Ok(None);
    }
    for h in holes {
        let mut home: Option<usize> = None;
        for (i, o) in outer.iter().enumerate() {
            match lies_inside(&h, &o.outer, budget, stop)? {
                Some(true) => {}
                Some(false) => continue,
                None => return Ok(None),
            }
            // of two that hold it, the one that lies in the other
            let inner = match home.and_then(|at| outer.get(at)) {
                Some(held) => lies_inside(&o.outer, &held.outer, budget, stop)?,
                None => Some(true),
            };
            match inner {
                Some(true) => home = Some(i),
                Some(false) => {}
                None => return Ok(None),
            }
        }
        let Some(home) = home.and_then(|i| outer.get_mut(i)) else {
            return Ok(None);
        };
        home.holes.push(h);
    }
    Ok(Some(outer))
}

#[cfg(test)]
mod tests;
