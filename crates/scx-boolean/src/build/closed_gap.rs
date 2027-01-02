// Written for solidcorex. Apache-2.0.
//! Faces that run on through a closed gap, parted there (#3608).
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
//! A curved face over both sides, as a later cut with a curved tool leaves, is cut along its own way
//! across the gap ([`curved`]), through its seams and poles. What a seam still joins is one face.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Document, Draft, Drafting, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceId, FaceRecord,
    LoopRecord, PaidRegion, UseGeom, UvSide, VertexId,
};
use scx_curve::{Curve, Curve2, CurveError, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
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

mod curved;

/// How many straight edges between a cylinder and another wall are looked at for one unit, which is the
/// distance of the two, and how many edges of any kind are read for one, the first as many free: reading
/// one is three fins and two faces at most. An edge of two walls that touch is paid for by itself.
const BLOCK: usize = 64;

/// A wall, the same for each piece of it: its kind, axis or normal, a point of it and its radius,
/// to the bit.
type Wall = [u64; 7];

/// Two walls that touch, and the side of the touch line a vertex is on.
type Beside = ([Wall; 2], bool);

/// The line two walls touch along: a point of it, the way across it in the gap, and the way from the
/// first wall to the second.
#[derive(Clone, Copy)]
struct Touch {
    at: Point3,
    across: Vec3,
    out: Vec3,
}

impl Touch {
    /// `v` across the touch in the gap, out of it toward the walls, and along it.
    fn turned(&self, v: Vec3) -> Vec3 {
        let along = self.across.cross(self.out);
        Vec3::new(v.dot(self.across), v.dot(self.out), v.dot(along))
    }

    /// Its point, and the ways across, out and along, for boxes.
    fn lifted(&self) -> (Point3<Ivl>, [Vec3<Ivl>; 3]) {
        let of = |v: Vec3| Vec3::new(v.x, v.y, v.z).map(Ivl::from);
        let at = Point3::new(self.at.x, self.at.y, self.at.z).map(Ivl::from);
        (
            at,
            [self.across, self.out, self.across.cross(self.out)].map(of),
        )
    }
}

/// The gaps of a body: the vertices on their lines, and each gap's touch.
#[derive(Default)]
struct Gaps {
    beside: BTreeMap<VertexId, Vec<Beside>>,
    touches: BTreeMap<[Wall; 2], Touch>,
}

/// A kept face as it lay before the merge that made one face of several: its id, the operand face it is
/// a piece of, and its record.
pub(super) struct Share {
    pub(super) id: FaceId,
    pub(super) of: (Side, FaceId),
    pub(super) rec: FaceRecord,
}

/// The shares of each face a merge made, by the face that stayed, which is one of them.
pub(super) type Shares = BTreeMap<FaceId, Vec<Share>>;

/// A face that was parted.
pub(super) struct Parted {
    /// The faces it is now, itself first.
    pub(super) faces: Vec<FaceId>,
    /// For each of its [`Shares`], in their order, whether some of it lies in each of `faces`.
    pub(super) held: Vec<Vec<bool>>,
}

/// Cuts the faces of `draft` at the gaps they run through (module docs). Gives each face that was
/// parted. One that a merge made keeps its id on a part where its own share lies. With `promotes` a net
/// that is a sphere, a cone or a cylinder is cut as that surface, which the result has it on.
// perf: a look at the two walls of each straight edge beside a cylinder, in blocks, for a part of many
// steps passes all its edges at each; and at each use of a face where a gap is found.
pub(super) fn part(
    draft: &mut Draft,
    shares: &Shares,
    (doc, proofs, promotes): (Document, Proofs, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Parted>, BooleanError> {
    let zone = doc.resolution().zone();
    let gaps = lines(draft, zone.mm(), budget, stop)?;
    let mut out = Vec::new();
    if gaps.beside.is_empty() {
        return Ok(out);
    }
    let faces: Vec<FaceId> = draft.faces().map(Face::id).collect();
    for f in faces {
        step(budget, stop)?;
        let flat = matches!(
            draft.face(f).ok_or_else(defect)?.surface(),
            Surface::Plane(_)
        );
        let taken = if flat {
            flat_parts(draft, f, &gaps, zone.mm(), budget, stop)?
        } else {
            curved_parts(draft, f, &gaps, (doc, proofs, promotes), budget, stop)?
        };
        let Some(Taken {
            cuts,
            mut parts,
            was,
        }) = taken
        else {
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
        let mut now: Vec<Vec<FaceId>> = Vec::with_capacity(parts.len());
        for part in parts {
            let mut pieces = Vec::with_capacity(part.len());
            for region in part {
                let loops = region.into_loops();
                if now.is_empty() && pieces.is_empty() {
                    draft.edit_face(f, |r| r.loops = loops).ok_or_else(defect)?;
                    pieces.push(f);
                    continue;
                }
                pay(loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
                let edges: Vec<EdgeId> = (loops.iter().flat_map(|l| &l.uses))
                    .map(|u| u.edge)
                    .collect();
                let rec = FaceRecord::new(surface.clone(), sides, loops).made_on(over);
                pieces.push(draft.add_face(rec).map_err(|_| defect())?);
                // a use that goes to another face is the last of its edge's: about a touch they are ordered
                for e in edges {
                    step(budget, stop)?;
                    if draft.edge(e).is_some_and(|x| x.fins().len() > 2) {
                        pinch::order_fins(draft, e, false, zone.mm())?;
                    }
                }
            }
            now.push(pieces);
        }
        let mut faces = Vec::with_capacity(now.len());
        for pieces in &now {
            faces.extend(sewn(draft, pieces, &cuts, doc, budget, stop)?);
        }
        if faces.len() < now.len() {
            *draft = was.ok_or_else(defect)?;
            continue;
        }
        // a cut with one face on both sides parts nothing
        let mut ends = BTreeSet::new();
        for &e in cuts.iter().filter(|_| was.is_some()) {
            step(budget, stop)?;
            // one that a part was sewn across is gone
            ends.extend(draft.edge(e).into_iter().flat_map(scx_brep::Edge::ends));
        }
        let gone = draft.take_out_slits(cuts, zone);
        if let Some(was) = was.filter(|_| !gone.is_empty()) {
            // nor does the place where it met a seam
            for v in ends {
                if was.vertex(v).is_none() {
                    pay(draft.edge_slots() / BLOCK + 1, budget, stop)?;
                    let _kept = draft.join_edges_at(v, &BTreeSet::new(), &doc);
                }
            }
        }
        out.push(Parted { faces, held });
    }
    Ok(out)
}

/// A face cut at its gaps, its loops not shared out yet.
struct Taken {
    /// The edges made.
    cuts: BTreeSet<EdgeId>,
    /// Its two or more parts, each the regions of it that lie apart in uv and that its seams join.
    parts: Vec<Vec<Region>>,
    /// The draft before the cuts, where a part may be more than one region.
    was: Option<Draft>,
}

/// The one face that the faces `pieces` are, which the surface's seam alone runs between: the first of
/// them, as a face crosses its surface's seam with no edge there. The vertices the seam ended at go
/// where nothing else ends at them. `None` where two of them are not one face.
///
/// Pieces with one of `cuts` between them, as round a ring, are one across it first: the seam stays
/// then. Sewn at the seam, the face would come round to the cut a period on, where it is no slit.
fn sewn(
    draft: &mut Draft,
    pieces: &[FaceId],
    cuts: &BTreeSet<EdgeId>,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, BooleanError> {
    let none = BTreeSet::new();
    let mut left: BTreeSet<FaceId> = pieces.iter().copied().collect();
    let mut ends = BTreeSet::new();
    while left.len() > 1 {
        let mut between = Vec::new();
        for f in &left {
            for u in draft.face(*f).ok_or_else(defect)?.uses() {
                step(budget, stop)?;
                let e = u.edge().ok_or_else(defect)?;
                let of: BTreeSet<FaceId> = e.fins().map(|x| x.face).collect();
                if of.len() == 2 && of.is_subset(&left) {
                    between.push(e.id());
                    ends.extend(e.ends());
                }
            }
        }
        // the edges of the draft are looked through for those at the ends
        pay(draft.edge_slots() / BLOCK + 1, budget, stop)?;
        let cut = between.iter().find(|e| cuts.contains(e));
        let at = cut.or_else(|| between.first());
        let merged = at.map(|&e| draft.merge_faces_across(e, &none, &doc));
        let Some(Ok(merged)) = merged else {
            return Ok(None);
        };
        left.remove(&merged.absorbed);
    }
    for v in ends {
        pay(draft.edge_slots() / BLOCK + 1, budget, stop)?;
        // refused where another edge ends there or the two don't run on: then it stays
        let _kept = draft.join_edges_at(v, &none, &doc);
    }
    Ok(left.first().copied())
}

/// Cuts the flat face `f` from line to line of each gap it runs through. Without parts `draft` is as it
/// was.
fn flat_parts(
    draft: &mut Draft,
    f: FaceId,
    gaps: &Gaps,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Taken>, BooleanError> {
    let mut cuts = BTreeSet::new();
    let ends = through(draft, f, &gaps.beside, zone, budget, stop)?;
    if ends.is_empty() {
        return Ok(None);
    }
    pay(
        draft.face(f).ok_or_else(defect)?.uses().count(),
        budget,
        stop,
    )?;
    let mut loops = (draft.face(f).ok_or_else(defect)?.record().loops).clone();
    for [a, b] in ends {
        pay(loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
        cuts.insert(cut(draft, f, &mut loops, [a, b])?);
    }
    let Some(parts) = regions(draft, f, loops, budget, stop)? else {
        for e in cuts {
            draft.remove_edge(e).ok_or_else(defect)?;
        }
        return Ok(None);
    };
    Ok(Some(Taken {
        cuts,
        parts: parts.into_iter().map(|r| vec![r]).collect(),
        was: None,
    }))
}

/// [`flat_parts`] of the curved face `f` ([`curved`]). A seam that is a cut now is none of the edges made.
fn curved_parts(
    draft: &mut Draft,
    f: FaceId,
    gaps: &Gaps,
    with: (Document, Proofs, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Taken>, BooleanError> {
    let (cuts, Some(was)) = curved::cut(draft, f, gaps, with, budget, stop)? else {
        return Ok(None);
    };
    let uses = draft.face(f).ok_or_else(defect)?.uses().count();
    pay(uses, budget, stop)?;
    let loops = draft.face(f).ok_or_else(defect)?.record().loops.clone();
    let parts = match regions(draft, f, loops, budget, stop)? {
        Some(parts) => joined(parts, |e| cuts.new.contains(&e) || cuts.own.contains(&e)),
        None => Vec::new(),
    };
    if parts.len() < 2 {
        *draft = was;
        return Ok(None);
    }
    Ok(Some(Taken {
        cuts: cuts.new,
        parts,
        was: Some(was),
    }))
}

/// `regions` with those together that an edge both use joins, where it is no cut.
fn joined(regions: Vec<Region>, is_cut: impl Fn(EdgeId) -> bool) -> Vec<Vec<Region>> {
    let mut parts: Vec<(BTreeSet<EdgeId>, Vec<Region>)> = Vec::new();
    for r in regions {
        let mut edges: BTreeSet<EdgeId> = (core::iter::once(&r.outer).chain(&r.holes))
            .flat_map(|lp| &lp.record().loops)
            .flat_map(|lp| lp.uses.iter().map(|u| u.edge))
            .filter(|&e| !is_cut(e))
            .collect();
        let mut of = vec![r];
        let apart = |p: &(BTreeSet<EdgeId>, Vec<Region>)| p.0.is_disjoint(&edges);
        let (rest, beside): (Vec<_>, Vec<_>) = parts.into_iter().partition(apart);
        parts = rest;
        for (more, with) in beside {
            edges.extend(more);
            of.extend(with);
        }
        parts.push((edges, of));
    }
    parts.into_iter().map(|(_, of)| of).collect()
}

/// In which of `parts`, those of a face on `surface`, some of `share` lies. Its points are asked until
/// one of them tells each part: one inside a part, or on that part's boundary and outside all others.
/// Every part, where none tells any.
fn lies_in(
    share: &Share,
    surface: &Surface,
    parts: &[Vec<Region>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<bool>, BooleanError> {
    let mut on = vec![false; parts.len()];
    for lp in &share.rec.loops {
        pay(lp.uses.len(), budget, stop)?;
        for p in on_loop(lp) {
            let p = share.rec.surface.point(p);
            let at = if let Surface::Plane(plane) = surface {
                let at = plane.frame().to_local(p);
                Point2::new(at.x, at.y)
            } else {
                step(budget, stop)?;
                let Ok(uv) = surface.invert(p, None, None, budget, stop) else {
                    // spent or stopped, or no one place: the next point is asked
                    stop.check()?;
                    budget.charge(0)?;
                    continue;
                };
                uv.foot().at
            };
            let mut of = None;
            let mut told = true;
            for (i, part) in parts.iter().enumerate() {
                for region in part {
                    match region.side(at, budget, stop)? {
                        Some(UvSide::Outside) => {}
                        Some(_) if of.is_none() || of == Some(i) => of = Some(i),
                        _ => told = false,
                    }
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
/// of the gap to the other, whole or in the pieces a seam or a pole in the gap leaves of it. (The rest of a
/// wall's own rim goes the same way, between other faces.)
pub(super) fn ends(
    draft: &Draft,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, BooleanError> {
    let Gaps { beside, touches } = lines(draft, zone.mm(), budget, stop)?;
    let mut out = BTreeSet::new();
    if beside.is_empty() {
        return Ok(out);
    }
    let at = |v: VertexId| Ok::<_, BooleanError>(draft.vertex(v).ok_or_else(defect)?.point());
    // the places inside a gap that an edge from one of its lines leads to
    let mut inside: BTreeMap<VertexId, BTreeSet<[Wall; 2]>> = BTreeMap::new();
    for e in draft.edges() {
        step(budget, stop)?;
        let [v, w] = e.ends();
        match (beside.get(&v), beside.get(&w)) {
            (Some(a), Some(b)) => {
                pay(a.len() * b.len(), budget, stop)?;
                if a.iter().any(|(w, side)| b.contains(&(*w, !side))) {
                    out.insert(e.id());
                }
            }
            (Some(of), None) | (None, Some(of)) => {
                let (line, other) = if beside.contains_key(&v) {
                    (v, w)
                } else {
                    (w, v)
                };
                pay(of.len(), budget, stop)?;
                for (walls, _) in of {
                    let touch = touches.get(walls).ok_or_else(defect)?;
                    let [far, p] = [line, other].map(|v| at(v).map(|p| touch.turned(p - touch.at)));
                    let (far, p) = (far?, p?);
                    if p.x.abs() < far.x.abs() && p.y.abs() <= 2.0 * zone.mm() {
                        inside.entry(other).or_default().insert(*walls);
                        out.insert(e.id());
                    }
                }
            }
            (None, None) => {}
        }
    }
    if inside.is_empty() {
        return Ok(out);
    }
    // the pieces between two such places
    for e in draft.edges() {
        step(budget, stop)?;
        if let [Some(a), Some(b)] = e.ends().map(|v| inside.get(&v))
            && !a.is_disjoint(b)
        {
            out.insert(e.id());
        }
    }
    Ok(out)
}

/// The vertices of the lines two touching walls meet in beside their touch, each with the walls and
/// its side of it, and the touches.
fn lines(draft: &Draft, zone: f64, budget: &mut Budget, stop: &Stop) -> Result<Gaps, BooleanError> {
    let mut out = Gaps::default();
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
        let Some((walls, touch)) = touch(pair, along, zone) else {
            continue;
        };
        step(budget, stop)?;
        let off = (line.point(interval.mid()) - touch.at).dot(touch.across);
        if off.abs() > zone {
            let here = (walls, off > 0.0);
            out.touches.entry(walls).or_insert(touch);
            for v in e.ends() {
                let of_v = out.beside.entry(v).or_default();
                if !of_v.contains(&here) {
                    of_v.push(here);
                }
            }
        }
    }
    Ok(out)
}

/// The wall `s` is a piece of: a cylinder or a plane.
fn key(s: &Surface) -> Option<Wall> {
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
}

/// Where the walls `s` and `t`, two cylinders or a cylinder and a plane, touch within `zone` along a
/// line that runs as `along`: the two in one order, a point of the line and the way across it.
// Not `touch_of` in scx-local's `crevice.rs`, and meant so: that one takes two cylinders, `a` first, and
// gives the foot on each; this one takes a plane too, and its way across is the same whichever comes first.
fn touch([s, t]: [&Surface; 2], along: Vec3, zone: f64) -> Option<([Wall; 2], Touch)> {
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
    let across = out.cross(axis);
    Some((walls, Touch { at, across, out }))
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
    /// meets of the way within the zone of that end counts as the end ([`End::leaves`]).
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
        let from = Vec2::new(Ivl::from(self.from.x), Ivl::from(self.from.y));
        let [first, last] = out.map(|out| {
            out.map(|out| End {
                at: if out < 0.0 { 0.0 } else { self.length },
                out,
            })
        });
        let seen = Seen {
            spans: |s, t| spans_read(curve, [s, t]),
            point: |t| {
                let p = curve.point_over(Ivl::from(t));
                self.turned(Vec2::new(p.x - from.x, p.y - from.y))
            },
            part: |s, t| {
                let jet = curve.enclose_jet_over(s, t);
                let [d] = jet.d;
                let at = Vec2::new(jet.point.x - from.x, jet.point.y - from.y);
                Some([self.turned(at), self.turned(d)])
            },
        };
        let way = (self.length, self.zone);
        keeps_off(way, over, [first, last], &seen, budget, stop)
    }

    /// Whether `p` is further than the zone from the way.
    fn is_clear_of_point(&self, p: Point2) -> bool {
        let v = p - self.from;
        let on = self.along * v.dot(self.along).clamp(0.0, self.length);
        (v - on).length() > self.zone
    }
}

/// An end of a straight way that a curve ends at too: where along the way it lies, and which way along is out
/// of the way there, `0.0` where the way goes on or turns, and so none is.
#[derive(Clone, Copy)]
struct End {
    at: f64,
    out: f64,
}

impl End {
    /// Whether a curve that starts at `(x, y)`, beside this end, and runs on with a derivative in `(dx, dy)`,
    /// meets the way within `zone` of the end or not at all. Both are along the way and across it.
    ///
    /// It runs outward all the way, or its distance across grows or falls all the way. Then it meets the line
    /// of the way once at most: where what it starts off on the other side is used up.
    fn leaves(self, zone: f64, [x, y]: [Ivl; 2], [dx, dy]: [Ivl; 2]) -> bool {
        let inward = Ivl::from(-self.out);
        // how far into the way from the end, and how fast further in; either way is where none is out
        let either = |v: Ivl| Ivl::new(0.0, v.lo.abs().max(v.hi.abs()));
        let from = x - Ivl::from(self.at);
        let (from, speed) = if self.out == 0.0 {
            (either(from), either(dx))
        } else {
            (from * inward, dx * inward)
        };
        if speed.hi < 0.0 && from.hi <= zone {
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
        let reach = from + back / dy * Ivl::new(0.0, speed.hi.max(0.0));
        y.lo > 0.0 || reach.hi <= zone
    }
}

/// A curve as it is seen from a straight way.
struct Seen<S, P, D> {
    /// The spans read for it over a part.
    spans: S,
    /// A point of it, along the way and across it.
    point: P,
    /// A part of it, and its derivative there; `None` where that part is clear of the way otherwise.
    part: D,
}

/// Whether a curve over `over` is proved to keep off a way `length` long ([`Way::is_clear_of`]), but at the
/// `ends` of it that are ends of the way.
fn keeps_off(
    (length, zone): (f64, f64),
    over: Extent1d,
    [first, last]: [Option<End>; 2],
    seen: &Seen<
        impl Fn(f64, f64) -> usize,
        impl Fn(f64) -> [Ivl; 2],
        impl Fn(f64, f64) -> Option<[[Ivl; 2]; 2]>,
    >,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut parts = vec![[over.min(), over.max()]];
    while let Some([s, t]) = parts.pop() {
        pay((seen.spans)(s, t), budget, stop)?;
        let Some([[x, y], d]) = (seen.part)(s, t) else {
            continue;
        };
        if x.hi < 0.0 || x.lo > length || y.hi < 0.0 || y.lo > 0.0 {
            continue;
        }
        // each end of the curve this part reaches, and the sense of the parameter away from it
        let reached = [
            (first, s <= over.min(), s, 1.0),
            (last, t >= over.max(), t, -1.0),
        ];
        let mut left = false;
        for (end, here, at, on) in reached {
            let Some(end) = end.filter(|_| here && !left) else {
                continue;
            };
            pay((seen.spans)(at, at), budget, stop)?;
            left = end.leaves(zone, (seen.point)(at), d.map(|d| d * Ivl::from(on)));
        }
        if left {
            continue;
        }
        let mid = 0.5 * (s + t);
        let small = x.hi - x.lo <= zone && y.hi - y.lo <= zone;
        if small || !(s < mid && mid < t) {
            return Ok(false);
        }
        parts.extend([[mid, t], [s, mid]]);
    }
    Ok(true)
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

/// A region of a face: its outer loop and the holes in it, each read.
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

/// `loops` on the face `f` shared out to the two or more regions they bound; `None` where they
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
