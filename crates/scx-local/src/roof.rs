// Written for solidcorex. Apache-2.0.
//! The roof route of the draft (task `CO30`): a right prism whose sides are all drafted inward
//! about its floor until they meet over it, so that the top face is consumed. The planes run
//! on to their ridges and the top is dropped.
//!
//! **Where it applies.** [`draft_faces`](crate::draft_faces) reads the front below on every draft
//! of a body that is a right prism over its floor, before anything is built, and takes this route
//! where the front has closed by the top: two flat faces not drafted, the floor in the neutral
//! plane facing against the pull and the top parallel to it, one loop each, every other face a
//! drafted vertical side with one edge on the floor, every vertex on the floor or the top. A net is
//! flat where [`Face::outward_flat`](scx_brep::Face::outward_flat) reads it so, a side by the net it
//! is drafted to, which its face keeps (issue #1241). The
//! prism is a lump: what else the body holds is not read and stays as it is, and a draft of
//! several lumps' sides reads each by itself (row `PF8395`). Any
//! other prism or draft is the replacement's, and so is a prism whose ridges pass the top (the top
//! survives, or splits) or whose front has no reading (two neighbouring sides in one plane): one
//! route per case, and no refusal is asked again here. Sides that close exactly at the top (task
//! `PF3214`: a 40 x 40 x 25 block's sides at `atan 0.8` meet in an apex on the top, a 60 x 40 one's
//! in a ridge along it) are this route's: the front's last event is at the top's height within the
//! zone and leaves nothing, so the top has no area and goes. An event over the top, by
//! however little, is taken only where the front left at the top is itself points or ridges at
//! the contact tolerance, its rounding included (pin #33076, `contact_reach`): a top 9.9e-6 wide
//! has no edges to keep, however far over it the planes meet, and a square one 10.1e-6 wide
//! stays. An event at the top or under it within the zone is read by the same rule, on the front at
//! its own height.
//!
//! **Where such a roof ends.** Its places are drawn in a few ways: on the top, at the middles of
//! its corners that are within that tolerance of each other, joined all together or the nearest
//! two first; and where the planes meet, at the event's own height. Where that is over the top the
//! top must be no wider than the tolerance: an end is not moved up off a wider one. On the top
//! itself its width decides nothing, since a path of thin strips that turns can end on a bent
//! tree wider than that. Each way is held to the same conditions. No two places are within the tolerance. The top's
//! sides run round a tree of the places, each ridge once each way. Each corner lies within the
//! tolerance of its place, and each place within the approximation tolerance of the drafted planes
//! that meet there, on which its edges are written. A chain of corners, each near the next, can
//! span more than the tolerance (a regular heptagon of sides 0.9 of it is 1.04 of it from middle
//! to corner), so these two limits are asked of every corner and plane also where all the short
//! edges come to one place. Of the ways that hold, the one that stands nearest its corners and planes is the
//! roof; none depends on where the loop starts. Any other top is left to the replacement, a
//! triangle of sides 1.4 of the tolerance too, whose planes meet less than the tolerance above it.
//!
//! **The roof.** With `d` the height over the floor, each drafted side is the line of its
//! floor edge moved into the floor polygon by `s d` (`s` from its drafted plane: `tan theta`
//! for a vertical side), so the body's section at height `d` is the floor polygon with each
//! side moved parallel to itself: the wavefront of the (weighted) straight skeleton
//! (Aichholzer, Alberts, Aurenhammer and Gärtner, *A novel type of skeleton for polygons*,
//! 1995; Felkel and Obdržálek, *Straight skeleton implementation*, 1998; Eppstein and
//! Erickson, *Raising roofs, crashing cycles, and playing pool*, 1999). The wavefront is run
//! event by event: between events every vertex moves on the line where its two planes meet,
//! an edge whose length reaches 0 is an edge event and a reflex vertex that reaches another
//! edge is a split event; the first is the earliest candidate over the whole front (the pin
//! has no such route: it refuses these drafts, `OffsetRefused`). All events at one height are
//! resolved together on the front's points there: coincident neighbours merge, a vertex on a
//! non-adjacent edge or vertex pinches its loop in two, and a loop of no area is a ridge
//! (each of its edges against the one running back over it) and ends.
//!
//! **What is checked** before the body is written (refused as
//! [`DraftUnsupported::Roof`](crate::DraftUnsupported) otherwise): every side's face chains
//! into one ring that does not run across itself, every ring corner lies on its drafted plane to
//! the resolution, every ring's area seen along the pull is positive and they add up to the
//! floor's (so the roof is a graph over the floor, each point under one face: every ridge is run
//! once each way, so the rings' turns about a point add up to 1, and one that does not cross
//! itself takes none away), and every ridge is under the top or on it within the zone. The body is
//! then written by editing the input: the sides keep their ids with their new planes and
//! loops, the floor is untouched, each vertical edge becomes the skeleton arc from its floor
//! corner, and the top with its edges and vertices is removed.
//!
//! **What is said** (row `PF7500`, Brett's D128). The top is always lost here, so there is
//! always one warning ([`lost_top`]): [`WarningKind::EndedShort`] where the highest ridge or
//! apex is under the top by more than the zone, else [`WarningKind::FaceUsedUp`].

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Ended, Event, Mm, Proofs, Report, Warning, WarningKind};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Origin, RegionId, VertexId,
    VertexRecord, flat_surface_by,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Plane, Surface};

use crate::draft::{DraftUnsupported, Drafted, out_side};
use crate::error::{LocalDefect, LocalError};
use crate::runs_on::Meter;

type P2 = [f64; 2];

/// A side's line at height `d`: `n . p = c + s d`, `n` the unit normal into the floor.
#[derive(Clone, Copy)]
struct Ln {
    n: P2,
    c: f64,
    s: f64,
}

impl Ln {
    /// The line's direction, the floor on its left.
    const fn dir(&self) -> P2 {
        [self.n[1], -self.n[0]]
    }
}

/// A wavefront vertex: the side leaving it and the skeleton node its arc started at.
#[derive(Clone, Copy)]
struct Wv {
    out: usize,
    node: usize,
}

/// Groups of front vertices at one point during an event's resolution.
#[derive(Clone)]
struct Group {
    inl: usize,
    out: usize,
    at: P2,
    /// The front vertices that end here, each with the side before it.
    ends: Vec<(usize, Wv)>,
    /// Whether the group is an event (its vertices end and a new one starts).
    event: bool,
    /// The node it started at, when it is not an event.
    node: usize,
}

/// The skeleton being built.
struct Skel {
    lines: Vec<Ln>,
    /// Nodes `(x, y, d)`; the first are the floor corners.
    nodes: Vec<[f64; 3]>,
    /// Per side, its ring's directed pieces `(from, to)`.
    pieces: BTreeMap<usize, Vec<(usize, usize)>>,
    tol: f64,
    work: u64,
}

/// Places drawn for a loop's corners at height `d`: each corner's, by a corner's number, and where
/// they are.
struct Drawn {
    d: f64,
    place: Vec<usize>,
    at: BTreeMap<usize, P2>,
}

/// Places that hold: the sides' runs `(side, from, to)` from place to place, and the farthest
/// corner from its place or place from its planes, in parts of what each is allowed.
struct Stands {
    off: f64,
    runs: Vec<(usize, usize, usize)>,
}

/// Why the front was not run on to its end.
enum Halt {
    /// It has no reading here: neighbouring sides in one plane, or a loop left with no corner
    /// of its own.
    Unread,
    Failed(LocalError),
}

impl From<LocalError> for Halt {
    fn from(e: LocalError) -> Self {
        Self::Failed(e)
    }
}

/// The reading of the front of one lump's walls ([`roof_draft`]).
const FRONT: &str = "draft: roof";

/// What the roof route has for a draft.
pub(crate) enum Roof {
    /// The top is consumed: the roof.
    Built(Box<Done<Drafted>>),
    /// Not this route's case.
    No,
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dist(a: P2, b: P2) -> f64 {
    let d = sub(a, b);
    fmath::hypot(d[0], d[1])
}

/// Points by their coordinates: an order that does not depend on where a loop of them starts.
fn by_coordinates(a: &P2, b: &P2) -> Ordering {
    a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1]))
}

/// The first of `pts` by their coordinates, to measure the others from: about a far origin the
/// rounding of a sum or a product of coordinates is more than a small top's own size allows.
fn origin(pts: &[P2]) -> P2 {
    pts.iter()
        .copied()
        .min_by(by_coordinates)
        .unwrap_or_default()
}

/// The sum of `xs`, the same to the last bit in whatever order they come.
fn total(xs: impl Iterator<Item = f64>) -> f64 {
    let mut xs: Vec<f64> = xs.collect();
    xs.sort_by(f64::total_cmp);
    xs.into_iter().sum()
}

/// The mean of `pts`, the same to the last bit in whatever order they come, its rounding that of
/// their distances from each other and not from the origin.
fn middle(pts: &[P2]) -> P2 {
    let from = origin(pts);
    let n = pts.len().max(1) as f64;
    [
        from[0] + total(pts.iter().map(|p| p[0] - from[0])) / n,
        from[1] + total(pts.iter().map(|p| p[1] - from[1])) / n,
    ]
}

/// Twice the signed area of a ring.
fn area2(pts: &[P2]) -> f64 {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| cross(*a, *b))
        .sum()
}

/// Whether the ring over `pts` runs across itself: two of its sides cross, the ends of each more
/// than `tol` off the other's line, on both sides of it. A ring that only touches itself or runs
/// back along itself is not found.
///
/// # Errors
///
/// [`LocalError::Stopped`], asked for at each side.
fn crosses_itself(pts: &[P2], tol: f64, stop: &Stop) -> Result<bool, LocalError> {
    let sides: Vec<[P2; 2]> = (pts.iter().copied())
        .zip(pts.iter().copied().cycle().skip(1))
        .map(|(a, b)| [a, b])
        .collect();
    let parts = |[a, b]: [P2; 2], of: [P2; 2]| {
        let along = sub(b, a);
        let far = tol * fmath::hypot(along[0], along[1]);
        let [p, q] = of.map(|p| cross(along, sub(p, a)));
        (p > far && q < -far) || (p < -far && q > far)
    };
    for (i, &a) in sides.iter().enumerate() {
        stop.check().map_err(|_| LocalError::Stopped)?;
        let mut later = sides.iter().skip(i + 2);
        if later.any(|&b| parts(a, b) && parts(b, a)) {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Skel {
    fn line(&self, i: usize) -> Result<Ln, LocalError> {
        self.lines.get(i).copied().ok_or_else(defect)
    }

    /// Where the lines `a` and `b` meet at height `d`; `None` for parallel lines.
    fn meet(&self, a: usize, b: usize, d: f64) -> Result<Option<P2>, LocalError> {
        let (la, lb) = (self.line(a)?, self.line(b)?);
        let det = cross(la.n, lb.n);
        if det.abs() < 1e-12 {
            return Ok(None);
        }
        let (ra, rb) = (la.c + la.s * d, lb.c + lb.s * d);
        Ok(Some([
            (ra * lb.n[1] - rb * la.n[1]) / det,
            (la.n[0] * rb - lb.n[0] * ra) / det,
        ]))
    }

    fn node_at(&mut self, at: P2, d: f64, since: usize) -> usize {
        let found = self
            .nodes
            .iter()
            .enumerate()
            .skip(since)
            .find(|(_, q)| dist([q[0], q[1]], at) <= self.tol)
            .map(|(i, _)| i);
        found.unwrap_or_else(|| {
            self.nodes.push([at[0], at[1], d]);
            self.nodes.len() - 1
        })
    }

    fn piece(&mut self, side: usize, from: usize, to: usize) {
        if from != to {
            self.pieces.entry(side).or_default().push((from, to));
        }
    }

    /// Ends the arc of the vertex between `inl` and `v.out` at `node`.
    fn end(&mut self, inl: usize, v: Wv, node: usize) {
        self.piece(inl, v.node, node);
        self.piece(v.out, node, v.node);
    }

    /// The earliest event over every loop after `t`, `None` for none.
    fn next_event(&mut self, loops: &[Vec<Wv>], t: f64, stop: &Stop) -> Result<Option<f64>, Halt> {
        let mut best: Option<f64> = None;
        let mut take = |h: f64| {
            if h.is_finite() && h > t {
                best = Some(best.map_or(h, |b| b.min(h)));
            }
        };
        for lp in loops {
            let k = lp.len();
            let mut at0 = Vec::with_capacity(k);
            let mut at1 = Vec::with_capacity(k);
            for j in 0..k {
                let inl = lp.get((j + k - 1) % k).ok_or_else(defect)?.out;
                let out = lp.get(j).ok_or_else(defect)?.out;
                let (Some(p0), Some(p1)) = (self.meet(inl, out, t)?, self.meet(inl, out, t + 1.0)?)
                else {
                    return Err(Halt::Unread);
                };
                at0.push(p0);
                at1.push(sub(p1, p0));
            }
            for j in 0..k {
                stop.check().map_err(|_| LocalError::Stopped)?;
                self.work += 1;
                let jn = (j + 1) % k;
                let e = self.line(lp.get(j).ok_or_else(defect)?.out)?;
                let (p, v) = (
                    at0.get(j).ok_or_else(defect)?,
                    at1.get(j).ok_or_else(defect)?,
                );
                let (q, w) = (
                    at0.get(jn).ok_or_else(defect)?,
                    at1.get(jn).ok_or_else(defect)?,
                );
                // Edge event: the edge's length along its direction reaches 0.
                let l0 = dot(sub(*q, *p), e.dir());
                let l1 = dot(sub(*w, *v), e.dir());
                if l1 < -1e-12 {
                    take(t - l0 / l1);
                }
                // Split event: a reflex vertex reaches another edge's segment.
                let inl = self.line(lp.get((j + k - 1) % k).ok_or_else(defect)?.out)?;
                if cross(inl.dir(), e.dir()) >= 0.0 {
                    continue;
                }
                for m in 0..k {
                    let mn = (m + 1) % k;
                    if m == j || mn == j {
                        continue;
                    }
                    self.work += 1;
                    let f = self.line(lp.get(m).ok_or_else(defect)?.out)?;
                    let g0 = dot(f.n, *p) - f.c - f.s * t;
                    let g1 = dot(f.n, *v) - f.s;
                    if g1 >= -1e-12 {
                        continue;
                    }
                    let h = t - g0 / g1;
                    let x = [p[0] + v[0] * (h - t), p[1] + v[1] * (h - t)];
                    let (a, da) = (
                        at0.get(m).ok_or_else(defect)?,
                        at1.get(m).ok_or_else(defect)?,
                    );
                    let (b, db) = (
                        at0.get(mn).ok_or_else(defect)?,
                        at1.get(mn).ok_or_else(defect)?,
                    );
                    let a = [a[0] + da[0] * (h - t), a[1] + da[1] * (h - t)];
                    let b = [b[0] + db[0] * (h - t), b[1] + db[1] * (h - t)];
                    let len = dot(sub(b, a), f.dir());
                    let u = dot(sub(x, a), f.dir());
                    if u >= -self.tol && u <= len + self.tol {
                        take(h);
                    }
                }
            }
        }
        Ok(best)
    }

    /// The corners of `lp` at height `d`.
    fn corners(&self, lp: &[Wv], d: f64) -> Result<Vec<P2>, Halt> {
        let k = lp.len();
        let mut pts = Vec::with_capacity(k);
        for j in 0..k {
            let inl = lp.get((j + k - 1) % k).ok_or_else(defect)?.out;
            let out = lp.get(j).ok_or_else(defect)?.out;
            pts.push(self.meet(inl, out, d)?.ok_or(Halt::Unread)?);
        }
        Ok(pts)
    }

    /// Whether `loops` can be points and ridges at height `top`, by their areas alone: a loop
    /// whose every edge lies within `reach` of its ridge has at most `reach` times its length
    /// (doubled here for the ridge's ends). Linear in the corners, where [`Skel::ends_on_top`]
    /// is not: the tops of nearly all drafts end here.
    fn thin(&self, loops: &[Vec<Wv>], top: f64, reach: f64) -> Result<bool, Halt> {
        for lp in loops {
            let pts = self.corners(lp, top)?;
            // From the loop's own corner: about a far origin the products' rounding alone is more
            // area than a point has (a 40 x 40 x 25 block's sides at `atan 0.8`).
            let from = origin(&pts);
            let edges = || pts.iter().zip(pts.iter().cycle().skip(1));
            let span = total(edges().map(|(a, b)| dist(*a, *b)));
            let area2 = total(edges().map(|(a, b)| cross(sub(*a, from), sub(*b, from))));
            if area2.abs() > 4.0 * reach * span {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The loops of `lp` after its events at height `d`, its ended vertices' arcs and its
    /// ridges written.
    fn resolve(&mut self, lp: &[Wv], d: f64, out: &mut Vec<Vec<Wv>>) -> Result<(), Halt> {
        let k = lp.len();
        let since = self.nodes.len();
        let pts = self.corners(lp, d)?;
        let tol = self.tol;
        let near = |a: usize, b: usize| -> bool {
            matches!((pts.get(a), pts.get(b)), (Some(p), Some(q)) if dist(*p, *q) <= tol)
        };
        // A run starts where a vertex is apart from the one before it.
        let Some(start) = (0..k).find(|&j| !near(j, (j + k - 1) % k)) else {
            // The whole loop closes to a point.
            let at = *pts.first().ok_or_else(defect)?;
            let node = self.node_at(at, d, since);
            for j in 0..k {
                let inl = lp.get((j + k - 1) % k).ok_or_else(defect)?.out;
                self.end(inl, *lp.get(j).ok_or_else(defect)?, node);
            }
            return Ok(());
        };
        let mut groups: Vec<Group> = Vec::new();
        for step in 0..k {
            let j = (start + step) % k;
            let v = *lp.get(j).ok_or_else(defect)?;
            let at = *pts.get(j).ok_or_else(defect)?;
            let inl = lp.get((j + k - 1) % k).ok_or_else(defect)?.out;
            if step > 0 && near(j, (j + k - 1) % k) {
                let g = groups.last_mut().ok_or_else(defect)?;
                g.out = v.out;
                g.ends.push((inl, v));
                g.event = true;
            } else {
                groups.push(Group {
                    inl,
                    out: v.out,
                    at,
                    ends: vec![(inl, v)],
                    event: false,
                    node: v.node,
                });
            }
        }
        self.pinch(groups, d, since, out)
    }

    /// Splits a loop of groups where it touches itself, and writes each piece.
    fn pinch(
        &mut self,
        mut groups: Vec<Group>,
        d: f64,
        since: usize,
        out: &mut Vec<Vec<Wv>>,
    ) -> Result<(), Halt> {
        let g = groups.len();
        // The first touch: a group on a non-adjacent group, or inside a non-adjacent edge.
        let mut touch: Option<(usize, usize)> = None;
        'find: for a in 0..g {
            let pa = groups.get(a).ok_or_else(defect)?.at;
            for b in 0..g {
                self.work += 1;
                let bn = (b + 1) % g;
                if b == a {
                    continue;
                }
                let (pb, pc) = (
                    groups.get(b).ok_or_else(defect)?.at,
                    groups.get(bn).ok_or_else(defect)?.at,
                );
                let adjacent = (a + 1) % g == b || (b + 1) % g == a;
                if !adjacent && dist(pa, pb) <= self.tol {
                    touch = Some((a, b));
                    break 'find;
                }
                // Inside the edge from b to bn, away from its ends.
                let e = sub(pc, pb);
                let len = fmath::hypot(e[0], e[1]);
                if len <= 2.0 * self.tol || bn == a {
                    continue;
                }
                let u = dot(sub(pa, pb), e) / len;
                let off = cross(e, sub(pa, pb)).abs() / len;
                if off <= self.tol && u > self.tol && u < len - self.tol {
                    let side = groups.get(b).ok_or_else(defect)?.out;
                    groups.insert(
                        b + 1,
                        Group {
                            inl: side,
                            out: side,
                            at: pa,
                            ends: Vec::new(),
                            event: true,
                            node: 0,
                        },
                    );
                    let a = if a > b { a + 1 } else { a };
                    touch = Some((a, b + 1));
                    break 'find;
                }
            }
        }
        if let Some((a, b)) = touch {
            let (a, b) = (a.min(b), a.max(b));
            let ga = groups.get(a).cloned().ok_or_else(defect)?;
            let gb = groups.get(b).cloned().ok_or_else(defect)?;
            let mut ends = ga.ends.clone();
            ends.extend(gb.ends.iter().copied());
            // Piece one: from a's pinch through the groups between a and b.
            let mut one = vec![Group {
                inl: gb.inl,
                out: ga.out,
                at: ga.at,
                ends,
                event: true,
                node: 0,
            }];
            one.extend(groups.get(a + 1..b).unwrap_or_default().iter().cloned());
            let mut two = vec![Group {
                inl: ga.inl,
                out: gb.out,
                at: ga.at,
                ends: Vec::new(),
                event: true,
                node: 0,
            }];
            two.extend(groups.get(b + 1..).unwrap_or_default().iter().cloned());
            two.extend(groups.get(..a).unwrap_or_default().iter().cloned());
            self.pinch(one, d, since, out)?;
            return self.pinch(two, d, since, out);
        }
        // No touch left: write the events' nodes and arcs.
        let mut nodes = Vec::with_capacity(g);
        for gr in &groups {
            if gr.event {
                let node = self.node_at(gr.at, d, since);
                for &(inl, v) in &gr.ends {
                    self.end(inl, v, node);
                }
                nodes.push(node);
            } else {
                nodes.push(gr.node);
            }
        }
        let pts: Vec<P2> = groups.iter().map(|gr| gr.at).collect();
        let span: f64 = pts
            .iter()
            .zip(pts.iter().cycle().skip(1))
            .map(|(a, b)| dist(*a, *b))
            .sum();
        if g <= 2 || area2(&pts).abs() <= self.tol * span {
            // A ridge: each edge of the loop, against the one running back over it.
            for i in 0..g {
                let gr = groups.get(i).ok_or_else(defect)?;
                if !gr.event {
                    return Err(Halt::Unread);
                }
                let (from, to) = (
                    *nodes.get(i).ok_or_else(defect)?,
                    *nodes.get((i + 1) % g).ok_or_else(defect)?,
                );
                self.piece(gr.out, to, from);
            }
            return Ok(());
        }
        let mut lp = Vec::with_capacity(g);
        for (gr, &node) in groups.iter().zip(&nodes) {
            if self.meet(gr.inl, gr.out, d)?.is_none() {
                return Err(Halt::Unread);
            }
            lp.push(Wv { out: gr.out, node });
        }
        out.push(lp);
        Ok(())
    }

    /// Ends the arcs of loop `lp` on the top, at height `top`, and whether they can: only a loop
    /// that is points and ridges there at the contact tolerance `reach` (module docs). Every place
    /// is settled before a node is written, and none by the corner the loop starts at. A place
    /// within `reach` of another loop's, its nodes from `since` on, is not ended either: the two
    /// would be one point of the top where the front had split under it, with a ridge running up
    /// to each.
    ///
    /// The places can be drawn in several ways ([`Skel::draws`]). All are drawn, each is held to
    /// the same conditions ([`Skel::stands`]), and of those that hold the one is written whose
    /// farthest corner or plane is nearest, in parts of what is allowed it: no way is another's
    /// fallback.
    fn ends_on_top(
        &mut self,
        lp: &[Wv],
        (top, h): (f64, f64),
        (reach, near): (f64, f64),
        since: usize,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let pts = self.corners(lp, top)?;
        let mut best: Option<(Stands, Drawn)> = None;
        for drawn in self.draws(lp, &pts, (top, h), reach, stop)? {
            let stands = self.stands(lp, top, (reach, near, since), (&pts, &drawn))?;
            if let Some(s) = stands
                && best.as_ref().is_none_or(|(b, _)| s.off < b.off)
            {
                best = Some((s, drawn));
            }
        }
        let Some((stands, drawn)) = best else {
            return Ok(false);
        };
        self.write(lp, &stands.runs, &drawn)?;
        Ok(true)
    }

    /// The ways to draw the places of loop `lp`, its corners at `pts` on the top: at their
    /// corners' middles there, joined all of a round together or the nearest two first; and at the
    /// front's own event at height `h`, at the middles of the corners there or where the planes
    /// themselves meet. An event over the top is asked only of a top no wider than `reach`: from
    /// a wider one no end is moved up, however near its corners the planes meet over it. On the top
    /// the width bars nothing: the hull of a bent tree of thin strips is wide, and
    /// [`Skel::stands`] decides. Near corners may be a chain longer than `reach`; `stands` holds
    /// each of them to its own distance.
    fn draws(
        &mut self,
        lp: &[Wv],
        pts: &[P2],
        (top, h): (f64, f64),
        reach: f64,
        stop: &Stop,
    ) -> Result<Vec<Drawn>, Halt> {
        let mut out = Vec::new();
        for nearest in [false, true] {
            let (place, at) = self.places(pts, reach, nearest, stop)?;
            out.push(Drawn { d: top, place, at });
        }
        if h > top && self.width(pts) > reach {
            return Ok(out);
        }
        let met = self.corners(lp, h)?;
        let (place, at) = self.places(&met, reach, true, stop)?;
        out.push(Drawn { d: h, place, at });
        // Where the planes meet: a run of near corners at its first, or, where the whole loop is
        // one run, at any of them.
        let k = met.len();
        let near = |j: usize| -> bool {
            matches!((met.get(j), met.get((j + k - 1) % k)), (Some(p), Some(q)) if dist(*p, *q) <= reach)
        };
        if let Some(start) = (0..k).find(|&j| !near(j)) {
            let mut place = vec![start; k];
            let mut at = BTreeMap::new();
            let mut first = start;
            for j in (start..k).chain(0..start) {
                if !near(j) {
                    first = j;
                    at.insert(j, *met.get(j).ok_or_else(defect)?);
                }
                *place.get_mut(j).ok_or_else(defect)? = first;
            }
            out.push(Drawn { d: h, place, at });
        } else {
            let mut one = met;
            one.sort_by(by_coordinates);
            out.extend(one.into_iter().map(|p| Drawn {
                d: h,
                place: vec![0; k],
                at: BTreeMap::from([(0, p)]),
            }));
        }
        Ok(out)
    }

    /// The least width of the corners `pts`: across the line of some two of them, as the least
    /// width of a polygon is across a side of its hull. Each two are taken in the order of their
    /// coordinates, not of the loop: the products' rounding is another from the pair's other end.
    fn width(&mut self, pts: &[P2]) -> f64 {
        self.work += (pts.len() * pts.len() * pts.len()) as u64;
        let mut pts = pts.to_vec();
        pts.sort_by(by_coordinates);
        let mut least = f64::INFINITY;
        for (i, &p) in pts.iter().enumerate() {
            for &q in pts.iter().skip(i + 1) {
                let len = dist(p, q);
                if len > 0.0 {
                    let across = pts.iter().map(|&x| cross(sub(q, p), sub(x, p)) / len);
                    let (lo, hi) =
                        across.fold((0.0_f64, 0.0_f64), |(lo, hi), u| (lo.min(u), hi.max(u)));
                    least = least.min(hi - lo);
                }
            }
        }
        if least.is_finite() { least } else { 0.0 }
    }

    /// Each corner's place, by the first corner of it, and where the places are: the middles of
    /// their corners, no two within `reach`. Neighbouring corners are joined first and then the
    /// places, all of a round together; or, `nearest`, only the nearest two of a round, pairs
    /// equally near together. Neither depends on where the loop starts.
    fn places(
        &mut self,
        pts: &[P2],
        reach: f64,
        nearest: bool,
        stop: &Stop,
    ) -> Result<(Vec<usize>, BTreeMap<usize, P2>), Halt> {
        let k = pts.len();
        let mut place: Vec<usize> = (0..k).collect();
        let mut one: Vec<(usize, usize)> = Vec::new();
        if !nearest {
            for (j, p) in pts.iter().enumerate() {
                let next = (j + 1) % k;
                if dist(*p, *pts.get(next).ok_or_else(defect)?) <= reach {
                    one.push((j, next));
                }
            }
        }
        loop {
            stop.check().map_err(|_| LocalError::Stopped)?;
            for (a, b) in one.drain(..) {
                let (a, b) = (
                    *place.get(a).ok_or_else(defect)?,
                    *place.get(b).ok_or_else(defect)?,
                );
                for x in &mut place {
                    if *x == a.max(b) {
                        *x = a.min(b);
                    }
                }
            }
            let mut corners: BTreeMap<usize, Vec<P2>> = BTreeMap::new();
            for (&x, &p) in place.iter().zip(pts) {
                corners.entry(x).or_default().push(p);
            }
            let at: BTreeMap<usize, P2> = corners.iter().map(|(&x, c)| (x, middle(c))).collect();
            let mut within = reach;
            for (&a, &p) in &at {
                for (&b, &q) in at.range(a + 1..) {
                    self.work += 1;
                    let d = dist(p, q);
                    if nearest && d < within {
                        one.clear();
                        within = d;
                    }
                    if d <= within {
                        one.push((a, b));
                    }
                }
            }
            if one.is_empty() {
                return Ok((place, at));
            }
        }
    }

    /// Whether loop `lp`, its corners at `pts` on the top, can end at `drawn`'s places: no two
    /// within `reach`, its sides running round a tree of them, each corner within `reach` of its
    /// place in space, and each place within `near` of the planes that come to it. Writes nothing.
    fn stands(
        &mut self,
        lp: &[Wv],
        top: f64,
        (reach, near, since): (f64, f64, usize),
        (pts, Drawn { d, place, at }): (&[P2], &Drawn),
    ) -> Result<Option<Stands>, Halt> {
        let k = lp.len();
        // An edge between two places so near would be under the resolution.
        for (&a, &p) in at {
            self.work += at.len() as u64;
            if at.range(a + 1..).any(|(_, &q)| dist(p, q) <= reach) {
                return Ok(None);
            }
        }
        // Each side's runs from place to place, through every place it passes (none is within
        // `reach` of another, so none of its ends).
        let mut runs: Vec<(usize, usize, usize)> = Vec::new();
        for (j, v) in lp.iter().enumerate() {
            let from = *place.get(j).ok_or_else(defect)?;
            let to = *place.get((j + 1) % k).ok_or_else(defect)?;
            if from == to {
                continue;
            }
            let p = *at.get(&from).ok_or_else(defect)?;
            let e = sub(*at.get(&to).ok_or_else(defect)?, p);
            let len = fmath::hypot(e[0], e[1]);
            let mut passed: Vec<(f64, usize)> = Vec::new();
            for (&x, &q) in at {
                self.work += 1;
                let u = dot(sub(q, p), e) / len;
                let off = cross(e, sub(q, p)).abs() / len;
                if x != from && x != to && off <= reach && u > 0.0 && u < len {
                    passed.push((u, x));
                }
            }
            passed.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut last = from;
            for x in passed.into_iter().map(|(_, x)| x).chain([to]) {
                runs.push((v.out, last, x));
                last = x;
            }
        }
        // Points and ridges: the runs go round a tree, each of its edges once each way.
        let ways: BTreeSet<(usize, usize)> = runs.iter().map(|&(_, a, b)| (a, b)).collect();
        if ways.len() != runs.len()
            || ways.len() + 2 != 2 * at.len()
            || ways.iter().any(|&(a, b)| !ways.contains(&(b, a)))
        {
            return Ok(None);
        }
        // Each corner by its place, and each place on the planes of every side that comes to it.
        let mut off = 0.0_f64;
        let mut meets: Vec<(usize, usize)> = Vec::new();
        for (j, (p, &x)) in pts.iter().zip(place).enumerate() {
            let out = dist(*p, *at.get(&x).ok_or_else(defect)?);
            let out = fmath::hypot(out, d - top);
            let within = out <= reach;
            if !within {
                return Ok(None);
            }
            off = off.max(out / reach);
            meets.extend(beside(lp, j)?.map(|side| (side, x)));
        }
        meets.extend(runs.iter().flat_map(|&(side, a, b)| [(side, a), (side, b)]));
        for (side, x) in meets {
            let l = self.line(side)?;
            let q = *at.get(&x).ok_or_else(defect)?;
            let out = (dot(l.n, q) - l.c - l.s * d).abs() / fmath::hypot(1.0, l.s);
            let within = out <= near;
            if !within {
                return Ok(None);
            }
            off = off.max(out / near);
        }
        let others = self.nodes.get(since..).unwrap_or_default();
        self.work += (others.len() * at.len()) as u64;
        if at
            .values()
            .any(|&p| others.iter().any(|q| dist(p, [q[0], q[1]]) <= reach))
        {
            return Ok(None);
        }
        Ok(Some(Stands { off, runs }))
    }

    /// Writes the end of loop `lp` at `drawn`'s places: their nodes, the corners' arcs and the
    /// ridges `runs`.
    fn write(
        &mut self,
        lp: &[Wv],
        runs: &[(usize, usize, usize)],
        Drawn { d, place, at }: &Drawn,
    ) -> Result<(), Halt> {
        let mut node: BTreeMap<usize, usize> = BTreeMap::new();
        for (&x, q) in at {
            node.insert(x, self.nodes.len());
            self.nodes.push([q[0], q[1], *d]);
        }
        for (j, x) in place.iter().enumerate() {
            let v = *lp.get(j).ok_or_else(defect)?;
            self.end(beside(lp, j)?[0], v, *node.get(x).ok_or_else(defect)?);
        }
        for &(side, a, b) in runs {
            let (a, b) = (
                *node.get(&a).ok_or_else(defect)?,
                *node.get(&b).ok_or_else(defect)?,
            );
            self.piece(side, b, a);
        }
        Ok(())
    }

    /// Runs the front from the floor, event by event, and whether it has closed by the top at
    /// height `top`, `reach` the contact tolerance and its rounding, `near` the approximation
    /// tolerance (module docs).
    fn closes(&mut self, top: f64, reach: f64, near: f64, stop: &Stop) -> Result<bool, Halt> {
        let (n, tol) = (self.lines.len(), self.tol);
        let mut loops: Vec<Vec<Wv>> = vec![(0..n).map(|i| Wv { out: i, node: i }).collect()];
        let mut t = 0.0;
        let mut rounds = 0;
        while !loops.is_empty() {
            stop.check().map_err(|_| LocalError::Stopped)?;
            rounds += 1;
            if rounds > 4 * n + 8 {
                return Err(Halt::Unread);
            }
            let h = self.next_event(&loops, t, stop)?.ok_or(Halt::Unread)?;
            // An event over the top, by however little, or at its height within the zone (task
            // `PF3214`): the corners there decide, not the event's point. Where they are one point
            // or one ridge at the contact tolerance the top has no edges to keep, and the roof ends
            // on it; any other top survives.
            if h >= top - tol {
                let on = top.min(h);
                if !self.thin(&loops, on, reach)? {
                    return Ok(false);
                }
                let since = self.nodes.len();
                for lp in &loops {
                    if !self.ends_on_top(lp, (on, h), (reach, near), since, stop)? {
                        return Ok(false);
                    }
                }
                return Ok(true);
            }
            let mut next = Vec::new();
            for lp in &loops {
                self.resolve(lp, h, &mut next)?;
            }
            loops = next;
            t = h;
        }
        Ok(true)
    }
}

/// The two sides that meet at corner `j` of loop `lp`, the one before it first.
fn beside(lp: &[Wv], j: usize) -> Result<[usize; 2], LocalError> {
    let k = lp.len();
    let before = lp.get((j + k - 1) % k).ok_or_else(defect)?.out;
    Ok([before, lp.get(j).ok_or_else(defect)?.out])
}

fn defect() -> LocalError {
    LocalDefect::Boundary.into()
}

fn refuse(top: FaceId) -> LocalError {
    DraftUnsupported::Roof { top }.into()
}

/// The floor's frame: origin, x, y and the pull.
struct Floor {
    o: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl Floor {
    fn local(&self, p: Point3) -> [f64; 3] {
        let v = p - self.o;
        [v.dot(self.x), v.dot(self.y), v.dot(self.z)]
    }

    fn world(&self, q: [f64; 3]) -> Point3 {
        self.o + self.x * q[0] + self.y * q[1] + self.z * q[2]
    }
}

/// The faces of the lump `face` bounds, where one shell is all its boundary: `None` for a face
/// with stock on both sides or neither, or a lump with a hollow in it.
pub(crate) fn own_shell(body: &Brep, face: FaceId) -> Option<BTreeSet<FaceId>> {
    let lump = solid_behind(body, face)?;
    let mut shells = body.region(lump)?.shells();
    let (Some(shell), None) = (shells.next(), shells.next()) else {
        return None;
    };
    Some(shell.faces().map(|(f, _)| f.id()).collect())
}

/// The lump `face` bounds: `None` for a face with stock on both sides or neither.
pub(crate) fn solid_behind(body: &Brep, face: FaceId) -> Option<RegionId> {
    let f = body.face(face)?;
    let mut solids = [FaceSide::Front, FaceSide::Back]
        .into_iter()
        .map(|side| f.shell(side).region())
        .filter(|r| r.is_solid() && !r.is_outside());
    let (Some(lump), None) = (solids.next(), solids.next()) else {
        return None;
    };
    Some(lump.id())
}

/// The drafted prism's roof (module docs), or [`Roof::No`] when the body or the draft is not one
/// this route takes, or the ridges pass the top. Decided from the drafted planes, before
/// anything is built. All it reads and makes is on `budget`, and the roof's report says none of it.
///
/// # Errors
///
/// [`LocalError::Stopped`]; [`DraftUnsupported::Roof`] for a top that is consumed by a roof that
/// does not hold its checks; the budget's exhaustion.
pub(crate) fn roof_draft(
    body: &Brep,
    with: &[(FaceId, Surface)],
    neutral: &Plane,
    pull: UnitVec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Roof, LocalError> {
    cx.trace.event(Event::Phase(FRONT));
    let stop = cx.stop;
    let tol = body.resolution().zone().mm();
    let z = pull.as_vec();
    let nn = neutral.frame().z().as_vec();
    if (z.dot(nn).abs() - 1.0).abs() > 1e-12 {
        return Ok(Roof::No);
    }
    let x = neutral.frame().x().as_vec();
    let x = x - z * x.dot(z);
    let Some(x) = x.normalized() else {
        return Ok(Roof::No);
    };
    let x = x.as_vec();
    let fl = Floor {
        o: neutral.frame().origin(),
        x,
        y: z.cross(x),
        z,
    };
    let drafted: BTreeMap<FaceId, Surface> = with.iter().cloned().collect();
    // The prism is the lump the drafted faces bound: any other the body has decides nothing.
    let Some(own) = drafted.keys().next().and_then(|&f| own_shell(body, f)) else {
        return Ok(Roof::No);
    };
    if drafted.len() != with.len()
        || own.len() != with.len() + 2
        || !drafted.keys().all(|f| own.contains(f))
    {
        return Ok(Roof::No);
    }
    // Every face one loop; the edges' faces.
    let mut edge_faces: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut others = Vec::new();
    for f in own.iter().filter_map(|&f| body.face(f)) {
        if f.loops().len() != 1 {
            return Ok(Roof::No);
        }
        for u in f.uses() {
            edge_faces.entry(u.edge().id()).or_default().push(f.id());
        }
        if !drafted.contains_key(&f.id()) {
            others.push(f);
        }
    }
    let (Some(&a), Some(&b)) = (others.first(), others.get(1)) else {
        return Ok(Roof::No);
    };
    let heights = |f: scx_brep::Face<'_>| -> Vec<f64> {
        f.uses().map(|u| fl.local(u.start().point())[2]).collect()
    };
    let on = |hs: &[f64], h: f64| hs.iter().all(|&v| (v - h).abs() <= tol);
    let (floor, top) = if on(&heights(a), 0.0) {
        (a, b)
    } else if on(&heights(b), 0.0) {
        (b, a)
    } else {
        return Ok(Roof::No);
    };
    let top_h = heights(top);
    let Some(&big_h) = top_h.first() else {
        return Ok(Roof::No);
    };
    if big_h <= tol || !on(&top_h, big_h) {
        return Ok(Roof::No);
    }
    for (f, want) in [(floor, -1.0), (top, 1.0)] {
        // perf: an end's control points read once, and so are a side's below.
        let mut meter = Meter::new(budget, stop);
        let Some((_, out, _)) = f.outward_flat_by(|n| meter.pay(n))? else {
            return Ok(Roof::No);
        };
        if (out.dot(z) - want).abs() > 1e-9 {
            return Ok(Roof::No);
        }
    }
    // The floor polygon, counter-clockwise seen along the pull.
    let mut corners: Vec<VertexId> = Vec::new();
    let mut floor_edges: Vec<EdgeId> = Vec::new();
    for u in floor.uses() {
        if !matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return Ok(Roof::No);
        }
        corners.push(u.start().id());
        floor_edges.push(u.edge().id());
    }
    let n = corners.len();
    let at2 = |v: VertexId| -> Result<P2, LocalError> {
        let q = fl.local(body.vertex(v).ok_or_else(defect)?.point());
        Ok([q[0], q[1]])
    };
    let poly: Vec<P2> = corners.iter().map(|&v| at2(v)).collect::<Result<_, _>>()?;
    if area2(&poly) < 0.0 {
        // Reverse: corner i then runs to corner i + 1 along edge i.
        corners.reverse();
        floor_edges.reverse();
        floor_edges.rotate_left(1);
    }
    let poly: Vec<P2> = corners.iter().map(|&v| at2(v)).collect::<Result<_, _>>()?;
    if area2(&poly) <= 0.0 || n < 3 {
        return Ok(Roof::No);
    }
    // Each floor edge's side, drafted plane and line; each corner's vertical edge.
    let mut sides = Vec::with_capacity(n);
    let mut lines = Vec::with_capacity(n);
    for i in 0..n {
        let e = *floor_edges.get(i).ok_or_else(defect)?;
        let fs = edge_faces.get(&e).ok_or_else(defect)?;
        let Some(&side) = fs.iter().find(|&&f| f != floor.id()) else {
            return Ok(Roof::No);
        };
        let Some(to) = drafted.get(&side) else {
            return Ok(Roof::No);
        };
        let mut meter = Meter::new(budget, stop);
        let Some((o, m)) = flat_surface_by(to, body.resolution(), |n| meter.pay(n))? else {
            return Ok(Roof::No);
        };
        let (p0, p1) = (
            *poly.get(i).ok_or_else(defect)?,
            *poly.get((i + 1) % n).ok_or_else(defect)?,
        );
        let t = sub(p1, p0);
        let len = fmath::hypot(t[0], t[1]);
        if len <= tol {
            return Ok(Roof::No);
        }
        let inward = [-t[1] / len, t[0] / len];
        let (pa, pb, pc) = (m.dot(fl.x), m.dot(fl.y), m.dot(fl.z));
        let pd = m.dot(o - fl.o);
        let g = fmath::hypot(pa, pb);
        if g <= 1e-9 {
            return Ok(Roof::No);
        }
        let sg = if pa * inward[0] + pb * inward[1] > 0.0 {
            1.0
        } else {
            -1.0
        };
        if cross([pa / g, pb / g], inward).abs() > 1e-9 {
            return Ok(Roof::No);
        }
        let ln = Ln {
            n: inward,
            c: sg * pd / g,
            s: -sg * pc / g,
        };
        if ln.s <= 0.0 || (dot(inward, p0) - ln.c).abs() > tol {
            return Ok(Roof::No);
        }
        sides.push(side);
        lines.push(ln);
    }
    if sides.iter().collect::<BTreeSet<_>>().len() != n {
        return Ok(Roof::No);
    }
    let floor_set: BTreeSet<EdgeId> = floor_edges.iter().copied().collect();
    let mut verticals = Vec::with_capacity(n);
    for &v in &corners {
        let up: Vec<_> = body
            .vertex(v)
            .ok_or_else(defect)?
            .edges()
            .filter(|e| !floor_set.contains(&e.id()))
            .collect();
        let [e] = up.as_slice() else {
            return Ok(Roof::No);
        };
        verticals.push(e.id());
    }
    let top_edges: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
    let top_vertices: Vec<VertexId> = top.uses().map(|u| u.start().id()).collect();
    let ends: BTreeSet<VertexId> = corners.iter().chain(&top_vertices).copied().collect();
    if top_edges.len() != n || ends.len() != 2 * n || edge_faces.len() != 3 * n {
        return Ok(Roof::No);
    }
    // Nothing of another lump hangs on its edges and vertices: they move or go with the top.
    let shared = |v: VertexId| body.vertex(v).is_none_or(|v| v.edges().count() != 3);
    if edge_faces
        .keys()
        .any(|&e| body.edge(e).is_none_or(|e| e.fins().len() != 2))
        || ends.iter().any(|&v| shared(v))
    {
        return Ok(Roof::No);
    }
    // The wavefront, run event by event.
    let mut sk = Skel {
        lines,
        nodes: poly.iter().map(|p| [p[0], p[1], 0.0]).collect(),
        pieces: BTreeMap::new(),
        tol,
        work: 0,
    };
    for i in 0..n {
        sk.piece(i, i, (i + 1) % n);
    }
    // The contact tolerance and the rounding of the coordinates the front is read off.
    let size = ends
        .iter()
        .filter_map(|&v| body.vertex(v))
        .map(scx_brep::Vertex::point)
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    let reach = body.resolution().contact().mm() + rounding_of_copies(size).mm();
    let near = body.resolution().approx().mm();
    let closes = sk.closes(big_h, reach, near, stop);
    Meter::new(budget, stop).pay(sk.work)?;
    match closes {
        Ok(true) => {}
        Ok(false) | Err(Halt::Unread) => return Ok(Roof::No),
        Err(Halt::Failed(e)) => return Err(e),
    }
    // Each side's ring, and the checks.
    let mut rings: Vec<Vec<usize>> = Vec::with_capacity(n);
    let mut total = 0.0;
    for i in 0..n {
        let pieces = sk.pieces.get(&i).ok_or_else(|| refuse(top.id()))?;
        let mut next: BTreeMap<usize, usize> = BTreeMap::new();
        for &(a, b) in pieces {
            if next.insert(a, b).is_some() {
                return Err(refuse(top.id()));
            }
        }
        let mut ring = vec![i];
        let mut at = (i + 1) % n;
        while at != i {
            ring.push(at);
            at = *next.get(&at).ok_or_else(|| refuse(top.id()))?;
            if ring.len() > pieces.len() {
                return Err(refuse(top.id()));
            }
        }
        if ring.len() != pieces.len() {
            return Err(refuse(top.id()));
        }
        let flat: Vec<P2> = ring
            .iter()
            .map(|&k| sk.nodes.get(k).map(|q| [q[0], q[1]]).ok_or_else(defect))
            .collect::<Result<_, _>>()?;
        let a2 = area2(&flat);
        // perf: each two sides of a ring once, those next to each other apart, paid for before.
        let pairs = (flat.len() as u64).pow(2) / 2;
        Meter::new(budget, stop).pay(pairs)?;
        if a2 <= 0.0 || crosses_itself(&flat, tol, stop)? {
            return Err(refuse(top.id()));
        }
        total += a2;
        let ln = sk.line(i)?;
        for &k in &ring {
            let q = sk.nodes.get(k).ok_or_else(defect)?;
            if (dot(ln.n, [q[0], q[1]]) - ln.c - ln.s * q[2]).abs() > tol {
                return Err(refuse(top.id()));
            }
        }
        rings.push(ring);
    }
    let floor2 = area2(&poly);
    if (total - floor2).abs() > 1e-9 * floor2 {
        return Err(refuse(top.id()));
    }
    // Write the body.
    let mut d = body.edit();
    d.remove_face(top.id()).ok_or_else(defect)?;
    let mut vid: Vec<VertexId> = corners.clone();
    for q in sk.nodes.iter().skip(n) {
        vid.push(d.add_vertex(VertexRecord::new(fl.world(*q)))?);
    }
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
    // Each edge by its nodes, with the node it starts at.
    let mut edges: BTreeMap<(usize, usize), (EdgeId, usize)> = BTreeMap::new();
    for i in 0..n {
        let e = *floor_edges.get(i).ok_or_else(defect)?;
        let from = body.edge(e).ok_or_else(defect)?.start().id();
        let j = (i + 1) % n;
        let start = if from == *corners.get(i).ok_or_else(defect)? {
            i
        } else {
            j
        };
        edges.insert((i.min(j), i.max(j)), (e, start));
    }
    let point = |k: usize| -> Result<Point3, LocalError> {
        Ok(fl.world(*sk.nodes.get(k).ok_or_else(defect)?))
    };
    for (i, ring) in rings.iter().enumerate() {
        let m = ring.len();
        for j in 0..m {
            let (a, b) = (
                *ring.get(j).ok_or_else(defect)?,
                *ring.get((j + 1) % m).ok_or_else(defect)?,
            );
            let key = (a.min(b), a.max(b));
            if edges.contains_key(&key) {
                continue;
            }
            let (lo, hi) = key;
            let (p, q) = (point(lo)?, point(hi)?);
            let curve = Curve::Line(Line::new(p, q - p)?);
            let ends = [
                *vid.get(lo).ok_or_else(defect)?,
                *vid.get(hi).ok_or_else(defect)?,
            ];
            let shape = EdgeShape::Curve {
                curve,
                interval: unit,
            };
            let e = if lo < n {
                // The arc from a floor corner: that corner's vertical edge, run on.
                let e = *verticals.get(lo).ok_or_else(defect)?;
                let geom = d.edge_mut(e).ok_or_else(defect)?;
                geom.shape = shape;
                geom.ends = ends;
                e
            } else {
                let e = d.add_edge(EdgeGeom::new(shape, ends))?;
                d.derive(e, Origin::Face(*sides.get(i).ok_or_else(defect)?))
                    .map_err(|_| defect())?;
                e
            };
            edges.insert(key, (e, lo));
        }
    }
    for (i, ring) in rings.iter().enumerate() {
        let side = *sides.get(i).ok_or_else(defect)?;
        let surface = drafted.get(&side).cloned().ok_or_else(defect)?;
        let outward = out_side(body, side)?.ok_or_else(defect)? > 0.0;
        let m = ring.len();
        let mut uses = Vec::with_capacity(m);
        for j in 0..m {
            let (a, b) = (
                *ring.get(j).ok_or_else(defect)?,
                *ring.get((j + 1) % m).ok_or_else(defect)?,
            );
            let (e, start) = *edges.get(&(a.min(b), a.max(b))).ok_or_else(defect)?;
            uses.push((
                e,
                if start == a {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            ));
        }
        if !outward {
            uses.reverse();
            for u in &mut uses {
                u.1 = match u.1 {
                    Sense::Forward => Sense::Reversed,
                    Sense::Reversed => Sense::Forward,
                };
            }
        }
        let loops = if matches!(surface, Surface::Plane(_)) {
            d.exact_loops(&surface, &[uses], cx.doc)
                .map_err(LocalDefect::Pcurves)?
        } else {
            // An edge that runs aslant over a net has no exact pcurve there: a line on a flat one,
            // it is fitted and proved, as the replacement's is.
            let (loops, fits) = d
                .fitted_loops(&surface, &[uses], &[], cx.doc, Proofs::Prove, budget, stop)
                .map_err(|e| match stop.check() {
                    Err(_) => LocalError::Stopped,
                    Ok(()) => LocalDefect::Pcurves(e).into(),
                })?;
            if fits.iter().any(|u| !u.proved || u.raise.is_some()) {
                return Ok(Roof::No);
            }
            loops
        };
        d.edit_face(side, |f| {
            f.surface = surface;
            f.loops = loops;
        })
        .ok_or_else(defect)?;
    }
    for e in top_edges {
        d.remove_edge(e).ok_or_else(defect)?;
    }
    for v in top_vertices {
        d.remove_vertex(v).ok_or_else(defect)?;
    }
    let warning = lost_top((&sk, n, &vid), (top.id(), big_h), |q| fl.world(q));
    let (made, changes) = d.finish(cx.doc).map_err(|u| LocalDefect::Finish(u.cause))?;
    let mut report = Report::empty(0);
    report.warnings.extend(warning);
    Ok(Roof::Built(Box::new(Done::new(made, changes, report))))
}

/// What is said of the top the roof closes under, once however many peaks there are: at the
/// highest apex, or the middle of a level stretch of ridge from the highest vertex, the first
/// by id of several as high. The
/// peaks are the nodes past the first `n`, the floor's corners; `vid` holds the nodes' vertices.
/// `top` stood `asked` over the floor.
fn lost_top(
    (sk, n, vid): (&Skel, usize, &[VertexId]),
    (top, asked): (FaceId, f64),
    world: impl Fn([f64; 3]) -> Point3,
) -> Option<Warning> {
    let made = || sk.nodes.iter().zip(vid).enumerate().skip(n);
    let (start, (peak, &first)) =
        made().max_by(|(_, a), (_, b)| a.0[2].total_cmp(&b.0[2]).then(b.1.cmp(a.1)))?;
    let reached = peak[2];
    // The middle of the longest level piece from that peak, the first of several, else the peak:
    // the middle of all the peaks, or of a ridge that turns, may stand off the roof.
    let node = |k: usize| sk.nodes.get(k).map(|q| (k, *q));
    let level = sk
        .pieces
        .values()
        .flatten()
        .filter_map(|&(a, b)| match start {
            k if k == a => node(b),
            k if k == b => node(a),
            _ => None,
        })
        .filter(|&(k, q)| k >= n && reached - q[2] <= sk.tol)
        .map(|(_, q)| (fmath::hypot(q[0] - peak[0], q[1] - peak[1]), q))
        .reduce(|a, b| if b.0 > a.0 + sk.tol { b } else { a });
    let half = |a: f64, b: f64| 0.5 * (a + b);
    let p = world(level.map_or(*peak, |(_, q)| {
        [
            half(peak[0], q[0]),
            half(peak[1], q[1]),
            half(peak[2], q[2]),
        ]
    }));
    let at = [Mm::new(p.x), Mm::new(p.y), Mm::new(p.z)];
    Some(if asked - reached > sk.tol {
        Warning {
            entity: Entity::Vertex(first),
            kind: WarningKind::EndedShort {
                at,
                reached: Some(Mm::new(reached)),
                asked: Mm::new(asked),
                lost: Some(top),
                what: Ended::Part,
            },
        }
    } else {
        Warning {
            entity: Entity::Face(top),
            kind: WarningKind::FaceUsedUp {
                at,
                after: Some(Mm::new(reached)),
                clear: Some(Mm::new((asked - reached).max(0.0))),
                others: 0,
            },
        }
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

    use super::*;

    /// The zone, and the contact tolerance.
    const Z: f64 = 1e-5;
    const TOP: f64 = 20.0;

    /// The front whose sides lean in at 45 degrees and run on the top, 20 high, along these lines,
    /// each from a point of it (in zones) to another, the floor on its left.
    fn front(sides: &[(P2, P2)]) -> Skel {
        let lines = sides
            .iter()
            .map(|&(p, q)| {
                let (p, q) = (p.map(|x| x * Z), q.map(|x| x * Z));
                let t = sub(q, p).map(|x| x / dist(p, q));
                let inward = [-t[1], t[0]];
                Ln {
                    n: inward,
                    c: dot(inward, p) - TOP,
                    s: 1.0,
                }
            })
            .collect();
        Skel {
            lines,
            nodes: Vec::new(),
            pieces: BTreeMap::new(),
            tol: Z,
            work: 0,
        }
    }

    /// Whether these loops of sides, all left at the top, are ended there, and how many places
    /// they end at and where those near the middle are, in zones.
    fn ended(loops: &[Vec<(P2, P2)>]) -> (bool, usize, Vec<P2>) {
        let mut sk = front(&loops.concat());
        let mut out = 0;
        let all = loops.iter().all(|lp| {
            let on: Vec<Wv> = (out..out + lp.len())
                .map(|out| Wv { out, node: 0 })
                .collect();
            out += lp.len();
            sk.ends_on_top(&on, (TOP, TOP), (Z, 0.5 * Z), 0, &Stop::new())
                .ok()
                .unwrap()
        });
        let near = sk.nodes.iter().map(|q| [q[0] / Z, q[1] / Z]);
        let near = near.filter(|q| dist(*q, [0.0, 0.0]) < 10.0).collect();
        (all, sk.nodes.len(), near)
    }

    /// Whether the front of the prism closes by its top, 20 high, its sides leaning in at 45
    /// degrees and `top` (counter-clockwise, in zones) what they leave of it, the loop started
    /// at `first`; and the places it ends at, on the top or less than a zone over it, in zones.
    fn closes(top: &[P2], first: usize) -> (bool, Vec<P2>) {
        let n = top.len();
        let sides: Vec<(P2, P2)> = (0..n)
            .map(|i| (top[(first + i) % n], top[(first + i + 1) % n]))
            .collect();
        let mut sk = front(&sides);
        for i in 0..n {
            let [x, y] = sk.meet((i + n - 1) % n, i, 0.0).ok().unwrap().unwrap();
            sk.nodes.push([x, y, 0.0]);
        }
        let closed = sk.closes(TOP, Z, 0.5 * Z, &Stop::new()).ok().unwrap();
        let mut ends: Vec<P2> = sk.nodes[n..]
            .iter()
            .map(|q| {
                assert!((TOP..=TOP + Z).contains(&q[2]));
                [q[0] / Z, q[1] / Z]
            })
            .collect();
        ends.sort_by(by_coordinates);
        (closed, ends)
    }

    fn rectangle(a: f64, b: f64) -> Vec<P2> {
        let (x, y) = (a / 2.0, b / 2.0);
        vec![[-x, -y], [x, -y], [x, y], [-x, y]]
    }

    /// The top closes at `want`, at the same coordinates to the last bit from every start.
    fn assert_ends(top: &[P2], want: &[P2]) {
        let same = closes(top, 0).1;
        for first in 0..top.len() {
            let (closed, ends) = closes(top, first);
            assert_eq!(ends, same, "from {first}");
            assert!(closed, "from {first}: {ends:?}");
            assert_eq!(ends.len(), want.len(), "from {first}: {ends:?}");
            for (e, w) in ends.iter().zip(want) {
                assert!(dist(*e, *w) < 1e-6, "from {first}: {ends:?} for {want:?}");
            }
        }
    }

    /// A strict crossing is found from every start; a ring that touches itself or runs back along itself is
    /// none, and the search asks for the stop.
    #[test]
    fn a_ring_across_itself_is_found_and_a_touch_is_none() {
        let clear = Stop::new();
        let tip = |h: f64| vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [2.0, h], [0.0, 4.0]];
        let back = vec![[0.0, 0.0], [4.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]];
        let rings = [
            (tip(-0.5), true),
            (tip(0.0), false),
            (tip(0.5), false),
            (back, false),
        ];
        for (mut ring, crosses) in rings {
            for _ in 0..ring.len() {
                ring.rotate_left(1);
                assert_eq!(
                    crosses_itself(&ring, 1e-5, &clear).unwrap(),
                    crosses,
                    "{ring:?}"
                );
            }
        }
        let stop = Stop::new();
        stop.set();
        let stopped = crosses_itself(&tip(-0.5), 1e-5, &stop);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
    }

    /// A square top narrower than the resolution is a point at its middle; a wider one stays.
    #[test]
    fn a_square_top_is_a_point_only_within_the_resolution() {
        assert_ends(&rectangle(0.99, 0.99), &[[0.0, 0.0]]);
        for first in 0..4 {
            assert!(!closes(&rectangle(1.01, 1.01), first).0);
        }
    }

    /// Two ridge ends within the resolution are one: a triangle with sides of 0.9, 1.02 and 1.02
    /// zones is no chain of near neighbours (its tip is 0.90 to 0.95 from the base's middle),
    /// and is a point at the middle of its three corners wherever its loop starts. A tip 1.05
    /// from the base keeps a ridge.
    #[test]
    fn a_ridge_shorter_than_the_resolution_is_a_point_from_every_start() {
        for tip in [0.90, 0.92, 0.95] {
            assert_ends(
                &[[-0.45, 0.0], [0.45, 0.0], [0.0, tip]],
                &[[0.0, tip / 3.0]],
            );
        }
        for first in 0..3 {
            let (closed, mut ends) = closes(&[[-0.45, 0.0], [0.45, 0.0], [0.0, 1.05]], first);
            ends.sort_by(|a, b| a[1].total_cmp(&b[1]));
            assert!(closed && ends.len() == 2, "from {first}: {ends:?}");
            for (e, y) in ends.iter().zip([0.0, 1.05]) {
                assert!(dist(*e, [0.0, y]) < 1e-6, "from {first}: {ends:?}");
            }
        }
    }

    /// An equilateral top of inradius 0.4 zones: its planes meet 0.4 zones over it, within a zone
    /// of every corner, but its sides are 1.386 zones and it is 1.2 across: it stays.
    #[test]
    fn a_triangular_top_wider_than_the_resolution_stays() {
        let (r, x) = (0.4, 0.4 * 3f64.sqrt());
        let top = [[-x, -r], [x, -r], [0.0, 2.0 * r]];
        for first in 0..3 {
            assert!(!closes(&top, first).0);
        }
    }

    /// A top of five corners where joining every near pair at once draws a place too far from its
    /// corners: the nearest two first, then the third near them, give three places that hold.
    #[test]
    fn the_nearest_corners_are_joined_first_where_all_at_once_fails() {
        let top = [
            [1.9647, 0.0613],
            [0.9011, 0.0615],
            [-1.5769, -0.0042],
            [-0.0621, -0.1225],
            [1.2815, -0.0229],
        ];
        let three = [
            (1.9647 + 0.9011 + 1.2815) / 3.0,
            (0.0613 + 0.0615 - 0.0229) / 3.0,
        ];
        assert_ends(&top, &[top[2], top[3], three]);
    }

    /// Six corners a metre from the origin, each near the next, whose middle is within half a
    /// zone of the drafted planes by 1e-8 of it: less than the rounding of a sum of such
    /// coordinates, which taken in the loop's order closed the top from one start and no other.
    #[test]
    fn a_far_top_at_the_bound_closes_from_every_start() {
        let top = [
            [100_005_314.149_537_73, 100_005_313.363_803_48],
            [100_005_313.715_411_89, 100_005_314.055_324_54],
            [100_005_312.899_474_16, 100_005_314.025_121_06],
            [100_005_312.517_662_27, 100_005_313.303_396_52],
            [100_005_312.951_788_11, 100_005_312.611_875_46],
            [100_005_313.767_725_84, 100_005_312.642_078_94],
        ];
        assert_ends(&top, &[[100_005_313.333_6, 100_005_313.333_6]]);
    }

    /// Three sides whose top is wider than the zone by 1.5e-21 mm, less than the rounding of its
    /// width, and whose planes meet 0.37 zones over it: the width is the same from every start, and
    /// the top stays. Taken in the loop's order it came to the zone itself from the second.
    #[test]
    fn a_top_wider_than_the_resolution_by_a_rounding_stays_from_every_start() {
        let lines = [
            [-0.982_887_876_768_587_7, 0.184_204_836_259_359_9, -2e-5],
            [
                0.418_402_719_046_752_86,
                -0.908_261_616_878_245,
                -3.219_671_250_570_792e-5,
            ],
            [0.752_220_913_193_705_8, 0.658_910_993_802_673_8, -2e-5],
        ];
        let top = 2.0 * Z;
        let from = |first: usize| {
            let mut sk = front(&[]);
            sk.lines = (0..3)
                .map(|i| lines[(first + i) % 3])
                .map(|[x, y, c]| Ln {
                    n: [x, y],
                    c,
                    s: 1.0,
                })
                .collect();
            let at = |sk: &Skel, i: usize, d| sk.meet((i + 2) % 3, i, d).ok().unwrap().unwrap();
            for i in 0..3 {
                let [x, y] = at(&sk, i, 0.0);
                sk.nodes.push([x, y, 0.0]);
            }
            let on = [0, 1, 2].map(|i| at(&sk, i, top));
            for i in 0..3 {
                assert!(dist(on[i], on[(i + 1) % 3]) > Z);
            }
            let width = sk.width(&on);
            let closed = sk.closes(top, Z, 0.5 * Z, &Stop::new()).ok().unwrap();
            (width, closed)
        };
        for first in 0..3 {
            let (width, closed) = from(first);
            assert_eq!(width, 1.000_000_000_000_000_3e-5, "from {first}");
            assert!(!closed, "from {first}");
        }
    }

    /// A notched top 0.946 zones across: no side of its own shows how narrow it is. Its two ends
    /// are where its planes meet, and the middles of its corners would leave three places.
    #[test]
    fn a_narrow_notched_top_ends_where_its_planes_meet() {
        let top = [
            [0.8295, 0.2042],
            [-0.7187, 0.3333],
            [-1.5095, 0.5499],
            [0.1776, -0.6556],
        ];
        let same = closes(&top, 0);
        assert!(same.0 && same.1.len() == 2, "{same:?}");
        for first in 1..4 {
            assert_eq!(closes(&top, first), same, "from {first}");
        }
    }

    /// A triangle 0.71 zones wide whose planes meet 0.3 over it, within a zone of each corner:
    /// the middle of its corners is too far from one, so it ends where the planes meet.
    #[test]
    fn a_top_within_the_resolution_ends_where_its_planes_meet() {
        let top = [[-0.213, 0.367], [-1.103, -0.323], [0.531, -0.358]];
        let across = [0, 1, 2].map(|i| dist(top[(i + 1) % 3], top[(i + 2) % 3]));
        let round: f64 = across.iter().sum();
        let meet = [0, 1].map(|x| (0..3).map(|i| across[i] * top[i][x]).sum::<f64>() / round);
        assert_ends(&top, &[meet]);
    }

    /// A 1.8 by 0.9 top is a ridge between the middles of its short sides, both ends kept,
    /// wherever its loop starts: its ends are further apart than the resolution, though the
    /// planes meet in a ridge of 0.9 zones a little over it.
    #[test]
    fn a_narrow_top_keeps_both_ends_of_its_ridge() {
        let ends = [[-0.9, 0.0], [0.9, 0.0]];
        assert_ends(&rectangle(1.8, 0.9), &ends);
        let turned: Vec<P2> = rectangle(1.8, 0.9).iter().map(|p| [-p[1], p[0]]).collect();
        for first in 0..4 {
            let (closed, mut ends) = closes(&turned, first);
            ends.sort_by(|a, b| a[1].total_cmp(&b[1]));
            assert!(closed && ends.len() == 2, "from {first}: {ends:?}");
            for (e, y) in ends.iter().zip([-0.9, 0.9]) {
                assert!(dist(*e, [0.0, y]) < 1e-6, "from {first}: {ends:?}");
            }
        }
    }

    /// Arms 1000 zones long whose sides meet on the top to 1e-6 of a zone: an L's top is two
    /// ridges that share its corner, which the two pieces of the pinched loop each end at.
    #[test]
    fn an_l_that_closes_on_the_top_is_two_ridges() {
        let (l, w) = (1000.0, 1e-6);
        let top = [[0.0, 0.0], [l, 0.0], [l, w], [w, w], [w, l], [0.0, l]];
        for first in 0..6 {
            let (closed, ends) = closes(&top, first);
            assert!(closed && ends.len() == 3, "from {first}: {ends:?}");
        }
    }

    /// A bar with an arm up and back from x = 0 and one down and on from `x`, 30 degrees off it,
    /// all with sides that meet on the top: each arm's ridge ends on the bar in a piece of its
    /// own. 0.9 zones apart the two ends are one place, between both, from every start; 1.5
    /// apart they are two. (Such a front has an event of its own less than a zone under the top,
    /// so this asks for the top alone.)
    #[test]
    fn ridge_ends_of_two_pieces_within_the_resolution_are_one() {
        let (l, w) = (1000.0, 1e-6);
        let along = [0.75f64.sqrt(), -0.5];
        let off = [w * 0.5, w * 0.75f64.sqrt()];
        for (x, middles) in [(0.9, vec![0.45]), (1.5, vec![0.0, 1.5])] {
            let down = [x + l * along[0], l * along[1]];
            let up = [-l * along[0], w - l * along[1]];
            let plus = |p: P2, q: P2| [p[0] + q[0], p[1] + q[1]];
            let sides = [
                ([-l, 0.0], [0.0, 0.0]),
                ([x, 0.0], down),
                (down, plus(down, off)),
                (plus(down, off), plus([x, 0.0], off)),
                ([x + 1.0, 0.0], [l, 0.0]),
                ([l, 0.0], [l, w]),
                ([l, w], [1.0, w]),
                ([0.0, w], up),
                (up, sub(up, off)),
                (sub(up, off), sub([0.0, w], off)),
                ([-1.0, w], [-l, w]),
                ([-l, w], [-l, 0.0]),
            ];
            for first in 0..sides.len() {
                let mut sides = sides.to_vec();
                sides.rotate_left(first);
                let (ended, n, mut on) = ended(&[sides]);
                on.sort_by(|a, b| a[0].total_cmp(&b[0]));
                assert!(ended, "{x} from {first}");
                assert_eq!(n, 4 + middles.len(), "{x} from {first}: {on:?}");
                assert_eq!(on.len(), middles.len(), "{x} from {first}: {on:?}");
                for (e, m) in on.iter().zip(&middles) {
                    assert!(dist(*e, [*m, 0.0]) < 1e-5, "{x} from {first}: {on:?}");
                }
            }
        }
    }

    /// A bar with an arm up 0.9 zones from its end: the stub's two ends are one place, which the
    /// arm and the rest of the bar end at too.
    #[test]
    fn a_stub_shorter_than_the_resolution_is_the_other_ridges_end() {
        let (x, l, w) = (0.9, 1000.0, 1e-6);
        let top = [
            [0.0, 0.0],
            [l, 0.0],
            [l, w],
            [x + w, w],
            [x + w, l],
            [x, l],
            [x, w],
            [0.0, w],
        ];
        assert_ends(&top, &[[0.45, 0.0], [x, l], [l, 0.0]]);
    }

    /// Two bars in line on the top, the loops of a front that split under it. With their ends 0.9
    /// zones apart the top is left to the replacement, whichever comes first and from every start,
    /// no node of one taken for the other's; at 1.5 they are two ridges.
    #[test]
    fn ridge_ends_of_two_loops_within_the_resolution_are_not_ended() {
        let (l, w) = (1000.0, 1e-6);
        let bar = |x0: f64, x1: f64, first: usize| -> Vec<(P2, P2)> {
            let at = [[x0, 0.0], [x1, 0.0], [x1, w], [x0, w]];
            (0..4)
                .map(|i| (at[(first + i) % 4], at[(first + i + 1) % 4]))
                .collect()
        };
        for (gap, roof) in [(0.9, false), (1.5, true)] {
            for first in 0..4 {
                let (a, b) = (bar(-l, 0.0, first), bar(gap, l, first));
                for loops in [[a.clone(), b.clone()], [b, a]] {
                    let (ended, n, on) = ended(&loops);
                    assert_eq!(ended, roof, "{gap} from {first}: {on:?}");
                    assert!(!roof || n == 4, "{gap} from {first}: {n}");
                }
            }
        }
    }
}
