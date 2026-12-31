// Written for solidcorex. Apache-2.0.
//! Where a tapered extrusion, or an opening through it, ends short of the span's end (row
//! `PF7500`, Brett's D128), read off the planned stages: the extrusion says where its walls
//! meet, nothing is read back from the body.
//!
//! A stage that closes to an apex or a ridge under the span's end ends there. At an event the
//! section goes on, and what ended is what the regions above leave out of it. There the walls
//! met in pairs, so it is a net of lines and arcs (its *runs*), cut at every joint and corner on
//! it, each held once although both its walls run along it, and points, each a loop that closed
//! (a hole). A wall that ends at a point between two that go on leaves nothing: its neighbours
//! meet and the section keeps its end.
//!
//! Of the runs that meet away from the regions above, a run on a simple path from one region
//! to another (outward: from one loop to another, the openings either side) is of a neck: the
//! end splits, both go on and nothing ends, in one bridge or in several side by side. Every
//! other run ends, and those that meet are one *place*: an arm or a slot, whatever hangs by
//! one node, with a closed frame at its far end or a loose one; and a handle, or a wall round
//! a hole, that leaves one region and comes back to it.
//!
//! Two limits of what is read, neither of which changes the body:
//! - That a wall's joints meet at an event does not prove that the wall shrank to a point. A
//!   line's did. An arc's may also have come full turn, and it is read as a wall that ran out:
//!   one that comes full turn at the very event where it meets another wall is not named.
//! - Two walls that met trace one ridge, so two stretches that share their ends and whose
//!   middles lie within twice the resolution are taken for its two copies. That tells copies
//!   apart from other stretches; it is no bound on how far two arcs are apart along the way.
//!
//! What is said ([`said`]): where no cap reaches the span's end, the one end asked for is
//! missed once, at the highest place ([`Ended::Part`]); where one does, each place is a piece
//! that ends while the rest goes on. The section only shrinks inward (`slope > 0`), so that
//! piece is of the part ([`Ended::Arm`]); outward it only grows, and it is an opening
//! ([`Ended::Opening`]). Where no cap reaches the end and the walls meet just there, within the
//! resolution, no end is missed, but none has a face: that is said as
//! [`WarningKind::FaceUsedUp`], as the draft of a prism says it (issue #1241). A place that ends there
//! beside a cap is quiet.

use scx_brep::Entity;
use scx_brep::op::{Ended, Mm, Warning, WarningKind};
use scx_brep::{RegionId, VertexId};
use scx_num::fmath;
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::Point2;
use scx_planar::{Event, EventKind, Offset, PieceCarrier, PlanPiece, PlanRef, Segment};
use std::collections::{BTreeMap, BTreeSet};

use super::{Build, Closing, Stage, Top};

/// A stretch two walls met along, between two nodes of the net and away from the others.
struct Run {
    seg: Segment,
    mid: Point2,
    len: f64,
    ends: [usize; 2],
}

/// Where a place is shown: the middle of one of its runs, or its point.
struct Spot {
    at: Point2,
    run: Option<Segment>,
}

/// A segment of a region above: which region, which of its loops (0 the outer), and the
/// pieces below it goes on from.
struct Next<'a> {
    region: usize,
    ring: usize,
    seg: &'a Segment,
    of: &'a [PlanRef],
}

/// A place where walls meet short of the span's end, or just at it.
pub(super) struct Short {
    at: [Mm; 3],
    /// The height over the span's start.
    height: f64,
    entity: Entity,
}

/// The warnings of the places `short`, where a cap reaches the span's end (`capped`) or none
/// does, `apart` from its start; one within `tol` of the end is not short of it.
pub(super) fn said(
    mut short: Vec<Short>,
    capped: bool,
    slope: f64,
    apart: f64,
    tol: f64,
) -> Vec<Warning> {
    let warning = |s: Short, what| Warning {
        entity: s.entity,
        kind: WarningKind::EndedShort {
            at: s.at,
            reached: Some(Mm::new(s.height)),
            asked: Mm::new(apart),
            lost: None,
            what,
        },
    };
    if !capped {
        let top = short
            .into_iter()
            .reduce(|a, b| if b.height > a.height { b } else { a });
        let said = top.map(|s| {
            if apart - s.height > tol {
                return warning(s, Ended::Part);
            }
            Warning {
                entity: s.entity,
                kind: WarningKind::FaceUsedUp {
                    at: s.at,
                    after: Some(Mm::new(s.height)),
                    clear: Some(Mm::new((apart - s.height).max(0.0))),
                    others: 0,
                },
            }
        });
        return said.into_iter().collect();
    }
    short.retain(|s| apart - s.height > tol);
    let what = if slope > 0.0 {
        Ended::Arm
    } else {
        Ended::Opening
    };
    let mut out: Vec<_> = short.into_iter().map(|s| warning(s, what)).collect();
    out.sort();
    out
}

fn dist(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

/// Whether `p` stands on the segment `s`, its ends included.
fn stands_on(s: &Segment, p: Point2, tol: f64) -> bool {
    if let Segment::Circle { centre, radius, .. } = *s {
        return (dist(centre, p) - radius).abs() <= tol;
    }
    dist(s.start(), p) <= tol || dist(s.end(), p) <= tol || super::along(s, p, tol).is_some()
}

/// The node at `p`: one within `tol` of it already there, or a new one.
fn node(nodes: &mut Vec<Point2>, p: Point2, tol: f64) -> usize {
    nodes
        .iter()
        .position(|&q| dist(p, q) <= tol)
        .unwrap_or_else(|| {
            nodes.push(p);
            nodes.len() - 1
        })
}

/// The runs `keep` lets through, in groups that meet at nodes `through` lets through.
fn groups(
    runs: &[Run],
    keep: impl Fn(usize) -> bool,
    through: impl Fn(usize) -> bool,
) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = Vec::new();
    for (k, r) in runs.iter().enumerate().filter(|&(k, _)| keep(k)) {
        let meets = |g: &[usize]| {
            g.iter()
                .filter_map(|&o| runs.get(o))
                .any(|o| r.ends.iter().any(|e| o.ends.contains(e) && through(*e)))
        };
        let (one, rest): (Vec<_>, Vec<_>) = out.into_iter().partition(|g| meets(g));
        out = rest;
        out.push(one.into_iter().flatten().chain([k]).collect());
    }
    out
}

/// The runs of `group` on no simple path from one region above to another, where node `n`
/// stands on the regions `on[n]`: those one node, or one region, parts from all others.
fn off_paths(runs: &[Run], group: &[usize], on: &[BTreeSet<(usize, usize)>]) -> BTreeSet<usize> {
    let mut links: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for r in group.iter().filter_map(|&k| runs.get(k)) {
        let [a, b] = r.ends;
        links.entry(a).or_default().push(b);
        links.entry(b).or_default().push(a);
    }
    let regions: BTreeSet<_> = links.keys().filter_map(|&n| on.get(n)).flatten().collect();
    let cuts = links.keys().map(|&n| (Some(n), None));
    let cuts = cuts.chain(regions.into_iter().map(|r| (None, Some(r))));
    let mut off = BTreeSet::new();
    for (node, region) in cuts {
        // the nodes some region still leads to without the cut
        let mut led: BTreeSet<usize> = links
            .keys()
            .copied()
            .filter(|&n| {
                Some(n) != node
                    && on
                        .get(n)
                        .is_some_and(|rs| rs.iter().any(|r| Some(r) != region))
            })
            .collect();
        let mut next: Vec<usize> = led.iter().copied().collect();
        while let Some(n) = next.pop() {
            for &m in links.get(&n).into_iter().flatten() {
                if Some(m) != node && led.insert(m) {
                    next.push(m);
                }
            }
        }
        off.extend(group.iter().copied().filter(|&k| {
            runs.get(k)
                .is_some_and(|r| !r.ends.iter().any(|e| led.contains(e)))
        }));
    }
    off
}

/// The runs and the points the regions `above` leave out of the section whose rings are
/// `rings`, and the net's nodes.
fn net(
    rings: &[Vec<Segment>],
    points: &[Point2],
    above: &[Next<'_>],
    tol: f64,
) -> (Vec<Run>, Vec<Point2>, Vec<Point2>) {
    let mut nodes = Vec::new();
    for s in above.iter().map(|n| n.seg).chain(rings.iter().flatten()) {
        node(&mut nodes, s.start(), tol);
        node(&mut nodes, s.end(), tol);
    }
    let mut runs: Vec<Run> = Vec::new();
    for (ring, segs) in rings.iter().enumerate() {
        for (piece, s) in segs.iter().enumerate() {
            let len = s.length(tol).map_or(0.0, |l| l.mid());
            // a wall whose top's ends meet ran out; an arc's could also have come full turn
            // ([module](self), the limits)
            if len <= tol
                || (dist(s.start(), s.end()) <= tol && !matches!(s, Segment::Circle { .. }))
            {
                continue;
            }
            let at = PlanRef { ring, piece };
            let mut cuts: Vec<f64> = nodes
                .iter()
                .filter(|&&p| stands_on(s, p, tol))
                .filter_map(|&p| s.closest_param(p))
                .chain([0.0, 1.0])
                .collect();
            cuts.sort_by(f64::total_cmp);
            // the cuts of one node, or at an end, are one
            let mut kept = vec![0.0];
            for c in cuts {
                if kept.last().is_none_or(|&l| (c - l) * len > tol) && (1.0 - c) * len > tol {
                    kept.push(c);
                }
            }
            kept.push(1.0);
            for w in kept.windows(2) {
                let &[a, b] = w else { continue };
                let (mid, Some(seg)) = (s.point_at(0.5 * (a + b)), s.part(a, b)) else {
                    continue;
                };
                let goes_on = above
                    .iter()
                    .any(|n| n.of.contains(&at) && stands_on(n.seg, mid, tol));
                // Its other wall ran here first: the middle of each stands within `tol` of the
                // ridge both trace. No bound on the whole stretch ([module](self), the limits).
                let from = node(&mut nodes, seg.start(), tol);
                let to = node(&mut nodes, seg.end(), tol);
                let held = runs.iter().any(|r| {
                    (r.ends == [from, to] || r.ends == [to, from])
                        && stands_on(&r.seg, mid, 2.0 * tol)
                });
                if !goes_on && !held {
                    runs.push(Run {
                        seg,
                        mid,
                        len: len * (b - a),
                        ends: [from, to],
                    });
                }
            }
        }
    }
    let mut lone: Vec<Point2> = Vec::new();
    for &p in points {
        node(&mut lone, p, tol);
    }
    (runs, lone, nodes)
}

/// The places that end in the section whose rings are `rings` and whose closed loops
/// stand at `points`, under the regions `above` ([module](self)); `inward` where it shrinks.
fn places(
    rings: &[Vec<Segment>],
    points: &[Point2],
    above: &[Next<'_>],
    inward: bool,
    tol: f64,
) -> Vec<Spot> {
    let (runs, lone, nodes) = net(rings, points, above, tol);
    // the regions above, or outward their loops, that each node stands on
    let on: Vec<BTreeSet<(usize, usize)>> = nodes
        .iter()
        .map(|&p| {
            above
                .iter()
                .filter(|n| stands_on(n.seg, p, tol))
                .map(|n| (n.region, if inward { 0 } else { n.ring }))
                .collect()
        })
        .collect();
    let free = |n: usize| on.get(n).is_none_or(BTreeSet::is_empty);
    let mut out: Vec<Vec<usize>> = Vec::new();
    for g in groups(&runs, |_| true, free) {
        let off = off_paths(&runs, &g, &on);
        out.extend(groups(&runs, |k| off.contains(&k), free));
    }
    let ended: BTreeSet<usize> = out.iter().flatten().copied().collect();
    let apart = |p: Point2| {
        !above.iter().any(|n| stands_on(n.seg, p, tol))
            && !ended
                .iter()
                .filter_map(|&k| runs.get(k))
                .any(|r| stands_on(&r.seg, p, tol))
    };
    let points = lone
        .iter()
        .filter(|&&p| apart(p))
        .map(|&at| Spot { at, run: None });
    out.iter()
        .filter_map(|g| {
            // the longest run, the first of several: its middle is on the ridge, as the
            // middle of a bent or branched place need not be
            let r = g
                .iter()
                .filter_map(|&k| runs.get(k))
                .reduce(|a, b| if b.len > a.len + tol { b } else { a })?;
            Some(Spot {
                at: r.mid,
                run: Some(r.seg),
            })
        })
        .chain(points)
        .collect()
}

/// A ring's section `h` above its base, its walls' tops with `joints` the ends: the pieces, or
/// the point `Err` it closed to. `None` where a piece is neither line nor circle.
fn section(
    pieces: &[PlanPiece],
    joints: &[Point2],
    offset: f64,
    tol: f64,
) -> Option<Result<Vec<Segment>, Point2>> {
    let Some(&first) = joints.first() else {
        let [one] = pieces else { return None };
        let PieceCarrier::Circle { sense, .. } = one.carrier else {
            return None;
        };
        let (centre, radius) = super::moved_circle(one, offset).ok()?;
        return Some(if radius <= tol {
            Err(centre)
        } else {
            Ok(vec![Segment::circle(centre, radius, sense)])
        });
    };
    if joints.iter().all(|&q| dist(first, q) <= tol) {
        return Some(Err(first));
    }
    let n = joints.len();
    pieces
        .iter()
        .zip(joints)
        .enumerate()
        .map(|(k, (p, &end))| {
            let &start = joints.get((k + n - 1) % n)?;
            Some(match p.carrier {
                PieceCarrier::Line { .. } => Segment::line(start, end),
                PieceCarrier::Circle { centre, sense, .. } => {
                    Segment::arc(centre, start, end, sense)
                }
                _ => return None,
            })
        })
        .collect::<Option<Vec<_>>>()
        .map(Ok)
}

/// Whether the walls of `off` end the resolution short of where they close, `at` over their base and moved
/// by `offset` there, and leave a cap no side of which is that short: as much as the resolution stays, and
/// only less goes (ruling D190). The two heights are compared to their rounding.
pub(super) fn keeps_cap(off: &Offset, closes: &Event, offset: f64, at: f64, tol: f64) -> bool {
    let whole = matches!(
        closes.kind,
        EventKind::Apex { .. } | EventKind::Ridge { .. }
    );
    if !whole || closes.height - at < tol - rounding_of_copies(closes.height).mm() {
        return false;
    }
    let long = |s: &Segment| s.length(tol).is_some_and(|l| l.min() > tol);
    off.joints_at(at).is_ok_and(|joints| {
        off.plan().iter().zip(&joints).all(|(ring, joints)| {
            matches!(section(&ring.pieces, joints, offset, tol), Some(Ok(cap)) if cap.iter().all(long))
        })
    })
}

impl Build<'_> {
    /// The places the stage `si`, just written, ends short of the span's end or closes at it. `tops` are its
    /// joints at its top and `top_v` their vertices, ring by ring (a whole circle's ring has
    /// a vertex and no joint).
    pub(super) fn ended(
        &self,
        stages: &[Stage],
        si: usize,
        tops: &[Vec<Point2>],
        top_v: &[Vec<VertexId>],
    ) -> Vec<Short> {
        let Some(st) = stages.get(si) else {
            return Vec::new();
        };
        let reached = st.h0 + st.h_top;
        let short = |at: Point2, vertex: Option<VertexId>| {
            let p = self.place.at(at, st.h_top);
            Short {
                at: [Mm::new(p.x), Mm::new(p.y), Mm::new(p.z)],
                height: reached,
                entity: vertex.map_or(Entity::Region(RegionId::OUTSIDE), Entity::Vertex),
            }
        };
        match st.top {
            Top::Cap => Vec::new(),
            Top::Close(Closing::Apex(p)) => {
                vec![short(p, top_v.iter().flatten().next().copied())]
            }
            Top::Close(Closing::Ridge(p, q)) => {
                let end = tops
                    .iter()
                    .zip(top_v)
                    .flat_map(|(t, v)| t.iter().zip(v))
                    .find(|(t, _)| dist(**t, p) <= self.tol)
                    .map(|(_, &v)| v);
                let mid = Point2::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
                vec![short(mid, end)]
            }
            Top::Event => self
                .left_out(st, stages, si, tops)
                .into_iter()
                .map(|s| {
                    let ends = |p: Point2| match &s.run {
                        Some(r) => stands_on(r, p, self.tol),
                        None => dist(s.at, p) <= self.tol,
                    };
                    let vertex = self
                        .events
                        .get(&si)
                        .and_then(|vs| vs.iter().find(|(p, _)| ends(*p)))
                        .map(|&(_, v)| v);
                    short(s.at, vertex)
                })
                .collect(),
        }
    }

    /// The places that end at the event that tops `st`.
    fn left_out(&self, st: &Stage, stages: &[Stage], si: usize, tops: &[Vec<Point2>]) -> Vec<Spot> {
        let Some((_, plan)) = &st.off else {
            return Vec::new();
        };
        let above: Vec<Next<'_>> = stages
            .iter()
            .filter_map(|c| {
                let (p, sources) = c.parent.as_ref()?;
                (*p == si).then_some((&c.region, sources))
            })
            .enumerate()
            .flat_map(|(region, (r, sources))| {
                core::iter::once(r.outer())
                    .chain(r.holes())
                    .zip(sources)
                    .enumerate()
                    .flat_map(move |(ring, (l, of))| {
                        l.segments().iter().zip(of).map(move |(seg, of)| Next {
                            region,
                            ring,
                            seg,
                            of,
                        })
                    })
            })
            .collect();
        let mut points = Vec::new();
        let mut rings = Vec::with_capacity(plan.len());
        for (r, joints) in plan.iter().zip(tops) {
            // a ring that closed keeps its place among the rings, which `PlanRef` counts
            rings.push(
                match section(&r.pieces, joints, self.slope * st.h_top, self.tol) {
                    Some(Ok(segs)) => segs,
                    Some(Err(p)) => {
                        points.push(p);
                        Vec::new()
                    }
                    None => Vec::new(),
                },
            );
        }
        places(&rings, &points, &above, self.slope > 0.0, self.tol)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Sense;

    const TOL: f64 = 1e-5;

    fn at(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn poly(p: &[[f64; 2]]) -> Vec<Segment> {
        let q = |i: usize| {
            p.get(i % p.len())
                .map_or(Point2::ORIGIN, |&[x, y]| at(x, y))
        };
        (0..p.len())
            .map(|i| Segment::line(q(i), q(i + 1)))
            .collect()
    }

    /// The places of the rings `below` under the outer loops `above`, whose segments go on
    /// from every piece whose carrier they share: found by the middle of either on the other.
    fn ended(below: &[Vec<Segment>], above: &[Vec<Segment>]) -> Vec<Point2> {
        let of: Vec<Vec<Vec<PlanRef>>> = above
            .iter()
            .map(|l| {
                l.iter()
                    .map(|s| {
                        let mid = s.point_at(0.5);
                        below
                            .iter()
                            .enumerate()
                            .flat_map(|(ring, l)| {
                                l.iter()
                                    .enumerate()
                                    .map(move |(piece, b)| (PlanRef { ring, piece }, b))
                            })
                            .filter(|(_, b)| {
                                stands_on(b, mid, TOL) || stands_on(s, b.point_at(0.5), TOL)
                            })
                            .map(|(of, _)| of)
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let next: Vec<Next<'_>> = above
            .iter()
            .zip(&of)
            .enumerate()
            .flat_map(|(region, (l, of))| {
                l.iter().zip(of).map(move |(seg, of)| Next {
                    region,
                    ring: 0,
                    seg,
                    of,
                })
            })
            .collect();
        places(below, &[], &next, true, TOL)
            .iter()
            .map(|s| s.at)
            .collect()
    }

    fn square(x0: f64, x1: f64, y0: f64, y1: f64) -> Vec<Segment> {
        poly(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    }

    #[test]
    fn a_bent_neck_is_quiet_and_its_side_arm_is_not() {
        let pads = [square(2., 18., 2., 18.), square(32., 48., 32., 48.)];
        let neck = [
            [2., 2.],
            [18., 2.],
            [18., 10.],
            [40., 10.],
            [40., 32.],
            [48., 32.],
            [48., 48.],
            [32., 48.],
            [32., 32.],
            [40., 32.],
            [40., 10.],
            [18., 10.],
            [18., 18.],
            [2., 18.],
        ];
        assert_eq!(ended(&[poly(&neck)], &pads), []);
        // the same neck with an arm from its middle, (30, 10) to (30, 4)
        let mut armed = neck.to_vec();
        armed.splice(3..3, [[30., 10.], [30., 4.], [30., 10.]]);
        assert_eq!(ended(&[poly(&armed)], &pads), [at(30., 7.)]);
    }

    /// Two arms off one neck are two places; off the pads themselves, two too.
    #[test]
    fn places_apart_are_counted_apart() {
        let pads = [square(0., 10., 0., 10.), square(30., 40., 0., 10.)];
        let below = [
            [0., 0.],
            [10., 0.],
            [10., 5.],
            [15., 5.],
            [15., 1.],
            [15., 5.],
            [25., 5.],
            [25., 1.],
            [25., 5.],
            [30., 5.],
            [30., 0.],
            [40., 0.],
            [40., 5.],
            [48., 5.],
            [40., 5.],
            [40., 10.],
            [30., 10.],
            [30., 5.],
            [10., 5.],
            [10., 10.],
            [0., 10.],
        ];
        let mut got = ended(&[poly(&below)], &pads);
        got.sort_by(|a, b| a.x.total_cmp(&b.x));
        assert_eq!(got, [at(15., 3.), at(25., 3.), at(44., 5.)]);
    }

    /// A neck with an arm from its middle, (20, 5) to (20, 12), that carries a closed frame:
    /// no end of it is loose, yet nothing beyond (20, 5) leads to a pad. One place, shown on
    /// the arm, its longest run. The frame's inside is a hole of the section.
    #[test]
    fn an_arm_that_ends_in_a_closed_frame_is_one_place() {
        let pads = [square(0., 10., 0., 10.), square(30., 40., 0., 10.)];
        let outer = [
            [0., 0.],
            [10., 0.],
            [10., 5.],
            [30., 5.],
            [30., 0.],
            [40., 0.],
            [40., 10.],
            [30., 10.],
            [30., 5.],
            [20., 5.],
            [20., 12.],
            [23., 12.],
            [23., 18.],
            [17., 18.],
            [17., 12.],
            [20., 12.],
            [20., 5.],
            [10., 5.],
            [10., 10.],
            [0., 10.],
        ];
        let hole = [[17., 12.], [17., 18.], [23., 18.], [23., 12.]];
        assert_eq!(ended(&[poly(&outer), poly(&hole)], &pads), [at(20., 8.5)]);
    }

    /// Two bridges between two pads, and one that parts round a hole and joins again: every
    /// run leads from the one pad to the other.
    #[test]
    fn bridges_with_a_hole_between_them_are_quiet() {
        let pads = [square(0., 10., 0., 10.), square(30., 40., 0., 10.)];
        let two = [
            [0., 0.],
            [10., 0.],
            [10., 3.],
            [30., 3.],
            [30., 0.],
            [40., 0.],
            [40., 10.],
            [30., 10.],
            [30., 7.],
            [10., 7.],
            [10., 10.],
            [0., 10.],
        ];
        let between = [[10., 3.], [10., 7.], [30., 7.], [30., 3.]];
        assert_eq!(ended(&[poly(&two), poly(&between)], &pads), []);
        let parted = [
            [0., 0.],
            [10., 0.],
            [10., 5.],
            [15., 5.],
            [15., 2.],
            [25., 2.],
            [25., 5.],
            [30., 5.],
            [30., 0.],
            [40., 0.],
            [40., 10.],
            [30., 10.],
            [30., 5.],
            [25., 5.],
            [25., 8.],
            [15., 8.],
            [15., 5.],
            [10., 5.],
            [10., 10.],
            [0., 10.],
        ];
        let inside = [[15., 2.], [15., 8.], [25., 8.], [25., 2.]];
        assert_eq!(ended(&[poly(&parted), poly(&inside)], &pads), []);
    }

    /// An arc of 300 degrees whose first 90 and last 60 go on: the 150 between end, their
    /// middle at 165 degrees. Along the arc's chord the order of the two is lost.
    #[test]
    fn what_goes_on_is_cut_out_of_a_long_arc_by_angle() {
        let p = |deg: f64| {
            let a = deg.to_radians();
            at(10.0 * fmath::cos(a), 10.0 * fmath::sin(a))
        };
        let arc = |a: f64, b: f64| Segment::arc(at(0., 0.), p(a), p(b), Sense::Forward);
        let below = vec![
            arc(0., 300.),
            Segment::line(p(300.), at(0., 0.)),
            Segment::line(at(0., 0.), p(0.)),
        ];
        let above = vec![vec![
            arc(0., 90.),
            Segment::line(p(90.), at(0., 0.)),
            Segment::line(at(0., 0.), p(240.)),
            arc(240., 300.),
            Segment::line(p(300.), at(0., 0.)),
            Segment::line(at(0., 0.), p(0.)),
        ]];
        let got = ended(&[below], &above);
        let [q] = got[..] else {
            panic!("one place: {got:?}")
        };
        assert!(dist(q, p(165.)) < 1e-9, "{q:?}");
    }
}
