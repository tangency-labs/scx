// Written for solidcorex. Apache-2.0.
//! Two thin ends of one body's material that meet at a point, each bounded by two faces alone
//! (row `PF9018`): the end of a line contact where a wall begins to bend.
//!
//! A drill that touches a bent plate's flange along a line leaves the line where the bend begins:
//! `mouth` opens the line, and past it the two walls cross in two curves through the line's end. So
//! four edges end there, two round each thin end, and the build has made one vertex of all four.
//! Each end gets a vertex of its own, as the ends of a straight contact do ([`super::point`]).
//!
//! What says that it is a line's end: one of each end's two edges runs out to the mouth of one opened line,
//! the one to the one edge of the mouth and the other to the other, along a face of the pair that was
//! opened ([`Mouth`], by the pair stage 4 opened and not by any distance), and
//! stands off one of its walls by the zone there. Where two walls touch at a point alone there is no
//! mouth; that is a true pinch, which stays one vertex and is named (PF8581), however its edges' uses
//! lie within the zone.
//!
//! What says that an end is thin, all read at the contact:
//! - its two faces look away from each other, material between them, and are tangent as nearly as
//!   the coincidence tells: walls of curvature `k` that stand up to the zone past where they touch
//!   cross at an angle `a` with `a^2 = 8 k zone` at the most;
//! - on the way into the end, midway between its two edges, the faces bend apart to the material's
//!   side. Two hollows that meet inside material bend the other way and stay one vertex.
//!
//! The edges need no common tangent, so an end is cut back by the same length of each of its
//! edges: as much as parts the two new vertices by three zones. A drill up to the zone past the
//! plane leaves the two curves' ends `2 sqrt(2 r zone)` apart, and the build has made one wide vertex of
//! both; there each end is cut back from where its own curve begins. A drill that comes through the plane by
//! as much leaves the two ends as far apart already, so nothing of them goes and each only gets its vertex.
//! All of what goes lies in a ball about the contact, no larger than twice that vertex's record and a few zones.

use super::{Cut, End, Opening, Tip, apart, around, end, middle, offset, profile, solids, stands};
use scx_brep::{Draft, EdgeId, EdgeShape, FaceId, Fin, VertexId};
use scx_num::{
    frame::Sense,
    interval::Ivl,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use std::collections::BTreeSet;

/// How far apart the two new vertices are put, in zones: past the two that no coincidence reaches,
/// by one for what the ends stand off where they are read.
const APART: f64 = 3.;
/// The farthest, in zones, that an end may be cut back from where it begins.
const FAR: f64 = 4.5;
/// Where an edge's way is read, in the vertex's record.
const PAST: f64 = 4.;
/// `20 r^2` holds the area of what goes from a ball of radius `r`: two faces' discs, both sides counted.
const BALL: f64 = 20.;
/// `5 r^3` holds the ball's volume.
const VOLUME: f64 = 5.;

/// An edge of an opened line's mouth: the section of the two faces of a pair that was opened.
pub(super) struct Mouth<'a> {
    edge: EdgeId,
    ends: [VertexId; 2],
    /// What is left of the pair's two faces.
    pair: &'a [BTreeSet<FaceId>; 2],
}

impl<'a> Mouth<'a> {
    /// The mouth edges of the pairs `opened`.
    // perf: one pass over the edges for each opened pair; nothing where none was.
    pub(super) fn all(d: &Draft, opened: &'a [[BTreeSet<FaceId>; 2]]) -> Vec<Self> {
        let of = |pair: &'a [BTreeSet<FaceId>; 2]| {
            let [a, b] = pair;
            d.edges().filter_map(move |e| {
                let mut fins = e.fins().map(|f| f.face);
                let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
                    return None;
                };
                let section =
                    (a.contains(&f) && b.contains(&g)) || (a.contains(&g) && b.contains(&f));
                section.then(|| Self {
                    edge: e.id(),
                    ends: e.ends(),
                    pair,
                })
            })
        };
        opened.iter().flat_map(of).collect()
    }

    /// Whether the edge of `x` runs from the contact to an end of this one, along a face of the pair.
    fn met(&self, d: &Draft, x: End) -> bool {
        d.edge(x.0).is_some_and(|e| {
            let [a, b] = e.ends();
            let far = if x.1 == 0 { b } else { a };
            let beside = |f: Fin| self.pair.iter().any(|on| on.contains(&f.face));
            x.0 != self.edge && self.ends.contains(&far) && e.fins().any(beside)
        })
    }
}

/// Whether the two thin ends lie either side of one opened line's end: an edge of the one runs to one
/// edge of its mouth, an edge of the other to the other, and each stands off a wall there ([`parts`]).
fn mouth(d: &Draft, sides: [[End; 2]; 2], mouths: &[Mouth<'_>], zone: f64) -> Option<bool> {
    let [one, two] = sides;
    for m in mouths {
        for n in mouths {
            if m.edge == n.edge || !std::ptr::eq(m.pair, n.pair) {
                continue;
            }
            for x in one.into_iter().filter(|&x| m.met(d, x)) {
                for y in two.into_iter().filter(|&y| n.met(d, y)) {
                    if parts(d, x, zone)? && parts(d, y, zone)? {
                        return Some(true);
                    }
                }
            }
        }
    }
    Some(false)
}

/// The end beside `x` across each of its edge's two faces, with the fin of `x` there.
fn beside(d: &Draft, x: End) -> Option<[(End, Fin); 2]> {
    let of = |fin: Fin| {
        let [before, after] = around(d, fin.face, x.0, fin.sense)?;
        let first = (x.1 == 0) == (fin.sense == Sense::Forward);
        Some((end(if first { before } else { after }, first), fin))
    };
    let mut fins = d.edge(x.0)?.fins();
    let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    Some([of(f)?, of(g)?])
}

/// A face of an end at the contact: its normal out of the material and how it bends to that side along
/// `into`, with its largest curvature.
fn wall(d: &Draft, tip: &Tip, fin: Fin, into: Vec3) -> Option<(FaceId, Vec3, f64, f64)> {
    let face = d.face(fin.face)?;
    let u = face
        .uses()
        .find(|u| u.record().edge == tip.end.0 && u.sense() == fin.sense)?;
    let (at, side) = (profile(u.record(), tip.t)?, [Approach::Above; 2]);
    let sign = match solids(d, face)? {
        [None, Some(_)] => 1.,
        [Some(_), None] => -1.,
        _ => return None,
    };
    let bend = face.surface().normal_curvature(at, side, into)?;
    let out = face.surface().normal(at, side)?.as_vec() * sign;
    Some((fin.face, out, bend.along * sign, bend.largest))
}

/// Whether the material between the two faces round `tip` is thin at the contact and thickens along
/// `into`.
fn thin(d: &Draft, tip: &Tip, fins: [Fin; 2], into: Vec3, zone: f64) -> Option<bool> {
    let [(f, n, a, k), (g, m, b, l)] = [wall(d, tip, fins[0], into)?, wall(d, tip, fins[1], into)?];
    let bends = k + l;
    let turned = n.cross(m).length_squared() <= 8. * bends * zone;
    // out of the material each way: the far wall's bend to its side counts against the first's
    let opens = a + b > 1e-9 * bends;
    Some(f != g && n.dot(m) < 0. && turned && opens)
}

/// Whether the edge of `x` stands off one of its faces at its other end, by more than half the zone, as one
/// that runs to the mouth of an opened line does. Alone it says nothing: any edge's use may lie so far off it.
fn parts(d: &Draft, x: End, zone: f64) -> Option<bool> {
    let e = d.edge(x.0)?;
    let EdgeShape::Curve { curve, interval } = e.shape()? else {
        return None;
    };
    let t = if x.1 == 0 {
        interval.max()
    } else {
        interval.min()
    };
    let at = curve.point(t);
    let mut far = 0.0_f64;
    for fin in e.fins() {
        let face = d.face(fin.face)?;
        let u = face
            .uses()
            .find(|u| u.record().edge == x.0 && u.sense() == fin.sense)?;
        let lifted = face.surface().point(profile(u.record(), t)?);
        far = far.max((lifted - at).length());
    }
    Some(far > 0.5 * zone)
}

/// The way `tip`'s edge goes from the contact at `p`, seen past what a vertex of the record `held` covers:
/// inside it a curve may still run square to where it goes. A shorter edge is read at its end.
fn way(d: &Draft, tip: &Tip, p: Point3, held: f64) -> Option<Vec3> {
    if held == 0. {
        return Some(tip.direction);
    }
    let EdgeShape::Curve { curve, interval } = d.edge(tip.end.0)?.shape()? else {
        return None;
    };
    let t = (tip.t + tip.rate * PAST * held).clamp(interval.min(), interval.max());
    let to = curve.point(t) - p;
    (to.length() > 0.).then(|| to * (1. / to.length()))
}

/// The opening of the vertex `v` whose four edge `ends` go two to each of two thin ends, with bounds of
/// the area and of the volume that go; `None` for any other corner.
pub(super) fn read(
    d: &Draft,
    v: VertexId,
    ends: &[End],
    mouths: &[Mouth<'_>],
    zone: f64,
) -> Option<(Opening, f64, f64)> {
    let &[one, _, _, _] = ends else {
        return None;
    };
    let pair = |x: End| -> Option<([End; 2], [Fin; 2])> {
        let [(y, f), (z, g)] = beside(d, x)?;
        (y == z && y != x && ends.contains(&y)).then_some(([x, y], [f, g]))
    };
    let first = pair(one)?;
    let other = *ends.iter().find(|x| !first.0.contains(x))?;
    let sides = [first, pair(other)?];
    if mouth(d, sides.map(|(ends, _)| ends), mouths, zone) != Some(true) {
        return None;
    }
    let vertex = d.vertex(v)?;
    let p = vertex.point();
    let held = vertex.accuracy().map_or(0., |r| r.acc.length().mm());
    let mut tips = Vec::with_capacity(4);
    let mut into = [Vec3::ZERO; 2];
    for ((side, (ends, fins)), into) in sides.iter().enumerate().zip(&mut into) {
        let two = [Tip::read(d, ends[0])?, Tip::read(d, ends[1])?];
        *into = (way(d, &two[0], p, held)? + way(d, &two[1], p, held)?) * 0.5;
        if thin(d, &two[0], *fins, *into, zone) != Some(true) {
            return None;
        }
        tips.extend(two.map(|t| (side, t)));
    }
    // Every edge of an end goes back to where the farther of the two begins, and from there both by one
    // length: midway between them, the end's vertex goes by `into` that length.
    let axis = into[0] - into[1];
    let back = APART * zone / axis.length();
    let far = FAR * zone + 2. * held;
    if back.is_nan() || back > FAR * zone {
        return None;
    }
    let mut begins = [0.0_f64; 2];
    let mut ends = Vec::with_capacity(4);
    for (side, tip) in tips {
        let EdgeShape::Curve { curve, interval } = d.edge(tip.end.0)?.shape()? else {
            return None;
        };
        let out = axis * (if side == 0 { 1. } else { -1. } / axis.length());
        let from = (curve.point(tip.t) - p).dot(out);
        let most = begins.get_mut(side)?;
        *most = most.max(from);
        ends.push((side, tip, curve, *interval, from, out));
    }
    // ends that begin that far apart need no more
    let back = if begins[0] + begins[1] >= APART * zone {
        0.
    } else {
        back
    };
    let mut at: [Vec<_>; 2] = [Vec::new(), Vec::new()];
    let mut cuts = Vec::with_capacity(4);
    let mut reach = 0.0_f64;
    for (side, tip, curve, interval, from, out) in ends {
        // `run` along the curve goes `slope run + bend run^2 / 2` that way: where the drill comes through, a
        // curve on the bend sets out square to it
        let need = begins.get(side)? - from;
        let (slope, bend) = (tip.direction.dot(out), tip.turn.dot(out));
        let run = if need > 0. {
            2. * need / (slope + scx_num::vector3d::sqrt(slope * slope + 2. * bend * need))
        } else {
            0.
        };
        let t = tip.t + tip.rate * (run + back);
        if !(run >= 0. && t >= interval.min() && t <= interval.max()) {
            return None;
        }
        // the span that goes leaves the contact all along and stays in the ball
        let whole = Ivl::new(t.min(tip.t), t.max(tip.t));
        let [along] = curve.enclose_derivs_over::<1>(whole).d;
        let away = super::along(along, tip.direction) * Ivl::from(tip.rate.signum());
        let r = offset(curve.point_over(whole), p).norm().hi;
        if !(away.lo > 0. && r <= far) {
            return None;
        }
        reach = reach.max(r);
        at.get_mut(side)?.push(curve.point(t));
        cuts.push(Cut {
            end: tip.end,
            t,
            side,
        });
    }
    let [a, b] = at.map(|at| middle(&at));
    let mut points = [(a?, 0.), (b?, 0.)];
    for c in &cuts {
        let (q, miss) = points.get_mut(c.side)?;
        *miss = f64::max(*miss, stands(d, c, *q)?);
    }
    // two places: farther apart than either new vertex's record or the zone reaches
    let held = apart(points[0].1.max(points[1].1).max(zone), p)?;
    if points[0].0.distance(points[1].0) <= 1.25 * held.length().mm() {
        return None;
    }
    let o = Opening {
        v,
        points,
        cuts,
        width: reach,
        reach,
    };
    o.connected(d, None)?;
    let area = BALL * reach * reach;
    Some((o, area, (area * zone).max(VOLUME * reach * reach * reach)))
}

#[cfg(test)]
mod tests;
