// Written for solidcorex. Apache-2.0.
//! Two vertices, one of each operand, held at one place of a section (PF3559, PF3560).
//!
//! The stage-3 merge joins contacts within reach of each other ([`crate::points`]); a curve
//! of stage 4 is no contact, so two vertices a little past the reach of each other stay two
//! points even where a section passes within reach of both at one place. Two balls a hair
//! apart (centres `1.2e-5` apart along a line through their poles): the crossing circle
//! passes `0.6e-5` from each of the four poles, and both poles of a side cut it at the same
//! parameter. Cut apart, each half of the circle ran from one ball's pole to the other's;
//! the fans at the poles could not close (`imprint_loops`), or the pieces joined the wrong
//! cells (a whole ball for the intersection). The curve's point there is within reach of
//! both vertices, so the two are one place, as two contacts within reach of a third are
//! one merged point: the pin's proto vertex holds both points' classifications there
//! (`find_proto_vertex_holding`, `find_or_create_proto_vertex_crossing`).
//!
//! [`find`] reads each section's sorted cuts for such pairs; [`apply`] joins each pair into
//! one merged point for the next pass of stage 4 (`faceface::stage`), which then cuts the
//! curve once there. The joined point stands at the midpoint of the two vertices, its gap
//! the members' spread from it; `a`'s vertex moves there and records it
//! (`imprint::Build::vertices`). The spread is capped at twice the reach, the merge's cap
//! (clause (f) of Brett's 12-10 sub-resolution ruling), else `SpreadPastCoincidence`.
//!
//! [`seams`] is the same rule for edges (PF3599). With both balls' seams along the circle
//! (frame x along +x, centres `d` apart along y), each seam lies on the other ball's face and
//! runs between the two joined poles, `d / 2` from the circle's half beside it, so the two are
//! `d` apart, past the reach of each other. Kept as two edges, they bounded a sliver no trace
//! orders at the joined poles (`imprint_trace`; before the pole join, two overlapping edges).
//! Each stands within reach of a third curve, the midway one, so they are one edge, as two
//! points within reach of a third are one merged point: `b`'s seam runs along `a`'s, and the
//! imprint shares `a`'s piece (the pin uses `a`'s seam there: 2 vertices, 2 edges). Only seam
//! edges join (every fin on the one face the other lies on): a crease bounds two faces, and
//! the other piece along it would bound the wrong one, `d` away.

use scx_brep::{EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;

use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::faceface::{Lying, curve_failed};
use crate::geom::{Operands, Side, recorded};
use crate::points::Point;

/// A pair of points to join: the index of the one anchored at `a`'s vertex, then of `b`'s,
/// the faces of the section that found it, and its reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Join {
    /// The points, `a`'s first.
    pub(crate) points: [usize; 2],
    /// The section's faces.
    pub(crate) faces: [FaceId; 2],
    /// The reach the section holds the two within.
    pub(crate) reach: f64,
}

/// The pairs among `cuts` (sorted by parameter, each a point of `found`, else of the
/// pass's own points) of points anchored at vertices of opposite operands, each within
/// `reach` plus its gap of the curve's point at the other's cut, into `out`. Only points
/// of `found` are joined: a point made in this pass has no vertex.
// perf: one pass over the adjacent cuts; two curve points per adjacent pair of points
// anchored at opposite operands' vertices, none elsewhere.
pub(crate) fn find(
    found: &[Point],
    curve: &Curve,
    cuts: &[(f64, usize)],
    closed: bool,
    reach: f64,
    faces: [FaceId; 2],
    out: &mut Vec<Join>,
) {
    let n = cuts.len();
    let pairs = if closed && n > 2 {
        n
    } else {
        n.saturating_sub(1)
    };
    for k in 0..pairs {
        let (Some(&(t, i)), Some(&(u, j))) = (cuts.get(k), cuts.get((k + 1) % n)) else {
            continue;
        };
        let (Some(p), Some(q)) = (found.get(i), found.get(j)) else {
            continue;
        };
        let (ia, ib, ta, tb) = match (p.anchor, q.anchor) {
            (Some((Side::A, _)), Some((Side::B, _))) => (i, j, t, u),
            (Some((Side::B, _)), Some((Side::A, _))) => (j, i, u, t),
            _ => continue,
        };
        let (Some(pa), Some(pb)) = (found.get(ia), found.get(ib)) else {
            continue;
        };
        let held = |by: &Point, at: f64| curve.point(at).distance(by.at) <= reach + by.gap;
        if held(pb, ta) && held(pa, tb) {
            let join = Join {
                points: [ia, ib],
                faces,
                reach,
            };
            if !out.iter().any(|o| o.points == join.points) {
                out.push(join);
            }
        }
    }
}

/// Takes those of `joins` from the place `before` on out for which `parted` holds. The ones before it, which an
/// earlier section left, are not asked again: a pass of `n` sections with a join each asks `n` times.
pub(crate) fn drop_new<E>(
    joins: &mut Vec<Join>,
    before: usize,
    mut parted: impl FnMut(&Join) -> Result<bool, E>,
) -> Result<(), E> {
    if joins.len() > before {
        for join in joins.split_off(before) {
            if !parted(&join)? {
                joins.push(join);
            }
        }
    }
    Ok(())
}

/// Joins each pair of `joins` into one point of `points`, the `b` point removed, and gives the
/// joined points' places (for [`seams`]). A point in
/// two pairs would hold two vertices of one operand, which no merged point does: the
/// section's defect. Two vertices past twice the pair's reach of each other are no one
/// place (`SpreadPastCoincidence`).
pub(crate) fn apply(points: &mut Vec<Point>, joins: &[Join]) -> Result<Vec<Point3>, BooleanError> {
    let loose = |j: &Join| BooleanError::Defect(BooleanDefect::LooseSection { faces: j.faces });
    for (k, j) in joins.iter().enumerate() {
        let twice = joins
            .iter()
            .skip(k + 1)
            .any(|o| o.points.iter().any(|i| j.points.contains(i)));
        if twice {
            return Err(loose(j));
        }
    }
    for j in joins {
        let [ia, ib] = j.points;
        let (Some(pa), Some(pb)) = (points.get(ia), points.get(ib)) else {
            return Err(loose(j));
        };
        let (Some((Side::A, va)), Some((Side::B, vb))) = (pa.anchor, pb.anchor) else {
            return Err(loose(j));
        };
        if pa.at.distance(pb.at) > 2.0 * j.reach {
            return Err(BooleanError::Refused(
                BooleanRefusal::SpreadPastCoincidence {
                    at: [
                        (Side::A.operand(), Entity::Vertex(va)),
                        (Side::B.operand(), Entity::Vertex(vb)),
                    ],
                },
            ));
        }
        let mid = Point3::new(
            f64::midpoint(pa.at.x, pb.at.x),
            f64::midpoint(pa.at.y, pb.at.y),
            f64::midpoint(pa.at.z, pb.at.z),
        );
        let gap = (pa.gap + pa.at.distance(mid)).max(pb.gap + pb.at.distance(mid));
        // Each side is its vertex there, with what passes through it: where `a`'s vertex
        // lies on `b`'s face or edge, `b`'s vertex stands for that place (and so the other
        // way), so each side's entities are its own point's.
        let on = [pa.on[0].clone(), pb.on[1].clone()];
        let tangent = pa.tangent || pb.tangent;
        if let Some(p) = points.get_mut(ia) {
            p.at = mid;
            p.gap = gap;
            p.on = on;
            p.tangent = tangent;
        }
    }
    let joined = joins
        .iter()
        .filter_map(|j| points.get(j.points[0]).map(|p| p.at))
        .collect();
    let mut gone: Vec<usize> = joins.iter().map(|j| j.points[1]).collect();
    gone.sort_unstable();
    for &i in gone.iter().rev() {
        if i < points.len() {
            points.remove(i);
        }
    }
    Ok(joined)
}

/// Sets each pair of lying pieces that are one edge to run along each other (module docs,
/// PF3599): an edge of `a` lying on a face of `b` and an edge of `b` lying on a face of `a`,
/// neither along an edge yet, between the same two points joined by [`apply`] (at `joined`),
/// each a seam edge of the face the other lies on (every fin of it on that face; a crease, with
/// another face beyond it, is never joined), and proved within twice their reach of each other
/// (the merge's cap, as for two points in [`apply`]): every point of one has a point of the
/// other that far, and the point midway is within reach of both.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] when `stop` is set, [`BooleanError::Exhausted`] when `budget`
/// runs out, and the curves' search failures.
// perf: one pass over the pairs of lying pieces of opposite sides with the same two ends (no
// curve read elsewhere); a proof of the two curves together where there is one.
pub(crate) fn seams(
    ops: Operands<'_>,
    points: &[Point],
    joined: &[Point3],
    lying: &mut [Lying],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let ends = |l: &Lying| {
        let [p, q] = l.ends;
        [p.min(q), p.max(q)]
    };
    // `edge` is a seam of `face`: every fin of it on that face. A crease (another face beyond
    // it) is no seam: two balls each cut through its poles, a hair apart, lay their creases on
    // each other's spheres, and joining them glued the cut faces along one edge, `d` off one
    // of them (`pole_join_creases_stay_apart`).
    let bounds = |side: Side, face: FaceId, edge: EdgeId| {
        ops.of(side)
            .edge(edge)
            .is_some_and(|e| !e.is_wire() && e.fins().all(|f| f.face == face))
    };
    let mut found: Vec<(usize, usize)> = Vec::new();
    for (i, la) in lying.iter().enumerate() {
        if la.side != Side::A || la.along.is_some() || la.ends[0] == la.ends[1] {
            continue;
        }
        // Only between two pole joins: elsewhere two seams lying together are two edges
        // (cylinders touching along their seams, PF3599 CI).
        let at_join = |k: usize| points.get(k).is_some_and(|p| joined.contains(&p.at));
        if !la.ends.iter().all(|&k| at_join(k)) {
            continue;
        }
        for (j, lb) in lying.iter().enumerate() {
            if lb.side != Side::B || lb.along.is_some() || ends(lb) != ends(la) {
                continue;
            }
            if found.iter().any(|&(x, y)| x == i || y == j) {
                continue;
            }
            // each an edge of the face the other lies on
            if !bounds(Side::A, lb.face, la.edge) || !bounds(Side::B, la.face, lb.edge) {
                continue;
            }
            let (Some(ea), Some(eb)) = (ops.a.edge(la.edge), ops.b.edge(lb.edge)) else {
                continue;
            };
            let (EdgeShape::Curve { curve: ca, .. }, EdgeShape::Curve { curve: cb, .. }) =
                (ea.shape(), eb.shape())
            else {
                continue;
            };
            let reach = ops.coincidence(recorded(ea.accuracy()), recorded(eb.accuracy()));
            let together = ca
                .proved_together(&la.t, cb, &lb.t, 2.0 * reach, &[], budget, stop)
                .map_err(|e| curve_failed(e, la.edge, Side::A))?;
            if together {
                found.push((i, j));
            }
        }
    }
    for (i, j) in found {
        let (Some(ea), Some(eb)) = (lying.get(i).map(|l| l.edge), lying.get(j).map(|l| l.edge))
        else {
            continue;
        };
        if let Some(l) = lying.get_mut(i) {
            l.along = Some(eb);
        }
        if let Some(l) = lying.get_mut(j) {
            l.along = Some(ea);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pass of many sections with a join each asks of each join once, and of none again where a section adds none.
    /// What is parted goes and the rest keeps its order; the first refusal ends the look.
    #[test]
    fn only_the_joins_a_section_adds_are_asked_of() {
        let join = |k: usize| Join {
            points: [k, k + 1000],
            faces: [FaceId::from_raw(0), FaceId::from_raw(1)],
            reach: 1e-5,
        };
        for n in [16, 64] {
            let (mut joins, mut asked) = (Vec::new(), Vec::new());
            for k in 0..n {
                let before = joins.len();
                joins.push(join(k));
                for before in [before, joins.len()] {
                    let kept = drop_new(&mut joins, before, |j| {
                        asked.push(j.points[0]);
                        Ok::<_, ()>(j.points[0] % 4 == 1)
                    });
                    assert_eq!(kept, Ok(()));
                }
            }
            assert_eq!(asked, (0..n).collect::<Vec<_>>());
            let left: Vec<usize> = joins.iter().map(|j| j.points[0]).collect();
            assert_eq!(left, (0..n).filter(|k| k % 4 != 1).collect::<Vec<_>>());
            let mut looks = 0;
            let ended = drop_new(&mut joins, 2, |_| {
                looks += 1;
                Err::<bool, _>("stop")
            });
            assert_eq!((ended, looks), (Err("stop"), 1));
        }
    }
}
