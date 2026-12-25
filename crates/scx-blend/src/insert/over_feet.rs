// Written for solidcorex. Apache-2.0.
//! An end that closes over the feet of a bore's seam where an opening parts it (rows
//! `PF9222`, `PF9223`, [`crate::seam_through`]). The opening's edges from the corner to the
//! two feet go ([`Insert::run_past`]). Where the seam's line crosses the end twice, each part
//! runs on to its own crossing. Where it does not, the two parts are one seam under the blend:
//! the loop that ran along the seam into the opening and on along the seam comes apart in two,
//! the seam's and the opening's, whose gap the end's cut closes, and the parts are joined.

use scx_brep::record::{EdgeUse, LoopRecord, UseGeom};
use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve2;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;

use super::{Insert, InsertError};
use crate::seam_through::{Through, through};

/// One such end.
#[derive(Debug, Clone)]
pub(super) struct OverFeet {
    /// The corner the end is at.
    at: VertexId,
    face: FaceId,
    /// The seam's two parts, in the order the end's cut passes them.
    seams: [EdgeId; 2],
    /// Where each runs on to; `None` where the seam runs on under the blend.
    ends: Option<[VertexId; 2]>,
    /// The foot of each part, once the edge to it is gone.
    feet: [Option<VertexId>; 2],
}

/// Where a part of a seam goes at an end over its foot.
#[derive(Debug, Clone, Copy)]
pub(super) enum SeamEnd {
    /// On to this vertex of the end's cuts.
    At(VertexId),
    /// On under the blend to the other part.
    Under,
}

impl Insert<'_> {
    /// Takes note of the end at `at` whose cuts of `faces` past `edges` are the edges `cuts`,
    /// where it is over the feet of one seam: one face throughout, and two edges.
    pub(super) fn note_over_feet(
        &mut self,
        at: VertexId,
        (faces, edges): (&[FaceId], &[EdgeId]),
        cuts: &[EdgeId],
    ) -> Result<(), InsertError> {
        let (&[a, b], Some(&face)) = (edges, faces.first()) else {
            return Ok(());
        };
        if faces.iter().any(|&f| f != face) {
            return Ok(());
        }
        let bad = InsertError::Rib { vertex: at };
        let shared = |x: EdgeId, y: EdgeId| {
            let [x, y] = [x, y].map(|e| self.draft.edge(e).map(scx_brep::Edge::ends));
            x?.into_iter().find(|v| y.is_some_and(|y| y.contains(v)))
        };
        let ends = match *cuts {
            [_] if faces.len() == 1 => None,
            [c0, c1, c2] => {
                let (Some(p), Some(q)) = (shared(c0, c1), shared(c1, c2)) else {
                    return Err(bad);
                };
                Some([p, q])
            }
            _ => return Err(bad),
        };
        self.over_feet.push(OverFeet {
            at,
            face,
            seams: [a, b],
            ends,
            feet: [None; 2],
        });
        Ok(())
    }

    /// What becomes of `seam` at its foot `foot`, whose edge from corner `at` goes; `None`
    /// where it is no part of a seam that corner's end closes over.
    pub(super) fn seam_end_over(
        &mut self,
        at: VertexId,
        foot: VertexId,
        seam: EdgeId,
    ) -> Option<SeamEnd> {
        self.over_feet
            .iter_mut()
            .filter(|o| o.at == at)
            .find_map(|o| {
                let k = o.seams.iter().position(|&s| s == seam)?;
                *o.feet.get_mut(k)? = Some(foot);
                Some(match o.ends {
                    Some(ends) => SeamEnd::At(*ends.get(k)?),
                    None => SeamEnd::Under,
                })
            })
    }

    /// Takes the opening's edges out of the loop that ran to them along each seam that now
    /// runs on under a blend, as a loop of their own.
    pub(super) fn part_from_seams(&mut self) -> Result<(), InsertError> {
        for o in self.over_feet.clone() {
            if o.ends.is_some() {
                continue;
            }
            let bad = InsertError::Loop { face: o.face };
            let [Some(p), Some(q)] = o.feet else {
                return Err(bad);
            };
            let [a, b] = o.seams;
            let rec = self
                .draft
                .face(o.face)
                .ok_or_else(|| bad.clone())?
                .record()
                .clone();
            let ends = self.use_ends(&rec);
            // the runs of loop `l` from `x`, come to its foot, to `y` leaving its own
            let run = |l: usize, (x, v): (EdgeId, VertexId), (y, w): (EdgeId, VertexId)| {
                let (uses, its) = (&rec.loops.get(l)?.uses, ends.get(l)?);
                let n = uses.len();
                let at = |e: EdgeId, k: usize, v: VertexId| {
                    uses.iter()
                        .zip(its)
                        .position(|(u, s)| u.edge == e && s.is_some_and(|s| s.get(k) == Some(&v)))
                };
                let (i, j) = (at(x, 1, v)?, at(y, 0, w)?);
                Some(
                    (1..n)
                        .map(|k| (i + k) % n)
                        .take_while(|&k| k != j)
                        .collect(),
                )
            };
            let found = (0..rec.loops.len()).find_map(|l| {
                let there: Vec<usize> = run(l, (a, p), (b, q))?;
                Some((l, there, run(l, (b, q), (a, p))?))
            });
            let (l, own) = match found {
                Some((l, there, back)) if back.is_empty() && !there.is_empty() => (l, there),
                Some((l, there, back)) if there.is_empty() && !back.is_empty() => (l, back),
                _ => return Err(bad),
            };
            self.draft
                .edit_face(o.face, |rec| {
                    let Some(lp) = rec.loops.get_mut(l) else {
                        return;
                    };
                    let took: Vec<EdgeUse> = own
                        .iter()
                        .filter_map(|&k| lp.uses.get(k).cloned())
                        .collect();
                    let mut k = 0;
                    lp.uses.retain(|_| {
                        k += 1;
                        !own.contains(&(k - 1))
                    });
                    rec.loops.push(LoopRecord::new(took));
                })
                .ok_or(bad)?;
            self.pass_on(p, o.at);
            self.pass_on(q, o.at);
        }
        Ok(())
    }

    /// Joins the two parts of each seam that runs on under a blend, once the loops are whole.
    pub(super) fn join_under(&mut self) -> Result<(), InsertError> {
        for o in self.over_feet.clone() {
            if o.ends.is_some() {
                continue;
            }
            let bad = InsertError::Loop { face: o.face };
            let ([Some(p), Some(q)], [a, b]) = (o.feet, o.seams) else {
                return Err(bad);
            };
            let geom = |me: &Self, e: EdgeId| me.draft.edge(e).map(|e| e.geometry().clone());
            let (Some(ga), Some(gb)) = (geom(self, a), geom(self, b)) else {
                return Err(bad);
            };
            let t = through((&ga, p), (&gb, q)).ok_or_else(|| bad.clone())?;
            let mut joined = 0;
            self.draft
                .edit_face(o.face, |rec| {
                    for l in &mut rec.loops {
                        joined += join_uses(&mut l.uses, [a, b], &t);
                    }
                })
                .ok_or_else(|| bad.clone())?;
            if joined != 2 {
                return Err(bad);
            }
            self.draft.merge_edge(b, a).ok_or_else(|| bad.clone())?;
            let g = self.draft.edge_mut(a).ok_or_else(|| bad.clone())?;
            if let EdgeShape::Curve { interval, .. } = &mut g.shape {
                *interval = t.whole;
            }
            for (end, far) in g.ends.iter_mut().zip(gb.ends) {
                if *end == p {
                    *end = far;
                }
            }
            // the wider of the two records, on the basis the merge joined
            if let Some(r) = gb.accuracy
                && g.accuracy.as_ref().is_none_or(|had| had.acc < r.acc)
            {
                g.accuracy = Some(r);
            }
            self.draft.remove_vertex(p);
            self.draft.remove_vertex(q);
        }
        Ok(())
    }
}

/// Makes each two uses of `a` and `b` in turn, either first, one use of `a` over the whole of
/// `t`; how many. Two whose images are not one curve's in the chart stay.
fn join_uses(uses: &mut Vec<EdgeUse>, [a, b]: [EdgeId; 2], t: &Through) -> usize {
    let mut joined = 0;
    let mut i = 0;
    while i < uses.len() && uses.len() > 1 {
        let j = (i + 1) % uses.len();
        let pair = match (uses.get(i), uses.get(j)) {
            (Some(x), Some(y)) if (x.edge, y.edge) == (a, b) => Some((x, y)),
            (Some(x), Some(y)) if (x.edge, y.edge) == (b, a) => Some((y, x)),
            _ => None,
        };
        if let Some(one) = pair.and_then(|(x, y)| one_use(x, y, t)) {
            if let Some(slot) = uses.get_mut(i) {
                *slot = one;
            }
            uses.remove(j);
            joined += 1;
        }
        i += 1;
    }
    joined
}

/// `x` run on over `y`.
fn one_use(x: &EdgeUse, y: &EdgeUse, t: &Through) -> Option<EdgeUse> {
    let (
        UseGeom::Pcurve { curve, .. },
        UseGeom::Pcurve {
            curve: on,
            interval,
        },
    ) = (&x.geom, &y.geom)
    else {
        return None;
    };
    if x.sense != y.sense || !(matches!(curve, Curve2::Line(_)) || holds(curve, t.whole)) {
        return None;
    }
    // the same image: a copy a period over is parted from it by far more than any rounding
    let same = [interval.min(), interval.max()].into_iter().all(|s| {
        let (p, q) = (curve.point(s + t.shift), on.point(s));
        p.distance(q) <= 1e-9 * (1.0 + p.x.abs() + p.y.abs())
    });
    if !same {
        return None;
    }
    let bound = match (&x.bound, &y.bound) {
        (Some(p), Some(q)) if p.acc < q.acc => Some(q.clone()),
        (None, q) => q.clone(),
        (p, _) => p.clone(),
    };
    let mut one = x.clone();
    one.geom = UseGeom::Pcurve {
        curve: curve.clone(),
        interval: t.whole,
    };
    one.bound = bound;
    Some(one)
}

/// Whether `curve` is given over `over`.
fn holds(curve: &Curve2, over: Extent1d) -> bool {
    match curve.domain() {
        ParamDomain::Bounded(d) => d.min() <= over.min() && over.max() <= d.max(),
        _ => true,
    }
}
