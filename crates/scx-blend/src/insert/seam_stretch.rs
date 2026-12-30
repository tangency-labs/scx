// Written for solidcorex. Apache-2.0.
//! Row `PF1992`: a rail that starts along its support's own seam.
//!
//! A mitred elbow's joint, cut where its tubes touch, has each tube's seam at a touching end
//! ([`crate::seam_pieces::off_mitre_tips`] turns it there). The seam is the ruling the tube
//! touches the other along, the crest of the wedge between them, and a chamfer whose distance
//! is held along the wall ends on that crest wherever the wedge is narrower than the distance.
//! So near the touching end the rail is the seam, up to the station where the wedge is as wide
//! as the distance; past it the rail leaves the seam. Spliced as it comes, the support's loop
//! ran up the seam and back down the rail over it.
//!
//! The support has no width between the two there: the seam and the rail are cut where the
//! rail leaves, their stretches are one edge between the support and the chamfer, and the
//! support's loop goes past them.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;

use super::{
    Aim, GapError, Insert, InsertError, Inversion, Short, curve_curve_gap, invert_on,
    piece_distance,
};

/// The halvings of a rail from its far end down to the shortest stretch looked for.
const HALVINGS: i32 = 40;

impl Insert<'_> {
    /// Cuts each of `rails` that starts along its support's own seam where it leaves the seam,
    /// and makes the stretch one edge (the module docs). A rail that crosses a seam, or only
    /// ends where one does, is left as it is: a stretch is longer than twice the reach, and
    /// every point of it is on the seam within the approximation, twice it by the
    /// certified distance.
    // perf: PF1992: one look at the edges of each rail's two ends; the search runs only where
    // a seam of the rail's own support ends at the rail's end
    pub(super) fn rails_along_seams(
        &mut self,
        rails: &[EdgeId],
        touched: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        for &rail in rails {
            let Some(ends) = self.draft.edge(rail).map(scx_brep::Edge::ends) else {
                continue;
            };
            if ends[0] == ends[1] {
                continue;
            }
            // the end last first: a cut leaves the rail its start and a new edge its end
            for (at_end, v) in [(true, ends[1]), (false, ends[0])] {
                let Some((face, seam)) = self.seam_beside(rail, v) else {
                    continue;
                };
                if let Some((t, s)) = self.leaves_seam(rail, seam, at_end, budget)? {
                    let made = self.share_stretch(face, [rail, seam], v, [t, s], budget)?;
                    touched.extend(made.0);
                    new_edges.extend(made.1);
                    new_edges.retain(|&e| self.draft.edge(e).is_some());
                }
            }
        }
        Ok(())
    }

    /// The support of `rail` whose own seam ends at `v`, the rail's end, and that seam.
    fn seam_beside(&self, rail: EdgeId, v: VertexId) -> Option<(FaceId, EdgeId)> {
        let on = self.draft.edge(rail)?;
        on.fins().map(|f| f.face).find_map(|face| {
            let rec = self.draft.face(face)?.record();
            self.draft.vertex(v)?.edges().find_map(|x| {
                let ends = x.ends();
                let uses = rec
                    .loops
                    .iter()
                    .flat_map(|l| &l.uses)
                    .filter(|u| u.edge == x.id())
                    .count();
                (x.id() != rail && uses == 2 && ends[0] != ends[1]).then_some((face, x.id()))
            })
        })
    }

    /// Where `rail`, from its end (`at_end`) or its start, leaves `seam`, which ends there
    /// too: the parameters of the rail and of the seam. `None` where it leaves at once.
    fn leaves_seam(
        &self,
        rail: EdgeId,
        seam: EdgeId,
        at_end: bool,
        budget: &mut Budget,
    ) -> Result<Option<(f64, f64)>, InsertError> {
        let shape = |e: EdgeId| match self.draft.edge(e).map(|x| &x.geometry().shape) {
            Some(EdgeShape::Curve { curve, interval }) => Some((curve.clone(), *interval)),
            _ => None,
        };
        let (Some((rc, ri)), Some((sc, si))) = (shape(rail), shape(seam)) else {
            return Ok(None);
        };
        let at = |k: f64| {
            if at_end {
                ri.max() - k * ri.length()
            } else {
                ri.min() + k * ri.length()
            }
        };
        let origin = rc.point(at(0.0));
        let within = self.res.approx().mm();
        let on = |k: f64, budget: &mut Budget| -> Result<bool, InsertError> {
            Ok(
                piece_distance(&sc, &si, rc.point(at(k)), budget, self.stop)?
                    .is_some_and(|d| d <= within),
            )
        };
        // the shortest stretch that counts, by halving
        let mut lo = 1.0_f64;
        for _ in 0..HALVINGS {
            let half = 0.5 * lo;
            if (rc.point(at(half)) - origin).length() <= 2.0 * self.reach {
                break;
            }
            lo = half;
        }
        if lo >= 1.0 || !on(lo, budget)? {
            return Ok(None);
        }
        let mut hi = lo;
        while hi < 1.0 && on(hi, budget)? {
            lo = hi;
            hi = (2.0 * hi).min(1.0);
        }
        // the whole rail on the seam leaves nothing of the support beside it: not this case
        if on(hi, budget)? {
            return Ok(None);
        }
        for _ in 0..HALVINGS {
            let mid = 0.5 * (lo + hi);
            if on(mid, budget)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = at(lo);
        let Some(stretch) = Extent1d::spanning(at(0.0), t) else {
            return Ok(None);
        };
        if !self.on_curve_within([(&rc, &stretch), (&sc, &si)], within, budget)? {
            return Ok(None);
        }
        let Some(Inversion::Inside(foot)) = invert_on(&sc, &si, rc.point(t), budget, self.stop)?
        else {
            return Ok(None);
        };
        // the seam ends where the rail does: nothing of it is left to cut
        if !(si.min() < foot.at && foot.at < si.max()) {
            return Ok(None);
        }
        Ok(Some((t, foot.at)))
    }

    /// `rail` cut at `t` and `seam` at `s`, one place, and their stretches to `v` made one
    /// edge, the seam's, which `face`'s loop then has once. Gives the faces changed and the
    /// edges made.
    fn share_stretch(
        &mut self,
        face: FaceId,
        [rail, seam]: [EdgeId; 2],
        v: VertexId,
        [t, s]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<(Vec<FaceId>, Vec<EdgeId>), InsertError> {
        let bad = InsertError::Loop { face };
        let mut cut = |e: EdgeId, t: f64| -> Result<(VertexId, EdgeId, EdgeId), InsertError> {
            let (w, rest) = self.draft.split_edge(e, t).map_err(|_| bad.clone())?;
            // the piece that ends at `v`
            let near = self.draft.edge(rest).is_some_and(|x| x.ends().contains(&v));
            Ok(if near { (w, rest, rest) } else { (w, e, rest) })
        };
        let (w, near_rail, made_rail) = cut(rail, t)?;
        let (w_seam, near_seam, made_seam) = cut(seam, s)?;
        self.merge_vertex(w_seam, w, budget)?;
        let mut faces = self.merge_edge(face, near_rail, near_seam, budget)?;
        // the support ran up the stretch and back: the two uses side by side go
        let mut gone = false;
        self.draft
            .edit_face(face, |rec| {
                for l in &mut rec.loops {
                    let n = l.uses.len();
                    let at = (0..n).find(|&k| match (l.uses.get(k), l.uses.get((k + 1) % n)) {
                        (Some(a), Some(b)) => {
                            n > 2
                                && a.edge == near_seam
                                && b.edge == near_seam
                                && a.sense != b.sense
                        }
                        _ => false,
                    });
                    if let Some(k) = at {
                        let mut two = [k, (k + 1) % n];
                        two.sort_unstable();
                        l.uses.remove(two[1]);
                        l.uses.remove(two[0]);
                        gone = true;
                        break;
                    }
                }
            })
            .ok_or_else(|| bad.clone())?;
        if !gone {
            return Err(bad);
        }
        faces.push(face);
        let mut edges = vec![near_seam, made_seam];
        if made_rail != near_rail {
            edges.push(made_rail);
        }
        Ok((faces, edges))
    }

    /// Whether every point of the first piece is within `within` of the second, by the
    /// certified distance; `false` where that is not decided.
    fn on_curve_within(
        &self,
        [(a, ia), (b, ib)]: [(&Curve, &Extent1d); 2],
        within: f64,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        match curve_curve_gap(a, ia, b, ib, Aim::near(2.0 * within), budget, self.stop) {
            Ok(g) => Ok(g.exceeds(2.0 * within) == Some(false)),
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => Err(InsertError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        }
    }
}
