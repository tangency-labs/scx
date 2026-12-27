// Written for solidcorex. Apache-2.0.
//! An end that closes over the feet of a bore's seam where an opening parts it (rows
//! `PF9222`, `PF9223`, [`crate::seam_through`]). The opening's edges from the corner to the
//! two feet go ([`Insert::run_past`]). Where the seam's line crosses the end twice, each part
//! runs on to its own crossing. Where it does not, the two parts are one seam under the blend:
//! the loop that ran along the seam into the opening and on along the seam comes apart in two,
//! the seam's and the opening's, whose gap the end's cut closes, and the parts are joined.

use scx_brep::op::spanning;
use scx_brep::record::{EdgeUse, LoopRecord, UseGeom};
use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_surface::{Surface, standing_rounding};
use std::sync::Arc;

use super::{Insert, InsertError};
use crate::geom::{Off, enclosed};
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
    /// Its image on each side is proved over the whole of it, the gap too ([`one_use`]); what
    /// either part's edge and uses owe goes on with it ([`spanning`]).
    ///
    /// # Errors
    ///
    /// [`InsertError::Loop`] where a side has no such image; a spent budget or a stop.
    pub(super) fn join_under(&mut self, budget: &mut Budget) -> Result<(), InsertError> {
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
            let EdgeShape::Curve { curve, .. } = &ga.shape else {
                return Err(bad);
            };
            let mut rec = self
                .draft
                .face(o.face)
                .ok_or_else(|| bad.clone())?
                .record()
                .clone();
            let zone = self.res.zone().mm();
            let on = Whole {
                surface: &rec.surface,
                curve,
                over: &t,
                zone,
            };
            let mut gaps = Vec::with_capacity(2);
            for l in &mut rec.loops {
                on.join_uses(&mut l.uses, [a, b], &mut gaps, budget, self.stop)?;
            }
            if gaps.len() != 2 {
                return Err(bad);
            }
            let off = gaps.into_iter().fold(0.0, f64::max);
            let accuracy = recorded([ga.accuracy.as_ref(), gb.accuracy.as_ref()], off, zone)
                .map_err(|_| bad.clone())?;
            self.draft
                .edit_face(o.face, |r| r.loops = rec.loops)
                .ok_or_else(|| bad.clone())?;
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
            g.accuracy = accuracy;
            self.draft.remove_vertex(p);
            self.draft.remove_vertex(q);
        }
        Ok(())
    }
}

/// The record of a whole made of two parts with `had` and the piece between them, `off` from
/// what it is measured against all along: both parts' debts, and no less than either states
/// ([`spanning`]). `None` where neither has one and `off` is within `zone`, which having none
/// says.
///
/// # Errors
///
/// [`Off::Gap`] where neither has one and `off` is past the zone, or is no length.
fn recorded(
    had: [Option<&Arc<Recorded>>; 2],
    off: f64,
    zone: f64,
) -> Result<Option<Arc<Recorded>>, Off> {
    match had {
        [None, None] if off <= zone => Ok(None),
        [None, None] => Err(Off::Gap(Some(off))),
        [x, y] => spanning(x, y, Length::from_mm(off))
            .map(Some)
            .ok_or(Off::Gap(Some(off))),
    }
}

/// A seam made whole of two edges, on its face.
struct Whole<'a> {
    surface: &'a Surface,
    /// The first edge's curve, and so the whole's.
    curve: &'a Curve,
    over: &'a Through,
    zone: f64,
}

impl Whole<'_> {
    /// Makes each two uses of `a` and `b` in turn, either first, one use of `a` over the whole,
    /// and adds its gap to `gaps`. Two that are no one image ([`Self::one_use`]) stay.
    fn join_uses(
        &self,
        uses: &mut Vec<EdgeUse>,
        [a, b]: [EdgeId; 2],
        gaps: &mut Vec<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        let mut i = 0;
        while i < uses.len() && uses.len() > 1 {
            let j = (i + 1) % uses.len();
            let pair = match (uses.get(i), uses.get(j)) {
                (Some(x), Some(y)) if (x.edge, y.edge) == (a, b) => Some((x, y)),
                (Some(x), Some(y)) if (x.edge, y.edge) == (b, a) => Some((y, x)),
                _ => None,
            };
            if let Some((x, y)) = pair
                && let Some((one, gap)) = self.one_use(x, y, budget, stop)?
            {
                if let Some(slot) = uses.get_mut(i) {
                    *slot = one;
                }
                uses.remove(j);
                gaps.push(gap);
            }
            i += 1;
        }
        Ok(())
    }

    /// `x` run on over `y`, and at least its gap from the seam's curve over the whole of it.
    /// `None` where `x`'s image has no such continuation: it is not given there, leaves the
    /// curve anywhere, the piece between the two too, by more than the zone and both uses'
    /// bounds, or ends on another copy of the chart than `y`.
    // perf: PF9223: one certified gap search a side, in every mode, only for a seam made whole
    fn one_use(
        &self,
        x: &EdgeUse,
        y: &EdgeUse,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(EdgeUse, f64)>, InsertError> {
        let (
            UseGeom::Pcurve { curve: pc, .. },
            UseGeom::Pcurve {
                curve: on,
                interval,
            },
        ) = (&x.geom, &y.geom)
        else {
            return Ok(None);
        };
        let whole = self.over.whole;
        if x.sense != y.sense || !holds(pc, whole) {
            return Ok(None);
        }
        // the same copy of the chart: no more than the zone apart in space on the way there
        let same = [interval.min(), interval.max()].into_iter().all(|s| {
            let (p, q) = (pc.point(s + self.over.shift), on.point(s));
            p == q || (self.surface.displacement(p, q)).is_some_and(|d| d <= self.zone)
        });
        if !same {
            return Ok(None);
        }
        let had = [&x.bound, &y.bound]
            .into_iter()
            .flatten()
            .fold(self.zone, |far, r| far.max(r.acc.length().mm()));
        let gap = match enclosed(self.surface, pc, self.curve, whole, self.zone, budget, stop) {
            Ok(gap) => round_up(gap + standing_rounding(self.curve, self.surface, whole)),
            Err(Off::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
            Err(Off::Stopped) => return Err(InsertError::Stopped),
            Err(Off::Gap(_)) => return Ok(None),
        };
        if !(gap <= had) {
            return Ok(None);
        }
        let Ok(bound) = recorded([x.bound.as_ref(), y.bound.as_ref()], gap, self.zone) else {
            return Ok(None);
        };
        let mut one = x.clone();
        one.geom = UseGeom::Pcurve {
            curve: pc.clone(),
            interval: whole,
        };
        one.bound = bound;
        Ok(Some((one, gap)))
    }
}

/// Whether `curve` is given over `over`.
fn holds(curve: &Curve2, over: Extent1d) -> bool {
    match curve.domain() {
        ParamDomain::Bounded(d) => {
            matches!(curve, Curve2::Line(_)) || d.min() <= over.min() && over.max() <= d.max()
        }
        _ => true,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::op::owing;
    use scx_curve::{Line, Line2};
    use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Accuracy;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Cylinder;

    const ZONE: f64 = 1e-6;

    /// The image of the cylinder's seam at `u`, a line over the whole of it.
    fn straight(u: f64) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap())
    }

    /// The same, over 0 to 3 alone and `off` along it at 1.5, exact outside 1 to 2.
    fn bent(u: f64, off: f64) -> Curve2 {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.5, 2.0, 3.0, 3.0]).unwrap();
        let points = [0.0, 1.0, 1.5 + off, 2.0, 3.0].map(|v| [u, v]).to_vec();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn used(e: EdgeId, curve: Curve2, over: [f64; 2]) -> EdgeUse {
        let interval = Extent1d::new(over[0], over[1]).unwrap();
        EdgeUse::new(e, Sense::Forward, UseGeom::Pcurve { curve, interval })
    }

    /// The unit cylinder's seam over 0 to 1 imaged by `x` and over 2 to 3 by `y`, made one.
    fn joined(x: &EdgeUse, y: &EdgeUse) -> Option<(EdgeUse, f64)> {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let bore = Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        let of = |a, b| Extent1d::new(a, b).unwrap();
        Whole {
            surface: &Surface::Cylinder(bore),
            curve: &Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z).unwrap()),
            over: &Through {
                gap: of(1.0, 2.0),
                whole: of(0.0, 3.0),
                shift: 0.0,
            },
            zone: ZONE,
        }
        .one_use(x, y, &mut Budget::new(1 << 22), &Stop::new())
        .unwrap()
    }

    /// An image exact on both parts of the seam and 1e-3 off it between them is no image of the
    /// whole, on either side of the chart; one that holds there is, and states what it is off.
    #[test]
    fn an_image_is_read_between_the_parts_too() {
        let [a, b] = [0, 1].map(EdgeId::from_raw);
        for u in [0.0, core::f64::consts::TAU] {
            let y = used(b, straight(u), [2.0, 3.0]);
            for off in [1e-3, -1e-3] {
                assert!(joined(&used(a, bent(u, off), [0.0, 1.0]), &y).is_none());
            }
            for x in [straight(u), bent(u, 0.0), bent(u, 5e-7)] {
                let (one, gap) = joined(&used(a, x, [0.0, 1.0]), &y).unwrap();
                assert!(gap <= ZONE && one.bound.is_none());
                assert!(
                    matches!(one.geom, UseGeom::Pcurve { interval, .. } if interval.length() == 3.0)
                );
            }
            // a use that states less than the whole is off states the whole's
            let mut x = used(a, bent(u, 5e-7), [0.0, 1.0]);
            x.bound = Some(certified(1e-9));
            let r = joined(&x, &y).unwrap().0.bound.unwrap();
            assert!(r.acc.length().mm() >= 5e-7);
        }
        // the other side of the chart is another image
        let y = used(b, straight(core::f64::consts::TAU), [2.0, 3.0]);
        assert!(joined(&used(a, straight(0.0), [0.0, 1.0]), &y).is_none());
    }

    fn certified(mm: f64) -> Arc<Recorded> {
        let bound = Length::from_mm(mm);
        Arc::new(Recorded {
            acc: Accuracy::new(bound).unwrap(),
            basis: Basis::Certified(Cert {
                claim: Claim::PcurveOnSurface,
                bound,
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        })
    }

    /// A narrow part that owes a proof beside a wider certified one, either first, and both
    /// owing: the whole owes what each did, and states the wider.
    #[test]
    fn what_either_part_owes_the_whole_owes() {
        let owed = |o: Owed, mm: f64| owing(Basis::Sampled { owed: o }, Some(&certified(mm)));
        let (narrow, wide) = (owed(Owed::RailEnd, 1e-8), certified(1e-5));
        let other = owed(Owed::BandCutSections, 1e-5);
        let kept = |x: &Arc<Recorded>, y: &Arc<Recorded>| {
            recorded([Some(x), Some(y)], 1e-9, ZONE)
                .ok()
                .flatten()
                .unwrap()
        };
        for r in [kept(&narrow, &wide), kept(&wide, &narrow)] {
            assert_eq!(r.basis.owed(), Some(Owed::RailEnd));
            assert_eq!(r.acc, wide.acc);
        }
        for r in [kept(&narrow, &other), kept(&other, &narrow)] {
            let both = narrow.basis.debts().with(other.basis.debts());
            assert_eq!((r.basis.debts(), both.sampled().count()), (both, 2));
        }
        let [a, b] = [0, 1].map(EdgeId::from_raw);
        let mut x = used(a, straight(0.0), [0.0, 1.0]);
        let mut y = used(b, straight(0.0), [2.0, 3.0]);
        for (p, q) in [(&narrow, &wide), (&wide, &narrow)] {
            (x.bound, y.bound) = (Some(p.clone()), Some(q.clone()));
            let r = joined(&x, &y).unwrap().0.bound.unwrap();
            assert_eq!((r.basis.owed(), r.acc), (Some(Owed::RailEnd), wide.acc));
        }
    }
}
