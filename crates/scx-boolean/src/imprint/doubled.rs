// Written for solidcorex. Apache-2.0.
//! A section doubled by a lying piece (`PF2794`): an operand edge lying on the other
//! operand's face over a stretch beside one of that face's sections, the two joining the
//! same two draft vertices and within coincidence of each other over their whole length, are
//! one edge (Brett's sub-resolution ruling, 12-10, clause (a): entities within
//! `max(res, acc1, acc2)` coincide). Kept apart they bound a two-edge loop of no area on the
//! face and on the operand edge's own face beside it, whose turn no certified area shows
//! (`LoopSense`).
//!
//! The case: a right- and a left-handed thread groove united and cut from a shaft whose end
//! lies where their root edges cross. The union's vertex at the crossing lies `1.37e-6` below
//! the shaft's end; the root helix rises `0.057` a unit there, so a `2.4e-5` stretch of it
//! lies on the end plane beside the plane's section of the root cylinder, both ending at the
//! vertex and where the helix meets the plane.
//!
//! The operand's piece is kept: it already bounds the operand's faces, and the section is
//! dropped from every face it cuts. The kept edge records the measured bound of how far the
//! section stood from it (clause (d)), at least what it recorded before. It stands for the
//! section from then on: a crossing of the face with the operand's faces, so it seeds no
//! class (a lying piece seeds none) and is not kept as a contact along the face (no slit,
//! `BO31b`): where the face's own trace drops it as a cut that dangles, the face passes
//! beside it, which is where the section's surfaces part (clause (b): no edge of four fins).

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, VertexId};
use scx_curve::circle_gap::distance_range;
use scx_curve::proximity::NearBy;
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;

use super::{Build, record_gap};
use crate::error::{BooleanDefect, BooleanError, NurbsSite};
use crate::faceface::FaceFace;
use crate::geom::nurbs_at;
use crate::geom::recorded;
use crate::passing_edge::{bounds_nothing, one_line};

impl Build<'_> {
    /// Folds each section into the lying piece it doubles (module docs). A section is folded
    /// where it cuts the face the piece lies on and a face of the piece's own edge, and every
    /// point of it is proved within the two edges' coincidence of the piece ([`near`]).
    /// The section joins the piece's two draft vertices, or runs between them as a chain of
    /// such sections through vertices where the other operand's face meets operand edges
    /// (`PF3671`, below).
    ///
    /// A chain. A face of one operand that runs along an edge of the other, within the
    /// edge's accuracy, meets that edge's face in a section beside it. Where the face also
    /// meets another edge at the lying piece's end at a slant, it meets it a little along
    /// that edge, and the section is cut there into two (`TvcMountC`: `8.3e-5` along the
    /// next edge of a planar triangle, the section `1e-5` off its NURBS edge). Neither piece
    /// joins the lying piece's two vertices, so the section was kept as a cut, and the face's
    /// trace met a lens a hair wide along the edge whose two ends it could not order alike.
    /// Each piece of the chain is within coincidence of the lying piece, so the whole section
    /// is: it is that edge, and each piece is folded into it. The vertices inside the chain
    /// stay where operand edges were split at them.
    // perf: added work (PF2794, PF3671): per lying piece inside a face, one scan of that
    // face's cut list for sections at the piece's ends, and a walk along them; only a section
    // or chain that joins the piece's two ends reads the curves' hulls, or, beside a curve with
    // no closed-form distance, runs the certified nearness proof.
    pub(super) fn doubled(
        &mut self,
        ff: &FaceFace,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        // Chains first: a section that is one piece of a chain doubling one lying piece may
        // also join the two ends of a short lying piece at the chain's end (TvcMountC: the
        // `7.4e-5` piece beside the next edge's first `8.3e-5`); folded there first, it would
        // leave the rest of the chain as a cut that ends off the long piece's end, a sliver.
        //
        // `was`: each piece's record before any fold, over both passes and every face the
        // piece lies on. A fold widens the record on the draft to what it proved; were the
        // next section held to that, a chain cleared at a wider reach would pay for a section
        // that stands past its own (PF6930).
        let mut was = BTreeMap::new();
        for chains in [true, false] {
            self.doubled_pass(ff, chains, &mut was, budget, stop)?;
        }
        Ok(())
    }

    /// One pass of [`Self::doubled`]: the chains of two or more sections (`chains`), or the
    /// single sections, each held to its piece's record in `was`.
    fn doubled_pass(
        &mut self,
        ff: &FaceFace,
        chains: bool,
        was: &mut BTreeMap<EdgeId, Option<Accuracy>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        for l in &ff.lying {
            if l.along.is_some() {
                continue;
            }
            let (_, p) = self.piece_at(l.side, l.edge, l.t.mid())?;
            let ends = p.ends;
            if ends[0] == ends[1] {
                continue;
            }
            let Some(own) = self.ops.of(l.side).edge(l.edge) else {
                continue;
            };
            let seam = (own.fins().next()).is_some_and(|x| bounds_nothing(own, x.face));
            // Both lying and fold leave each face's cuts sorted. Read the
            // adjacent lists once and test membership before searching
            // the sections, which span both operands.
            let beside: Vec<_> = own
                .fins()
                .filter_map(|x| self.cut.get(&(l.side, x.face)))
                .collect();
            if beside.is_empty() {
                continue;
            }
            let on = (l.side.other(), l.face);
            // The crossing sections of the face that also cut a face beside the piece's own
            // edge, with their ends. A tangent one is a contact along its line, which the
            // build keeps as a slit (`BO31b`).
            let mut found: Vec<(EdgeId, [VertexId; 2])> = self
                .cut
                .get(&on)
                .into_iter()
                .flatten()
                .filter_map(|&s| {
                    if !beside.iter().any(|c| c.binary_search(&s).is_ok()) {
                        return None;
                    }
                    let i = self.sections.iter().position(|&x| x == s)?;
                    // A section already folded is a lying piece now.
                    if s == p.edge
                        || self.folded.binary_search(&s).is_ok()
                        || ff.sections.get(i)?.contact == Contact::Tangent
                    {
                        return None;
                    }
                    Some((s, self.geometry(s)?.ends))
                })
                .collect();
            let Some(kg) = self.geometry(p.edge) else {
                continue;
            };
            let EdgeShape::Curve {
                curve: kc,
                interval: kt,
            } = &kg.shape
            else {
                continue;
            };
            let (kc, kt) = (kc.clone(), *kt);
            let (now, kends) = (recorded(kg.accuracy.as_deref()), kg.ends);
            // No fold reaches the piece before its first look here, so that is its record.
            let ka = *was.entry(p.edge).or_insert(now);
            let mut held = now.map_or(0.0, |a| a.length().mm());
            // Each face beside the piece's edge may cut the face along it (a bar's ridge on a
            // wall: both of its slopes, PF6930): every section, and every
            // unambiguous chain, that joins the ends is read, against the piece's record as it
            // was before any fold. Two chains out of one end are ambiguous: neither is read.
            while let Some(chain) = self.chain(&found, ends) {
                found.retain(|(s, _)| !chain.contains(s));
                if (chain.len() > 1) != chains {
                    continue;
                }
                // Every piece of the chain within coincidence of the piece, each bound kept.
                let mut bounds = Vec::with_capacity(chain.len());
                for &s in &chain {
                    let Some(sg) = self.geometry(s) else { break };
                    let EdgeShape::Curve {
                        curve: sc,
                        interval: st,
                    } = &sg.shape
                    else {
                        break;
                    };
                    let sa = recorded(sg.accuracy.as_deref());
                    let reach = self.ops.coincidence(ka, sa);
                    // The stretch ending at a vertex the section shares with the piece (coordinator
                    // ruling for PF3671, the triangle bound): the section's end lies within its
                    // own gap and the vertex's record of the vertex (stage 5's reach pass widens
                    // the vertex, not the section, to hold an end standing off it: PF3406, so the
                    // section's record alone no longer holds the end), and the piece's end within
                    // the piece's, so the section's end lies within the sum of the piece's end, a
                    // point of the piece. A ball of that sum about the piece's end holds that
                    // stretch, its points within the sum of the piece. A lens whose largest
                    // distance is at such an end (the section's gap is that distance) proves no
                    // less than its own gap otherwise. The rest of the section still proves within
                    // `reach`.
                    let (balls, ends_bound) = self.end_balls(&kc, kt, kends, sg.ends, add(ka, sa));
                    let failed = |e| match e {
                        CurveError::Exhausted(x) => BooleanError::of_budget(x),
                        CurveError::Stopped => BooleanError::Cancelled,
                        _ => nurbs_at(l.edge, l.side, NurbsSite::CurveSearch),
                    };
                    let mut d = near(&kc, kt, sc, *st, reach, &balls, ends_bound, budget, stop)
                        .map_err(failed)?;
                    // A seam that ends farther from the section than the coincidence at a vertex that
                    // holds both: the stretch at the vertex is the vertex's (PF12710, [`one_line`]).
                    if d.is_none() && seam && chain.len() == 1 {
                        let [Some(x), Some(y)] = kends.map(|v| self.draft.vertex(v)) else {
                            break;
                        };
                        let places = [x.point(), y.point()];
                        let zone = self.ops.coincidence(None, None);
                        d = one_line((&kc, kt), (sc, *st), places, [reach, zone], budget, stop)
                            .map_err(failed)?;
                    }
                    match d {
                        Some(d) => bounds.push(d),
                        None => break,
                    }
                }
                if bounds.len() != chain.len() {
                    continue;
                }
                held = bounds.iter().copied().fold(held, f64::max);
                for &s in &chain {
                    self.fold(s, p.edge)?;
                }
                record_gap(&mut self.draft, p.edge, held)?;
            }
        }
        Ok(())
    }

    /// The balls about the piece's ends (curve `kc` over `kt`, ending at the draft vertices
    /// `kends`) that the section ending at `sends` shares with it, each of the triangle bound
    /// `sum` (the piece's and the section's records) and the shared vertex's own record, which
    /// holds the section's end where stage 5's reach pass widened it (`PF3406`); and the
    /// largest of those bounds, at least `sum`'s (`near`'s `ends_bound`).
    pub(super) fn end_balls(
        &self,
        kc: &Curve,
        kt: Extent1d,
        kends: [VertexId; 2],
        sends: [VertexId; 2],
        sum: Option<Accuracy>,
    ) -> (Vec<(Point3, f64)>, f64) {
        let balls: Vec<(Point3, f64)> = [(kends[0], kt.min()), (kends[1], kt.max())]
            .into_iter()
            .filter(|(v, _)| sends.contains(v))
            .map(|(v, t)| {
                let held = self.draft.vertex(v).and_then(|x| recorded(x.accuracy()));
                (kc.point(t), self.ops.coincidence(add(sum, held), None))
            })
            .collect();
        let bound = balls
            .iter()
            .map(|b| b.1)
            .fold(self.ops.coincidence(sum, None), f64::max);
        (balls, bound)
    }

    /// The sections among `found` that run from `ends[0]` to `ends[1]`: the one that joins
    /// them, else the chain of them that does, each vertex inside it the end of exactly two
    /// of them and of an operand edge's piece (where the other operand's face met that edge).
    /// `None` where there is none, or more than one way on.
    fn chain(&self, found: &[(EdgeId, [VertexId; 2])], ends: [VertexId; 2]) -> Option<Vec<EdgeId>> {
        let mut want = ends;
        want.sort_unstable();
        if let Some(&(s, _)) = found.iter().find(|(_, se)| {
            let mut se = *se;
            se.sort_unstable();
            se == want
        }) {
            return Some(vec![s]);
        }
        let at = |v: VertexId| found.iter().filter(move |(_, se)| se.contains(&v));
        let mut chain: Vec<EdgeId> = Vec::new();
        let mut v = ends[0];
        while v != ends[1] {
            let mut next = at(v).filter(|(s, _)| !chain.contains(s));
            let (s, se) = next.next()?;
            if next.next().is_some() || chain.len() >= found.len() {
                return None;
            }
            // A vertex inside the chain: where a piece of an operand edge ends, and no third
            // section of the face.
            if v != ends[0] {
                let split = self.edges.values().flatten().any(|q| q.ends.contains(&v));
                if !split || at(v).count() != 2 {
                    return None;
                }
            }
            chain.push(*s);
            v = if se[0] == v { se[1] } else { se[0] };
            if v == ends[0] {
                return None;
            }
        }
        (chain.len() > 1).then_some(chain)
    }

    /// Folds the section `s` into the lying piece's edge `keep`: `keep` stands for it in
    /// every face's cuts and in stage 4's sections, and it is no longer a cut of its own.
    pub(super) fn fold(&mut self, s: EdgeId, keep: EdgeId) -> Result<(), BooleanError> {
        self.draft
            .merge_edge(s, keep)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        for c in self.cut.values_mut() {
            for e in c.iter_mut().filter(|e| **e == s) {
                *e = keep;
            }
            c.sort_unstable();
            c.dedup();
        }
        self.cuts.retain(|&e| e != s);
        // The sections stay in step with stage 4's: the folded one is the piece's edge now.
        for e in self.sections.iter_mut().filter(|e| **e == s) {
            *e = keep;
        }
        if let Err(at) = self.folded.binary_search(&keep) {
            self.folded.insert(at, keep);
        }
        self.made.retain(|&e| e != s);
        for g in self.given.values_mut() {
            g.retain(|x| x.edge != s);
        }
        Ok(())
    }
}

/// Two records added, either alone where the other is missing.
fn add(x: Option<Accuracy>, y: Option<Accuracy>) -> Option<Accuracy> {
    match (x, y) {
        (Some(x), Some(y)) => Accuracy::new(x.sum(y)),
        (x, y) => x.or(y),
    }
}

/// A bound on how far any point of `other` over `to` lies from `keep` over `tk`, where it is
/// within `reach`; `None` where none is proved. The route is chosen from `keep`'s kind:
/// - a line: the largest distance of `other`'s hull from `keep`'s segment
///   ([`Curve::farthest_from_segment`]; exact for a line `other`: its ends');
/// - a circle or an ellipse (a closed-form distance range): [`apart`]'s bound on its chord
///   frame;
/// - a NURBS curve, whose control hull spans its whole bow: the certified nearness proof
///   [`Curve::proved_near`] (the pin's `curves_near`), which halves `other` until each
///   piece's tube lies within `reach` of `keep` or within one of the balls `ends`; the
///   bound is then `reach`, or the larger of `reach` and `ends_bound` where a ball cleared a
///   piece ([`NearBy::Ball`]; `ends_bound` is the caller's bound on how far a point of a
///   ball lies from `keep`). Balls given but not read leave the bound at `reach`.
///
/// # Errors
///
/// [`CurveError`] where the proof runs out of budget or is stopped.
pub(crate) fn near(
    keep: &Curve,
    tk: Extent1d,
    other: &Curve,
    to: Extent1d,
    reach: f64,
    ends: &[(Point3, f64)],
    ends_bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let o = keep.point(tk.min());
    let Some((_, u)) = (keep.point(tk.max()) - o).length_and_unit() else {
        return Ok(None);
    };
    if matches!(keep, Curve::Line(_)) {
        let far = other.farthest_from_segment(to.min(), to.max(), o, keep.point(tk.max()));
        return Ok(far.filter(|&d| d <= reach));
    }
    if distance_range(keep, tk, o, u.as_vec()).is_some() {
        return Ok(apart(keep, tk, other, to).filter(|&d| d <= reach));
    }
    // The bound actually used: the balls' only where one cleared a piece (lens-review-1).
    Ok(
        match other.proved_near_by(&to, keep, &tk, reach, ends, budget, stop)? {
            None => None,
            Some(NearBy::Radius) => Some(reach),
            Some(NearBy::Ball) => Some(reach.max(ends_bound)),
        },
    )
}

/// A bound on how far any point of `other` over `to` lies from `keep` over `tk`, two curves
/// joining the same two points, on `keep`'s chord frame: a point of `other` whose place along
/// the chord lies between `keep`'s ends has a point of `keep` at the same place (the curve
/// passes every place between its ends), the two at most their distances off the chord
/// apart; past that range, add how far past. The distances are exact for a line, a circle
/// and an ellipse ([`distance_range`]) and read from the hull of a NURBS piece's control
/// points otherwise (which holds the piece). `None` where the chord has no length or a curve
/// no hull.
pub(super) fn apart(keep: &Curve, tk: Extent1d, other: &Curve, to: Extent1d) -> Option<f64> {
    let o = keep.point(tk.min());
    let (len, u) = (keep.point(tk.max()) - o).length_and_unit()?;
    let [_, y, z] = u.as_vec().make_unit_ortho_vectors(None).ok()?;
    let along = u.as_vec();
    let across = [y.as_vec(), z.as_vec()];
    let (_, kx) = spread(keep, tk, o, along, across)?;
    let (oa, ox) = spread(other, to, o, along, across)?;
    let past = (-oa.0).max(oa.1 - len).max(0.0);
    let x = kx + ox;
    let d = (x * x + past * past).sqrt();
    d.is_finite().then_some(d)
}

/// The range of `curve` over `t` along `along` from `o`, and a bound on how far it stands
/// off that line (the two `across` ranges' largest sizes, combined).
fn spread(
    curve: &Curve,
    t: Extent1d,
    o: Point3,
    along: Vec3,
    across: [Vec3; 2],
) -> Option<((f64, f64), f64)> {
    let off = |(lo, hi): (f64, f64)| -> f64 { lo.abs().max(hi.abs()) };
    let ranges = if let Some(a) = distance_range(curve, t, o, along) {
        [
            a,
            distance_range(curve, t, o, across[0])?,
            distance_range(curve, t, o, across[1])?,
        ]
    } else {
        // The hull's points, each within `rounding` of the exact one per coordinate.
        let (points, rounding) = curve.hull_points(t.min(), t.max())?;
        let grow = rounding * 3.0_f64.sqrt();
        let range = |n: Vec3| {
            let (lo, hi) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let d = (*q - o).dot(n);
                    (lo.min(d), hi.max(d))
                });
            (lo - grow, hi + grow)
        };
        [range(along), range(across[0]), range(across[1])]
    };
    let [a, h1, h2] = ranges;
    let (h1, h2) = (off(h1), off(h2));
    let r = (h1 * h1 + h2 * h2).sqrt();
    (a.0.is_finite() && a.1.is_finite() && r.is_finite()).then_some((a, r))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{add, apart, near};

    /// A cubic Bezier in the xy plane over `[0, 1]`.
    fn bezier(net: [[f64; 2]; 4]) -> Curve {
        let net = net.iter().map(|p| [p[0], p[1], 0.0]).collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap()))
    }

    /// The shape of `TvcMountC`'s face 60 lens: a bowed NURBS edge from about `(0, 0)` to
    /// `(10, 0)`, its own ends `drop` below the vertices there, and a section joining the
    /// same two vertices whose curve ends `A` from them along the edge's end normals (its
    /// gap: the farthest it stands from the edge) and stands `A / 2` beside the edge
    /// between, plus `bulge` along its inner net points. The edge's recorded accuracy is
    /// `KA`. With no drop the edge bows towards the section's ends, so near them the section
    /// stands `A` off it to rounding (the osculating circle about the end), which no piece's
    /// tube proves within the reach `A`: only the end balls hold that stretch, as on #779.
    const A: f64 = 4e-5;
    const KA: f64 = 1e-5;

    fn lens(drop: f64, bulge: f64) -> (Curve, Curve, Extent1d) {
        let m = 0.05;
        let keep = bezier([
            [0.0, -drop],
            [10.0 / 3.0, m],
            [20.0 / 3.0, m],
            [10.0, -drop],
        ]);
        let inner = A / 2.0 + bulge;
        // the edge's unit normal at its start, towards the section (mirrored at its end)
        let (tx, ty): (f64, f64) = (10.0 / 3.0, m + drop);
        let len = (tx * tx + ty * ty).sqrt();
        let (nx, ny) = (-ty / len * A, tx / len * A);
        let other = bezier([
            [nx, ny],
            [10.0 / 3.0, m + inner],
            [20.0 / 3.0, m + inner],
            [10.0 - nx, ny],
        ]);
        (keep, other, Extent1d::new(0.0, 1.0).unwrap())
    }

    /// The balls about the edge's ends of the triangle bound `A + KA`, a rounding over it,
    /// and the bound.
    fn balls(keep: &Curve) -> ([(Point3, f64); 2], f64) {
        let sum = (A + KA) * (1.0 + 1e-12);
        ([(keep.point(0.0), sum), (keep.point(1.0), sum)], sum)
    }

    /// A section whose largest distance from a NURBS edge is its gap at its ends folds with
    /// the triangle bound: the stretches ending at the shared vertices are held by balls
    /// about the edge's ends of the section's gap plus the edge's, the rest is within the
    /// reach, and the sum is the bound recorded.
    #[test]
    fn a_lens_whose_widest_place_is_its_ends_folds_by_the_triangle_bound() {
        let (keep, other, t) = lens(0.0, 0.0);
        let (balls, sum) = balls(&keep);
        let d = near(
            &keep,
            t,
            &other,
            t,
            A,
            &balls,
            sum,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(d, Some(sum));
        // without the balls it does not fold: the triangle bound is what proves it
        let d = near(
            &keep,
            t,
            &other,
            t,
            A,
            &[],
            sum,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(d, None);
    }

    /// Balls given but not read leave the bound at the reach (lens-review-1): a section
    /// `A / 2` beside a straight NURBS edge all along proves within the reach on its first
    /// piece, so the triangle bound's sum, which would record up to `KA` more, is not taken.
    #[test]
    fn a_lens_proved_without_its_end_balls_records_the_reach() {
        let keep = bezier([
            [0.0, 0.0],
            [10.0 / 3.0, 0.0],
            [20.0 / 3.0, 0.0],
            [10.0, 0.0],
        ]);
        let h = A / 2.0;
        let other = bezier([[0.0, h], [10.0 / 3.0, h], [20.0 / 3.0, h], [10.0, h]]);
        let t = Extent1d::new(0.0, 1.0).unwrap();
        let (balls, sum) = balls(&keep);
        let d = near(
            &keep,
            t,
            &other,
            t,
            A,
            &balls,
            sum,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(d, Some(A));
    }

    /// A section whose middle stands past the reach is not folded, whatever the balls at its
    /// ends: they hold only the stretches ending at the shared vertices.
    #[test]
    fn a_lens_wider_than_the_reach_inside_does_not_fold() {
        let (keep, other, t) = lens(0.0, 3.0 * A);
        let (balls, sum) = balls(&keep);
        let d = near(
            &keep,
            t,
            &other,
            t,
            A,
            &balls,
            sum,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(d, None);
    }

    /// Nor is one whose stretch leaving a ball still stands past the reach: the edge's ends
    /// stand `KA` off the vertices, so the section's ends stand `A + KA` from the edge, and
    /// its points past the balls more than `A`.
    #[test]
    fn a_lens_past_the_reach_beyond_its_end_balls_does_not_fold() {
        let (keep, other, t) = lens(KA, 0.0);
        let (balls, sum) = balls(&keep);
        let d = near(
            &keep,
            t,
            &other,
            t,
            A,
            &balls,
            sum,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(d, None);
    }

    /// PF3406 review FIX3: a chain section whose end stands off the vertex it shares with the
    /// lying piece past its own record (stage 5's reach pass widened the vertex to hold it,
    /// the section keeping its record) still folds: the end balls add the shared vertex's
    /// record to the triangle bound. The `lens` section ends `A` off the edge's ends; its own
    /// record is `A / 2`, the vertices' `A / 2`. Without the vertices' records the balls
    /// (`KA + A / 2`) do not reach its ends and it does not fold.
    #[test]
    fn a_section_ending_off_its_shared_vertex_past_its_record_still_folds() {
        use scx_brep::{Document, VertexRecord};
        use scx_num::cert::{Proofs, Recorded};
        use scx_num::frame::Frame;
        use scx_num::units::{Accuracy, Length};
        use scx_num::vector3d::Vec3;
        use scx_testkit::bodies::made::block;

        use crate::geom::Operands;
        use crate::imprint::Build;

        let doc = Document::default();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let unit = || block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body;
        let (a, other) = (unit(), unit());
        let (keep, section, t) = lens(0.0, 0.0);
        let sa = Accuracy::new(Length::from_mm(A / 2.0));
        let ka = Accuracy::new(Length::from_mm(KA));
        for (held, folds) in [(None, false), (Some(A / 2.0), true)] {
            let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
            let mut v = |p: Point3| {
                let mut r = VertexRecord::new(p);
                r.accuracy =
                    held.and_then(|mm| Recorded::measured(Length::from_mm(mm)).map(Arc::new));
                b.draft.add_vertex(r).unwrap()
            };
            let ends = [v(keep.point(0.0)), v(keep.point(1.0))];
            let (balls, bound) = b.end_balls(&keep, t, ends, ends, add(ka, sa));
            assert_eq!(balls.len(), 2);
            let d = near(
                &keep,
                t,
                &section,
                t,
                A,
                &balls,
                bound,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(d.is_some(), folds, "{held:?}: {balls:?}");
            if let Some(d) = d {
                assert!(d >= A + KA && d <= bound, "{d} {bound}");
            }
        }
    }

    fn line(a: Point3, b: Point3) -> Curve {
        Curve::Line(Line::through(a, b).unwrap())
    }

    /// Two lines between nearly the same points: the bound is how far the other stands off
    /// the kept one's line, across and past its ends.
    #[test]
    fn two_lines_apart_by_their_ends() {
        let keep = line(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0));
        let tk = Extent1d::new(0.0, 1.0).unwrap();
        let other = line(Point3::new(0.0, 0.0, 1e-6), Point3::new(1.0, 0.0, 0.0));
        let to = Extent1d::new(0.0, 1.0).unwrap();
        let d = apart(&keep, tk, &other, to).unwrap();
        assert!((d - 1e-6).abs() < 1e-12, "{d}");
        // Past the kept one's end by 2e-6.
        let other = line(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0 + 2e-6, 0.0, 0.0),
        );
        let d = apart(&keep, tk, &other, to).unwrap();
        assert!((d - 2e-6).abs() < 1e-12, "{d}");
    }

    /// A chord with no length gives no bound.
    #[test]
    fn a_closed_chord_has_no_bound() {
        let keep = line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0));
        let t = Extent1d::new(0.5, 0.5).unwrap();
        assert!(apart(&keep, t, &keep, t).is_none());
    }

    /// The chain of sections doubling a lying piece (`TvcMountC`'s face 27: sections 526 and 527
    /// between the two ends of edge 167, split where the other face meets edge 166): found
    /// where each inner vertex ends a piece of an operand edge and two of the sections, not
    /// where an inner vertex ends no operand piece or three sections, nor where a single
    /// section already joins the ends.
    #[test]
    fn a_chain_of_sections_is_found_through_operand_vertices_only() {
        use scx_brep::{Document, EdgeId, VertexId, VertexRecord};
        use scx_num::cert::Proofs;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_testkit::bodies::made::block;

        use crate::geom::{Operands, Side};
        use crate::imprint::{Build, Piece};

        let doc = Document::default();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let unit = || block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body;
        let (a, other) = (unit(), unit());
        let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
        let mut v = |x: f64| {
            b.draft
                .add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))
                .unwrap()
        };
        let (v0, v1, v2, v3) = (v(0.0), v(1.0), v(2.0), v(3.0));
        let (s1, s2, s3, s4) = (
            EdgeId::from_raw(101),
            EdgeId::from_raw(102),
            EdgeId::from_raw(103),
            EdgeId::from_raw(104),
        );
        let ends: [VertexId; 2] = [v0, v2];
        let found = [(s1, [v0, v1]), (s2, [v2, v1])];
        // No operand piece ends at v1: no chain.
        assert_eq!(b.chain(&found, ends), None);
        b.edges.insert(
            (Side::A, EdgeId::from_raw(7)),
            vec![Piece {
                edge: EdgeId::from_raw(8),
                reversed: false,
                shared: false,
                t: None,
                ends: [v1, v3],
            }],
        );
        assert_eq!(b.chain(&found, ends), Some(vec![s1, s2]));
        // A third section at v1: no chain.
        let three = [(s1, [v0, v1]), (s2, [v2, v1]), (s3, [v1, v3])];
        assert_eq!(b.chain(&three, ends), None);
        // One section joining the ends is the chain alone.
        let one = [(s1, [v0, v1]), (s2, [v2, v1]), (s4, [v2, v0])];
        assert_eq!(b.chain(&one, ends), Some(vec![s4]));
    }

    /// The coincidence distance of the default document, mm.
    const ZONE: f64 = 1e-5;

    /// A section beside a piece, for [`folds`].
    struct Beside {
        /// Which of the other operand's faces it cuts, and the piece lies on.
        face: usize,
        /// How far its middle stands off the piece, and its own record.
        bow: f64,
        held: f64,
        /// Whether it is cut in two at its middle, where an operand's edge ends.
        chain: bool,
    }

    /// Runs [`Build::doubled`] on one edge of a unit cube, its record empty, lying on faces
    /// of another with the sections `all` beside it, each two straight runs that meet at its
    /// middle. Says which folded, and the edge's record after.
    fn folds(all: &[Beside]) -> (Vec<bool>, Option<f64>) {
        use scx_brep::{Document, EdgeGeom, EdgeId, EdgeShape, VertexRecord};
        use scx_num::cert::{Proofs, Recorded};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_ssi::analytic::Contact;
        use scx_testkit::bodies::made::block;

        use crate::faceface::{FaceFace, Lying, Section};
        use crate::geom::{Operands, Side, recorded};
        use crate::imprint::{Build, Piece};

        let doc = Document::default();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let unit = || block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body;
        let (a, other) = (unit(), unit());
        let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
        let edge = a.edges().next().unwrap();
        let (keep, ends) = (edge.id(), edge.ends());
        let EdgeShape::Curve { interval: t, .. } = edge.shape() else {
            panic!("a cube's edge is a line");
        };
        let own = edge.fins().next().unwrap().face;
        let faces: Vec<_> = other.faces().map(scx_brep::Face::id).collect();
        let piece = |edge, ends| Piece {
            edge,
            reversed: false,
            shared: false,
            t: None,
            ends,
        };
        b.edges.insert((Side::A, keep), vec![piece(keep, ends)]);

        let [p, q] = ends.map(|v| a.vertex(v).unwrap().point());
        let across = (q - p).make_unit_ortho_vectors(None).unwrap()[1].as_vec();
        let mut ff = FaceFace::default();
        let mut made: Vec<Vec<EdgeId>> = Vec::new();
        for x in all {
            let mid = p + (q - p) * 0.5 + across * x.bow;
            let runs = if x.chain {
                let v = b.draft.add_vertex(VertexRecord::new(mid)).unwrap();
                // where an edge of the other operand ends
                let at = (Side::B, EdgeId::from_raw(1000 + made.len() as u32));
                b.edges.insert(at, vec![piece(at.1, [v, v])]);
                vec![
                    (line(p, mid), 0.5, [ends[0], v]),
                    (line(mid, q), 0.5, [v, ends[1]]),
                ]
            } else {
                let net = [p, mid, q].map(|p| [p.x, p.y, p.z]).to_vec();
                let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
                let bent = NurbsCurve::new(knots, net, None).unwrap();
                vec![(Curve::Nurbs(Arc::new(bent)), 1.0, ends)]
            };
            let mut ids = Vec::new();
            for (curve, to, ends) in runs {
                // a line runs by its length, half the edge's to rounding
                let interval = Extent1d::new(0.0, to).unwrap();
                let shape = EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                };
                let mut g = EdgeGeom::new(shape, ends);
                g.accuracy = Recorded::measured(Length::from_mm(x.held)).map(Arc::new);
                let e = b.draft.add_edge(g).unwrap();
                b.sections.push(e);
                for at in [(Side::A, own), (Side::B, faces[x.face])] {
                    let cut = b.cut.entry(at).or_default();
                    cut.push(e);
                    cut.sort_unstable();
                }
                ff.sections.push(Section {
                    faces: [own, faces[x.face]],
                    curve,
                    t: interval,
                    contact: Contact::Transversal,
                    ends: None,
                    pcurves: [None, None],
                    stated: None,
                    gaps: [None, None],
                    near: Length::from_mm(0.0),
                    near_faces: false,
                    sampled: None,
                });
                ids.push(e);
            }
            made.push(ids);
            if !ff.lying.iter().any(|l| l.face == faces[x.face]) {
                ff.lying.push(Lying {
                    side: Side::A,
                    edge: keep,
                    face: faces[x.face],
                    t: *t,
                    along: None,
                    ends: [0, 1],
                });
            }
        }
        b.doubled(&ff, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let gone = |ids: &Vec<EdgeId>| ids.iter().all(|&e| b.draft.edge(e).is_none());
        let kept = b.geometry(keep).unwrap().accuracy.as_deref();
        let kept = recorded(kept).map(|x| x.length().mm());
        (made.iter().map(gone).collect(), kept)
    }

    /// What a fold writes to the piece does not pay for the next (PF6930 review). A chain
    /// recorded at two zones folds, 1.8 off the edge; the section straight between the edge's
    /// ends, 1.5 off it and recorded at none, stands past the one zone the two reach. So on
    /// one face, where the chain goes in the pass before, and on two, in one pass.
    #[test]
    fn a_fold_s_record_does_not_widen_the_reach_of_the_next() {
        let near = |a: Option<f64>, z: f64| (a.unwrap() - z * ZONE).abs() < 1e-3 * ZONE;
        let beside = |face, bow: f64, held: f64, chain| Beside {
            face,
            bow: bow * ZONE,
            held: held * ZONE,
            chain,
        };
        for (chain, face) in [(true, 0), (true, 1), (false, 1)] {
            let wide = beside(0, 1.8, 2.0, chain);
            let (gone, held) = folds(&[wide, beside(face, 1.5, 0.0, false)]);
            assert_eq!(gone, [true, false], "chain {chain} face {face}");
            assert!(near(held, 1.8), "{held:?}");
            // within its own zone it folds too, and the record keeps the wider of the two
            let wide = beside(0, 1.8, 2.0, chain);
            let (gone, held) = folds(&[wide, beside(face, 0.9, 0.0, false)]);
            assert_eq!(gone, [true, true], "chain {chain} face {face}");
            assert!(near(held, 1.8), "{held:?}");
        }
    }
}
