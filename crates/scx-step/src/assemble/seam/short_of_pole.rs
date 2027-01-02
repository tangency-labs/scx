// Written for solidcorex. Apache-2.0.
//! Edges that stop short of the pole their face turns at (issue #2738): the corner of the file
//! stands off the pole by less than its stated accuracy, so its foot on a meridian lies before the
//! pole, and the meridian ends there. On a net, also those whose foot lies past it.

use scx_brep::EdgeId;
use scx_curve::CurveError;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::Surface;

#[cfg(test)]
use super::Walk;
use super::{Steps, Work, pole_of_side, poles};
use crate::assemble::{Assembler, Result, Rules};
use crate::import::BuildError;

/// One end of an edge.
#[derive(Clone, Copy)]
struct End {
    edge: EdgeId,
    /// Whether it is the end at the greater parameter.
    last: bool,
}

/// The poles of `surface`, of a spline closed round either parameter alone.
fn pole_points(surface: &Surface) -> Vec<Point3> {
    let Surface::Nurbs(n) = surface else {
        return poles(surface).iter().map(|q| q.point).collect();
    };
    let sides = match [ParamAxis::U, ParamAxis::V].map(|axis| n.period(axis).is_some()) {
        [true, false] => [Boundary::VMin, Boundary::VMax],
        [false, true] => [Boundary::UMin, Boundary::UMax],
        _ => return Vec::new(),
    };
    (sides.into_iter())
        .filter_map(|side| pole_of_side(n, side).map(|q| q.point))
        .collect()
}

/// The one of `poles` nearest to `p`, within `reach` of it. A ball smaller than the file's accuracy has
/// both in reach; halfway between them neither is.
fn nearest(poles: &[Point3], p: Point3, reach: f64) -> Option<Point3> {
    let off = |q: Point3| (p - q).length();
    let near = (poles.iter().copied()).min_by(|&a, &b| off(a).total_cmp(&off(b)))?;
    let alone = poles.iter().filter(|&&q| off(q) <= off(near)).count() == 1;
    (off(near) <= reach && alone).then_some(near)
}

impl Assembler<'_> {
    /// Ends on the pole each edge of face `fi` that stops short of it (on a net, or runs past it: on
    /// the other surfaces [`Self::split_at_poles`] sees to those), where a loop of the face turns at the
    /// pole: both edges at the joint run along curves that go through the pole, and the corner
    /// between them is at it within the allowance. The corner stays, and what it stands off the
    /// edges' new ends is measured and recorded with the other gaps. Where either edge's curve goes
    /// past the pole instead (a small rim round it), nothing is changed.
    pub(super) fn reach_poles(&mut self, fi: usize, work: &mut Work<'_>) -> Result<()> {
        if self.rules == Rules::Of0_8 {
            return Ok(());
        }
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let points = match &f.surface {
            Surface::Nurbs(n) => n.points().points().len(),
            Surface::Sphere(_) | Surface::Cone(_) | Surface::Torus(_) | Surface::Procedural(_) => 0,
            _ => return Ok(()),
        };
        work.charge(points)?;
        let at = pole_points(&f.surface);
        let net = matches!(f.surface, Surface::Nurbs(_));
        let reach = self.allowance();
        let mut moves: Vec<(End, f64)> = Vec::new();
        for lp in &f.loops {
            work.charge(lp.len().max(1))?;
            let mut steps = Steps::default();
            for (&prev, &next) in lp.last().into_iter().chain(lp).zip(lp) {
                steps.next(&mut |n| work.charge(n))?;
                let corner = self.start_of(next).and_then(|v| self.point_of(v));
                let Some(pole) = corner.and_then(|p| nearest(&at, p, reach)) else {
                    continue;
                };
                let ends = [
                    End {
                        edge: prev.0,
                        last: prev.1 == Sense::Forward,
                    },
                    End {
                        edge: next.0,
                        last: next.1 == Sense::Reversed,
                    },
                ];
                let [a, b] = ends.map(|end| self.to_pole(end, pole, net, work));
                if let (Some(a), Some(b)) = (a?, b?) {
                    moves.extend([(ends[0], a), (ends[1], b)]);
                }
            }
        }
        let mut steps = Steps::default();
        for (End { edge, last }, t) in moves {
            #[cfg(test)]
            work.walks(Walk::Moves);
            steps.next(&mut |n| work.charge(n))?;
            let Some(old) = self.edge_in(edge).map(|e| e.interval) else {
                continue;
            };
            let (lo, hi) = (old.min(), old.max());
            let to = if last { (lo, t) } else { (t, hi) };
            if to != (lo, hi)
                && let Some(interval) = Extent1d::new(to.0, to.1)
            {
                self.re_end(edge, interval);
                self.read_since_0_8 = true;
            }
        }
        Ok(())
    }

    /// Where the `end` of an edge goes for the edge to end on `pole`: its own parameter where it is
    /// there already, or past it on a surface that is no `net`. `None` where the edge's curve
    /// does not go through the pole, or not within the allowance along it.
    fn to_pole(
        &self,
        End { edge, last }: End,
        pole: Point3,
        net: bool,
        work: &mut Work<'_>,
    ) -> Result<Option<f64>> {
        let Some(edge) = self.edge_in(edge) else {
            return Ok(None);
        };
        let (curve, lo, hi) = (&edge.curve, edge.interval.min(), edge.interval.max());
        let t = if last { hi } else { lo };
        let zone = self.doc.resolution().zone().mm();
        let off = (curve.point(t) - pole).length();
        let already = if net { ALREADY_NET } else { ALREADY };
        if off < already * zone {
            return Ok(Some(t));
        }
        if off > self.allowance() {
            return Ok(None);
        }
        let foot = match curve.invert_within(pole, None, work.budget, work.stop) {
            Ok(found) => *found.foot(),
            Err(CurveError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
            Err(CurveError::Stopped) => return Err(BuildError::Cancelled),
            Err(_) => return Ok(None),
        };
        if foot.distance > zone {
            return Ok(None);
        }
        let period = curve.domain().period();
        let at = period.map_or(foot.at, |p| foot.at + p * ((t - foot.at) / p).round());
        let (short, whole) = if last {
            (at > t, at - lo)
        } else {
            (at < t, hi - at)
        };
        let past = net && at > lo && at < hi;
        if !(short || past) {
            return Ok(Some(t));
        }
        if period.is_some_and(|p| whole > p) {
            return Ok(None);
        }
        let piece = [t.min(at), t.max(at)];
        let near = Self::no_longer(curve, piece, 2.0 * self.allowance(), work.budget, work.stop)?;
        Ok(near.then_some(at))
    }
}

/// An end nearer to the pole than this much of the resolution is on it: the face is read as it is,
/// and by every version's rules alike.
const ALREADY: f64 = 0.5;
/// [`ALREADY`] for a net, whose pcurves are fitted: an edge that runs over the pole by any more than
/// rounding has one that turns there.
const ALREADY_NET: f64 = 1e-6;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::round_slit::tests::with_slits;
    use super::super::{BLOCK, Walk, Work};
    use crate::import::BuildError;

    /// `n` loops out and back along a meridian of a net's ball that stops 2e-6 short of both poles;
    /// what came out, whether the meridian was run on to the poles, and the looks, the moves and the
    /// units it took.
    #[allow(clippy::type_complexity)]
    fn run(
        n: usize,
        look: Option<usize>,
        at_move: Option<usize>,
        grant: u64,
    ) -> (Result<(), BuildError>, bool, [usize; 2], u64) {
        with_slits(false, 0, &[(0, [-90, 90])], [false; 2], |asm| {
            let slit = asm.faces[0].loops[1].clone();
            let edge = slit[0].0;
            let old = asm.edge_in(edge).unwrap().interval;
            let short = Extent1d::new(old.min() + 4e-7, old.max() - 4e-7).unwrap();
            asm.re_end(edge, short);
            asm.faces[0].loops = vec![slit; n];
            let (mut budget, stop) = (Budget::new(grant), Stop::new());
            let mut work = Work::new(&mut budget, &stop);
            work.looks.1 = look;
            work.walked.1 = at_move.map(|at| (Walk::Moves, at));
            let out = asm.reach_poles(0, &mut work);
            let moves = work.walked.0.get(&Walk::Moves).copied().unwrap_or(0);
            let looks = work.looks.0;
            let now = asm.edge_in(edge).unwrap().interval;
            let on = now.max() - now.min() > short.max() - short.min() + 7e-7;
            (out, on, [looks, moves], budget.used())
        })
    }

    /// Both ends go on to the poles. A stop set at any look on the way, half way and the last one
    /// too, ends it as [`BuildError::Cancelled`], and a grant that is short as
    /// [`BuildError::Exhausted`]; neither changes an edge before all its places are found.
    #[test]
    fn a_stop_and_a_short_budget_end_the_way_to_the_poles() {
        let (out, on, [looks, moves], paid) = run(3, None, None, 1 << 40);
        assert_eq!((out, on, moves), (Ok(()), true, 12));
        assert!(looks > 4 && paid > 9, "{looks} {paid}");
        for look in 1..=looks {
            let (out, on, ..) = run(3, Some(look), None, 1 << 40);
            assert_eq!((out, on), (Err(BuildError::Cancelled), false), "{look}");
        }
        for grant in 0..paid {
            let (out, on, ..) = run(3, None, None, grant);
            let short = matches!(out, Err(BuildError::Exhausted(_)));
            assert!(short && !on, "{grant} of {paid}: {out:?}");
        }
        assert_eq!(run(3, None, None, paid).0, Ok(()));
    }

    /// Where the ends are moved the stop is heard before the first and within a block of where it is set,
    /// and four times the loops cost no more than four times as much.
    #[test]
    fn a_stop_is_heard_while_the_ends_are_moved() {
        let n = BLOCK / 2;
        let (out, _, [_, moves], paid) = run(n, None, None, 1 << 40);
        assert_eq!((out, moves), (Ok(()), 4 * n));
        for at in [1, BLOCK / 2, BLOCK] {
            let (out, _, [_, moves], _) = run(n, None, Some(at), 1 << 40);
            assert_eq!(out, Err(BuildError::Cancelled), "{at}");
            assert!((at..=at + BLOCK).contains(&moves), "{at}: {moves}");
        }
        let (_, _, [_, more], all) = run(4 * n, None, None, 1 << 40);
        assert!(more == 4 * moves && all <= 4 * paid, "{all} {paid}");
    }
}
