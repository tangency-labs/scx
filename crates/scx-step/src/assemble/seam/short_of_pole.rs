// Written for solidcorex. Apache-2.0.
//! Edges that stop short of the pole their face turns at (issue #2738): the corner of the file
//! stands off the pole by less than its stated accuracy, so its foot on a meridian lies before the
//! pole, and the meridian ends there. On a net, also those whose foot lies past it.

use scx_brep::EdgeId;
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::Surface;

use super::{pole_of_side, poles};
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
    pub(super) fn reach_poles(
        &mut self,
        fi: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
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
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let uses: usize = f.loops.iter().map(Vec::len).sum();
        let work = points.saturating_add(uses) as u64;
        budget.charge(work).map_err(BuildError::Exhausted)?;
        let at = pole_points(&f.surface);
        let net = matches!(f.surface, Surface::Nurbs(_));
        let reach = self.allowance();
        let mut moves: Vec<(End, f64)> = Vec::new();
        for lp in &f.loops {
            let before = lp.iter().cycle().skip(lp.len().saturating_sub(1));
            for (k, (&prev, &next)) in before.zip(lp).enumerate() {
                crate::geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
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
                let [a, b] = ends.map(|end| self.to_pole(end, pole, net, budget, stop));
                if let (Some(a), Some(b)) = (a?, b?) {
                    moves.extend([(ends[0], a), (ends[1], b)]);
                }
            }
        }
        for (End { edge, last }, t) in moves {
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
        budget: &mut Budget,
        stop: &Stop,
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
        let foot = match curve.invert_within(pole, None, budget, stop) {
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
        let near = Self::no_longer(curve, piece, 2.0 * self.allowance(), budget, stop)?;
        Ok(near.then_some(at))
    }
}

/// An end nearer to the pole than this much of the resolution is on it: the face is read as it is,
/// and by every version's rules alike.
const ALREADY: f64 = 0.5;
/// [`ALREADY`] for a net, whose pcurves are fitted: an edge that runs over the pole by any more than
/// rounding has one that turns there.
const ALREADY_NET: f64 = 1e-6;
