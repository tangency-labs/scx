// Written for solidcorex. Apache-2.0.
//! A face that is the outside of its loops on a spline closed at two poles: a ball or an egg as
//! some writers leave it, cut by a flat along the line through its poles (row PF8974).
//!
//! It is read as one on a sphere is ([`super::outside`]): the faces beside its rim say whether the
//! rim runs the right way, and where it runs clockwise and a face beside bears it out the face is
//! all of the surface but what the rim encloses. Its seam is the spline's own first column, the
//! spline started clear of the loops ([`Surface::seam_moved`], the same surface). Taken as the
//! patch in its rim it came in as the cap the flat cuts off.
//!
//! A spline is closed so by its own numbers, wherever it stands ([`closed_spline`]). The rest of a
//! spindle torus's apple or lemon is read by the torus's ([`super::apple`]), not here.

use scx_brep::EdgeId;
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, ParamAxis};
use scx_surface::Surface;

use super::{Lifted, Seam, Work, poles, side_line, widest_free};
use crate::assemble::{Assembler, Result};

/// Whether `surface` is a spline that goes round one way and is proved to close at a pole at either
/// end: all of each end within [`POLE`] of one point of it, by
/// [`scx_nurbs_surface::NurbsSurface::iso_reach`], never by samples.
///
/// It is the one test for a spline whose rim has two sides, of the face and of the faces beside it.
/// [`poles`] reads a pole within a reach that grows with the distance from the origin, and an open
/// spline far out has two of them. Here where the spline stands may only take from the reach: the
/// rounding of the points there is held against it. So no opening closes by being moved, and what
/// closes near the origin is not known to somewhere past 1e6 mm out: at 4.5e6 mm that rounding is all
/// of the reach. A spline this does not prove closed is read as if there were no such rule.
pub(super) fn closed_spline(surface: &Surface) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let sides = match [ParamAxis::U, ParamAxis::V].map(|k| n.period(k).is_some()) {
        [true, false] => [Boundary::VMin, Boundary::VMax],
        [false, true] => [Boundary::UMin, Boundary::UMax],
        _ => return false,
    };
    sides.into_iter().all(|side| {
        let (uv, range) = side_line(n, side);
        n.point(uv, [Approach::Above; 2])
            .and_then(|p| n.iso_reach(side.along(), uv, range, p, POLE))
            .is_ok_and(|held| held == Some(true))
    })
}

/// How far, in mm, an end of a closed spline may reach from one point: the rounding of the numbers
/// of a part up to 70 m across, and a ten-thousandth of the reading resolution. It is the least reach
/// [`poles`] has anywhere, so whatever closes here has its two poles there, and a seam to them.
const POLE: f64 = 1e-9;

/// Whether `surface` is a ball, or a spline that closes as one: a rim on it bounds a face on
/// either side.
pub(super) fn ball_like(surface: &Surface) -> bool {
    matches!(surface, Surface::Sphere(_)) || closed_spline(surface)
}

/// What a face on a closed spline is, by its loops and the faces beside them.
pub(super) enum OnSpline {
    /// Nothing to complete.
    AsRead,
    /// The outside of its loops, on its surface started clear of them, with this seam.
    Outside(Box<(Surface, Seam)>),
    /// The outside of its loops, but they leave no room for a seam.
    NoRoom,
}

impl Assembler<'_> {
    /// Face `fi` on `surface`, closed round `u` with a pole at each end of `v`, none of its loops
    /// `nat` (about the natural normal, `lifted` their pcurves) going round it.
    pub(super) fn closed_spline_outside(
        &mut self,
        surface: &Surface,
        fi: usize,
        nat: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        work: &mut Work<'_>,
    ) -> Result<OnSpline> {
        let Surface::Nurbs(n) = surface else {
            return Ok(OnSpline::AsRead);
        };
        let spindle = self.faces.get(fi).map(|f| &f.entity);
        if spindle.is_none_or(|e| self.spindles.contains_key(e))
            || !closed_spline(surface)
            || nat.is_empty()
        {
            return Ok(OnSpline::AsRead);
        }
        let ends = n.knot_vector(ParamAxis::U).ends();
        let started = self.started_clear(surface, lifted, ends);
        // The loops are written on the spline started clear of them: across its start they may
        // have no pcurve.
        if !self.all_clockwise(started.as_ref().unwrap_or(surface), nat, work)? {
            return Ok(OnSpline::AsRead);
        }
        if !self.neighbours.settled(fi) {
            let mine = self.faces.get(fi).map(|f| f.loops.clone());
            for l in mine.iter().flatten() {
                if !self.patch_beside(fi, l, work)? {
                    return Ok(OnSpline::AsRead);
                }
            }
        }
        let Some(started) = started else {
            return Ok(OnSpline::NoRoom);
        };
        let seam = self.whole_spline(&started, &poles(&started), &mut Vec::new())?;
        let sampled = lifted.iter().flat_map(|l| &l.uses).any(|u| !u.exact);
        Ok(seam.map_or(OnSpline::NoRoom, |mut seam| {
            seam.owed = sampled.then_some(Owed::SeamWinding);
            OnSpline::Outside(Box::new((started, seam)))
        }))
    }

    /// `surface`, whose knots in `u` run between `ends`, started where no loop of `lifted` lies:
    /// as it is, or else at the middle of the widest stretch they leave free. `None` where they
    /// leave none, or the surface has a crease there.
    fn started_clear(
        &self,
        surface: &Surface,
        lifted: &[Lifted],
        ends: (f64, f64),
    ) -> Option<Surface> {
        let (start, period) = (ends.0, ends.1 - ends.0);
        let (spans, clear) = self.spans_round(surface, lifted, (start, period))?;
        let at_start = |&(lo, hi): &(f64, f64)| lo <= clear || hi >= 1.0 - clear;
        if !spans.iter().any(at_start) {
            return Some(surface.clone());
        }
        let free = widest_free(&spans, clear)?;
        surface.seam_moved(start + free * period).ok()
    }

    /// The stretches of `u`, in shares of the turn from `start`, that the loops `lifted` cover, and
    /// how clear of them a seam must be: four times the allowance as an angle where they come
    /// nearest the line through the poles, the margin of [`Self::torus_outside`]. A seam is only
    /// placed by it: whichever column it is on, the face is the same.
    fn spans_round(
        &self,
        surface: &Surface,
        lifted: &[Lifted],
        (start, period): (f64, f64),
    ) -> Option<(Vec<(f64, f64)>, f64)> {
        let [south, north] = poles(surface)[..] else {
            return None;
        };
        let axis = (north.point - south.point).normalized()?.as_vec();
        let (mut spans, mut nearest) = (Vec::new(), f64::INFINITY);
        for u in lifted.iter().flat_map(|l| &l.uses) {
            for &p in &u.pts {
                let d = surface.point(Point2 { x: p.x, y: p.y }) - south.point;
                nearest = nearest.min((d - axis * d.dot(axis)).length());
            }
        }
        let clear = 4.0 * self.allowance() / (core::f64::consts::TAU * nearest);
        if clear.is_nan() || clear >= 0.5 {
            return None;
        }
        for u in lifted.iter().flat_map(|l| &l.uses) {
            let (&first, &last) = (u.ts.first()?, u.ts.last()?);
            let b =
                u.pc.extent_over(first.min(last), first.max(last), 0.25 * clear * period)?;
            let x = b.x_interval();
            let width = (x.max() - x.min()) / period;
            if width >= 1.0 {
                return None;
            }
            let lo = ((x.min() - start) / period).rem_euclid(1.0);
            spans.push((lo, lo + width));
        }
        Some((spans, clear))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    const FAR: f64 = (1_u64 << 30) as f64;

    /// A square spindle of straight sides, `size` from its waist to either end, its ends `open` wide,
    /// each point placed by `place`; `swapped` has the other parameter go round it.
    fn spindle(
        size: f64,
        open: f64,
        swapped: bool,
        place: impl Fn([f64; 3]) -> [f64; 3],
    ) -> Surface {
        let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
        let round = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
        let around = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let along = [0.0, 0.0, 1.0, 2.0, 2.0];
        let at = |i: usize, j: usize| {
            let (x, y) = round[i];
            let (r, z) = [(0.5 * open, -size), (1.0, 0.0), (0.5 * open, size)][j];
            place([r * x, r * y, z])
        };
        let points = if swapped {
            (0..15).map(|k| at(k % 5, k / 5)).collect()
        } else {
            (0..15).map(|k| at(k / 3, k % 3)).collect()
        };
        let ([u, v], [rows, columns], axis) = if swapped {
            ([&along[..], &around[..]], [3, 5], ParamAxis::V)
        } else {
            ([&around[..], &along[..]], [5, 3], ParamAxis::U)
        };
        let net = Net::new(rows, columns, points).unwrap();
        let n = NurbsSurface::new(knots(u), knots(v), net, None).unwrap();
        Surface::Nurbs(Arc::new(n.with_period(axis).unwrap()))
    }

    /// `p` turned about two axes, by angles whose sine and cosine are not whole.
    fn turned([x, y, z]: [f64; 3]) -> [f64; 3] {
        let [x, y] = [0.8 * x - 0.6 * y, 0.6 * x + 0.8 * y];
        let (c, s) = (5.0 / 13.0, 12.0 / 13.0);
        [c * x - s * z, y, s * x + c * z]
    }

    /// Every way the spindles below are placed, `far` out: along each axis and all three, as drawn,
    /// turned and then moved, and moved and then turned.
    fn places(far: f64) -> Vec<(String, impl Fn([f64; 3]) -> [f64; 3])> {
        let ways = [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, -1.0, 1.0],
        ];
        let mut out = Vec::new();
        for way in ways {
            for turn in 0..3 {
                let place = move |p: [f64; 3]| {
                    let p = if turn == 1 { turned(p) } else { p };
                    let p: [f64; 3] = core::array::from_fn(|k| far * way[k] + p[k]);
                    if turn == 2 { turned(p) } else { p }
                };
                out.push((format!("{far} along {way:?}, turn {turn}"), place));
            }
        }
        out
    }

    /// An end that is open near the origin is open wherever the spline is moved or turned, whichever
    /// parameter goes round it. Read by the distance from the origin these closed on the way out.
    #[test]
    fn an_open_spline_stays_open_wherever_it_stands() {
        let open = [
            (1.0, 2.5e-9),
            (1.0, 1e-8),
            (1.0, 1e-6),
            (1.0, 1.2e-5),
            (1.0, 5e-4),
            (1e5, 2.5e-9),
            (1e5, 5e-5),
        ];
        for far in [0.0, 1.0, 10.0, 1e3, 1e6, 4e6, FAR, 64.0 * FAR, 1e4 * FAR] {
            for (place, at) in places(far) {
                for (size, open) in open {
                    for swapped in [false, true] {
                        let closed = closed_spline(&spindle(size, open, swapped, &at));
                        assert!(
                            !closed,
                            "size {size}, open {open}, {place}, swapped {swapped}"
                        );
                    }
                }
            }
        }
    }

    /// Ends that are a point, or a rounding from it, close out to 1e6 mm. From 1e7 mm on the points'
    /// own rounding is over the reach and nothing is said to close, a point itself neither.
    #[test]
    fn a_spline_closes_at_its_poles_until_rounding_hides_them() {
        for (far, want) in [
            (0.0, true),
            (1.0, true),
            (10.0, true),
            (1e3, true),
            (1e6, true),
            (1e7, false),
            (FAR, false),
            (64.0 * FAR, false),
        ] {
            for (place, at) in places(far) {
                for (size, open) in [(1.0, 0.0), (1.0, 1e-10), (1e5, 0.0), (1e5, 1e-10)] {
                    for swapped in [false, true] {
                        let sheet = spindle(size, open, swapped, &at);
                        let case = format!("size {size}, open {open}, {place}, swapped {swapped}");
                        assert_eq!(closed_spline(&sheet), want, "{case}");
                        // What closes has the poles its seam is built to.
                        assert!(!want || super::super::closed_at_two_poles(&sheet), "{case}");
                    }
                }
            }
        }
    }

    /// An end whose points are one but which is read 2e-4 off them, for a weight so light that the
    /// stored product has lost its digits, is no pole. Down to 1e-290 a weight changes nothing.
    #[test]
    fn an_end_a_light_weight_opens_is_no_pole() {
        let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
        let round = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let at = |i: usize, j: usize| match j {
            0 => [0.1, 0.0, -1.0],
            1 => [round[i][0], round[i][1], 0.0],
            _ => [0.1, 0.0, 1.0],
        };
        for (light, want) in [(1.0, true), (1e-290, true), (1e-320, false)] {
            let points = (0..15).map(|k| at(k / 3, k % 3)).collect();
            let weights = (0..15).map(|k| if k == 3 { light } else { 1.0 }).collect();
            let n = NurbsSurface::new(
                knots(&[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
                knots(&[0.0, 0.0, 1.0, 2.0, 2.0]),
                Net::new(5, 3, points).unwrap(),
                Some(Net::new(5, 3, weights).unwrap()),
            );
            let n = n.unwrap().with_period(ParamAxis::U).unwrap();
            for sheet in [n.swapped(), n] {
                let sheet = Surface::Nurbs(Arc::new(sheet));
                assert_eq!(closed_spline(&sheet), want, "weight {light}");
                assert_eq!(super::super::closed_at_two_poles(&sheet), want, "{light}");
            }
        }
    }
}
