// Written for solidcorex. Apache-2.0.
//! A net proved near a plane over all of a face on it: over its own knots, and where it goes on
//! past an open end.

use core::convert::Infallible;

use crate::plane::Plane;
use crate::surface::Surface;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

impl Plane {
    /// [`Plane::holds`] over a face that takes the net as far as `over`, its trims not cut to the
    /// net's knots (`scx_brep`'s `Face::net_reach`): past an open end the net goes on as its end span's
    /// polynomial, which may leave the plane though the net on its knots lies in it ([`net_on_plane`]).
    // perf: the net's own points alone where the face stays on its knots.
    #[must_use]
    pub fn holds_over(&self, net: &NurbsSurface<3>, over: &Extent2d, zone: Length) -> bool {
        // Room for the rounding of the normal's length.
        const SLACK: f64 = 1.0 + 8.0 * f64::EPSILON;
        let (u, v) = (over.x_interval(), over.y_interval());
        let over = [Ivl::new(u.min(), u.max()), Ivl::new(v.min(), v.max())];
        let [us, vs] = parts(net, over);
        let plane = (self.frame().origin(), self.frame().z().as_vec());
        let tol = (Ivl::from(zone.mm()) / Ivl::from(SLACK)).lo;
        self.holds(net, zone) && (us.len() + vs.len() == 2 || near(net, [&us, &vs], plane, tol))
    }
}

/// Whether the net `s` is proved within `tol` of the plane through `at` of unit normal `n`, over its
/// whole domain and as it continues past an open end over `over` (`u`, then `v`: a face's trims,
/// not cut to the domain). `false` for any other surface.
///
/// On the stored homogeneous points `(H, w)`, whose combination the surface is: each
/// `n . (H - w at)` is enclosed outward and lies within `tol w`, `w > 0`, so every combination of
/// them with shares of no sign does. The divided points `H / w` are rounded, at `2^32` mm by a
/// fifth of the tolerance (t2 1281P). Past an open end the end span's polynomial goes on, and
/// its own coefficients there are read ([`enclosed_piece`]). A closed direction repeats.
#[must_use]
pub fn net_on_plane(s: &Surface, over: [Ivl; 2], plane: (Point3, Vec3), tol: f64) -> bool {
    let Ok(on) = net_on_plane_by(s, over, plane, tol, |_| Ok::<_, Infallible>(()));
    on
}

/// [`net_on_plane`] for a caller that pays: `charge` is told how many control points are read next, a
/// block of 1024 at most at a time, before any room is made for them.
///
/// # Errors
///
/// The one `charge` gives, which ends the read.
pub fn net_on_plane_by<E>(
    s: &Surface,
    over: [Ivl; 2],
    plane: (Point3, Vec3),
    tol: f64,
    charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let Surface::Nurbs(net) = s else {
        return Ok(false);
    };
    let [us, vs] = parts(net, over);
    near_by(net, [&us, &vs], plane, tol, charge)
}

/// A part of one direction: the net's own domain (`None`) or a stretch past an open end.
type Part = Option<(f64, f64)>;

/// [`net_on_plane`] over the parts `us` by `vs`.
fn near(net: &NurbsSurface<3>, parts: [&[Part]; 2], plane: (Point3, Vec3), tol: f64) -> bool {
    let Ok(on) = near_by(net, parts, plane, tol, |_| Ok::<_, Infallible>(()));
    on
}

/// The most control points read on one charge.
const BLOCK: usize = 1024;

/// The `count` `points` in a list of their own, each block `charge`d before it is read.
fn gathered<E>(
    mut points: impl Iterator<Item = [Ivl; 4]>,
    count: usize,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<[Ivl; 4]>, E> {
    let mut out = Vec::new();
    for from in (0..count).step_by(BLOCK) {
        let block = BLOCK.min(count - from);
        charge(block as u64)?;
        out.extend(points.by_ref().take(block));
    }
    Ok(out)
}

/// [`near`], each block of control points `charge`d before it is read.
// perf: a unit a control point for each pass over the net: one, and one more for each part of `us`, and
// of those, one for each part of `vs`
fn near_by<E>(
    net: &NurbsSurface<3>,
    [us, vs]: [&[Part]; 2],
    (at, n): (Point3, Vec3),
    tol: f64,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let weights = net.weights().map(scx_nurbs_surface::Net::points);
    let rational = net.weighted_points();
    let stored = rational.unwrap_or_else(|| net.points()).points();
    let off = |i: usize, h: &[f64; 3]| {
        let w = Ivl::from(weights.map_or(Some(1.0), |w| w.get(i).copied())?);
        let along = |h: f64, at: f64, n: f64| (Ivl::from(h) - w * Ivl::from(at)) * Ivl::from(n);
        let d = along(h[0], at.x, n.x) + along(h[1], at.y, n.y) + along(h[2], at.z, n.z);
        Some([d, Ivl::from(0.0), Ivl::from(0.0), w])
    };
    let mut points: Vec<[Ivl; 4]> = Vec::new();
    for block in stored.chunks(BLOCK) {
        charge(block.len() as u64)?;
        let from = points.len();
        for (i, h) in block.iter().enumerate() {
            let Some(q) = off(from + i, h) else {
                return Ok(false);
            };
            points.push(q);
        }
    }
    let cols = net.knot_vector(ParamAxis::V).point_count();
    let near = |q: &[Ivl; 4]| q[3].lo > 0.0 && (q[0] / q[3]).mag() <= tol;
    // the parts of `vs` along one row; a piece reads the points of one span
    let row_near = |row: &[[Ivl; 4]], charge: &mut dyn FnMut(u64) -> Result<(), E>| {
        for &v in vs {
            let on = if let Some((lo, hi)) = v {
                let knots = net.knot_vector(ParamAxis::V);
                charge(knots.degree() as u64 + 1)?;
                enclosed_piece(knots, row, lo, hi).is_some_and(|part| part.iter().all(near))
            } else {
                let mut on = true;
                for block in row.chunks(BLOCK) {
                    charge(block.len() as u64)?;
                    on = block.iter().all(near);
                    if !on {
                        break;
                    }
                }
                on
            };
            if !on {
                return Ok(false);
            }
        }
        Ok(true)
    };
    // each part of the parameters: the domain's own (`None`) or a piece past an end, both ways
    for &u in us {
        let Some((lo, hi)) = u else {
            for row in points.chunks(cols) {
                if !row_near(row, &mut charge)? {
                    return Ok(false);
                }
            }
            continue;
        };
        let knots = net.knot_vector(ParamAxis::U);
        let mut pieces: Vec<Vec<[Ivl; 4]>> = Vec::new();
        for j in 0..cols {
            let column = points.iter().skip(j).step_by(cols).copied();
            let column = gathered(column, points.len().div_ceil(cols), &mut charge)?;
            let Some(piece) = enclosed_piece(knots, &column, lo, hi) else {
                return Ok(false);
            };
            pieces.push(piece);
        }
        for i in 0..pieces.first().map_or(0, Vec::len) {
            let row = pieces.iter().filter_map(|c| c.get(i).copied());
            let row = gathered(row, cols, &mut charge)?;
            if !row_near(&row, &mut charge)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The parts of `over` a net is read in, `u` then `v`: its domain, and what `over` passes each open end
/// by.
fn parts(net: &NurbsSurface<3>, over: [Ivl; 2]) -> [Vec<Part>; 2] {
    let one = |axis: ParamAxis, over: Ivl| {
        let mut parts = vec![None];
        if let ParamDomain::Bounded(e) = net.param_domain(axis) {
            parts.extend((over.lo < e.min()).then_some(Some((over.lo, e.min()))));
            parts.extend((over.hi > e.max()).then_some(Some((e.max(), over.hi))));
        }
        parts
    };
    [one(ParamAxis::U, over[0]), one(ParamAxis::V, over[1])]
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;

    use super::*;

    /// Flat nets of 300 by 20 points, 3 by 5000 and 5000 by 3, the face one past an open end each way:
    /// read whole each pays for every pass; a unit short, or stopped at any block, it ends there, and
    /// no block is above 1024, however long a row or a column.
    #[test]
    fn a_dense_net_is_paid_for_a_block_at_a_time() {
        for [rows, cols] in [[300_u32, 20], [3, 5000], [5000, 3]] {
            let points = (0..rows)
                .flat_map(|i| (0..cols).map(move |j| [f64::from(i), f64::from(j), 0.0]))
                .collect();
            let points = scx_nurbs_surface::Net::new(rows as usize, cols as usize, points).unwrap();
            let knots = |count: u32| {
                let inner = (1..count - 1).map(f64::from);
                let last = f64::from(count - 1);
                let all = [0.0; 2].into_iter().chain(inner).chain([last; 2]);
                KnotVector::new(1, all.collect()).unwrap()
            };
            let net = NurbsSurface::new(knots(rows), knots(cols), points, None).unwrap();
            let s = Surface::Nurbs(net.into());
            let over = [
                Ivl::new(-1.0, f64::from(rows - 1)),
                Ivl::new(0.0, f64::from(cols)),
            ];
            let plane = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
            let read = |limit: u64, stop_at: usize| {
                let (mut budget, stop, mut blocks) = (Budget::new(limit), Stop::new(), Vec::new());
                let on = net_on_plane_by(&s, over, plane, 1e-6, |n| {
                    blocks.push(n);
                    if blocks.len() == stop_at {
                        stop.set();
                    }
                    budget.charge(n).map_err(|_| "spent")?;
                    stop.check().map_err(|_| "stopped")
                });
                (on, budget.used(), blocks)
            };
            let (on, work, blocks) = read(u64::MAX / 2, 0);
            assert_eq!(on, Ok(true));
            assert!(net_on_plane(&s, over, plane, 1e-6));
            assert!(work >= u64::from(rows * cols) * 3);
            assert!(blocks.iter().all(|n| *n <= 1024));
            assert_eq!(read(work, 0).0, Ok(true));
            assert_eq!(read(work - 1, 0).0, Err("spent"));
            // a grant far short ends in the first pass
            let (on, _, asked) = read(1500, 0);
            assert_eq!((on, asked.len()), (Err("spent"), 2));
            for at in [1, 3, blocks.len() / 2, blocks.len()] {
                let (on, _, asked) = read(u64::MAX / 2, at);
                assert_eq!((on, asked.len()), (Err("stopped"), at));
            }
        }
    }
}
