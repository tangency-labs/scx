// Written for solidcorex. Apache-2.0.
//! Cells long beside the other surface's (issue 2829).
//!
//! A cell is a knot-span rectangle, so a net of many spans one way and one the other has cells a few
//! hundredths of a millimetre by its whole width: a rolled round, a station every fraction of a
//! degree and one rational arc across. The box of such an arc holds all that is inside its bend. Of a
//! round and the round a wall inside it, 1.5 mm apart everywhere, each of the one's 2829 cells met
//! every cell of the other at its station, 10 million pairs of which not one was near, and the
//! search's units went to looking at each once.
//!
//! Where that many pairs meet, the cells of one side longer than those of the other are first cut in
//! halves, as the search would cut them pair by pair ([`Candidates::halve`]), each cell once for all
//! its pairs. Boxes of the halves are certified as the cells' are, so what is left out is proved
//! apart, and what is left is searched on as before.
//!
//! Halves need not help: where every cell of the one meets every cell of the other, each half does
//! too. So the halves may take a unit for every four of the pairs found, and the walk that pairs them
//! a unit for every two, no more; where they are not paired by then, the cells and their pairs stay
//! as they were.
//!
//! [`Candidates::halve`]: super::Candidates::halve

use scx_algo::box_tree::BoxTree;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_surface::Surface;

use super::{CellBox, box_tolerance, magnitude};
use crate::error::SsiError;

/// The most pairs of cells taken as they are: a sixteenth of what a check may spend on one pair of
/// faces (a choice of method, not of proof).
pub(super) const CROWD: usize = 1 << 20;

/// How many times the longest of the other side's cells a cell may be long and stay whole.
const LONG: f64 = 2.0;

/// Each side's cells cut so (module docs), with the pairs of them whose boxes meet within `tol`;
/// `None` where no cell is long beside the others, or where pairing the parts takes more than
/// half of `found` steps, a pair a step at least: so no more than that are left. Charges a unit a cell, a
/// unit a half and a unit a step of the pairing, each before it is made. `stop` is polled at each attempt to cut
/// and each pair, not while a tree is built or the list is sorted.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`].
#[allow(clippy::type_complexity)]
pub(super) fn cut(
    surfaces: [&Surface; 2],
    cells: [&[CellBox]; 2],
    tol: f64,
    found: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([Vec<CellBox>; 2], Vec<(usize, usize)>)>, SsiError> {
    let longest = |cs: &[CellBox]| cs.iter().map(|c| c.bbox.max_length()).fold(0.0, f64::max);
    let [a, b] = cells;
    budget.charge((a.len() + b.len()) as u64)?;
    stop.check()?;
    let most = [LONG * longest(b), LONG * longest(a)];
    let mut out = [Vec::new(), Vec::new()];
    let mut any = false;
    for (((s, cs), most), out) in surfaces.into_iter().zip(cells).zip(most).zip(&mut out) {
        for c in cs {
            // The parts still to be looked at, the next one last.
            let mut left = vec![*c];
            while let Some(p) = left.pop() {
                // (a half a unit: a quarter of `found` for both sides)
                let room = out.len() + left.len() < found / 16;
                if !(room && p.bbox.max_length() > most) {
                    out.push(p);
                    continue;
                }
                budget.charge(2)?;
                stop.check()?;
                if let Some([low, high]) = halves(s, p.uv) {
                    left.extend([high, low]);
                    any = true;
                } else {
                    out.push(p);
                }
            }
        }
    }
    if !any {
        return Ok(None);
    }
    let reach = (out.iter().flatten()).fold(0.0_f64, |m, c| m.max(magnitude(&c.bbox)));
    let tree = |cs: &[CellBox]| BoxTree::new(&cs.iter().map(|c| c.bbox).collect::<Vec<_>>());
    let mut steps = found / 2;
    let pairs = tree(&out[0]).pairs_until(&tree(&out[1]), box_tolerance(tol, reach), || {
        steps = steps.checked_sub(1).ok_or(End::NoSaving)?;
        budget.charge(1).map_err(|e| End::Failed(e.into()))?;
        stop.check().map_err(|e| End::Failed(e.into()))
    });
    match pairs {
        Ok(pairs) => Ok(Some((out, pairs))),
        Err(End::NoSaving) => Ok(None),
        Err(End::Failed(e)) => Err(e),
    }
}

/// Why the parts were not all paired.
enum End {
    /// More steps than it may take.
    NoSaving,
    /// A stop, or no units left.
    Failed(SsiError),
}

/// The two halves of `uv` on the side that leaves them the shorter boxes; `None` where neither side
/// splits or a box cannot be enclosed.
fn halves(s: &Surface, uv: Extent2d) -> Option<[CellBox; 2]> {
    let (u, v) = (uv.x_interval(), uv.y_interval());
    let half = |x0, y0, x1, y1| {
        let uv = Extent2d::from_bounds(x0, y0, x1, y1)?;
        Some(CellBox {
            uv,
            bbox: s.box_over(uv)?,
            cell: None,
        })
    };
    let across = |m: f64| (m > u.min() && m < u.max()).then_some(m);
    let by_u = across(u.mid()).and_then(|m| {
        Some([
            half(u.min(), v.min(), m, v.max())?,
            half(m, v.min(), u.max(), v.max())?,
        ])
    });
    let along = |m: f64| (m > v.min() && m < v.max()).then_some(m);
    let by_v = along(v.mid()).and_then(|m| {
        Some([
            half(u.min(), v.min(), u.max(), m)?,
            half(u.min(), m, u.max(), v.max())?,
        ])
    });
    let worst = |h: &[CellBox; 2]| {
        let long = |b: &Extent3d| b.max_length();
        long(&h[0].bbox).max(long(&h[1].bbox))
    };
    match (by_u, by_v) {
        (Some(u), Some(v)) => Some(if worst(&v) < worst(&u) { v } else { u }),
        (Some(h), None) | (None, Some(h)) => Some(h),
        (None, None) => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::f64::consts::FRAC_PI_4;

    use scx_num::fmath::sin_cos;
    use scx_num::units::{Accuracy, Length, Resolution};
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::super::Candidates;
    use super::*;

    /// How many spans a pipe has along it.
    const SPANS: u32 = 2400;

    /// The quarter of the pipe of radius `r` about the line x = `x`, z = 0, 40 long along y: `arcs`
    /// arcs across and [`SPANS`] spans along, its stations askew to it as a round's are to an axis.
    fn quarter(r: f64, x: f64, arcs: u32) -> (Surface, Extent2d) {
        let half = FRAC_PI_4 / f64::from(arcs);
        let (_, w) = sin_cos(half);
        // on the pipe at every other one, the arc's middle point between
        let section: Vec<_> = (0..=2 * arcs)
            .map(|k| {
                let (sin, cos) = sin_cos(half * f64::from(k));
                let w = if k % 2 == 0 { 1.0 } else { w };
                (r * cos / w, r * sin / w, w)
            })
            .collect();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for k in 0..=SPANS {
            let y = 40.0 * f64::from(k) / f64::from(SPANS);
            for &(a, z, w) in &section {
                points.push([x + a, y + a, z]);
                weights.push(w);
            }
        }
        let mut along = vec![0.0];
        along.extend((0..=SPANS).map(f64::from));
        along.push(f64::from(SPANS));
        let mut across = vec![0.0];
        across.extend((0..=arcs).flat_map(|k| [f64::from(k); 2]));
        across.push(f64::from(arcs));
        let (rows, cols) = (SPANS as usize + 1, section.len());
        let net = NurbsSurface::new(
            KnotVector::new(1, along).unwrap(),
            KnotVector::new(2, across).unwrap(),
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, weights).unwrap()),
        );
        let e = Extent2d::from_bounds(0.0, 0.0, f64::from(SPANS), f64::from(arcs)).unwrap();
        (Surface::from(net.unwrap()), e)
    }

    /// The pairs of cells the proofs leave of two such pipes, and the units spent.
    fn left(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> (Vec<[Extent3d; 2]>, u64) {
        let acc = [Accuracy::new(Length::from_mm(1e-9)).unwrap(); 2];
        let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
        let mut budget = Budget::unlimited();
        let found =
            Candidates::new(&a.0, &a.1, &b.0, &b.1, acc, res, &mut budget, &Stop::new()).unwrap();
        let boxes = found.pairs().iter().map(|p| [p.a.bbox, p.b.bbox]);
        (boxes.collect(), budget.used())
    }

    /// Two pipes one inside the other, 1.5 apart: the boxes of their cells meet in millions of
    /// pairs. None is left, for less than a look at each of those.
    #[test]
    fn a_pipe_of_slivers_inside_another_is_apart_without_a_look_at_each_pair() {
        let (pairs, used) = left(&quarter(8.2, 0.0, 1), &quarter(6.7, 0.0, 8));
        assert!(pairs.is_empty(), "{}", pairs.len());
        assert!(used < CROWD as u64 / 8, "{used}");
    }

    /// A flat strip on z = 0, x from 0 to 4e-6 in 1,025 spans and y from 0 to `high` in one, with
    /// its cells.
    fn strip(high: f64) -> (Surface, Vec<CellBox>) {
        const N: u32 = 1025;
        let x = |k: u32| 4e-6 * f64::from(k) / f64::from(N);
        let mut knots = vec![0.0];
        knots.extend((0..=N).map(f64::from));
        knots.push(f64::from(N));
        let points = (0..=N).flat_map(|k| [[x(k), 0.0, 0.0], [x(k), high, 0.0]]);
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(N as usize + 1, 2, points.collect()).unwrap(),
            None,
        );
        let s = Surface::from(net.unwrap());
        let cells = (0..N).map(|k| {
            let uv = Extent2d::from_bounds(f64::from(k), 0.0, f64::from(k + 1), 1.0).unwrap();
            let bbox = s.box_over(uv).unwrap();
            CellBox {
                uv,
                bbox,
                cell: None,
            }
        });
        let cells = cells.collect();
        (s, cells)
    }

    /// Two strips all within the tolerance of each other: the halves of the one all meet all of the
    /// other, so cutting saves nothing. It is given up for three units to four pairs at the most,
    /// with half of the pairs held at the most, and what it takes is paid.
    #[test]
    fn a_cut_that_saves_nothing_is_given_up() {
        for high in [1.5e-8, 4e-6] {
            let ((a, ca), (b, cb)) = (strip(9e-6), strip(high));
            let found = ca.len() * cb.len();
            assert!(found > CROWD);
            let tried = |budget: &mut Budget| {
                cut([&a, &b], [&ca, &cb], 1e-5, found, budget, &Stop::new()).map(|c| c.is_none())
            };
            let mut budget = Budget::unlimited();
            assert!(tried(&mut budget).unwrap(), "{high}");
            let used = budget.used();
            // the walk was begun, and ended early
            let most = found / 4 * 3 + 2 * 1025;
            assert!(used > found as u64 / 2 && used <= most as u64, "{used}");
            // the last unit is the walk's: without it the want of units is said, not no saving
            assert!(tried(&mut Budget::new(used)).unwrap());
            assert!(matches!(
                tried(&mut Budget::new(used - 1)),
                Err(SsiError::Budget(_))
            ));
        }
    }

    /// The pipes that cross: the parts meet in under half of the pairs, and those left out are
    /// apart.
    #[test]
    fn a_cut_that_saves_leaves_a_part_of_the_pairs() {
        let cells = |(s, e): &(Surface, Extent2d)| -> Vec<CellBox> {
            let across = 0..e.y_interval().max() as u32;
            let at = across.flat_map(|j| (0..SPANS).map(move |i| [i, j].map(f64::from)));
            at.map(|[u, v]| {
                let uv = Extent2d::from_bounds(u, v, u + 1.0, v + 1.0).unwrap();
                let bbox = s.box_over(uv).unwrap();
                CellBox {
                    uv,
                    bbox,
                    cell: None,
                }
            })
            .collect()
        };
        let [a, b] = [quarter(8.2, 0.0, 1), quarter(6.7, 3.0, 8)];
        let (ca, cb) = (cells(&a), cells(&b));
        let tree = |cs: &[CellBox]| BoxTree::new(&cs.iter().map(|c| c.bbox).collect::<Vec<_>>());
        let found = tree(&ca).pairs(&tree(&cb), 1e-9).len();
        assert!(found > CROWD, "{found}");
        let mut budget = Budget::unlimited();
        let done = cut(
            [&a.0, &b.0],
            [&ca, &cb],
            1e-9,
            found,
            &mut budget,
            &Stop::new(),
        );
        let ([pa, pb], pairs) = done.unwrap().unwrap();
        assert!(
            !pairs.is_empty() && pairs.len() < found / 2,
            "{}",
            pairs.len()
        );
        assert!(budget.used() <= (found / 4 * 3 + ca.len() + cb.len()) as u64);
        let kept: std::collections::BTreeSet<_> = pairs.iter().copied().collect();
        for (i, p) in pa.iter().enumerate().step_by(97) {
            for (j, q) in pb.iter().enumerate().step_by(89) {
                assert!(kept.contains(&(i, j)) || p.bbox.are_disjoint(&q.bbox, 1e-9));
            }
        }
    }

    /// The exact grant tells the two apart, a unit less or a stop does not.
    #[test]
    fn cutting_the_cells_is_paid() {
        let [a, b] = [quarter(8.2, 0.0, 1), quarter(6.7, 0.0, 8)];
        let (_, used) = left(&a, &b);
        let tried = |grant: u64, stop: &Stop| {
            let acc = [Accuracy::new(Length::from_mm(1e-9)).unwrap(); 2];
            let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
            let mut budget = Budget::new(grant);
            Candidates::new(&a.0, &a.1, &b.0, &b.1, acc, res, &mut budget, stop).map(|_| ())
        };
        assert!(tried(used, &Stop::new()).is_ok());
        assert!(matches!(
            tried(used - 1, &Stop::new()),
            Err(SsiError::Budget(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(tried(used, &stop), Err(SsiError::Stopped)));
    }

    /// Two that cross along a line keep a pair at every place of it.
    #[test]
    fn two_pipes_of_slivers_keep_what_they_cross_in() {
        // x^2 + z^2 = 8.2^2 and (x - 3)^2 + z^2 = 6.7^2
        let x: f64 = (8.2 * 8.2 - 6.7 * 6.7 + 9.0) / 6.0;
        let z = (8.2 * 8.2 - x * x).sqrt();
        let (pairs, _) = left(&quarter(8.2, 0.0, 1), &quarter(6.7, 3.0, 8));
        for k in 0..=100 {
            // where both pipes are
            let p = Point3::new(x, x + 0.3 * f64::from(k), z);
            let holds = |b: &Extent3d| b.contains_point(p, 1e-9);
            assert!(pairs.iter().any(|[a, b]| holds(a) && holds(b)), "{k}");
        }
    }
}
