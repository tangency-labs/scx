// Written for solidcorex. Apache-2.0.
//! [`Itself::verdict`] pays for each cell and pair before it asks about them, stops where it is
//! told to, and reads the cells given and their pairs in order, however long their list is. A wall
//! that closes on itself is proved clear across its seam.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::itself::{Itself, ItselfError, Parts, Verdict, cut_round};
use scx_surface::one_to_one::{Halted, less};

/// The most cells and pairs looked at.
const MOST: u64 = 1 << 14;

/// A cubic step from (6, 8) to (18, 11), z 3 to 7.
fn wall() -> Surface {
    let rows = [[6.0, 8.0], [10.0, 8.0], [14.0, 11.0], [18.0, 11.0]];
    let points = rows.iter().flat_map(|&[x, y]| [[x, y, 3.0], [x, y, 7.0]]);
    let n = NurbsSurface::new(
        KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points.collect()).unwrap(),
        None,
    );
    Surface::Nurbs(Arc::new(n.unwrap()))
}

fn unit() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

/// The unit square in `n` equal strips along `u`.
fn strips(n: u32) -> Vec<Extent2d> {
    let at = |i: u32| f64::from(i) / f64::from(n);
    (0..n)
        .map(|i| Extent2d::from_bounds(at(i), 0.0, at(i + 1), 1.0).unwrap())
        .collect()
}

/// Says `off` of every cell, or `known`; writes down the cells asked, and sets the stop at one of them.
struct Asked<'a> {
    known: bool,
    cells: Vec<Extent2d>,
    stop: &'a Stop,
    stops_at: usize,
}

impl Asked<'_> {
    fn ask(&mut self, cell: Extent2d) {
        self.cells.push(cell);
        if self.cells.len() == self.stops_at {
            self.stop.set();
        }
    }
}

impl Parts for Asked<'_> {
    fn known(&mut self, cell: Extent2d) -> bool {
        if self.known {
            self.ask(cell);
        }
        self.known
    }

    fn off(&mut self, cell: Extent2d) -> bool {
        self.ask(cell);
        true
    }

    fn inside(&mut self, _: Extent2d) -> bool {
        false
    }

    fn fresh(&mut self, _: Extent2d) -> bool {
        false
    }
}

type Found = Result<Verdict, ItselfError>;

/// The answer over `cells`, the calls made and the work charged, granted `limit`; the stop is set
/// before the call (`stops_at` 0) or inside the call of that number.
fn run(cells: &[Extent2d], known: bool, limit: u64, stops_at: usize) -> (Found, Cells, u64) {
    let (s, stop, mut budget) = (wall(), Stop::new(), Budget::new(limit));
    let free = &mut Budget::unlimited();
    let asked = Itself::new(&s, unit(), 1e-5, free, &stop).unwrap();
    let mut parts = Asked {
        known,
        cells: Vec::new(),
        stop: &stop,
        stops_at,
    };
    if stops_at == 0 {
        stop.set();
    }
    let found = asked.verdict(cells, &mut parts, &mut budget, &stop);
    (found, parts.cells, budget.used())
}

/// The cells asked about, in order.
type Cells = Vec<Extent2d>;

const NEVER: usize = usize::MAX;
const STOPPED: Found = Err(ItselfError::Halted(Halted::Stopped));

fn is_exhausted(found: Found) -> bool {
    matches!(found, Err(ItselfError::Halted(Halted::Exhausted(_))))
}

#[test]
fn a_long_list_of_cells_stops_and_is_paid_for_before_it_is_asked_about() {
    for n in [1, 128, 181, 1_000, 20_000] {
        let cells = strips(n);
        let (found, asked, used) = run(&cells, false, u64::MAX, 0);
        assert_eq!((found, asked.len(), used), (STOPPED, 0, 0), "{n}: stopped");
        let (found, asked, _) = run(&cells, false, 0, NEVER);
        assert!(is_exhausted(found) && asked.is_empty(), "{n}: {found:?}");
        // the whole list with its pairs, or as many as are looked at
        let all = (u64::from(n) * (u64::from(n) + 1) / 2).min(MOST);
        let whole = if all < MOST {
            Verdict::Clear
        } else {
            Verdict::Undecided
        };
        let (found, asked, used) = run(&cells, false, all, NEVER);
        assert_eq!(
            (found, asked.len() as u64, used),
            (Ok(whole), all, all),
            "{n}"
        );
        let (found, asked, _) = run(&cells, false, all - 1, NEVER);
        assert!(is_exhausted(found), "{n}: {found:?}");
        assert_eq!(asked.len() as u64, all - 1, "{n}: one short");
    }
}

#[test]
fn a_stop_set_inside_a_question_ends_the_search_there() {
    for n in [128, 181, 1_000] {
        for at in [1, 2, 700, 8_000] {
            for known in [false, true] {
                // a cell known is asked about twice, as both of its pair
                let (found, asked, used) = run(&strips(n), known, u64::MAX, at);
                let (asks, paid) = if known {
                    (at.next_multiple_of(2), at.div_ceil(2))
                } else {
                    (at, at)
                };
                assert_eq!(found, STOPPED, "{n}, {at}");
                assert_eq!((asked.len(), used), (asks, paid as u64), "{n}, {at}");
            }
        }
    }
}

#[test]
fn each_cell_is_asked_about_and_then_its_pairs() {
    let cells = strips(4);
    let mut want = Vec::new();
    for (i, &a) in cells.iter().enumerate() {
        want.extend([a, a]);
        want.extend(cells.iter().skip(i + 1).flat_map(|&b| [a, b]));
    }
    let (found, asked, used) = run(&cells, true, u64::MAX, NEVER);
    assert_eq!((found, used), (Ok(Verdict::Clear), 10));
    assert_eq!(asked, want);
}

#[test]
fn the_sides_of_a_net_are_paid_for_before_they_are_compared() {
    let (s, stop) = (wall(), Stop::new());
    let new = |limit| {
        let mut budget = Budget::new(limit);
        let made = Itself::new(&s, unit(), 1e-5, &mut budget, &stop).map(|_| ());
        (made, budget.used())
    };
    // twice four rows and two columns
    assert_eq!(new(12), (Ok(()), 12));
    assert!(matches!(new(11).0, Err(Halted::Exhausted(_))));
    stop.set();
    assert_eq!(new(u64::MAX), (Err(Halted::Stopped), 0));
}

/// A closed curve in the plane: its degree and control points, its inner knots of full
/// multiplicity.
type Ring<'a> = (usize, &'a [[f64; 2]]);

/// Four cubic spans through (30, 0), (0, 20), (-30, 0) and (0, -20), smooth all round.
const SMOOTH: Ring<'_> = (
    3,
    &[
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 20.0],
        [0.0, 20.0],
        [-15.0, 20.0],
        [-30.0, 10.0],
        [-30.0, 0.0],
        [-30.0, -10.0],
        [-15.0, -20.0],
        [0.0, -20.0],
        [15.0, -20.0],
        [30.0, -10.0],
        [30.0, 0.0],
    ],
);

/// A quartic that leaves the origin along x and comes back to it down a slope of 3 in 2.
const DROP: Ring<'_> = (
    4,
    &[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [10.0, 15.0],
        [0.0, 0.0],
    ],
);

/// A quartic that leaves the origin along x and comes back to it along x, from the same side: its
/// two ends run into each other.
const CUSP: Ring<'_> = (
    4,
    &[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [10.0, 0.0],
        [0.0, 0.0],
    ],
);

fn knots((degree, points): Ring<'_>) -> KnotVector {
    let spans = u32::try_from((points.len() - 1) / degree).unwrap();
    let mut all = vec![0.0; degree + 1];
    for i in 1..spans {
        all.extend(vec![f64::from(i) / f64::from(spans); degree]);
    }
    all.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, all).unwrap()
}

/// The wall of straight rulings over `ring` from height 0, at `v` 0, through height 20, at `v` 1,
/// where it is `wide` times its size in x and `deep` times in y, on to `v = to`.
fn closed_wall(ring: Ring<'_>, [wide, deep]: [f64; 2], to: f64) -> Surface {
    let at = |[x, y]: [f64; 2], v: f64| {
        let part = |k: f64| 1.0 + v * (k - 1.0);
        [x * part(wide), y * part(deep), 20.0 * v]
    };
    let points = ring.1.iter().flat_map(|&p| [at(p, 0.0), at(p, to)]);
    let n = NurbsSurface::new(
        knots(ring),
        KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap(),
        Net::new(ring.1.len(), 2, points.collect()).unwrap(),
        None,
    );
    Surface::Nurbs(Arc::new(n.unwrap()))
}

/// A wall over its first box, of which the second is known: the rest is asked about with itself and
/// with that.
struct Past(Extent2d, Extent2d);

impl Parts for Past {
    fn known(&mut self, cell: Extent2d) -> bool {
        self.1.intersect(cell) == Some(cell)
    }

    fn off(&mut self, _: Extent2d) -> bool {
        false
    }

    fn inside(&mut self, cell: Extent2d) -> bool {
        self.0.intersect(cell) == Some(cell)
    }

    fn fresh(&mut self, cell: Extent2d) -> bool {
        self.1.intersect(cell).is_none()
    }
}

/// What is known of the wall `s`, carried on from `v = 1` to `v = to`.
fn carried(s: &Surface, to: f64) -> Verdict {
    let (free, stop) = (&mut Budget::unlimited(), Stop::new());
    let all = Extent2d::from_bounds(0.0, 0.0, 1.0, to).unwrap();
    let mut cells = less(all, unit());
    cells.push(unit());
    let asked = Itself::new(s, all, 1e-5, free, &stop).unwrap();
    let cells = asked.cut_round(&cells);
    asked
        .verdict(&cells, &mut Past(all, unit()), free, &stop)
        .unwrap()
}

/// scx#4226: walls that close on themselves are one sheet across their seam, smooth there or with a
/// corner, straight, opening or narrowing.
#[test]
fn a_closed_wall_is_clear_of_itself_across_its_seam() {
    for ring in [SMOOTH, DROP] {
        for size in [[1.0; 2], [1.5; 2], [0.5; 2]] {
            for to in [1.01, 1.2, 1.9] {
                let found = carried(&closed_wall(ring, size, to), to);
                assert_eq!(found, Verdict::Clear, "{size:?} {to}");
            }
        }
    }
}

/// A wall half as wide in x at height 20 and a fifth as wide in y: its long sides meet in a line at
/// height 25, `v = 1.25`, and go through each other past it.
#[test]
fn a_closed_wall_whose_sides_meet_crosses_itself() {
    let narrow = [0.5, 0.2];
    assert_eq!(
        carried(&closed_wall(SMOOTH, narrow, 1.2), 1.2),
        Verdict::Clear
    );
    assert_eq!(
        carried(&closed_wall(SMOOTH, narrow, 1.4), 1.4),
        Verdict::Crosses
    );
}

/// A wall whose two ends run into each other at the seam is not proved clear there.
#[test]
fn a_closed_wall_folded_at_its_seam_is_not_proved() {
    assert_ne!(
        carried(&closed_wall(CUSP, [1.0; 2], 1.2), 1.2),
        Verdict::Clear
    );
}

/// A flat wall that runs from x 0 to 1 and straight back to 0 over its parameter from `lo` to `hi`:
/// doubled all over. Its turn is `along_u`, or along `v`.
fn doubled(lo: f64, hi: f64, along_u: bool) -> (Surface, Extent2d) {
    let turn = KnotVector::new(1, vec![lo, lo, 0.5 * lo + 0.5 * hi, hi, hi]).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let (rows, heights) = ([0.0, 1.0, 0.0], [0.0, 1.0]);
    let (n, all) = if along_u {
        let points = rows.iter().flat_map(|&x| heights.map(|z| [x, 0.0, z]));
        let net = Net::new(3, 2, points.collect()).unwrap();
        let all = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
        (NurbsSurface::new(turn, up, net, None), all)
    } else {
        let points = heights.iter().flat_map(|&z| rows.map(|x| [x, 0.0, z]));
        let net = Net::new(2, 3, points.collect()).unwrap();
        let all = Extent2d::from_bounds(0.0, lo, 1.0, hi).unwrap();
        (NurbsSurface::new(up, turn, net, None), all)
    };
    (Surface::Nurbs(Arc::new(n.unwrap())), all)
}

/// A wall folded onto itself is never said to be clear, however large its parameters are: no strip
/// of it is lost in cutting it.
#[test]
fn a_folded_wall_of_huge_parameters_is_not_clear() {
    for (lo, hi) in [(0.0, 1.0), (0.0, 1e308), (-1e308, 1e308)] {
        for along_u in [true, false] {
            let (s, all) = doubled(lo, hi, along_u);
            let (free, stop) = (&mut Budget::unlimited(), Stop::new());
            let asked = Itself::new(&s, all, 1e-5, free, &stop).unwrap();
            let cells = asked.cut_round(&[all]);
            let nothing_known = &mut Past(all, Extent2d::from_bounds(2.0, 2.0, 3.0, 3.0).unwrap());
            let found = asked.verdict(&cells, nothing_known, &mut Budget::new(10_000), &stop);
            assert_ne!(found, Ok(Verdict::Clear), "{lo:e} {hi:e} {along_u}");
        }
    }
}

/// The parts of a cell run from its one end to its other, each from where the last one ends.
#[test]
fn the_parts_of_a_cell_cover_it() {
    let thin = (1.0, 1.0_f64.next_up());
    let most = (-f64::MAX, f64::MAX);
    for ((lo, hi), n) in [
        ((-3.0, 5.0), 8),
        ((0.0, 1e308), 8),
        ((0.0, f64::MAX), 8),
        (thin, 8),
        ((-1e308, 1e308), 1),
        (most, 1),
    ] {
        let along_u = cut_round(
            &[Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap()],
            [true, false],
        );
        let along_v = cut_round(
            &[Extent2d::from_bounds(0.0, lo, 1.0, hi).unwrap()],
            [false, true],
        );
        let u: Vec<_> = along_u.iter().map(|c| [c.x_min(), c.x_max()]).collect();
        let v: Vec<_> = along_v.iter().map(|c| [c.y_min(), c.y_max()]).collect();
        assert_eq!(u, v);
        assert_eq!(u.len(), n, "{lo:e} {hi:e}");
        assert_eq!([u[0][0], u[n - 1][1]], [lo, hi]);
        assert!(u.windows(2).all(|w| w[0][1] == w[1][0]), "{lo:e} {hi:e}");
    }
}
