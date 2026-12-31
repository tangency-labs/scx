// Written for solidcorex. Apache-2.0.
//! [`Itself::verdict`] pays for each cell and pair before it asks about them, stops where it is
//! told to, and reads the cells given and their pairs in order, however long their list is.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::itself::{Itself, ItselfError, Parts, Verdict};
use scx_surface::one_to_one::Halted;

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
