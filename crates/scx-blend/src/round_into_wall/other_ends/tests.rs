// Written for solidcorex. Apache-2.0.
//! What the walks over the other ends answer, and what they cost, on a plate whose front has a dent beside each pick.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{Mm, NoTrace, Scratch, Settings};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use super::super::EndWall;
use super::super::tests::dented;
use super::*;

/// The plate, its top, its picks (each from `10k` to `10k + 6` on the front) and the foot at the far end of each.
struct Plate {
    body: Brep,
    top: FaceId,
    picks: Vec<EdgeId>,
    feet: Vec<EdgeId>,
}

impl Plate {
    fn new(n: usize) -> Self {
        let (body, top, edges) = dented(n);
        let every = |i: usize| (0..n).map(|k| edges[4 * k + i]).collect();
        let (picks, feet) = (every(0), every(1));
        Self {
            body,
            top,
            picks,
            feet,
        }
    }

    /// The end of the pick `k` on its foot, or its other one.
    fn end(&self, k: usize, on_foot: bool) -> End {
        let foot = ends(&self.body, self.feet[k]).unwrap();
        let at = ends(&self.body, self.picks[k]).unwrap();
        let v = at.into_iter().find(|v| foot.contains(v) == on_foot);
        (self.picks[k], v.unwrap())
    }

    /// A column on the foot `k`, which ends its pick, its box below from `lo` to `hi` and 1 either side of the top.
    /// It is of two feet, so no square wall of one.
    fn column(&self, k: usize, [lo, hi]: [[f64; 2]; 2]) -> WallColumn {
        let at = [
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let outline: Vec<Segment> = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let foot = self.feet[k];
        let wall = EndWall::new(&self.body, [foot, self.picks[k]], (outline.clone(), None));
        WallColumn {
            frame: Frame::new(Point3::new(0.0, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap(),
            outer: outline.clone(),
            holes: Vec::new(),
            below: 2.0,
            above: 1.0,
            below_outline: outline,
            tolerance: 1e-5,
            face: self.top,
            feet: vec![foot, foot],
            ends: vec![wall.unwrap()],
            carried: None,
            leaning: None,
            standing: Vec::new(),
        }
    }

    /// Every end square, but the first pick's on its foot, which runs on.
    fn first_runs_on(&self) -> BlendOptions {
        let (edge, vertex) = self.end(0, true);
        BlendOptions {
            ends: EndStyle::Square,
            end_at: vec![EndAt {
                edge,
                vertex,
                style: EndStyle::RunOn,
            }],
            ..BlendOptions::default()
        }
    }

    /// The other end the columns `mine` take, on a budget of `limit`, and the work told. A stop is set at once, or
    /// where the depth of a blend is first read, inside the walk of the columns.
    fn takes(
        &self,
        (mine, others): (&[WallColumn], &[WallColumn]),
        limit: u64,
        (at_once, inside): (bool, bool),
    ) -> (Result<Option<End>, InsertError>, u64) {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        if at_once {
            stop.set();
        }
        let deep = |_: EdgeId, _: FaceId, cx: &mut Cx<'_>| {
            if inside {
                cx.stop.set();
            }
            Ok(Deep::Setback(1.0))
        };
        let opts = self.first_runs_on();
        let sides = (mine, others);
        let made = takes_other_end(&self.body, &self.picks, &opts, sides, &deep, 0, &mut cx);
        (made, scratch.charged())
    }
}

/// A box away from the plate.
const AWAY: [[f64; 2]; 2] = [[0.0, -60.0], [5.0, -50.0]];

/// Around the end of the pick `k` on its foot, alone.
fn round(k: usize) -> [[f64; 2]; 2] {
    let x = 10.0 * f64::from(u32::try_from(k).unwrap()) + 6.0;
    [[x - 0.5, -0.5], [x + 0.5, 0.5]]
}

/// Where no box meets anything every other end is asked about, each edge there read once: twice the ends are twice
/// the work, and a second box costs less than the first, for the edges are gathered and bounded already.
#[test]
fn many_ends_that_no_box_meets_are_asked_in_step_with_their_number() {
    let work = [8, 16, 32].map(|n| {
        let plate = Plate::new(n);
        let others: Vec<WallColumn> = (1..n).map(|k| plate.column(k, AWAY)).collect();
        let one = [plate.column(0, AWAY)];
        let (made, used) = plate.takes((&one, &others), u64::MAX, (false, false));
        assert_eq!(made.unwrap(), None);
        let two = [plate.column(0, AWAY), plate.column(0, AWAY)];
        let (made, both) = plate.takes((&two, &others), u64::MAX, (false, false));
        assert_eq!(made.unwrap(), None);
        assert!(both > used && both - used < used, "{n}: {used} {both}");
        used
    });
    assert!(work[1] <= 2 * work[0] + 50, "{work:?}");
    assert!(work[2] <= 2 * work[1] + 50, "{work:?}");
}

/// The last box holds the last end alone: that end is named. Of several in one box it is the first pick's, and the
/// end that runs on is none of them.
#[test]
fn a_late_conflict_names_its_own_end() {
    let n = 12;
    let plate = Plate::new(n);
    let others: Vec<WallColumn> = (1..n).map(|k| plate.column(k, AWAY)).collect();
    let mut mine: Vec<WallColumn> = (0..5).map(|_| plate.column(0, AWAY)).collect();
    let (_, none) = plate.takes((&mine, &others), u64::MAX, (false, false));
    mine.push(plate.column(0, round(n - 1)));
    let (made, used) = plate.takes((&mine, &others), u64::MAX, (false, false));
    assert_eq!(made.unwrap(), Some(plate.end(n - 1, true)));
    // refused, its work is told all the same
    assert!(used > none, "{used} {none}");
    let all = [plate.column(0, [[-1.0, -1.0], [200.0, 5.0]])];
    let (made, _) = plate.takes((&all, &others), u64::MAX, (false, false));
    assert_eq!(made.unwrap(), Some(plate.end(0, false)));
    let own = [plate.column(0, round(0))];
    let (made, _) = plate.takes((&own, &others), u64::MAX, (false, false));
    assert_eq!(made.unwrap(), None);
}

/// On anything less than it needs the walk runs out by name, wherever that is, and tells what it did; a stop ends it
/// before anything is read, or where it is set inside it.
#[test]
fn a_short_grant_and_a_stop_end_the_walk_over_the_other_ends() {
    let n = 6;
    let plate = Plate::new(n);
    let others: Vec<WallColumn> = (2..n).map(|k| plate.column(k, AWAY)).collect();
    // (the second is on an end that is kept, 2 deep there: its depth is read)
    let mine = [plate.column(0, AWAY), plate.column(1, AWAY)];
    let (made, all) = plate.takes((&mine, &others), u64::MAX, (false, false));
    assert_eq!(made.unwrap(), None);
    let (made, used) = plate.takes((&mine, &others), all, (false, false));
    assert_eq!((made.unwrap(), used), (None, all));
    for limit in 0..all {
        let (made, used) = plate.takes((&mine, &others), limit, (false, false));
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))),
            "{limit} of {all}: {made:?}"
        );
        assert!(used <= all, "{limit}: {used} of {all}");
        assert!(used + 1 >= limit, "{limit}: {used} of {all}");
    }
    let (made, used) = plate.takes((&mine, &others), u64::MAX, (true, false));
    assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
    assert_eq!(used, 0);
    let (made, used) = plate.takes((&mine, &others), u64::MAX, (false, true));
    assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
    assert!(used > 0 && used < all, "{used} of {all}");
}

/// `f` on what it takes: in step with `n`, out of budget by name on any less, stopped before anything is read.
fn paid<T: std::fmt::Debug>(
    f: impl Fn(usize, (&mut Budget, &Stop)) -> Result<T, InsertError>,
    right: impl Fn(usize, T),
) {
    let stop = Stop::new();
    let work = [4, 8, 16].map(|n| {
        let mut budget = Budget::unlimited();
        right(n, f(n, (&mut budget, &stop)).unwrap());
        budget.used()
    });
    assert!(work[0] > 0);
    assert!(work[1] <= 2 * work[0] + 50, "{work:?}");
    assert!(work[2] <= 2 * work[1] + 50, "{work:?}");
    for limit in 0..work[0] {
        let made = f(4, (&mut Budget::new(limit), &stop));
        assert!(
            matches!(made, Err(InsertError::Exhausted(_))),
            "{limit}: {made:?}"
        );
    }
    stop.set();
    let mut budget = Budget::unlimited();
    let made = f(4, (&mut budget, &stop));
    assert!(matches!(made, Err(InsertError::Stopped)), "{made:?}");
    assert_eq!(budget.used(), 0);
}

/// The columns on the judged feet are found by their feet, and so is that each contact has its column.
#[test]
fn the_columns_of_many_judged_feet_are_looked_up() {
    let judged = |plate: &Plate, n: usize| -> Vec<Reached> {
        let on = (0..n).step_by(2).map(|k| Reached {
            pick: plate.picks[k],
            side: plate.top,
            foot: plate.feet[k],
        });
        on.collect()
    };
    let columns = |plate: &Plate, n: usize| (0..n).map(|k| plate.column(k, AWAY)).collect();
    paid(
        |n, paid| {
            let plate = Plate::new(n);
            let made = taken_away(&plate.body, columns(&plate, n), &judged(&plate, n), paid)?;
            Ok(made.map(|on| on.iter().map(|c| c.feet[0]).collect::<Vec<_>>()))
        },
        |n, [mine, others]| {
            let plate = Plate::new(n);
            let every = |from: usize| (from..n).step_by(2).map(|k| plate.feet[k]);
            assert!(mine.into_iter().eq(every(0)));
            assert!(others.into_iter().eq(every(1)));
        },
    );
    for left_out in [false, true] {
        paid(
            |n, paid| {
                let plate = Plate::new(n);
                let mut built: Vec<WallColumn> = columns(&plate, n);
                if left_out {
                    // (the last contact's)
                    built.remove((n - 1) / 2 * 2);
                }
                all_built(&plate.body, &built, judged(&plate, n).iter(), paid)
            },
            |_, all| assert_eq!(all, !left_out),
        );
    }
}

/// The run-ons said of many picks' pieces are named by their picks, those of no pick paid for and left out.
#[test]
fn the_run_ons_of_many_picks_are_looked_up() {
    let said = |(edge, end): End| Warning {
        entity: Entity::Edge(edge),
        kind: WarningKind::BlendRanPastEnd {
            end,
            by: Some(Mm::new(1.0)),
        },
    };
    paid(
        |n, paid| {
            let plate = Plate::new(n);
            let found: Vec<Vec<EdgeId>> = plate.picks.iter().map(|&e| vec![e]).collect();
            let (_, at) = plate.end(0, true);
            let strange = plate.feet.iter().map(|&foot| said((foot, at)));
            let mut all: Vec<Warning> = strange.collect();
            all.extend((0..n).rev().map(|k| said(plate.end(k, k % 2 == 0))));
            let picks = (&plate.picks[..], &found[..]);
            ran_on_there(&plate.body, &plate.body, picks, &all, 1e-5, paid)
        },
        |n, named| {
            let plate = Plate::new(n);
            let want: Vec<Warning> = (0..n)
                .rev()
                .map(|k| said(plate.end(k, k % 2 == 0)))
                .collect();
            assert_eq!(named, want);
        },
    );
}
