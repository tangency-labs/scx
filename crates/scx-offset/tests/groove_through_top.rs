// Written for solidcorex. Apache-2.0.
//! A bore whose thread runs out through the top (row `PF10146`), shelled closed, and the space the
//! groove leaves grown with a move of its own for each flank, as a band of a thread is
//! (`thread_bands`). The moved top cuts the groove elsewhere round the bore, by up to a turn and
//! more, and the corners of the groove's open end go there.
//!
//! The truth is worked out from the dimensions: at each radius the grown groove covers a strip that
//! climbs with the screw, from its blunt start up to the top.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Proofs;
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;

use crate::blunt_end::{Groove, Wall, with};
use crate::sc_b11::{block, mm, vol};

/// `blunt_end`'s bore, its groove's floor and where the groove's middle starts.
const BORE: f64 = 2.4585;
const FLOOR: f64 = 3.0;
const MID: f64 = 10.6;

/// A groove whose middle reaches the top `above` turns up from its start, `start` degrees round
/// from the bore's seam.
#[derive(Clone, Copy, Debug)]
struct Open {
    above: f64,
    start: f64,
}

impl Open {
    fn groove(self) -> Groove {
        Groove {
            pitch: 1.0,
            turns: self.above + 1.6,
            start: self.start,
        }
    }

    fn top(self) -> f64 {
        MID + self.above
    }

    /// The bore and the groove as material (`Intersect`), or a square block less them
    /// (`Subtract`), up to the top.
    fn cut(self, op: BooleanOp) -> Brep {
        let tool = self.groove().tool();
        let slab = block([-15.0, -15.0, 0.0], [30.0, 30.0, self.top()]);
        with(Proofs::Sample, |cx| {
            boolean(&slab, &tool, op, cx).unwrap().body
        })
    }

    /// The volume of the bore and the groove with their faces moved by `m` and the top by `lid`.
    fn volume(self, m: Wall, lid: f64) -> f64 {
        let (r0, r1) = (BORE + m.rest, FLOOR + m.rest);
        let (z, k) = (self.top() + lid, 1.0 / TAU);
        let n = 4000;
        let h = (r1 - r0) / f64::from(n);
        let mut grown = 0.0;
        for i in 0..=n {
            let r = r0 + h * f64::from(i);
            let c = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i => 2.0 + 2.0 * f64::from(i % 2),
            };
            let low = self.groove().height(r, m.low);
            // turns that run into each other cover all from the first one's lower flank up
            let wide = (low + self.groove().height(r, m.high)).min(1.0);
            // from the lower flank at the blunt start to the top
            let up = z - MID + low + k * fmath::asin(m.rest / r);
            let strip = if up <= 0.0 {
                0.0
            } else if up <= wide {
                up * up / (2.0 * k)
            } else {
                (up - wide) * wide / k + wide * wide / (2.0 * k)
            };
            grown += c * h / 3.0 * r * strip;
        }
        PI * r0 * r0 * (z - 5.0 + m.rest) + grown
    }

    /// The faces of `lump`, each with its move: its flanks are the two that are neither flat nor
    /// round, told apart by which side of the groove's middle they are on.
    fn moves(self, lump: &Brep, m: Wall, lid: f64) -> Vec<(FaceId, f64)> {
        let one = |f: scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(_) => {
                let at_top = |z: f64| (z - self.top()).abs() < 1e-6;
                let lid_face = f.uses().all(|u| at_top(u.start().point().z));
                if lid_face { lid } else { m.rest }
            }
            Surface::Cylinder(_) => m.rest,
            _ => {
                let above = |p: Point3| {
                    let round = fmath::atan2(p.y, p.x) - self.start.to_radians();
                    let off = (p.z - MID - round / TAU).rem_euclid(1.0);
                    if off > 0.5 { off - 1.0 } else { off }
                };
                let side: f64 = f.uses().map(|u| above(u.start().point())).sum();
                if side < 0.0 { m.low } else { m.high }
            }
        };
        lump.faces().map(|f| (f.id(), one(f))).collect()
    }

    fn grown(self, m: Wall, lid: f64) -> Result<Brep, OffsetError> {
        let lump = self.cut(BooleanOp::Intersect);
        let asks: Vec<_> = (self.moves(&lump, m, lid).into_iter())
            .map(|(f, by)| (f, mm(by)))
            .collect();
        with(Proofs::Sample, |cx| {
            offset_faces(&lump, &asks, Join::Extend, cx).map(|d| d.body)
        })
    }
}

/// `body` in a mirror through the bore's axis: a left-handed thread.
fn mirrored(body: &Brep) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    let mirror = Affine::reflection(Point3::new(0.0, 0.0, 0.0), Vec3::Y).unwrap();
    draft.transform(&mirror, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

fn holds(body: &Brep, want: f64, case: &str) {
    let clean = with(Proofs::Sample, |cx| check(body, cx, Scope::Full)).unwrap();
    assert!(clean.is_clean(), "{case}: {clean:?}");
    let got = vol(body);
    assert!((got - want).abs() < 1e-4, "{case}: {got} for {want}");
}

fn shells(open: Open, wall: f64, left: bool) {
    shells_within(open, wall, left, &mut Budget::unlimited());
}

/// The block shelled closed by `wall`, each step within `grant`, against its own volume less the void.
/// The work the shell tells.
fn shells_within(open: Open, wall: f64, left: bool, grant: &mut Budget) -> u64 {
    let block = open.cut(BooleanOp::Subtract);
    let block = if left { mirrored(&block) } else { block };
    let case = format!("{open:?} by {wall}, left {left}");
    let made = with(Proofs::Sample, |cx| {
        cx.metered(grant, |cx| shell(&block, &[], mm(-wall), Join::Extend, cx))
    });
    let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let side = 30.0 - 2.0 * wall;
    let void = side * side * (open.top() - 2.0 * wall) - open.volume(Wall::all(wall), -wall);
    holds(&made.body, vol(&block) - void, &case);
    made.report.work
}

/// The turns meet from a wall of 0.2157 on.
#[test]
fn a_thread_that_runs_out_through_the_top_shells_closed() {
    let open = |above, start| Open { above, start };
    for (open, wall) in [
        (open(0.5, 37.0), 0.5),
        (open(1.0, 37.0), 0.2),
        (open(1.0, 0.0), 0.5),
    ] {
        shells(open, wall, false);
    }
}

#[test]
fn a_left_hand_thread_that_runs_out_through_the_top_shells_so_too() {
    let open = Open {
        above: 1.0,
        start: 37.0,
    };
    shells(open, 0.5, true);
}

/// Each step of a threaded hole's shell gets by on a grant far below what one of an application's calls
/// has: beside dense nets a rim is paid what it reads (row `PF12845`). 7,093,597 and 15,928,993 units are
/// the least that are enough here, and what the shell tells. 2,558,487 and 5,718,903 of them are what the
/// replacements take past the number of their meetings.
#[test]
fn a_thread_from_the_mouth_shells_within_a_small_grant() {
    for (above, grant) in [(1.0, 7_500_000), (6.0, 17_000_000)] {
        let open = Open { above, start: 0.0 };
        let told = shells_within(open, 0.5, false, &mut Budget::new(grant));
        let block = open.cut(BooleanOp::Subtract);
        let short = with(Proofs::Sample, |cx| {
            let grant = &mut Budget::new(told - 1);
            cx.metered(grant, |cx| shell(&block, &[], mm(-0.5), Join::Extend, cx))
        });
        assert!(
            matches!(short, Err(OffsetError::Exhausted)),
            "{above} {told}"
        );
    }
}

/// At this wall two flanks grown past each other are nets of 412,000 and 172,000 points: whether they are one
/// surface isn't asked for a rim beside them, which took minutes and no units (row `PF12845`).
#[test]
fn a_thread_from_the_mouth_shells_where_its_grown_flanks_pass() {
    let open = Open {
        above: 1.0,
        start: 0.0,
    };
    shells(open, 1.5, false);
}

/// The lid held, or moved out with the rest: then the open end goes round by up to 1.7 turns, past
/// the bore's seam.
#[test]
fn the_open_end_goes_round_with_flanks_that_move_unequally() {
    let moves = |rest, low, high| Wall { rest, low, high };
    for (above, m, lid) in [
        (0.5, moves(0.5, 0.5, 0.17), 0.5),
        (0.5, moves(1.2, 1.2, 0.17), 0.0),
        (1.0, moves(0.5, 0.17, 0.5), 0.5),
        (1.0, moves(1.2, 0.17, 1.2), 1.2),
    ] {
        let open = Open { above, start: 37.0 };
        let case = format!("{open:?} {m:?} lid {lid}");
        let made = open
            .grown(m, lid)
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        holds(&made, open.volume(m, lid), &case);
    }
}

/// The groove's mouth on the top turns out of the material all along it, read from the flanks'
/// own sweeps. What it reads is charged, and a stop that is set is seen before the first charge.
#[test]
fn the_grooves_mouth_is_read_convex_at_a_cost() {
    let open = Open {
        above: 1.0,
        start: 37.0,
    };
    let block = open.cut(BooleanOp::Subtract);
    let mouth: Vec<EdgeId> = (block.edges())
        .filter(|e| {
            let on = |f: fn(&Surface) -> bool| {
                e.fins()
                    .any(|x| block.face(x.face).is_some_and(|x| f(x.surface())))
            };
            let up = |p: Point3| (p.z - open.top()).abs() < 1e-6;
            on(|s| matches!(s, Surface::Plane(_)))
                && on(|s| matches!(s, Surface::Procedural(_)))
                && e.ends()
                    .iter()
                    .all(|&v| up(block.vertex(v).unwrap().point()))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(mouth.len(), 2);
    for e in mouth {
        let read = |budget: &mut Budget, stop: &Stop| convex_along(&block, e, 1e-4, budget, stop);
        let mut all = Budget::unlimited();
        assert_eq!(read(&mut all, &Stop::new()).unwrap(), ConvexAlong::Convex);
        let short = read(&mut Budget::new(1), &Stop::new()).unwrap_err();
        assert!(
            matches!(short, BodyqError::Exhausted { limit: 1 }),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let mut spent = Budget::unlimited();
        read(&mut spent, &stop).unwrap_err();
        assert_eq!(spent.used(), 0);
    }
}
