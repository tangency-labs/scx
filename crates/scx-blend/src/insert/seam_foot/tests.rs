// Written for solidcorex. Apache-2.0.
//! What a seam whose foot goes makes of a rail near it: a proved gap says how far the rail stands from
//! its pcurve, not on which side of the seam it runs.

#![allow(clippy::unwrap_used)]

use super::*;
use crate::insert::seam_rail::tests::tube;
use scx_brep::op::PlainCx;
use scx_brep::seam::{Bound, SeamUse, Undecided, Unproved};
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::cylinder;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

/// A wall with its seam up from (1, 0, 0) to (1, 0, 1), where its outside looks along x, and how fast it
/// runs along y there as its `u` moves: a cylinder, and a spline tube.
fn walls() -> [(Brep, f64); 2] {
    let doc = Document::default();
    let one = Length::from_mm(1.0);
    let round = cylinder(&Frame::WORLD, one, one, &mut PlainCx::new().cx(&doc)).unwrap();
    [round.body, tube().0].map(|b| {
        let speed = wall(&b).surface().point(Point2::new(1e-6, 0.5)).y / 1e-6;
        (b, speed)
    })
}

fn wall(body: &Brep) -> scx_brep::Face<'_> {
    let flat = |s: &Surface| matches!(s, Surface::Plane(_));
    body.faces().find(|f| !flat(f.surface())).unwrap()
}

/// The seam of `body`'s wall from 0.2 to 0.8 up: the rails beside it run on past both its ends.
fn seam(body: &Brep) -> SeamEdge {
    let (wall, zone) = (wall(body), body.resolution().zone().mm());
    let all = seam_edges(&body.edit(), wall.id(), zone).unwrap();
    let [one] = <[SeamEdge; 1]>::try_from(all).unwrap();
    let up = Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
    let held = SeamUse {
        pcurve: &Curve2::Line(up),
        gap: Bound::Proved(0.0),
    };
    let its = Extent1d::new(0.2, 0.8).unwrap();
    let curve = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z).unwrap();
    let piece = SeamPiece::new(wall.surface(), &curve.into(), [held; 2], its, zone);
    SeamEdge { piece, ..one }
}

/// A rail on such a wall by its `y` and `z`: the line it is and the one its pcurve is, each from its place
/// at 0 on, over a range.
struct Rail(Curve, Curve2, Extent1d);

impl Rail {
    fn new(curve: [[f64; 2]; 2], pcurve: [[f64; 2]; 2], over: [f64; 2], speed: f64) -> Self {
        let [[y, z], [dy, dz]] = curve;
        let [[v, w], [dv, dw]] = pcurve;
        let line = Line::new(Point3::new(1.0, y, z), Vec3::new(0.0, dy, dz)).unwrap();
        let image = Line2::new(Point2::new(v / speed, w), Vec2::new(dv / speed, dw)).unwrap();
        let over = Extent1d::new(over[0], over[1]).unwrap();
        Self(line.into(), Curve2::Line(image), over)
    }

    /// Up the seam, `y` off it at its middle and leaning by `lean` over its length, its pcurve `off`.
    fn beside(y: f64, lean: f64, off: f64, speed: f64) -> Self {
        let line = [[y - 0.5 * lean, 0.0], [lean, 1.0]];
        Self::new(line, [[off, 0.0], [0.0, 1.0]], [0.1, 0.9], speed)
    }

    /// Straight over the seam at height 0.7.
    fn over_it(speed: f64) -> Self {
        let line = [[0.0, 0.7], [1.0, 0.0]];
        Self::new(line, line, [-1e-3, 1e-3], speed)
    }

    fn on_wall(&self, gap: Bound) -> OnWall<'_> {
        OnWall {
            curve: &self.0,
            pcurve: &self.1,
            over: self.2,
            gap,
            held: [None; 2],
        }
    }
}

fn border(piece: &SeamEdge) -> Border<'_> {
    Border {
        piece,
        foot: piece.ends[0],
        reach: 2e-5,
        clear: 5e-6,
        passed: Vec::new(),
        owed: None,
    }
}

/// What a border says of `rail`, the rail of link `i`.
fn add(b: &mut Border<'_>, i: usize, rail: &Rail, gap: Bound) -> Result<bool, InsertError> {
    let sampled = matches!(gap, Bound::Sampled(_));
    let on = ([0, i, 0], &mut rail.on_wall(gap), sampled);
    b.add(
        on,
        |_| Ok(Some(true)),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The rail crosses the seam at its middle, or lies along all of it, and its pcurve keeps to one side, 2e-6
/// off. Its gap is measured, 2e-6 to 4e-6, and is no proof that it misses the seam, with nothing known of the
/// gap before or a true bound given: it isn't decided, so a passage of another link's rail isn't taken
/// for the seam's cut, whichever of the two is read first. On a sampled rail the miss is taken, and owes.
#[test]
fn a_miss_that_only_the_pcurve_makes_is_refused_or_owes() {
    for (body, speed) in walls() {
        let s = seam(&body);
        for lean in [4e-6, -4e-6, 0.0] {
            for off in [2e-6, -2e-6] {
                let rail = Rail::beside(0.0, lean, off, speed);
                let mut on = rail.on_wall(Bound::Unknown);
                let (mut all, stop) = (Budget::unlimited(), Stop::new());
                let met = read(&s.piece, &mut on, &mut all, &stop).unwrap();
                let what = format!("speed {speed}, lean {lean:e}, off {off:e}: {:?}", on.gap);
                let measured = matches!(on.gap, Bound::Proved(g) if g > 1.9e-6 && g < 5e-6);
                assert!(measured, "{what}, {met:?}");
                assert_eq!(told(met, false), Told::MissOfPcurve(None), "{what}");

                for gap in [
                    Bound::Unknown,
                    Bound::Proved(4.1e-6),
                    Bound::Sampled(4.1e-6),
                ] {
                    let sampled = matches!(gap, Bound::Sampled(_));
                    let over = Rail::over_it(speed);
                    for first in [0, 1] {
                        let mut b = border(&s);
                        for link in [first, 1 - first] {
                            let (rail, gap, taken) = match link {
                                0 => (&over, Bound::Unknown, true),
                                _ => (&rail, gap, sampled),
                            };
                            let got = add(&mut b, link, rail, gap);
                            assert_eq!(got, Ok(taken), "{what}, {gap:?}");
                        }
                        // what is taken from a sampled rail owes for it
                        assert_eq!(b.owed, sampled.then_some(Owed::RailEnd));
                        assert_eq!(b.last().map(|p| p.rail), Some([0, 0, 0]));
                    }
                }
            }
        }
    }
}

/// The controls: a pcurve that lies along the seam, on the seam's own line, is not decided either, and
/// a rail over it at one place is its passage there, proved.
#[test]
fn a_rail_along_the_seam_is_not_decided_and_one_over_it_passes() {
    for (body, speed) in walls() {
        let s = seam(&body);
        for y in [0.0, 2e-6] {
            let mut b = border(&s);
            let along = Rail::beside(y, 0.0, 0.0, speed);
            assert_eq!(add(&mut b, 0, &along, Bound::Unknown), Ok(false));
        }
        let mut b = border(&s);
        assert_eq!(
            add(&mut b, 0, &Rail::over_it(speed), Bound::Unknown),
            Ok(true)
        );
        let p = b.last().unwrap();
        assert!(p.t.abs() < 1e-9 && b.passed.len() == 1);
        assert_eq!(b.owed, None);
    }
}

/// A rail 7e-6 beside the seam, its pcurve 2.5e-6: nearer than its gap leaves decided, and proved in space
/// to stay clear of the seam. It misses it, and owes nothing.
#[test]
fn a_rail_proved_clear_in_space_misses_the_seam() {
    for (body, speed) in walls() {
        let s = seam(&body);
        let rail = Rail::beside(7e-6, 0.0, 2.5e-6, speed);
        let run = |budget: &mut Budget, stop: &Stop| {
            let mut b = border(&s);
            let on = ([0; 3], &mut rail.on_wall(Bound::Unknown), false);
            let got = b.add(on, |_| Ok(Some(true)), budget, stop)?;
            assert!(b.passed.is_empty() && b.owed.is_none());
            Ok(got)
        };
        let mut on = rail.on_wall(Bound::Unknown);
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let met = read(&s.piece, &mut on, &mut all, &stop).unwrap();
        assert_eq!(told(met, false), Told::MissOfPcurve(None));

        let mut own = Budget::new(1 << 24);
        assert_eq!(run(&mut own, &stop), Ok(true));
        // on what it took it comes out the same, on one unit less it has run out
        let took = own.used();
        assert_eq!(run(&mut Budget::new(took), &stop), Ok(true));
        let short: Result<bool, InsertError> = run(&mut Budget::new(took - 1), &stop);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        // a stop set before it starts, and one that comes between its reading and the search in space
        stop.set();
        let mut spent = Budget::unlimited();
        assert_eq!(run(&mut spent, &stop), Err(InsertError::Stopped));
        assert_eq!(spent.used(), 0);
        let its = (s.piece.curve(), s.piece.interval());
        let ended = seam_exit::stand_apart((&rail.0, rail.2), its, 5e-6, &mut spent, &stop);
        assert_eq!((ended, spent.used()), (Err(InsertError::Stopped), 0));
    }
}

/// What an unproved reading that holds within the rail's gap rests on is named, or it isn't taken.
#[test]
fn a_reading_is_taken_unproved_only_by_name() {
    let met = |as_pcurve, owed| {
        Met::Undecided(Undecided {
            at: Point3::ORIGIN,
            unproved: Some(Unproved {
                found: Found::Miss,
                owed,
                as_pcurve,
            }),
        })
    };
    let miss = |owed| Told::Found(Found::Miss, owed);
    let speed = Some(Owed::SeamWallSpeed);
    for sampled in [false, true] {
        assert_eq!(told(Met::Miss, sampled), miss(None));
        assert_eq!(told(met(false, speed), sampled), miss(speed));
        for owed in [None, speed] {
            assert_eq!(told(met(true, owed), sampled), Told::MissOfPcurve(owed));
        }
    }
    assert_eq!(told(met(false, None), false), Told::Nothing);
    assert_eq!(told(met(false, None), true), miss(Some(Owed::RailEnd)));
}
