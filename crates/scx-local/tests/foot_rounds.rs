// Written for solidcorex. Apache-2.0.
//! A flat face moved straight takes the rounds in its inside corners along (row PF11620): the wall
//! of a rib and the floor beside it, in and out, up to and past where the round is used up. Each
//! volume is the moved profile's own area, by the corners' coordinates and `r^2 (tan(a/2) - a/2)`
//! for a round over a turn of `a`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{class, doc, mm, plain, with_cx, with_nurbs_image};
use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    GapCause, LocalCause, LocalError, LocalRefusal, Motion, MoveRefusal, MoveUnsupported, Moved,
    ReplaceRefusal, move_faces,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan2, tan};
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const LONG: f64 = 24.0;

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (scx_brep::op::Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-12).unwrap();
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A polygon, counterclockwise, each corner with the radius of its round (0 for a sharp one).
#[derive(Clone)]
struct Profile(Vec<(Point2, f64)>);

impl Profile {
    fn at(&self, i: usize) -> (Point2, f64) {
        self.0[i % self.0.len()]
    }

    /// The turn at corner `i`, to the left positive, and how far its round reaches along each side.
    fn corner(&self, i: usize) -> (f64, f64) {
        let n = self.0.len();
        let ((a, _), (b, r), (c, _)) = (self.at(i + n - 1), self.at(i), self.at(i + 1));
        let (d, e) = (b - a, c - b);
        let turn = atan2(d.x * e.y - d.y * e.x, d.x * e.x + d.y * e.y);
        (turn, r * tan(turn.abs() / 2.0))
    }

    /// Whether every side still runs the way of `was`, with room for its rounds.
    fn holds(&self, was: &Self) -> bool {
        (0..self.0.len()).all(|i| {
            let run = self.at(i + 1).0 - self.at(i).0;
            let old = was.at(i + 1).0 - was.at(i).0;
            run.dot(old) > 0.0 && run.length() > self.corner(i).1 + self.corner(i + 1).1 + 1e-6
        })
    }

    fn volume(&self) -> f64 {
        let area: f64 = (0..self.0.len())
            .map(|i| {
                let ((a, r), (b, _)) = (self.at(i), self.at(i + 1));
                let turn = self.corner(i).0;
                let cut = r * r * (tan(turn.abs() / 2.0) - turn.abs() / 2.0);
                (a.x * b.y - a.y * b.x) / 2.0 - cut.copysign(turn)
            })
            .sum();
        area * LONG
    }

    /// Side `i` moved by `t`, its neighbours on their own lines.
    fn moved(&self, i: usize, t: Vec2) -> Self {
        let n = self.0.len();
        let meet = |p: Point2, d: Vec2, q: Point2, e: Vec2| {
            let s = ((q - p).x * e.y - (q - p).y * e.x) / (d.x * e.y - d.y * e.x);
            p + d * s
        };
        let (a, b) = (self.at(i).0, self.at(i + 1).0);
        let (before, after) = (self.at(i + n - 1).0, self.at(i + 2).0);
        let mut out = self.clone();
        out.0[i].0 = meet(a + t, b - a, before, a - before);
        out.0[(i + 1) % n].0 = meet(a + t, b - a, b, after - b);
        out
    }

    /// The extrusion, and the face of each side.
    fn solid(&self) -> (Brep, Vec<FaceId>) {
        let (mut segments, mut sides) = (Vec::new(), Vec::new());
        for i in 0..self.0.len() {
            let ((a, _), (b, r)) = (self.at(i), self.at(i + 1));
            let d = (b - a) * (1.0 / (b - a).length());
            let (from, to) = (a + d * self.corner(i).1, b - d * self.corner(i + 1).1);
            sides.push(segments.len());
            segments.push(Segment::line(from, to));
            if r > 0.0 {
                let turn = self.corner(i + 1).0;
                let c = self.at(i + 2).0;
                let e = (c - b) * (1.0 / (c - b).length());
                let end = b + e * self.corner(i + 1).1;
                let centre = to + Vec2::new(-d.y, d.x) * r.copysign(turn);
                let way = if turn > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                segments.push(Segment::arc(centre, to, end, way));
            }
        }
        let region = Region::new(segments, vec![], doc().resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(LONG));
        let made =
            scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
        let faces = sides.iter().map(|&s| made.faces.walls[0][s]).collect();
        (made.body, faces)
    }
}

/// A plate 70 x 20 with a rib of width `w` and height `h` on it at x = 30, its walls leaning in by
/// `lean`, rounded by `right` and `left` at its foot.
/// Sides: 0 under, 1 the end, 2 the floor on the right, 3 the right wall, 4 the top, 5 the left wall,
/// 6 the floor on the left, 7 the other end.
fn rib((w, h): (f64, f64), lean: f64, [left, right]: [f64; 2]) -> Profile {
    let p = Point2::new;
    Profile(vec![
        (p(0.0, 0.0), 0.0),
        (p(70.0, 0.0), 0.0),
        (p(70.0, 20.0), 0.0),
        (p(30.0 + w, 20.0), right),
        (p(30.0 + w - lean, 20.0 + h), 0.0),
        (p(30.0 + lean, 20.0 + h), 0.0),
        (p(30.0, 20.0), left),
        (p(0.0, 20.0), 0.0),
    ])
}

fn mv(b: &Brep, f: FaceId, t: Vec2) -> Result<Done<Moved>, LocalError> {
    let by = Motion::Translate(Vec3::new(t.x, t.y, 0.0));
    with_cx(|cx| move_faces(b, &[f], by, cx))
}

fn right(b: &Brep, want: f64) -> bool {
    class(b) == Class::Solid && (vol(b) - want).abs() <= 1e-9 * want
}

#[test]
fn the_round_at_a_ribs_foot_goes_with_its_wall_and_its_floor() {
    let foot = (1.0 - PI / 4.0) * 4.0 * LONG;
    let (b, sides) = rib((8.0, 12.0), 0.0, [2.0, 0.0]).solid();
    let whole = 70.0 * 20.0 * LONG + 8.0 * 12.0 * LONG;
    for (side, t, more) in [
        (5, Vec2::new(-1.0, 0.0), 12.0 * LONG),
        (6, Vec2::new(0.0, 1.0), 30.0 * LONG),
        (5, Vec2::new(1.0, 0.0), -12.0 * LONG),
        (5, Vec2::new(2.5, 0.0), -30.0 * LONG),
        (6, Vec2::new(0.0, -1.0), -30.0 * LONG),
    ] {
        let done = mv(&b, sides[side], t).unwrap();
        let want = whole + more + foot;
        assert!(
            right(&done.body, want),
            "side {side} by {t:?}: {} not {want}",
            vol(&done.body)
        );
        assert_eq!(done.body.faces().len(), b.faces().len());
    }
}

/// Every rib of the table, each wall and floor in and out. Where the moved profile stands, the body
/// is that profile's. Where a round or a side is used up on the way, a face with a round at its foot
/// is refused.
#[test]
fn no_rib_is_given_back_with_its_round_left_behind() {
    let (mut good, mut bad) = (0, Vec::new());
    for size in [(3.0, 5.0), (8.0, 12.0), (20.0, 6.0)] {
        for lean in [0.0, 0.7, -0.7] {
            for r in [0.5, 1.0, 2.0, 3.0, 4.0] {
                for rounds in [[r, 0.0], [r, r]] {
                    let was = rib(size, lean, rounds);
                    let (b, sides) = was.solid();
                    for (side, out, foot) in [
                        (2, Vec2::new(0.0, 1.0), rounds[1]),
                        (6, Vec2::new(0.0, 1.0), rounds[0]),
                        (3, Vec2::new(1.0, 0.0), rounds[1]),
                        (5, Vec2::new(-1.0, 0.0), rounds[0]),
                    ] {
                        for d in [-12.0, -3.0, -1.0, -0.25, 0.25, 1.0, 3.0, 4.5, 12.0] {
                            let to = was.moved(side, out * d);
                            let name =
                                format!("{size:?} lean {lean} rounds {rounds:?} {side} by {d}");
                            match mv(&b, sides[side], out * d) {
                                Ok(done) if to.holds(&was) => {
                                    if right(&done.body, to.volume()) {
                                        good += 1;
                                    } else {
                                        bad.push(format!("{name}: {}", vol(&done.body)));
                                    }
                                }
                                Err(e) if to.holds(&was) => bad.push(format!("{name}: {e}")),
                                Ok(done) if foot > 0.0 => {
                                    bad.push(format!("{name}, used up: {}", vol(&done.body)));
                                }
                                Ok(_) | Err(_) => {}
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} wrong: {:#?}",
        bad.len(),
        &bad[..bad.len().min(20)]
    );
    assert_eq!(good, 2786);
}

/// A slot 20 wide and 12 deep in a block 60 x 30, its walls leaning by `lean`, both its corners
/// rounded by 2. Upright walls let the floor take both rounds along at once. Between walls that
/// lean apart no one translation does, and the move is refused by name; one wall takes its own round.
#[test]
fn a_slots_floor_takes_both_its_rounds_along_or_none() {
    for lean in [0.0, 1.5] {
        let p = Point2::new;
        let was = Profile(vec![
            (p(0.0, 0.0), 0.0),
            (p(60.0, 0.0), 0.0),
            (p(60.0, 30.0), 0.0),
            (p(40.0 + lean, 30.0), 0.0),
            (p(40.0, 18.0), 2.0),
            (p(20.0, 18.0), 2.0),
            (p(20.0 - lean, 30.0), 0.0),
            (p(0.0, 30.0), 0.0),
        ]);
        let (b, sides) = was.solid();
        for d in [-6.0, -1.0, 0.5, 3.0] {
            let (floor, wall) = (Vec2::new(0.0, d), Vec2::new(d, 0.0));
            let done = mv(&b, sides[3], wall).unwrap();
            assert!(
                right(&done.body, was.moved(3, wall).volume()),
                "wall by {d}"
            );
            match mv(&b, sides[4], floor) {
                Ok(done) => {
                    assert!(lean == 0.0 && right(&done.body, was.moved(4, floor).volume()));
                }
                Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend {
                    faces,
                }))) => assert!(lean > 0.0 && faces.len() == 2, "{faces:?}"),
                Err(e) => panic!("floor by {d}: {e}"),
            }
        }
    }
}

/// `b` with every face on the net of its surface.
fn on_nets(b: &Brep) -> Brep {
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    (faces.into_iter()).fold(b.clone(), |b, f| with_nurbs_image(&b, f))
}

/// A floor or a wall offset is moved along its normal, and takes its round along as that move does: the same
/// volume where the profile stands, a refusal where a round is used up. The rib as drawn, and all on nets.
#[test]
fn an_offset_takes_the_round_along_as_the_move_along_the_normal_does() {
    let (mut good, mut bad) = (0, Vec::new());
    for lean in [0.0, 0.7, -0.7] {
        for rounds in [[2.0, 0.0], [2.0, 2.0], [3.0, 1.0]] {
            let was = rib((8.0, 12.0), lean, rounds);
            let (plain, sides) = was.solid();
            let nets = on_nets(&plain);
            for side in [2, 3, 5, 6] {
                let run = was.at(side + 1).0 - was.at(side).0;
                let out = Vec2::new(run.y, -run.x) * (1.0 / run.length());
                for d in [-3.0, -0.4, 0.4, 1.5] {
                    let to = was.moved(side, out * d);
                    for (name, b) in [("plain", &plain), ("nets", &nets)] {
                        let by = Motion::Offset(mm(d));
                        let made = with_cx(|cx| move_faces(b, &[sides[side]], by, cx));
                        let name = format!("{name} lean {lean} {rounds:?} side {side} by {d}");
                        match made {
                            Ok(m) if to.holds(&was) && right(&m.body, to.volume()) => good += 1,
                            Ok(m) => bad.push(format!("{name}: {}", vol(&m.body))),
                            Err(e) => bad.push(format!("{name}: {e}")),
                        }
                    }
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} wrong, {good} right: {bad:#?}",
        bad.len()
    );
}

/// An offset under a grant too short for it says that the grant ran out, whichever stage it ran out in, and the
/// stage that asks for the tangency of an edge names the edge.
#[test]
fn an_offset_under_a_short_grant_is_exhausted_at_every_stage() {
    let (plain, sides) = rib((8.0, 12.0), 0.0, [2.0, 2.0]).solid();
    let nets = on_nets(&plain);
    let d = doc();
    let run = |b: &Brep, grant: u64| {
        let by = Motion::Offset(mm(1.0));
        // As before there was a choice past an end: the reading of ends comes before all these stages.
        let past = scx_local::PastEnd::AsBefore;
        scx_local::move_faces_with(
            b,
            &[sides[5]],
            by,
            past,
            &mut PlainCx::with_budget(grant).cx(&d),
        )
    };
    let mut named = 0;
    for (name, b, early) in [("plain", &plain, 150), ("nets", &nets, 500)] {
        let work = run(b, u64::MAX).unwrap().report.work;
        assert!(work > early, "{name}: {work}");
        assert_eq!(run(b, work).unwrap().report.work, work, "{name}");
        for grant in (0..early).chain([work - 1]) {
            let e = run(b, grant).map(|m| m.report.work).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{name} {grant}: {e:?}");
            if let LocalError::Unsupported(LocalCause::Move(MoveUnsupported::TangencyUndecided {
                edge,
            })) = e
            {
                assert!(b.edge(edge).is_some(), "{name} {grant}");
                named += 1;
            }
        }
    }
    assert!(named > 0, "no grant ran out at a tangency");
}

/// Two walls offset at once go different ways, so the round of each would have to go with its own: refused by
/// name, on nets as on planes and cylinders.
#[test]
fn walls_offset_apart_are_refused_with_their_rounds() {
    let (plain, sides) = rib((8.0, 12.0), 0.0, [2.0, 2.0]).solid();
    let nets = on_nets(&plain);
    let mut told = Vec::new();
    for b in [&plain, &nets] {
        for d in [-1.0, 1.0] {
            let picks = [sides[3], sides[5]];
            let made = with_cx(|cx| move_faces(b, &picks, Motion::Offset(mm(d)), cx));
            match made {
                Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend {
                    faces,
                }))) => told.push(faces),
                other => panic!("{d}: {:?}", other.map(|m| vol(&m.body))),
            }
        }
    }
    assert!(
        told.iter().all(|f| f.len() == 2 && *f == told[0]),
        "{told:?}"
    );
}

/// The rib with its planes, or its round too, written as nets.
#[test]
fn a_rib_on_nets_takes_its_round_along() {
    let was = rib((8.0, 12.0), 0.0, [2.0, 2.0]);
    let (b, sides) = was.solid();
    for nets in [&sides[5..6], &sides[4..7], &sides[..]] {
        let twin = nets.iter().fold(b.clone(), |b, &f| with_nurbs_image(&b, f));
        for (side, t) in [
            (5, Vec2::new(-1.0, 0.0)),
            (5, Vec2::new(1.0, 0.0)),
            (6, Vec2::new(0.0, 1.0)),
            (6, Vec2::new(0.0, -1.0)),
        ] {
            let done = mv(&twin, sides[side], t).unwrap();
            let want = was.moved(side, t).volume();
            assert!(right(&done.body, want), "{} not {want}", vol(&done.body));
        }
    }
}

/// Where the round at the rib's foot turns a corner of `turn` radians instead of running on smoothly.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Ridge {
    Floor,
    Wall,
}

/// The rib 8 x 12 whose foot on the left is `round`, from the floor to the wall. With it the floor,
/// the round and the wall.
fn drawn(round: Segment) -> (Brep, [FaceId; 3]) {
    let p = Point2::new;
    let corners = [
        p(0.0, 20.0),
        p(0.0, 0.0),
        p(70.0, 0.0),
        p(70.0, 20.0),
        p(38.0, 20.0),
        p(38.0, 32.0),
        p(30.0, 32.0),
    ];
    let mut segments = vec![Segment::line(round.end(), corners[0])];
    segments.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    segments.push(Segment::line(corners[6], round.start()));
    segments.push(round);
    let last = segments.len() - 1;
    let region = Region::new(segments, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(LONG));
    let made = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    let walls = &made.faces.walls[0];
    let named = [walls[0], walls[last], walls[last - 1]];
    (made.body, named)
}

/// The round of radius 2 from the wall down to the floor, turning a corner of `turn` where `at` says.
fn off_by(turn: f64, at: Ridge) -> Segment {
    let (s, c) = (2.0 * turn, 2.0 * (1.0 - turn * turn / 2.0));
    let p = Point2::new;
    let (centre, up, down) = match at {
        Ridge::Floor => (p(28.0, 20.0 + c), p(30.0, 20.0 + c), p(28.0 + s, 20.0)),
        Ridge::Wall => (p(30.0 - c, 22.0), p(30.0, 22.0 - s), p(30.0 - c, 20.0)),
    };
    Segment::arc(centre, up, down, Sense::Reversed)
}

/// t2 1381D: only a rail shown to be tangent takes the round along, and each of its two is asked. A round
/// that meets the floor or the wall in a ridge of 5e-5 is no neighbour's to move: it stays where it is or
/// the move is refused, on nets too; the same round without the ridge goes.
#[test]
fn a_round_with_a_ridge_at_either_rail_is_not_carried() {
    for (at, turn) in [
        (Ridge::Floor, 0.0),
        (Ridge::Floor, 5.0e-5),
        (Ridge::Wall, 5.0e-5),
    ] {
        let (b, [floor, round, wall]) = drawn(off_by(turn, at));
        let was = vol(&b);
        let nets = [floor, round, wall]
            .iter()
            .fold(b.clone(), |b, &f| with_nurbs_image(&b, f));
        for (kind, b) in [("plain", &b), ("nets", &nets)] {
            for (f, t, more) in [
                (floor, Vec2::new(0.0, 1.0), 30.0 * LONG),
                (floor, Vec2::new(0.0, -1.0), -30.0 * LONG),
                (wall, Vec2::new(-1.0, 0.0), 12.0 * LONG),
                (wall, Vec2::new(1.0, 0.0), -12.0 * LONG),
            ] {
                let name = format!("{at:?} {turn:e} {kind} {f:?} by {t:?}");
                let carried = |d: &Done<Moved>| (vol(&d.body) - was - more).abs() < 1.0e-6;
                match mv(b, f, t) {
                    Ok(done) => assert_eq!(carried(&done), turn == 0.0, "{name}"),
                    Err(LocalError::Refused(_)) if turn > 0.0 => {}
                    Err(e) => panic!("{name}: {e}"),
                }
            }
        }
    }
}

/// The rib of [`drawn`] over the first half of its length. Over the other half its wall curves away from where the
/// round ends, about an axis along the round. With it the floor, the round and the flat half of the wall.
fn half_curved() -> (Brep, [FaceId; 3]) {
    let p = Point2::new;
    let round = || off_by(0.0, Ridge::Wall);
    let (flat, _) = drawn(round());
    let corners = [
        p(0.0, 20.0),
        p(0.0, 0.0),
        p(70.0, 0.0),
        p(70.0, 20.0),
        p(38.0, 20.0),
        p(38.0, 32.0),
        p(36.0, 32.0),
        p(36.0, 28.0),
    ];
    let mut segments = vec![Segment::line(round().end(), corners[0])];
    segments.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    let (centre, up) = (p(36.0, 22.0), round().start());
    segments.push(Segment::arc(centre, corners[7], up, Sense::Forward));
    segments.push(round());
    let region = Region::new(segments, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(LONG), mm(2.0 * LONG));
    let curved =
        scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    let b = with_cx(|cx| boolean(&flat, &curved.body, BooleanOp::Union, cx));
    let b = b.unwrap().body;
    let find = |x: f64, y: f64, curved: bool| {
        let mut on = b.faces().filter(|f| {
            let flat = !matches!(f.surface(), Surface::Cylinder(_));
            flat != curved
                && f.uses().any(|u| {
                    let m = u.edge().middle().unwrap();
                    (m.x - x).abs() < 1e-6 && (m.y - y).abs() < 1e-6 && m.z < LONG + 1.0
                })
        });
        let found = on.next().unwrap().id();
        assert!(on.next().is_none());
        found
    };
    // The two edges the round runs along: the floor beside the one, the flat half of the wall beside the other.
    let named = [
        find(28.0, 20.0, false),
        find(28.0, 20.0, true),
        find(30.0, 22.0, false),
    ];
    (b, named)
}

/// A round may rest on more than one wall along its length, and each of them stays. Here the second curves
/// away from the first, and no one translation leaves both and the round between: the move is refused, and the
/// curved wall is not taken along with the round.
#[test]
fn a_second_wall_along_the_round_is_not_taken_along() {
    let (b, [floor, round, wall]) = half_curved();
    for (f, t) in [
        (floor, Vec2::new(0.0, 1.0)),
        (floor, Vec2::new(0.0, -1.0)),
        (wall, Vec2::new(-1.0, 0.0)),
        (wall, Vec2::new(1.0, 0.0)),
    ] {
        match mv(&b, f, t) {
            Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend { faces }))) => {
                assert_eq!(faces, [round]);
            }
            other => panic!("{f:?} by {t:?}: {:?}", other.map(|d| vol(&d.body))),
        }
    }
}

/// The floor and the wall moved together, askew: the round between them goes with both, and the one is not
/// held in place for the other.
#[test]
fn a_round_between_two_faces_moved_goes_with_both() {
    let was = rib((8.0, 12.0), 0.0, [2.0, 0.0]);
    let (b, sides) = was.solid();
    for (x, y) in [(-1.0, 1.0), (1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
        let by = Motion::Translate(Vec3::new(x, y, 0.0));
        let done = with_cx(|cx| move_faces(&b, &[sides[5], sides[6]], by, cx)).unwrap();
        let to = was.moved(5, Vec2::new(x, 0.0)).moved(6, Vec2::new(0.0, y));
        let want = to.volume();
        assert!(
            right(&done.body, want),
            "{x} {y}: {} not {want}",
            vol(&done.body)
        );
    }
}

/// A foot that is no arc but a spline: whether it is tangent is read to the fit of a net only, so it is
/// refused by name, tangent or a hair off, and never carried or left behind.
#[test]
fn a_spline_at_the_foot_is_refused_and_not_carried() {
    let p = Point2::new;
    let k = 1.1;
    for off in [0.0, 5.0e-5] {
        let [a, b, c, d] = [
            p(30.0, 22.0),
            p(30.0, 22.0 - k),
            p(30.0 - k, 20.0 + off),
            p(28.0, 20.0),
        ];
        // The cubic of the four, raised a degree.
        let mix = |a: Point2, b: Point2, s: f64| a + (b - a) * s;
        let ends = [a, mix(a, b, 0.75), mix(b, c, 0.5), mix(c, d, 0.25), d];
        let (b, [floor, round, wall]) = drawn(Segment::bezier(&ends).unwrap());
        for (f, t) in [
            (floor, Vec2::new(0.0, 1.0)),
            (floor, Vec2::new(0.0, -1.0)),
            (wall, Vec2::new(-1.0, 0.0)),
            (wall, Vec2::new(1.0, 0.0)),
        ] {
            match mv(&b, f, t) {
                Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend {
                    faces,
                }))) => assert_eq!(faces, [round]),
                other => panic!("{off:e} {f:?} by {t:?}: {:?}", other.map(|d| vol(&d.body))),
            }
        }
    }
}

/// The work of a move with its round is one sum on one budget, the reading, what was only asked and both moves
/// of a body whose nets stay nets: told by the report where it is made, by the scratch where it is
/// not, and never under a grant short of it.
#[test]
fn the_reading_and_the_move_share_one_budget() {
    let (b, sides) = rib((8.0, 12.0), 0.0, [2.0, 2.0]).solid();
    let nets = sides
        .iter()
        .fold(b.clone(), |b, &f| with_nurbs_image(&b, f));
    let d = doc();
    let (stop, trace) = (Stop::new(), scx_brep::op::NoTrace);
    let run = |b: &Brep, f: FaceId, t: Vec2, kept: bool, grant: u64| {
        let settings = scx_brep::op::Settings::new()
            .with_geometry_promotion_disabled(kept)
            .with_budget(grant);
        let mut scratch = scx_brep::op::Scratch::new();
        let mut cx = scx_brep::op::Cx::new(&d, &settings, &mut scratch, &stop, &trace);
        let by = Motion::Translate(Vec3::new(t.x, t.y, 0.0));
        let made = move_faces(b, &[f], by, &mut cx);
        (made, scratch.unreported())
    };
    let all = u64::MAX;
    for (body, kept) in [(&b, false), (&nets, false), (&nets, true)] {
        for (side, t) in [
            (5, Vec2::new(-1.0, 0.0)),
            (5, Vec2::new(1.0, 0.0)),
            (6, Vec2::new(0.0, 1.0)),
            (6, Vec2::new(0.0, -1.0)),
        ] {
            let (made, lost) = run(body, sides[side], t, kept, all);
            let work = made.unwrap().report.work;
            assert_eq!(lost, 0);
            let (made, _) = run(body, sides[side], t, kept, work);
            assert_eq!(made.unwrap().report.work, work);
            for grant in [
                0,
                1,
                work / 8,
                work / 4,
                work / 2,
                work - work / 4,
                work - 1,
            ] {
                let (made, lost) = run(body, sides[side], t, kept, grant);
                let e = made.map(|d| d.report.work).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}: {e:?}");
                assert!(grant == 0 || lost > 0, "{grant} of {work}");
            }
        }
        // A round used up on the way is refused with what it cost told.
        let (made, lost) = run(body, sides[5], Vec2::new(-29.0, 0.0), kept, all);
        assert!(matches!(made, Err(LocalError::Refused(_))));
        assert!(lost > 0);
    }
}

/// The refusal of a floor moved `part` of the way to a ledge at this height: level with it the wall between closes; past
/// a lower one the floor passes its end, past a higher one the wall's edge is gone.
fn named(e: &LocalRefusal, ledge: f64, part: f64) -> bool {
    match e {
        LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { cause, .. }) => match cause {
            GapCause::FaceCloses { .. } => part == 1.0,
            GapCause::EdgeVanishes { .. } => part > 1.0 && ledge > 20.0,
            _ => false,
        },
        LocalRefusal::Move(MoveRefusal::PassesEnd { .. }) => part > 1.0 && ledge < 20.0,
        _ => false,
    }
}

/// A floor with the rib's round at one end and, at the other, a wall to a ledge lower or higher than it. Moved past
/// the ledge the floor would pass that whole wall (row PF11257). Short of the ledge the round goes along, and the body
/// gains the floor's own strip. Level with the ledge or past it the move is refused by name, never given with the round
/// left behind (row PF11879 is to build it). On planes and with nets.
#[test]
fn a_floor_takes_its_round_along_up_to_a_ledge_and_is_refused_from_there_on() {
    let p = Point2::new;
    let (mut good, mut refused, mut bad) = (0, 0, Vec::new());
    for ledge in [12.0, 24.0] {
        let was = Profile(vec![
            (p(-20.0, 0.0), 0.0),
            (p(70.0, 0.0), 0.0),
            (p(70.0, 20.0), 0.0),
            (p(38.0, 20.0), 0.0),
            (p(38.0, 32.0), 0.0),
            (p(30.0, 32.0), 0.0),
            (p(30.0, 20.0), 2.0),
            (p(0.0, 20.0), 0.0),
            (p(0.0, ledge), 0.0),
            (p(-20.0, ledge), 0.0),
        ]);
        let (b, sides) = was.solid();
        let to = ledge - 20.0;
        for (nets, on) in [&sides[..0], &sides[6..7], &sides[7..8], &sides[..]]
            .iter()
            .zip(["planes", "floor", "wall", "all"])
        {
            let twin = nets.iter().fold(b.clone(), |b, &f| with_nurbs_image(&b, f));
            for part in [
                -0.25,
                0.25,
                0.75,
                1.0 - 1e-4,
                1.0,
                1.0 + 1e-4,
                1.25,
                1.5,
                2.0,
            ] {
                let d = to * part;
                let want = was.volume() + 30.0 * LONG * d;
                match mv(&twin, sides[6], Vec2::new(0.0, d)) {
                    Ok(done) if part < 1.0 && right(&done.body, want) => good += 1,
                    Err(LocalError::Refused(e)) if named(&e, ledge, part) => refused += 1,
                    Ok(done) => bad.push(format!(
                        "{on}, ledge {ledge} by {d}: {} for {want}",
                        vol(&done.body)
                    )),
                    Err(e) => bad.push(format!("{on}, ledge {ledge} by {d}: {e:?}")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert_eq!((good, refused), (32, 40));
}
