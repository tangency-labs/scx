// Written for solidcorex. Apache-2.0.
//! A flat face pushed past the end of the face beside it runs on, and says so (row `PF10599`, Brett's
//! D188): a steep slope over the top of the step beside it, and the slanted end of a chamfer or of a
//! step out past the side of the block. Each as a solid and as a pocket, by both ways of asking.
//! The volumes are worked out by hand from the planes.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{Motion, PastEnd};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces, offset_faces_with};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The box between two corners.
fn between(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(mm);
    scx_make::block(&at, size, cx).unwrap().body
}

/// The half space on the side `n` of the plane through `p`, as a large box.
fn half(p: Point3, n: Vec3, cx: &mut Cx<'_>) -> Brep {
    let along = if n.x.abs() < 0.9 * n.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    let f = Frame::new(p, n, along.cross(n)).unwrap();
    let o = f.origin() - f.x().as_vec() * 100.0 - f.y().as_vec() * 100.0;
    let f = Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap();
    scx_make::block(&f, [mm(200.0); 3], cx).unwrap().body
}

fn of(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, op, cx).unwrap().body
}

/// A body, the plane of its face to push and the way the push goes, and the normal of the face it
/// passes the end of.
struct Case {
    solid: Brep,
    /// A box round it, open at the side of the pushed face: less the solid, the pocket.
    round: Brep,
    at: Point3,
    out: Vec3,
    way: Vec3,
    passes: Vec3,
}

/// A plate 40 by 40 by 20, x and y from -20, cut down to `z = rise y + low` over x > 0.
fn slope(rise: f64, low: f64) -> Case {
    with_cx(Proofs::Prove, |cx| {
        let (at, out) = (Point3::new(0.0, 0.0, low), Vec3::new(0.0, -rise, 1.0));
        let plate = between([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0], cx);
        let part = between([0.0, -30.0, -30.0], [30.0, 30.0, 100.0], cx);
        let off = half(at, out, cx);
        let off = of(&part, &off, BooleanOp::Intersect, cx);
        Case {
            solid: of(&plate, &off, BooleanOp::Subtract, cx),
            round: between([-23.0, -23.0, 0.0], [23.0, 23.0, 90.0], cx),
            at,
            out,
            way: Vec3::Z,
            passes: Vec3::Z,
        }
    })
}

/// A block with x -20 to 0, y -20 to 0 and z 0 to 17, and along its lower edge at x = 0 a step 5 deep
/// and 3 high or, `leans`, a chamfer over those legs, which ends on the plane `y = x / 2 + 1`.
fn end(leans: bool) -> Case {
    with_cx(Proofs::Prove, |cx| {
        let (at, out) = (Point3::new(0.0, 1.0, 0.0), Vec3::new(0.5, -1.0, 0.0));
        let block = between([-20.0, -20.0, 0.0], [0.0, 0.0, 17.0], cx);
        let room = between([-5.0, -25.0, -1.0], [1.0, 15.0, 7.0], cx);
        let over = Vec3::new(if leans { 0.6 } else { 0.0 }, 0.0, -1.0);
        let roof = half(Point3::new(0.0, 0.0, 3.0), over, cx);
        let short = half(at, out, cx);
        let room = of(&room, &roof, BooleanOp::Intersect, cx);
        let room = of(&room, &short, BooleanOp::Intersect, cx);
        Case {
            solid: of(&block, &room, BooleanOp::Subtract, cx),
            round: between([-23.0, -23.0, -4.0], [7.0, 6.0, 17.0], cx),
            at,
            out,
            way: -Vec3::Y,
            passes: Vec3::X,
        }
    })
}

/// The volume of a clean solid.
fn clean_volume(body: &Brep, what: &str) -> f64 {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(
        check.is_clean() && check.class == Class::Solid,
        "{what}: {check:?}"
    );
    let made = volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    made.unwrap().value
}

/// The one face on the plane through `at` that faces `out`.
fn facing(body: &Brep, at: Option<Point3>, out: Vec3) -> FaceId {
    let n = out * (1.0 / out.length());
    let mut on = body.faces().filter(|f| {
        f.outward_flat().is_some_and(|(o, m)| {
            (m - n).length() < 1e-9 && at.is_none_or(|p| (o - p).dot(n).abs() < 1e-9)
        })
    });
    let face = on.next().unwrap().id();
    assert!(on.next().is_none());
    face
}

/// The moved faces that ran on, each with the face it ran on past.
fn ran_on(warnings: &[Warning]) -> Vec<(FaceId, FaceId)> {
    let pair = |w: &Warning| match (w.entity, &w.kind) {
        (Entity::Face(f), WarningKind::EndRunsOn { beside }) => Some((f, *beside)),
        // Where the end stopped there this is the word for it, in place of the other.
        (Entity::Face(f), WarningKind::StoppedAtEnd { past, .. }) => Some((f, *past)),
        _ => None,
    };
    warnings.iter().filter_map(pair).collect()
}

/// The two ways of asking.
const WAYS: [&str; 2] = ["move", "offset"];

/// `body` with `end` moved by `by`, by the direct move or by the face offset.
fn pushed(body: &Brep, end: FaceId, by: Vec3, proofs: Proofs, way: &str) -> (Brep, Vec<Warning>) {
    pushed_past(PastEnd::default(), body, (end, by), proofs, way)
}

fn pushed_past(
    past: PastEnd,
    body: &Brep,
    (end, by): (FaceId, Vec3),
    proofs: Proofs,
    way: &str,
) -> (Brep, Vec<Warning>) {
    let (_, n) = body.face(end).unwrap().outward_flat().unwrap();
    with_cx(proofs, |cx| {
        if way == "move" {
            let moved =
                direct::move_faces_with(body, &[end], Motion::Translate(by), past, cx).unwrap();
            (moved.body, moved.report.warnings)
        } else {
            let offset =
                offset_faces_with(body, &[(end, mm(by.dot(n)))], Join::Extend, past, cx).unwrap();
            (offset.body, offset.report.warnings)
        }
    })
}

/// Pushes `case` by each distance and holds the solid's gain, and the pocket's loss, to the volume beside
/// it, with a warning where a lip stands out.
fn holds(name: &str, case: &Case, pushes: &[(f64, f64, bool)]) {
    let pocket = with_cx(Proofs::Prove, |cx| {
        of(&case.round, &case.solid, BooleanOp::Subtract, cx)
    });
    for (body, sign) in [(&case.solid, 1.0), (&pocket, -1.0)] {
        let end = facing(body, Some(case.at), case.out * sign);
        // The tray's own outer side faces as the block's does; the passed one goes through the origin
        // of the picture, or the plate's top.
        let top = if case.passes.z > 0.0 { 20.0 } else { 0.0 };
        let passed = facing(body, Some(Point3::new(0.0, 0.0, top)), case.passes * sign);
        let before = clean_volume(body, name);
        for &(by, gain, lip) in pushes {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for way in WAYS {
                    let (made, warnings) = pushed(body, end, case.way * by, proofs, way);
                    let what = format!("{name} by {by}, {way}, {proofs:?}, side {sign}");
                    let has = clean_volume(&made, &what) - before;
                    assert!((has - gain * sign).abs() < 1e-8 * before, "{what}: {has}");
                    let want = if lip { vec![(end, passed)] } else { vec![] };
                    assert_eq!(ran_on(&warnings), want, "{what}");
                }
            }
        }
    }
}

/// `z = 1.5 y - 11` meets the bottom at y 22/3 and the top at 62/3, past the plate. Up 8 it goes from y 2 to
/// 46/3 at the top and on to z 27: `20 (27^2 - 19^2) / 3` more, of which `20 * 7^2 / 3` is the lip.
#[test]
fn a_steep_slope_runs_on_over_the_top_beside_it() {
    let gain = 20.0 * (27.0 * 27.0 - 19.0 * 19.0) / 3.0;
    let short = 20.0 * (19.5 * 19.5 - 19.0 * 19.0) / 3.0;
    holds(
        "slope",
        &slope(1.5, -11.0),
        &[(0.5, short, false), (8.0, gain, true)],
    );
}

/// The end's line `y = x / 2 + 1` leaves the block at x -2. Pushed 3 along -y it goes on past the
/// corner at x 0, out to x 4: 3 by 4 by 1/2 of 2 is the lip, 12, beside 42 in the step.
#[test]
fn the_end_of_a_step_runs_on_past_the_side() {
    holds(
        "step",
        &end(false),
        &[(0.5, 5.25, false), (3.0, 54.0, true)],
    );
}

/// The same end under a chamfer 3 high at x 0, whose slope goes on: the lip is the integral of
/// `(2 - x / 2) (3 + 0.6 x)` from 0 to 4, 15.2, beside 19.9 in the chamfer.
#[test]
fn the_end_of_a_chamfer_runs_on_past_the_side() {
    holds(
        "chamfer",
        &end(true),
        &[(0.5, 1.85, false), (3.0, 35.1, true)],
    );
}

/// `z = 0.3 y + 13` starts under the top at 20 along the whole wall between them, from 7 to 19. Up 2 it is
/// past the top at one end of the wall, and says so. Up 14 it is past it all along: it has climbed the
/// step, nothing is left standing beside it, and there is nothing to say.
#[test]
fn a_slope_that_climbs_the_whole_step_says_nothing() {
    let body = slope(0.3, 13.0).solid;
    let end = facing(&body, None, Vec3::new(0.0, -0.3, 1.0));
    let top = facing(&body, None, Vec3::Z);
    let (_, n) = body.face(end).unwrap().outward_flat().unwrap();
    let before = clean_volume(&body, "slope");
    for (up, lip) in [(2.0, true), (14.0, false)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("up {up}, {proofs:?}");
            let made = with_cx(proofs, |cx| {
                offset_faces(&body, &[(end, mm(up * n.z))], Join::Extend, cx).unwrap()
            });
            let has = clean_volume(&made.body, &what) - before;
            assert!((has - 800.0 * up).abs() < 1e-8 * before, "{what}: {has}");
            let want = if lip { vec![(end, top)] } else { vec![] };
            assert_eq!(ran_on(&made.report.warnings), want, "{what}");
        }
    }
}

/// Pushes the face `end` of `body` by each of `ways`, in both modes: each gains `gain`, and names
/// `beside` alone as passed, or nothing.
fn gains(
    past: PastEnd,
    what: &str,
    body: &Brep,
    ways: &[&str],
    (end, by): (FaceId, Vec3),
    gain: f64,
    beside: Option<FaceId>,
) {
    let before = clean_volume(body, what);
    let want: Vec<_> = beside.map(|b| (end, b)).into_iter().collect();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for way in ways {
            let (made, warnings) = pushed_past(past, body, (end, by), proofs, way);
            let has = clean_volume(&made, what) - before;
            assert!(
                (has - gain).abs() < 1e-10 * before,
                "{what}, {way}: {has} for {gain}"
            );
            assert_eq!(ran_on(&warnings), want, "{what}, {way}, {proofs:?}");
            let unread = |w: &Warning| w.kind == WarningKind::EndRunsOnUnread;
            assert!(
                beside.is_some() || !warnings.iter().any(unread),
                "{what}, {way}, {proofs:?}: {warnings:?}"
            );
        }
    }
}

/// The slope `z = 1.5 y + low` ends at y 20. It comes up to `z = 1.5 y - 3` from short of the corner with the
/// top (low -11) and from a little past it (-9.9): each time the lip is new or larger, and is said. As a
/// solid and as the stock above it. That one, from past the corner, is built by the face offset alone, and from
/// exactly at the corner every way refuses by name (row `PF10869`).
#[test]
fn a_lip_is_said_wherever_the_slope_started() {
    // 20 / 3 (z^2 at y 20 less the same before), from z = 0 up.
    let under = |low: f64| 20.0 * (30.0 + low) * (30.0 + low) / 3.0;
    for low in [-11.0, -9.9] {
        let mut case = slope(1.5, low);
        if low > -10.0 {
            // The lip it starts with, on the slope's plane.
            case.solid = with_cx(Proofs::Prove, |cx| {
                let lip = between([0.0, 15.0, 10.0], [20.0, 20.0, 25.0], cx);
                let under = half(case.at, -case.out, cx);
                let lip = of(&lip, &under, BooleanOp::Intersect, cx);
                of(&case.solid, &lip, BooleanOp::Union, cx)
            });
        }
        let up = -3.0 - low;
        let gain = under(-3.0) - under(low);
        let pocket = with_cx(Proofs::Prove, |cx| {
            of(&case.round, &case.solid, BooleanOp::Subtract, cx)
        });
        for (body, sign) in [(&case.solid, 1.0), (&pocket, -1.0)] {
            let what = format!("low {low}, side {sign}");
            let end = facing(body, Some(case.at), case.out * sign);
            let top = facing(body, Some(Point3::new(0.0, 0.0, 20.0)), Vec3::Z * sign);
            let ways = if low > -10.0 && sign < 0.0 {
                &WAYS[1..]
            } else {
                &WAYS[..]
            };
            gains(
                PastEnd::Stop,
                &what,
                body,
                ways,
                (end, Vec3::Z * up),
                gain * sign,
                Some(top),
            );
        }
    }
}

/// The end of a step on `y = s x + 0.1 z + start`, 0.5 deep and 0.3 high, beside the lower corner of the block's side,
/// at x 0. Pushed to -0.01 it leaves by the step's mouth there, under the roof's corner at z 0.3, which it does
/// not come to. The lip is the corner `s x + z / 10 < 0.01` of the octant y < 0, `0.01 / s * 0.1 * 0.01 / 6`,
/// whatever the slope is. Started 0.005 short or past, it is said as well; from exactly there also as a
/// pocket, the block less this one cut from a larger box.
#[test]
fn a_lip_under_the_corner_is_said() {
    for (s, start) in [
        (0.5, 0.005),
        (0.5, 0.0),
        (0.5, -0.005),
        (0.05, 0.0),
        (0.58, 0.0),
        (0.581, 0.0),
        (3.0, 0.0),
    ] {
        let lip = |d: f64| d / s * 10.0 * d * d / 6.0;
        let (at, out) = (Point3::new(0.0, start, 0.0), Vec3::new(s, -1.0, 0.1));
        let (solid, pocket) = with_cx(Proofs::Prove, |cx| {
            let block = between([-20.0, -20.0, 0.0], [0.0, 0.0, 17.0], cx);
            let room = between([-0.5, -25.0, -1.0], [1.0, 15.0, 0.3], cx);
            let short = half(at, out, cx);
            let room = of(&room, &short, BooleanOp::Intersect, cx);
            let mut body = of(&block, &room, BooleanOp::Subtract, cx);
            if start < 0.0 {
                // The start past the corner: the lip there, on the same plane.
                let lip = between([-0.1, -1.0, 0.0], [1.0, 0.0, 0.2], cx);
                let end = half(at, -out, cx);
                let lip = of(&lip, &end, BooleanOp::Intersect, cx);
                body = of(&body, &lip, BooleanOp::Union, cx);
            }
            let round = between([-23.0, -23.0, -4.0], [7.0, 6.0, 17.0], cx);
            let pocket = of(&round, &body, BooleanOp::Subtract, cx);
            (body, pocket)
        });
        // The step's own part: over -0.5 < x < 0, 0 < z < 0.3, how much of `-20 < y < 0` the end takes.
        let taken = |e: f64| {
            let n = 60_000;
            let across = |x: f64| {
                // The height over which the end is within the block, s x + z / 10 + e < 0.
                let z = ((-e - s * x) * 10.0).clamp(0.0, 0.3);
                (-e - s * x) * z - z * z / 20.0
            };
            let sum: f64 = (0..n)
                .map(|i| across(-0.5 + 0.5 * (f64::from(i) + 0.5) / f64::from(n)))
                .sum();
            sum * 0.5 / f64::from(n)
        };
        let was = if start < 0.0 { lip(-start) } else { 0.0 };
        let gain = taken(-0.01) - taken(start) + lip(0.01) - was;
        let by = -Vec3::Y * (0.01 + start);
        for (body, sign) in [(&solid, 1.0), (&pocket, -1.0)] {
            if sign < 0.0 && start != 0.0 {
                continue;
            }
            let end = facing(body, Some(at), out * sign);
            let side = facing(body, Some(Point3::ORIGIN), Vec3::X * sign);
            let what = format!("s {s}, start {start}, side {sign}");
            gains(
                PastEnd::Stop,
                &what,
                body,
                &WAYS,
                (end, by),
                gain * sign,
                Some(side),
            );
        }
    }
}

/// The same step end under a round side, a cylinder of radius 25 through the block's corner. How the end's corner
/// goes along its rim is not read. The lip stands past the block's side, and that it was not told is said.
#[test]
fn a_lip_under_a_round_side_is_said_to_be_unread() {
    let (at, out) = (Point3::ORIGIN, Vec3::new(0.5, -1.0, 0.1));
    let body = with_cx(Proofs::Prove, |cx| {
        let block = between([-20.0, -20.0, 0.0], [0.0, 0.0, 17.0], cx);
        let axis = Frame::new(
            Point3::new(0.0, -25.0, -3.0),
            Vec3::Z,
            Vec3::new(0.3, -1.0, 0.0),
        );
        let round = scx_make::cylinder(&axis.unwrap(), mm(25.0), mm(30.0), cx);
        let block = of(&block, &round.unwrap().body, BooleanOp::Intersect, cx);
        let room = between([-0.5, -25.0, -1.0], [1.0, 15.0, 0.3], cx);
        let short = half(at, out, cx);
        let room = of(&room, &short, BooleanOp::Intersect, cx);
        of(&block, &room, BooleanOp::Subtract, cx)
    });
    let end = facing(&body, Some(at), out);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (made, warnings) = pushed(&body, end, -Vec3::Y * 0.01, proofs, "offset");
        clean_volume(&made, "round");
        assert_eq!(ran_on(&warnings), vec![]);
        let unread =
            |w: &Warning| w.kind == WarningKind::EndRunsOnUnread && w.entity == Entity::Face(end);
        assert!(warnings.iter().any(unread), "{warnings:?}");
    }
}

/// A step's end that already stands 2 out past the block's side, cut off there: moved on along that cut the lip
/// is as far out as before, and nothing is said. The lip is 2 wide and 3 high, and so is the step's 5.
#[test]
fn a_lip_that_is_only_carried_along_is_not_said() {
    let (at, out) = (Point3::new(0.0, -5.0, 0.0), Vec3::new(0.5, -1.0, 0.0));
    let body = with_cx(Proofs::Prove, |cx| {
        let block = between([-20.0, -20.0, 0.0], [0.0, 0.0, 17.0], cx);
        let room = between([-5.0, -25.0, -1.0], [1.0, 15.0, 3.0], cx);
        let short = half(at, out, cx);
        let room = of(&room, &short, BooleanOp::Intersect, cx);
        let body = of(&block, &room, BooleanOp::Subtract, cx);
        let lip = between([-1.0, -15.0, 0.0], [2.0, 0.0, 3.0], cx);
        let end = half(at, -out, cx);
        let lip = of(&lip, &end, BooleanOp::Intersect, cx);
        of(&body, &lip, BooleanOp::Union, cx)
    });
    let end = facing(&body, Some(at), out);
    gains(
        PastEnd::Stop,
        "carried along",
        &body,
        &WAYS,
        (end, -Vec3::Y * 3.0),
        3.0 * 7.0 * 3.0,
        None,
    );
}

/// `body`, a polyhedron whose faces have one outline each, made again with its faces in their order or in
/// the opposite one.
fn numbered(body: &Brep, back: bool) -> Brep {
    mapped(body, back, |p| p)
}

/// [`numbered`], with every corner moved by `to`, which keeps the faces flat.
fn mapped(body: &Brep, back: bool, to: impl Fn(Point3) -> Point3) -> Brep {
    let at: Vec<_> = body.vertices().collect();
    let points: Vec<Point3> = at.iter().map(|v| v.point()).collect();
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for f in body.faces() {
        assert_eq!(f.loops().count(), 1);
        let mut ring: Vec<usize> = f
            .uses()
            .map(|u| at.iter().position(|v| v.id() == u.start().id()).unwrap())
            .collect();
        // Counter-clockwise about the outward normal.
        let (_, n) = f.outward_flat().unwrap();
        let area = (0..ring.len()).fold(Vec3::ZERO, |a, i| {
            let (p, q) = (points[ring[i]], points[ring[(i + 1) % ring.len()]]);
            a + p.to_vec().cross(q.to_vec())
        });
        if area.dot(n) < 0.0 {
            ring.reverse();
        }
        rings.push(ring);
    }
    if back {
        rings.reverse();
    }
    let points: Vec<Point3> = points.into_iter().map(to).collect();
    with_cx(Proofs::Prove, |cx| {
        scx_make::polyhedron(&points, &rings, cx).unwrap().body
    })
}

/// A plate cut down to `z = 15 - x / 2` in its corner x > 0, y < 10. The slope's upper end is level with the
/// edge of the wall at x 0, and leans to that of the wall at y 10; both hold it at their corner. Up 8 it has
/// used up the wall at x 0 whole, and stops flush with the top as far as x 6: 8 over 20 by 30, less
/// `6 * 3 / 2` by 30, in a feature saved before a move stopped at the end. A new one goes where it is sent, 8 over
/// 20 by 30, and stands over the top there, which is said. For the saved one nothing is said, whichever of the two walls has the smaller id, as a
/// solid and as the stock above it.
#[test]
fn of_two_walls_at_a_corner_the_ids_do_not_decide() {
    let (at, out) = (Point3::new(0.0, 0.0, 15.0), Vec3::new(0.5, 0.0, 1.0));
    let (solid, above) = with_cx(Proofs::Prove, |cx| {
        let plate = between([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0], cx);
        let part = between([0.0, -30.0, -30.0], [30.0, 10.0, 100.0], cx);
        let off = half(at, out, cx);
        let off = of(&part, &off, BooleanOp::Intersect, cx);
        let solid = of(&plate, &off, BooleanOp::Subtract, cx);
        let all = between([-20.0, -20.0, 0.0], [20.0, 20.0, 60.0], cx);
        let above = of(&all, &solid, BooleanOp::Subtract, cx);
        (solid, above)
    });
    for (body, sign) in [(&solid, 1.0), (&above, -1.0)] {
        let mut first = Vec::new();
        for back in [false, true] {
            let body = numbered(body, back);
            let end = facing(&body, Some(at), out * sign);
            let level = facing(&body, Some(Point3::ORIGIN), Vec3::X * sign);
            let leaning = facing(&body, Some(Point3::new(0.0, 10.0, 0.0)), -Vec3::Y * sign);
            first.push(level < leaning);
            let what = format!("back {back}, side {sign}");
            let by = (end, Vec3::Z * 8.0);
            gains(
                PastEnd::AsBefore,
                &what,
                &body,
                &WAYS,
                by,
                4530.0 * sign,
                None,
            );
            let top = facing(&body, Some(Point3::new(0.0, 0.0, 20.0)), Vec3::Z * sign);
            gains(
                PastEnd::Stop,
                &what,
                &body,
                &WAYS,
                by,
                4800.0 * sign,
                Some(top),
            );
        }
        assert_ne!(first[0], first[1]);
    }
}

/// `z = 3 + x / 2 + t y` starts under the top at 20, beside the riser at x 0. Up 10 its far edge stands at 23, over
/// the top, and at the riser it is still 5 or more under it: a tread that has gone the way it was sent, past
/// the end of nothing, whether it is level along the riser or not. The same where the riser leans out
/// from z 16 up, by 1 at the top, and where a pillar 3 by 2 by 18 stands at the middle of it, so that the tread
/// has two edges with the riser.
#[test]
fn a_tread_that_rises_over_the_next_step_says_nothing() {
    for (t, beside) in [
        (0.0, ""),
        (1.9e-6, ""),
        (2e-6, ""),
        (1e-3, ""),
        (-1e-3, ""),
        (0.1, ""),
        (0.0, "leans"),
        (1e-3, "leans"),
        (0.0, "pillar"),
        (1e-3, "pillar"),
        (-1e-3, "pillar"),
    ] {
        let (at, out) = (Point3::new(0.0, 0.0, 3.0), Vec3::new(-0.5, -t, 1.0));
        let body = with_cx(Proofs::Prove, |cx| {
            let plate = between([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0], cx);
            let part = between([0.0, -30.0, -30.0], [30.0, 30.0, 100.0], cx);
            let off = half(at, out, cx);
            let off = of(&part, &off, BooleanOp::Intersect, cx);
            let body = of(&plate, &off, BooleanOp::Subtract, cx);
            if beside.is_empty() {
                return body;
            }
            if beside == "pillar" {
                let pillar = between([-1.0, -1.0, 0.0], [3.0, 1.0, 18.0], cx);
                return of(&body, &pillar, BooleanOp::Union, cx);
            }
            // The riser leans out over the tread from (0, 16) to (1, 20).
            let edge = between([-10.0, -20.0, 16.0], [5.0, 20.0, 20.0], cx);
            let over = half(Point3::new(0.0, 0.0, 16.0), Vec3::new(-4.0, 0.0, 1.0), cx);
            let edge = of(&edge, &over, BooleanOp::Intersect, cx);
            of(&body, &edge, BooleanOp::Union, cx)
        });
        let end = facing(&body, Some(at), out);
        let what = format!("tread {t}, {beside}");
        let gain = if beside == "pillar" { 7940.0 } else { 8000.0 };
        gains(
            PastEnd::Stop,
            &what,
            &body,
            &WAYS,
            (end, Vec3::Z * 10.0),
            gain,
            None,
        );
    }
}

/// The lip of `a_lip_under_the_corner_is_said` at s 1/2 with all of the part drawn out along y by k, so that the
/// roof's edge at the side is all but level with the end: 0.02 by 0.1 by k / 100, `k / 300000`, of `1.44e-3 k`.
#[test]
fn a_lip_on_a_notch_drawn_out_is_said() {
    for k in [1e6, 1.5e6, 2e6] {
        let (at, out) = (Point3::ORIGIN, Vec3::new(0.5, -1.0, 0.1));
        let body = with_cx(Proofs::Prove, |cx| {
            let block = between([-20.0, -20.0, 0.0], [0.0, 0.0, 17.0], cx);
            let room = between([-0.5, -25.0, -1.0], [1.0, 15.0, 0.3], cx);
            let short = half(at, out, cx);
            let room = of(&room, &short, BooleanOp::Intersect, cx);
            of(&block, &room, BooleanOp::Subtract, cx)
        });
        let body = mapped(&body, false, |p| Point3::new(p.x, (k * p.y).max(-1e6), p.z));
        let end = facing(&body, Some(at), Vec3::new(0.5, -1.0 / k, 0.1));
        let side = facing(&body, Some(Point3::ORIGIN), Vec3::X);
        let by = -Vec3::Y * (0.01 * k);
        let what = format!("drawn out by {k}");
        gains(
            PastEnd::Stop,
            &what,
            &body,
            &WAYS,
            (end, by),
            1.44e-3 * k,
            Some(side),
        );
    }
}

/// A pocket 10 wide at its floor, z 5, whose walls lean out by a quarter up to z 9 and by one from there to
/// the top at 20. The floor raised by 2 crosses the upper walls' planes, run on down, somewhere beside it. It
/// has passed the end of nothing. 20 long, it gains `20 (10 * 2 + 2 * 2 / 4)`.
#[test]
fn a_pocket_floor_between_walls_of_two_slopes_says_nothing() {
    let body = with_cx(Proofs::Prove, |cx| {
        let section = [
            [-5.0, 5.0],
            [5.0, 5.0],
            [6.0, 9.0],
            [17.0, 20.0],
            [17.0, 30.0],
            [-17.0, 30.0],
            [-17.0, 20.0],
            [-6.0, 9.0],
        ];
        let n = section.len();
        let ends = [10.0, -10.0].map(|y| section.map(|[x, z]| Point3::new(x, y, z)));
        let mut rings = vec![(0..n).rev().collect(), (n..2 * n).collect::<Vec<_>>()];
        rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
        let room = scx_make::polyhedron(&ends.concat(), &rings, cx)
            .unwrap()
            .body;
        let block = between([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0], cx);
        of(&block, &room, BooleanOp::Subtract, cx)
    });
    let floor = facing(&body, Some(Point3::new(0.0, 0.0, 5.0)), Vec3::Z);
    gains(
        PastEnd::Stop,
        "floor",
        &body,
        &WAYS,
        (floor, Vec3::Z * 2.0),
        420.0,
        None,
    );
}
