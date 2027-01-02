// Written for solidcorex. Apache-2.0.
//! The end of a notch that stands on the block's corner, where four faces meet, moved into the
//! block until nothing is left of the wedge behind it (row `PF10982`), and bevels a hair short of
//! closing (row `PF10972`). Every wanted volume is worked out by hand in the comments.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::in_plane as direct;
use crate::in_plane::offset_faces;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{hypot, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, PastEnd, offset_faces_with};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(at: Vec3, lo: [f64; 3], size: [f64; 3]) -> Brep {
    let o = Point3::new(lo[0], lo[1], lo[2]) + at;
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let made = with_cx(Proofs::Prove, |cx| {
        scx_make::block(&frame, size.map(mm), cx)
    });
    made.unwrap().body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The plane face square to `n` that runs `h` along it from the place `at`.
fn on(b: &Brep, at: Vec3, n: Vec3, h: f64) -> FaceId {
    let n = n / n.length();
    let is = |f: &scx_brep::Face<'_>| {
        let (o, m) = scx_local::flat_face(*f, 1e-6).unwrap();
        m.dot(n).abs() > 1.0 - 1e-12 && ((o.to_vec() - at).dot(n) - h).abs() < 1e-7
    };
    b.faces().find(is).unwrap().id()
}

/// The way that moves each of `faces` out by 1: square to their one, two or three planes.
fn way(b: &Brep, faces: &[FaceId]) -> Vec3 {
    let out = |&f: &FaceId| scx_local::flat_face(b.face(f).unwrap(), 1e-6).unwrap().1;
    match *faces.iter().map(out).collect::<Vec<_>>() {
        [n] => n,
        [n, m] => (n + m) / (1.0 + n.dot(m)),
        [n, m, k] => (m.cross(k) + k.cross(n) + n.cross(m)) / n.dot(m.cross(k)),
        _ => unreachable!(),
    }
}

/// The ways to ask for a move.
#[derive(Clone, Copy, Debug, PartialEq)]
enum By {
    Offset,
    Move,
    Translate,
}

/// What comes of a move: the volume, to `within`, and how many faces at least and at most.
#[derive(Clone, Copy)]
struct Want {
    volume: f64,
    within: f64,
    faces: [usize; 2],
    /// Whether the move goes on past where a face closes: what is gone is then told.
    past: bool,
}

/// `faces` moved out by `d` by `bys`, in both orders and both proof modes: a clean solid as `want`ed.
fn moves(b: &Brep, faces: &[FaceId], d: f64, want: Want, bys: &[By]) {
    let mut back = faces.to_vec();
    back.reverse();
    for ids in [faces.to_vec(), back] {
        for (proofs, by) in [Proofs::Prove, Proofs::Sample]
            .into_iter()
            .flat_map(|p| bys.iter().map(move |&by| (p, by)))
        {
            let name = format!("by {d}, {ids:?}, {proofs:?}, {by:?}");
            let moved = |motion| {
                with_cx(proofs, |cx| direct::move_faces(b, &ids, motion, cx))
                    .map(|m| (m.body, m.report.warnings))
            };
            let made = match by {
                By::Move => moved(Motion::Offset(mm(d))),
                By::Translate => moved(Motion::Translate(way(b, &ids) * d)),
                By::Offset => {
                    let asks: Vec<_> = ids.iter().map(|&f| (f, mm(d))).collect();
                    with_cx(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx))
                        .map(|m| (m.body, m.report.warnings))
                }
            };
            let (body, warnings) = made.unwrap_or_else(|e| panic!("{name}: {e}"));
            let checked = with_cx(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
            let clean = checked.is_clean() && checked.class == Class::Solid;
            assert!(clean, "{name}");
            let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
            let rel = RelAccuracy::new(1e-12).unwrap();
            let v = volume(&body, rel, &mut s, &mut n, &Stop::new()).unwrap();
            let off = v.value - want.volume;
            assert!(off.abs() < want.within, "{name}: {off:e}, {warnings:?}");
            let (count, [least, most]) = (body.faces().len(), want.faces);
            assert!(
                (least..=most).contains(&count),
                "{name}: {count}, {warnings:?}"
            );
            let gone = |k: &WarningKind| {
                matches!(
                    k,
                    WarningKind::FaceUsedUp { .. } | WarningKind::EndedShort { .. }
                )
            };
            let told = warnings.iter().any(|w| gone(&w.kind));
            assert!(told || !want.past, "{name}: {warnings:?}");
        }
    }
}

/// How far the end `y = 0.3 x - lean z` goes along y for a unit of its own way.
fn steep(lean: f64) -> f64 {
    hypot(hypot(1.0, 0.3), lean)
}

/// The block 20 x 20 x 17 below x 0 and y 0, with a step 0.5 wide and 0.3 high along its lower edge at x 0,
/// whose end is on the plane `y = 0.3 x - lean z`: that goes through the block's corner, and what stands
/// between it and the side at y 0 is a wedge.
fn stepped(at: Vec3, lean: f64) -> Brep {
    stepped_by(at, [0.3, -lean, 0.0])
}

/// [`stepped`], the end on the plane `y = a x + b z + c`.
fn stepped_by(at: Vec3, [a, b, c]: [f64; 3]) -> Brep {
    let end = |x: f64, z: f64| a * x + b * z + c;
    let (xs, zs) = ([-0.5, 1.0], [-1.0, 0.3]);
    let ring = [
        (xs[0], zs[0]),
        (xs[1], zs[0]),
        (xs[1], zs[1]),
        (xs[0], zs[1]),
    ];
    let mut pts: Vec<Point3> = Vec::new();
    pts.extend(ring.iter().map(|&(x, z)| Point3::new(x, -25.0, z) + at));
    pts.extend(ring.iter().map(|&(x, z)| Point3::new(x, end(x, z), z) + at));
    let mut rings = vec![vec![0, 1, 2, 3], vec![7, 6, 5, 4]];
    for i in 0..4 {
        let j = (i + 1) % 4;
        rings.push(vec![j, i, 4 + i, 4 + j]);
    }
    let tool = with_cx(Proofs::Prove, |cx| scx_make::polyhedron(&pts, &rings, cx));
    let whole = block(at, [-20.0, -20.0, 0.0], [20.0, 20.0, 17.0]);
    cut(&whole, &tool.unwrap().body)
}

/// `b` moved by `d` into the block, and its complement in a tray of 30 x 29 x 21 by as much out.
/// Short of the closing only by `offset_faces`: `move_faces` refuses the corner of four by name.
fn both_ways(b: &Brep, at: Vec3, faces: &[(Vec3, f64)], d: f64, want: Want) {
    let ids = |b: &Brep| -> Vec<FaceId> { faces.iter().map(|&(n, h)| on(b, at, n, h)).collect() };
    let bys = if want.faces[0] == 8 {
        &[By::Offset, By::Move, By::Translate][..]
    } else {
        &[By::Offset]
    };
    moves(b, &ids(b), -d, want, bys);
    let tray = cut(&block(at, [-23.0, -23.0, -4.0], [30.0, 29.0, 21.0]), b);
    // The tray's own six faces less the top, which the block's cuts through.
    let more = tray.faces().len() - b.faces().len();
    let around = Want {
        volume: 30.0 * 29.0 * 21.0 - want.volume,
        faces: want.faces.map(|n| n + more),
        ..want
    };
    moves(&tray, &ids(&tray), d, around, bys);
}

/// The end alone, with the step's roof, with its wall, and with both (rows `PF10982` and `PF11190`). The
/// end closes with the wedge, `t` thick at the wall and `t / 0.3` long: `0.15` less the `1.044` the end goes along y for each unit, and with
/// the wall going in as well `0.3` more for each. The step is then `0.3` high, or `d` more, and as
/// wide as the wall leaves it, all along the block but for the wedge.
#[test]
fn a_step_end_on_the_corner_closes_with_what_moves_beside_it() {
    let end = (Vec3::new(0.3, -1.0, 0.0), 0.0);
    let (roof, wall) = ((Vec3::Z, 0.3), (Vec3::X, -0.5));
    for (at, within) in [(Vec3::ZERO, 1e-8), (Vec3::new(1e5, -1e5, 1e5), 1e-5)] {
        let b = stepped(at, 0.0);
        let all = [
            vec![end],
            vec![end, roof],
            vec![end, wall],
            vec![end, roof, wall],
        ];
        for faces in all {
            let (up, wide) = (faces.contains(&roof), faces.contains(&wall));
            let closes = 0.15 / (steep(0.0) - if wide { 0.3 } else { 0.0 });
            for part in [0.5, 1.0 - 1e-6, 1.0, 1.0 + 1e-6, 1.1, 2.0] {
                let d = part * closes;
                let high = 0.3 + if up { d } else { 0.0 };
                let w = 0.5 + if wide { d } else { 0.0 };
                let t = (0.15 * (1.0 - part)).max(0.0);
                let want = 6800.0 - high * (20.0 * w - 0.5 * t * t / 0.3);
                // The wedge's own face goes with the end.
                let count = if part < 0.9 { 9 } else { 8 };
                let want = Want {
                    volume: want,
                    within,
                    faces: [count; 2],
                    past: part > 1.0 + 1e-3,
                };
                both_ways(&b, at, &faces, d, want);
            }
        }
    }
}

/// The end leaning over as well, `y = 0.3 x - 0.1 z` (row `PF11191`): it cuts the block's side at x 0 in a triangle that is
/// gone once the end has come 0.03 along y, long before the end closes at 0.18. With `s` gone
/// along y, past 0.03, the wedge is `(0.15 + 0.1 z - s)^2 / 0.6` in section at the height `z`, where that
/// is above nothing.
#[test]
fn a_leaning_step_end_leaves_the_side_it_stood_on() {
    let end = (Vec3::new(0.3, -1.0, -0.1), 0.0);
    let b = stepped(Vec3::ZERO, 0.1);
    for (s, count) in [
        (0.06, 9),
        (0.09, 9),
        (0.162, 9),
        (0.18, 8),
        (0.198, 8),
        (0.36, 8),
    ] {
        let cube = |t: f64| t.max(0.0) * t * t;
        let wedge = (cube(0.18 - s) - cube(0.15 - s)) / 0.18;
        let want = Want {
            volume: 6800.0 - (3.0 - wedge),
            within: 1e-8,
            faces: [count; 2],
            // Made in one go, which does not yet tell of the end that goes with the wedge.
            past: false,
        };
        both_ways(&b, Vec3::ZERO, &[end], s / steep(0.1), want);
    }
}

/// A wedge of angle `a` between two walls 20 long, bevelled where they meet: `p` along the one and `q`
/// along the other, 11 deep. Moved in by `d` the walls meet `d / sin a` further in along each, on the
/// bevel once that is `p q / (p + q)`. From there on the section is the whole triangle, `200 sin a`,
/// less the same share off each side: `d` of the `10 sin a` it is wide.
///
/// A zone short of there the bevel stays (D190: only what is thinner than the resolution goes). There
/// and a zone past it are on the edge of what counts as closed: the walk reads that once, however the
/// corners of its steps are rounded.
#[test]
fn a_bevel_a_zone_short_of_closing_stays() {
    let deep = 11.0;
    for a in [35.0_f64, 60.0, 90.0, 120.0, 150.0] {
        let (sin, cos) = sin_cos(a.to_radians());
        for (p, q) in [(0.25, 0.25), (0.3, 1.0), (1.0, 0.3), (3.0, 1.0)] {
            let pts = [
                Point2::new(p, 0.0),
                Point2::new(20.0, 0.0),
                Point2::new(20.0 * cos, 20.0 * sin),
                Point2::new(q * cos, q * sin),
            ];
            let next = pts.iter().cycle().skip(1);
            let sides = pts.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
            let zone = Document::default().resolution();
            let region = Region::new(sides.collect(), vec![], zone).unwrap();
            let span = Span::new(mm(0.0), mm(deep));
            let made = with_cx(Proofs::Prove, |cx| {
                scx_make::extrude(&region, &Frame::WORLD, span, cx)
            });
            let b = made.unwrap().body;
            let around = cut(
                &block(Vec3::ZERO, [-25.0, -5.0, 0.0], [50.0, 30.0, deep]),
                &b,
            );
            let walls = [Vec3::Y, Vec3::new(-sin, cos, 0.0)];
            let of = |b: &Brep| walls.map(|n| on(b, Vec3::ZERO, n, 0.0));
            let closes = sin * p * q / (p + q);
            for past in [-1e-5, 0.0, 1e-5, 1e-2] {
                let d = closes + past;
                let left = 1.0 - d / (10.0 * sin);
                let faces = if past < 0.0 { 6 } else { 5 };
                let want = Want {
                    volume: 200.0 * sin * left * left * deep,
                    within: 1e-7,
                    faces: [faces; 2],
                    past: past > 1e-3,
                };
                let bys = [By::Offset, By::Move, By::Translate];
                moves(&b, &of(&b), -d, want, &bys);
                let tray = Want {
                    volume: 1500.0 * deep - want.volume,
                    faces: want.faces.map(|n| n + 4),
                    ..want
                };
                moves(&around, &of(&around), d, tray, &bys);
            }
        }
    }
}

/// A slot 0.250012 wide and 8 deep in a block 20 x 10 x 17, a bevel 0.25 x 0.25 at the foot of one wall. That
/// wall moved 0.250004 over takes the bevel up and stops 8e-6 short of the other: under the
/// resolution, so the two are joined, and what fills the gap, 8e-6 x 8 x 17, is on record.
#[test]
fn a_film_that_a_move_leaves_is_filled_on_record() {
    let (wall, far, high) = (5.0, 5.250_012, 10.0);
    let pts = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, high),
        (far, high),
        (far, 2.0),
        (5.25, 2.0),
        (wall, 2.25),
        (wall, high),
        (0.0, high),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let next = pts.iter().cycle().skip(1);
    let sides = pts.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
    let zone = Document::default().resolution();
    let region = Region::new(sides.collect(), vec![], zone).unwrap();
    let span = Span::new(mm(0.0), mm(17.0));
    let b = with_cx(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
    });
    let b = b.unwrap().body;
    let ask = [(on(&b, Vec3::ZERO, Vec3::X, wall), mm(0.250_004))];
    let made = with_cx(Proofs::Prove, |cx| offset_faces(&b, &ask, Join::Extend, cx));
    let made = made.unwrap();
    let film = 8e-6 * 8.0 * 17.0;
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    let rel = RelAccuracy::new(1e-12).unwrap();
    let v = volume(&made.body, rel, &mut s, &mut n, &Stop::new()).unwrap();
    assert!((v.value - 3400.0).abs() < 1e-8, "{}", v.value - 3400.0);
    let told = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
    assert!(made.report.warnings.iter().any(|w| told(&w.kind)));
    let held: f64 = made.body.removed().iter().map(|r| r.bound).sum();
    assert!(held >= film, "{held:e}");
}

/// A column 20 x 20 on `z = -40` under the lowest of two planes and the higher of two more, `a` and `b`, which
/// meet in a valley: all four go through the origin but `b`, which is 0.01 up, so an edge 1.9 long
/// runs there from the valley's end to the next corner. The third plane moved in by 0.4 takes that
/// corner back past the valley's end, and the column's side too. The raw offset is then turned
/// round over the valley, 0.44 of stock that lies in the column given: no body with a face that
/// looks the other way than the one it came of. The volume is of the four planes, by the same rule.
///
/// So it was before a move stopped at the end of the face beside it, and a saved feature keeps it. The third plane meets `b`
/// alone, which ends at the valley: a new move stops on the plane of `b`, and just that stock, over it and under `a`, stays.
#[test]
fn a_corner_that_runs_past_the_next_leaves_nothing_turned_round() {
    // Each plane `z = gx x + gy y + up`.
    let up = 1e-2 * hypot(hypot(1.055_859_908_698_65, 0.967_312_018_623_699_1), 1.0);
    let a = [0.740_970_495_660_492_1, 0.992_680_123_366_694_1, 0.0];
    let b = [1.055_859_908_698_65, 0.967_312_018_623_699_1, up];
    let c = [0.985_583_673_528_324_8, -0.835_767_904_697_003_2, 0.0];
    let d = [1.037_111_269_807_481_4, 0.279_829_899_039_366_56, 0.0];
    let on = |p: [f64; 3], x: f64, y: f64| Point3::new(x, y, p[0] * x + p[1] * y + p[2]);
    // Where two planes meet over a line `u x + v y = w`.
    let meet = |p: [f64; 3], q: [f64; 3], [u, v, w]: [f64; 3]| {
        let [e, f, g] = [p[0] - q[0], p[1] - q[1], q[2] - p[2]];
        let det = e * v - f * u;
        on(p, (g * v - f * w) / det, (e * w - g * u) / det)
    };
    let less = |p: [f64; 3], q: [f64; 3]| [p[0] - q[0], p[1] - q[1], q[2] - p[2]];
    let (west, east, south) = ([1.0, 0.0, -10.0], [1.0, 0.0, 10.0], [0.0, 1.0, -10.0]);
    let foot = |x: f64, y: f64| Point3::new(x, y, -40.0);
    let pts = [
        meet(a, b, less(a, d)),
        meet(b, c, less(b, d)),
        meet(a, b, south),
        meet(b, c, east),
        meet(c, d, west),
        meet(a, d, west),
        on(a, -10.0, -10.0),
        on(b, 10.0, -10.0),
        on(c, 10.0, 10.0),
        on(c, -10.0, 10.0),
        foot(-10.0, -10.0),
        foot(10.0, -10.0),
        foot(10.0, 10.0),
        foot(-10.0, 10.0),
    ];
    let rings = [
        vec![5, 6, 2, 0],
        vec![7, 3, 1, 0, 2],
        vec![3, 8, 9, 4, 1],
        vec![4, 5, 0, 1],
        vec![10, 11, 7, 2, 6],
        vec![11, 12, 8, 3, 7],
        vec![12, 13, 9, 8],
        vec![13, 10, 6, 5, 4, 9],
        vec![10, 13, 12, 11],
    ];
    let made = with_cx(Proofs::Prove, |cx| scx_make::polyhedron(&pts, &rings, cx));
    let body = made.unwrap().body;
    let third = on_plane(&body, Vec3::new(-c[0], -c[1], 1.0));
    let ask = [(third, mm(-0.4))];
    let to = [c[0], c[1], -0.4 * hypot(hypot(c[0], c[1]), 1.0)];
    let left = crate::roof_with_a_valley::stays(b, to, &[a, c, d]);
    assert!((left - 0.436_644_471).abs() < 1e-8, "{left}");
    for (past, stays) in [(PastEnd::AsBefore, 0.0), (PastEnd::Stop, left)] {
        let made = with_cx(Proofs::Prove, |cx| {
            offset_faces_with(&body, &ask, Join::Extend, past, cx)
        });
        let made = made.unwrap();
        let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
        let rel = RelAccuracy::new(1e-12).unwrap();
        let v = volume(&made.body, rel, &mut s, &mut n, &Stop::new()).unwrap();
        let want = 14_188.836_972_130 + stays;
        assert!((v.value - want).abs() < 1e-6, "{past:?}: {}", v.value);
    }
}

/// The volume and the number of faces of `b` with `asks` moved out by `d`, or what refused it.
fn moved(b: &Brep, asks: &[FaceId], d: f64) -> Result<(f64, usize), String> {
    let asks: Vec<_> = asks.iter().map(|&f| (f, mm(d))).collect();
    let made = with_cx(Proofs::Prove, |cx| offset_faces(b, &asks, Join::Extend, cx));
    let body = made.map_err(|e| e.to_string())?.body;
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    let rel = RelAccuracy::new(1e-12).unwrap();
    let v = volume(&body, rel, &mut s, &mut n, &Stop::new()).unwrap();
    Ok((v.value, body.faces().len()))
}

/// The tray of a block with a leaning step's end on its corner, where a move out fills the step's end in one
/// go, and well clear of it a block with such a step whose end cuts the side at y 0: moved out, it runs on past the corner. What
/// is filled in the one has no say in the other: the two in one body, one solid or two, come out as
/// each does alone.
#[test]
fn what_closes_in_one_place_leaves_a_run_on_in_another() {
    let end = Vec3::new(0.05, -1.0, -0.1);
    let far = Vec3::X * 100.0;
    let b = stepped_by(Vec3::ZERO, [0.05, -0.1, 0.0]);
    let tray = cut(
        &block(Vec3::ZERO, [-23.0, -23.0, -4.0], [30.0, 29.0, 21.0]),
        &b,
    );
    let join = |a: &Brep, b: &Brep| {
        let made = with_cx(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Union, cx));
        made.unwrap().body
    };
    // A bar from the tray's side to the block's, clear of what moves.
    let bar = block(Vec3::ZERO, [7.0, -15.0, 5.0], [73.0, 5.0, 5.0]);
    let mut both = 0;
    for (slope, past) in [(0.3, 0.06), (0.05, 0.01)] {
        let away = stepped_by(far, [slope, 0.0, past]);
        let two = join(&tray, &away);
        let one = join(&two, &bar);
        assert_eq!((two.lumps().count(), one.lumps().count()), (2, 1));
        let here = |b: &Brep| on(b, Vec3::ZERO, end, 0.0);
        let out = Vec3::new(slope, -1.0, 0.0);
        let there = |b: &Brep| on(b, far, out, -past / hypot(slope, 1.0));
        for d in [0.01, 0.1, 0.16, 0.3, 0.6] {
            let name = format!("{slope}, {d}");
            let (a, b) = (
                moved(&tray, &[here(&tray)], d),
                moved(&away, &[there(&away)], d),
            );
            let (Ok(a), Ok(b)) = (a, b) else {
                continue;
            };
            both += u32::from(d > 0.05);
            for (body, more, faces) in [(&two, 0.0, 0), (&one, 73.0 * 25.0, 4)] {
                let made = moved(body, &[here(body), there(body)], d);
                let (v, n) = made.unwrap_or_else(|e| panic!("{name}, {faces}: {e}"));
                let off = v - a.0 - b.0 - more;
                assert!(
                    off.abs() < 1e-7 && n == a.1 + b.1 + faces,
                    "{name}, {faces}: {off:e}, {n}"
                );
            }
        }
    }
    assert!(both > 0, "nothing was filled where another ran on");
}

/// A block with a square moat in its top: the top round the moat has a hole, and the island in it is a face
/// of its own on the same plane. All that is on the plane moved up by 1, each face of the result is made
/// of the one below it alone.
#[test]
fn a_face_in_the_hole_of_another_is_made_of_itself() {
    let whole = block(Vec3::ZERO, [0.0; 3], [20.0, 20.0, 5.0]);
    let ring = cut(
        &block(Vec3::ZERO, [5.0, 5.0, 3.0], [10.0, 10.0, 4.0]),
        &block(Vec3::ZERO, [8.0, 8.0, 0.0], [4.0, 4.0, 9.0]),
    );
    let b = cut(&whole, &ring);
    let tops: Vec<FaceId> = (b.faces())
        .filter(|f| scx_local::flat_face(*f, 1e-6).unwrap().1.z > 0.5)
        .filter(|f| f.uses().next().unwrap().start().point().z > 4.0)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 2);
    let asks: Vec<_> = tops.iter().map(|&f| (f, mm(1.0))).collect();
    let made = with_cx(Proofs::Prove, |cx| {
        offset_faces(&b, &asks, Join::Extend, cx)
    })
    .unwrap();
    for &top in &tops {
        let kept = made.changes.faces.kept(top);
        assert_eq!(kept.len(), 1, "{top:?}: {kept:?}");
        let loops = |b: &Brep, f: FaceId| b.face(f).unwrap().loops().len();
        assert_eq!(loops(&made.body, kept[0]), loops(&b, top));
    }
}

/// The face of `b` that looks along `n`.
fn on_plane(b: &Brep, n: Vec3) -> FaceId {
    let n = n / n.length();
    let is = |f: &scx_brep::Face<'_>| scx_local::flat_face(*f, 1e-6).unwrap().1.dot(n) > 1.0 - 1e-9;
    b.faces().find(is).unwrap().id()
}

/// A corner of 60 degrees between the walls `x = 0` and the one of normal `(-1/2, h)`, `h = sqrt(3)/2`, with a
/// bevel off it, 1 along the first and 0.3 along the second, between a top and a foot that lean:
/// `(-0.4, 0.1, 1)` and `(0.2, 0.5, -1)`, each 10 off the origin at `x = y = 0`. Moved in to a hair short of
/// where the bevel closes it stays, a hair wide (D190). Moved on from there by a tenth as much, the walls cut
/// it off as they pass: no room is left to stop short of the closing.
///
/// With the walls `a` and `b` further in, the section is the four corners where they meet each other and
/// the block's sides at -20; the volume is its area times the height at its middle, by triangles.
#[test]
fn a_bevel_a_hair_wide_is_cut_off_by_the_next_move() {
    let picks = [
        &[0, 1][..],
        &[0, 2],
        &[0, 3],
        &[1, 2],
        &[0, 1, 2],
        &[0, 2, 3],
        &[0, 1, 2, 3],
    ];
    let h = 0.75_f64.sqrt();
    passed_after([-0.5, h], [1.0, 0.3], &picks, &[1e-5, 2e-5, 1e-4]);
    // 12.5 zones from the closing the walls do not cut it off, and it is taken out.
    passed_after([0.0, 1.0], [0.25, 0.25], &[&[0, 1, 2, 3]], &[1.25e-4]);
}

/// The corner of the walls that look along x and along `[c, h]`, with a bevel `wide` along each, moved in by
/// `picks` (the walls, then the ends, which lean) to `shorts` before the bevel closes, and on past it.
fn passed_after([c, h]: [f64; 2], wide: [f64; 2], picks: &[&[usize]], shorts: &[f64]) {
    let (top, foot) = (Vec3::new(-0.4, 0.1, 1.0), Vec3::new(0.2, 0.5, -1.0));
    let long = [top, foot].map(Vec3::length);
    let up = |p: Point2, [r, s]: [f64; 2]| {
        let high = 10.0 + r * long[0] + 0.4 * p.x - 0.1 * p.y;
        let low = -10.0 - s * long[1] + 0.2 * p.x + 0.5 * p.y;
        [low, high]
    };
    // Where the walls stand `a` and `b` out: their corner, and each at the block's side.
    let corner = |a: f64, b: f64| Point2::new(a, (b - c * a) / h);
    let section = |a: f64, b: f64| {
        let side = Point2::new(-20.0, (b + 20.0 * c) / h);
        [
            corner(a, b),
            side,
            Point2::new(-20.0, -20.0),
            Point2::new(a, -20.0),
        ]
    };
    let volume = |[a, b, r, s]: [f64; 4]| -> f64 {
        let q = section(a, b);
        let part = |i: usize| {
            let (u, v) = (q[i] - q[0], q[i + 1] - q[0]);
            let area = 0.5 * (u.x * v.y - u.y * v.x);
            let middle = [q[0], q[i], q[i + 1]].map(|p| {
                let [low, high] = up(p, [r, s]);
                high - low
            });
            area * middle.iter().sum::<f64>() / 3.0
        };
        part(1) + part(2)
    };
    let (first, second) = (
        Point2::new(0.0, -wide[0]),
        Point2::new(-wide[1] * h, wide[1] * c),
    );
    let ring = [
        second,
        section(0.0, 0.0)[1],
        Point2::new(-20.0, -20.0),
        Point2::new(0.0, -20.0),
        first,
    ];
    let n = ring.len();
    let pts: Vec<Point3> = [0, 1]
        .iter()
        .flat_map(|&e| ring.map(|p| Point3::new(p.x, p.y, up(p, [0.0, 0.0])[e])))
        .collect();
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, j + n, i + n]);
    }
    let made = with_cx(Proofs::Prove, |cx| scx_make::polyhedron(&pts, &rings, cx));
    let b = made.unwrap().body;
    let planes = [
        (Vec3::X, 0.0),
        (Vec3::new(c, h, 0.0), 0.0),
        (top, 10.0 / long[0]),
        (foot, 10.0 / long[1]),
    ];
    // The bevel's line, `along` from the one corner to the other, is reached by the walls' corner.
    let along = second - first;
    let over = |p: Point2| along.x * (p.y - first.y) - along.y * (p.x - first.x);
    for picks in picks {
        let by = |d: f64| [0, 1, 2, 3].map(|i| if picks.contains(&i) { d } else { 0.0 });
        let at = over(corner(0.0, 0.0));
        let [a, c, ..] = by(-1.0);
        let closes = at / (at - over(corner(a, c)));
        for short in shorts {
            let d = closes - short;
            let id = |b: &Brep, i: usize, d: f64| on(b, Vec3::ZERO, planes[i].0, planes[i].1 - d);
            let asks: Vec<_> = picks.iter().map(|&i| (id(&b, i, 0.0), mm(-d))).collect();
            let near = with_cx(Proofs::Prove, |cx| {
                offset_faces(&b, &asks, Join::Extend, cx)
            });
            let near = near
                .unwrap_or_else(|e| panic!("{picks:?}, {short}: {e}"))
                .body;
            assert_eq!(near.faces().len(), 7, "{picks:?}, {short}");
            let ids: Vec<_> = picks.iter().map(|&i| id(&near, i, d)).collect();
            let want = Want {
                volume: volume(by(-1.1 * d)),
                within: 1e-8,
                faces: [6, 6],
                past: true,
            };
            moves(&near, &ids, -0.1 * d, want, &[By::Offset]);
        }
    }
}

/// A block `x < 0, -20 < y < 0, 0 < z < 17` with the edge under its side `x = 0` cut back by a roof that
/// slopes to nothing 0.5 in, at `z = 0.3 + 0.6 x`. The cut ends at the plane `y = x`, which moves out to `y = 0` where
/// the roof comes down. A little short of that a triangle is left of the end, with a right angle: `2 d` along
/// the bottom and `0.6 sqrt(2) d` up the side for the way `d` still to go. Its width is its smallest height,
/// the one over the slope: 0.78 of the way.
///
/// The width decides whether the end stays (D190), not the way: 1e-5 of way leaves 7.8e-6, so the end goes, and the
/// report says so; 1e-5, 1.02e-5 and 1.1e-5 of width stay (exactly 1e-5 since PF10945). Under that the winding joins
/// planes and corners that near, and from 1.2e-5 of way, 9.4e-6 of width, it refuses what that leaves: nothing is
/// dropped unsaid. The volume, with
/// `w = sqrt(2) d` and by layers across x, is
/// `20 * 20 * 17 - 20 * 0.5 * 0.3 / 2 + 0.6 w^3 / 6`.
#[test]
fn an_end_goes_by_the_width_that_is_left_of_it() {
    let section = [[-1.0, -0.3], [1.0, -0.3], [1.0, 0.9]];
    let at = |y: fn(f64) -> f64| section.map(|[x, z]| Point3::new(x, y(x), z));
    let pts = [at(|_| -25.0), at(|x| x)].concat();
    let mut rings = vec![vec![0, 1, 2], vec![5, 4, 3]];
    rings.extend((0..3).map(|i| vec![(i + 1) % 3, i, i + 3, (i + 1) % 3 + 3]));
    let tool = with_cx(Proofs::Prove, |cx| scx_make::polyhedron(&pts, &rings, cx));
    let b = block(Vec3::ZERO, [-20.0, -20.0, 0.0], [20.0, 20.0, 17.0]);
    let b = cut(&b, &tool.unwrap().body);
    let half = 0.5_f64.sqrt();
    let end = on(&b, Vec3::ZERO, Vec3::new(half, -half, 0.0), 0.0);
    // Each height is the area twice over a side.
    let (along, up) = (2.0, 0.6 * 2.0_f64.sqrt());
    let share = along * up / hypot(along, up);
    assert!((share - 0.781).abs() < 1e-3);
    for (way, stays) in [
        (1e-5, Some(false)),
        (1.2e-5, None),
        (1e-5 / share, Some(true)),
        (1.02e-5 / share, Some(true)),
        (1.1e-5 / share, Some(true)),
    ] {
        let d = 0.5 * half - way;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = with_cx(proofs, |cx| {
                offset_faces(&b, &[(end, mm(-d))], Join::Extend, cx)
            });
            let Some(stays) = stays else {
                let e = made.unwrap_err();
                let touch = matches!(e, OffsetError::WallsTouch { .. });
                assert!(touch, "{way}: {e:?}");
                continue;
            };
            let made = made.unwrap_or_else(|e| panic!("{way}: {e}"));
            with_cx(Proofs::Prove, |cx| {
                let check = scx_check::check(&made.body, cx, Scope::Full).unwrap();
                assert!(check.is_clean(), "{way}: {check:?}");
            });
            let w = 2.0_f64.sqrt() * way;
            let want = 6800.0 - 1.5 + 0.1 * w * w * w;
            let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
            let rel = RelAccuracy::new(1e-13).unwrap();
            let got = volume(&made.body, rel, &mut s, &mut n, &Stop::new())
                .unwrap()
                .value;
            assert!((got - want).abs() < 1e-9, "{way}: {got} for {want}");
            let used = |w: &scx_brep::op::Warning| {
                w.entity == scx_brep::Entity::Face(end)
                    && matches!(w.kind, WarningKind::FeatureRemoved { .. })
            };
            let said = made.report.warnings.iter().filter(|w| used(w)).count();
            let kept = made.changes.faces.kept(end);
            assert_eq!(
                (kept.len(), said),
                if stays { (1, 0) } else { (0, 1) },
                "{way}"
            );
            for f in kept {
                let f = made.body.face(f).unwrap();
                let at: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
                assert_eq!(at.len(), 3);
                let area = (at[1] - at[0]).cross(at[2] - at[0]).length();
                let sides = (0..3).map(|i| (at[(i + 1) % 3] - at[i]).length());
                let wide = area / sides.fold(0.0, f64::max);
                assert!((wide - share * way).abs() < 1e-12, "{wide} for {way}");
            }
        }
    }
}

/// How far a corner of `b` stands off a plane of its faces at the most, over what its record says, or the
/// resolution.
fn off_their_planes(b: &Brep) -> f64 {
    let mut most = f64::MIN;
    for v in b.vertices() {
        let held = v.accuracy().map_or(1e-5, |r| r.acc.length().mm());
        for f in v.edges().flat_map(|e| e.fins().map(|f| f.face)) {
            let (p, n) = b.face(f).unwrap().outward_flat().unwrap();
            most = most.max((v.point() - p).dot(n).abs() - held);
        }
    }
    most
}

/// An angle 1 thick and 20 long, 2 outside, with a bevel in its inner corner. Its legs are cut so that both walls
/// moved out by 0.1 leave a wedge over it, up to the walls' corner, of the heights `high` at the two ends. With legs
/// `l` and `m` left there the section is `4 - 0.9^2` and a triangle, `(l^2 + l m + m^2) / 6` on the mean. The
/// body, its walls, the bevel, and the volume with the wedge left and without.
fn angle(high: [f64; 2]) -> (Brep, [FaceId; 2], FaceId, [f64; 2]) {
    let root = 2.0_f64.sqrt();
    let ring = |z: f64, h: f64| {
        let c = 1.2 + root * h;
        [
            [0., 0.],
            [2., 0.],
            [2., 1.],
            [c, 1.],
            [1., c],
            [1., 2.],
            [0., 2.],
        ]
        .map(|[x, y]| Point3::new(x, y, z))
    };
    let pts = [ring(0.0, high[0]), ring(20.0, high[1])].concat();
    let mut rings = vec![(0..7).rev().collect::<Vec<_>>(), (7..14).collect()];
    rings.extend((0..7).map(|i| vec![i, (i + 1) % 7, (i + 1) % 7 + 7, i + 7]));
    let made = with_cx(Proofs::Prove, |cx| scx_make::polyhedron(&pts, &rings, cx));
    let b = made.unwrap().body;
    let walls = [Vec3::X, Vec3::Y].map(|n| on(&b, Vec3::ZERO, n, 1.0));
    let bevel = on_plane(&b, Vec3::new(1.0, 1.0, 0.0));
    let [l, m] = high.map(|h| root * h);
    let bare = 20.0 * (4.0 - 0.81);
    let with = bare + 20.0 * (l * l + l * m + m * m) / 6.0;
    (b, walls, bevel, [with, bare])
}

/// The walls of [`angle`] moved out, in either order and in both modes.
fn walls_out(b: &Brep, walls: [FaceId; 2]) -> [Result<Done<Offset>, OffsetError>; 3] {
    [
        (Proofs::Prove, walls),
        (Proofs::Prove, [walls[1], walls[0]]),
        (Proofs::Sample, walls),
    ]
    .map(|(proofs, ids)| {
        let asks = ids.map(|f| (f, mm(0.1)));
        with_cx(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx))
    })
}

/// The wedge over the bevel of [`angle`] goes where it is thinner than 1e-5 all along (the walls still had 0.7 of
/// that to go), and the report says so; at 1e-5 it stays, and over it at one end only.
///
/// At one end alone under 1e-5 high the wedge stays too. The bevel's edge there is twice as long as the wedge is high,
/// and is one corner only where its ends stand within the resolution (row PF11477).
#[test]
fn a_wedge_under_the_resolution_all_along_goes_and_at_it_stays() {
    let (goes, stays) = (false, true);
    for (high, stays) in [
        ([0.99e-5, 0.99e-5], goes),
        ([0.8e-5, 0.99e-5], goes),
        ([1e-5, 1e-5], stays),
        ([1.01e-5, 1.01e-5], stays),
        ([0.5e-5, 1.01e-5], stays),
        ([1.01e-5, 0.7e-5], stays),
        ([0.72e-5, 1.01e-5], stays),
        ([0.8e-5, 1.01e-5], stays),
        ([1.01e-5, 0.8e-5], stays),
        ([0.95e-5, 1.2e-5], stays),
    ] {
        let (b, walls, bevel, [with, bare]) = angle(high);
        for made in walls_out(&b, walls) {
            let made = made.unwrap_or_else(|e| panic!("{high:?}: {e}"));
            assert!(off_their_planes(&made.body) <= 0.0, "{high:?}");
            let off = measured(&made.body) - if stays { with } else { bare };
            // The wedge is 1.2e-9 and more; the corner takes up to 5e-10 of it.
            let within = if high[0] == high[1] || !stays {
                1e-11
            } else {
                5e-10
            };
            assert!(off.abs() < within, "{high:?}: {off:e}");
            let said = made.report.warnings.iter().any(|w| {
                w.entity == scx_brep::Entity::Face(bevel)
                    && matches!(w.kind, WarningKind::FaceUsedUp { .. })
            });
            let kept = made.changes.faces.kept(bevel).len();
            assert_eq!((kept, said), (usize::from(stays), !stays), "{high:?}");
        }
    }
}

/// The volume of a clean body.
fn measured(b: &Brep) -> f64 {
    let check = with_cx(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full));
    assert!(check.unwrap().is_clean());
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    let rel = RelAccuracy::new(1e-13).unwrap();
    volume(b, rel, &mut s, &mut n, &Stop::new()).unwrap().value
}

/// A wedge 1e-5 high at one end of [`angle`] and 3e-5 at the other: the bevel's edge at the low end is 2e-5 long, and
/// each of its corners belongs on its wall.
#[test]
fn a_bevel_low_at_one_end_keeps_its_corners_on_the_walls() {
    for high in [[1e-5, 3e-5], [3e-5, 1e-5]] {
        let (b, walls, _, [with, _]) = angle(high);
        for made in walls_out(&b, walls) {
            let made = made.unwrap().body;
            let off = off_their_planes(&made);
            assert!(off <= 0.0, "{high:?}: {off:e}");
            assert!((measured(&made) - with).abs() < 1e-11, "{high:?}");
        }
    }
}

/// A tray round a block with a slot under it, 0.5 wide and 0.3 high, whose end leans by 0.05 and crosses the
/// block's side: the rib that fills the slot in the tray. Its end moved back to 1e-5 short of where its low corner
/// comes to the side leaves a wedge 2e-4 long and 1e-5 high. The Full check says that the end and the
/// side cross there, a definite finding, so the direct edits refuse the move by the end's name. Half as
/// far there is no such wedge, and the move is made.
#[test]
fn an_end_left_across_the_side_beside_it_is_refused_by_name() {
    let section = [[-5.5, -1.0], [-5.0, -1.0], [-5.0, 0.3], [-5.5, 0.3]];
    let at = |y: fn(f64) -> f64| section.map(|[x, z]| Point3::new(x, y(x), z));
    let pts = [at(|_| -25.0), at(|x| 0.05 * (x + 5.0) + 0.0125)].concat();
    let mut rings = vec![vec![0, 1, 2, 3], vec![7, 6, 5, 4]];
    rings.extend((0..4).map(|i| vec![(i + 1) % 4, i, i + 4, (i + 1) % 4 + 4]));
    let tool = with_cx(Proofs::Prove, |cx| scx_make::polyhedron(&pts, &rings, cx));
    let inner = block(Vec3::ZERO, [-20.0, -20.0, 0.0], [20.0, 20.0, 17.0]);
    let inner = cut(&inner, &tool.unwrap().body);
    let b = cut(
        &block(Vec3::ZERO, [-23.0, -23.0, -4.0], [30.0, 29.0, 21.0]),
        &inner,
    );
    let long = hypot(1.0, 0.05);
    let end = on(
        &b,
        Vec3::new(-5.0, 0.0125, 0.0),
        Vec3::new(0.05, -1.0, 0.0),
        0.0,
    );
    let closes = 0.0125 / long;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let by = |d: f64| {
            with_cx(proofs, |cx| {
                direct::move_faces(&b, &[end], Motion::Offset(mm(d)), cx)
            })
        };
        let e = by(closes - 1e-5).unwrap_err();
        let named = matches!(
            &e,
            OffsetError::Unsupported(
                scx_offset::OffsetUnsupported::TopologyChanges { faces, .. }
            ) if faces.contains(&end)
        );
        assert!(named, "{e:?}");
        let made = by(0.5 * closes).unwrap().body;
        let check = with_cx(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full));
        assert!(check.unwrap().is_clean());
    }
}
