// Written for solidcorex. Apache-2.0.
//! Offset sheets brought to meet across the sharp edges their faces share
//! (`SheetCorners::Extended`, scx#3136), against closed forms.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_brep::op::{Cx, Event, NoTrace, PlainCx, Scratch, Settings, Trace, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    NotJoined, OffsetSheets, OffsetSheetsError, SheetCorners, offset_sheets, offset_sheets_with,
};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn moved(body: &Brep, faces: &[FaceId], d: f64) -> Result<OffsetSheets, OffsetSheetsError> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, d)).collect();
    moved_by(body, &asks)
}

fn moved_by(body: &Brep, asks: &[(FaceId, f64)]) -> Result<OffsetSheets, OffsetSheetsError> {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    offset_sheets_with(body, &asks, SheetCorners::Extended, 1e-2, &mut cx)
}

fn area_of(b: &Brep) -> f64 {
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scratch,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

/// The walls 40 high over the chain `points` in the xy plane, and their faces in its order.
fn walls(points: &[[f64; 2]]) -> (Brep, Vec<FaceId>) {
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    walls_over(
        points
            .windows(2)
            .map(|w| Segment::line(at(w[0]), at(w[1])))
            .collect(),
    )
}

/// The walls 40 high over the chain `segs`, and their faces in its order.
fn walls_over(segs: Vec<Segment>) -> (Brep, Vec<FaceId>) {
    let doc = Document::default();
    let chain = Polycurve::new(segs, doc.resolution()).unwrap();
    let made = scx_make::extrude_sheet(
        &chain,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(40.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    (made.body, made.faces.walls)
}

/// The area of the chain's walls moved by `d` to the right of its way and joined: a turn of `a` to
/// the left lengthens the two walls beside it by `d tan(a/2)` each, a turn to the right shortens
/// them.
fn joined_area(points: &[[f64; 2]], d: f64) -> f64 {
    let ways: Vec<[f64; 2]> = points
        .windows(2)
        .map(|w| [w[1][0] - w[0][0], w[1][1] - w[0][1]])
        .collect();
    let lengths: f64 = ways.iter().map(|w| fmath::hypot(w[0], w[1])).sum();
    let turns: f64 = ways
        .windows(2)
        .map(|w| {
            let cross = w[0][0] * w[1][1] - w[0][1] * w[1][0];
            let dot = w[0][0] * w[1][0] + w[0][1] * w[1][1];
            fmath::tan(fmath::atan2(cross, dot) / 2.0)
        })
        .sum();
    40.0 * (lengths + 2.0 * d * turns)
}

/// Checks a joined offset: its area, its counts of faces, edges and vertices, and that the full
/// check finds nothing.
fn check(what: &str, made: &OffsetSheets, want: f64, counts: [usize; 3]) {
    let b = &made.done.body;
    let got = area_of(b);
    assert!((got / want - 1.0).abs() < 1e-9, "{what}: {got} for {want}");
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        counts,
        "{what}"
    );
    let doc = Document::default();
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let class = if made.closed {
        Class::Solid
    } else {
        Class::Sheet
    };
    assert!(
        report.is_clean() && report.class == class,
        "{what}: {report:?}"
    );
}

/// A block's faces, a side `n` long, moved by `d`: each is `n` long, longer by `d` at each
/// edge it shares with another that moves.
#[test]
fn faces_of_a_block_meet_at_their_edges_and_corners() {
    let doc = Document::default();
    let c = scx_make::block(&Frame::WORLD, [mm(10.0); 3], &mut PlainCx::new().cx(&doc)).unwrap();
    let (t, b, s) = (c.faces.top, c.faces.bottom, c.faces.sides);
    for d in [1.0, -1.0] {
        let (one, two) = (10.0 + d, 10.0 + 2.0 * d);
        for (what, faces, want, counts) in [
            ("two", vec![t, s[0]], 2.0 * 10.0 * one, [2, 7, 6]),
            ("three", vec![t, s[0], s[1]], 3.0 * one * one, [3, 9, 7]),
            (
                "a tray",
                vec![b, s[0], s[1], s[2], s[3]],
                two * two + 4.0 * one * two,
                [5, 12, 8],
            ),
            (
                "a tray, walls first",
                vec![s[0], s[2], s[1], s[3], b],
                two * two + 4.0 * one * two,
                [5, 12, 8],
            ),
            (
                "all six",
                vec![t, b, s[0], s[1], s[2], s[3]],
                6.0 * two * two,
                [6, 12, 8],
            ),
        ] {
            let made = moved(&c.body, &faces, d).unwrap();
            assert_eq!(made.closed, faces.len() == 6, "{what} by {d}");
            check(&format!("{what} by {d}"), &made, want, counts);
        }
        // The top and the bottom share no edge, so they only move.
        let made = moved(&c.body, &[t, b], d).unwrap();
        check(&format!("top and bottom by {d}"), &made, 200.0, [2, 8, 8]);
    }
}

#[test]
fn a_cylinders_side_and_top_meet_at_the_rim() {
    let doc = Document::default();
    let c = scx_make::cylinder(
        &Frame::WORLD,
        mm(12.0),
        mm(25.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    for d in [3.0, -7.0] {
        let made = moved(&c.body, &[c.faces.wall, c.faces.top], d).unwrap();
        let (r, h) = (12.0 + d, 25.0 + d);
        check(&format!("by {d}"), &made, PI * r * (2.0 * h + r), [2, 3, 2]);
    }
}

/// The wall of a hole of radius 10 and the ring round its mouth, out to radius 16: the wall moves
/// to radius `10 - d` and runs on by `d`, wherever the part stands.
#[test]
fn a_holes_wall_and_mouth_meet_at_the_rim() {
    let doc = Document::default();
    let round = |r: f64| {
        let at = Point2::new;
        vec![
            Segment::arc(at(0.0, 0.0), at(r, 0.0), at(-r, 0.0), Sense::Forward),
            Segment::arc(at(0.0, 0.0), at(-r, 0.0), at(r, 0.0), Sense::Forward),
        ]
    };
    let region = Region::new(round(16.0), vec![round(10.0)], doc.resolution()).unwrap();
    for o in [[0.0, 0.0, 0.0], [300.0, 400.0, 0.0], [700.0, 900.0, -200.0]] {
        let frame = Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let part = scx_make::extrude(
            &region,
            &frame,
            Span::new(mm(0.0), mm(25.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let mut faces = part.faces.walls[1].clone();
        faces.dedup();
        faces.push(part.faces.end);
        for d in [2.0, -2.0, -5.0] {
            let made = moved(&part.body, &faces, d).unwrap();
            let r = 10.0 - d;
            let want = PI * (2.0 * r * (25.0 + d) + 16.0 * 16.0 - r * r);
            // six half circles, and one line along the wall for each piece of it
            let n = faces.len();
            check(&format!("{o:?} by {d}"), &made, want, [n, n + 5, 6]);
        }
        // moved by the ring's whole width, nothing of it is left
        for d in [-6.0, -7.0] {
            corner(moved(&part.body, &faces, d).unwrap_err());
        }
    }
}

#[test]
fn walls_meet_at_any_angle() {
    let legs = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        vec![[50.0 * c, 50.0 * s], [0.0, 0.0], [80.0, 0.0]]
    };
    let step = vec![
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
        [60.0, 20.0],
        [70.0, 60.0],
    ];
    let leaning = vec![[2.0, 45.0], [10.0, 0.0], [-10.0, 0.0], [-2.0, 45.0]];
    for (points, by) in [
        (legs(45.0), vec![5.0, -5.0, 20.0, -20.0]),
        (legs(90.0), vec![5.0, -5.0]),
        (legs(135.0), vec![5.0, -5.0]),
        (step, vec![3.0, -3.0]),
        (leaning, vec![-4.0]),
    ] {
        let (body, faces) = walls(&points);
        let n = faces.len();
        for d in by {
            let made = moved(&body, &faces, d).unwrap();
            check(
                &format!("{points:?} by {d}"),
                &made,
                joined_area(&points, d),
                [n, 3 * n + 1, 2 * n + 2],
            );
        }
    }
}

/// A floor 60 wide and a wall 50 high meet along the line from (0, 20) to (60, 20 + rise). Moved by
/// `d` the floor grows by `d` along that line and the wall by `d` upwards. The two slide along the
/// line by different lengths, so each keeps a short free edge past the part they share: 9 edges.
#[test]
fn faces_that_meet_along_a_slanted_line_share_the_part_both_have() {
    let doc = Document::default();
    for rise in [60.0, 6.0] {
        let at = Point2::new;
        let corners = [
            at(0.0, 0.0),
            at(60.0, 0.0),
            at(60.0, 20.0 + rise),
            at(0.0, 20.0),
        ];
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let part = scx_make::extrude(
            &region,
            &Frame::WORLD,
            Span::new(mm(0.0), mm(50.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let (floor, wall) = (part.faces.start, part.faces.walls[0][2]);
        let long = fmath::hypot(60.0, rise);
        for d in [3.0, -3.0] {
            let want = 60.0 * (20.0 + rise / 2.0) + d * long + (50.0 + d) * long;
            for faces in [[floor, wall], [wall, floor]] {
                let made = moved(&part.body, &faces, d).unwrap();
                check(&format!("rise {rise} by {d}"), &made, want, [2, 9, 8]);
            }
        }
    }
}

/// A smooth edge is joined by the stitch as before, so both choices give the same.
#[test]
fn a_smooth_edge_comes_out_as_without_the_choice() {
    let at = Point2::new;
    let (body, faces) = walls_over(vec![
        Segment::line(at(-20.0, 0.0), at(0.0, 0.0)),
        Segment::arc(
            at(0.0, -10.0),
            at(0.0, 0.0),
            at(10.0, -10.0),
            Sense::Reversed,
        ),
    ]);
    for d in [2.0, -2.0] {
        let made = moved(&body, &faces, d).unwrap();
        // to the right of the way is towards the arc's centre
        let want = 40.0 * (20.0 + PI / 2.0 * (10.0 - d));
        check(&format!("by {d}"), &made, want, [2, 7, 6]);
        let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
        let doc = Document::default();
        let plain = offset_sheets(&body, &asks, 1e-2, &mut PlainCx::new().cx(&doc)).unwrap();
        check(&format!("by {d}, plain"), &plain, want, [2, 7, 6]);
    }
}

fn corner(e: OffsetSheetsError) -> (EdgeId, [FaceId; 2], NotJoined) {
    match e {
        OffsetSheetsError::Corner { edge, faces, why } => (edge, faces, *why),
        other => panic!("{other}"),
    }
}

/// Legs 50 and 80 long at 45 degrees, moved into the wedge between them: the short one ends where
/// the two meet once `d / tan 22.5°` is its length, at 20.71.
#[test]
fn a_wall_with_nothing_left_is_refused_by_its_edge() {
    let h = 50.0 / 2.0_f64.sqrt();
    let (body, faces) = walls(&[[h, h], [0.0, 0.0], [80.0, 0.0]]);
    let shared = body.edges().find(|e| e.fins().len() == 2).unwrap().id();
    let (edge, named, why) = corner(moved(&body, &faces, -21.0).unwrap_err());
    assert_eq!((edge, named), (shared, [faces[0], faces[1]]));
    assert!(matches!(why, NotJoined::Mate(_)), "{why}");
}

/// Three walls on one edge: all three are refused there. Two of them run along it the same way, so
/// they face different ways and move apart.
#[test]
fn an_edge_of_three_faces_and_faces_turned_apart_are_refused_by_name() {
    let sheets = [[0.0, 50.0], [80.0, 0.0], [-80.0, 0.0]].map(|end| walls(&[[0.0, 0.0], end]).0);
    let doc = Document::default();
    let body = scx_stitch::stitch(
        &sheets.each_ref(),
        scx_stitch::Want::Sheets,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .done
    .body;
    let spine = body.edges().find(|e| e.fins().len() == 3).unwrap();
    let fins: Vec<_> = spine.fins().collect();
    let all: Vec<_> = fins.iter().map(|f| f.face).collect();
    let (edge, _, why) = corner(moved(&body, &all, 5.0).unwrap_err());
    assert_eq!((edge, why), (spine.id(), NotJoined::SharedByMore));

    let [a, b] = [Sense::Forward, Sense::Reversed]
        .map(|s| fins.iter().filter(|f| f.sense == s).collect::<Vec<_>>());
    let (same, other) = if a.len() == 2 { (a, b) } else { (b, a) };
    let turned = [same[0].face, same[1].face];
    let (edge, _, why) = corner(moved(&body, &turned, 5.0).unwrap_err());
    assert_eq!((edge, why), (spine.id(), NotJoined::FacingApart));
    // one of them and the third face the same way, and meet
    let made = moved(&body, &[same[0].face, other[0].face], 5.0).unwrap();
    assert_eq!(made.done.body.edges().len(), 7);
}

/// The top and the walls of a plate 40 by 30 and 20 high with corners rounded by 5: the lines of its
/// top run smoothly into the arcs, and the rounds' radius changes by `d`.
#[test]
fn a_rounded_plates_top_meets_its_lines_and_arcs() {
    let doc = Document::default();
    let at = Point2::new;
    let (w, h, r) = (40.0, 30.0, 5.0);
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(at(a[0], a[1]), at(b[0], b[1]));
    let round = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(
            at(c[0], c[1]),
            at(a[0], a[1]),
            at(b[0], b[1]),
            Sense::Forward,
        )
    };
    let outline = vec![
        line([r, 0.0], [w - r, 0.0]),
        round([w - r, r], [w - r, 0.0], [w, r]),
        line([w, r], [w, h - r]),
        round([w - r, h - r], [w, h - r], [w - r, h]),
        line([w - r, h], [r, h]),
        round([r, h - r], [r, h], [0.0, h - r]),
        line([0.0, h - r], [0.0, r]),
        round([r, r], [0.0, r], [r, 0.0]),
    ];
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let part = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let mut faces = part.faces.walls[0].clone();
    faces.push(part.faces.end);
    for d in [2.0, -2.0] {
        let made = moved(&part.body, &faces, d).unwrap();
        let top = (w + 2.0 * d) * (h + 2.0 * d) - (4.0 - PI) * (r + d) * (r + d);
        let round = 2.0 * (w + h - 4.0 * r) + 2.0 * PI * (r + d);
        check(
            &format!("by {d}"),
            &made,
            top + round * (20.0 + d),
            [9, 24, 16],
        );
    }
}

/// Every wall and the top of half a disc of radius 10, 20 high: its line and its arc meet at sharp
/// corners, and the top's corner is found from both at once.
#[test]
fn a_half_discs_line_and_arc_meet_at_their_new_corners() {
    let doc = Document::default();
    let at = Point2::new;
    let outline = vec![
        Segment::line(at(-10.0, 0.0), at(10.0, 0.0)),
        Segment::arc(at(0.0, 0.0), at(10.0, 0.0), at(-10.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let part = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let mut faces = part.faces.walls[0].clone();
    faces.push(part.faces.end);
    for d in [2.0_f64, -2.0] {
        let made = moved(&part.body, &faces, d).unwrap();
        // the disc of radius `10 + d` above the line `y = -d`
        let r = 10.0 + d;
        let (half, turn) = ((r * r - d * d).sqrt(), PI + 2.0 * fmath::asin(d / r));
        let top = r * r * turn / 2.0 + d * half;
        let want = top + (2.0 * half + r * turn) * (20.0 + d);
        check(&format!("by {d}"), &made, want, [3, 6, 4]);
    }
}

/// Each face by its own distance: legs 50 and 80 long at a right angle, moved by `a` and `b`, are
/// `50 + b` and `80 + a` long.
#[test]
fn faces_moved_by_different_distances_meet() {
    let (body, faces) = walls(&[[0.0, 50.0], [0.0, 0.0], [80.0, 0.0]]);
    for (a, b) in [
        (5.0, 0.0),
        (0.0, -5.0),
        (5.0, -3.0),
        (-3.0, 5.0),
        (2.0, 7.0),
    ] {
        let made = moved_by(&body, &[(faces[0], a), (faces[1], b)]).unwrap();
        check(
            &format!("{a} and {b}"),
            &made,
            40.0 * (130.0 + a + b),
            [2, 7, 6],
        );
    }
}

/// Two walls that lean together over a floor, moved in by 4, cross at the height
/// `(10 cos a - 4) / sin a`, `a` their lean, 45 up and 8 across. They share no edge, and are refused by
/// name; moved apart, each face still comes out. By 1 they don't reach each other.
#[test]
fn walls_that_pass_through_each_other_are_refused_by_name() {
    let points = [[2.0, 45.0], [10.0, 0.0], [-10.0, 0.0], [-2.0, 45.0]];
    let (body, faces) = walls(&points);
    let e = moved(&body, &faces, 4.0).unwrap_err();
    let OffsetSheetsError::FacesCross {
        faces: mut named,
        at: Some(at),
    } = e
    else {
        panic!("{e}")
    };
    named.sort();
    let mut walls = [faces[0], faces[2]];
    walls.sort();
    assert_eq!(named, walls);
    let long = fmath::hypot(45.0, 8.0);
    let height = (10.0 * 45.0 / long - 4.0) / (8.0 / long);
    assert!(
        at.x.abs() < 1e-6 && (at.y - height).abs() < 1e-6,
        "{at:?} for {height}"
    );
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(4.0))).collect();
    let doc = Document::default();
    let apart = offset_sheets(&body, &asks, 1e-2, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(apart.done.body.faces().len(), 3);

    let made = moved(&body, &faces, 1.0).unwrap();
    check("by 1", &made, joined_area(&points, 1.0), [3, 10, 8]);
}

/// A channel 10 wide with sides 30 high, moved in: its floor is `10 - 2 d` wide, a sliver at 4.99,
/// and nothing at 5.
#[test]
fn a_floor_that_shrinks_to_nothing_between_its_walls_is_refused() {
    let points = [[0.0, 30.0], [0.0, 0.0], [10.0, 0.0], [10.0, 30.0]];
    let (body, faces) = walls(&points);
    let made = moved(&body, &faces, -4.99).unwrap();
    let want = 40.0 * (70.0 - 4.0 * 4.99);
    check("by -4.99", &made, want, [3, 10, 8]);
    for d in [-5.0, -6.0] {
        let (_, named, _) = corner(moved(&body, &faces, d).unwrap_err());
        assert!(named.contains(&faces[1]), "by {d}: {named:?}");
    }
    // a block 10 long all round, moved in past its middle, doesn't come out inside out
    let doc = Document::default();
    let c = scx_make::block(&Frame::WORLD, [mm(10.0); 3], &mut PlainCx::new().cx(&doc)).unwrap();
    let all: Vec<FaceId> = c.body.faces().map(scx_brep::Face::id).collect();
    for d in [-5.0, -6.0] {
        corner(moved(&c.body, &all, d).unwrap_err());
    }
}

/// The wall over a line and the arc it runs into without a corner, each moved by its own distance:
/// the line at `10 - a` from the arc's centre, the arc at `10 - b`. They meet where the arc still
/// reaches the line, and are refused by their edge where it doesn't.
#[test]
fn a_smooth_edge_moved_by_two_distances_meets_or_is_refused() {
    let at = Point2::new;
    let (body, faces) = walls_over(vec![
        Segment::line(at(-20.0, 0.0), at(0.0, 0.0)),
        Segment::arc(
            at(0.0, -10.0),
            at(0.0, 0.0),
            at(10.0, -10.0),
            Sense::Reversed,
        ),
    ]);
    let by = |a: f64, b: f64| moved_by(&body, &[(faces[0], a), (faces[1], b)]);
    for (a, b) in [(1.0, 0.0), (0.0, -1.0), (2.0, -1.0)] {
        let r: f64 = 10.0 - b;
        let s = (r * r - (10.0 - a) * (10.0 - a)).sqrt();
        let want = 40.0 * (20.0 + s + r * (PI / 2.0 - fmath::asin(s / r)));
        check(&format!("{a} and {b}"), &by(a, b).unwrap(), want, [2, 7, 6]);
    }
    for (a, b) in [(0.0, 1.0), (-1.0, 0.0), (1.0, 3.0)] {
        let (_, named, why) = corner(by(a, b).unwrap_err());
        assert_eq!(named, [faces[0], faces[1]], "{a} and {b}");
        assert!(matches!(why, NotJoined::Mate(_)), "{a} and {b}: {why:?}");
    }
}

/// Of three walls on one edge any two are joined where they face one way, whichever of the three the
/// edge names first and whichever is asked first, and refused as facing apart where they don't.
#[test]
fn two_of_three_walls_on_an_edge_are_told_by_their_own_sides() {
    let doc = Document::default();
    let ends = [[0.0, 50.0], [80.0, 0.0], [-80.0, 0.0]];
    for order in [[0, 1, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
        // the wall over [0.0, 50.0] is drawn towards the edge, the other two away from it
        let sheets = order.map(|i| {
            let chain = if i == 0 {
                [ends[0], [0.0, 0.0]]
            } else {
                [[0.0, 0.0], ends[i]]
            };
            walls(&chain).0
        });
        let body = scx_stitch::stitch(
            &sheets.each_ref(),
            scx_stitch::Want::Sheets,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .done
        .body;
        let spine = body.edges().find(|e| e.fins().len() == 3).unwrap();
        let fins: Vec<_> = spine.fins().collect();
        let (mut joined, mut apart) = (0, 0);
        for a in &fins {
            for b in fins.iter().filter(|b| b.face != a.face) {
                match moved(&body, &[a.face, b.face], 5.0) {
                    Ok(made) => {
                        assert_ne!(a.sense, b.sense, "{order:?}");
                        assert_eq!(made.done.body.edges().len(), 7, "{order:?}");
                        joined += 1;
                    }
                    Err(e) => {
                        assert_eq!(a.sense, b.sense, "{order:?}");
                        assert_eq!(corner(e).2, NotJoined::FacingApart, "{order:?}");
                        apart += 1;
                    }
                }
            }
        }
        assert_eq!((joined, apart), (4, 2), "{order:?}");
    }
}

/// Counts how often `phase` is told, and sets the stop at the `at`-th.
struct StopAt<'a> {
    stop: &'a Stop,
    phase: &'static str,
    at: usize,
    told: AtomicUsize,
}

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.phase)
            && self.told.fetch_add(1, Ordering::Relaxed) + 1 == self.at
        {
            self.stop.set();
        }
    }
}

/// A block's tray joined on one balance: exactly what the call reports as its work is enough, and one unit
/// less isn't, which is told as a spent budget and never as a corner that can't be joined. The scratch
/// states the same work as the report, once. A stop between two sheets, or before the second stitch, ends
/// the call there.
#[test]
fn a_joined_call_has_one_balance_and_stops_between_its_steps() {
    let doc = Document::default();
    let c = scx_make::block(&Frame::WORLD, [mm(10.0); 3], &mut PlainCx::new().cx(&doc)).unwrap();
    let mut asks = vec![(c.faces.top, mm(1.0))];
    asks.extend(c.faces.sides.map(|f| (f, mm(1.0))));
    let run = |grant: u64, phase: &'static str, at: usize| {
        let (settings, stop) = (Settings::new().with_budget(grant), Stop::new());
        let watch = StopAt {
            stop: &stop,
            phase,
            at,
            told: AtomicUsize::new(0),
        };
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &watch);
        let made = offset_sheets_with(&c.body, &asks, SheetCorners::Extended, 1e-2, &mut cx);
        assert_eq!(scratch.unreported(), 0, "it is in the scratch's charge");
        (made, scratch.charged(), watch.told.into_inner())
    };
    let (mate, stitch) = ("offset sheets: mate", "offset sheets: stitch");
    let (made, all, mates) = run(u64::MAX, mate, 0);
    assert_eq!((made.unwrap().done.report.work, mates), (all, 5));
    // the call's own steps, the five mates and the stitch that joined came to 345 on their own grants
    assert!(all > 345, "{all}");

    let (made, spent, _) = run(all, mate, 0);
    let made = made.unwrap();
    assert_eq!((made.done.report.work, spent), (all, all));
    assert!((area_of(&made.done.body) - (144.0 + 4.0 * 12.0 * 11.0)).abs() < 1e-6);
    let mut short = vec![all - 1, all - 2, 201];
    let mut grant = 1;
    while grant < all {
        short.push(grant);
        grant += grant.div_ceil(4);
    }
    for grant in short {
        let (made, spent, _) = run(grant, mate, 0);
        let e = made.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e}");
        assert!(spent > grant, "{spent} of {grant}");
    }

    let mut before = 0;
    for (phase, at) in [(mate, 1), (mate, 2), (mate, 5), (stitch, 1), (stitch, 2)] {
        let (made, spent, told) = run(u64::MAX, phase, at);
        let e = made.unwrap_err();
        assert_eq!(
            (e.kind(), told),
            (ErrorKind::Cancelled, at),
            "{phase} {at}: {e}"
        );
        assert!(before < spent && spent < all, "{phase} {at}: {spent}");
        before = spent;
    }
}

/// The prism `h` high over the polygon `at`: its bottom, top and walls.
fn prism(at: &[[f64; 2]], h: f64) -> (Brep, FaceId, FaceId, Vec<FaceId>) {
    let doc = Document::default();
    let corner = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
    let sides = (0..at.len())
        .map(|i| Segment::line(corner(i), corner(i + 1)))
        .collect();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let part = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let walls = part.faces.walls[0].clone();
    (part.body, part.faces.start, part.faces.end, walls)
}

/// `body` with every face on its exact spline image, and `body` itself: both are joined alike.
fn as_made_and_as_splines(body: &Brep) -> [(&'static str, Brep); 2] {
    let splines = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    [("as made", body.clone()), ("as splines", splines)]
}

/// An L of legs 30 long and 10 wide, 12 high: five outer corners and an inner one. Moved by `d` its
/// outline is an L of legs `30 + 2 d` with the notch 20 by 20 as it was, until at -5 the legs are used up.
#[test]
fn an_ls_outer_and_inner_corners_meet() {
    let at = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [10.0, 10.0],
        [10.0, 30.0],
        [0.0, 30.0],
    ];
    let (body, bottom, top, walls) = prism(&at, 12.0);
    let inner = [walls[2], walls[3]];
    for (how, b) in as_made_and_as_splines(&body) {
        for d in [1.0, -1.0, -4.9, 8.0] {
            let long = 30.0 + 2.0 * d;
            let (flat, round) = (long * long - 400.0, 4.0 * long);
            let mut faces = walls.clone();
            for (what, more, want, counts) in [
                ("walls", None, round * 12.0, [6, 18, 12]),
                ("and top", Some(top), round * (12.0 + d) + flat, [7, 18, 12]),
                (
                    "and bottom",
                    Some(bottom),
                    round * (12.0 + 2.0 * d) + 2.0 * flat,
                    [8, 18, 12],
                ),
            ] {
                faces.extend(more);
                let mut turned = faces.clone();
                turned.reverse();
                for asked in [&faces, &turned] {
                    let made =
                        moved(&b, asked, d).unwrap_or_else(|e| panic!("{how} {what} {d}: {e}"));
                    check(&format!("{how} {what} by {d}"), &made, want, counts);
                }
            }
            // the two walls of the notch, each shorter by `d` at the corner between them
            let made = moved(&b, &inner, d).unwrap();
            check(
                &format!("{how} notch by {d}"),
                &made,
                12.0 * (40.0 - 2.0 * d),
                [2, 7, 6],
            );
        }
        corner(moved(&b, &walls, -5.0).unwrap_err());
    }
}

/// A round bar of radius 10 cut at a slant of one in two, 30 up on its axis: the rim is an ellipse. Its
/// seam lies wherever the bar was turned to. Moved by `d` the bar is `10 + d` thick and its flat stands
/// `d` further along its own normal.
#[test]
fn a_slanted_cuts_rim_is_joined_wherever_the_bars_seam_lies() {
    let doc = Document::default();
    let slant = 1.25_f64.sqrt();
    for turn in [0.0, 0.6131, PI / 2.0, 4.0] {
        let (s, c) = fmath::sin_cos(turn);
        let (at, up) = (Point3::new(5.0, 7.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::new(at, up, Vec3::new(c, s, 0.0)).unwrap();
        let bar =
            scx_make::cylinder(&frame, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let lean = Frame::new(
            Point3::new(5.0, 7.0, 30.0),
            Vec3::new(-0.5, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let by = Surface::Plane(Plane::new(lean));
        let sides = scx_boolean::split(
            &bar.body,
            &scx_boolean::Tool::Surface(&by),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let body = sides.done.body.part(&sides.back, &doc).unwrap().0;
        let find = |want: &dyn Fn(&Surface) -> bool| {
            body.faces().find(|f| want(f.surface())).unwrap().id()
        };
        let wall = find(&|s| matches!(s, Surface::Cylinder(_)));
        let flat =
            find(&|s| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.1));
        for (how, b) in as_made_and_as_splines(&body) {
            for d in [2.0, -6.0] {
                let r = 10.0 + d;
                let want = PI * r * r * slant + 2.0 * PI * r * (30.0 + d * slant);
                for faces in [[wall, flat], [flat, wall]] {
                    let made =
                        moved(&b, &faces, d).unwrap_or_else(|e| panic!("{how} {turn} {d}: {e}"));
                    check(
                        &format!("{how} turned {turn} by {d}"),
                        &made,
                        want,
                        [2, 3, 2],
                    );
                }
            }
        }
    }
}

/// A plate 80 by 80 by 30 with a hole of radius 6 through it at a slant of one in two: the hole's wall and
/// the top. Both rims are ellipses, and the far one is moved without the plate's bottom. Moved by `d` the
/// hole is `6 - d` wide and the wall runs `30 + d` up, wherever the drill's seam lay.
#[test]
fn a_slanted_holes_wall_and_mouth_meet_wherever_its_seam_lies() {
    let doc = Document::default();
    let slant = 1.25_f64.sqrt();
    let square = [[-40.0, -40.0], [40.0, -40.0], [40.0, 40.0], [-40.0, 40.0]];
    let (block, _, _, _) = prism(&square, 30.0);
    for turn in [0.0, 0.6131, 1.9] {
        let (s, c) = fmath::sin_cos(turn);
        let axis = Vec3::new(0.5, 0.0, 1.0);
        let side = Vec3::new(0.0, 1.0, 0.0);
        let x = side * c + axis.cross(side) * (s / slant);
        let bore = Frame::new(Point3::new(-10.0, 0.0, -20.0), axis, x).unwrap();
        let drill =
            scx_make::cylinder(&bore, mm(6.0), mm(90.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let body = scx_boolean::boolean(
            &block,
            &drill.body,
            scx_boolean::BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let find = |want: &dyn Fn(&Surface) -> bool| {
            body.faces().find(|f| want(f.surface())).unwrap().id()
        };
        let wall = find(&|s| matches!(s, Surface::Cylinder(_)));
        let mouth = find(
            &|s| matches!(s, Surface::Plane(p) if p.frame().origin().z > 29.0 && p.frame().z().as_vec().z.abs() > 0.9),
        );
        for (how, b) in as_made_and_as_splines(&body) {
            for d in [1.0, -1.0] {
                let r = 6.0 - d;
                let want = 6400.0 - PI * r * r * slant + 2.0 * PI * r * (30.0 + d) * slant;
                let made = moved(&b, &[wall, mouth], d)
                    .unwrap_or_else(|e| panic!("{how} {turn} {d}: {e}"));
                check(
                    &format!("{how} turned {turn} by {d}"),
                    &made,
                    want,
                    [2, 7, 6],
                );
                // Each on its own: the wall keeps its height, the mouth its size.
                let asks = [wall, mouth].map(|f| (f, mm(d)));
                let apart = offset_sheets(&b, &asks, 1e-2, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{how} {turn} {d} apart: {e}"));
                let want = 6400.0 - PI * 36.0 * slant + 2.0 * PI * r * 30.0 * slant;
                let got = area_of(&apart.done.body);
                assert!((got - want).abs() < 1e-6, "{how} {turn} {d} apart: {got}");
            }
        }
    }
}

/// A cone's side of radius 20 to 10 over 20 with both its flats, and a ball of 10 cut flat at 4, moved
/// by `d`.
#[test]
fn a_cone_and_a_ball_meet_their_flats() {
    let doc = Document::default();
    let slant = 1.25_f64.sqrt();
    let m = scx_make::cone(
        &Frame::WORLD,
        [mm(20.0), mm(10.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let faces = [m.faces.wall, m.faces.top.unwrap(), m.faces.bottom.unwrap()];
    for (how, b) in as_made_and_as_splines(&m.body) {
        for d in [2.0, -2.0, -5.0] {
            let r = |z: f64| 20.0 + d * slant - z / 2.0;
            let (low, high) = (r(-d), r(20.0 + d));
            let side = PI * (low + high) * (20.0 + 2.0 * d) * slant;
            let made = moved(&b, &faces, d).unwrap_or_else(|e| panic!("{how} {d}: {e}"));
            assert!(made.closed);
            let want = side + PI * (low * low + high * high);
            check(&format!("cone {how} by {d}"), &made, want, [3, 3, 2]);
        }
    }
    let ball = scx_make::sphere(&Frame::WORLD, mm(10.0), &mut PlainCx::new().cx(&doc)).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let level = Frame::new(Point3::new(0.0, 0.0, 4.0), up, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let by = Surface::Plane(Plane::new(level));
    let sides = scx_boolean::split(
        &ball.body,
        &scx_boolean::Tool::Surface(&by),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let body = sides.done.body.part(&sides.back, &doc).unwrap().0;
    let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    for d in [2.0, -2.0, -5.0] {
        let (r, h) = (10.0 + d, 4.0 + d);
        let made = moved(&body, &all, d).unwrap();
        assert!(made.closed);
        let want = 2.0 * PI * r * (r + h) + PI * (r * r - h * h);
        check(&format!("ball by {d}"), &made, want, [2, 3, 2]);
    }
}

/// A plate 20 by 20 by 10 with a hole of radius 3 through its middle: its top and one side, the side
/// moved in. The hole's own wall isn't asked for, so its rim stays; once the side reaches it the call is
/// refused by the edge, also where the side has passed the hole altogether.
#[test]
fn a_side_moved_into_a_hole_is_refused() {
    let doc = Document::default();
    let at = Point2::new;
    let square = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let sides = (0..4)
        .map(|i| {
            let (a, b): ([f64; 2], [f64; 2]) = (square[i], square[(i + 1) % 4]);
            Segment::line(at(a[0], a[1]), at(b[0], b[1]))
        })
        .collect();
    let o = at(0.0, 0.0);
    let hole = vec![
        Segment::arc(o, at(3.0, 0.0), at(-3.0, 0.0), Sense::Forward),
        Segment::arc(o, at(-3.0, 0.0), at(3.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(sides, vec![hole], doc.resolution()).unwrap();
    let part = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let (top, side) = (part.faces.end, part.faces.walls[0][1]);
    for d in [2.0, -6.0, -6.99] {
        let made = moved_by(&part.body, &[(top, -1.0), (side, d)]).unwrap();
        let want = 20.0 * (20.0 + d) - 9.0 * PI + 20.0 * 9.0;
        check(&format!("side by {d}"), &made, want, [2, 9, 8]);
    }
    for d in [-7.0, -8.0, -10.0, -13.0, -15.0] {
        let (_, named, _) = corner(moved_by(&part.body, &[(top, -1.0), (side, d)]).unwrap_err());
        assert_eq!(named, [top, side], "by {d}");
    }
}

/// The part of `body` behind each of the planes through `n * h` square to `n`, in turn.
fn behind(body: &Brep, planes: &[(Vec3, f64)]) -> Brep {
    let doc = Document::default();
    let mut body = body.clone();
    for &(n, h) in planes {
        let x = if n.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let frame = Frame::new(Point3::new(n.x * h, n.y * h, n.z * h), n, x).unwrap();
        let by = Surface::Plane(Plane::new(frame));
        let sides = scx_boolean::split(
            &body,
            &scx_boolean::Tool::Surface(&by),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        body = sides.done.body.part(&sides.back, &doc).unwrap().0;
    }
    body
}

/// A ball of 10 about the origin, its seam `turn` radians round from x.
fn ball_turned(turn: f64) -> Brep {
    let doc = Document::default();
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    scx_make::sphere(&frame, mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A ball of 10 about the origin, cut flat square to `n` at `h` from its middle, with its faces.
fn cut_ball(turn: f64, planes: &[(Vec3, f64)]) -> (Brep, Vec<FaceId>) {
    let body = behind(&ball_turned(turn), planes);
    let all = body.faces().map(scx_brep::Face::id).collect();
    (body, all)
}

/// The turns of the seam about the ball's poles from x: none, the place a cylinder's seam is often
/// put at, and half a turn.
const TURNS: [f64; 3] = [0.0, 0.6131, PI];

/// Checks the area, that the full check finds nothing, and whether the result is a solid.
fn right(what: &str, made: &OffsetSheets, want: f64, to: f64, class: Class) {
    let b = &made.done.body;
    let got = area_of(b);
    assert!((got / want - 1.0).abs() < to, "{what}: {got} for {want}");
    let doc = Document::default();
    let report = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == class,
        "{what}: {report:?}"
    );
}

/// `asks` on `body` under each proof mode and in both orders.
fn each_way(
    body: &Brep,
    asks: &[(FaceId, f64)],
    mut with: impl FnMut(&str, Result<OffsetSheets, OffsetSheetsError>),
) {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for turned in [false, true] {
            let mut asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
            if turned {
                asks.reverse();
            }
            let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = offset_sheets_with(body, &asks, SheetCorners::Extended, 1e-2, &mut cx);
            with(&format!("{proofs:?} turned {turned}"), made);
        }
    }
}

/// A ball of 10 cut flat: across its poles, square to them and at a slant, with more than half of it
/// left, half and less. Moved by `d` it is a ball of `10 + d` cut at `h + d`. Its poles may
/// come into the round face, leave it, or lie on the rim (`h + d = 0`), and its seam may cross the rim
/// where it didn't; where the flat is moved off the ball the call is refused by the edge.
#[test]
fn a_cut_balls_rim_passes_over_its_poles() {
    let s = 0.5_f64.sqrt();
    let v = Vec3::new;
    let ways = [
        ("x", v(1.0, 0.0, 0.0)),
        ("xy", v(s, s, 0.0)),
        ("xz", v(s, 0.0, s)),
        ("z", v(0.0, 0.0, 1.0)),
    ];
    for turn in TURNS {
        for (way, n) in ways {
            for h in [4.0, 0.0, -4.0] {
                let (body, all) = cut_ball(turn, &[(n, h)]);
                for d in [2.0, -2.0, -4.0, -5.0, -6.0] {
                    let asks: Vec<_> = all.iter().map(|&f| (f, d)).collect();
                    let (r, a) = (10.0 + d, h + d);
                    let want = 2.0 * PI * r * (r + a) + PI * (r * r - a * a);
                    each_way(&body, &asks, |how, made| {
                        let what = format!("seam {turn} {way} at {h} by {d} {how}");
                        if a.abs() < r {
                            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                            right(&what, &made, want, 1e-9, Class::Solid);
                        } else {
                            let (_, _, why) = corner(made.unwrap_err());
                            assert!(matches!(why, NotJoined::Mate(_)), "{what}: {why}");
                        }
                    });
                }
            }
        }
    }
}

/// The flat of a cut ball moved to a hair from the poles, on either side: it is joined, or the edge is
/// refused by name where the pole's side of the rim can't be told. No fault of the operation's own.
#[test]
fn a_cut_balls_rim_stops_a_hair_from_a_pole() {
    for turn in TURNS {
        let (body, all) = cut_ball(turn, &[(Vec3::new(1.0, 0.0, 0.0), 4.0)]);
        for hair in [1e-9, 1e-6, 4e-6, 1e-5, 2e-5, 1e-4, 1e-3, 0.02] {
            for a in [hair, -hair] {
                let d = a - 4.0;
                let r = 10.0 + d;
                let want = 2.0 * PI * r * (r + a) + PI * (r * r - a * a);
                match moved(&body, &all, d) {
                    Ok(made) => {
                        let what = format!("seam {turn} at {a}");
                        right(&what, &made, want, 1e-6, Class::Solid);
                    }
                    Err(e) => {
                        // (the sheets are stitched at 0.01, so a pole nearer than that is the rim's)
                        assert!(hair < 1e-2, "seam {turn} at {a}: {e}");
                        assert_ne!(e.kind(), ErrorKind::Defect, "seam {turn} at {a}: {e}");
                    }
                }
            }
        }
    }
}

/// A pocket: a ball of 10 taken out of a block, open at the block's side `x = h`. The round face is
/// turned inside out: moved by `d` it is a ball of `10 - d`, the side at `h + d`.
#[test]
fn a_pockets_rim_passes_over_its_poles() {
    let doc = Document::default();
    for turn in TURNS {
        for h in [4.0, 0.0, -4.0] {
            let at = Frame::new(
                Point3::new(h - 30.0, -15.0, -15.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let block = scx_make::block(&at, [mm(30.0); 3], &mut PlainCx::new().cx(&doc)).unwrap();
            let body = scx_boolean::boolean(
                &block.body,
                &ball_turned(turn),
                scx_boolean::BooleanOp::Subtract,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            let open = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Sphere(_) => true,
                Surface::Plane(p) => {
                    p.frame().z().as_vec().x.abs() > 0.5 && (p.frame().origin().x - h).abs() < 1e-6
                }
                _ => false,
            };
            let faces: Vec<_> = body.faces().filter(open).map(scx_brep::Face::id).collect();
            assert_eq!(faces.len(), 2);
            for d in [1.0, -1.0, 4.0, -4.0, 5.0, -5.0] {
                let (r, a) = (10.0 - d, h + d);
                if a.abs() >= r {
                    continue;
                }
                let want = 2.0 * PI * r * (r + a) + 900.0 - PI * (r * r - a * a);
                let asks: Vec<_> = faces.iter().map(|&f| (f, d)).collect();
                each_way(&body, &asks, |how, made| {
                    let what = format!("seam {turn} at {h} by {d} {how}");
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    right(&what, &made, want, 1e-9, Class::Sheet);
                });
            }
        }
    }
}

/// Balls of 10 and 14 joined, their middles 9 apart along x: by -3 and -4.5 the rim has gone over the
/// smaller one's poles.
#[test]
fn two_joined_balls_rim_passes_over_a_pole() {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let at = Frame::new(Point3::new(9.0, 0.0, 0.0), z, x).unwrap();
    let other = scx_make::sphere(&at, mm(14.0), &mut PlainCx::new().cx(&doc)).unwrap();
    for turn in TURNS {
        let body = scx_boolean::boolean(
            &ball_turned(turn),
            &other.body,
            scx_boolean::BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
        for d in [1.0, -1.0, -3.0, -4.5] {
            let (r, s) = (10.0 + d, 14.0 + d);
            let x = (r * r - s * s + 81.0) / 18.0;
            let want = 2.0 * PI * (r * (r + x) + s * (s + 9.0 - x));
            let asks: Vec<_> = all.iter().map(|&f| (f, d)).collect();
            each_way(&body, &asks, |how, made| {
                let what = format!("seam {turn} by {d} {how}");
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                right(&what, &made, want, 1e-9, Class::Solid);
            });
        }
    }
}

/// A slice of a ball, 5 thick from `x = h` down: two rims, either of which may go over the poles.
#[test]
fn a_slices_two_rims_pass_over_the_poles() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    for turn in TURNS {
        for h in [4.0, 2.0, -1.0] {
            let (body, all) = cut_ball(turn, &[(x, h), (-x, 5.0 - h)]);
            for d in [1.0, -1.0, -2.0, 3.0] {
                let (r, a, b) = (10.0 + d, h + d, h - 5.0 - d);
                let want = 2.0 * PI * r * (a - b) + PI * (2.0 * r * r - a * a - b * b);
                let asks: Vec<_> = all.iter().map(|&f| (f, d)).collect();
                each_way(&body, &asks, |how, made| {
                    let what = format!("seam {turn} at {h} by {d} {how}");
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    right(&what, &made, want, 1e-9, Class::Solid);
                });
            }
        }
    }
}

/// The area of a disc of radius `r` on the side `y <= b` of a line.
fn segment(r: f64, b: f64) -> f64 {
    let b = b.clamp(-r, r);
    PI * r * r - (r * r * fmath::acos(b / r) - b * (r * r - b * b).sqrt())
}

/// The area of a ball of `r` about the origin where `x <= a` and `y <= b`, by latitudes.
fn two_sided(r: f64, a: f64, b: f64) -> f64 {
    let n = 400_000;
    let mut sum = 0.0;
    for i in 0..n {
        let z = r * fmath::cos((f64::from(i) + 0.5) / f64::from(n) * PI);
        let w = (r * r - z * z).sqrt();
        // the angles where x <= a, as an arc about pi, and where y <= b, about 3 pi / 2
        let (p, q) = (
            PI - fmath::acos((a / w).clamp(-1.0, 1.0)),
            PI - fmath::acos((b / w).clamp(-1.0, 1.0)),
        );
        let mut shared = 0.0;
        for k in [-1.0, 0.0, 1.0] {
            let c = 1.5 * PI + k * 2.0 * PI;
            shared += ((PI + p).min(c + q) - (PI - p).max(c - q)).max(0.0);
        }
        sum += shared * w * r;
    }
    sum * PI / f64::from(n)
}

/// A ball cut by `x <= a` and `y <= b`, whose flats share an edge where the two cuts cross: joined
/// with the right area wherever its seam lies, or, where a pole comes into the round face or leaves
/// it, refused by the edge.
#[test]
fn a_ball_cut_twice_is_joined_or_refused_by_its_edge() {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    for turn in TURNS {
        for (a, b) in [
            (0.0, 0.0),
            (3.0, 3.0),
            (-3.0, 3.0),
            (-3.0, -3.0),
            (8.0, 8.0),
        ] {
            let (body, all) = cut_ball(turn, &[(x, a), (y, b)]);
            for d in [1.0, -1.0, 4.0, -4.0] {
                let what = format!("seam {turn} at {a} and {b} by {d}");
                let (r, p, q) = (10.0 + d, a + d, b + d);
                let flat = |a: f64, b: f64| segment((r * r - a * a).max(0.0).sqrt(), b);
                let want = two_sided(r, p, q) + flat(p, q) + flat(q, p);
                // the poles are on the same side of both cuts as before
                let stays = a * p > 0.0 && b * q > 0.0;
                match moved(&body, &all, d) {
                    Ok(made) => right(&what, &made, want, 1e-5, Class::Solid),
                    Err(e) => {
                        assert_ne!(e.kind(), ErrorKind::Defect, "{what}: {e}");
                        assert!(!stays || p * p + q * q > r * r || a > 7.0, "{what}: {e}");
                    }
                }
            }
        }
    }
}

/// The same cut balls with every face on its exact spline: joined with the same area, or refused by
/// name. Most are refused: a ball's spline is not read as a ball here yet.
#[test]
fn a_cut_ball_of_splines_is_joined_alike_or_refused_by_name() {
    for turn in TURNS {
        for (n, h) in [
            (Vec3::new(1.0, 0.0, 0.0), 4.0),
            (Vec3::new(1.0, 0.0, 0.0), -4.0),
            (Vec3::new(0.0, 0.0, 1.0), 4.0),
        ] {
            let (body, _) = cut_ball(turn, &[(n, h)]);
            let body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
            let all: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
            for d in [1.0, -1.0, -5.0, 5.0] {
                let (r, a) = (10.0 + d, h + d);
                let want = 2.0 * PI * r * (r + a) + PI * (r * r - a * a);
                let what = format!("seam {turn} along {n:?} at {h} by {d}");
                match moved(&body, &all, d) {
                    Ok(made) => right(&what, &made, want, 1e-5, Class::Solid),
                    Err(e) => {
                        assert_ne!(e.kind(), ErrorKind::Defect, "{what}: {e}");
                    }
                }
            }
        }
    }
}

/// Work and stops on a ball whose poles leave the face: exactly what the call reports is enough, less
/// ends as spent, and a stop as itself.
#[test]
fn a_cut_balls_joint_is_paid_for_and_stops() {
    let doc = Document::default();
    let (body, all) = cut_ball(0.6131, &[(Vec3::new(1.0, 0.0, 0.0), 4.0)]);
    let asks: Vec<_> = all.iter().map(|&f| (f, mm(-5.0))).collect();
    let run = |grant: u64, stopped: bool| {
        let (settings, stop) = (Settings::new().with_budget(grant), Stop::new());
        if stopped {
            stop.set();
        }
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        offset_sheets_with(&body, &asks, SheetCorners::Extended, 1e-2, &mut cx)
    };
    let all = run(u64::MAX, false).unwrap().done.report.work;
    assert_eq!(run(all, false).unwrap().done.report.work, all);
    for grant in (1..all).step_by(7).chain([all - 1]) {
        let e = run(grant, false).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {all}: {e}");
    }
    assert_eq!(
        run(u64::MAX, true).unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}

/// The edges of `body` between a round face and a flat one.
fn rim_edges(body: &Brep) -> BTreeSet<EdgeId> {
    let round = |f: FaceId| matches!(body.face(f).unwrap().surface(), Surface::Sphere(_));
    let between = |e: &scx_brep::Edge<'_>| {
        let on: Vec<bool> = e.fins().map(|f| round(f.face)).collect();
        on.len() == 2 && on[0] != on[1]
    };
    body.edges()
        .filter(between)
        .map(scx_brep::Edge::id)
        .collect()
}

/// A ball's rim on one flat is as many edges as the ball's seam makes of it where it lies after the move:
/// two arcs become one edge, one edge two, and with both poles on the rim two arcs meet there. The
/// report's warnings name the edges the result has.
#[test]
fn a_cut_balls_rim_is_cut_where_its_seam_now_lies() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    for (h, d, edges) in [
        (4.0, -5.0, [2, 1]),
        (-4.0, 5.0, [1, 2]),
        (4.0, -4.0, [2, 2]),
    ] {
        let (body, all) = cut_ball(0.6131, &[(x, h)]);
        assert_eq!(rim_edges(&body).len(), edges[0], "at {h}");
        let asks: Vec<_> = all.iter().map(|&f| (f, d)).collect();
        each_way(&body, &asks, |how, made| {
            let what = format!("at {h} by {d} {how}");
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let (r, a) = (10.0 + d, h + d);
            let want = 2.0 * PI * r * (r + a) + PI * (r * r - a * a);
            right(&what, &made, want, 1e-9, Class::Solid);
            let out = &made.done.body;
            let rim = rim_edges(out);
            assert_eq!(rim.len(), edges[1], "{what}");
            // the stitch says of each rim edge that it joined it, and nothing of an edge that is gone
            let mut joined = BTreeSet::new();
            for w in &made.done.report.warnings {
                let there = match w.entity {
                    Entity::Edge(e) => out.edge(e).is_some(),
                    Entity::Vertex(v) => out.vertex(v).is_some(),
                    Entity::Face(f) => out.face(f).is_some(),
                    _ => true,
                };
                assert!(there, "{what}: {w:?}");
                if let (Entity::Edge(e), WarningKind::Coincident) = (w.entity, w.kind) {
                    joined.insert(e);
                }
            }
            assert_eq!(joined, rim, "{what}");
        });
    }
}
