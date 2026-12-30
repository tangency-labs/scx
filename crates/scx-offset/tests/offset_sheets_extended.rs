// Written for solidcorex. Apache-2.0.
//! Offset sheets brought to meet across the sharp edges their faces share
//! (`SheetCorners::Extended`, scx#3136), against closed forms.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    NotJoined, OffsetSheets, OffsetSheetsError, SheetCorners, offset_sheets, offset_sheets_with,
};
use scx_planar::{Polycurve, Region, Segment};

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
