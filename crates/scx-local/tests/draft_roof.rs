// Written for solidcorex. Apache-2.0.
//! `draft_faces` on a right prism whose drafted sides meet over the floor and consume the top
//! (research 74 CO30): the hip roof, two pyramids, an L whose arms close and a T whose bar and
//! stem close, each held to its closed-form volume, to its area (the floor plus the floor
//! over the sine of the draft, since every roof face has the same slope), to the check and to
//! a second run's bytes; a prism whose top survives is still the replacement's frustum, and
//! one whose ridges pass the top stays refused. Sides that close exactly on the top (task
//! `PF3214`) end in their apex or ridge there, the top gone.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, plain, total_area, with_cx};
use scx_brep::op::{Done, Ended, Mm, WarningKind};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::Class;
use scx_local::{Drafted, LocalError, LocalRefusal, ReplaceRefusal, draft_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Plane;

const DEG: f64 = PI / 180.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn floor() -> Plane {
    Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap())
}

fn draft(b: &Brep, faces: &[FaceId], angle: f64) -> Result<Done<Drafted>, LocalError> {
    with_cx(|cx| {
        draft_faces(
            b,
            faces,
            &floor(),
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(angle),
            cx,
        )
    })
}

/// The prism over `pts` (counter-clockwise), `h` high: its body and its sides.
fn prism(pts: &[[f64; 2]], h: f64) -> (Brep, Vec<FaceId>) {
    let outer: Vec<Segment> = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let sides = m.faces.walls[0].clone();
    (m.body, sides)
}

fn floor_area(pts: &[[f64; 2]]) -> f64 {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
        / 2.0
}

/// Drafts every side of the prism over `pts` by `angle`, and holds the roof to `want`, to its
/// area, to `faces` faces, to the check and to a second run's bytes.
fn roof(pts: &[[f64; 2]], h: f64, angle: f64, want: f64, faces: usize) -> Done<Drafted> {
    let (b, sides) = prism(pts, h);
    let done = draft(&b, &sides, angle).unwrap();
    close(vol(&done.body), want);
    let f = floor_area(pts);
    close(total_area(&done.body), f * (1.0 + 1.0 / fmath::sin(angle)));
    assert_eq!(done.body.faces().len(), faces);
    assert_eq!(class(&done.body), Class::Solid);
    let again = draft(&b, &sides, angle).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

const T: [[f64; 2]; 8] = [
    [0.0, 0.0],
    [20.0, 0.0],
    [20.0, 4.0],
    [13.0, 4.0],
    [13.0, 16.0],
    [7.0, 16.0],
    [7.0, 4.0],
    [0.0, 4.0],
];

#[test]
fn a_box_drafted_past_its_top_is_the_hip_roof() {
    // b^2 (3a - b) / (12 tan theta), a = 30, b = 10: the sides keep their ids, the top goes.
    let (a, b, t) = (30.0, 10.0, fmath::tan(30.0 * DEG));
    let pts = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let done = roof(
        &pts,
        10.0,
        30.0 * DEG,
        b * b * (3.0 * a - b) / (12.0 * t),
        5,
    );
    let (_, sides) = prism(&pts, 10.0);
    for s in sides {
        assert!(done.body.face(s).is_some());
    }
    assert_eq!(done.body.vertices().len(), 6);
    assert_eq!(done.body.edges().len(), 9);
}

#[test]
fn a_square_closes_to_a_pyramid() {
    // Apex at 5 / tan 45 = 5: the floor times the height over 3.
    let pts = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let done = roof(&pts, 10.0, 45.0 * DEG, 100.0 * 5.0 / 3.0, 5);
    assert_eq!(done.body.vertices().len(), 5);
}

#[test]
fn an_l_whose_arms_close() {
    // Two hip roofs on the arms, 20 x 5 and 5 x 15 sharing the 5 x 5 corner whose valley
    // runs from the inner corner: 2125 sqrt 3 / 12 at 30 degrees.
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 5.0],
        [5.0, 5.0],
        [5.0, 15.0],
        [0.0, 15.0],
    ];
    roof(&pts, 8.0, 30.0 * DEG, 2125.0 * 3f64.sqrt() / 12.0, 7);
}

#[test]
fn a_t_whose_bar_and_stem_close() {
    // At 45 degrees the bar's ridges at 2 meet the stem, whose ridge closes at 3: 182.
    roof(&T, 8.0, 45.0 * DEG, 182.0, 9);
}

#[test]
fn a_top_that_survives_is_the_frustum() {
    // 10 degrees: the sides move in 10 tan 10 by the top, which stays (the replacement).
    let (a, b, h) = (30.0, 10.0, 10.0);
    let s = fmath::tan(10.0 * DEG);
    let pts = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let (body, sides) = prism(&pts, h);
    let done = draft(&body, &sides, 10.0 * DEG).unwrap();
    // The integral of (a - 2 s z)(b - 2 s z) over z in [0, h].
    let want = a * b * h - s * (a + b) * h * h + 4.0 * s * s * h * h * h / 3.0;
    close(vol(&done.body), want);
    assert_eq!(done.body.faces().len(), 6);
}

#[test]
fn ridges_that_reach_the_top_stay_refused() {
    // At 20 degrees the bar closes at 2 / tan 20 < 8 but the stem only at 3 / tan 20 > 8:
    // the top splits, which is not the roof's case.
    let (b, sides) = prism(&T, 8.0);
    match draft(&b, &sides, 20.0 * DEG) {
        Err(LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
            ..
        }))) => {}
        other => panic!("not the gap refusal: {:?}", other.map(|d| d.report.work)),
    }
}

#[test]
fn a_regular_hexagon_closes_to_its_apex() {
    // Six faces meet at once at the inradius r: the floor times r / tan 45 over 3.
    let pts: Vec<[f64; 2]> = (0..6)
        .map(|k| {
            let a = f64::from(k) * PI / 3.0;
            [5.0 * fmath::cos(a), 5.0 * fmath::sin(a)]
        })
        .collect();
    let r = 2.5 * 3f64.sqrt();
    let done = roof(&pts, 8.0, 45.0 * DEG, floor_area(&pts) * r / 3.0, 7);
    assert_eq!(done.body.vertices().len(), 7);
}

#[test]
fn sides_that_close_on_the_top_end_in_its_apex_or_ridge() {
    // Task `PF3214`: at 45 degrees a 10 x 10 floor closes to its apex at 5 and a 30 x 10 one to
    // its ridge at 5, both 5 high: the apex and the ridge lie on the top, which has no area
    // left and goes. The pyramid 100 5 / 3, 5 faces, 8 edges, 5 vertices; the hip roof
    // b^2 (3a - b) / (12 tan 45), 5 faces, 9 edges, 6 vertices.
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let done = roof(&square, 5.0, 45.0 * DEG, 100.0 * 5.0 / 3.0, 5);
    assert_eq!(done.body.edges().len(), 8);
    assert_eq!(done.body.vertices().len(), 5);
    let (a, b) = (30.0, 10.0);
    let long = [[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]];
    let done = roof(&long, 5.0, 45.0 * DEG, b * b * (3.0 * a - b) / 12.0, 5);
    assert_eq!(done.body.edges().len(), 9);
    assert_eq!(done.body.vertices().len(), 6);
}

#[test]
fn sides_that_close_just_past_the_top_keep_it() {
    // The 10 x 10 square 5 high drafted a little under 45 degrees: its sides close at
    // 5 / tan(a) = 5 + 1e-3, so a top about 2e-3 across is left, far past the zone: not the
    // roof but the replacement's frustum, 6 faces, `h / 3 (A0 + A1 + sqrt(A0 A1))`.
    let t = 5.0 / (5.0 + 1e-3);
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let (b, sides) = prism(&square, 5.0);
    let done = draft(&b, &sides, fmath::atan(t)).unwrap();
    let top = 10.0 - 2.0 * 5.0 * t;
    close(
        vol(&done.body),
        5.0 / 3.0 * (100.0 + top * top + 10.0 * top),
    );
    assert_eq!(done.body.faces().len(), 6);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A 10 x 10 x 50 box, four sides drafted about its floor (row `PF7500`, Brett's D128). Its
/// walls meet at 5 / tan of the draft: at 20 degrees 13.737 up, the top 36.263 short, one
/// warning. At `atan(5 / 50)` they meet on the top, which is used up and nothing is short.
/// At 5 degrees the top stands and nothing is said. An L with three peaks has one top, so one
/// warning, at the highest.
#[test]
fn a_lost_top_is_said_once() {
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let (b, sides) = prism(&square, 50.0);
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 50.0).abs() < 1e-9))
        .unwrap()
        .id();
    let near = |at: [Mm; 3], h: f64| {
        for (x, y) in at.iter().zip([5.0, 5.0, h]) {
            assert!((x.mm() - y).abs() < 1e-9, "{at:?}");
        }
    };
    let done = draft(&b, &sides, 20.0 * DEG).unwrap();
    let h = 5.0 / fmath::tan(20.0 * DEG);
    let [w] = done.report.warnings[..] else {
        panic!("{:?}", done.report.warnings)
    };
    let WarningKind::EndedShort {
        at,
        reached: Some(reached),
        asked,
        lost,
        what: Ended::Part,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    near(at, h);
    close(reached.mm(), h);
    close(asked.mm(), 50.0);
    assert_eq!(lost, Some(top));
    assert!(matches!(w.entity, Entity::Vertex(v)
        if (done.body.vertex(v).unwrap().point().z - h).abs() < 1e-9));
    assert_eq!(done.changes.faces.removed, [top]);

    let done = draft(&b, &sides, fmath::atan(0.1)).unwrap();
    let [w] = done.report.warnings[..] else {
        panic!("{:?}", done.report.warnings)
    };
    assert_eq!(w.entity, Entity::Face(top));
    let WarningKind::FaceUsedUp {
        at,
        after: Some(after),
        clear: Some(clear),
        others: 0,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    near(at, 50.0);
    close(after.mm(), 50.0);
    assert!(clear.mm() < 1e-9);

    let done = draft(&b, &sides, 5.0 * DEG).unwrap();
    assert_eq!(done.report.warnings, []);

    let l = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [16.0, 10.0],
        [16.0, 30.0],
        [0.0, 30.0],
    ];
    let (b, sides) = prism(&l, 50.0);
    let done = draft(&b, &sides, 45.0 * DEG).unwrap();
    let highest = done
        .body
        .vertices()
        .map(|v| v.point().z)
        .fold(0.0, f64::max);
    let [w] = done.report.warnings[..] else {
        panic!("{:?}", done.report.warnings)
    };
    assert!(
        matches!(w.kind, WarningKind::EndedShort { reached: Some(r), .. }
        if (r.mm() - highest).abs() < 1e-9)
    );
}

/// A U whose two arms are 10 wide and as high as each other at 45 degrees (5), its base 6
/// wide (3): one warning, on one arm's ridge at x = 5 or 35, not between them.
#[test]
fn a_lost_top_with_two_equal_ridges_is_said_on_one() {
    let u = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 30.0],
        [30.0, 30.0],
        [30.0, 6.0],
        [10.0, 6.0],
        [10.0, 30.0],
        [0.0, 30.0],
    ];
    let (b, sides) = prism(&u, 50.0);
    let done = draft(&b, &sides, 45.0 * DEG).unwrap();
    let [w] = done.report.warnings[..] else {
        panic!("{:?}", done.report.warnings)
    };
    let (WarningKind::EndedShort { at, .. }, Entity::Vertex(v)) = (w.kind, w.entity) else {
        panic!("{w:?}")
    };
    let peak = done.body.vertex(v).unwrap().point();
    let [x, y, z] = at.map(Mm::mm);
    close(z, 5.0);
    close(peak.z, 5.0);
    close(x, peak.x);
    assert!((x - 5.0).abs() < 1e-9 || (x - 35.0).abs() < 1e-9, "{x}");
    assert!(y > 5.0 && y < 25.0, "{y}");
}

/// An L with arms 10 wide drafted at 45 degrees: its ridge turns at (5, 5), from (35, 5) round
/// to (5, 35), all 5 up. The place is the middle of one of the two halves, not of the three
/// points, (15, 15), which is over the L's notch. Exactly 5 high the top is used up; 50 high
/// it is missed.
#[test]
fn a_lost_top_over_a_ridge_that_turns_is_shown_on_it() {
    let l = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [10.0, 10.0],
        [10.0, 40.0],
        [0.0, 40.0],
    ];
    for high in [5.0, 50.0] {
        let (b, sides) = prism(&l, high);
        let done = draft(&b, &sides, 45.0 * DEG).unwrap();
        let [w] = done.report.warnings[..] else {
            panic!("{:?}", done.report.warnings)
        };
        let at = match w.kind {
            WarningKind::FaceUsedUp { at, .. } if high == 5.0 => at,
            WarningKind::EndedShort { at, .. } if high == 50.0 => at,
            _ => panic!("{high}: {w:?}"),
        };
        let [x, y, z] = at.map(Mm::mm);
        close(z, 5.0);
        let on = |x: f64, y: f64| (x - 20.0).abs() < 1e-9 && (y - 5.0).abs() < 1e-9;
        assert!(on(x, y) || on(y, x), "{high}: {at:?}");
    }
}
