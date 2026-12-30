// Written for solidcorex. Apache-2.0.
//! `draft_faces` on a right prism whose drafted sides meet over the floor and consume the top
//! (research 74 CO30): the hip roof, two pyramids, an L whose arms close and a T whose bar and
//! stem close, each held to its closed-form volume, to its area (the floor plus the floor
//! over the sine of the draft, since every roof face has the same slope), to the check and to
//! a second run's bytes; a prism whose top survives is still the replacement's frustum, and
//! one whose ridges pass the top stays refused. Sides that close exactly on the top (task
//! `PF3214`) end in their apex or ridge there, the top gone. All of it alike where the prism's flat
//! faces are stored as nets, by exact proofs and by sampled ones (issue #1241).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use core::sync::atomic::{AtomicU32, Ordering};
use scx_brep::op::PlainCx;

use common::{class, doc, mm, plain, total_area, with_cx};
use scx_brep::op::{
    Cx, Done, Ended, Event, Mm, NoTrace, Proofs, Scratch, Settings, Trace, Warning, WarningKind,
};
use scx_brep::{Brep, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DraftAngle, Drafted, LocalError, LocalRefusal, ReplaceRefusal, draft_faces};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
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
            DraftAngle::FromPull(angle),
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

/// The prism `b` with sides `sides` with its flat faces stored as nets: every one, the two ends alone and the
/// sides alone.
fn copies(b: &Brep, sides: &[FaceId]) -> [(&'static str, Brep); 3] {
    let ends: Vec<FaceId> = (b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !sides.contains(f)))
    .collect();
    [("all", &[][..]), ("the ends", sides), ("the sides", &ends)].map(|(what, keep)| {
        let twin = scx_bodyq::nurbs_twin(b, keep).unwrap();
        assert_eq!(twin.rewritten.len() + keep.len(), b.faces().len(), "{what}");
        (what, twin.body)
    })
}

fn draft_by(b: &Brep, faces: &[FaceId], angle: f64, proofs: Proofs) -> Done<Drafted> {
    let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    draft_faces(
        b,
        faces,
        &floor(),
        UnitVec3::Z,
        DraftAngle::FromPull(angle),
        &mut cx,
    )
    .unwrap()
}

fn is_net(b: &Brep, f: FaceId) -> bool {
    matches!(b.face(f).unwrap().surface(), Surface::Nurbs(_))
}

/// Holds the draft of `sides` of each of [`copies`] to `made`, the draft of the prism `b` itself: the volume, the
/// faces and what is said, a full check with nothing found, and every face left on the kind of surface it had.
fn as_on_nets(b: &Brep, sides: &[FaceId], angle: f64, made: &Done<Drafted>) {
    let said = |w: &Warning| match w.kind {
        WarningKind::EndedShort {
            at,
            reached: Some(h),
            asked,
            lost,
            what: Ended::Part,
        } => ("short", at, h, asked, lost, None),
        WarningKind::FaceUsedUp {
            at,
            after: Some(h),
            clear: Some(clear),
            others: 0,
        } => ("used up", at, h, clear, None, Some(w.entity)),
        _ => panic!("{w:?}"),
    };
    let near = |a: Mm, b: Mm| (a.mm() - b.mm()).abs() < 1e-9;
    for (which, copy) in copies(b, sides) {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{which}, {proofs:?}");
            let done = draft_by(&copy, sides, angle, proofs);
            close(vol(&done.body), vol(&made.body));
            let check = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
            assert!(check.is_clean(), "{what}: {:?}", check.list);
            assert_eq!(check.class, Class::Solid, "{what}");
            let faces = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
            assert_eq!(faces(&done.body), faces(&made.body), "{what}");
            for f in faces(&done.body) {
                assert_eq!(is_net(&done.body, f), is_net(&copy, f), "{what}: {f:?}");
            }
            assert_eq!(
                done.changes.faces.removed, made.changes.faces.removed,
                "{what}"
            );
            // sampled proofs also name what they leave owed
            let mut got = done.report.warnings.clone();
            got.retain(|w| !matches!(w.kind, WarningKind::Decided { .. }));
            let want = &made.report.warnings;
            assert_eq!(got.len(), want.len(), "{what}: {got:?}");
            for (g, w) in got.iter().map(said).zip(want.iter().map(said)) {
                assert_eq!((g.0, g.4, g.5), (w.0, w.4, w.5), "{what}");
                let places = g.1.iter().zip(w.1).all(|(&a, b)| near(a, b));
                assert!(
                    places && near(g.2, w.2) && near(g.3, w.3),
                    "{what}: {g:?} {w:?}"
                );
            }
        }
    }
}

/// Drafts every side of the prism over `pts` by `angle`, and holds the roof to `want`, to its
/// area, to `faces` faces, to the check and to a second run's bytes, and its spline copies' to it.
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
    as_on_nets(&b, &sides, angle, &done);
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

/// A 10 x 10 block about the z axis, its sides leaned in by 20 degrees about the floor (issue #1241). They meet
/// at 5 / tan 20 = 13.737387: a block 50 high is a pyramid of 100 / 3 times that, 457.912903, with its top lost
/// under its end; one just that high has its top used up. One 0.001 lower keeps a top 2 * 0.001 * tan 20 wide.
#[test]
fn a_block_s_walls_meet_alike_on_planes_and_on_nets() {
    let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
    let peak = 5.0 / fmath::tan(20.0 * DEG);
    for (high, short) in [(50.0, true), (peak, false)] {
        let done = roof(&square, high, 20.0 * DEG, 100.0 * peak / 3.0, 5);
        close(vol(&done.body), 457.912_903_242_437);
        let [w] = done.report.warnings[..] else {
            panic!("{:?}", done.report.warnings)
        };
        let (at, reached) = match w.kind {
            WarningKind::EndedShort {
                at,
                reached: Some(reached),
                ..
            } if short => (at, reached),
            WarningKind::FaceUsedUp {
                at,
                after: Some(after),
                ..
            } if !short => (at, after),
            _ => panic!("{high}: {w:?}"),
        };
        close(reached.mm(), peak);
        for (x, y) in at.iter().zip([0.0, 0.0, peak]) {
            assert!((x.mm() - y).abs() < 1e-9, "{at:?}");
        }
        assert_eq!(done.changes.faces.removed.len(), 1);
    }
    let (b, sides) = prism(&square, peak - 0.001);
    let done = draft(&b, &sides, 20.0 * DEG).unwrap();
    let top = 2.0 * 0.001 * fmath::tan(20.0 * DEG);
    close(vol(&done.body), (100.0 * peak - top * top * 0.001) / 3.0);
    assert_eq!(
        (done.body.faces().len(), done.report.warnings.len()),
        (6, 0)
    );
    as_on_nets(&b, &sides, 20.0 * DEG, &done);
}

/// Sides that end the resolution, 0.00001, under where they meet keep the top they leave, twice that times the
/// tangent wide: as much as the resolution stays, and only a thinner one goes (ruling D190).
#[test]
fn a_top_the_resolution_under_the_meeting_stays() {
    let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
    for angle in [30.0 * DEG, 45.0 * DEG] {
        let peak = 5.0 / fmath::tan(angle);
        for (gap, faces) in [(0.000_01, 6), (0.000_001, 5)] {
            let (b, sides) = prism(&square, peak - gap);
            let done = draft(&b, &sides, angle).unwrap();
            close(vol(&done.body), 100.0 * peak / 3.0);
            assert_eq!(done.body.faces().len(), faces, "{angle} {gap}");
            let used = |w: &Warning| matches!(w.kind, WarningKind::FaceUsedUp { .. });
            let said = done.report.warnings.iter().filter(|w| used(w)).count();
            assert_eq!((said, done.report.warnings.len()), (6 - faces, 6 - faces));
            as_on_nets(&b, &sides, angle, &done);
        }
    }
}

/// The prism `b`, 10 by 10 about `by` along x and 50 high, its top on a flat net of `n` by `n` points.
fn with_lid(b: &Brep, n: u32, by: f64) -> Brep {
    let top = b.faces().find(|f| {
        f.outward_flat()
            .is_some_and(|(o, n)| n.z > 0.5 && o.z > 1.0)
    });
    let top = top.unwrap().id();
    let along = |i: u32| -5.0 + 10.0 * f64::from(i) / f64::from(n - 1);
    let points = (0..n * n).map(|k| [along(k / n) + by, along(k % n), 50.0]);
    let knots = || {
        let last = f64::from(n - 1);
        let inner = (0..n).map(f64::from);
        let all = [0.0].into_iter().chain(inner).chain([last]).collect();
        scx_nurbs::KnotVector::new(1, all).unwrap()
    };
    let points = Net::new(n as usize, n as usize, points.collect()).unwrap();
    let net = NurbsSurface::new(knots(), knots(), points, None).unwrap();
    let net = Surface::Nurbs(std::sync::Arc::new(net));
    let doc = doc();
    let mut d = b.edit();
    let round = d.face(top).unwrap().record().loops[0].uses.iter();
    let round: Vec<_> = round.map(|u| (u.edge, u.sense)).collect();
    let loops = d.exact_loops(&net, &[round], &doc).unwrap();
    d.edit_face(top, |f| {
        f.surface = net;
        f.loops = loops;
    });
    d.finish(&doc).unwrap().0
}

/// The draft pays for the points of the nets it reads before it reads them: a top written on many more
/// points costs more work by those points, and a budget short of them ends the draft as spent.
#[test]
fn a_draft_to_a_point_pays_for_the_nets_it_reads() {
    let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
    let (b, sides) = prism(&square, 50.0);
    let run = |b: &Brep, budget: Option<u64>| {
        let mut settings = Settings::new();
        if let Some(units) = budget {
            settings = settings.with_budget(units);
        }
        let doc = doc();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        draft_faces(
            b,
            &sides,
            &floor(),
            UnitVec3::Z,
            DraftAngle::FromPull(20.0 * DEG),
            &mut cx,
        )
    };
    let (few, many) = (with_lid(&b, 2, 0.0), with_lid(&b, 200, 0.0));
    let work = |b: &Brep| run(b, None).unwrap().report.work;
    let (less, more) = (work(&few), work(&many));
    assert!(more >= less + 200 * 200 - 2 * 2, "{less} {more}");
    let e = run(&many, Some(20_000)).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    assert!(run(&few, Some(20_000)).is_ok());
}

/// Two blocks whose tops are written on 200 by 200 points each, all their sides drafted at once: every roof
/// is read on what the one before it left. A budget that pays for one top does not pay for two, one a unit
/// short of the work reported ends the draft as spent, and just that work is enough. A stop as the second roof
/// begins ends it with no more than the first one's cost.
#[test]
fn the_roofs_of_two_blocks_are_on_one_budget() {
    let lid = |by: f64| {
        let square = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]];
        let square = square.map(|[x, y]| [x + by, y]);
        let (b, _) = prism(&square, 50.0);
        with_lid(&b, 200, by)
    };
    let doc = doc();
    let (one, other) = (lid(0.0), lid(30.0));
    let two = scx_brep::compound(&[&one, &other], &doc).unwrap().0;
    let run = |b: &Brep, grant: u64, stop: &Stop, trace: &dyn Trace| {
        let upright = |f: &scx_brep::Face<'_>| {
            let at = f.uses().map(|u| u.start().point().z);
            at.clone().any(|z| z < 1.0) && at.clone().any(|z| z > 1.0)
        };
        let sides: Vec<FaceId> = b.faces().filter(upright).map(scx_brep::Face::id).collect();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
        let angle = DraftAngle::FromPull(20.0 * DEG);
        let made = draft_faces(b, &sides, &floor(), UnitVec3::Z, angle, &mut cx);
        (made, scratch.charged(), scratch.unreported())
    };
    let free = |b: &Brep| {
        let (made, charged, _) = run(b, u64::MAX, &Stop::new(), &NoTrace);
        let made = made.unwrap();
        assert_eq!(made.report.work, charged);
        (made.report.work, made.body.faces().len())
    };
    let ((single, five), (both, ten)) = (free(&one), free(&two));
    assert_eq!((five, ten), (5, 10));
    assert!(single > 40_000 && both > 80_000, "{single} {both}");
    for grant in [single, both - 1] {
        let (made, charged, told) = run(&two, grant, &Stop::new(), &NoTrace);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{grant}");
        assert!(charged > grant && told > grant, "{grant}: {charged} {told}");
    }
    assert_eq!(
        run(&two, both, &Stop::new(), &NoTrace)
            .0
            .unwrap()
            .report
            .work,
        both
    );
    let stop = Stop::new();
    let second = StopAt(&stop, AtomicU32::new(2));
    let (made, charged, told) = run(&two, u64::MAX, &stop, &second);
    assert_eq!(made.unwrap_err().kind(), ErrorKind::Cancelled);
    assert_eq!((charged, told), (single, single));
}

/// Sets the stop when the front of that many lumps has begun.
struct StopAt<'a>(&'a Stop, AtomicU32);

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("draft: roof") && self.1.fetch_sub(1, Ordering::Relaxed) == 1 {
            self.0.set();
        }
    }
}

/// A block with an arm, two of its walls in one plane either side of the arm, a long way out on nets: once
/// the arm has closed the two run on side by side, and where they meet is only their rounding. Such a front
/// makes no body whose faces run over each other: it is refused, or it is the right body.
#[test]
fn walls_in_one_plane_either_side_of_an_arm_make_no_crossed_faces() {
    let pts = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 8.0],
        [44.0, 8.0],
        [44.0, 14.0],
        [30.0, 14.0],
        [30.0, 30.0],
        [0.0, 30.0],
    ];
    let at = Point3::new(1e5, -7e4, 3e4);
    let frame = Frame::new(at, Vec3::new(1.0, 2.0, 2.5), Vec3::new(2.0, -1.0, 0.0)).unwrap();
    for (degrees, under) in [(5.0, 0.0), (5.0, 5e-6), (20.0, 5e-6), (20.0, 0.0)] {
        let angle = degrees * DEG;
        let high = 15.0 / fmath::tan(angle) - under;
        let outer: Vec<Segment> = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(outer, vec![], doc().resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(high));
        let made = with_cx(|cx| scx_make::extrude(&region, &frame, span, cx)).unwrap();
        let sides = made.faces.walls[0].clone();
        let nets = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body;
        let floor = Plane::new(frame);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match draft_faces(
                &nets,
                &sides,
                &floor,
                frame.z(),
                DraftAngle::FromPull(angle),
                &mut cx,
            ) {
                Ok(done) => {
                    let found =
                        with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full)).unwrap();
                    assert!(found.is_clean(), "{degrees} {under}: {:?}", found.list);
                }
                Err(e) => assert!(
                    matches!(e, LocalError::Unsupported(_) | LocalError::Refused(_)),
                    "{degrees} {under}: {e:?}"
                ),
            }
        }
    }
}
