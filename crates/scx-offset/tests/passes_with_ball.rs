// Written for solidcorex. Apache-2.0.
//! A level asked with a face that is no level (a ball, a dome), as `passes::squeezed` and
//! `passes::closes` read the move's events (rows PF3839 fix round and PF3848): the levels'
//! events are read alone and the other face moves on after, except where a join across a step
//! under the resolution could bring it under the resolution of the faces the landing changed.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use crate::in_plane::offset_faces;
use scx_brep::op::WarningKind;
use scx_brep::{Brep, Entity};
use scx_local::GapCause;
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause};

use crate::sc_b11::{
    chamfer, extrude_xy, face_at, mm, polygon, sound, sphere, union, vol, with_cx,
};

/// A chamfered step, z 0..20: a floor at y = 4 (x < 12), a wall at x = 12, a chamfer of 1
/// between them and a top at y = 10.
fn step() -> Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [12.0, 10.0],
            [12.0, 5.0],
            [11.0, 4.0],
            [0.0, 4.0],
        ]),
        0.0,
        20.0,
    )
}

/// The floor raised 2, past its chamfer, with a dome of radius 2 on the top asked 0.5: the
/// chamfer closes on the way and is taken out, the floor meets the wall, and the dome moves on
/// after; the closing deletion is not beside the dome, so nothing declines it. Volume: the
/// raised step and the half ball of 2.5, exact. (Refused `TopologyChanges` before PF3839.)
#[test]
fn a_floor_raised_past_its_chamfer_with_a_dome_on_the_top_builds() {
    let b = union(&step(), &sphere([24.0, 10.0, 10.0], 2.0));
    let floor = face_at(&b, [6.0, 4.0, 10.0]);
    let dome = face_at(&b, [24.0, 12.0, 10.0]);
    let chamfered = face_at(&b, [11.5, 4.5, 10.0]);
    let made =
        with_cx(|cx| offset_faces(&b, &[(floor, mm(2.0)), (dome, mm(0.5))], Join::Extend, cx))
            .unwrap();
    sound("floor and dome", &made.body);
    let truth = 5040.0 + 2.0 / 3.0 * PI * 2.5 * 2.5 * 2.5;
    let v = vol(&made.body);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} vs {truth}");
    // The chamfer closes 1 up, and the edge now stands 2 up: the floor's plane and the wall meet
    // `1 / sqrt 2` off the chamfer's (Brett's D128, row PF7500).
    let [w] = made.report.warnings.as_slice() else {
        panic!("{:?}", made.report)
    };
    assert_eq!(w.entity, Entity::Face(chamfered));
    let WarningKind::FaceUsedUp {
        at: [x, y, _],
        after: Some(after),
        others: 0,
        ..
    } = w.kind
    else {
        panic!("{w:?}")
    };
    for (got, want) in [(x, 12.0), (y, 6.0), (after, 1.0)] {
        assert!((got.mm() - want).abs() < 1e-9, "{w:?}");
    }
}

/// A block's top lowered 2 past its two chamfers of 1, with a ball lump asked 0.5 (row
/// PF3848): `passes::closes` reads the levels alone as `squeezed` does, so the lens route
/// leaves the closing chamfers to the events; the block is 20 x 8 x 20 and the ball of 3.5,
/// exact. Refused `TopologyChanges` on main; the top alone built.
#[test]
fn a_top_lowered_past_its_chamfers_with_a_ball_asked_builds() {
    let blk = extrude_xy(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]]),
        0.0,
        20.0,
    );
    let blk = chamfer(&blk, &[[0.0, 10.0, 10.0], [20.0, 10.0, 10.0]], 1.0);
    let b = union(&blk, &sphere([40.0, 5.0, 10.0], 3.0));
    let top = face_at(&b, [10.0, 10.0, 10.0]);
    let ball = face_at(&b, [43.0, 5.0, 10.0]);
    let made =
        with_cx(|cx| offset_faces(&b, &[(top, mm(-2.0)), (ball, mm(0.5))], Join::Extend, cx))
            .unwrap();
    sound("top and ball", &made.body);
    let truth = 3200.0 + 4.0 / 3.0 * PI * 3.5 * 3.5 * 3.5;
    let v = vol(&made.body);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} vs {truth}");
}

/// The step bar of `warnings_carried` (riser 3 zones) with a ball of radius 3 six zones above
/// its tread, tread and ball asked 2.5 zones (PF3839 fix round): the tread's landing joins
/// across the half zone left of the riser, lifting the tread half a zone past its ask, and the
/// ball moved after would come within half a zone of it, where the asks made together leave a
/// zone. The ball reaches the faces the landing changes, so the events are not read and the
/// move is joined as one, which refuses as on main (before the fix: built, `ShellsTouch` on
/// the tread and the ball, no warning).
#[test]
fn a_ball_reaching_a_landing_joined_across_a_step_declines_the_landing() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let bar = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    let d = 2.5 * zone;
    let c = [15.0, 10.0 + 6.0 * zone + 3.0, 5.0];
    let b = union(&bar, &sphere(c, 3.0));
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let ball = face_at(&b, [18.0, c[1], 5.0]);
    match with_cx(|cx| offset_faces(&b, &[(tread, mm(d)), (ball, mm(d))], Join::Extend, cx)) {
        Ok(made) => sound("tread and ball", &made.body),
        // The riser is left half a zone tall: an edge of it is what goes.
        Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::Gap(GapCause::EdgeVanishes { edge })),
            ..
        })) => {
            let edge = b.edge(edge).unwrap();
            let tall = edge.start().point().distance(edge.end().point());
            assert!((tall - 3.0 * zone).abs() <= 1e-9, "{tall}");
        }
        Err(e) => panic!("{e:?}"),
    }
}

/// The step bar with a sloped underside running on past the tread's far end (a wedge from
/// (20, 9) to (60, 10) under it), a ball of radius 3 floating `g` zones beyond the tread's
/// far end, tread and ball asked 2.5 zones (PF3839 fix round 2). The landing's deletion runs
/// the sloped face on past its own box, 120 zones along x to the top's height; read from the
/// boxes before the deletion, the ball at 122.5 zones moved after came within the touch
/// allowance of that run-on and built `ShellsTouch` (Full-unclean). Each result refuses as
/// on main or builds Full-clean.
#[test]
fn a_ball_beyond_a_sloped_run_on_never_builds_unclean() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let bar = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 9.0],
            [60.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    let d = 2.5 * zone;
    for g in [121.5, 122.5, 125.0, 130.0] {
        let c = [63.0 + g * zone, 10.0 + 3.0 * zone, 5.0];
        let b = union(&bar, &sphere(c, 3.0));
        let tread = face_at(&b, [30.0, 10.0, 5.0]);
        let ball = face_at(&b, [c[0], c[1] + 3.0, 5.0]);
        match with_cx(|cx| offset_faces(&b, &[(tread, mm(d)), (ball, mm(d))], Join::Extend, cx)) {
            Ok(made) => sound(&format!("sloped run-on, ball at {g} zones"), &made.body),
            Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) => {}
            Err(e) => panic!("{g}: {e:?}"),
        }
    }
}
