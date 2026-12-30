// Written for solidcorex. Apache-2.0.
//! #1103. A pin chamfered to a point, its tip one millimetre inside a post.
//! Volumes from the independent integration in the report. The two percentages
//! near either end distinguish a missed change from an all-rim construction.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::TAU;

use scx_blend::{MadeBlend, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::sc::b5::{
    block, chain, chamfer_ask, close_abs, cut, edge_at, frame, mm, p3, round_ask, union, vol,
    with_cx, with_settings,
};

fn pin(seam: Vec3) -> Brep {
    let at = frame(p3(9.0, 0.0, 25.0), Vec3::X, seam);
    let rod = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(20.0), cx))
        .unwrap()
        .body;
    let end = edge_at(&rod, p3(9.0, 5.0, 25.0));
    with_cx(|cx| blend(&rod, &[chamfer_ask(vec![end], 5.0)], cx))
        .unwrap()
        .done
        .body
}

fn joined(post: Vec3, tip: Vec3) -> Brep {
    let at = frame(p3(0.0, 0.0, 0.0), Vec3::Z, post);
    let wall = with_cx(|cx| scx_make::cylinder(&at, mm(10.0), mm(50.0), cx))
        .unwrap()
        .body;
    union(&wall, &pin(tip))
}

fn check(body: &Brep, proofs: Proofs, r: f64, volume: f64, share: f64) {
    let settings = Settings::new().with_proofs(proofs);
    let what = format!("r {r}, {proofs:?}");
    let ask = round_ask(chain(body, &[p3(10.0, 0.0, 26.0)]), r);
    let result = with_settings(&settings, |cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let out = &result.done.body;
    let found = with_settings(&settings, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
    close_abs(vol(out), volume, 0.001, &what);
    // Read the contact from the solid's common arcs as well as the roll record.
    let mut angle = 0.0;
    let mut on_cone = false;
    for made in &result.made {
        match made.blend() {
            MadeBlend::OnEdge(roll) => {
                assert!(matches!(roll.rim_curve(), Curve::Circle(_)), "{what}");
                assert!(body.edge(roll.rim()).is_some(), "{what}");
                for u in out.face(made.face()).unwrap().uses() {
                    let edge = u.edge();
                    if let EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        interval,
                    } = edge.shape()
                        && (c.frame().origin() - p3(14.0, 0.0, 25.0)).length() < 1e-8
                        && (c.radius().mm() - 5.0).abs() < 1e-8
                    {
                        angle += interval.length();
                    }
                }
            }
            MadeBlend::Rolled(roll) => {
                on_cone |= roll
                    .supports()
                    .iter()
                    .any(|s| matches!(s.surface(), Surface::Cone(_)));
            }
            other => panic!("{what}: {other:?}"),
        }
    }
    assert_eq!(on_cone, share < 1.0, "{what}");
    close_abs(angle / TAU, share, 0.005, &what);
}

#[test]
fn the_ball_moves_from_cone_to_rim_and_back() {
    let body = joined(Vec3::X, Vec3::Y);
    close_abs(vol(&body), 17015.949631, 0.0001, "unrounded post");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (r, volume, share) in [
            (2.0, 17075.6726, 0.0),
            (2.34, 17102.8492, 0.0),
            (2.35, 17103.739, 0.05),
            (2.4, 17108.233, 0.15),
            (2.5, 17117.297, 0.25),
            (3.0, 17161.300, 0.53),
            (3.5, 17201.263, 0.78),
            (3.9, 17229.455, 1.0),
        ] {
            check(&body, proofs, r, volume, share);
        }
    }
}

#[test]
fn the_same_change_with_the_pin_seam_at_the_top() {
    let body = joined(Vec3::Y, Vec3::Z);
    check(&body, Proofs::Prove, 2.35, 17103.739, 0.05);
    check(&body, Proofs::Prove, 3.9, 17229.455, 1.0);
}

#[test]
fn the_flat_wall_keeps_its_circular_round() {
    let wall = block([-10.0, -20.0, 0.0], [10.0, 20.0, 50.0]);
    let body = union(&wall, &pin(Vec3::Y));
    close_abs(vol(&body), 41307.949741, 0.0001, "unrounded wall");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        check(&body, proofs, 3.99, 41618.718305, 1.0);
    }
}

/// What else the body holds is no part of the question: a bore down the post, a hole
/// through it well below the pin and one across the pin's shaft leave the round as it is.
#[test]
fn a_bored_and_drilled_post_takes_the_same_round() {
    let drill = |b: &Brep, at: [f64; 3], along: Vec3, r: f64, long: f64| {
        let side = if along == Vec3::Z { Vec3::X } else { Vec3::Z };
        let f = frame(p3(at[0], at[1], at[2]), along, side);
        let tool = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(long), cx))
            .unwrap()
            .body;
        cut(b, &tool)
    };
    let mut body = joined(Vec3::X, Vec3::Y);
    let whole = vol(&body);
    body = drill(&body, [0.0, 0.0, -1.0], Vec3::Z, 4.0, 52.0);
    body = drill(&body, [-11.0, 0.0, 6.0], Vec3::X, 2.0, 22.0);
    body = drill(&body, [25.0, 0.0, 15.0], Vec3::Z, 1.0, 20.0);
    let gone = whole - vol(&body);
    for (r, volume, share) in [
        (2.35, 17103.739, 0.05),
        (3.0, 17161.300, 0.53),
        (3.9, 17229.455, 1.0),
    ] {
        check(&body, Proofs::Prove, r, volume - gone, share);
    }
}

/// A small hole in the post inside the round's band is refused, not filled or forgotten.
#[test]
fn a_hole_under_the_round_is_not_lost() {
    let f = frame(p3(5.0, 0.0, 27.2), Vec3::X, Vec3::Z);
    let tool = with_cx(|cx| scx_make::cylinder(&f, mm(0.2), mm(6.0), cx))
        .unwrap()
        .body;
    let body = cut(&joined(Vec3::X, Vec3::Y), &tool);
    let ask = round_ask(chain(&body, &[p3(10.0, 0.0, 26.0)]), 3.0);
    let got = with_cx(|cx| blend(&body, &[ask], cx));
    assert!(got.is_err(), "{:?}", got.map(|m| vol(&m.done.body)));
}

/// A budget that runs out on the way says so, at whatever step it does, and a stop ends it.
#[test]
fn a_spent_budget_or_a_stop_ends_the_round_of_a_post() {
    let body = joined(Vec3::X, Vec3::Y);
    let ask = [round_ask(chain(&body, &[p3(10.0, 0.0, 26.0)]), 3.0)];
    let within = |settings: Settings, stopped: bool| {
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        blend(
            &body,
            &ask,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        )
    };
    let whole = within(Settings::new(), false).unwrap().done.report.work;
    let mut short = 0;
    for eighth in 0..8 {
        if let Err(e) = within(Settings::new().with_budget(whole * eighth / 8), false) {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{eighth}: {e}");
            short += 1;
        }
    }
    assert!(short > 1, "{short}");
    let e = within(Settings::new(), true).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e}");
}

/// A cube of 0.3 beside the pin, no part of it: under the round, by its height above the pin's
/// axis, it is in the way, over the round it stays a body of its own. At x = 10.65 the ball
/// passes 5.96 above that axis.
#[test]
fn a_body_beside_the_pin_is_in_the_way_or_stays() {
    for (z, stays) in [(27.5, false), (30.5, false), (34.0, true)] {
        let cube = block([10.5, -0.15, z - 0.15], [10.8, 0.15, z + 0.15]);
        let body = union(&joined(Vec3::X, Vec3::Y), &cube);
        assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 2, "{z}");
        let ask = round_ask(chain(&body, &[p3(10.0, 0.0, 26.0)]), 3.0);
        match with_cx(|cx| blend(&body, &[ask], cx)) {
            Ok(made) if stays => {
                let out = &made.done.body;
                assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 2, "{z}");
                close_abs(vol(out), 17161.300 + 0.027, 0.001, "beside");
                let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
                assert!(found.is_clean(), "{z}: {found:?}");
            }
            Err(scx_blend::InsertError::InTheWay { .. }) if !stays => {}
            got => panic!("{z}: {:?}", got.map(|m| vol(&m.done.body))),
        }
    }
}

/// The post with `n` shallow holes in its foot, away from the pin.
fn pitted(n: u32) -> Brep {
    let mut body = joined(Vec3::X, Vec3::Y);
    for i in 0..n {
        let [x, y] = [i % 8, i / 8].map(|k| 1.5 * f64::from(k) - 5.25);
        let f = frame(p3(x, y, -1.0), Vec3::Z, Vec3::X);
        let pit = with_cx(|cx| scx_make::cylinder(&f, mm(0.5), mm(2.0), cx))
            .unwrap()
            .body;
        body = cut(&body, &pit);
    }
    body
}

/// Features that have nothing to do with the pin are paid for, at one price each, where the
/// round is the pin's own (3) and where the pin declines late, its round staying on the cone
/// (0.5). A call never spends more than its grant: what is too little says so, and what a
/// decline read is not granted again to the round after it.
#[test]
fn what_else_the_post_holds_is_paid_for_once() {
    for r in [3.0, 0.5] {
        let work = |n: u32| {
            let body = pitted(n);
            let ask = [round_ask(chain(&body, &[p3(10.0, 0.0, 26.0)]), r)];
            let within = |grant: Option<u64>| {
                let settings = grant.map_or_else(Settings::new, |g| Settings::new().with_budget(g));
                with_settings(&settings, |cx| blend(&body, &ask, cx)).map(|m| m.done.report.work)
            };
            let whole = within(None).unwrap();
            // the last step spends a share of what is left, so it may take less of a tight grant
            assert!(within(Some(whole)).unwrap() <= whole, "{r}, {n}");
            // About a twentieth of it ends in the stitch, on one edge's share.
            for part in [0, 4, 5, 6, 7, 9, 12, 30, 60, 90, 115] {
                let e = within(Some(whole * part / 120)).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{r}, {n}, {part}: {e}");
            }
            if r < 1.0 && n == 0 {
                let e = within(Some(whole - 1)).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{e}");
            }
            whole
        };
        let [none, once, twice] = [0, 16, 32].map(work);
        let (one, two) = (once - none, twice - once);
        assert!(one >= 16 * 8, "{r}: {none} {once} {twice}");
        assert!(two <= one + one / 2, "{r}: {none} {once} {twice}");
    }
}

/// Cavities in the post that have nothing to do with the pin, each with its own shells, stay as
/// they are, and twice as many cost about twice as much more.
#[test]
fn cavities_in_the_post_stay_and_are_paid_for_once() {
    let work = |n: u32| {
        let mut body = joined(Vec3::X, Vec3::Y);
        for i in 0..n {
            let [x, y] = [i % 4, i / 4].map(|k| 2.0 * f64::from(k) - 3.0);
            body = cut(&body, &block([x, y, 5.0], [x + 0.5, y + 0.5, 5.5]));
        }
        // the outside, the post and the cavities
        assert_eq!(body.regions().len(), 2 + n as usize);
        let ask = round_ask(chain(&body, &[p3(10.0, 0.0, 26.0)]), 3.0);
        let made = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done;
        let out = &made.body;
        assert_eq!(out.regions().len(), 2 + n as usize);
        assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 1);
        close_abs(
            vol(out),
            17161.300 - 0.125 * f64::from(n),
            0.001,
            "cavities",
        );
        let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{n}: {found:?}");
        made.report.work
    };
    let [none, once, twice] = [0, 8, 16].map(work);
    let (one, two) = (once - none, twice - once);
    assert!(two <= one + one / 2, "{none} {once} {twice}");
}
