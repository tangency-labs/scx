// Written for solidcorex. Apache-2.0.
//! #1103. A pin chamfered to a point, its tip one millimetre inside a post.
//! Volumes from the independent integration in the report. The two percentages
//! near either end distinguish a missed change from an all-rim construction.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::TAU;

use scx_base::error::ErrorKind;
use scx_blend::{MadeBlend, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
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

fn plate() -> Brep {
    block([-10.0, -20.0, 0.0], [10.0, 20.0, 50.0])
}

/// Changing the pin's seam must not change its starting point or its inclination.
fn leaning(seam: Vec3) -> (Brep, scx_num::vector3d::Point3) {
    let (sin, cos) = scx_num::fmath::sincosd(1.0);
    let at = frame(p3(9.0, 0.0, 25.0), Vec3::new(cos, sin, 0.0), seam);
    let rod = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(20.0), cx))
        .unwrap()
        .body;
    let end = edge_at(&rod, p3(9.0, 0.0, 30.0));
    let tip = with_cx(|cx| blend(&rod, &[chamfer_ask(vec![end], 5.0)], cx))
        .unwrap()
        .done
        .body;
    (union(&plate(), &tip), p3(10.0, sin / cos, 25.0 + 1.0 / cos))
}

/// For the tilted pin the volume references are the flux of distance to the
/// plane times its outward normal, over the end, exposed shaft, cone and round,
/// plus the box. In each meridian bisect the angle of the pin normal on the rim
/// until the centre is r from the plane. On the round use the arc from the
/// plane normal to that normal: distance to the plane is r (1 - cos u).
/// Integrate in u, then by midpoint over 99000 equal angles in a half turn.
/// The two meridians where the normal changes kind also give the rim share.
#[test]
fn leaning_pin_changes_from_cone_to_rim_and_from_rim_to_shaft() {
    for seam in [Vec3::Y, Vec3::Z] {
        let (body, pick) = leaning(seam);
        let edges = chain(&body, &[pick]);
        for (r, volume, share, cone, shaft) in [
            (2.34, 41457.190071, 0.48667, true, false),
            (2.35, 41458.839161, 0.53349, true, false),
            (2.4, 41466.952134, 0.81436, true, false),
            (2.5, 41481.937671, 1.0, false, false),
            (3.0, 41539.335142, 1.0, false, false),
            (3.5, 41582.672200, 1.0, false, false),
            (3.99, 41618.628969, 0.51875, false, true),
            (4.0, 41619.331311, 0.49846, false, true),
            (4.5, 41656.282079, 0.0, false, true),
            (5.0, 41698.526121, 0.0, false, true),
        ] {
            let proofs = if seam == Vec3::Y {
                Proofs::Prove
            } else {
                Proofs::Sample
            };
            let settings = Settings::new().with_proofs(proofs);
            let what = format!("leaning pin {r} {proofs:?}");
            let ask = round_ask(edges.clone(), r);
            let got = with_settings(&settings, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let out = &got.done.body;
            let found =
                with_settings(&settings, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
            close_abs(vol(out), volume, 0.001, &what);
            let (mut on_cone, mut on_shaft, mut angle) = (false, false, 0.0);
            for made in &got.made {
                assert!(edges.contains(&made.edge()), "{what}");
                let origins = got.done.changes.faces.origins(made.face()).unwrap();
                assert!(
                    origins
                        .as_slice()
                        .contains(&scx_brep::Origin::Edge(made.edge())),
                    "{what}: {origins:?}"
                );
                match made.blend() {
                    MadeBlend::Rolled(roll) => {
                        for s in roll.supports() {
                            on_cone |= matches!(s.surface(), Surface::Cone(_));
                            on_shaft |= matches!(s.surface(), Surface::Cylinder(_));
                        }
                    }
                    MadeBlend::OnEdge(roll) => {
                        assert!(body.edge(roll.rim()).is_some());
                        for u in out.face(made.face()).unwrap().uses() {
                            if let EdgeShape::Curve {
                                curve: Curve::Circle(c),
                                interval,
                            } = u.edge().shape()
                                && (c.radius().mm() - 5.0).abs() < 1e-8
                            {
                                angle += interval.length();
                            }
                        }
                    }
                    other => panic!("{what}: {other:?}"),
                }
            }
            assert_eq!((on_cone, on_shaft), (cone, shaft), "{what}");
            close_abs(angle / TAU, share, 0.0001, &what);
        }
    }
}

#[test]
fn at_and_beyond_the_shaft_the_square_pin_matches_an_unchamfered_one() {
    let wall = plate();
    let at = frame(p3(9.0, 0.0, 25.0), Vec3::X, Vec3::Y);
    let rod = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(20.0), cx))
        .unwrap()
        .body;
    let plain = union(&wall, &rod);
    let tip = union(&wall, &pin(Vec3::Y));
    check(&tip, Proofs::Prove, 2.34, 41457.224685, 0.0);
    for (r, volume) in [
        (4.0, 41619.403035),
        (4.5, 41656.225834),
        (5.0, 41698.452593),
    ] {
        let straight = round_ask(chain(&plain, &[p3(10.0, 0.0, 30.0)]), r);
        let reference = with_cx(|cx| blend(&plain, &[straight], cx)).unwrap();
        let want = vol(&reference.done.body);
        close_abs(want, volume, 0.001, "plain pin");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let ask = round_ask(chain(&tip, &[p3(10.0, 0.0, 26.0)]), r);
            let made = with_settings(&settings, |cx| blend(&tip, &[ask], cx)).unwrap();
            let out = &made.done.body;
            let found =
                with_settings(&settings, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{r} {proofs:?}: {found:?}");
            assert_eq!(found.class, Class::Solid);
            assert!(!out.faces().any(|f| matches!(f.surface(), Surface::Cone(_))));
            close_abs(vol(out), want, 0.001, "covered tip");
        }
    }
}

#[test]
fn the_plane_round_respects_a_stop_a_short_grant_and_a_body_in_the_way() {
    let body = union(&plate(), &pin(Vec3::Y));
    let ask = [round_ask(chain(&body, &[p3(10.0, 0.0, 26.0)]), 4.5)];
    let work = with_cx(|cx| blend(&body, &ask, cx))
        .unwrap()
        .done
        .report
        .work;
    let short = Settings::new().with_budget(work / 2);
    let e = with_settings(&short, |cx| blend(&body, &ask, cx)).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    let stop = Stop::new();
    stop.set();
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        blend(&body, &ask, &mut cx).unwrap_err().kind(),
        ErrorKind::Cancelled
    );

    let obstacle = block([10.5, -0.15, 27.35], [10.8, 0.15, 27.65]);
    let blocked = union(&body, &obstacle);
    let request = round_ask(chain(&blocked, &[p3(10.0, 0.0, 26.0)]), 4.5);
    assert!(matches!(
        with_cx(|cx| blend(&blocked, &[request], cx)),
        Err(scx_blend::InsertError::InTheWay { .. })
    ));
}

/// A pin of radius 5 with a 45 degree tip 1 mm under the top of a plate at z = 0, leaning by
/// `lean` degrees; the whole part turned by `turn` degrees about (1, 2, 3) and moved by `off`.
fn placed(lean: f64, turn: f64, off: Vec3) -> (Brep, Vec<scx_brep::EdgeId>) {
    pinned((5.0, 1.0), lean, turn, off)
}

/// [`placed`] with a pin of radius `a`, its tip `deep` under the top of the plate.
fn pinned((a, deep): (f64, f64), lean: f64, turn: f64, off: Vec3) -> (Brep, Vec<scx_brep::EdgeId>) {
    let about = Vec3::new(1.0, 2.0, 3.0) * (1.0 / 14.0_f64.sqrt());
    let (s, c) = scx_num::fmath::sincosd(turn);
    let to = |v: Vec3| v * c + about.cross(v) * s + about * (about.dot(v) * (1.0 - c));
    let at = |v: Vec3| p3(0.0, 0.0, 0.0) + off + to(v);
    let size = [40.0, 40.0, 20.0].map(mm);
    let low = frame(at(Vec3::new(-20.0, -20.0, -20.0)), to(Vec3::Z), to(Vec3::X));
    let plate = with_cx(|cx| scx_make::block(&low, size, cx)).unwrap().body;
    let (sin, cos) = scx_num::fmath::sincosd(lean);
    let axis = Vec3::new(sin, 0.0, cos);
    let side = Vec3::new(cos, 0.0, -sin);
    let foot = frame(at(-axis * deep), to(axis), to(side));
    let rod = with_cx(|cx| scx_make::cylinder(&foot, mm(a), mm(20.0), cx))
        .unwrap()
        .body;
    let end = edge_at(&rod, at(side * a - axis * deep));
    let pin = with_cx(|cx| blend(&rod, &[chamfer_ask(vec![end], a)], cx))
        .unwrap()
        .done
        .body;
    let body = union(&plate, &pin);
    let ring = body
        .edges()
        .filter(|e| {
            let on =
                |f: fn(&Surface) -> bool| e.fins().any(|u| f(body.face(u.face).unwrap().surface()));
            on(|s| matches!(s, Surface::Cone(_))) && on(|s| matches!(s, Surface::Plane(_)))
        })
        .map(scx_brep::Edge::id)
        .collect();
    (body, ring)
}

/// What a round adds to [`placed`], clean at the full check.
fn added(body: &Brep, ring: &[scx_brep::EdgeId], r: f64, proofs: Proofs) -> f64 {
    let settings = Settings::new().with_proofs(proofs);
    let ask = round_ask(ring.to_vec(), r);
    let got = with_settings(&settings, |cx| blend(body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{r} {proofs:?}: {e:?}"));
    let out = &got.done.body;
    let found = with_settings(&settings, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{r} {proofs:?}: {found:?}");
    vol(out) - vol(body)
}

/// At r = 4 the ball meets the shaft at its very rim. That is so wherever the part stands: the
/// rounding of a turned or a moved body leaves no strip of the shaft and does not lean the pin.
/// The volumes are the report's.
#[test]
fn the_size_that_just_covers_the_tip_builds_in_every_place() {
    for (turn, off) in [
        (0.0, Vec3::new(0.0, 0.0, 0.0)),
        (33.0, Vec3::new(0.0, 0.0, 0.0)),
        (117.0, Vec3::new(1000.0, 700.0, -1300.0)),
    ] {
        let (body, ring) = placed(0.0, turn, off);
        for (r, want) in [(4.0, 311.453_293), (4.5, 348.276_092)] {
            let got = added(&body, &ring, r, Proofs::Prove);
            close_abs(got, want, 1e-3, &format!("turned {turn}, r {r}"));
        }
    }
}

/// Sizes a little either side of a change of contact. What the ball would leave of the shaft or
/// of the cone there is thinner than the resolution of 1e-5 or little more. Square to the wall
/// the strip of the shaft is `r - 4` wide. Leaning by one degree the ball first touches the shaft
/// at 3.845024, and last touches the cone at 2.411491. The volumes are integrals over the angle
/// about the pin, made without a kernel; they are continuous there.
#[test]
fn sizes_beside_a_change_of_contact_build() {
    let (square, ring) = placed(0.0, 0.0, Vec3::new(0.0, 0.0, 0.0));
    for d in [1e-9, 1e-6, 9e-6, 1.1e-5, 1e-4] {
        for r in [4.0 - d, 4.0 + d] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = added(&square, &ring, r, proofs);
                close_abs(got, 311.453_293, 0.01, "square");
            }
        }
    }
    let (leaning, ring) = placed(1.0, 0.0, Vec3::new(0.0, 0.0, 0.0));
    for (r, want) in [(3.845_023_83, 300.478_281), (2.411_490_65, 160.818_161)] {
        for d in [-1e-4, -1e-6, 0.0, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4] {
            let got = added(&leaning, &ring, r + d, Proofs::Sample);
            close_abs(got, want, 0.02, &format!("leaning, {r} and {d}"));
        }
    }
}

/// A square pin of radius 4.25, its tip 0.75 deep, so that the shaft begins 3.5 over the plate (review
/// 1410Y). A strip of the shaft up to the resolution of 1e-5 is left out and the round stays on the rim; a
/// wider one is rolled on. At 3.50001 itself the stored difference is a rounding over 1e-5, and the size is
/// refused: no size at equality is promised. The volume is in closed form, the quarter circle turned about
/// the pin.
#[test]
fn a_shaft_strip_of_just_the_resolution_is_the_one_refused_size() {
    let (a, deep) = (4.25, 0.75);
    let (body, ring) = pinned((a, deep), 0.0, 0.0, Vec3::new(0.0, 0.0, 0.0));
    let pi = std::f64::consts::PI;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for (r, on_shaft) in [(3.500_009_999_9, false), (3.500_010_000_1, true)] {
            let what = format!("{r} {proofs:?}");
            let ask = round_ask(ring.clone(), r);
            let got = with_settings(&settings, |cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let out = &got.done.body;
            let found =
                with_settings(&settings, |cx| scx_check::check(out, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            for made in &got.made {
                let rolled = matches!(made.blend(), MadeBlend::Rolled(_));
                assert_eq!(rolled, on_shaft, "{what}: {:?}", made.blend());
            }
            let want = 32_000.0
                + pi * a * a * (20.0 - deep)
                + pi * r * r * (2.0 * a + 5.0 * r / 3.0 - pi * (a + r) / 2.0);
            close_abs(vol(out), want, 1e-4, &what);
        }
        let ask = round_ask(ring.clone(), 3.500_01);
        let refused = with_settings(&settings, |cx| blend(&body, &[ask], cx)).unwrap_err();
        assert!(
            matches!(
                refused,
                scx_blend::InsertError::Unrolled {
                    why: scx_blend::RollWhy::NotExact,
                    ..
                }
            ),
            "{proofs:?}: {refused:?}"
        );
    }
}
