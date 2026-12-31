// Written for solidcorex. Apache-2.0.
//! solidcore's tests of #31776 and #36446 (row `PF7802`): a round along the rim of a tunnel that
//! bends a hair before the wall, so that a strip narrower than the ball reaches lies beside the
//! rim. The ball never touches the strip, so what is left is the round on a tunnel that does not
//! bend: that tunnel, made without a crease, is the truth here.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::climbing_bore::{Shape, faultless};
use crate::sc::{
    arc, block, cut, cylinder, edge_at, extrude_in, frame, line, mm, round, sound, vol, with_cx,
};

fn tan(degrees: f64) -> f64 {
    fmath::tan(degrees.to_radians())
}

/// How the tunnel runs on past `x = 0`: degrees up and aside.
#[derive(Clone, Copy)]
struct Bend {
    ahead: f64,
    turn: f64,
}

/// The tunnel's outline along x from `x0` to `x1`, sheared by `bend`.
fn along(profile: &[Segment], x0: f64, x1: f64, bend: Bend) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let straight = extrude_in(&f, profile.to_vec(), vec![], x0, x1);
    if bend.ahead == 0.0 && bend.turn == 0.0 {
        return straight;
    }
    let on = Vec3::new(1.0, tan(bend.turn), tan(bend.ahead));
    let map = Affine::from_axes(on, Vec3::Y, Vec3::Z, Point3::new(0.0, 0.0, 0.0));
    let doc = Document::default();
    let mut d = straight.edit();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// The pin's `tunnel_through_a_tilted_wall`: a block with an arched tunnel (`whole`, or the half
/// of one from its wall at `y = 0` to its crown), cut off by a wall 3 degrees off square. The
/// tunnel bends at `x = 0`, or (`bent` false) runs on as past it.
fn tunnel(bend: Bend, whole: bool, bent: bool) -> Brep {
    let (big, spring) = (3.0, 1.2);
    let mut profile = vec![line([0.0, -1.0], [0.0, spring])];
    if whole {
        profile.push(arc([-big, spring], big, 0.0, PI));
        profile.push(line([-2.0 * big, spring], [-2.0 * big, -1.0]));
    } else {
        profile.push(arc([-big, spring], big, 0.0, PI / 2.0));
        profile.push(line([-big, spring + big], [-6.0, spring + big]));
        profile.push(line([-6.0, spring + big], [-6.0, -1.0]));
    }
    profile.push(line([-6.0, -1.0], [0.0, -1.0]));
    let b = if whole {
        block([-2.0, -7.0, 0.0], [3.5, 9.0, 5.0])
    } else {
        block([-2.0, -2.2, 0.0], [3.5, 4.2, 5.0])
    };
    let b = if bent {
        let b = cut(&b, &along(&profile, 0.0, 3.0, bend));
        let flat = Bend {
            ahead: 0.0,
            turn: 0.0,
        };
        cut(&b, &along(&profile, -3.0, 0.0, flat))
    } else {
        cut(&b, &along(&profile, -3.0, 3.0, bend))
    };
    let (s, c) = (
        fmath::sin(3.0_f64.to_radians()),
        fmath::cos(3.0_f64.to_radians()),
    );
    let at = [-20.0 * c + 20.0 * s, -20.0 * s - 20.0 * c - 1.0, -20.0];
    let wall = frame(at, [0.0, 0.0, 1.0], [c, s, 0.0]);
    let wall = with_cx(|cx| {
        scx_make::block(&wall, [mm(20.0), mm(40.0), mm(40.0)], cx)
            .unwrap()
            .body
    });
    cut(&b, &wall)
}

/// The tangent chain of the edge at `q`.
fn chain(b: &Brep, q: [f64; 3]) -> Vec<EdgeId> {
    tangent_edge_chain(
        b,
        &[edge_at(b, q)],
        &[],
        ChainAngles::one(2.0_f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges
}

/// A point of the near rim beside the floor.
const NEAR: f64 = 0.6;

fn near(bend: Bend, bent: bool) -> [f64; 3] {
    let t = tan(3.0);
    if bent {
        [-t, 0.0, NEAR]
    } else {
        // the wall x = -(y + 1) t meets the tunnel's side y = x tan(turn)
        let x = -t / (1.0 + t * tan(bend.turn));
        [x, x * tan(bend.turn), NEAR]
    }
}

fn rounded(b: &Brep, q: [f64; 3], r: f64) -> Result<Brep, InsertError> {
    let got = round(b, &chain(b, q), r)?;
    sound("rounded", &got);
    Ok(got)
}

/// The rim of the bent tunnel rounded leaves the body the straight one's leaves, and says that
/// the ball's passing the strip was read at sections.
fn rolls_past(bend: Bend, r: f64) {
    let bent = tunnel(bend, false, true);
    sound("the tunnel", &bent);
    let truth = rounded(&tunnel(bend, false, false), near(bend, false), r).unwrap();
    let got = rounded(&bent, near(bend, true), r).unwrap();
    owes(&got);
    let (got, want) = (vol(&got), vol(&truth));
    assert!((got - want).abs() < 1e-7, "r {r}: {got}, want {want}");
}

fn owes(b: &Brep) {
    let owed = b
        .noted()
        .iter()
        .any(|n| n.owed() == Some(Owed::RollSections));
    assert!(owed, "{:?}", b.noted());
}

const AHEAD: Bend = Bend {
    ahead: 13.0,
    turn: 0.0,
};

/// #31776: the strip is on the arch only.
#[test]
fn a_round_past_the_strip_on_an_arch_is_the_one_without_it() {
    for r in [0.1, 0.2, 0.3] {
        rolls_past(AHEAD, r);
    }
}

/// #36446, not built yet: a strip on the tunnel's side too, and the whole rim from floor to
/// floor. Where either is built it is the straight tunnel's; until then it is refused by name.
#[test]
fn two_strips_and_a_whole_rim_are_built_right_or_refused() {
    let aside = Bend {
        ahead: 13.0,
        turn: 12.0,
    };
    for (bend, whole) in [(aside, false), (AHEAD, true)] {
        let bent = tunnel(bend, whole, true);
        match rounded(&bent, near(bend, true), 0.2) {
            Ok(got) => {
                let straight = tunnel(bend, whole, false);
                let truth = rounded(&straight, near(bend, false), 0.2).unwrap();
                assert!((vol(&got) - vol(&truth)).abs() < 1e-7);
            }
            Err(e) => assert_ne!(e.kind(), ErrorKind::Defect, "{e:?}"),
        }
    }
}

/// The mould of the tunnel: the same rim hollow, the round filled in.
#[test]
fn a_hollow_round_fills_past_the_strip() {
    let around = block([-3.0, -8.0, -1.0], [6.0, 12.0, 8.0]);
    let mould = |bent: bool| cut(&around, &tunnel(AHEAD, false, bent));
    let (bent, straight) = (mould(true), mould(false));
    sound("the mould", &bent);
    let truth = rounded(&straight, near(AHEAD, false), 0.2).unwrap();
    let got = rounded(&bent, near(AHEAD, true), 0.2).unwrap();
    owes(&got);
    assert!((vol(&got) - vol(&truth)).abs() < 1e-7);
}

/// The nets of the bent tunnel's faces.
#[test]
fn a_round_past_the_strip_of_a_net_is_the_one_without_it() {
    let bent = scx_bodyq::nurbs_twin(&tunnel(AHEAD, false, true), &[])
        .unwrap()
        .body;
    let truth = rounded(&tunnel(AHEAD, false, false), near(AHEAD, false), 0.2).unwrap();
    let got = rounded(&bent, near(AHEAD, true), 0.2).unwrap();
    assert!((vol(&got) - vol(&truth)).abs() < 1e-7);
}

/// The strip is widest at the tunnel's side, `tan 3` deep; there the wall and the side stand 93
/// degrees apart, so the ball's contact is `r / tan 46.5` from the rim. A radius that brings it
/// past the crease rolls past the strip. A smaller one touches the strip and turns there into the
/// round ahead (row `PF12455`): what it takes is the integral of [`Shape`], this tunnel's own
/// numbers from its circle's middle.
#[test]
fn a_ball_that_touches_the_strip_turns_there_into_the_round_ahead() {
    let least = tan(3.0) * tan(46.5);
    rolls_past(AHEAD, 1.01 * least);
    let shape = Shape {
        radius: 3.0,
        climb: tan(AHEAD.ahead),
        lean: tan(3.0),
        turn: 2.0,
        near: 0.8,
        far: 5.0,
        bottom: -1.2,
        top: 3.8,
    };
    assert!((shape.limit() - least).abs() < 1e-12);
    let b = tunnel(AHEAD, false, true);
    for r in [0.99 * least, 0.5 * least] {
        let got = round(&b, &chain(&b, near(AHEAD, true)), r).unwrap();
        faultless("rounded", &got);
        let (took, want) = (vol(&b) - vol(&got), shape.taken(r));
        assert!(
            (took - want).abs() < 3e-4 * want,
            "r {r}: takes {took}, not {want}"
        );
    }
}

/// A hole of radius 1 opening into a ball, 26 degrees apart where they meet, and a wall leaning
/// 34 degrees through the middle of that rim. The hole's strip reaches farther out than the ball
/// does, so no body has the ball in its place: the blend answers on the body as it is.
#[test]
fn a_strip_the_face_beyond_cannot_replace_leaves_the_blend_s_own_refusal() {
    let (s, c) = fmath::sin_cos(26.0_f64.to_radians());
    let big = 1.0 / c;
    let hole = cylinder([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 5.0);
    let ball = with_cx(|cx| {
        let f = frame([big * s, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        scx_make::sphere(&f, mm(big), cx).unwrap().body
    });
    let b = cut(&block([-8.0, -8.0, -8.0], [16.0; 3]), &hole);
    let b = cut(&b, &ball);
    let (s, c) = fmath::sin_cos(34.0_f64.to_radians());
    // what lies past the wall `x cos 34 + z sin 34 = 0`
    let wall = frame([0.0; 3], [-c, 0.0, -s], [0.0, 1.0, 0.0]);
    let past = with_cx(|cx| scx_make::block(&wall, [mm(40.0); 3], cx).unwrap().body);
    let mut past = past.edit();
    let doc = Document::default();
    let by = Affine::translation(Vec3::new(-20.0 * s, -20.0, 20.0 * c));
    past.transform(&by, &doc).unwrap();
    let b = cut(&b, &past.finish(&doc).unwrap().0);
    sound("the hole", &b);
    let top = 1.0;
    let q = [-top * tan(34.0), 0.0, top];
    let edge = edge_at(&b, q);
    let strip = b
        .edge(edge)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| {
            matches!(
                b.face(f).unwrap().surface(),
                scx_surface::Surface::Cylinder(_)
            )
        })
        .unwrap();
    let off = with_cx(|cx| scx_local::delete_faces(&b, &[strip], cx).map(|d| d.body));
    assert!(off.is_err());
    for r in [1.5, 2.0] {
        let refused = round(&b, &[edge], r).unwrap_err();
        assert_ne!(refused.kind(), ErrorKind::Defect, "r {r}: {refused:?}");
    }
}

/// The part of review 1272F: over `-30 < x < 30`, `x^2 / 320000 < y < 5` its roof is flat from
/// the wall out to `y = 0.98 + widens x` and falls off at 20 degrees from there. `flat` false:
/// the slope runs on to the wall.
fn strip_roof(widens: f64, flat: bool) -> Brep {
    let p = |x: f64, y: f64| scx_num::vector2d::Point2::new(x, y);
    let (h, l) = (900.0 / 320_000.0, 30.0);
    let outer = vec![
        Segment::Cubic {
            start: p(-l, h),
            c1: p(-l / 3.0, -h / 3.0),
            c2: p(l / 3.0, -h / 3.0),
            end: p(l, h),
        },
        line([l, h], [l, 5.0]),
        line([l, 5.0], [-l, 5.0]),
        line([-l, 5.0], [-l, h]),
    ];
    let b = crate::sc::extrude_xy(outer, vec![], -5.0, if flat { 0.0 } else { 3.0 });
    // a half space over z = (0.98 + widens x - y) tan 20
    let t = tan(20.0);
    let far = 100.0;
    let map = Affine::from_axes(
        Vec3::new(1.0, 0.0, widens * t),
        Vec3::new(0.0, 1.0, -t),
        Vec3::Z,
        Point3::new(0.0, 0.0, 0.98 * t),
    );
    let mut over = block([-far, -far, 0.0], [2.0 * far, 2.0 * far, 50.0]).edit();
    let doc = Document::default();
    over.transform(&map, &doc).unwrap();
    cut(&b, &over.finish(&doc).unwrap().0)
}

/// Review 1272F: a strip that widens toward one end, which the ball of radius 1 cuts there
/// although its contact is on the slope beyond all along. The round is not the one on the slope
/// run on to the wall, which would stand out of the part. Where the strip stays clear of the
/// ball it is that one.
#[test]
fn a_strip_the_ball_cuts_at_its_wide_end_is_not_rolled_past() {
    let pick = [0.0, 0.0, 0.0];
    let (cut_short, clear) = (strip_roof(0.01, true), strip_roof(0.0, true));
    match round(&cut_short, &[edge_at(&cut_short, pick)], 1.0) {
        Ok(got) => {
            sound("the cut strip", &got);
            let top = got
                .vertices()
                .map(|v| v.point().z)
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(top < 1e-6 && vol(&got) < vol(&cut_short), "{top}");
        }
        Err(e) => assert_ne!(e.kind(), ErrorKind::Defect, "{e:?}"),
    }
    let sloped = strip_roof(0.0, false);
    let truth = round(
        &sloped,
        &[edge_at(&sloped, [0.0, 0.0, 0.98 * tan(20.0)])],
        1.0,
    )
    .unwrap();
    let got = round(&clear, &[edge_at(&clear, pick)], 1.0).unwrap();
    sound("the clear strip", &got);
    owes(&got);
    let (got, want) = (vol(&got), vol(&truth));
    assert!((got - want).abs() < 1e-6, "{got}, want {want}");
}
