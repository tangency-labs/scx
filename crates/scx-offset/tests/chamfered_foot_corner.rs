// Written for solidcorex. Apache-2.0.
//! Row `PF13051` (issue #3779): a plate's side moved beside a boss whose chamfered foot runs over the
//! plate's rounded corner. The move itself takes the foot off and makes it again, and the new foot
//! hung over the corner's new place, up to 1.4 mm3 too much with a clean check. The new foot has the
//! old one's name, so what the move left of it is asked like any other foot ([`BlendWhy::Hanging`]).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, direct, offset_faces};

use crate::sc_b12::{
    block, chamfer, cut, cylinder, edges_at, face_at, fillet, mm, rel, sound, union, vol, with_cx,
};

/// The +x side of [`bare`].
const SIDE: [f64; 3] = [30.0, 0.0, 3.0];

/// A 60 x 50 x 6 plate about the origin, its corners rounded 10, with a boss 5 wide and 8 high at `at`.
fn bare(at: [f64; 2]) -> Brep {
    let mut b = block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]);
    for [x, y] in [[30.0, 25.0], [30.0, -25.0], [-30.0, 25.0], [-30.0, -25.0]] {
        b = fillet(&b, &[[x, y, 3.0]], 10.0);
    }
    union(
        &b,
        &cylinder([at[0], at[1], 5.0], [0.0, 0.0, 1.0], 5.0, 9.0),
    )
}

/// [`bare`] with the boss's foot chamfered 2.
fn plate(at: [f64; 2]) -> Brep {
    chamfer(&bare(at), &[[at[0] - 5.0, at[1], 6.0]], 2.0)
}

/// The volume of [`plate`] with its +x side at `x`: the plate, the boss, and the chamfer summed over
/// the angle about the boss, along each ray up to the plate's outline.
fn volume(at: [f64; 2], x: f64) -> f64 {
    let on = |p: [f64; 2]| {
        let (dx, dy) = (p[0] - (x - 10.0), p[1] - 15.0);
        p[0] < x && p[1] < 25.0 && !(dx > 0.0 && dy > 0.0 && dx * dx + dy * dy > 100.0)
    };
    let n = 20_000;
    let step = 2.0 * PI / f64::from(n);
    let mut v = ((x + 30.0) * 50.0 - (4.0 - PI) * 100.0) * 6.0 + PI * 25.0 * 8.0;
    for i in 0..n {
        let a = (f64::from(i) + 0.5) * step;
        let ray = [scx_num::fmath::cos(a), scx_num::fmath::sin(a)];
        let (mut lo, mut hi) = (5.0, 7.0);
        for _ in 0..45 {
            let mid = f64::midpoint(lo, hi);
            if on([at[0] + mid * ray[0], at[1] + mid * ray[1]]) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        v += (7.0 * (lo * lo - 25.0) / 2.0 - (lo * lo * lo - 125.0) / 3.0) * step;
    }
    v
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut Scratch::new(),
        &stop,
        &NoTrace,
    ))
}

/// The +x side of `part` out by `d`, by the face offset and by the direct move, under both proof modes.
fn moved(part: &Brep, d: f64) -> Vec<(String, Result<Brep, OffsetError>)> {
    let side = face_at(part, SIDE);
    let mut all = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = under(proofs, |cx| {
            offset_faces(part, &[(side, mm(d))], Join::Extend, cx)
        });
        all.push((format!("offset {proofs:?} {d}"), made.map(|m| m.body)));
        let by = Motion::Offset(mm(d));
        let made = under(proofs, |cx| direct::move_faces(part, &[side], by, cx));
        all.push((format!("direct {proofs:?} {d}"), made.map(|m| m.body)));
    }
    all
}

fn hangs(made: &Result<Brep, OffsetError>, foot: FaceId) -> bool {
    matches!(
        made,
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
            face,
            why: BlendWhy::Hanging,
        })) if *face == foot
    )
}

fn foot_of(part: &Brep, at: [f64; 2]) -> FaceId {
    face_at(part, [at[0] - 6.0, at[1], 7.0])
}

/// The foot hung over the corner's new place, 1.386, 0.872, 0.123, 1.120 and 0.016 too much. Each move is
/// refused, naming the foot, but for the face offset beside a foot clear of the moved side: there the foot
/// comes off first and goes back last, and the part is right. On the part's exact spline copy it is refused too, the corner's own round
/// before the foot is asked.
#[test]
fn a_chamfered_foot_made_again_by_the_move_is_not_left_hanging() {
    let mut wrong = Vec::new();
    for (at, ds) in [
        ([24.0, 15.0], &[-0.5, -0.2, 0.5][..]),
        ([20.0, 19.0], &[-0.5, 2.0]),
    ] {
        let part = plate(at);
        assert!(rel(vol(&part), volume(at, 30.0)) < 1e-9, "{at:?}");
        let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
        for (kind, part) in [("part", &part), ("nets", &nets)] {
            let foot = foot_of(part, at);
            for &d in ds {
                for (how, made) in moved(part, d) {
                    let held = match kind {
                        "part" if at == [20.0, 19.0] && how.starts_with("offset") => {
                            let want = volume(at, 30.0 + d);
                            made.as_ref().is_ok_and(|b| rel(vol(b), want) < 1e-9)
                        }
                        "part" => hangs(&made, foot),
                        _ => made.is_err(),
                    };
                    if !held {
                        let made = made.map(|b| vol(&b) - volume(at, 30.0 + d));
                        wrong.push(format!("{kind} {at:?} {how}: {made:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Where the foot ends inside the plate's top the side moves beside it as before, on splines as well (the
/// direct move reads no corner on them).
#[test]
fn a_chamfered_foot_inside_the_top_does_not_hold_the_side() {
    let at = [22.0, 15.0];
    let part = plate(at);
    let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    for (kind, part) in [("part", &part), ("nets", &nets)] {
        for d in [-0.5, 0.5] {
            for (how, made) in moved(part, d) {
                if kind == "nets" && how.starts_with("direct") {
                    assert!(made.is_err(), "{how}");
                    continue;
                }
                let made = made.unwrap_or_else(|e| panic!("{kind} {how}: {e:?}"));
                sound(&how, &made);
                assert!(rel(vol(&made), volume(at, 30.0 + d)) < 1e-9, "{kind} {how}");
            }
        }
    }
}

/// A plate with sharp corners, the chamfered foot over its side alone, and its corner rounded after that:
/// the round takes the plate away from under the foot, which hangs over it from the start.
fn hung() -> (Brep, FaceId, scx_blend::Blended) {
    let block = block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]);
    let boss = cylinder([24.0, 15.0, 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    let sharp = chamfer(&union(&block, &boss), &[[19.0, 15.0, 6.0]], 2.0);
    let foot = foot_of(&sharp, [24.0, 15.0]);
    let ask = scx_blend::BlendAsk {
        edges: edges_at(&sharp, &[[30.0, 25.0, 3.0]]),
        size: scx_blend::Size::Radius(mm(10.0)),
        section: scx_surface::blend::Section::Circle,
    };
    let made = with_cx(|cx| scx_blend::blend(&sharp, &[ask], cx)).unwrap();
    (sharp, foot, made)
}

/// The round of the corner takes the foot off and makes it again, and says that it is the foot.
#[test]
fn a_foot_a_round_makes_again_keeps_its_name() {
    let (sharp, foot, made) = hung();
    let out = &made.done.body;
    sound("hung", out);
    let now = made.done.changes.faces.kept(foot);
    assert_eq!(now, vec![foot_of(out, [24.0, 15.0])]);
    // nor does any other face of the plate or the boss lose its name
    for f in sharp.faces() {
        assert!(!made.done.changes.faces.kept(f.id()).is_empty(), "{f:?}");
    }
}

/// A foot that hung before the move may go on hanging, though the move makes it again: a hole from below
/// reaches the plate's top across the foot's rail, away from the corner. The move is not refused for it.
#[test]
fn a_chamfered_foot_that_hung_before_is_not_refused() {
    let at = [24.0, 15.0];
    let hole = cylinder([17.0, 15.0, -1.0], [0.0, 0.0, 1.0], 0.8, 7.0);
    let part = cut(&plate(at), &hole);
    sound("part", &part);
    let foot = foot_of(&part, at);
    for d in [-0.5, -0.2, 0.5] {
        for (how, made) in moved(&part, d) {
            println!("{how}: {:?}", made.as_ref().map(|b| vol(b) - vol(&part)));
            assert!(!hangs(&made, foot), "{how}");
        }
    }
}
