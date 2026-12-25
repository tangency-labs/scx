// Written for solidcorex. Apache-2.0.
//! A chamfer offset inward past the rim of a spherical recess (row PF6377). The recess cuts
//! the block's side face in a circle; the chamfer's moved plane passes just outside that
//! circle and through the sphere behind it, so it shares no edge with the face it now cuts.
//! The result has a round hole in the chamfer and the sphere ends on it: never the stitched
//! body with the chamfer standing whole through the recess (a `FacesCross`, the cap's volume
//! counted out twice).
//!
//! Truth in closed form. The block `[-10.5, 10.5] x [-11.75, 11.75] x [-10, 10]`, its edge at
//! `x = 10.5, y = 11.75` chamfered by 1 (the plane `x + y = 21.25`), less the ball of radius
//! 3 about `(8, 7, -2)`. Moving the chamfer by `d` along its outward normal `(1, 1, 0)/√2`
//! puts it on `x + y = 21.25 + d√2`, which takes the triangle of legs `1 - d√2` off the
//! corner over the height 20. The ball takes its volume less its two caps outside the body:
//! the one past `x = 10.5` (height 0.5) and the one past the moved chamfer (height
//! `3 - (h0 - d)`, `h0 = -6.25/√2` the centre's height over the chamfer), disjoint while the
//! moved plane passes outside the side face's circle (its top is at `d_rim`, below).
#![allow(clippy::unwrap_used, clippy::panic)]
use std::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings, WarningKind},
};
use scx_local::{LocalError, LocalRefusal, Motion, ReplaceRefusal};
use scx_num::{
    Accuracy,
    budget::{Budget, Stop},
    cert::{Owed, Proofs},
    error::ErrorKind,
    frame::Frame,
    math::Affine,
    tol::coincidence_reach_3d,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_offset::{Join, OffsetError, direct};
use scx_surface::{Surface, blend::Section};

const R: f64 = 3.;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// The recessed block with its chamfer, and the chamfer's face.
fn stock(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let block = scx_make::block(
        &frame(-10.5, -11.75, -10.),
        [mm(21.), mm(23.5), mm(20.)],
        cx,
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&frame(8., 7., -2.), mm(R), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    chamfered(&cut, cx)
}

/// `cut` with its edge at `x = 10.5, y = 11.75` chamfered by 1, and the chamfer's face.
fn chamfered(cut: &Brep, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    chamfered_by(cut, 1., cx)
}

/// [`chamfered`] by `c`.
fn chamfered_by(cut: &Brep, c: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let edge = cut
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x - 10.5).abs() < 1e-9 && (p.y - 11.75).abs() < 1e-9
            })
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(c))),
        section: Section::Chord,
    };
    let body = scx_blend::blend(cut, &[ask], cx).unwrap().done.body;
    let lid = body
        .faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec();
            n.x.abs() > 0.1 && n.y.abs() > 0.1
        })
        .unwrap()
        .id();
    (body, lid)
}

/// The height over the chamfer of the top of the side face's circle: the moved chamfer
/// meets the circle below it.
fn d_rim() -> f64 {
    (10.5 + 7. + (R * R - 2.5 * 2.5).sqrt() - 21.25) / SQRT_2
}

fn truth(d: f64) -> f64 {
    let cap = |h: f64| PI * h * h * (3. * R - h) / 3.;
    let h0 = (8. + 7. - 21.25) / SQRT_2;
    let leg = 1. - d * SQRT_2;
    21. * 23.5 * 20. - 10. * leg * leg - (4. / 3. * PI * R * R * R - cap(0.5) - cap(R - (d - h0)))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Full clean, a manifold solid of the stock's eight faces, `holed` of its planes with a
/// hole, and the closed-form volume.
fn holds(b: &Brep, d: f64, holed: usize, cx: &mut Cx<'_>) {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "d {d}: {c:?}"
    );
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
    assert_eq!(b.faces().len(), 8, "d {d}");
    let rings = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) && f.loops().count() == 2)
        .count();
    assert_eq!(rings, holed, "d {d}");
    let v = volume(b);
    // The mass's own accuracy on about 1e4 mm3.
    assert!(
        (v - truth(d)).abs() < 1e-6,
        "d {d}: {v} against {}",
        truth(d)
    );
}

/// The moved chamfer passes `gap` outside the side face's circle: the reported case
/// (`1e-4`, `d = -1.478946`) and a band round it, out to where the cap is about gone.
const GAPS: [f64; 5] = [1e-5, 1e-4, 1e-3, 1e-2, 5e-2];

#[test]
fn a_direct_offset_past_the_recess_rim_holes_the_chamfer() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    for gap in GAPS {
        let d = d_rim() + gap;
        // The offset, the translation and the parallel support are one request.
        let v = Vec3::new(1., 1., 0.) * (d / SQRT_2);
        let to = body.face(lid).unwrap().surface();
        let to = to.transformed(&Affine::translation(v)).unwrap().0;
        for done in [
            direct::move_faces(&body, &[lid], Motion::Offset(mm(d)), cx),
            direct::move_faces(&body, &[lid], Motion::Translate(v), cx),
            direct::replace_faces(&body, &[(lid, to)], cx),
        ] {
            let done = done.unwrap();
            holds(&done.body, d, 2, cx);
            let kept = done.changes.faces.kept(lid);
            let [kept] = kept.as_slice() else {
                panic!("d {d}: the chamfer is one face, not {kept:?}");
            };
            assert_eq!(done.body.face(*kept).unwrap().loops().count(), 2, "d {d}");
        }
    }
}

#[test]
fn the_offset_of_the_chamfer_past_the_recess_rim_holes_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    for gap in GAPS {
        let d = d_rim() + gap;
        let done = scx_offset::offset_faces(&body, &[(lid, mm(d))], Join::Extend, cx).unwrap();
        holds(&done.body, d, 2, cx);
    }
}

/// Just past the rim the chamfer's edge runs into the side face's circle: the two holes are
/// one notch across the edge. (The caps overlap there, by under 1e-8 mm3.)
#[test]
fn an_offset_into_the_recess_rim_notches_the_chamfer() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    let d = d_rim() - 1e-4;
    let done = direct::move_faces(&body, &[lid], Motion::Offset(mm(d)), cx).unwrap();
    holds(&done.body, d, 0, cx);
}

/// Short of the sphere the chamfer moves as before: no hole, the ball whole but its one cap.
#[test]
fn a_direct_offset_short_of_the_ball_keeps_the_chamfer_whole() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    let d = -1.3;
    let done = direct::move_faces(&body, &[lid], Motion::Offset(mm(d)), cx).unwrap();
    let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean(), "{c:?}");
    let cap = |h: f64| PI * h * h * (3. * R - h) / 3.;
    let leg = 1. - d * SQRT_2;
    let want = 21. * 23.5 * 20. - 10. * leg * leg - (4. / 3. * PI * R * R * R - cap(0.5));
    let v = volume(&done.body);
    assert!((v - want).abs() < 1e-6, "{v} against {want}");
}

/// A crossing the input already has is not the edit's: the chamfer standing through the recess
/// (its support alone replaced leaves it so), then the far side face moved, which touches neither.
/// Moving the chamfer itself on that body is asked, and refused.
#[test]
fn a_direct_edit_elsewhere_is_not_refused_for_the_input_s_crossing() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    let d = d_rim() + 1e-2;
    // The support alone replaced: the move itself takes the ball into account (PF7149).
    let old = body.face(lid).unwrap().surface().clone();
    let Surface::Plane(p) = &old else {
        panic!("{old:?}");
    };
    let n = p.frame().z().as_vec();
    let out = if n.x + n.y > 0.0 { n } else { -n };
    let to = old.transformed(&Affine::translation(out * d)).unwrap().0;
    let crossed = scx_local::replace_faces(&body, &[(lid, to)], cx)
        .unwrap()
        .body;
    let c = scx_check::check(&crossed, cx, scx_check::Scope::Full).unwrap();
    assert!(!c.is_clean(), "{c:?}");
    let far = crossed
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.9
                && p.frame().origin().x < 0.)
        })
        .unwrap()
        .id();
    let moved = direct::move_faces(&crossed, &[far], Motion::Offset(mm(1.)), cx).unwrap();
    assert_eq!(moved.body.faces().len(), crossed.faces().len());
    let again = direct::move_faces(&crossed, &[lid], Motion::Offset(mm(1e-3)), cx);
    assert!(again.is_err(), "{again:?}");
}

/// The height over the chamfer at which the moved plane first touches the ball.
fn d_ball() -> f64 {
    (8. + 7. - 21.25) / SQRT_2 + R
}

/// Either side of the plane touching the ball: whole before it, a small round hole past it.
#[test]
fn a_direct_offset_opens_the_ball_from_where_it_reaches_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    let past = d_ball() - 1e-3;
    let done = direct::move_faces(&body, &[lid], Motion::Offset(mm(past)), cx).unwrap();
    holds(&done.body, past, 2, cx);
    let short = d_ball() + 1e-3;
    let done = direct::move_faces(&body, &[lid], Motion::Offset(mm(short)), cx).unwrap();
    // The cap's height is under 0 there, so its closed form is not `truth`'s.
    let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean(), "{c:?}");
    assert_eq!(done.body.face(lid).unwrap().loops().count(), 1);
}

/// At the two tangencies (the plane on the ball, the plane on the circle's top) a move is
/// refused or its body passes the full check: never a body crossing itself.
#[test]
fn a_direct_offset_onto_a_tangency_is_sound_or_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    for d in [d_ball(), d_rim()] {
        for d in [d - 1e-6, d, d + 1e-6] {
            let Ok(done) = direct::move_faces(&body, &[lid], Motion::Offset(mm(d)), cx) else {
                continue;
            };
            let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
            assert!(c.list.is_empty(), "d {d}: {c:?}");
        }
    }
}

/// The block less an undercut slot, its mouth `y` 5 to 7 through the side face `x = 10.5` and
/// its chamber `x` 7 to 9.5, `y` 5 to 9 behind it, both `z` -2 to 2, chamfered as [`stock`].
fn slotted(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mut b = scx_make::block(
        &frame(-10.5, -11.75, -10.),
        [mm(21.), mm(23.5), mm(20.)],
        cx,
    )
    .unwrap()
    .body;
    for (at, size) in [([7., 5.], [2.5, 4.]), ([9., 5.], [3., 2.])] {
        let tool = [mm(size[0]), mm(size[1]), mm(4.)];
        let tool = scx_make::block(&frame(at[0], at[1], -2.), tool, cx).unwrap();
        b = scx_boolean::boolean(&b, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    chamfered(&b, cx)
}

/// The same with planes alone, the block of [`slotted`]. The
/// chamfer moved onto `x + y = 18` passes outside the mouth (its corner is at 17.5) and cuts
/// the chamber's corner (18.5) off, a triangle of legs 0.5.
#[test]
fn a_direct_offset_through_an_undercut_slot_opens_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = slotted(cx);
    let d = (18. - 21.25) / SQRT_2;
    let done = direct::move_faces(&body, &[lid], Motion::Offset(mm(d)), cx).unwrap();
    let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean(), "{c:?}");
    let kept = done.changes.faces.kept(lid);
    let [kept] = kept.as_slice() else {
        panic!("the chamfer is one face, not {kept:?}");
    };
    assert_eq!(done.body.face(*kept).unwrap().loops().count(), 2);
    // The chamfer's leg is 4.25; the chamber is 2.5 x 4 x 4, the mouth 1 x 2 x 4.
    let want = 21. * 23.5 * 20. - 10. * 4.25 * 4.25 - (40. + 8. - 4. * 0.125);
    let v = volume(&done.body);
    assert!((v - want).abs() < 1e-6, "{v} against {want}");
}

/// The block less the ball of radius `r` about `at`, its edge chamfered by `c`.
fn recessed(at: [f64; 3], r: f64, c: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let block = scx_make::block(
        &frame(-10.5, -11.75, -10.),
        [mm(21.), mm(23.5), mm(20.)],
        cx,
    )
    .unwrap()
    .body;
    let ball = scx_make::sphere(&frame(at[0], at[1], at[2]), mm(r), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    chamfered_by(&cut, c, cx)
}

/// The bodies #215's sweep found crossing themselves: eight placements, each `1e-4` outside
/// the rim of the recess in its side wall (`x = 10.5` or `y = 11.75`), under both proofs. A
/// larger chamfer moved less far ends on the same plane.
#[test]
fn every_offset_found_past_a_recess_rim_is_the_closed_form() {
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let set = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        for [x, y] in [[8., 7.], [6., 9.5]] {
            // The recess reaches `out` past its wall; the circle's top is at `reach` along it.
            let out: f64 = (x + R - 10.5_f64).max(y + R - 11.75);
            let half = (R * R - (R - out) * (R - out)).sqrt();
            let reach = x + y + (R - out) + half;
            for z in [-2., 4.] {
                for c in [1., 2.5] {
                    let (body, lid) = recessed([x, y, z], R, c, cx);
                    let d = (reach - (22.25 - c)) / SQRT_2 + 1e-4;
                    let done = direct::move_faces(&body, &[lid], Motion::Offset(mm(d)), cx);
                    let done = done.unwrap();
                    let at = format!("{proofs:?} {x} {y} {z} c {c} d {d}");
                    let k = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        k.is_clean() && k.class == scx_check::Class::Solid,
                        "{at}: {k:?}"
                    );
                    let cap = |h: f64| PI * h * h * (3. * R - h) / 3.;
                    let leg = c - d * SQRT_2;
                    let past = R - (22.25 - leg - x - y) / SQRT_2;
                    let ball = 4. / 3. * PI * R * R * R - cap(out) - cap(past);
                    let want = 21. * 23.5 * 20. - 10. * leg * leg - ball;
                    let v = volume(&done.body);
                    assert!((v - want).abs() < 1e-6, "{at}: {v} against {want}");
                }
            }
        }
    }
}

/// The move of `lid` by `d` on a budget of `limit`, and the work it charged.
fn within(
    body: &Brep,
    lid: FaceId,
    d: f64,
    proofs: Proofs,
    limit: u64,
) -> (Result<Done<scx_local::Moved>, OffsetError>, u64) {
    let doc = Document::default();
    let set = Settings::new().with_proofs(proofs).with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let made = direct::move_faces(body, &[lid], Motion::Offset(mm(d)), cx);
    (made, scratch.charged())
}

fn owes_a_pair(done: &Done<scx_local::Moved>) -> bool {
    done.report.warnings.iter().any(|w| {
        matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::EditPairs
            }
        )
    })
}

/// Over limits from nothing to plenty, under both proofs, the move of `lid` by `d` is
/// `right` or out of budget, never another body and never another refusal, and the last limit
/// too small is one short of one that is enough.
fn every_limit_is_enough_or_exhausted(
    body: &Brep,
    lid: FaceId,
    d: f64,
    right: impl Fn(&Done<scx_local::Moved>, &str),
) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (whole, work) = within(body, lid, d, proofs, u64::MAX);
        right(&whole.unwrap(), &format!("{proofs:?} without a limit"));
        let enough = |limit: u64| {
            let at = format!("{proofs:?} limit {limit}, {work} without one");
            match within(body, lid, d, proofs, limit).0 {
                Ok(done) => {
                    right(&done, &at);
                    true
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{at}: {e:?}");
                    false
                }
            }
        };
        // A pair's share is an even part of what is left, so the move can need more than it
        // spends.
        let (mut short, mut most) = (0, work.max(1) * 256);
        assert!(!enough(short) && enough(most), "{proofs:?}: {work}");
        for k in 1..24 {
            enough(work * k / 16);
        }
        while most - short > 1 {
            let mid = short + (most - short) / 2;
            if enough(mid) {
                most = mid;
            } else {
                short = mid;
            }
        }
        assert!(!enough(most - 1) && enough(most), "{proofs:?}: {most}");
    }
}

/// A limit the breakthrough's searches do not fit in ends the move, and never returns the
/// chamfer standing whole through the ball.
#[test]
fn a_breakthrough_on_a_short_budget_is_exhausted() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    let d = d_rim() + 1e-4;
    every_limit_is_enough_or_exhausted(&body, lid, d, |done, at| {
        assert!(!owes_a_pair(done), "{at}");
        holds(&done.body, d, 2, &mut PlainCx::new().cx(&doc));
    });
}

/// The chamfer moved short of the ball: every pair is proved clear, or the limit ended it.
#[test]
fn a_clear_edit_beside_a_ball_on_a_short_budget_is_exhausted() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = stock(cx);
    let d = -1.3;
    let cap = |h: f64| PI * h * h * (3. * R - h) / 3.;
    let leg = 1. - d * SQRT_2;
    let want = 21. * 23.5 * 20. - 10. * leg * leg - (4. / 3. * PI * R * R * R - cap(0.5));
    every_limit_is_enough_or_exhausted(&body, lid, d, |done, at| {
        assert!(!owes_a_pair(done), "{at}");
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
        assert!(c.is_clean(), "{at}: {c:?}");
        let v = volume(&done.body);
        assert!((v - want).abs() < 1e-6, "{at}: {v} against {want}");
    });
}

/// The chamfer's plane past the corner of the undercut chamber by the very distance two places
/// may be apart and be one: no budget settles whether the corner is cut, so the body stands
/// and owes the pair, and only a limit too small for the search ends the move.
#[test]
fn a_touch_at_the_allowance_is_owed_and_not_exhausted() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (body, lid) = slotted(cx);
    // The chamber's corner is on x + y = 18.5; its walls are cut `reach` from it.
    let exact = Accuracy::ZERO;
    let reach = coincidence_reach_3d(body.resolution(), exact, exact, 11.75).mm();
    let d = (18.5 - reach - 21.25) / SQRT_2;
    let leg = 1. - d * SQRT_2;
    let want = 21. * 23.5 * 20. - 10. * leg * leg - (40. + 8.);
    every_limit_is_enough_or_exhausted(&body, lid, d, |done, at| {
        assert!(owes_a_pair(done), "{at}: {:?}", done.report.warnings);
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
        assert!(c.list.is_empty(), "{at}: {c:?}");
        let v = volume(&done.body);
        assert!((v - want).abs() < 1e-6, "{at}: {v} against {want}");
    });
}

/// Row PF6506: a chamfer moved out to or past the ridge its two walls meet in is gone, and the
/// edge is sharp again, with a recess in the body or none: from where it was, or back out from
/// a move inward (clear of the recess, into it, or with it wholly inside the chamfer). A thousandth short of the ridge it stays.
/// Truth: the block less the part of the ball inside it.
#[test]
fn a_chamfer_moved_out_past_its_ridge_closes() {
    let doc = Document::default();
    let ridge = 0.5_f64.sqrt();
    let block = 21. * 23.5 * 20.;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let set = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        // The ball's centre and radius, and how far it stands out of its wall.
        let balls: [Option<([f64; 2], f64, f64)>; 4] = [
            None,
            Some(([8., 7.], 3., 0.5)),
            Some(([6., 9.5], 3., 0.75)),
            Some(([4., 9.5], 5., 2.75)),
        ];
        for ball in balls {
            for z in [-2., 4.] {
                let (body, lid) = match ball {
                    None => {
                        let size = [mm(21.), mm(23.5), mm(20.)];
                        let b = scx_make::block(&frame(-10.5, -11.75, -10.), size, cx);
                        chamfered(&b.unwrap().body, cx)
                    }
                    Some(([x, y], r, _)) => recessed([x, y, z], r, 1., cx),
                };
                let gone = ball.map_or(0., |(_, r, out)| {
                    4. / 3. * PI * r * r * r - PI * out * out * (3. * r - out) / 3.
                });
                // At -1.45 the first ball is a ring inside the chamfer; the others notch it.
                for first in [0., -0.5, -1.2, -1.45] {
                    let (from, lid) = if first == 0. {
                        (body.clone(), lid)
                    } else {
                        let ask = Motion::Offset(mm(first));
                        let done = direct::move_faces(&body, &[lid], ask, cx).unwrap();
                        let kept = done.changes.faces.kept(lid);
                        let [kept] = kept.as_slice() else {
                            panic!("{ball:?} {first}: {kept:?}");
                        };
                        let kept = *kept;
                        (done.body, kept)
                    };
                    for total in [ridge - 1e-3, ridge, ridge + 0.2] {
                        let at = format!("{proofs:?} {ball:?} z {z} {first} to {total}");
                        let ask = Motion::Offset(mm(total - first));
                        let done = match direct::move_faces(&from, &[lid], ask, cx) {
                            Ok(done) => done,
                            Err(e) => panic!("{at}: {e:?}"),
                        };
                        let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
                        assert!(
                            c.is_clean() && c.class == scx_check::Class::Solid,
                            "{at}: {c:?}"
                        );
                        let stays = total < ridge;
                        let faces = 6 + usize::from(stays) + usize::from(ball.is_some());
                        assert_eq!(done.body.faces().len(), faces, "{at}");
                        let kept = done.changes.faces.kept(lid).len();
                        assert_eq!(kept, usize::from(stays), "{at}");
                        let leg = (1. - total * SQRT_2).max(0.);
                        let want = block - gone - 10. * leg * leg;
                        let v = volume(&done.body);
                        assert!((v - want).abs() < 1e-6, "{at}: {v} against {want}");
                        // said once, on the middle of the sharp edge (row PF7500): used up on
                        // the ridge, short of the end asked for past it
                        let said: Vec<_> = done
                            .report
                            .warnings
                            .iter()
                            .filter_map(|w| match w.kind {
                                WarningKind::FaceUsedUp { at, after, .. } => {
                                    Some((at, after, false))
                                }
                                WarningKind::EndedShort { at, reached, .. } => {
                                    Some((at, reached, true))
                                }
                                _ => None,
                            })
                            .collect();
                        if stays {
                            assert_eq!(said, [], "{at}");
                            continue;
                        }
                        let [(p, Some(after), short)] = said[..] else {
                            panic!("{at}: {said:?}")
                        };
                        assert_eq!(short, total > ridge, "{at}");
                        assert!(
                            (after.mm() - (ridge - first)).abs() < 1e-7,
                            "{at}: {after:?}"
                        );
                        for (got, want) in p.iter().zip([10.5, 11.75, 0.]) {
                            assert!((got.mm() - want).abs() < 1e-7, "{at}: {p:?}");
                        }
                    }
                }
            }
        }
    }
}

/// Row PF6506: the same beside a second recess, which the closing chamfer does not reach. The
/// second ball's own farthest point toward the chamfer is past the chamfer's plane, but the
/// recess is not: it opens through the side wall by a whole circle, in two arcs at the
/// ball's seam. Raised to open through the top as well, by part of a circle, it is not read
/// there, and the move is right or refused for the gap it leaves, never for another cause.
#[test]
fn a_chamfer_closes_beside_a_second_recess_that_does_not_reach_it() {
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let set = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        for (z, whole) in [(6., true), (8.5, false)] {
            let size = [mm(21.), mm(23.5), mm(20.)];
            let mut cut = scx_make::block(&frame(-10.5, -11.75, -10.), size, cx)
                .unwrap()
                .body;
            for at in [[6., 9.5, -4.], [10., 5.7, z]] {
                let ball = scx_make::sphere(&frame(at[0], at[1], at[2]), mm(R), cx).unwrap();
                let less = scx_boolean::BooleanOp::Subtract;
                cut = scx_boolean::boolean(&cut, &ball.body, less, cx)
                    .unwrap()
                    .body;
            }
            // The edge sharp again: the block less its two recesses.
            let want = volume(&cut);
            if whole {
                let ball = 4. / 3. * PI * R * R * R;
                let cap = |h: f64| PI * h * h * (3. * R - h) / 3.;
                let truth = 21. * 23.5 * 20. - (2. * ball - cap(0.75) - cap(2.5));
                assert!((want - truth).abs() < 1e-6, "{want} against {truth}");
            }
            let (body, lid) = chamfered(&cut, cx);
            let inward = direct::move_faces(&body, &[lid], Motion::Offset(mm(-1.2)), cx).unwrap();
            let kept = inward.changes.faces.kept(lid);
            let [lid] = kept.as_slice() else {
                panic!("{proofs:?} z {z}: {kept:?}");
            };
            for past in [0., 0.2] {
                let at = format!("{proofs:?} z {z} past {past}");
                let ask = Motion::Offset(mm(1.2 + 0.5_f64.sqrt() + past));
                let done = match direct::move_faces(&inward.body, &[*lid], ask, cx) {
                    Ok(done) => done,
                    Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::GapDoesNotClose { .. },
                    )))) if !whole => {
                        continue;
                    }
                    Err(e) => panic!("{at}: {e:?}"),
                };
                let c = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
                assert!(
                    c.is_clean() && c.class == scx_check::Class::Solid,
                    "{at}: {c:?}"
                );
                assert!(done.changes.faces.kept(*lid).is_empty(), "{at}");
                let v = volume(&done.body);
                assert!((v - want).abs() < 1e-6, "{at}: {v} against {want}");
            }
        }
    }
}
