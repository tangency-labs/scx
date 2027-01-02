// Written for solidcorex. Apache-2.0.
//! Row `PF2691`: an M10 shaft cut by a right- and a left-handed thread groove together.
//!
//! Each groove is the M10 external thread's modelled groove: the trapezoid from the root
//! radius `4.1881...` (half-width `0.1875`) out past the crest to `5.075` (flanks at 30°),
//! screwed 8 turns about the z axis from `z = -1.5`, the right hand about `+z` at pitch 1.5
//! and the left about `-z` at pitch -1.5, both starting on the `+y` half-plane. The two are
//! united and the union subtracted from a cylinder of radius 5 and height 9.
//!
//! The grooves' crests lie on one cylinder (radius 5.075) and so do their roots; each crest is
//! a band that winds round without closing, so it has no seam. United, the crests' pieces
//! merge into one face that winds round the cylinder at both ends and needs a seam: the union
//! refused (`Winds`, reported as NURBS not intersected after a foot) until the merged face was
//! given its surface's own seam ruling, cut where it crosses the face's boundary (the pin's
//! `complete_merged_face_seam`).
//!
//! The volume each cut removes is a closed form. A helical groove whose section lies in a
//! plane through the axis removes the same area from every cross-section, so over the shaft
//! one hand removes `2π · L/P · ∫ 2h(r) r dr` (root to 5), with `h(r)` the half-width. Two
//! hands remove twice that less their overlap: in each cross-section, along a circle of radius
//! `r` the two grooves' centres drift apart at a uniform rate over a half pitch, so the overlap
//! is the mean over `d` in `[0, P/2]` of `max(0, 2h - d) + max(0, 2h - (P - d))`, integrated in
//! closed form for each `r`. Taken over whole half pitches of the shaft (nine is twelve), it is
//! exact. The pin builds the same cut and removes the same volume to 1.4e-8.
//!
//! The shaft starts at `z = 0.1` in the first test. SolidCraft's shaft starts at `z = 0`, where a
//! crossing of the two roots' edges lies exactly on the shaft's end (row `PF2794`): the union's
//! vertex there lies `1.37e-6` below it, so a `2.4e-5` stretch of the root helix lies on the end
//! beside the end's section of the root cylinder, the two joining the same vertices within the
//! resolution. They are one edge, the helix's (the end's section folded into it), and the end
//! passes beside it. The second test cuts at `z = 0`, at `z = 0.75` (the two hands' flanks
//! cross in the shaft's end planes) and at `z = 0.3`, between them.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, NurbsSite, boolean,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, RegionId};
use scx_make::{Screw, ScrewAxis, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The groove's section in the plane through the axis: (radius, height from the start).
const SECTION: [[f64; 2]; 4] = [
    [ROOT, -0.1875],
    [5.075, -0.699_551_270_189_222],
    [5.075, 0.699_551_270_189_222],
    [ROOT, 0.1875],
];
/// The root radius: `5 - 5P√3/16` at the pitch.
const ROOT: f64 = 4.188_101_183_952_089;
/// The thread's pitch.
const PITCH: f64 = 1.5;
/// Where the shaft starts on the axis.
const FOOT: f64 = 0.1;
/// The closed-form volume one hand removes from the shaft (module docs).
const ONE_HAND: f64 = 120.584_571_882_651_52;
/// The closed-form volume both hands remove (module docs).
const BOTH_HANDS: f64 = 165.382_337_859_497_06;

/// The groove of one hand: `1.0` right, `-1.0` left.
fn groove(hand: f64) -> Brep {
    screwed(hand, 8.0)
}

/// The groove of one hand over `turns`.
fn screwed(hand: f64, turns: f64) -> Brep {
    let doc = Document::default();
    let c: Vec<Point2> = SECTION.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let base = Point3::new(0.0, 0.0, -1.5);
    // The section's plane: x along `+y` (the radius), y along `+z`.
    let plane = Frame::new(base, Vec3::X, Vec3::Y).unwrap();
    let axis = ScrewAxis {
        origin: base,
        direction: Vec3::Z * hand,
    };
    let motion = Screw {
        pitch: PITCH * hand,
        turns,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn shaft(foot: f64) -> Brep {
    let doc = Document::default();
    let f = Frame::new(Point3::new(0.0, 0.0, foot), Vec3::Z, Vec3::X).unwrap();
    let r = Length::from_mm(5.0);
    cylinder(&f, r, Length::from_mm(9.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

/// Whether every point along the helix of `hand` through the `+y` half-plane at the start's
/// height (radius 4.6, inside the groove's walls there; heights 1.5 to 7.5) lies outside
/// `body`: the groove of that hand runs along it.
fn grooved_along(body: &Brep, hand: f64) -> bool {
    let r = 4.6;
    (0..48).all(|k| {
        let a = f64::from(k) * TAU / 12.0;
        // Right-handed about +z: from +y toward -x; left-handed the mirror.
        let p = Point3::new(
            -hand * r * fmath::sin(a),
            r * fmath::cos(a),
            1.5 + PITCH * a / TAU,
        );
        let class = classify_point(body, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
        class == PointClass::In(RegionId::OUTSIDE)
    })
}

#[test]
fn both_hands_cut_the_closed_form_volume() {
    let (right, left) = (groove(1.0), groove(-1.0));
    let s = shaft(FOOT);
    let whole = volume(&s);
    for (hand, g) in [(1.0, &right), (-1.0, &left)] {
        let cut = op(&s, g, BooleanOp::Subtract);
        near(whole - volume(&cut), ONE_HAND, "one hand");
        assert!(grooved_along(&cut, hand), "{hand}: its own helix");
        assert!(!grooved_along(&cut, -hand), "{hand}: the other helix");
    }
    let both = op(&right, &left, BooleanOp::Union);
    let cut = op(&s, &both, BooleanOp::Subtract);
    near(whole - volume(&cut), BOTH_HANDS, "both hands");
    assert!(
        grooved_along(&cut, 1.0) && grooved_along(&cut, -1.0),
        "both"
    );
    // No defect. The check leaves each pair of crossing flanks (one of each hand, meeting at a
    // few degrees along their crossing) undecided at its allowance: it does not prove them
    // apart there (the union's own pairs, not the cut's or the seam's).
    let doc = Document::default();
    let found =
        scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
}

/// `PF2794`: the shaft at `z = 0` (SolidCraft's case: both its ends on a crossing of the roots'
/// edges), at `z = 0.75` (both ends where the flanks cross) and at `z = 0.3` removes the same
/// closed form, both grooves along it, with no defect.
#[test]
fn both_hands_cut_where_their_edges_cross_the_ends() {
    let both = op(&groove(1.0), &groove(-1.0), BooleanOp::Union);
    for foot in [0.0, 0.75, 0.3] {
        let s = shaft(foot);
        let cut = op(&s, &both, BooleanOp::Subtract);
        near(volume(&s) - volume(&cut), BOTH_HANDS, "both hands");
        assert!(
            grooved_along(&cut, 1.0) && grooved_along(&cut, -1.0),
            "{foot}: both"
        );
        let doc = Document::default();
        let found =
            scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{foot}: {:?}", found.list);
    }
}

/// `PF13477`: the hands cut one after the other, either first. At `z = 0` both ends of the shaft hold
/// a crossing of the two root edges, where three curves (the root edges and the first groove's
/// flank in the end) meet in pairs at three places 2.4e-5 apart. At `z = 0.3` they hold none.
#[test]
fn one_hand_cut_after_the_other_where_their_edges_cross_the_ends() {
    for foot in [0.0, 0.3] {
        for first in [1.0, -1.0] {
            let s = shaft(foot);
            let one = op(&s, &groove(first), BooleanOp::Subtract);
            let cut = op(&one, &groove(-first), BooleanOp::Subtract);
            let what = format!("{foot}, {first} first");
            near(volume(&s) - volume(&cut), BOTH_HANDS, &what);
            assert!(
                grooved_along(&cut, 1.0) && grooved_along(&cut, -1.0),
                "{what}: both"
            );
            let doc = Document::default();
            let found =
                scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full)
                    .unwrap();
            assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        }
    }
}

/// The groove of one hand in a rod of radius `r` and length `h` at `pitch`, from a pitch below it to one
/// above: the trapezoid of [`SECTION`] at that pitch. It starts at `start`, +x or +y.
fn rod_groove([r, pitch, h]: [f64; 3], hand: f64, start: Vec3) -> Brep {
    let doc = Document::default();
    let (root, out) = (r - 5.0 * pitch * 3.0_f64.sqrt() / 16.0, r + 0.05 * pitch);
    let (foot, wide) = (0.125 * pitch, (out - root) / 3.0_f64.sqrt());
    let c = [
        [root, -foot],
        [out, -foot - wide],
        [out, foot + wide],
        [root, foot],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let base = Point3::new(0.0, 0.0, -pitch);
    let plane = Frame::new(base, start.cross(Vec3::Z), start).unwrap();
    let axis = ScrewAxis {
        origin: base,
        direction: Vec3::Z * hand,
    };
    let motion = Screw {
        pitch: pitch * hand,
        turns: h / pitch + 2.0,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// `PF13477`, the reported part: a rod of radius 6, 10.5 long, at a pitch of 1.75. The first groove's
/// root edge and its flank's curve in the end are 1.14e-5 apart where the other groove's root edge, which
/// lies between them, leaves the end: they stay two edges. The volume removed is the closed form above
/// for this section, over twelve half pitches.
#[test]
fn a_rod_six_pitches_long_gets_both_hands_one_after_the_other() {
    let size = [6.0, 1.75, 10.5];
    let doc = Document::default();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let [r, _, h] = size.map(Length::from_mm);
    let rod = (cylinder(&f, r, h, &mut PlainCx::new().cx(&doc)).unwrap()).body;
    for first in [1.0, -1.0] {
        let one = op(&rod, &rod_groove(size, first, Vec3::Y), BooleanOp::Subtract);
        let cut = op(
            &one,
            &rod_groove(size, -first, Vec3::Y),
            BooleanOp::Subtract,
        );
        let gone = volume(&rod) - volume(&cut);
        assert!((gone - 270.703_637_8).abs() < 2e-6, "{first} first: {gone}");
        let found =
            scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{first} first: {:?}", found.list);
    }
}

/// `PF13477`: rods of whole pitches at which the second groove's flank crosses the first's crest edge and its
/// flank's curve in the end at one place, within 2.4e-5 of their corner; and the first cut's body
/// as its spline copy. What the second groove has in common with the cut rod, either operand first, is
/// what the second cut takes away. The rod's seam is at +x. Where the grooves start there, as the last rod's do,
/// the rod 6 long at a pitch of 1.5 is still refused (`LoopSense`), and so is the spline copy.
#[test]
fn the_crest_s_corner_in_the_end_gets_both_hands() {
    for (size, spline, start) in [
        ([6.0, 1.5, 6.0], false, Vec3::Y),
        ([5.0, 1.5, 9.0], true, Vec3::Y),
        ([5.0, 1.25, 5.0], false, Vec3::X),
    ] {
        let doc = Document::default();
        let sampled = |a: &Brep, b: &Brep, how: BooleanOp| {
            let settings = Settings::new().with_proofs(Proofs::Sample);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = boolean(a, b, how, &mut cx);
            out.unwrap_or_else(|e| panic!("{size:?} {how:?}: {e:?}"))
                .body
        };
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let [r, _, h] = size.map(Length::from_mm);
        let rod = (cylinder(&f, r, h, &mut PlainCx::new().cx(&doc)).unwrap()).body;
        let one = sampled(&rod, &rod_groove(size, 1.0, start), BooleanOp::Subtract);
        let one = if spline {
            scx_bodyq::nurbs_twin(&one, &[]).unwrap().body
        } else {
            one
        };
        let left = rod_groove(size, -1.0, start);
        let cut = sampled(&one, &left, BooleanOp::Subtract);
        let found =
            scx_check::check(&cut, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{size:?}: {:?}", found.list);
        let gone = volume(&one) - volume(&cut);
        for (a, b) in [(&one, &left), (&left, &one)] {
            let both = volume(&sampled(a, b, BooleanOp::Intersect));
            assert!((both - gone).abs() < 1e-5, "{size:?}: {both} {gone}");
        }
    }
}

/// The second cut's own work is paid for: what it uses is enough and one less is not, and a stop comes out
/// as one.
#[test]
fn the_second_hand_pays_for_its_work() {
    let one = op(&shaft(0.0), &groove(1.0), BooleanOp::Subtract);
    let left = groove(-1.0);
    let cut = |limit: u64, stop: &Stop| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let done = boolean(&one, &left, BooleanOp::Subtract, &mut cx);
        done.map(|d| d.report.work)
    };
    let go = Stop::new();
    let used = cut(1 << 40, &go).unwrap();
    assert_eq!(cut(used, &go).unwrap(), used);
    let short = cut(used - 1, &go);
    // past an edge read by its samples, stages 4 on name a spent budget by that edge
    assert!(
        matches!(
            short,
            Err(BooleanError::Exhausted { .. }
                | BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                    site: NurbsSite::Ranged,
                    ..
                }))
        ),
        "{short:?}"
    );
    let stopped = Stop::new();
    stopped.set();
    let out = cut(1 << 40, &stopped);
    assert!(matches!(out, Err(BooleanError::Cancelled)), "{out:?}");
}

/// `PF2895`, `PF2911`, `PF2954`: the grooves over 9 turns (both ends past the shaft's), the
/// shaft a hair above SolidCraft's start. At feet `1.3e-6`, `1.37e-6` and `1.4e-6` the end
/// plane's section of each hand's flank is read by its samples along the union's fitted
/// flank-flank edge (a planar spiral from the roots' crossing out to the shaft's rim) while
/// it is proved to leave it, just past the edge's coincidence, and the plane lies on neither
/// flank. Read along, the end and the flank would meet at that edge while their own crossing
/// stands past their accuracy from it (a `FacesCross` at the full check, as the pin's body
/// at `1.37e-6`). Placed beside the edge as a section of its own (PF2911, now withdrawn), it
/// bounds with the crease a strip of the flank `foot / sin 30` wide in exact geometry
/// (`2.74e-6` at `1.37e-6`), thinner than the resolution, which the 12-10 sub-resolution
/// ruling (a) calls absent and the full check could not decide. So both ops refuse it as
/// thinner than the resolution. At `1.5e-6` nothing is placed and both refuse as before
/// (`NonManifold`); at `1.2e-6` the section is read along the edge and both build.
///
/// PF2656 (12-11): with each net's gap added to the records (pcurves `+e`,
/// crease edges by the angle form, Sampled `NetGap`, where the march's gap proof is missing),
/// feet `0` to `2e-6` build both ops alike (64 / 90 faces, volumes `541.4760091960` /
/// `829.0629197445`, Full: no findings, 134 / 100 `SsiRefused` undecided); foot `3e-6`
/// refuses at the foot (`Nurbs` `AfterFoot`), foot `5e-6` builds with 2 `FacesCross` and 2
/// `LoopsCross` undecided. Brett's ruling (12-11) accepts the feet as built only once those
/// undecided pairs are shown to be no crossings, which is not done: the refusal this test
/// asserts is not met by PF2656 and is not yet replaced, so it waits on PF2954.
#[test]
#[ignore = "PF2954: PF2656 builds the feet; refuse or build waits on the undecided pairs at 5e-6"]
fn both_hands_refuse_a_section_proved_off_the_crease_it_follows() {
    let both = op(&screwed(1.0, 9.0), &screwed(-1.0, 9.0), BooleanOp::Union);
    let doc = Document::default();
    for (foot, thin) in [
        (1.3e-6, true),
        (1.37e-6, true),
        (1.4e-6, true),
        (1.5e-6, false),
    ] {
        let s = shaft(foot);
        for how in [BooleanOp::Subtract, BooleanOp::Union] {
            let got = boolean(&s, &both, how, &mut PlainCx::new().cx(&doc)).map(|_| ());
            let refused = match got {
                Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })) => true,
                Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold { .. })) => false,
                other => panic!("{foot} {how:?}: {other:?}"),
            };
            assert_eq!(refused, thin, "{foot} {how:?}");
        }
    }
}
