// Written for solidcorex. Apache-2.0.
//! A rim rounded through holes broken out through its side, shelled past its rounds (row
//! PF7688). The rounds come off the cavity's source as one band between the top and the
//! stretches of the side and of the holes' walls: the side is met once between each two holes,
//! and a hole's own seam may end inside its wall's stretch.
//!
//! The cone is stage 6 of test 7 of the CAD acid tests (github.com/theironchef/cad-acid-tests,
//! Apache-2.0), built from its dimensions; the drums are the same rim in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, NoClosure, delete_faces};
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::UnitVec3;
use scx_offset::{Join, OffsetError, draft_faces, shell};
use scx_surface::{Plane, Surface};

use crate::sc_b11::{
    at, block, chamfer, cut, cylinder, face_at, fillet, mm, polygon, rel, sound, vol, with_cx,
};

/// The faces of `b` drafted by `deg` about z = 0, pulled up.
fn drafted(b: &Brep, faces: &[FaceId], deg: f64) -> Result<Brep, OffsetError> {
    let neutral = Plane::new(at([0.0; 3]));
    with_cx(|cx| {
        draft_faces(
            b,
            faces,
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromFace(deg.to_radians()),
            cx,
        )
        .map(|d| d.body)
    })
}

/// A drum r 35, 50 high, with holes r 5 from z = 30 at `holes` (degrees) round r 32, each
/// broken out through its side; `rounded`, its top's rim and the holes' edges rounded 0.5.
fn drum(holes: &[f64], rounded: bool) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let on = |r: f64, a: f64| {
        let a = a.to_radians();
        [r * fmath::cos(a), r * fmath::sin(a), 50.0]
    };
    let mut b = cylinder([0.0; 3], up, 35.0, 50.0);
    for &a in holes {
        let [x, y, _] = on(32.0, a);
        b = cut(&b, &cylinder([x, y, 30.0], up, 5.0, 21.0));
    }
    if !rounded {
        return b;
    }
    let mut picks = Vec::new();
    for (i, &a) in holes.iter().enumerate() {
        let next = holes.get(i + 1).copied().unwrap_or(holes[0] + 360.0);
        picks.push(on(35.0, 0.5 * (a + next)));
        picks.push(on(27.0, a));
    }
    fillet(&b, &picks, 0.5)
}

/// The area the circles r `a` and r `b`, `d` apart, share.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    let part = |a: f64, b: f64| {
        let h = (d * d + a * a - b * b) / (2.0 * d);
        a * a * fmath::acos(h / a) - h * (a * a - h * h).sqrt()
    };
    part(a, b) + part(b, a)
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn try_hollowed(b: &Brep, proofs: Proofs, t: f64) -> Result<Brep, OffsetError> {
    let open = [face_at(b, [0.0; 3])];
    under(proofs, |cx| shell(b, &open, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

/// `b` shelled 2 inward, open at the bottom, in both modes: one solid of volume `want`.
fn hollows(what: &str, b: &Brep, want: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let s = try_hollowed(b, proofs, 2.0).unwrap_or_else(|e| panic!("{what} {proofs:?}: {e:?}"));
        sound(what, &s);
        assert!(
            rel(vol(&s), want) < 1e-9,
            "{what} {proofs:?}: {} for {want}",
            vol(&s)
        );
    }
}

const RIMS: [&[f64]; 7] = [
    // one hole, its wall's seam outside the drum, then inside
    &[0.0],
    &[180.0],
    &[0.0, 40.0],
    &[10.0, 130.0],
    &[0.0, 180.0],
    &[0.0, 60.0, 120.0, 180.0, 240.0, 300.0],
    // the drum's own seam in a stretch of its rim too
    &[7.0, 67.0, 127.0, 187.0, 247.0, 307.0],
];

/// The wall 2 is wider than the rounds, so the cavity is that of the drum with sharp edges:
/// r 33, up to z = 48, less the holes grown to r 7 from z = 28 up.
#[test]
fn a_rim_rounded_through_broken_out_holes_shells() {
    for holes in RIMS {
        let k = holes.len() as f64;
        let cavity = PI * 33.0 * 33.0 * 48.0 - 20.0 * k * lens(33.0, 7.0, 32.0);
        for rounded in [false, true] {
            let b = drum(holes, rounded);
            hollows(&format!("{holes:?} {rounded}"), &b, vol(&b) - cavity);
        }
    }
}

/// The faces of `b` whose surfaces are tori: the rounds.
fn rounds(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The rounds of a rim taken off leave the drum with its sharp edges, two holes that run into
/// each other (stretches of the rim with no side between) as well.
#[test]
fn a_rim_s_rounds_through_holes_come_off() {
    for holes in RIMS.into_iter().chain([&[0.0, 15.0][..]]) {
        let (b, sharp) = (drum(holes, true), drum(holes, false));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let d = under(proofs, |cx| delete_faces(&b, &rounds(&b), cx))
                .unwrap_or_else(|e| panic!("{holes:?} {proofs:?}: {e:?}"))
                .body;
            sound(&format!("{holes:?}"), &d);
            assert!(rel(vol(&d), vol(&sharp)) < 1e-11, "{holes:?}: {}", vol(&d));
            assert_eq!(d.faces().count(), sharp.faces().count(), "{holes:?}");
        }
    }
}

/// `b` with every face a net, and `faces` there.
fn as_nets(b: &Brep, faces: &[FaceId]) -> (Brep, Vec<FaceId>) {
    let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    let ids: Vec<FaceId> = twin.faces().map(scx_brep::Face::id).collect();
    let there = |f: &FaceId| ids[b.faces().position(|x| x.id() == *f).unwrap()];
    let faces = faces.iter().map(there).collect();
    (twin, faces)
}

/// [`under`] with no net read as the plane or cylinder it is.
fn unread<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The same with every face a net (row PF8819): the top is a flat net, and the holes' walls are
/// nets of most of a turn.
#[test]
fn a_rim_s_rounds_come_off_faces_that_are_nets() {
    for holes in RIMS {
        let (round, sharp) = (drum(holes, true), drum(holes, false));
        let (b, gone) = as_nets(&round, &rounds(&round));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let d = unread(proofs, |cx| delete_faces(&b, &gone, cx))
                .unwrap_or_else(|e| panic!("{holes:?} {proofs:?}: {e:?}"))
                .body;
            sound(&format!("{holes:?}"), &d);
            assert!(rel(vol(&d), vol(&sharp)) < 1e-9, "{holes:?}: {}", vol(&d));
            assert_eq!(d.faces().count(), sharp.faces().count(), "{holes:?}");
        }
    }
}

/// A cone from r 10 to r 0.5 over 10, its apex 0.53 above the top, both rims rounded, every
/// face a net: the side runs on past both its ends, and keeps no more than its rims reach.
#[test]
fn a_cone_of_nets_loses_both_its_rounds_and_keeps_no_more_side_than_it_uses() {
    let sharp = with_cx(|cx| {
        scx_make::cone(&at([0.0; 3]), [mm(10.0), mm(0.5)], mm(10.0), cx)
            .unwrap()
            .body
    });
    let b = fillet(&sharp, &[[10.0, 0.0, 0.0], [0.5, 0.0, 10.0]], 0.05);
    assert_eq!(rounds(&b).len(), 2);
    let (b, gone) = as_nets(&b, &rounds(&b));
    let want = PI * 10.0 / 3.0 * (100.0 + 5.0 + 0.25);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let d = unread(proofs, |cx| delete_faces(&b, &gone, cx))
            .unwrap()
            .body;
        sound("cone, both rims", &d);
        assert!(rel(vol(&d), want) < 1e-9, "{proofs:?}: {}", vol(&d));
        assert_eq!(d.faces().count(), 3);
        // the side's net ends at the two rims
        let side = d.faces().find(|f| {
            let on = |z: f64| f.uses().any(|u| (u.start().point().z - z).abs() < 1e-6);
            on(0.0) && on(10.0)
        });
        let Surface::Nurbs(n) = side.unwrap().surface() else {
            panic!("no net")
        };
        let z = n.points().points().iter().map(|p| p[2]);
        let (lo, hi) = z.fold((f64::MAX, f64::MIN), |(lo, hi), z| (lo.min(z), hi.max(z)));
        assert!(lo.abs() < 1e-4 && (hi - 10.0).abs() < 1e-4, "{lo} {hi}");
    }
}

/// A block's top, chamfered 0.5 all round, with two pockets through its front whose walls lean
/// out 1 in 3 up to z = 9 and are closed in by lips from there to the top at z = 10; `lips`
/// false, the pockets lean out to the top and nothing is chamfered.
fn pocketed(second: f64, lips: bool) -> Brep {
    let mut b = block([0.0; 3], [60.0, 40.0, 10.0]);
    if lips {
        let rim = [
            [30.0, 0.0, 10.0],
            [30.0, 40.0, 10.0],
            [0.0, 20.0, 10.0],
            [60.0, 20.0, 10.0],
        ];
        b = chamfer(&b, &rim, 0.5);
    }
    // a pocket's rectangle, the walls out by `by`
    let tool = |x: f64, deep: f64, [from, to]: [f64; 2], by: [f64; 2]| {
        let at_height = |z: f64, by: f64| {
            let c = [
                [x - by, -5.0],
                [x + 8.0 + by, -5.0],
                [x + 8.0 + by, deep + by],
                [x - by, deep + by],
            ];
            LoftSection::new(at([0.0, 0.0, z]), polygon(&c))
        };
        with_cx(|cx| {
            loft(
                &[at_height(from, by[0]), at_height(to, by[1])],
                &Loft::new(LoftRules::as_saved()),
                cx,
            )
            .unwrap()
            .body
        })
    };
    for (x, deep) in [(10.0, 8.0), (second, 14.0)] {
        if lips {
            b = cut(&b, &tool(x, deep, [3.0, 9.0], [0.0, 2.0]));
            b = cut(&b, &tool(x, deep, [9.0, 11.0], [2.0, 0.0]));
        } else {
            b = cut(&b, &tool(x, deep, [3.0, 12.0], [0.0, 3.0]));
        }
    }
    b
}

/// The faces of `b` that touch its top, less the top.
fn round_the_top(b: &Brep) -> Vec<FaceId> {
    let top = face_at(b, [30.0, 30.0, 10.0]);
    let mut out: Vec<FaceId> = b
        .face(top)
        .unwrap()
        .uses()
        .flat_map(|u| u.edge().fins().map(|f| f.face).collect::<Vec<_>>())
        .filter(|&f| f != top)
        .collect();
    out.sort();
    out.dedup();
    out
}

/// The front is met in three stretches. With the pockets 4 apart at z = 9 their walls, run on
/// to the top, stay 10/3 apart; 0.4 apart at z = 9 they pass each other below the top, and no
/// top closes the gap: refused, naming what a gap no closure takes names.
#[test]
fn stretches_that_would_cross_are_refused() {
    let b = pocketed(26.0, true);
    let gone = round_the_top(&b);
    assert_eq!(gone.len(), 4 + 2 + 6);
    let d = with_cx(|cx| delete_faces(&b, &gone, cx)).unwrap().body;
    sound("apart", &d);
    let sharp = pocketed(26.0, false);
    assert!(
        rel(vol(&d), vol(&sharp)) < 1e-11,
        "{} {}",
        vol(&d),
        vol(&sharp)
    );

    let b = pocketed(22.4, true);
    let gone = round_the_top(&b);
    let e = with_cx(|cx| delete_faces(&b, &gone, cx)).unwrap_err();
    assert!(
        matches!(
            &e,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                why: NoClosure::NotEnclosed,
                ..
            }))
        ),
        "{e:?}"
    );
}

/// The same block with every face a net: the loop on the top is read there too, so the pockets
/// apart build and those that would pass each other are refused (row PF8819).
#[test]
fn stretches_that_would_cross_on_a_flat_net_are_refused() {
    for (second, builds) in [(26.0, true), (22.4, false)] {
        let b = pocketed(second, true);
        let (b, gone) = as_nets(&b, &round_the_top(&b));
        match unread(Proofs::Sample, |cx| delete_faces(&b, &gone, cx)) {
            Ok(d) => {
                assert!(builds, "{second}: built, {}", vol(&d.body));
                sound("apart, nets", &d.body);
                let sharp = vol(&pocketed(second, false));
                assert!(rel(vol(&d.body), sharp) < 1e-9, "{}", vol(&d.body));
            }
            Err(e) => {
                assert!(!builds, "{second}: {e:?}");
                assert!(
                    matches!(
                        &e,
                        LocalError::Refused(LocalRefusal::Delete(
                            DeleteRefusal::GapDoesNotClose { .. }
                        )) | LocalError::Unsupported(_)
                    ),
                    "{e:?}"
                );
            }
        }
    }
}

/// The acid test's cone: r 100 to 40 over 200, holes r 5 from z = 150 round r 32, the side
/// drafted to 18 degrees, the rim and the holes' edges at the top rounded 0.5. The cavity is
/// that of the body with sharp edges, whose own shell's volume is derived apart from both
/// kernels (202872.719, six holes). The figure for one hole is scx's own measurement from
/// before the row, not an outside value.
#[test]
fn a_drafted_cone_rounded_through_six_holes_shells() {
    let own = fmath::atan(0.3);
    let rim = 100.0 - 200.0 * fmath::tan(18f64.to_radians());
    for (holes, want) in [(1u32, 185_939.656_849), (6, 202_861.602)] {
        let mut b = with_cx(|cx| {
            scx_make::cone(&at([0.0; 3]), [mm(100.0), mm(40.0)], mm(200.0), cx)
                .unwrap()
                .body
        });
        let on = |r: f64, deg: f64, z: f64| {
            let a = deg.to_radians();
            [r * fmath::cos(a), r * fmath::sin(a), z]
        };
        let mut picks = vec![on(rim, 30.0, 200.0)];
        for k in 0..holes {
            let a = 60.0 * f64::from(k);
            b = cut(
                &b,
                &cylinder(on(32.0, a, 150.0), [0.0, 0.0, 1.0], 5.0, 51.0),
            );
            picks.push(on(27.0, a, 200.0));
            if k > 0 {
                picks.push(on(rim, a + 30.0, 200.0));
            }
        }
        let side = face_at(&b, on(85.0, 30.0, 50.0));
        let sharp = drafted(&b, &[side], 18.0 - own.to_degrees()).unwrap();
        let b = fillet(&sharp, &picks, 0.5);
        let shelled = vol(&try_hollowed(&sharp, Proofs::Prove, 2.0).unwrap());
        if holes == 6 {
            assert!((shelled - 202_872.719).abs() < 0.05, "{shelled}");
        }
        let hollow = vol(&b) - (vol(&sharp) - shelled);
        assert!((hollow - want).abs() < 0.5, "{hollow} for {want}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let s = try_hollowed(&b, proofs, 2.0).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            sound("cone", &s);
            assert!(
                (vol(&s) - hollow).abs() < 1e-5,
                "{proofs:?} {} for {hollow}",
                vol(&s)
            );
        }
        // every face a net (row PF8819); the case lab holds the six holes so
        if holes == 1 {
            let (nets, open) = as_nets(&b, &[face_at(&b, [0.0; 3])]);
            let s = unread(Proofs::Sample, |cx| {
                shell(&nets, &open, mm(-2.0), Join::Extend, cx)
            })
            .unwrap_or_else(|e| panic!("{holes} holes, nets: {e:?}"))
            .body;
            sound("cone of nets", &s);
            assert!((vol(&s) - hollow).abs() < 1e-3, "{} for {hollow}", vol(&s));
        }
        if holes == 6 {
            // the pocket's liner, r 60 to 62 and 80 to 82 high, is a solid of its own
            let b = cut(&b, &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 60.0, 81.0));
            let open = [face_at(&b, [80.0, 0.0, 0.0])];
            let s = with_cx(|cx| shell(&b, &open, mm(-2.0), Join::Extend, cx))
                .unwrap()
                .body;
            sound("cone and pocket", &s);
            let liner = PI * (62.0 * 62.0 * 82.0 - 60.0 * 60.0 * 80.0);
            assert!((vol(&s) - hollow - liner).abs() < 1e-5, "{}", vol(&s));
        }
    }
}
