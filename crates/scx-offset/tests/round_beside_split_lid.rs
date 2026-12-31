// Written for solidcorex. Apache-2.0.
//! A round beside a face in pieces (issue 1402). A block 40 x 30 x 20 with its top front edge
//! rounded 3 and its lid split at x = 23, the round moved by 1: it kept its axis, 23997.595 for
//! 23965.664, clean and without a word. The pieces of one surface are one support, so a split
//! changes no result, and stays. A round whose supports are not found is refused by name.
//!
//! The volumes by hand: a round of `r` takes `(1 - pi / 4) r^2` off a square edge, for its length.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};
use std::collections::BTreeSet;

use scx_base::error::ErrorKind;
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve2, Line2};
use scx_make::Turn;
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

use crate::sc_b12::{block, cut, cylinder, extrude_xy, face_at, fillet, frame, mm, polygon, rel};
use crate::sc_b12::{torus, union, vol, with_cx};

/// What a round of 1 takes off a square edge 1 long.
const Q: f64 = 1.0 - FRAC_PI_4;
/// The places of the lid, the front wall and the round of [`whole`].
const LID: [f64; 3] = [35.0, 20.0, 20.0];
const WALL: [f64; 3] = [35.0, 0.0, 8.0];
const ROUND: [f64; 3] = [35.0, 3.0 * IN, 20.0 - 3.0 * IN];
/// How far a round of 1 stands off each side of its edge at its middle.
const IN: f64 = 1.0 - FRAC_1_SQRT_2;

/// The block with its top front edge rounded 3.
fn whole() -> Brep {
    fillet(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &[[20.0, 0.0, 20.0]],
        3.0,
    )
}

/// `b` with its face at `on` split by the plane through `p` square to `n`.
fn split(b: &Brep, on: [f64; 3], p: [f64; 3], n: [f64; 3]) -> Brep {
    let x = if n[2] == 0.0 {
        [0.0, 0.0, 1.0]
    } else {
        [n[2], 0.0, -n[0]]
    };
    let s = Surface::Plane(Plane::new(frame(p, n, x)));
    let on = [face_at(b, on)];
    with_cx(|cx| split_faces(b, &on, &[Tool::Surface(&s)], cx))
        .unwrap()
        .body
}

/// The faces of `b` on the surface of the face at `q`.
fn pieces(b: &Brep, q: [f64; 3]) -> Vec<FaceId> {
    let one = b.face(face_at(b, q)).unwrap();
    let same = |s: &Surface| match (s, one.surface()) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            let (n, m) = (a.frame().z().as_vec(), b.frame().z().as_vec());
            n.cross(m).length() < 1e-9
                && (a.frame().origin() - b.frame().origin()).dot(m).abs() < 1e-9
        }
        (a, b) => a == b,
    };
    b.faces()
        .filter(|f| f.id() == one.id() || same(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The faces of `b` on the surfaces at `places`, each to move by its distance.
fn asks(b: &Brep, places: &[([f64; 3], f64)]) -> Vec<(FaceId, f64)> {
    let of = |&(q, d): &([f64; 3], f64)| pieces(b, q).into_iter().map(move |f| (f, d));
    places.iter().flat_map(of).collect()
}

struct Made {
    body: Brep,
    warned: Vec<WarningKind>,
}

/// `asks` moved, with exact or with sampled proofs.
fn offset(b: &Brep, asks: &[(FaceId, f64)], proofs: Proofs) -> Result<Made, OffsetError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    offset_faces(b, &asks, Join::Extend, &mut cx).map(|d| Made {
        warned: d.report.warnings.iter().map(|w| w.kind).collect(),
        body: d.body,
    })
}

fn faces(b: &Brep) -> BTreeSet<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The planes of `b`, the pieces of a split among them.
fn flats(b: &Brep) -> BTreeSet<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// What is wrong with `b` as a sound solid of the volume `want`.
fn wrong(b: &Brep, want: f64) -> Option<String> {
    let c = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    let got = vol(b);
    (!(c.is_clean() && c.class == Class::Solid) || rel(got, want) > 1e-9)
        .then(|| format!("{got} for {want}, {c:?}"))
}

/// What is wrong with `asks` on `b`, both proofs: the volume `want`, a clean full check, and where
/// `stays` as many faces and edges as `b` has, its planes the same faces.
fn built(what: &str, b: &Brep, asks: &[(FaceId, f64)], want: f64, stays: bool) -> Vec<String> {
    let mut bad = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let found = match offset(b, asks, proofs) {
            Err(e) => Some(format!("{e:?}")),
            Ok(m)
                if stays
                    && (counts(&m.body) != counts(b) || !flats(b).is_subset(&faces(&m.body))) =>
            {
                Some(format!("{:?} for {:?}", counts(&m.body), counts(b)))
            }
            Ok(m) => wrong(&m.body, want),
        };
        bad.extend(found.map(|w| format!("{what}, {proofs:?}: {w}")));
    }
    bad
}

/// What is wrong with `asks` on `b` where the round is to be refused for what `named` takes.
fn refused(
    what: &str,
    b: &Brep,
    asks: &[(FaceId, f64)],
    named: impl Fn(BlendWhy) -> bool,
) -> Vec<String> {
    let mut bad = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let found = match offset(b, asks, proofs) {
            Err(OffsetError::Unsupported(OffsetUnsupported::Blend { why, .. })) if named(why) => {
                None
            }
            Err(e) => Some(format!("{e:?}")),
            Ok(m) => Some(format!("built, {}", vol(&m.body))),
        };
        bad.extend(found.map(|w| format!("{what}, {proofs:?}: {w}")));
    }
    bad
}

fn supports(why: BlendWhy) -> bool {
    why == BlendWhy::Supports
}

#[track_caller]
fn none(bad: &[String]) {
    assert!(bad.is_empty(), "{bad:#?}");
}

/// [`whole`] and its splits that leave the round between pieces: the lid in two square to the round
/// and aslant, in three, and in a T whose third piece lies off the round; the wall in two, and both.
fn splits() -> Vec<(&'static str, Brep)> {
    let x = [1.0, 0.0, 0.0];
    let b = whole();
    let two = split(&b, LID, [23.0, 0.0, 0.0], x);
    let t = split(&b, LID, [0.0, 12.0, 0.0], [0.0, 1.0, 0.0]);
    vec![
        ("three", split(&two, LID, [31.0, 0.0, 0.0], x)),
        ("aslant", split(&b, LID, [23.0, 3.0, 0.0], [1.0, 0.4, 0.0])),
        (
            "near the end",
            split(&b, LID, [39.9, 3.0, 0.0], [1.0, 0.5, 0.0]),
        ),
        ("T", split(&t, [35.0, 5.0, 20.0], [23.0, 0.0, 0.0], x)),
        ("the wall", split(&b, WALL, [23.0, 0.0, 0.0], x)),
        ("both", split(&two, WALL, [11.0, 0.0, 0.0], [1.0, 0.0, 0.2])),
        ("whole", b),
        ("two", two),
    ]
}

/// The block's volume with its lid, its wall and its round moved, the round then of `r`.
fn left(lid: f64, wall: f64, r: f64) -> f64 {
    40.0 * (30.0 + wall) * (20.0 + lid) - 40.0 * Q * r * r
}

/// The issue's four rows, and the same beside every other split.
#[test]
fn a_round_beside_a_split_lid_changes_its_radius() {
    for (d, want) in [(1.0, 23_965.663_706), (-1.0, 23_862.654_825)] {
        assert!((left(0.0, 0.0, 3.0 - d) - want).abs() < 1e-6);
    }
    let mut bad = Vec::new();
    for (what, b) in splits() {
        for d in [1.0, -1.0] {
            let want = left(0.0, 0.0, 3.0 - d);
            let round = asks(&b, &[(ROUND, d)]);
            bad.extend(built(&format!("{what} by {d}"), &b, &round, want, true));
        }
    }
    none(&bad);
}

/// The pieces of the lid moved, alone, with the round, with the wall and with both: the round
/// follows, changes its radius, or turns about its own axis, as beside a whole lid.
#[test]
fn a_split_lid_moves_with_its_round() {
    let mut bad = Vec::new();
    for (what, b) in splits() {
        for (lid, wall, round, r) in [
            (1.0, 0.0, 0.0, 3.0),
            (-1.0, 0.0, 0.0, 3.0),
            (0.0, 1.0, 0.0, 3.0),
            (1.0, 2.0, 0.0, 3.0),
            (1.0, 0.0, 1.0, 2.0),
            (-1.0, 0.0, -1.0, 4.0),
            (0.0, 1.0, 1.0, 2.0),
            (1.0, 1.0, 1.0, 4.0),
            (-1.0, -1.0, -1.0, 2.0),
        ] {
            let of = [(LID, lid), (WALL, wall), (ROUND, round)];
            let of: Vec<_> = of.into_iter().filter(|a| a.1 != 0.0).collect();
            let name = format!("{what}: lid {lid}, wall {wall}, round {round}");
            let want = left(lid, wall, r);
            bad.extend(built(&name, &b, &asks(&b, &of), want, true));
        }
    }
    none(&bad);
}

/// A split that runs into the end of the round's edge: one piece lies along the whole round, the
/// other touches its corner. At either end, on planes and with every face on its net.
#[test]
fn a_split_into_the_end_of_the_round_changes_nothing() {
    let mut bad = Vec::new();
    let ends = [([40.0, 3.0, 0.0], 20.0), ([0.0, 3.0, 0.0], -20.0)];
    for (p, y) in ends {
        let b = split(&whole(), [20.0, 20.0, 20.0], p, [27.0, y, 0.0]);
        assert_eq!(pieces(&b, [20.0, 3.5, 20.0]).len(), 2);
        let on_nets = nurbs_twin_of(&b, &Vec::from_iter(faces(&b))).unwrap().body;
        for (of, want) in [
            (&[(ROUND, 1.0)][..], left(0.0, 0.0, 2.0)),
            (&[(ROUND, -1.0)], left(0.0, 0.0, 4.0)),
            (&[(LID, 1.0)], left(1.0, 0.0, 3.0)),
            (&[(LID, 1.0), (ROUND, 1.0)], left(1.0, 0.0, 2.0)),
        ] {
            // (the twin keeps the ids)
            let asks = asks(&b, of);
            for (on, b) in [("planes", &b), ("nets", &on_nets)] {
                let name = format!("{on}, into {p:?}: {of:?}");
                bad.extend(built(&name, b, &asks, want, false));
            }
        }
    }
    none(&bad);
}

/// With the round alone on its net it is right. With the lid in pieces on nets, which no one record
/// has, it is refused by name, and right where it moves about its own axis.
#[test]
fn a_round_beside_a_split_lid_on_nets_is_right_or_refused() {
    let mut bad = Vec::new();
    for (what, b) in splits()
        .into_iter()
        .filter(|(what, _)| ["two", "T", "both"].contains(what))
    {
        let round = face_at(&b, ROUND);
        let flat: Vec<_> = faces(&b).into_iter().filter(|&f| f != round).collect();
        let all = Vec::from_iter(faces(&b));
        let on = |f: &[FaceId]| nurbs_twin_of(&b, f).unwrap().body;
        let (round, flat, all) = (on(&[round]), on(&flat), on(&all));
        for (of, want) in [
            (&[(ROUND, 1.0)][..], left(0.0, 0.0, 2.0)),
            (&[(ROUND, -1.0)], left(0.0, 0.0, 4.0)),
            (&[(LID, 1.0)], left(1.0, 0.0, 3.0)),
            (&[(LID, 1.0), (ROUND, 1.0)], left(1.0, 0.0, 2.0)),
            (&[(WALL, 1.0), (ROUND, 1.0)], left(0.0, 1.0, 2.0)),
        ] {
            let asks = asks(&b, of);
            let name = format!("{what}: {of:?}");
            bad.extend(built(&name, &round, &asks, want, true));
            bad.extend(refused(&format!("{name}, planes"), &flat, &asks, supports));
            bad.extend(refused(&format!("{name}, copy"), &all, &asks, supports));
        }
        let with = asks(&b, &[(LID, 1.0), (WALL, 1.0), (ROUND, 1.0)]);
        for b in [&round, &flat, &all] {
            bad.extend(built(what, b, &with, left(1.0, 1.0, 4.0), true));
        }
    }
    none(&bad);
}

/// The lid's pieces moved unlike: the round has three supports.
#[test]
fn one_piece_of_a_split_lid_moved_is_refused() {
    let b = split(&whole(), LID, [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let (one, other) = (face_at(&b, LID), face_at(&b, [5.0, 20.0, 20.0]));
    let round = face_at(&b, ROUND);
    let mut bad = Vec::new();
    for of in [
        &[(one, 1.0)][..],
        &[(other, -1.0)],
        &[(one, 1.0), (round, 1.0)],
        &[(one, 1.0), (other, 2.0)],
    ] {
        bad.extend(refused(&format!("{of:?}"), &b, of, supports));
    }
    none(&bad);
}

/// Two pieces of the lid stored as two planes are one support where they lie within an eighth of the
/// zone, 1.25e-6 mm, of each other: apart by as much, or drifting by it over either piece where one leans.
/// Just inside, each move is that beside the lid whole. Just outside, and up to the zone, where the
/// body is still sound, it is refused by name. On a short block a rail that leans 1e-8 rad off tangent
/// comes first ([`BlendWhy::NotTangent`]).
#[test]
fn pieces_on_two_planes_are_one_support_up_to_an_eighth_of_the_zone() {
    let most = 1.25e-6;
    let tangent = 1e-8;
    let mut bad = Vec::new();
    for long in [40.0, 400.0] {
        let b = block([0.0; 3], [long, 30.0, 20.0]);
        let b = fillet(&b, &[[20.0, 0.0, 20.0]], 3.0);
        let b = split(&b, LID, [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let (round, lid) = (face_at(&b, ROUND), pieces(&b, LID));
        assert_eq!(lid.len(), 2);
        assert_eq!(b.resolution().zone().mm() / 8.0, most);
        // the piece `f` higher by `up`, and leaning by `lean` about the split; the edges stay
        let laid = |f: FaceId, up: f64, lean: f64| {
            let about = Point3::new(23.0, 0.0, 20.0);
            let turn = Affine::rotation(about, Vec3::Y, lean).unwrap();
            let up = Affine::translation(Vec3::Z * up);
            let at = b.face(f).unwrap().surface().transformed(&turn).unwrap().0;
            let at = at.transformed(&up).unwrap().0;
            let mut draft = b.edit();
            draft.edit_face(f, |r| r.surface = at).unwrap();
            let doc = Document::default();
            draft.finish(&doc).map_err(|e| e.cause).unwrap().0
        };
        // the angle at which one piece drifts so far from the other at the end of the longer
        let drift = most / (long - 23.0_f64).max(23.0);
        assert_eq!(drift < tangent, long > 40.0);
        let hair = |why| matches!(why, BlendWhy::NotTangent { .. });
        let leans: fn(BlendWhy) -> bool = if drift < tangent { supports } else { hair };
        let lean = drift.min(tangent);
        for &f in &lid {
            for (up, lean, named) in [
                (0.95 * most, 0.0, None),
                (-0.95 * most, 0.0, None),
                (0.0, 0.95 * lean, None),
                (0.0, -0.95 * lean, None),
                (1.05 * most, 0.0, Some(supports as fn(BlendWhy) -> bool)),
                (-1.05 * most, 0.0, Some(supports)),
                (4.0 * most, 0.0, Some(supports)),
                (-7.9 * most, 0.0, Some(supports)),
                (0.0, 1.05 * lean, Some(leans)),
                (0.0, -1.05 * lean, Some(leans)),
            ] {
                let b = laid(f, up, lean);
                let sound = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
                assert!(sound.is_clean(), "{up:e} {lean:e}: {sound:?}");
                for (l, r) in [(0.0, 1.0), (0.0, -1.0), (1.0, 0.0), (-1.0, 0.0), (1.0, 1.0)] {
                    let what = format!("{long}, {f:?} {up:e} {lean:e}, lid {l}, round {r}");
                    let of: Vec<_> = lid.iter().map(|&f| (f, l)).chain([(round, r)]).collect();
                    let of: Vec<_> = of.into_iter().filter(|(_, d)| *d != 0.0).collect();
                    if let Some(named) = named {
                        bad.extend(refused(&what, &b, &of, named));
                        continue;
                    }
                    let want = left(l, 0.0, 3.0 - r) * long / 40.0;
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let found = offset(&b, &of, proofs).map(|m| {
                            let c =
                                with_cx(|cx| scx_check::check(&m.body, cx, Scope::Full).unwrap());
                            let same = c.is_clean() && counts(&m.body) == counts(&b);
                            // (the piece itself lies up to `most` off)
                            (same, rel(vol(&m.body), want) < 1e-7)
                        });
                        if !matches!(found, Ok((true, true))) {
                            bad.push(format!("{what}, {proofs:?}: {found:?}"));
                        }
                    }
                }
            }
        }
    }
    none(&bad);
}

/// Two faces at one height beside a slot are no neighbours, so not one support: a notch whose tip
/// meets the round's rail, where they share a corner alone, a slot as deep as the rail, and one into the
/// round. A round cut so was moved about its own axis, 22415.664 beside the slot, clean. Asked with
/// both and the wall it does move so. On nets it is refused by name too.
#[test]
fn faces_beside_a_slot_are_not_one_support() {
    let notch = [[20.0, 3.0], [30.0, 40.0], [10.0, 40.0]];
    let slot = |y: f64| block([15.0, y, 15.0], [10.0, 40.0, 10.0]);
    let mut bad = Vec::new();
    for (what, tool, gone) in [
        (
            "notch",
            extrude_xy(polygon(&notch), 15.0, 30.0),
            27.0 * 27.0 * 10.0 / 37.0,
        ),
        ("slot", slot(3.0), 270.0),
        ("slot into the round", slot(1.0), 0.0),
    ] {
        let b = cut(&whole(), &tool);
        assert_eq!(pieces(&b, LID).len(), 2, "{what}");
        let on_nets = nurbs_twin_of(&b, &Vec::from_iter(faces(&b))).unwrap().body;
        for of in [
            &[(ROUND, 1.0)][..],
            &[(ROUND, -1.0)],
            &[(LID, 1.0)],
            &[(LID, 1.0), (ROUND, 1.0)],
        ] {
            let name = format!("{what}: {of:?}");
            bad.extend(refused(&name, &b, &asks(&b, of), supports));
            let copy = offset(&on_nets, &asks(&b, of), Proofs::Prove);
            let named = |e: &OffsetError| matches!(e, OffsetError::Unsupported(_));
            if !copy.as_ref().is_err_and(named) {
                bad.push(format!("{name} on nets: {:?}", copy.map(|m| vol(&m.body))));
            }
        }
        if gone > 0.0 {
            let with = asks(&b, &[(LID, 1.0), (WALL, 1.0), (ROUND, 1.0)]);
            let want = left(1.0, 1.0, 4.0) - gone * 6.0;
            bad.extend(built(what, &b, &with, want, true));
        }
    }
    none(&bad);
}

/// A relief in a whole lid along the round: the round moved alone is refused for the cut, where it
/// was moved about its own axis. It still follows the lid.
#[test]
fn a_round_cut_by_a_relief_is_not_moved_about_its_axis() {
    let b = cut(&whole(), &block([15.0, 3.0, 15.0], [10.0, 10.0, 10.0]));
    let cut = |why| matches!(why, BlendWhy::Cut { .. });
    let mut bad = Vec::new();
    for of in [
        &[(ROUND, 1.0)][..],
        &[(ROUND, -1.0)],
        &[(LID, 1.0), (ROUND, 1.0)],
    ] {
        bad.extend(refused(&format!("{of:?}"), &b, &asks(&b, of), cut));
    }
    let want = left(1.0, 0.0, 3.0) - 600.0;
    bad.extend(built("lid", &b, &asks(&b, &[(LID, 1.0)]), want, false));
    none(&bad);
}

/// Two rounds mitred at a corner beside a split lid: a chain comes off whole, and the split with it.
/// Refused by name for either round and for the lid. With both on their nets the one that lies on one
/// piece alone changes its radius as beside the lid whole, where the other stays or moves with the
/// faces it rolls on.
#[test]
fn a_chain_beside_a_split_lid_is_refused() {
    let whole = fillet(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &[[20.0, 0.0, 20.0], [0.0, 15.0, 20.0]],
        3.0,
    );
    let b = split(&whole, LID, [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let side = [3.0 * IN, 20.0, 20.0 - 3.0 * IN];
    let on = |b: &Brep| {
        let rounds = [face_at(b, ROUND), face_at(b, side)];
        nurbs_twin_of(b, &rounds).unwrap().body
    };
    let (nets, whole) = (on(&b), on(&whole));
    let mut bad = Vec::new();
    for of in [
        &[(ROUND, 1.0)][..],
        &[(ROUND, -1.0)],
        &[(side, 1.0)],
        &[(LID, 1.0)],
        &[(LID, 1.0), (side, 1.0)],
    ] {
        let (name, asks) = (format!("{of:?}"), asks(&b, of));
        bad.extend(refused(&name, &b, &asks, supports));
        if of != [(side, 1.0)] {
            bad.extend(refused(&format!("{name}, nets"), &nets, &asks, supports));
        }
    }
    for d in [1.0, -1.0] {
        for of in [
            &[(side, d)][..],
            &[(side, d), (ROUND, d), (LID, d), (WALL, d)],
        ] {
            let want = offset(&whole, &asks(&whole, of), Proofs::Prove).unwrap();
            let want = vol(&want.body);
            bad.extend(built(&format!("{of:?}"), &nets, &asks(&b, of), want, false));
        }
    }
    none(&bad);
}

/// Rounds of 3 and 2 along two sides of the lid: split across, both lie between pieces; with the front
/// strip alone split, one of them comes off and goes back as before.
#[test]
fn two_rounds_beside_a_split_lid_move_together() {
    let b = fillet(&whole(), &[[20.0, 30.0, 20.0]], 2.0);
    let across = split(&b, LID, [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let strip = split(&b, LID, [0.0, 12.0, 0.0], [0.0, 1.0, 0.0]);
    let strip = split(&strip, [35.0, 5.0, 20.0], [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let back = [35.0, 30.0 - 2.0 * IN, 20.0 - 2.0 * IN];
    let mut bad = Vec::new();
    for (what, b) in [("across", &across), ("strip", &strip)] {
        for (lid, by, r) in [(1.0, 0.0, [3.0, 2.0]), (0.0, 1.0, [2.0, 1.0])] {
            for (lid, by, r) in [(lid, by, r), (1.0, by, r)] {
                let of = [(LID, lid), (ROUND, by), (back, by)];
                let of: Vec<_> = of.into_iter().filter(|a| a.1 != 0.0).collect();
                let want = 1200.0 * (20.0 + lid) - 40.0 * Q * (r[0] * r[0] + r[1] * r[1]);
                bad.extend(built(
                    &format!("{what}: {of:?}"),
                    b,
                    &asks(b, &of),
                    want,
                    true,
                ));
            }
        }
    }
    none(&bad);
}

/// A round that closes up leaves its edge sharp with a warning, beside a split lid as beside a whole one.
/// With the lid moved too it is refused by name: its pieces join as the round comes off.
#[test]
fn a_round_beside_a_split_lid_that_closes_up_leaves_the_edge_sharp() {
    let b = split(&whole(), LID, [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for d in [3.0, 4.0] {
        let of = asks(&b, &[(ROUND, d)]);
        none(&built("closed", &b, &of, 24000.0, false));
        let warned = offset(&b, &of, Proofs::Prove).unwrap().warned;
        let closed = |w: &WarningKind| matches!(w, WarningKind::PickNotHonoured { why } if *why == NotHonoured::RoundCollapses);
        assert!(warned.iter().any(closed), "{warned:?}");
    }
    let with = asks(&b, &[(LID, 3.0), (ROUND, 3.0)]);
    none(&refused("with the lid", &b, &with, supports));
    // all three moved in by the radius: the round closes up too, and no piece is named as missing
    let all = asks(&b, &[(LID, -3.0), (WALL, -3.0), (ROUND, -3.0)]);
    none(&refused("with the lid and the wall", &b, &all, supports));
}

/// A strip of 2 beside the round, in two pieces: the round grown to 4 stays on it, and to 5 and 6 it
/// uses it up. That is a change of topology, refused by name.
#[test]
fn a_round_that_uses_up_the_pieces_beside_it_is_refused() {
    let b = split(&whole(), LID, [0.0, 5.0, 0.0], [0.0, 1.0, 0.0]);
    let b = split(&b, [35.0, 4.0, 20.0], [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let of = |d| asks(&b, &[(ROUND, d)]);
    none(&built("to 4", &b, &of(-1.0), left(0.0, 0.0, 4.0), true));
    for d in [-2.0, -3.0] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let e = offset(&b, &of(d), proofs).map(|m| vol(&m.body));
            let named = |e: &OffsetError| {
                matches!(
                    e,
                    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                )
            };
            assert!(e.as_ref().is_err_and(named), "{d}: {e:?}");
        }
    }
}

/// Edges that are not square: 124 degrees within the body, with the wall split aslant, and a hollow
/// one, with the step split.
#[test]
fn rounds_on_other_edges_beside_a_split_face_change_their_radius() {
    let mut bad = Vec::new();
    let section = [[0.0, 0.0], [40.0, 0.0], [60.0, 30.0], [0.0, 30.0]];
    let b = fillet(
        &extrude_xy(polygon(&section), 0.0, 50.0),
        &[[40.0, 0.0, 25.0]],
        4.0,
    );
    let b = split(&b, [10.0, 0.0, 25.0], [0.0, 0.0, 20.0], [0.1, 0.0, 1.0]);
    let half = 0.5 * (PI - fmath::atan(1.5));
    let left = |r: f64| 50.0 * (1500.0 - r * r * (1.0 / fmath::tan(half) - (FRAC_PI_2 - half)));
    let round = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for d in [1.0, -1.0] {
        let name = format!("wedge by {d}");
        bad.extend(built(&name, &b, &[(round, d)], left(4.0 - d), true));
    }

    let l = cut(
        &block([0.0; 3], [100.0, 60.0, 40.0]),
        &block([-1.0, -1.0, 20.0], [102.0, 31.0, 30.0]),
    );
    let l = fillet(&l, &[[50.0, 30.0, 20.0]], 10.0);
    let (step, hollow) = (
        [80.0, 5.0, 20.0],
        [80.0, 30.0 - 10.0 * IN, 20.0 + 10.0 * IN],
    );
    let l = split(&l, step, [50.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for (of, up, r) in [
        (&[(hollow, 2.0)][..], 0.0, 12.0),
        (&[(hollow, -3.0)], 0.0, 7.0),
        (&[(step, 2.0)], 2.0, 10.0),
        (&[(step, 2.0), (hollow, 2.0)], 2.0, 12.0),
    ] {
        let want = 100.0 * (60.0 * 40.0 - 30.0 * (20.0 - up) + Q * r * r);
        let name = format!("step: {of:?}");
        bad.extend(built(&name, &l, &asks(&l, of), want, true));
    }
    none(&bad);
}

/// The rim of a post rounded, its top or its side in pieces: the round is a ring. The seams of the post
/// and of the ring lie at 0 degrees; the split turns round them, through them at 0.
#[test]
fn a_rim_round_beside_a_split_top_or_side_changes_its_radius() {
    // a post of `rad` and `h` with its rim rounded `r`
    let left = |r: f64, rad: f64, h: f64| {
        let corner = r * r * (rad - r) + r * r * r / 2.0;
        let round = (rad - r) * FRAC_PI_4 * r * r + r * r * r / 3.0;
        PI * rad * rad * h - 2.0 * PI * (corner - round)
    };
    let post = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let post = fillet(&post, &[[0.0, 10.0, 20.0]], 3.0);
    let ring = post
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id();
    assert!((vol(&post) - left(3.0, 10.0, 20.0)).abs() < 1e-6);
    let mut bad = Vec::new();
    for turn in [0.0, 30.0, 90.0, 200.0_f64] {
        let (s, c) = fmath::sin_cos(turn.to_radians());
        let n = [-s, c, 0.0];
        // (each part's surface asked whole, so where on it does not matter)
        let (top, side) = ([1.0, 2.0, 20.0], [10.0 * 0.6, 10.0 * 0.8, 8.0]);
        for (what, b) in [
            ("top", split(&post, top, [0.0; 3], n)),
            ("side", split(&post, side, [0.0; 3], n)),
        ] {
            assert!(b.faces().count() > post.faces().count(), "{what} {turn}");
            for (of, want) in [
                (vec![(ring, 1.0)], left(2.0, 10.0, 20.0)),
                (vec![(ring, -1.0)], left(4.0, 10.0, 20.0)),
                (asks(&b, &[(top, 1.0)]), left(3.0, 10.0, 21.0)),
                (asks(&b, &[(side, 1.0)]), left(3.0, 11.0, 20.0)),
            ] {
                let name = format!("{what} split at {turn}: {of:?}");
                bad.extend(built(&name, &b, &of, want, true));
            }
        }
    }
    none(&bad);
}

/// The four rows with the block turned and set down away from the origin.
#[test]
fn a_turned_block_moves_its_round_the_same() {
    let doc = Document::default();
    let turn =
        Affine::rotation(Point3::new(3.0, -7.0, 11.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mut bad = Vec::new();
    for (what, b) in splits() {
        // (the turned body keeps the ids)
        let (round, lid) = (asks(&b, &[(ROUND, 1.0)]), asks(&b, &[(LID, 1.0)]));
        let mut turned = b.edit();
        turned.transform(&turn, &doc).unwrap();
        let b = turned.finish(&doc).unwrap().0;
        let back: Vec<_> = round.iter().map(|&(f, _)| (f, -1.0)).collect();
        for (of, want) in [
            (&round, left(0.0, 0.0, 2.0)),
            (&back, left(0.0, 0.0, 4.0)),
            (&lid, left(1.0, 0.0, 3.0)),
        ] {
            bad.extend(built(&format!("{what}: {of:?}"), &b, of, want, true));
        }
    }
    none(&bad);
}

/// On a grant that is short the offset says so, and on a set stop it stops: never another body.
#[test]
fn a_round_beside_a_split_lid_on_a_short_grant_says_so() {
    let b = split(&whole(), LID, [23.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let doc = Document::default();
    let on = |grant: u64, stopped: bool| {
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks: Vec<_> = asks(&b, &[(LID, 1.0), (ROUND, 1.0)])
            .into_iter()
            .map(|(f, d)| (f, mm(d)))
            .collect();
        offset_faces(&b, &asks, Join::Extend, &mut cx).map(|d| (vol(&d.body), d.report.work))
    };
    let all = Settings::new().budget().limit();
    let (want, work) = on(all, false).unwrap();
    assert!(rel(want, left(1.0, 0.0, 2.0)) < 1e-9);
    assert!(work > 0);
    for part in 1..16 {
        match on(work * part / 16, false) {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{part}: {e:?}"),
            Ok((v, _)) => assert!(rel(v, want) < 1e-9, "{part}: {v}"),
        }
    }
    assert_eq!(on(all, true), Err(OffsetError::Stopped));
}

/// The answer does not depend on the order the lid was split in, on the order of the picks, nor on how
/// the edge between two pieces is divided (whose idle corners go, as in any move).
#[test]
fn how_the_lid_was_split_makes_no_difference() {
    let at = [9.0, 23.0, 31.0];
    let made = |order: [usize; 3]| {
        order.iter().fold(whole(), |b, &k| {
            let lid = pieces(&b, LID);
            let s = Surface::Plane(Plane::new(frame(
                [at[k], 3.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
            )));
            with_cx(|cx| split_faces(&b, &lid, &[Tool::Surface(&s)], cx))
                .unwrap()
                .body
        })
    };
    let one = made([0, 1, 2]);
    // the edge between two pieces in three
    let mut draft = one.edit();
    let lid = pieces(&one, LID);
    let between = one
        .edges()
        .find(|e| e.fins().all(|n| lid.contains(&n.face)))
        .unwrap()
        .id();
    draft.split_edge(between, 7.0).unwrap();
    draft.split_edge(between, 4.0).unwrap();
    let doc = Document::default();
    let parted = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
    assert_eq!(counts(&parted)[1], counts(&one)[1] + 2);
    let mut bad = Vec::new();
    for (what, b) in [
        ("left to right", &one),
        ("right to left", &made([2, 1, 0])),
        ("middle first", &made([1, 2, 0])),
        ("a divided edge", &parted),
    ] {
        for (of, want) in [
            (&[(ROUND, 1.0)][..], left(0.0, 0.0, 2.0)),
            (&[(ROUND, -1.0)], left(0.0, 0.0, 4.0)),
            (&[(LID, 1.0)], left(1.0, 0.0, 3.0)),
            (&[(LID, 1.0), (ROUND, 1.0)], left(1.0, 0.0, 2.0)),
        ] {
            let mut asks = asks(b, of);
            let stays = what != "a divided edge";
            bad.extend(built(&format!("{what}: {of:?}"), b, &asks, want, stays));
            asks.reverse();
            bad.extend(built(
                &format!("{what}, reversed: {of:?}"),
                b,
                &asks,
                want,
                stays,
            ));
        }
    }
    none(&bad);
}

/// Three pieces at three heights a hair apart, each way round: which of them has which height, and so
/// the lowest id, makes no difference. One hair of 1e-6 mm between the outermost and they are one
/// support; two are over the limit of 1.25e-6, though each piece is within it of the next.
#[test]
fn pieces_at_three_heights_are_read_alike_whichever_is_first() {
    let x = [1.0, 0.0, 0.0];
    let b = split(&whole(), LID, [13.0, 0.0, 0.0], x);
    let b = split(&b, LID, [26.0, 0.0, 0.0], x);
    let (round, lid) = (face_at(&b, ROUND), pieces(&b, LID));
    assert_eq!(lid.len(), 3);
    let mut bad = Vec::new();
    for (heights, one) in [
        ([0.0, 1.0, 1.0], true),
        ([1.0, 0.0, 1.0], true),
        ([1.0, 1.0, 0.0], true),
        ([0.0, 1.0, 2.0], false),
        ([0.0, 2.0, 1.0], false),
        ([1.0, 0.0, 2.0], false),
        ([1.0, 2.0, 0.0], false),
        ([2.0, 0.0, 1.0], false),
        ([2.0, 1.0, 0.0], false),
    ] {
        let mut draft = b.edit();
        for (&f, up) in lid.iter().zip(heights) {
            let up = Affine::translation(Vec3::Z * (1e-6 * up));
            let at = b.face(f).unwrap().surface().transformed(&up).unwrap().0;
            draft.edit_face(f, |r| r.surface = at).unwrap();
        }
        let doc = Document::default();
        let b = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
        for d in [1.0, -1.0] {
            let of = [(round, d)];
            if !one {
                bad.extend(refused(&format!("{heights:?} by {d}"), &b, &of, supports));
                continue;
            }
            match offset(&b, &of, Proofs::Prove).map(|m| (counts(&m.body), vol(&m.body))) {
                Ok((n, v)) if n == counts(&b) && rel(v, left(0.0, 0.0, 3.0 - d)) < 1e-7 => {}
                got => bad.push(format!("{heights:?} by {d}: {got:?}")),
            }
        }
    }
    none(&bad);
}

/// A round stored as a net, carried by its radius and more as the lid rises: beside the lid whole or in
/// pieces it stays the quarter round it was. With the lid and the wall out by 3 it was the other three
/// quarters of its circle, 29151.770 for 30282.743, clean.
#[test]
fn a_net_round_carried_past_its_own_radius_stays_a_quarter_round() {
    let mut bad = Vec::new();
    for (what, b) in splits() {
        let round = nurbs_twin_of(&b, &[face_at(&b, ROUND)]).unwrap().body;
        for (lid, wall, by, r) in [
            (2.5, 0.0, 0.0, 3.0),
            (3.0, 0.0, 0.0, 3.0),
            (12.0, 0.0, 0.0, 3.0),
            (0.0, 6.0, 0.0, 3.0),
            (3.0, 3.0, 0.0, 3.0),
            (9.0, 7.0, 0.0, 3.0),
            (2.0, 0.0, 2.0, 1.0),
        ] {
            let of = [(LID, lid), (WALL, wall), (ROUND, by)];
            let of: Vec<_> = of.into_iter().filter(|a| a.1 != 0.0).collect();
            let name = format!("{what}: lid {lid}, wall {wall}, round {by}");
            let asks = asks(&b, &of);
            bad.extend(built(&name, &round, &asks, left(lid, wall, r), true));
        }
    }
    none(&bad);
}

/// The top of a ring rounded over whole, between two walls that do not meet: no edge's round. It moves as
/// a face, and as a half ball on a rod does (#1561): both walls run on up to it and nothing hangs over, with
/// a wall in pieces as with it whole, and with the round as a net. A flat bar with a full round does the same.
#[test]
fn a_full_round_between_walls_in_pieces_moves_as_a_face() {
    let up = [0.0, 0.0, 1.0];
    let ring = cut(
        &cylinder([0.0; 3], up, 20.0, 15.0),
        &cylinder([0.0, 0.0, -1.0], up, 12.0, 30.0),
    );
    let ring = union(&ring, &torus([0.0, 0.0, 15.0], 16.0, 4.0));
    let top = [16.0 * 0.6, 16.0 * 0.8, 19.0];
    // across: the walls 8 apart up to where they meet the circle of `r` about their middle at z 15 again,
    // over it, and the circle's cap on that
    let section = |r: f64| {
        let over = (r * r - 16.0).sqrt();
        8.0 * (15.0 + over) + r * r * fmath::acos(over / r) - over * 4.0
    };
    // the middle goes round at 16
    let want = |r: f64| 2.0 * PI * 16.0 * section(r);
    let outer = split(
        &ring,
        [20.0 * 0.6, 20.0 * 0.8, 8.0],
        [0.0; 3],
        [0.6, 0.8, 0.0],
    );
    let inner = split(
        &ring,
        [12.0 * 0.6, 12.0 * 0.8, 8.0],
        [0.0; 3],
        [0.6, 0.8, 0.0],
    );
    let mut bad = Vec::new();
    for (what, b) in [("whole", &ring), ("outer", &outer), ("inner", &inner)] {
        let round = face_at(b, top);
        let on_net = nurbs_twin_of(b, &[round]).unwrap().body;
        for d in [0.5, 1.0, 2.0] {
            for (kind, b) in [("", b), (" on a net", &on_net)] {
                let name = format!("{what}{kind} by {d}");
                bad.extend(built(&name, b, &[(round, d)], want(4.0 + d), true));
                let how = scx_local::Motion::Offset(mm(d));
                let moved = with_cx(|cx| scx_local::move_faces(b, &[round], how, cx));
                match moved {
                    // the plain move fits the net anew, within 1e-6
                    Ok(m) => {
                        let c = with_cx(|cx| scx_check::check(&m.body, cx, Scope::Full).unwrap());
                        let got = vol(&m.body);
                        if !c.is_clean() || rel(got, want(4.0 + d)) > 1e-7 {
                            bad.push(format!("{name}, moved: {got}, {c:?}"));
                        }
                    }
                    // the made round is refused by name
                    Err(e) if kind.is_empty() && format!("{e:?}").contains("TouchesBlend") => {}
                    Err(e) => bad.push(format!("{name}: {e:?}")),
                }
            }
        }
    }
    let bar = union(
        &block([0.0; 3], [40.0, 8.0, 15.0]),
        &cylinder([0.0, 4.0, 15.0], [1.0, 0.0, 0.0], 4.0, 40.0),
    );
    for d in [0.5, 1.0, 2.0] {
        let round = face_at(&bar, [17.0, 4.0, 19.0]);
        let want = 40.0 * section(4.0 + d);
        bad.extend(built(
            &format!("bar by {d}"),
            &bar,
            &[(round, d)],
            want,
            true,
        ));
    }
    none(&bad);
}

/// A lid in 64 strips: right, with its work in the report. On any shorter grant the offset says so, and on
/// a set stop it stops.
#[test]
fn a_lid_in_many_pieces_is_right_and_says_when_its_grant_is_short() {
    let b = whole();
    let at: Vec<Surface> = (1..64)
        .map(|k| {
            let p = [40.0 * f64::from(k) / 64.0, 0.0, 0.0];
            Surface::Plane(Plane::new(frame(p, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0])))
        })
        .collect();
    let tools: Vec<_> = at.iter().map(Tool::Surface).collect();
    let lid = pieces(&b, LID);
    let b = with_cx(|cx| split_faces(&b, &lid, &tools, cx))
        .unwrap()
        .body;
    assert_eq!(pieces(&b, LID).len(), 64);
    let round = face_at(&b, [35.1, ROUND[1], ROUND[2]]);
    none(&built("64", &b, &[(round, 1.0)], left(0.0, 0.0, 2.0), true));
    let doc = Document::default();
    let on = |grant: u64, stopped: bool| {
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        offset_faces(&b, &[(round, mm(1.0))], Join::Extend, &mut cx)
            .map(|d| (vol(&d.body), d.report.work))
    };
    let all = Settings::new().budget().limit();
    let (_, work) = on(all, false).unwrap();
    // (each strip has four edges: the walk alone is over 64 of them)
    assert!(work > 64 * 4, "{work}");
    for grant in [0, 1, 64, 64 * 4, work / 8, work / 2, work - 1] {
        match on(grant, false) {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
            Ok(got) => panic!("{grant} of {work}: {got:?}"),
        }
    }
    assert_eq!(on(all, true), Err(OffsetError::Stopped));
}

/// `b` with the records of its faces `f` and `g` exchanged: the same body, numbered otherwise.
fn exchanged(b: &Brep, f: FaceId, g: FaceId) -> Brep {
    let mut draft = b.edit();
    let [one, other] = [f, g].map(|f| draft.face_mut(f).unwrap().clone());
    draft.edit_face(f, |r| *r = other).unwrap();
    draft.edit_face(g, |r| *r = one).unwrap();
    let doc = Document::default();
    draft.finish(&doc).map_err(|e| e.cause).unwrap().0
}

/// Between two cones, each in two halves, the round of the ridge is a torus. Its section: a triangle 28
/// wide and 14 high, square at the top, its middle at 16 from the axis, the top rounded by the root of 8.
/// Which half of a cone has the lower id made the middles of the rails lie half a turn apart, where the
/// two cones' normals agree: 20413.096 for 19631.944, clean.
#[test]
fn a_ridge_round_between_divided_cones_is_the_same_in_every_numbering() {
    let p = |x: f64, z: f64| Point2::new(x, z);
    let segs = vec![
        Segment::line(p(2.0, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(18.0, 12.0)),
        Segment::arc(p(16.0, 10.0), p(18.0, 12.0), p(14.0, 12.0), Sense::Forward),
        Segment::line(p(14.0, 12.0), p(2.0, 0.0)),
    ];
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let whole = with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &f, Turn::Full, cx).unwrap().body
    });
    let [outer, inner, top] = [
        [0.0, 24.0, 6.0],
        [0.0, 8.0, 6.0],
        [0.0, 16.0, 10.0 + 8.0_f64.sqrt()],
    ];
    let want = |r: f64| 32.0 * PI * (196.0 - Q * r * r);
    let by = |b: &Brep, d: f64| vec![(face_at(b, top), d)];
    let mut bad = Vec::new();
    for on in [&[outer][..], &[inner], &[outer, inner]] {
        let halves = on.iter().fold(whole.clone(), |b, &q| {
            split(&b, q, [0.0; 3], [0.0, 1.0, 0.0])
        });
        for turned in 0..1 << on.len() {
            let mut b = halves.clone();
            for (k, &q) in on.iter().enumerate().filter(|(k, _)| turned >> k & 1 == 1) {
                let [f, g] = pieces(&b, q)[..] else {
                    panic!("{k}: a cone in two halves");
                };
                b = exchanged(&b, f, g);
            }
            for d in [1.0, -1.0] {
                let name = format!("{on:?}, exchanged {turned:b}, by {d}");
                let want = want(8.0_f64.sqrt() - d);
                bad.extend(built(&name, &b, &by(&b, d), want, true));
            }
        }
    }
    for d in [1.0, -1.0] {
        let want = want(8.0_f64.sqrt() - d);
        bad.extend(built("whole", &whole, &by(&whole, d), want, true));
    }
    none(&bad);
}

/// The block's splits with the pieces of the lid, of the wall and of both numbered the other way round.
#[test]
fn pieces_numbered_the_other_way_round_make_no_difference() {
    let mut bad = Vec::new();
    for (what, b) in splits() {
        for on in [&[LID][..], &[WALL], &[LID, WALL]] {
            let mut other = b.clone();
            for &q in on {
                let of = pieces(&other, q);
                if let (Some(&f), Some(&g), true) = (of.first(), of.last(), of.len() > 1) {
                    other = exchanged(&other, f, g);
                }
            }
            for (lid, wall, by, r) in [
                (0.0, 0.0, 1.0, 2.0),
                (0.0, 0.0, -1.0, 4.0),
                (1.0, 0.0, 0.0, 3.0),
                (1.0, 0.0, 1.0, 2.0),
                (0.0, 1.0, 1.0, 2.0),
            ] {
                let of = [(LID, lid), (WALL, wall), (ROUND, by)];
                let of: Vec<_> = of.into_iter().filter(|a| a.1 != 0.0).collect();
                let name = format!("{what}, {on:?}: lid {lid}, wall {wall}, round {by}");
                let asks = asks(&other, &of);
                bad.extend(built(&name, &other, &asks, left(lid, wall, r), true));
            }
        }
    }
    none(&bad);
}

/// Three pieces of the lid a hair one over the next, the middle one written on a frame 1 mm along: one
/// plane has many frames, and none of them says which pieces are one support. A hair of 1e-6 mm was
/// refused as made and built in the other frame.
#[test]
fn the_frame_of_a_piece_makes_no_difference() {
    let x = [1.0, 0.0, 0.0];
    let b = split(&whole(), LID, [13.0, 0.0, 0.0], x);
    let b = split(&b, LID, [26.0, 0.0, 0.0], x);
    let round = face_at(&b, ROUND);
    let strips = [6.0, 20.0, 33.0].map(|x| face_at(&b, [x, 20.0, 20.0]));
    let doc = Document::default();
    // the strips `hair` one over the next, the frame of the middle one moved `along`
    let laid = |hair: f64, along: Vec3| {
        let mut draft = b.edit();
        for (f, k) in strips.into_iter().zip([-1.0, 0.0, 1.0]) {
            let Surface::Plane(p) = b.face(f).unwrap().surface() else {
                panic!("a lid is flat");
            };
            let (at, z, x) = (p.frame().origin(), p.frame().z(), p.frame().x());
            let along = if k == 0.0 { along } else { Vec3::ZERO };
            let new = Frame::new(at + Vec3::Z * (hair * k) + along, z.as_vec(), x.as_vec());
            let new = Plane::new(new.unwrap());
            let back = new.frame().z().as_vec().cross(x.as_vec());
            let back = Vec2::new(along.dot(x.as_vec()), along.dot(back));
            draft
                .edit_face(f, |r| {
                    r.surface = Surface::Plane(new);
                    for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        if let UseGeom::Pcurve {
                            curve: Curve2::Line(l),
                            ..
                        } = &mut u.geom
                        {
                            *l = Line2::new(l.origin() - back, l.direction()).unwrap();
                        }
                    }
                })
                .unwrap();
        }
        let b = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
        let sound = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
        assert!(sound.is_clean(), "{hair:e} {along:?}: {sound:?}");
        b
    };
    let mut bad = Vec::new();
    for along in [Vec3::ZERO, -Vec3::X, Vec3::new(3.0, -7.0, 0.0)] {
        for d in [1.0, -1.0] {
            for hair in [0.0, 0.5e-6] {
                let v = |along| {
                    let made = offset(&laid(hair, along), &[(round, d)], Proofs::Prove);
                    made.map(|m| vol(&m.body))
                };
                match (v(along), v(Vec3::ZERO)) {
                    (Ok(a), Ok(b)) if rel(a, b) < 1e-11 => {}
                    got => bad.push(format!("{hair:e} {along:?} by {d}: {got:?}")),
                }
            }
            for hair in [0.7e-6, 1e-6, 1.2e-6, 1.3e-6] {
                let name = format!("{hair:e} {along:?} by {d}");
                bad.extend(refused(&name, &laid(hair, along), &[(round, d)], supports));
            }
        }
    }
    none(&bad);
}

/// Three pieces of the lid turned by a third of a hair each and lifted by 1e-9 mm each: by pairs, the
/// first stood over the second, the second over the third and the third over the first, and the new
/// round was the one of whichever had the lowest id. It is one round now, to the bit.
#[test]
fn three_pieces_that_beat_each_other_in_a_ring_give_one_round() {
    let x = [1.0, 0.0, 0.0];
    let b = split(&whole(), LID, [13.0, 0.0, 0.0], x);
    let b = split(&b, LID, [26.0, 0.0, 0.0], x);
    let round = face_at(&b, ROUND);
    let mut lid = [6.0, 20.0, 33.0].map(|x| face_at(&b, [x, 20.0, 20.0]));
    lid.sort_unstable();
    let doc = Document::default();
    for h in [0.0, 1e-7, 1.8e-7] {
        let mut draft = b.edit();
        for (f, k) in lid.into_iter().zip([0.0, 1.0, 2.0]) {
            let about = Point3::new(0.0, 3.0, 20.0);
            let turn = Affine::rotation(about, Vec3::X, h * (1.0 - k) / 27.0).unwrap();
            let map = Affine::translation(Vec3::Z * (1e-9 * k)) * turn;
            let s = b.face(f).unwrap().surface();
            let (new, _) = s.transformed(&map).unwrap();
            draft.edit_face(f, |r| r.surface = new).unwrap();
        }
        let laid = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
        let sound = with_cx(|cx| scx_check::check(&laid, cx, Scope::Full).unwrap());
        assert!(sound.is_clean(), "{h:e}: {sound:?}");
        let [p, q, r] = lid;
        let numbered = [
            laid.clone(),
            exchanged(&laid, p, r),
            exchanged(&laid, q, r),
            exchanged(&laid, p, q),
            exchanged(&exchanged(&laid, p, q), q, r),
            exchanged(&exchanged(&laid, p, r), q, r),
        ];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = numbered.each_ref().map(|b| {
                let made = offset(b, &[(round, 1.0)], proofs).unwrap().body;
                let found = wrong(&made, left(0.0, 0.0, 2.0));
                assert_eq!(found, None, "{h:e} {proofs:?}");
                made.face(round).unwrap().surface().clone()
            });
            assert!(made.iter().all(|s| *s == made[0]), "{h:e}: {made:?}");
        }
    }
}

/// A round whose rail on the lid is in 200 pieces, a relief beside the last of them. The proofs of its
/// rails are on one allowance: short of what they take together it says so, and never that the round is
/// none.
#[test]
fn a_late_cut_beside_many_divisions_is_found_or_the_grant_is_short() {
    let b = cut(&whole(), &block([36.0, 3.0, 15.0], [2.0, 10.0, 10.0]));
    let round = face_at(&b, [10.0, ROUND[1], ROUND[2]]);
    let lid = face_at(&b, LID);
    let rail = b
        .edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|n| n.face).collect();
            on.contains(&round) && on.contains(&lid)
        })
        .find(|e| e.start().point().x.min(e.end().point().x) < 1.0)
        .unwrap();
    let EdgeShape::Curve { interval, .. } = rail.shape() else {
        panic!("a rail is a line");
    };
    let (rail, from, to) = (rail.id(), interval.min(), interval.max());
    let mut draft = b.edit();
    for k in (1..200).rev() {
        let at = from + (to - from) * f64::from(k) / 200.0;
        draft.split_edge(rail, at).unwrap();
    }
    let doc = Document::default();
    let b = draft.finish(&doc).map_err(|e| e.cause).unwrap().0;
    let cut = |why| matches!(why, BlendWhy::Cut { .. });
    none(&refused("in full", &b, &[(round, 1.0)], cut));
    let on = |grant: u64, stopped: bool| {
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        offset_faces(&b, &[(round, mm(1.0))], Join::Extend, &mut cx)
            .map(|d| vol(&d.body))
            .unwrap_err()
            .kind()
    };
    // the least grant that finds the cut
    let (mut short, mut enough) = (0_u64, Settings::new().budget().limit());
    while enough - short > 1 {
        let mid = short + (enough - short) / 2;
        if on(mid, false) == ErrorKind::Exhausted {
            short = mid;
        } else {
            enough = mid;
        }
    }
    // (each of the 200 is proved, and the cut's wall after them)
    assert!(enough > 200, "{enough}");
    for grant in [0, 1, 100, 200, enough / 2, enough - 1] {
        assert_eq!(
            on(grant, false),
            ErrorKind::Exhausted,
            "{grant} of {enough}"
        );
    }
    assert_eq!(on(enough, false), ErrorKind::Unsupported);
    assert_eq!(on(enough, true), ErrorKind::Cancelled);
}
