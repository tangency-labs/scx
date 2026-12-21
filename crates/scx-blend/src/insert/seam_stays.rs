// Written for solidcorex. Apache-2.0.
//! The rows `PF5718` and `PF5806` routes where a sphere's seam meets a box's rounded foot
//! inside a side near the Turn's mitre, with the seam left where the union put it (t2 review
//! 1221zzNY). Since row `PF6154` [`blend_seams`](super::blend_seams) turns such a seam to the
//! box's corner before the blend (`tests/sphere_box_seam_corner.rs`), so these placements no
//! longer reach the routes that blend across it; the seam stays where that turn is not taken
//! (a pick at the seam's foot, or a corner that is no target), and those routes still
//! decide such a seam. Each case is blended here past the turn
//! ([`blend_run_on`](super::blend_run_on), what `blend_seams` runs when it turns nothing),
//! with the expectations it had before `PF6154`.
//!
//! The sphere has radius 10 about the origin, its seam the meridian through +x; the box `w`
//! by `d` stands from 1 below the junction's lowest point to 3 above the sphere's top,
//! turned about z. The seam's vertex on the foot parts one round at a section through it:
//! the seam-free solid's 10 faces and one more, 30 edges and 20 vertices where the seam
//! crosses a rail at the Turn, 29 and 19 where it ends at the mitre's rail end. The volume
//! is the same box's square to x (seam through a face's middle), which scx and the pin build
//! alike.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{BlendOptions, Blended, blend_run_on};
use crate::{BlendAsk, Size};

const R: f64 = 10.0;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere united with the `w` by `d` box, turned by `turn` radians about z.
fn joined(w: f64, d: f64, turn: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, Length::from_mm(R), cx).unwrap().body;
        let hd = fmath::hypot(w, d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - 1.0;
        let (s, c) = fmath::sin_cos(turn);
        let at = Point3::new(
            -0.5 * w * c + 0.5 * d * s,
            -0.5 * w * s - 0.5 * d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let size = [w, d, R + 3.0 - bottom].map(Length::from_mm);
        let b = block(&f, size, cx).unwrap().body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    })
}

/// The edges between the sphere and a plane.
fn junction(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let sphere: Vec<bool> = e
                .fins()
                .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
                .collect();
            matches!(sphere[..], [true, false] | [false, true])
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The junction rounded with `fillet`, the seam left in place, asked in the body's order or
/// `reversed`: built, Full-clean, its counts, volume and whether it owes a rail end (row
/// PF853's `RailEnd`).
fn rounded(
    (w, d, turn): (f64, f64, f64),
    fillet: f64,
    proofs: Proofs,
    reversed: bool,
) -> ([usize; 3], f64, bool) {
    let body = joined(w, d, turn, proofs);
    let mut edges = junction(&body);
    if reversed {
        edges.reverse();
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(fillet)),
        section: Section::Circle,
    }];
    let at = format!("{w} x {d} turned {turn}, {proofs:?}, reversed {reversed}");
    let out = with_cx(proofs, |cx| {
        let Blended { done, .. } = blend_run_on(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{at}: {e}"));
        done.body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{at}: {found:?}"
    );
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let owed = sampled_warnings(&out).iter().any(|x| {
        matches!(
            x.kind,
            WarningKind::Sampled {
                owed: Owed::RailEnd
            }
        )
    });
    (
        [out.faces().len(), out.edges().len(), out.vertices().len()],
        v,
        owed,
    )
}

/// Within what two builds may differ by: the resolution (1e-5) over the rounds' faces, each
/// side, their area under the loop's length (at most 20) times a quarter turn of the fillet
/// (pi/2 x 1): 2 x 1e-5 x 32.
fn same_solid(v: f64, truth: f64) {
    assert!((v - truth).abs() <= 2.0 * 1e-5 * 32.0, "{v} vs {truth}");
}

/// The turn putting the 2 x 8 box's +x face's point `a` of the way from its middle to a
/// corner (`sign` picks which) on the seam: the Turn's mitre lies on the seam at `a = 0.75`.
fn on_face(a: f64, sign: f64) -> f64 {
    sign * fmath::atan2(a * 8.0, 2.0)
}

/// Row `PF5718`: on the 2 x 8 box the seam meets the 2-wide face 0.9 of the way to a corner,
/// past the Turn's mitre. The round on that face crosses the seam there; its rail is cut and
/// the seam carried across it, in both modes. The pin refuses it (`NoRoom`).
#[test]
fn a_seam_beside_a_box_corner_left_in_place_crosses_the_next_round() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (counts, v, _) = rounded((2.0, 8.0, -fmath::atan2(7.2, 2.0)), 0.5, proofs, false);
        assert_eq!(counts, [11, 30, 20], "{proofs:?}");
        same_solid(v, 4_242.176_211_169_4);
    }
}

/// Row `PF5718`: either side of the mitre beyond the reach, the seam crosses the join's own
/// short rail (`a = 0.6`) or the next round's past the mitre (`a = 0.91`), in either pick
/// order. The next round's search for the seam accounts for every place where its rail
/// comes within reach of it, so the Prove build owes no rail end.
#[test]
fn a_seam_left_in_place_beside_the_mitre_crosses_one_rail_proved() {
    for a in [0.6, 0.91] {
        for reversed in [false, true] {
            let (counts, v, owed) =
                rounded((2.0, 8.0, on_face(a, 1.0)), 0.5, Proofs::Prove, reversed);
            assert_eq!(counts, [11, 30, 20], "a {a}, reversed {reversed}");
            same_solid(v, 4_242.176_211_169_4);
            assert!(!owed, "a {a}, reversed {reversed}: a rail end owed");
        }
    }
}

/// t2 review 1218zzEP: on the 0.5 x 12 box, round 0.04, the seam within the zone of the
/// Turn's mitre (9.0e-6 off its rail end) but crossing the join's own short rail at a slant
/// 2.3e-4 from it ends at the mitre's vertex, the join's scan passing over that rail, so the
/// Turn's unproved search of it leaves the mitre owing its rail end. The 2 x 8 box's round
/// of 0.5 with the seam 5e-6 short of the mitre reads its one place there proved.
#[test]
fn a_seam_left_in_place_at_the_mitre_is_read_by_the_turn() {
    let (w, d, a) = (0.5, 12.0, 0.867_789_020_852_308_5);
    let (counts, v, owed) = rounded((w, d, -fmath::atan2(d * a, w)), 0.04, Proofs::Prove, true);
    assert_eq!(counts, [11, 29, 19]);
    same_solid(v, 4_210.630_201_480_22);
    assert!(owed, "the passed-over search is unproved");
    let (counts, v, owed) = rounded(
        (2.0, 8.0, on_face(0.749_995, 1.0)),
        0.5,
        Proofs::Prove,
        true,
    );
    assert_eq!(counts, [11, 29, 19]);
    same_solid(v, 4_242.176_211_169_4);
    assert!(!owed, "one proved place at the mitre");
}

/// Row `PF5806` (t2 review 1218zzEY): on the 0.5 x 14 box, round 0.1, the seam 9.0e-6 off the
/// Turn's mitre at its rail end ends there, recorded so (the owed rail end). The band of the
/// mitre's edge between the two rounds is laid on the rounds' trims (4.6e-6 and 5.4e-6 from
/// it), not the vertex's record, and the pair is decided in either pick order. The record is
/// kept.
#[test]
fn a_mitre_ending_where_a_seam_left_in_place_was_carried_is_decided() {
    let (w, d, a) = (0.5, 14.0, 0.724_470_957_035_081_2);
    for reversed in [false, true] {
        let (counts, v, owed) =
            rounded((w, d, fmath::atan2(d * a, w)), 0.1, Proofs::Prove, reversed);
        assert_eq!(counts, [11, 29, 19], "reversed {reversed}");
        same_solid(v, 4_216.095_492_983_03);
        assert!(owed, "reversed {reversed}: the record is kept");
    }
}
