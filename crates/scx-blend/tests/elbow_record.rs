// Written for solidcorex. Apache-2.0.
//! Row PF3145: SolidCraft's mitred elbow (its gate-753 capture, `data/mitred_elbow_753.txt`):
//! two tubes of radius 40 mitred on the plane `x + z = 80`, the joint cut where the crease
//! turns over ([`scx_bodyq::crease_turns`], `scx_local::split_edge`, as SolidCraft's adapter
//! cuts it), at `(0, +-40, 80)` (vertices 12 and 13). Its inner (concave) half, edges 14 and
//! 20, meets the outer half's edges 19 and 16 there; tube A's seam ends between 14 and 20.
//! SolidCraft rounds that half r 5 (turn Mitre) and chamfers it 2.5 (turn Auto), as the pin's
//! `a_mitred_elbows_halves_are_blended_and_deleted_as_one_face_each` does on its own elbow:
//! one face, Full-clean, the round's volume the truth's (`mitre_elbow::truth_halves`, the
//! elbow plus the concave half's lens). Before PF3145 both refused `Trim { edge 16, vertex
//! 13 }`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, Size, TurnChoice, blend_with};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{NetFit, Section};

use crate::mitre_elbow::{self, Fill};

/// SolidCraft's operand (its capture, in scx record text).
fn body() -> Brep {
    let text = include_str!("data/mitred_elbow_753.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's call on the inner half (edges 14 and 20) at `size`, `section` and `turn`:
/// one made face, Full-clean; the body and that face.
fn inner_half(size: Size, section: Section, turn: TurnChoice, what: &str) -> (Brep, FaceId) {
    let doc = Document::default();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(14), EdgeId::from_raw(20)],
        size,
        section,
    };
    let opts = BlendOptions {
        setbacks: vec![],
        fit: NetFit::Exact,
        chamfer_corner: ChamferCorner::Mitre,
        turn,
        edge_turns: vec![],
        ..BlendOptions::default()
    };
    let done = blend_with(&body(), &[ask], &opts, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let mut faces: Vec<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    faces.sort_unstable();
    faces.dedup();
    assert_eq!(faces.len(), 1, "{what}: made {faces:?}");
    let report =
        scx_check::check(&done.done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    (done.done.body, faces[0])
}

/// The concave lens between the capture's faces and the `fill` of an r `rho` round on its
/// joint (the same elbow as `mitre_elbow`'s at `r` 40 and a right bend, up to a rigid motion).
fn lens(rho: f64, fill: Fill) -> f64 {
    mitre_elbow::lens(40.0, FRAC_PI_2, rho, fill, -1.0)
}

#[test]
fn the_inner_half_of_solidcrafts_elbow_rounds_as_one_face() {
    let elbow = volume(&body());
    let (done, _) = inner_half(
        Size::Radius(Length::from_mm(5.0)),
        Section::Circle,
        TurnChoice::Mitre,
        "r 5 round",
    );
    // 2e-14 of the volume on 12-12 (1.9e-8 mm^3)
    let (v, t) = (volume(&done), elbow + lens(5.0, Fill::Round));
    assert!((v - t).abs() < 1e-12 * t, "volume {v} against {t}");
}

/// The chamfer 2.5 of the inner half, as the pin builds it (#27115's test chamfers so; pin
/// probe 12-12: 166.666666666 added): its distance is read at the half's middle, where the
/// wedge is the bend's supplement, as the radius `2.5 tan(wedge / 2)` (2.5 at a right bend)
/// of a ball whose chord it is all along (`scx_blend::size` docs: a chamfer keeps its chain
/// wedge's offsets, 80 "BL54 as built"). So its setbacks are 2.5 only at the middle: on tube
/// A the rail lies `2.5 k |cos t|` down the generator from the joint's point at the angle `t`
/// from the inner point (`k = tan(b / 2)`, 1 here; the round's rails, module docs of
/// `mitre_elbow`), falling to nothing at the tangent points, where the wedge opens to a
/// straight angle and no chord of a ball can hold a setback of 2.5 (its radius `2.5 tan(wedge
/// / 2)` grows without bound). The volume is the chord's lens between those rails
/// (`mitre_elbow::lens`, `Fill::Chord`), 500 / 3 at a right bend.
#[test]
fn the_inner_half_of_solidcrafts_elbow_chamfers_as_one_face() {
    let elbow = volume(&body());
    let (done, face) = inner_half(
        Size::Chamfer(Chamfer::Equal(Length::from_mm(2.5))),
        Section::Chord,
        TurnChoice::Auto,
        "2.5 chamfer",
    );
    let rho = 2.5 * fmath::tan(0.5 * (PI - FRAC_PI_2));
    let (v, t) = (volume(&done), elbow + lens(rho, Fill::Chord));
    assert!((v - t).abs() < 1e-12 * t, "volume {v} against {t}");
    // the setbacks on tube A (axis z through the origin, radius 40; the joint on the mitre
    // x + z = 80 at (40 cos t, 40 sin t, 80 - 40 cos t)), at points along the chamfer's rail
    let mut seen = 0;
    for u in done.face(face).unwrap().uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().geometry().shape.clone() else {
            continue;
        };
        for i in 0..=20 {
            let q = curve.point(interval.evaluate(f64::from(i) / 20.0));
            let on_a = (fmath::hypot(q.x, q.y) - 40.0).abs() < 1e-6;
            if !on_a || (q.x + q.z - 80.0).abs() < 1e-6 {
                continue;
            }
            let ct = fmath::cos(fmath::atan2(q.y, q.x));
            let down = 80.0 - 40.0 * ct - q.z;
            assert!(
                (down - rho * ct.abs()).abs() < 1e-6,
                "at {q:?}: {down} down A, the ball's rail {}",
                rho * ct.abs()
            );
            seen += 1;
        }
    }
    assert!(seen > 10, "{seen} points on the rail on A");
}
