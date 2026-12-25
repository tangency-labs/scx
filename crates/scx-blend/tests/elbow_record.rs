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

use core::f64::consts::FRAC_PI_2;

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
/// `count` made faces, Full-clean; the body and those faces.
fn inner_half(
    size: Size,
    section: Section,
    turn: TurnChoice,
    count: usize,
    what: &str,
) -> (Brep, Vec<FaceId>) {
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
    assert_eq!(faces.len(), count, "{what}: made {faces:?}");
    let report =
        scx_check::check(&done.done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    (done.done.body, faces)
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
        1,
        "r 5 round",
    );
    // 2e-14 of the volume on 12-12 (1.9e-8 mm^3)
    let (v, t) = (volume(&done), elbow + lens(5.0, Fill::Round));
    assert!((v - t).abs() < 1e-12 * t, "volume {v} against {t}");
}

/// The held chamfer's added volume against its quadrature, relative: its run is sampled
/// (`Owed::ChamferAlong`, the sections' lengths read by Gauss-Legendre in `f64`) and its nets
/// fitted, as `held_every_station`'s rims (1.9e-5 over on the slanted rim); 1.1e-5 under on
/// `chamfer_angle`'s crossed pipes, the same half at 0.5.
const TAPER_REL: f64 = 2e-5;

/// The chamfer 2.5 of the inner half (row PF5703, Brett's ruling D75): each foot 2.5 along its
/// tube's section square to the joint (D59/D70), limited by the wedge where the tubes turn
/// tangent, closing at the tangent points. The capture is `elbow_halves`' elbow at four times
/// the size (radius 40, a right bend, up to a rigid motion), so it adds 64 times that elbow's
/// inner half chamfered 0.625: 5.1693447228 by the same quadrature (`elbow_halves::TAPERED_HALF`
/// for the method; the taper from 1.52662 of the joint's angle from its middle), 330.838062.
/// The pin keeps the offsets read at the middle (#27115's test; pin probe 12-12: 166.666666666
/// added, its feet `2.5 |cos t|` down each tube). Every rail point on tube A lies within 2.5 of
/// the joint's plane's trace on it along the section, so within 2.5 of the joint, and the
/// middle's at 2.5 along it. Its rails turn a corner where it starts to narrow, so an edge
/// stands there towards either end: three faces.
#[test]
fn the_inner_half_of_solidcrafts_elbow_chamfers_as_one_face_up_to_where_it_narrows() {
    let elbow = volume(&body());
    let (done, faces) = inner_half(
        Size::Chamfer(Chamfer::Equal(Length::from_mm(2.5))),
        Section::Chord,
        TurnChoice::Auto,
        3,
        "2.5 chamfer",
    );
    let want = 64.0 * 5.169_344_722_8;
    let v = volume(&done) - elbow;
    assert!(
        (v - want).abs() < TAPER_REL * want,
        "added {v} against {want}"
    );
    // the pin's constant offsets (the ball of radius 2.5 at a right bend) hold 2.5 only at
    // the middle: its chord's lens is the smaller
    let pin = lens(2.5, Fill::Chord);
    assert!(v > 1.9 * pin, "added {v}, the pin's {pin}");
    // the rail on tube A (axis z through the origin, radius 40; the joint on the mitre
    // x + z = 80 at (40 cos t, 40 sin t, 80 - 40 cos t)): no farther than 2.5 from the joint
    let mut seen = 0;
    let mut far = 0.0_f64;
    for u in faces.iter().flat_map(|&f| done.face(f).unwrap().uses()) {
        let EdgeShape::Curve { curve, interval } = u.edge().geometry().shape.clone() else {
            continue;
        };
        for i in 0..=20 {
            let q = curve.point(interval.evaluate(f64::from(i) / 20.0));
            let on_a = (fmath::hypot(q.x, q.y) - 40.0).abs() < 1e-6;
            if !on_a || (q.x + q.z - 80.0).abs() < 1e-6 {
                continue;
            }
            // the nearest joint point: the joint's angle nearest the rail point's
            let t = fmath::atan2(q.y, q.x);
            let near = (0..=2000)
                .map(|k| t - 0.2 + 0.4 * f64::from(k) / 2000.0)
                .map(|s| {
                    let p = [
                        40.0 * fmath::cos(s),
                        40.0 * fmath::sin(s),
                        80.0 - 40.0 * fmath::cos(s),
                    ];
                    fmath::hypot(fmath::hypot(q.x - p[0], q.y - p[1]), q.z - p[2])
                })
                .fold(f64::INFINITY, f64::min);
            assert!(near <= 2.5 + 1e-6, "at {q:?}: {near} from the joint");
            far = far.max(near);
            seen += 1;
        }
    }
    assert!(seen > 10, "{seen} points on the rail on A");
    assert!(far > 2.45, "the rail's farthest point {far} from the joint");
}
