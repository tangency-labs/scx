// Written for solidcorex. Apache-2.0.
//! t2 1221zzQD on PF6232: the recorded body of rig `shell/24992-offset-face-past-two-pins-
//! overlapping-by-a-hair` (its `b17`), whose pins' walls pinch through vertices with no edge
//! between them, keeps that contact through the offset of its bottom, and only that one.
//!
//! The body is a 4 x 4 x 1 block with two pins of radius 0.07 hanging to `z = -0.14`, their
//! axes `0.13999` apart: a lens `1e-5` deep, recorded as a touch at the vertices where the
//! walls meet the bottom (`z = 0`) and the pins' ends (`z = -0.14`). The bottom moved out
//! 0.07 keeps the touch at its foot on the moved bottom: the result is the block 1.07 tall
//! and the pins' 0.07 below it, their section the input's carried on. The rig's relative
//! volume tolerance (1e-9) would admit the lens counted twice (7.8e-10), so the section is
//! held to the input's to 2e-10 (the input counts the lens in each pin, held as a touch
//! within its vertices' accuracy, and the result keeps it so), and the incidence is read too: the walls still pinch at both
//! ends, the moved end on the moved bottom, whose loop passes it twice. The Full check of
//! the result is its own: it finds the walls crossing on both bodies (the rig's case line is
//! `check-fails`, t2 1221zzQS), and the result's findings are the input's one to one.
//! The controls keep the zone rule: a pin moved (its wall 1e-5 out, the lens deepened) is a
//! new contact; a wall and the block's side, two faces of the body with no recorded contact,
//! are not kept; nor are the walls at a witness outside the recorded extent.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use serde_json::Value as Json;

use super::pin_record::tree;
use super::t_booleans::records;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, VertexId};
use scx_check::{Class, Finding, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::acos;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, OffsetError, contact_kept, offset_faces};
use scx_surface::Surface;

const CASE: &str = "shell/24992-offset-face-past-two-pins-overlapping-by-a-hair.json";
const R: f64 = 0.07;
const Y: f64 = 0.069_995;

/// The recorded body the rig offsets.
fn recorded() -> Brep {
    let path = crate::pin_cases::kernel_cases().join(CASE);
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    scx_rig::record::open(&tree(&recs["b17"]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("the body opens: {}", l.why()))
        .body
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn moved(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Brep, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, Length::from_mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx).map(|d| d.body))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plane face at `z`.
fn plane_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - z).abs() < 1e-12 && p.frame().z().as_vec().z.abs() > 1.0 - 1e-12)
        })
        .unwrap()
        .id()
}

/// The pins' walls, the one at `-Y` first.
fn walls(b: &Brep) -> [FaceId; 2] {
    let wall = |s: f64| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.frame().origin().y * s > 0.0))
            .unwrap()
            .id()
    };
    [wall(-1.0), wall(1.0)]
}

/// The block's side face at `x = 2`.
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().x.abs() > 1.0 - 1e-12 && p.frame().origin().x > 1.9)
        })
        .unwrap()
        .id()
}

/// The vertices with edges on both walls.
fn pinches(b: &Brep, [a, c]: [FaceId; 2]) -> Vec<VertexId> {
    b.vertices()
        .filter(|v| {
            let on = |f: FaceId| v.edges().any(|e| e.fins().any(|x| x.face == f));
            on(a) && on(c)
        })
        .map(|v| v.id())
        .collect()
}

/// Two disks of radius `r1` and `r2`, axes `2 Y` apart, less their lens once.
fn section(r1: f64, r2: f64) -> f64 {
    let d = 2.0 * Y;
    let lens = r1 * r1 * acos((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1))
        + r2 * r2 * acos((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2))
        - 0.5 * ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt();
    PI * r1 * r1 + PI * r2 * r2 - lens
}

/// A point of the lens's crossing on its positive generator, at `z`.
fn on_lens(z: f64) -> Point3 {
    Point3::new(1.5 + (R * R - Y * Y).sqrt(), 0.0, z)
}

/// The Full check's findings of `b`, each as its kind and the entities it is at, sorted;
/// and the face pairs it finds crossing.
fn findings(b: &Brep) -> (Class, Vec<String>, Vec<(FaceId, FaceId)>) {
    with_cx(|cx| {
        let r = scx_check::check(b, cx, Scope::Full).unwrap();
        let mut found: Vec<String> = r
            .list
            .iter()
            .map(|f| format!("{:?} at {:?}", core::mem::discriminant(f), f.sites()))
            .collect();
        found.sort();
        let crossing = r
            .list
            .iter()
            .filter_map(|f| match f {
                Finding::FacesCross { a, b, .. } => Some((*a, *b)),
                _ => None,
            })
            .collect();
        (r.class, found, crossing)
    })
}

#[test]
fn the_recorded_pinch_is_kept_through_the_offset_of_its_bottom() {
    let input = recorded();
    let bottom = plane_at(&input, 0.0);
    let pair = walls(&input);
    let ends = pinches(&input, pair);
    assert_eq!(ends.len(), 2, "{ends:?}");
    let out = moved(&input, &[(bottom, 0.07)]).unwrap();
    // The section continues: the pins' 0.07 below the moved bottom are half the input's
    // 0.14, to well under the lens (7.8e-10 over 0.07). The input holds the pins' lens as a
    // touch within its vertices' accuracy and counts it in each pin (its volume is the two
    // disks' 0.14 less no lens: 1.56e-9 over the lens once), and the result keeps that, so it
    // stands 0.07 lens over the rig's analytic answer, inside the rig's 1e-9 (a decision for
    // t2, the handoff).
    let pins_in = vol(&input) - 16.0;
    assert!(
        (pins_in - 0.14 * 2.0 * PI * R * R).abs() <= 2e-10,
        "{pins_in}"
    );
    let want = 16.0 * 1.07 + 0.5 * pins_in;
    let got = vol(&out);
    assert!((got - want).abs() <= 2e-10, "{got}, want {want}");
    let analytic = 16.0 * 1.07 + 0.07 * section(R, R);
    assert!(
        (got - analytic).abs() <= 1e-9 * analytic,
        "{got}, rig {analytic}"
    );
    // Incidence: the walls pinch at the same vertices, at the pins' ends and on the moved
    // bottom, whose loop passes the moved one twice.
    assert_eq!(pinches(&out, pair), ends);
    let mut zs: Vec<f64> = ends
        .iter()
        .map(|&v| out.vertex(v).unwrap().point().z)
        .collect();
    zs.sort_by(f64::total_cmp);
    assert!(
        (zs[0] + 0.14).abs() < 1e-9 && (zs[1] + 0.07).abs() < 1e-9,
        "{zs:?}"
    );
    let low = plane_at(&out, -0.07);
    let top = ends
        .iter()
        .copied()
        .find(|&v| (out.vertex(v).unwrap().point().z + 0.07).abs() < 1e-9)
        .unwrap();
    let passes = out
        .face(low)
        .unwrap()
        .uses()
        .filter(|u| u.start().id() == top)
        .count();
    assert_eq!(passes, 2);
    // The walls are the input's.
    for f in pair {
        assert_eq!(
            out.face(f).unwrap().surface(),
            input.face(f).unwrap().surface()
        );
    }
    // The Full check is the result's own (t2 1221zzQS: the gate's exception does not reach
    // it). Both bodies cross between the pins' walls and nowhere else, and the result's
    // findings are the input's one to one, by kind and by the entities each is at: no fault
    // traded for another.
    let (class_in, found_in, cross_in) = findings(&input);
    let (class_out, found_out, cross_out) = findings(&out);
    let walls_pair = (pair[0].min(pair[1]), pair[0].max(pair[1]));
    assert_eq!(cross_in, vec![walls_pair], "{found_in:?}");
    assert_eq!(cross_out, vec![walls_pair], "{found_out:?}");
    assert_eq!(class_out, class_in);
    assert_eq!(found_out, found_in);
}

#[test]
fn the_recorded_pinch_is_read_only_between_its_walls_and_within_its_extent() {
    let input = recorded();
    let bottom = plane_at(&input, 0.0);
    let [a, c] = walls(&input);
    let out = moved(&input, &[(bottom, 0.07)]).unwrap();
    let w = on_lens(-0.105);
    assert!(contact_kept(&input, &out, a, c, w));
    // The same walls on the input, the contact unmoved.
    assert!(contact_kept(&input, &input, a, c, on_lens(-0.05)));
    // A wall and the block's side: no recorded contact.
    let s = side(&input);
    assert!(!contact_kept(&input, &out, a, s, w));
    assert!(!contact_kept(&input, &out, s, c, w));
    // A witness past the result's extent (the pins end at -0.07 now), or off the walls.
    assert!(!contact_kept(&input, &out, a, c, on_lens(-0.05)));
    assert!(!contact_kept(
        &input,
        &out,
        a,
        c,
        Point3::new(1.5, 0.01, -0.105)
    ));
}

/// A pin moved (one wall offset 1e-5 out, the lens 2e-5 deep, past the vertices' accuracy
/// reading of it as a touch) is a new contact: not kept, and met under the zone rule as two
/// crossings, the result the block 1.07 tall with the two pins' section, the wider disk's,
/// less their new lens.
#[test]
fn a_recorded_pin_moved_deeper_is_a_new_contact() {
    let input = recorded();
    let bottom = plane_at(&input, 0.0);
    let [a, c] = walls(&input);
    match moved(&input, &[(bottom, 0.07), (c, 1e-5)]) {
        Ok(out) => {
            assert!(!contact_kept(&input, &out, a, c, on_lens(-0.105)));
            let want = 16.0 * 1.07 + 0.07 * section(R, R + 1e-5);
            let got = vol(&out);
            assert!((got - want).abs() <= 2e-10, "{got}, want {want}");
        }
        Err(e) => assert!(
            matches!(
                e,
                OffsetError::Unsupported(scx_offset::OffsetUnsupported::TopologyChanges { .. })
            ),
            "{e:?}"
        ),
    }
}
