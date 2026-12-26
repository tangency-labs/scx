// Written for solidcorex. Apache-2.0.
//! Row PF5934 (the case lab's `torus_groove_rim`, Brett's pick M): a 20 mm cube cut to a
//! cylinder of radius 11 about z, less a torus (major 12, minor 5) about z, so a ring groove
//! runs round the waist. Each rim of the groove is four arcs on the cube's faces (plane and
//! torus) and four on the cylinder (cylinder and torus), with sharp corners between them where
//! the plane meets the cylinder. The rims are chamfered 1.
//!
//! On a cube face the wedge between the plane and the torus opens from 100.48 deg at the arc's
//! ends to 113.58 deg at its middle; on the cylinder it is constant (101.54 deg, a revolution).
//! The arcs meet at sharp corners, so each arc is its own chain, open.
//!
//! Derived independently (coord derivation `groove.py`, row PF5934): sections in the planes
//! square to the edge (or to the offsets' spine), each clipped by the body, swept along it
//! (`|S'| (A - k m.N)`), the extended chamfers meeting by a mitre at each corner (the union
//! of what each removes), converged to the figure's last digit:
//!
//! - **The truth** (ruling D59 under D70 B: each foot 1 along its face's section from the
//!   edge at every station): the flat arcs alone remove 37.128966, both whole rims 59.30340.
//! - **One station** (each open arc's offsets `d tan(w / 2)` at its middle's wedge, the arc
//!   on the cylinder 1 along the torus's circle): 37.09296 and 56.66739. scx main builds
//!   these (to 1.4e-4 and 7e-5): the carried law of row PF1992 (docs/12
//!   `equal-chamfer-distance-held-at-one-station`).
//! - The pin takes its one station at its edge's parametric middle (wedge 112.69 deg, offset
//!   1.50214) and the chord on the cylinder: 35.92948 and 55.836 (docs/12, same entry).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The groove's body before the chamfer (both kernels: 5626.2832528933).
const V0: f64 = 5_626.283_252_893;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_clean(b: &Brep, what: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{what}: {:?} undecided {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{what}");
}

/// The cube cut to a cylinder of radius `rc`, less the torus.
fn body(rc: f64) -> Brep {
    let doc = Document::default();
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let cube_at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let cube = made::block(&cube_at, [mm(20.0); 3], &doc).unwrap().body;
    let cyl = made::cylinder(&at(-11.0), mm(rc), mm(22.0), &doc)
        .unwrap()
        .body;
    let ring = made::torus(&at(0.0), mm(12.0), mm(5.0), &doc).unwrap().body;
    let waist = with_cx(|cx| boolean(&cube, &cyl, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&waist, &ring, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The rims' edges: those of the torus face, with the plane's (`flat`) or every one.
fn rim_edges(b: &Brep, flat_only: bool) -> Vec<EdgeId> {
    let edges_of = |pick: &dyn Fn(&Surface) -> bool| -> BTreeSet<EdgeId> {
        b.faces()
            .filter(|f| pick(f.surface()))
            .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect()
    };
    let torus = edges_of(&|s| matches!(s, Surface::Torus(_)));
    let other = edges_of(&|s| {
        if flat_only {
            matches!(s, Surface::Plane(_))
        } else {
            !matches!(s, Surface::Torus(_))
        }
    });
    torus.intersection(&other).copied().collect()
}

fn chamfered(b: &Brep, edges: Vec<EdgeId>, d: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend_with(b, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The removal when the arcs on the cube's faces (`flat`) or both whole rims are chamfered 1,
/// the result Full clean.
fn removal(flat_only: bool) -> f64 {
    let b = body(11.0);
    assert!((vol(&b) - V0).abs() < 1e-6, "the groove: {}", vol(&b));
    let edges = rim_edges(&b, flat_only);
    // the torus's seam meridian (its frame's x axis) splits both arcs on x = 10
    assert_eq!(edges.len(), if flat_only { 10 } else { 18 }, "{edges:?}");
    let out = chamfered(&b, edges, 1.0);
    assert_clean(&out, if flat_only { "flat arcs" } else { "both rims" });
    V0 - vol(&out)
}

/// Ruling D59 under D70 B: the chamfer holds 1 along each face's section from the edge at
/// every station, the arcs meeting by a mitre at the corners. The tolerances are the
/// derivation's spread (3e-5 and 2e-4) with room for fitted nets (the held stack a036a6fbdd:
/// 37.128983, 59.303528); they reject one station by 0.036 and 2.64.
#[test]
fn the_rims_hold_their_distance_at_every_station() {
    let flat = removal(true);
    assert!((flat - 37.128_966).abs() < 5e-5, "flat arcs remove {flat}");
    let rims = removal(false);
    assert!((rims - 59.303_40).abs() < 2e-4, "both rims remove {rims}");
}

/// Row PF8640: the cube cut closer, to a cylinder of radius 10.5, both rims chamfered 1.4. The
/// chamfers on the cube's faces and on the cylinder meet at a slight angle all along their
/// mitre, 8.3 deg at the torus to 12.0 deg at the walls, and never touch: a mitre as at radius 11
/// (13.7 to 16.8 deg). Derived as a height field over the torus, each foot 1.4 along its face's
/// section from the edge at every station, integrated with its breaks at the mitre (three grids
/// agree to 1e-6; the same integral gives 59.303420 above): 104.239486 removed of 5443.700267.
#[test]
fn rims_that_meet_at_a_slight_angle_are_mitred() {
    let b = body(10.5);
    let v0 = vol(&b);
    assert!((v0 - 5_443.700_267).abs() < 1e-5, "the groove: {v0}");
    let out = chamfered(&b, rim_edges(&b, false), 1.4);
    assert_clean(&out, "both rims");
    let removed = v0 - vol(&out);
    assert!(
        (removed - 104.239_486).abs() < 5e-4,
        "both rims remove {removed}"
    );
}
