// Written for solidcorex. Apache-2.0.
//! PF9273, PF9191: bodies that touch where a seam, or a line a face was split along, lies. Near the
//! touch the edge lies within coincidence of the other body over millimetres, but it bounds nothing:
//! the answer is the one the same bodies give with the edge elsewhere.
//!
//! Volumes are closed forms: the bodies overlap by less than 1e-6 mm3 in every case.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Face};
use scx_check::{Finding, Scope, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cone, cylinder, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut scratch = Scratch::new();
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    if b.faces().count() == 0 {
        return 0.0;
    }
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a op b` in both modes: its volume, its solids, and no finding but what two solids
/// that touch are: a pinch at the vertex they meet at, and walls within the resolution of each other beside
/// it (rods 9e-6 apart say so with their seams a millimetre off too).
fn held(tag: &str, a: &Brep, b: &Brep, op: BooleanOp, want: f64, solids: usize) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let tag = format!("{tag} {op:?} {proofs:?}");
        let body = with(proofs, |cx| boolean(a, b, op, cx).map(|d| d.body))
            .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let v = volume(&body);
        assert!((v - want).abs() < 2e-6, "{tag}: {v} for {want}");
        let n = body.regions().filter(|r| r.is_solid()).count();
        assert_eq!(n, solids, "{tag}: solids");
        if body.faces().count() > 0 {
            let full = with(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
            assert!(
                full.list.iter().all(|f| matches!(
                    f,
                    Finding::VertexNotManifold { .. } | Finding::ShellsTouch { .. }
                )),
                "{tag}: {:?}",
                full.list
            );
        }
    }
}

/// What the union of `a` and `b` reports: the points it is pinched at, whether a feature was removed, the
/// check's vertices that are not manifold, and whether the order of the walls round an edge is undecided.
fn reports(a: &Brep, b: &Brep, proofs: Proofs) -> [usize; 4] {
    let made = with(proofs, |cx| boolean(a, b, BooleanOp::Union, cx)).unwrap();
    let full = with(proofs, |cx| scx_check::check(&made.body, cx, Scope::Full)).unwrap();
    let kinds = || made.report.warnings.iter().map(|w| &w.kind);
    [
        kinds()
            .filter(|k| matches!(k, WarningKind::Pinched { .. }))
            .count(),
        usize::from(kinds().any(|k| matches!(k, WarningKind::FeatureRemoved { .. }))),
        full.list
            .iter()
            .filter(|f| matches!(f, Finding::VertexNotManifold { .. }))
            .count(),
        usize::from(
            full.undecided
                .iter()
                .any(|u| matches!(u, Undecided::RadialOrder { .. })),
        ),
    ]
}

/// A rod of radius 2 and length 20, its middle at `o`, along `z`, its seam `off` mm round the wall from
/// the side facing `to`.
fn rod(o: Point3, z: Vec3, to: Vec3, off: f64) -> Brep {
    let (s, c) = (off / 2.0).sin_cos();
    let x = to * c + z.cross(to) * s;
    let f = Frame::new(o - z * 10.0, z, x).unwrap();
    cylinder(&f, mm(2.0), mm(20.0), &Document::default())
        .unwrap()
        .body
}

/// PF9273: two rods leaning by a hair of a degree, a hair apart, their seams on or beside the line
/// where they come nearest.
#[test]
fn rods_leaning_a_hair_touch_whatever_their_seams_do() {
    let one = PI * 4.0 * 20.0;
    for degrees in [0.01_f64, 0.1, 0.5, 2.0] {
        let (s, c) = degrees.to_radians().sin_cos();
        for gap in [2.5e-6, 9e-6] {
            for (sa, sb) in [
                (0.0, 0.0),
                (1e-9, 0.0),
                (1e-6, -1e-6),
                (1e-4, 1e-4),
                (-1e-3, 0.0),
            ] {
                let a = rod(Point3::ORIGIN, Vec3::X, Vec3::Z, sa);
                let over = Point3::new(0.0, 0.0, 4.0 + gap);
                let b = rod(over, Vec3::new(c, s, 0.0), -Vec3::Z, sb);
                let tag = format!("{degrees} deg, {gap:e} apart, seams {sa:e} {sb:e}");
                held(&tag, &a, &b, BooleanOp::Union, 2.0 * one, 2);
                held(&tag, &b, &a, BooleanOp::Union, 2.0 * one, 2);
                held(&tag, &a, &b, BooleanOp::Subtract, one, 1);
                held(&tag, &a, &b, BooleanOp::Intersect, 0.0, 0);
            }
        }
    }
}

/// PF9273: rods a tenth of a degree apart and 2.5e-6 deep into each other: their crossing is a lens 5 long
/// and 0.004 wide, whose ends turn on 2e-6, tighter than a trace of it shows. With its seams within 1e-6 of
/// the deepest line one rod less the other is a body without a finding, and stays one: nothing is taken
/// from it for that lens's curve. The lens itself holds 2e-8 mm3.
#[test]
fn a_lens_too_pointed_to_trace_leaves_the_seams_where_they_lie() {
    let one = PI * 4.0 * 20.0;
    let (deep, lean) = (2.5e-6_f64, 0.1_f64.to_radians());
    let (s, c) = lean.sin_cos();
    for (sa, sb) in [(0.0, -1e-6), (1e-9, -1e-6), (1e-6, 0.0), (1e-6, -1e-6)] {
        let a = rod(Point3::ORIGIN, Vec3::X, Vec3::Z, sa);
        let over = Point3::new(0.0, 0.0, 4.0 - deep);
        let b = rod(over, Vec3::new(c, s, 0.0), -Vec3::Z, sb);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("seams {sa:e} {sb:e} {proofs:?}");
            let made = with(proofs, |cx| {
                boolean(&a, &b, BooleanOp::Subtract, cx).map(|d| d.body)
            });
            let body = match (made, proofs) {
                (Ok(body), _) => body,
                // sampled, the seams' pieces close no loop yet: refused, never a body with a finding
                (Err(_), Proofs::Sample) => continue,
                (Err(e), _) => panic!("{tag}: {e:?}"),
            };
            let v = volume(&body);
            assert!((v - one).abs() < 1e-7, "{tag}: {v}");
            let full = with(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
            assert!(full.list.is_empty(), "{tag}: {:?}", full.list);
        }
    }
}

/// PF9191: a ring standing on a plate whose top is split along a line 0.001 inside the circle the two
/// touch along: the line cuts a crescent 0.155 long and 0.001 wide off that circle, all of it within
/// 5e-7 of the ring. So it is with the ring 2.5e-6 clear of the top, on it, 1e-7 into it and 2.5e-6 into it:
/// two solids, and the union says what it leaves out and what the check cannot tell.
#[test]
fn a_ring_stands_on_a_plate_split_beside_the_circle_it_touches() {
    let doc = Document::default();
    let ring = 2.0 * PI * 3.0 * PI;
    let at = Frame::new(Point3::new(0.0, -3.0, 1.0), Vec3::Z, Vec3::Y).unwrap();
    let a = torus(&at, mm(3.0), mm(1.0), &doc).unwrap().body;
    let mut off_by = Vec::new();
    for depth in [-2.5e-6, 0.0, 1e-7, 2.5e-6] {
        let low = Frame::new(Point3::new(-15.0, -15.0, depth - 5.0), Vec3::Z, Vec3::X).unwrap();
        let plate = block(&low, [mm(30.0), mm(30.0), mm(5.0)], &doc)
            .unwrap()
            .body;
        for off in [-1e-3, 1e-3, -1e-4] {
            let by = Frame::new(Point3::new(0.0, off, 0.0), Vec3::Y, Vec3::Z).unwrap();
            let by = Surface::Plane(Plane::new(by));
            let faces: Vec<_> = plate.faces().map(Face::id).collect();
            let b = with(Proofs::Prove, |cx| {
                split_faces(&plate, &faces, &[Tool::Surface(&by)], cx)
            })
            .unwrap()
            .body;
            let tag = format!("split {off:e} off, {depth:e} deep");
            // the plate's height goes with the depth
            let plate = 4500.0;
            held(&tag, &a, &b, BooleanOp::Union, ring + plate, 2);
            held(&tag, &b, &a, BooleanOp::Union, ring + plate, 2);
            held(&tag, &a, &b, BooleanOp::Subtract, ring, 1);
            held(&tag, &b, &a, BooleanOp::Subtract, plate, 1);
            // a line outside the circle meets it nowhere, so the two hang on one vertex; so they do where
            // the line runs in the lens the ring dips into the top by, `sqrt(2 depth)` either side of the
            // circle. A lens under the resolution is taken out and said
            let lens = depth > 0.0;
            let in_lens = off.abs() < (2.0 * depth.max(0.0)).sqrt();
            let one = usize::from(off > 0.0 || in_lens);
            // the order of the walls round the short crescent, 1e-4 from the circle, is not decided
            let open = off < 0.0 && off > -5e-4;
            for (x, y) in [(&a, &b), (&b, &a)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let got = reports(x, y, proofs);
                    let want = [one, usize::from(lens), one, usize::from(open)];
                    if got != want {
                        off_by.push(format!("{tag} {proofs:?}: {got:?} for {want:?}"));
                    }
                }
            }
            held(&tag, &a, &b, BooleanOp::Intersect, 0.0, 0);
        }
    }
    assert!(off_by.is_empty(), "{off_by:#?}");
}

/// A cone 10 long, 3 round at one end and 1 at the other, lying along `g` with the middle of a ruling at
/// `o`, its material on the side away from `out`, its seam `off` mm round the wall from that ruling.
fn leant_cone(o: Point3, g: Vec3, out: Vec3, off: f64) -> Brep {
    // the wall comes 2 nearer the axis over the length
    let k = 0.2_f64;
    let c = 1.0 / (1.0 + k * k).sqrt();
    let (z, x) = (g * c + out * (k * c), out * c - g * (k * c));
    let (s, t) = (off / 2.0).sin_cos();
    let turned = x * t + z.cross(x) * s;
    let f = Frame::new(o - x * 2.0 - z * 5.0, z, turned).unwrap();
    cone(&f, [mm(3.0), mm(1.0)], mm(10.0), &Document::default())
        .unwrap()
        .body
}

/// t2 1320W: two cones leaning a hundredth of a degree, a hair apart, their rims touching beside their
/// seams' ends. What the two are is the same with two rods that touch elsewhere in the same compounds: a
/// touch takes away only what is of it.
#[test]
fn a_touch_elsewhere_in_a_compound_changes_nothing() {
    let sizes = |b: &Brep| {
        [
            b.regions().filter(|r| r.is_solid()).count(),
            b.faces().count(),
            b.edges().count(),
            b.vertices().count(),
        ]
    };
    let far = Point3::new(100.0, 0.0, 0.0);
    let ra = rod(far, Vec3::X, Vec3::Z, 1.0);
    let rb = rod(far + Vec3::Z * 4.0, Vec3::Y, -Vec3::Z, 1.0);
    let (s, c) = 0.01_f64.to_radians().sin_cos();
    // with the seams 1e-3 either side of the touch, the rods once took an edge from the cones' union
    let gap = 9e-6;
    for (sa, sb) in [(1e-3, 0.0), (-1e-3, 1e-3)] {
        let a = leant_cone(Point3::ORIGIN, Vec3::X, Vec3::Z, sa);
        let over = Point3::new(0.0, 0.0, gap);
        let b = leant_cone(over, Vec3::new(-c, -s, 0.0), -Vec3::Z, sb);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("seams {sa:e} {sb:e} {proofs:?}");
            let run = |x: &Brep, y: &Brep| {
                with(proofs, |cx| {
                    boolean(x, y, BooleanOp::Union, cx).map(|d| d.body)
                })
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
            };
            let (near, rods) = (run(&a, &b), run(&ra, &rb));
            let all = run(&run(&a, &ra), &run(&b, &rb));
            let sum: Vec<_> = (sizes(&near).iter().zip(sizes(&rods)))
                .map(|(x, y)| x + y)
                .collect();
            assert_eq!(sizes(&all).to_vec(), sum, "{tag}");
            let off = volume(&all) - volume(&near) - volume(&rods);
            assert!(off.abs() < 1e-6, "{tag}: {off}");
        }
    }
}
