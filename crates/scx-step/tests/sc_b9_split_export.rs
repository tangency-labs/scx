// Written for solidcorex. Apache-2.0.
//! SolidCraft's `export_keeps_faces_split_on_purpose` (`crates/kernel-solidcore/src/
//! splitface.rs`; PF3018 batch B9): faces split by Split Face stay split through a STEP file.
//! A box top split by the plane `x = 4` (seven faces), a cylinder's side split across its axis
//! at `z = 5`, and the split top split again by `y = 12` (nine faces) are written and read
//! back with as many faces as they had, and the same volume. SolidCraft's split-lines record
//! and the heal that joins unrecorded pieces are the application's (skipped: app logic); in
//! scx a split face is a face of the body, so the file has what the body has.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::{Plane, Surface};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn plane(o: [f64; 3], n: Vec3) -> Surface {
    let x = if n.z.abs() > 0.5 { Vec3::X } else { Vec3::Z };
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(o[0], o[1], o[2]), n, x).unwrap(),
    ))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` written to STEP and read back: the one body built.
fn round_trip(b: &Brep) -> Brep {
    let w =
        run(|cx| write_bodies("part", &[Body::new("B", b)], &WriteOptions::default(), cx)).unwrap();
    let ex = parse(&w.text).unwrap().exchange;
    let mut imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built.remove(0).body
}

fn faces_at_z(b: &Brep, z: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-9
                && p.frame().z().z.abs() > 1.0 - 1e-12)
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn same_through_step(b: &Brep, faces: usize) {
    assert_eq!(b.faces().len(), faces);
    let back = round_trip(b);
    assert_eq!(back.faces().len(), faces, "the file keeps the split");
    let (v0, v1) = (vol(b), vol(&back));
    assert!((v0 - v1).abs() <= 1e-8 * v0, "{v0} vs {v1}");
}

#[test]
fn export_keeps_faces_split_on_purpose() {
    let mm = Length::from_mm;
    run(|cx| {
        let b = scx_make::block(&Frame::WORLD, [mm(10.0), mm(20.0), mm(30.0)], cx)
            .unwrap()
            .body;
        let [top] = faces_at_z(&b, 30.0)[..] else {
            panic!("one top")
        };
        let x4 = plane([4.0, 0.0, 0.0], Vec3::X);
        let s = split_faces(&b, &[top], &[Tool::Surface(&x4)], cx)
            .unwrap()
            .body;
        same_through_step(&s, 7);
        // A split after a split keeps both lines.
        let tops = faces_at_z(&s, 30.0);
        assert_eq!(tops.len(), 2);
        let y12 = plane([0.0, 12.0, 0.0], Vec3::Y);
        let s2 = split_faces(&s, &tops, &[Tool::Surface(&y12)], cx)
            .unwrap()
            .body;
        same_through_step(&s2, 9);

        let c = scx_make::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), cx)
            .unwrap()
            .body;
        let side: Vec<FaceId> = c
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        let z5 = plane([0.0, 0.0, 5.0], Vec3::Z);
        let cs = split_faces(&c, &side, &[Tool::Surface(&z5)], cx)
            .unwrap()
            .body;
        assert!(cs.faces().len() > c.faces().len());
        same_through_step(&cs, cs.faces().len());
    });
}
