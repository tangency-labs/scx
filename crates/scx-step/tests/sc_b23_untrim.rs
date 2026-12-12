// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel `surface_untrim.rs` test `an_imported_step_face_is_untrimmed` (PF3018,
//! batch B23): the plate written to STEP and read back, its imported top face untrimmed as
//! the plate's own is (`scx-local`'s `tp_kernel_untrim`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{Holes, Untrim, untrim};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::Surface;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's plate: 40 x 20, 2 thick, three holes of radius 2 at x = 10, 20, 30 on y = 10.
fn plate() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = [p(0.0, 0.0), p(40.0, 0.0), p(40.0, 20.0), p(0.0, 20.0)];
    let outer = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let holes = [10.0, 20.0, 30.0]
        .iter()
        .map(|&x| vec![Segment::circle(p(x, 10.0), 2.0, Sense::Reversed)])
        .collect();
    let r = Region::new(outer, holes, Document::default().resolution()).unwrap();
    run(|cx| {
        scx_make::extrude(
            &r,
            &Frame::WORLD,
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

/// The plane face of `b` at z = 2.
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 2.0).abs() < 1e-9))
        .unwrap()
        .id()
}

/// SolidCraft's `an_imported_step_face_is_untrimmed`
/// (`crates/kernel-solidcore/src/surface_untrim.rs`): the imported top has its outer loop and
/// three holes; every hole taken away, or the outer boundary restored too, it is the whole
/// 40 x 20 rectangle, one face with no hole (800).
#[test]
fn an_imported_step_face_is_untrimmed() {
    let w = run(|cx| {
        write_bodies(
            "part",
            &[Body::new("plate", &plate())],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap();
    let ex = parse(&w.text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    let b = &imp.built[0].body;
    let t = top(b);
    assert_eq!(b.face(t).unwrap().record().loops.len(), 4);
    assert!((area(b) - (2.0 * (800.0 - 12.0 * PI) + 120.0 * 2.0 + 12.0 * PI * 2.0)).abs() < 1e-6);
    for what in [
        Untrim::Holes(Holes::All),
        Untrim::Outer { holes: Holes::All },
    ] {
        let u = run(|cx| untrim(b, t, what, cx)).unwrap();
        let s = &u.done.body;
        assert_eq!(s.faces().count(), 1);
        assert_eq!(s.face(t).unwrap().record().loops.len(), 1);
        assert!((area(s) - 800.0).abs() < 1e-9 * 800.0, "{}", area(s));
    }
}
