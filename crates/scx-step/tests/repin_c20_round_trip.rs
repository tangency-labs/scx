// Written for solidcorex. Apache-2.0.
//! Repin c20 (pin da0f968e06) STEP round trips. #33292 (#32903): a 270-degree revolve less a
//! ball, shelled open at its end cap, written to STEP and read back: the body read back is the
//! body written (its volume within the area times the file's uncertainty), and the Full check
//! of it is clean, so every edge lies on each face it bounds within its own recorded accuracy
//! (the pin's edge on the ball drifted 8.4e-5 off its curve under a tolerance of 3.9e-5).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Finding, Scope};
use scx_make::{Turn, revolve, sphere};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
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

fn mass(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let v = volume(
        b,
        acc,
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let a = area(
        b,
        acc,
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (v.unwrap().value, a.unwrap().value)
}

/// The one flat face of `b` whose plane holds `p`, its normal along x.
fn cap_at(b: &Brep, p: Point3) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                let z = pl.frame().z().as_vec();
                let off = (p - pl.frame().origin()).dot(z);
                z.x.abs() > 1.0 - 1e-9 && off.abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

/// `b` written to STEP and read back.
fn reread(b: &Brep) -> Brep {
    let text = run(|cx| {
        write_bodies(
            "SolidCraft",
            &[Body::new("part", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built[0].body.clone()
}

#[test]
fn a_shelled_revolve_less_a_ball_reads_back_from_step_as_written() {
    let doc = Document::default();
    // The section 5..25 out and 0..-5 down, turned about z from angle 0 by 3/2 pi: its end
    // cap is the plane x = 0 on the -y side.
    let pts = [(5.0, 0.0), (25.0, 0.0), (25.0, -5.0), (5.0, -5.0)].map(|(x, y)| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ring = run(|cx| {
        revolve(
            &region,
            &axis,
            Turn::Partial {
                from: 0.0,
                to: 1.5 * PI,
            },
            cx,
        )
    })
    .unwrap()
    .body;
    let ball_at = Frame::new(
        Point3::new(-2.5, 5.0, -2.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = run(|cx| sphere(&ball_at, Length::from_mm(10.0), cx))
        .unwrap()
        .body;
    let cut = run(|cx| boolean(&ring, &ball, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let open = cap_at(&cut, Point3::new(0.0, -15.0, -2.5));
    let shelled = run(|cx| shell(&cut, &[open], Length::from_mm(-1.0), Join::Extend, cx))
        .unwrap()
        .body;
    let (v0, a0) = mass(&shelled);

    let back = &reread(&shelled);

    let full = run(|cx| scx_check::check(back, cx, Scope::Full)).unwrap();
    assert!(full.is_clean(), "{full:?}");
    assert_eq!(full.class, Class::Solid);
    assert_eq!(back.faces().count(), shelled.faces().count());
    let (v1, _) = mass(back);
    assert!(
        (v1 - v0).abs() <= a0 * 1e-7 + 1e-9 * v0,
        "{v1} read back for {v0} written"
    );
}

/// A hollow moved until its corner is a pocket's corner (row PF9487): the two are one vertex, and the
/// file keeps it one, the only thing the Full check finds.
#[test]
fn a_hollow_pinched_to_a_pocket_reads_back_as_one_vertex() {
    let made = |lo: [f64; 3], hi: [f64; 3]| {
        let at = Frame::new(Point3::from_array(lo), Vec3::Z, Vec3::X).unwrap();
        let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
        run(|cx| scx_make::block(&at, size, cx)).unwrap().body
    };
    let mut b = made([0.0; 3], [33.0, 27.0, 9.0]);
    for cut in [
        made([4.0; 3], [6.0, 8.0, 5.0]),
        made([7.0, -5.0, 5.0], [11.0, 4.0, 20.0]),
    ] {
        b = run(|cx| boolean(&b, &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let side = cap_at(&b, Point3::new(6.0, 6.0, 4.5));
    let out = [(side, Length::from_mm(-1.0))];
    let b = run(|cx| offset_faces(&b, &out, Join::Extend, cx))
        .unwrap()
        .body;
    for b in [&b, &reread(&b)] {
        assert!((mass(b).0 - 7943.0).abs() < 1e-7);
        assert_eq!(b.vertices().count(), 23);
        let full = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert_eq!(full.class, Class::Solid);
        assert!(
            matches!(
                full.list[..],
                [Finding::VertexNotManifold { pieces: 2, .. }]
            ),
            "{:?}",
            full.list
        );
    }
}
