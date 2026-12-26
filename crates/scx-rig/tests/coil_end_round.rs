// Written for solidcorex. Apache-2.0.
//! A round on the edge of a coil's flat end (row PF7810): SolidCraft's
//! `a_round_on_a_coil_saved_under_numbered_names_opens`
//! (`crates/engine/tests/unit/cmd/lineage_face_tests.rs`, #34715), the kernel's half.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::atan2;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn sound(b: &Brep, want: f64, what: &str) {
    let r = under(Proofs::Prove, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
    let v = scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() < 1e-7 * want, "{what}: {v} for {want}");
}

/// A 4 x 4 section 20 off the axis, carried a turn and a half up a pitch of 8: `16 * 2 pi 20 * 1.5`.
/// The outer edge of its start, x = 22 at y = 0, z from -2 to 2, rounded 0.5. The coil is 4 tall
/// over every point of its plan, so the round takes 4 times what a circle of radius 0.5, on
/// y = 0 and inside the circle of radius 22, leaves of the corner between them.
#[test]
fn the_edge_of_a_coils_end_is_rounded() {
    let doc = Document::default();
    let at = [(18.0, -2.0), (22.0, -2.0), (22.0, 2.0), (18.0, 2.0)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4]));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let upright = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let helix = Helix {
        pitch: 8.0,
        turns: 1.5,
        law: &[],
    };
    let coil = under(Proofs::Prove, |cx| {
        sweep_helix(&region, &upright, Point3::ORIGIN, Vec3::Z, &helix, cx)
    })
    .unwrap()
    .body;
    let whole = 16.0 * 2.0 * PI * 20.0 * 1.5;
    sound(&coil, whole, "coil");
    let edges: Vec<_> = coil
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.9].iter().all(|s| {
                let q = curve.point(interval.min() + s * interval.length());
                (q.x - 22.0).abs() < 1e-9 && q.y.abs() < 1e-9 && q.z.abs() < 2.0
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 1);
    let (big, r) = (22.0_f64, 0.5_f64);
    let x = ((big - r) * (big - r) - r * r).sqrt();
    let turn = atan2(r, x);
    let corner = big * big * turn / 2.0 - x * r / 2.0 - r * r * (PI / 2.0 + turn) / 2.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let made = under(proofs, |cx| blend(&coil, &[ask], cx))
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        sound(
            &made.done.body,
            whole - 4.0 * corner,
            &format!("{proofs:?}"),
        );
        assert_eq!(made.done.body.faces().count(), coil.faces().count() + 1);
    }
}
