// Written for solidcorex. Apache-2.0.
//! A block's face and one of its unlike rounds moved together, far from the origin (row PF9821): the
//! cut between two rounds is made anew and ends on a tangency, where the coordinates' rounding moves
//! it by its root. A body moved is the same body: its volume is the one there.
#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, blend::Section};

/// The block of 20 about the origin with the lid's edges at each side of `rounds` rounded by its
/// radius, moved by `by`; the face at `side` and the round of `radius` moved `out` along it: the
/// volume, Full clean.
fn moved(by: &Affine, rounds: &[(Vec3, f64)], (side, radius): (Vec3, f64), out: f64) -> f64 {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [Length::from_mm(20.0); 3], cx)
        .unwrap()
        .body;
    let edge = |side: Vec3| {
        let on = |p: Point3| {
            let p = p - Point3::ORIGIN;
            (p.z - 10.0).abs() < 1e-9 && (p.dot(side) - 10.0).abs() < 1e-9
        };
        let found = block
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()));
        found.unwrap().id()
    };
    let ask = |side: Vec3, r: f64| BlendAsk {
        edges: vec![edge(side)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let asks: Vec<_> = rounds.iter().map(|&(side, r)| ask(side, r)).collect();
    let home = scx_blend::blend(&block, &asks, cx).unwrap().done.body;
    let picked: Vec<usize> = home
        .faces()
        .enumerate()
        .filter(|(_, f)| match f.surface() {
            Surface::Plane(p) => {
                let on = |p: Point3| ((p - Point3::ORIGIN).dot(side) - 10.0).abs() < 1e-9;
                f.uses().all(|u| on(u.start().point()))
                    && p.frame().z().as_vec().dot(side).abs() > 0.5
            }
            Surface::Cylinder(c) => (c.radius().mm() - radius).abs() < 1e-9,
            _ => false,
        })
        .map(|(i, _)| i)
        .collect();
    assert_eq!(picked.len(), 2);
    let mut far = home.edit();
    far.transform(by, &doc).unwrap();
    let body = far.finish(&doc).unwrap().0;
    let step = Affine::translation(by.apply_vec(side * out));
    let ids: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let with: Vec<(FaceId, Surface)> = picked
        .iter()
        .filter_map(|&i| ids.get(i))
        .map(|&f| {
            (
                f,
                body.face(f)
                    .unwrap()
                    .surface()
                    .transformed(&step)
                    .unwrap()
                    .0,
            )
        })
        .collect();
    let made = scx_offset::direct::replace_faces(&body, &with, cx)
        .unwrap()
        .body;
    let found = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let tight = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(&made, tight, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_lid_and_one_of_two_unlike_rounds_go_down_far_from_the_origin() {
    let turn = scx_testkit::relations::turned().affine;
    for radius in [1.0, 3.0] {
        // the volume of the block 19.7 high with its edges rounded there, at the origin
        for x in [0.0, 3e4, 1e5, 1.3e5, 1.5e5, 1e6] {
            let by = Affine::translation(Vec3::new(x, -x, x)) * turn;
            let rounds = [(Vec3::X, 1.0), (Vec3::Y, 3.0)];
            let v = moved(&by, &rounds, (Vec3::Z, radius), -0.3);
            assert!((v - 7_837.505_201_7).abs() < 1e-6, "{radius} {x}: {v}");
        }
    }
}

/// The cut at one end of the round of 1.75 closes on its tangency from as far off as the tolerance
/// lets it, 3.8e-6 to 4e-6 of the allowed 1e-5 from both faces: the check decides the corner there
/// only where it bounds that distance closely. At 1.1e5 it closes from nearer.
#[test]
fn a_side_and_its_round_among_four_unlike_ones_go_out_far_from_the_origin() {
    let turn = scx_testkit::relations::turned().affine;
    let (x, y) = (Vec3::X, Vec3::Y);
    let rounds = [(x * -1.0, 1.0), (x, 2.5), (y * -1.0, 3.0), (y, 1.75)];
    for at in [0.0, 100_000.0, 100_010.0, 110_000.0, 140_000.0] {
        let by = Affine::translation(Vec3::new(at, -at, at)) * turn;
        let v = moved(&by, &rounds, (y, 1.75), 0.3);
        // the block of 20 x 20.3 x 20 less `L r^2 (1 - pi/4)` a round, and with the integral of the
        // two rounds' widths' product, taken off twice, back once at each corner
        assert!((v - 8_040.101_410_4).abs() < 1e-6, "{at}: {v}");
    }
}
