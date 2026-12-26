// Written for solidcorex. Apache-2.0.
//! Two faces of a box moved out by `d` with round joins, their edge ending square on the side of a
//! boss that stays (row PF9502): the round's end is the boss's side carried on, not the plane across
//! the edge, though that plane is tangent to the boss all along its line there.
//!
//! **The body.** A box `40 x 20 x 20` from the origin and a boss of radius 12 and height 40 about
//! `(40 + d, 20)`, both on `z = 0`, so the moved side `x = 40 + d` meets the boss square, at
//! `y = 8`. The box ends inside the boss.
//!
//! **Truth.** The points within `d` of the two moved faces, up to the faces that stay carried on:
//! under the bottom, box and boss alike, a slab `d` deep; beside `x = 40`, up to the boss
//! (`y = 20 - √(144 - u²)`, `u = 40 + d - x`), a slab 20 high and the quarter tube under it. A round
//! that ended on the plane `y = 8` would leave the corner between that plane and the boss.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn upright(x: f64, y: f64) -> Frame {
    let (z, across) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(x, y, 0.0), z, across).unwrap()
}

fn box_and_boss(d: f64) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let size = [mm(40.0), mm(20.0), mm(20.0)];
        let block = scx_make::block(&upright(0.0, 0.0), size, cx).unwrap().body;
        let boss = scx_make::cylinder(&upright(40.0 + d, 20.0), mm(12.0), mm(40.0), cx)
            .unwrap()
            .body;
        boolean(&block, &boss, BooleanOp::Union, cx).unwrap().body
    })
}

/// The face on the plane through `at` square to `n`.
fn on_plane(b: &Brep, at: Point3, n: Vec3) -> FaceId {
    let found: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().cross(n).length() < 1e-9
                    && (p.frame().origin() - at).dot(n).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    let [f] = found.as_slice() else {
        panic!("{found:?}")
    };
    *f
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_rounded_offset_ends_on_the_boss_that_stays() {
    for d in [0.5_f64, 2.0, 4.0] {
        let b = box_and_boss(d);
        let side = on_plane(&b, Point3::new(40.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let bottom = on_plane(&b, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let under = face_area(
            b.face(bottom).unwrap(),
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        // `x = 40 + d sin a`, the quarter tube `d cos a` deep there
        let n = 4000;
        let beside: f64 = (0..n)
            .map(|i| {
                let h = FRAC_PI_2 / f64::from(n);
                let (s, c) = fmath::sin_cos(h * (f64::from(i) + 0.5));
                let u = d * (1.0 - s);
                (20.0 + d * c) * (20.0 - (144.0 - u * u).sqrt()) * d * c * h
            })
            .sum();
        let want = vol(&b) + d * under + beside;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let asks = [(side, mm(d)), (bottom, mm(d))];
            let out = with_cx(proofs, |cx| offset_faces(&b, &asks, Join::Round, cx))
                .unwrap()
                .body;
            let clean = with_cx(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
            assert!(clean.is_clean(), "d {d} {proofs:?}: {clean:?}");
            let off = vol(&out) - want;
            // ended on the plane `y = 8` it would be over by 4.7e-5, 1.2e-2 and 0.196
            assert!(off.abs() < 1e-5, "d {d} {proofs:?}: off by {off}");
        }
    }
}
