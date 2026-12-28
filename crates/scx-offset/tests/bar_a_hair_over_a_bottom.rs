// Written for solidcorex. Apache-2.0.
//! A chamfered bar across the rounded lower edge of a block (solidcore #41456), its bottom flush with
//! the block's or a hair above it, through the resolution of 1e-5 mm. The bar's bottom then lies on the
//! block's and also cuts the round 0.0126 mm beside the rail where the two meet: both have to be read
//! with one limit. Read with two, the join was refused at exactly 1e-5 and at no other height.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, check};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// Where the part stands: its own origin and axes.
#[derive(Clone, Copy)]
struct Place {
    o: Point3,
    x: Vec3,
    z: Vec3,
}

impl Place {
    fn at(&self, [x, y, z]: [f64; 3]) -> Point3 {
        self.o + self.x * x + self.z.cross(self.x) * y + self.z * z
    }

    fn slab(&self, o: [f64; 3], size: [f64; 3]) -> Brep {
        let frame = Frame::new(self.at(o), self.z, self.x).unwrap();
        let doc = Document::default();
        block(
            &frame,
            size.map(Length::from_mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// `b` with the edge whose middle is at `mid` blended.
    fn blended(&self, b: &Brep, mid: [f64; 3], size: Size, section: Section) -> Brep {
        let mid = self.at(mid);
        let on = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            curve.point(interval.mid()).distance(mid) < 1e-6
        };
        let edges: Vec<EdgeId> = b.edges().filter(on).map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 1);
        let ask = BlendAsk {
            edges,
            size,
            section,
        };
        let doc = Document::default();
        blend(b, &[ask], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .done
            .body
    }
}

/// The joined volume, the bar `up` over the block's bottom. Under the round, of height
/// `h = 8 - sqrt(64 - u^2)`, the bar adds a strip of section `12 k + k^2 / 2`, `k = h - up`, from where
/// `h` is `up` to `u = 8`; past the block it adds its end, 2 long.
fn joined(up: f64) -> f64 {
    let w = 8.0 - up;
    let from = (64.0 - w * w).sqrt();
    // the integrals of sqrt(64 - u^2) and of its square
    let root = |u: f64| 0.5 * (u * (64.0 - u * u).max(0.0).sqrt() + 64.0 * fmath::asin(u / 8.0));
    let square = |u: f64| 64.0 * u - u * u * u / 3.0;
    let (len, roots) = (8.0 - from, root(8.0) - root(from));
    let first = w * len - roots;
    let second = w * w * len - 2.0 * w * roots + square(8.0) - square(from);
    let block = 144_000.0 - 80.0 * 64.0 * (1.0 - 0.25 * PI);
    block + 2.0 * (20.0 * 14.0 - 32.0) + 12.0 * first + 0.5 * second
}

#[test]
fn a_bar_a_hair_over_a_flush_bottom_joins_at_every_height() {
    let doc = Document::default();
    let home = Place {
        o: Point3::new(0.0, 0.0, 0.0),
        x: Vec3::X,
        z: Vec3::Z,
    };
    let (s, c) = fmath::sin_cos(0.5);
    let turned = Place {
        x: Vec3::new(c, s, 0.0),
        z: Vec3::new(-0.6 * s, 0.6 * c, 0.8),
        ..home
    };
    let far = Place {
        o: Point3::new(1000.0, -1000.0, 1000.0),
        ..home
    };
    let far_turned = Place { o: far.o, ..turned };
    let mut wrong = Vec::new();
    for (name, p) in [
        ("home", home),
        ("turned", turned),
        ("far", far),
        ("far and turned", far_turned),
    ] {
        let round = Size::Radius(Length::from_mm(8.0));
        let cut = Size::Chamfer(Chamfer::Equal(Length::from_mm(8.0)));
        let sharp = p.slab([0.0; 3], [60.0, 80.0, 30.0]);
        let part = p.blended(&sharp, [0.0, 40.0, 0.0], round, Section::Circle);
        for up in [
            0.0, 1e-9, 1e-7, 5e-6, 9e-6, 9.99e-6, 1e-5, 1.001e-5, 1.1e-5, 2e-5, 1e-4, 1e-3,
        ] {
            let bar = p.slab([-2.0, 20.0, up], [32.0, 20.0, 14.0]);
            let bar = p.blended(&bar, [14.0, 20.0, up], cut.clone(), Section::Chord);
            // within the resolution the two bottoms are one, on either plane
            let film = if up <= 1e-5 { 4800.0 * up } else { 0.0 };
            for (order, a, b) in [("block first", &part, &bar), ("bar first", &bar, &part)] {
                let what = format!("{name}, {up:e} up, {order}");
                let made = match boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc)) {
                    Ok(made) => made.body,
                    Err(e) => {
                        wrong.push(format!("{what}: {e:?}"));
                        continue;
                    }
                };
                let found = check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                let got = volume(
                    &made,
                    RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let off = got - joined(up);
                let faces = made.faces().len();
                let want = if (9e-6..=1e-5).contains(&up) { 14 } else { 13 };
                let counted = name != "home" || faces == want;
                if !found.is_clean()
                    || found.class != Class::Solid
                    || off.abs() > film + 1e-5
                    || !counted
                {
                    wrong.push(format!(
                        "{what}: {faces} faces, {off:e} off, {:?} {:?}",
                        found.class, found.list
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
