// Written for solidcorex. Apache-2.0.
//! A hole beside a block's upright edge, the edge then rounded (row PF10280, #802): the round
//! starts at the hole's rim or a little over it. The round is tangent to the side the rim is in, so
//! the hole's wall runs into its rail along the rim, and far from the origin the rounding of the
//! round's place against the side took the end of that section.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::{block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// What the round of 0.08 leaves of the hole of 0.05 that reaches `over` past its rail, less than
/// the whole corner's: at `u` past the rail the round stands `0.08 - sqrt(0.08^2 - u^2)` off the
/// side and the hole is `2 sqrt(0.05^2 - (0.05 - over + u)^2)` high (Simpson in the hole's angle).
fn shared(over: f64) -> f64 {
    let (r, rho, n) = (0.05, 0.08, 2000);
    let end = fmath::acos((r - over) / r);
    let at = |w: f64| {
        let u = r * fmath::cos(w) - (r - over);
        (rho - (rho * rho - u * u).sqrt()) * 2.0 * r * r * fmath::sin(w) * fmath::sin(w)
    };
    let step = end / f64::from(n);
    let weight = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * at(step * f64::from(i)))
        .sum::<f64>()
        * step
        / 3.0
}

#[test]
fn an_edge_beside_a_hole_rounds_onto_its_rim_anywhere() {
    let doc = Document::default();
    // the last two cross the rail at an angle, well past the point the rounding moves
    for at in [
        [0.0; 3],
        [2e4, 2e4, 2e4],
        [1e5, -2e5, 5e4],
        [-1e5, 1e5, 1e5],
    ] {
        for (over, lean) in [
            (0.0, 0.0),
            (2e-5, 0.0),
            (1e-4, 0.0),
            (1e-2, 0.0),
            (2e-5, 1e-4),
            (1e-4, -1e-4),
        ] {
            let name = format!("{at:?} {over:e} leaning {lean:e}");
            let o = Point3::new(at[0], at[1], at[2]);
            let sides = [0.6, 0.4, 0.25].map(Length::from_mm);
            let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let solid = block(&frame, sides, &mut PlainCx::new().cx(&doc));
            // through both sides, turned by `lean` about its middle on the side at y = 0
            let axis = Vec3::new(fmath::sin(lean), fmath::cos(lean), 0.0);
            let from = o + Vec3::new(0.47 + over, 0.0, 0.125) - axis * 0.1;
            let frame = Frame::new(from, axis, Vec3::X).unwrap();
            let (r, h) = (Length::from_mm(0.05), Length::from_mm(0.6));
            let tool = cylinder(&frame, r, h, &mut PlainCx::new().cx(&doc));
            let holed = boolean(
                &solid.unwrap().body,
                &tool.unwrap().body,
                BooleanOp::Subtract,
                &mut PlainCx::new().cx(&doc),
            );
            let holed = holed.unwrap().body;
            let on = |p: Point3| (p - o).x > 0.5999 && (p - o).y < 1e-4;
            let edge = holed
                .edges()
                .find(|e| on(e.start().point()) && on(e.end().point()));
            let ask = BlendAsk {
                edges: vec![edge.unwrap().id()],
                size: Size::Radius(Length::from_mm(0.08)),
                section: Section::Circle,
            };
            let made = blend(&holed, &[ask], &mut PlainCx::new().cx(&doc));
            let made = made.unwrap_or_else(|e| panic!("{name}: {e}")).done.body;
            let found =
                scx_check::check(&made, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full)
                    .unwrap();
            assert!(found.is_clean(), "{name}: {found:?}");
            assert_eq!(made.faces().len(), 8, "{name}");
            let tight = scx_mass::RelAccuracy::new(1e-10).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = scx_mass::volume(&made, tight, &mut scratch, &mut budget, &Stop::new());
            let gone = PI * 0.0025 * 0.4 / fmath::cos(lean) + (1.0 - PI / 4.0) * 0.0064 * 0.25;
            let (v, want) = (v.unwrap().value, 0.06 - gone + shared(over));
            // the coordinates' own rounding there, over the walls' area
            let size = at.iter().fold(1.0, |m: f64, x| m.max(x.abs()));
            assert!(
                (v - want).abs() < 1e-9 + 4e-16 * size,
                "{name}: {v} for {want}"
            );
        }
    }
}
