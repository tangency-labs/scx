// Written for solidcorex. Apache-2.0.

//! A closed shell of a block that runs on through a loft into a circle. Where the circle touches the
//! block's top and bottom, the solve of the loft's creases is almost singular, and what builds hangs on
//! rounding (row `PF12506`: ten of twenty such shells are refused). These are the ones 0.4.0 built.
#![allow(clippy::unwrap_used)] // test

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

const HIGH: f64 = 16.0;
const LONG: f64 = 8.0;

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-8).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    scx_mass::volume(b, acc, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// A block `wide` across and 10 long, joined to the loft from its end to a circle of radius `r`.
fn part(wide: f64, r: f64, proofs: Proofs) -> Brep {
    let at = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let c = [(0.0, 0.0), (wide, 0.0), (wide, HIGH), (0.0, HIGH)].map(|(x, y)| Point2::new(x, y));
    let rect = (c.iter().zip(c.iter().cycle().skip(1)))
        .map(|(&from, &to)| Segment::line(from, to))
        .collect();
    let middle = Point2::new(0.5 * wide, 0.5 * HIGH);
    let round = vec![Segment::circle(middle, r, Sense::Forward)];
    let sections = [Section::new(at(0.0), rect), Section::new(at(LONG), round)];
    run(proofs, |cx| {
        let made = loft(&sections, &Loft::new(), cx).unwrap().body;
        let base = Frame::new(Point3::new(-10.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&base, [10.0, wide, HIGH].map(Length::from_mm), cx).unwrap();
        scx_boolean::boolean(&block.body, &made, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

#[test]
fn a_block_and_the_loft_to_a_circle_that_touches_its_sides_are_shelled_as_before() {
    use Proofs::{Prove, Sample};
    for (wide, r, proofs, wall, want) in [
        (18.0, 8.0, Sample, 1.0, 1467.81265),
        (18.0, 8.0, Prove, 0.5, 777.48735),
        (18.0, 8.0, Sample, 0.5, 777.48733),
        (16.0, 8.0, Prove, 1.0, 1378.53927),
        (16.0, 8.0, Sample, 0.5, 731.83139),
        (20.0, 8.0, Prove, 1.0, 1558.98912),
        (18.0, 7.0, Prove, 1.0, 1412.31732),
        (18.0, 7.0, Sample, 0.5, 748.51289),
    ] {
        let name = format!("{wide} r {r} {proofs:?} wall {wall}");
        let body = part(wide, r, proofs);
        let made = run(proofs, |cx| {
            scx_offset::shell(
                &body,
                &[],
                Length::from_mm(-wall),
                scx_offset::Join::Extend,
                cx,
            )
        });
        let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
        let got = vol(&made);
        assert!((got - want).abs() < 1e-4, "{name}: {got}");
        assert_eq!(made.faces().count(), 20, "{name}");
        let read = run(Prove, |cx| {
            scx_check::check(&made, cx, scx_check::Scope::Full)
        })
        .unwrap();
        assert!(read.is_clean(), "{name}");
    }
}
