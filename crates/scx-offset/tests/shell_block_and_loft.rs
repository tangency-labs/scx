// Written for solidcorex. Apache-2.0.

//! Row `PF12506`: a closed shell of a block that runs on through a loft into a circle. Where the circle
//! touches the planes of the block's top and bottom, each of those edges turns tangent at its middle and
//! is a crease beside it. Moved in by the wall `d` its two faces meet in one smooth curve: where they part
//! by the angle `a` it lies `d tan(a / 2)` before the edge, so it touches the edge moved at the middle.
//! Beside the middle the solve for the meet settles at once, but whether that was seen hung on the last
//! digits, and ten of twenty such shells were refused.
#![allow(clippy::unwrap_used, clippy::panic)] // test

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

const HIGH: f64 = 16.0;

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

/// A block `wide` across and 10 long, joined to the loft from its end to a circle of radius `r`, `long` on.
///
/// With `loft_first` the join is asked of the loft: the edges between them then lie on the outline of the
/// loft's section, one curve that turns the corner at each edge's end.
fn part([wide, long, r]: [f64; 3], loft_first: bool, proofs: Proofs) -> Brep {
    let at = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let c = [(0.0, 0.0), (wide, 0.0), (wide, HIGH), (0.0, HIGH)].map(|(x, y)| Point2::new(x, y));
    let rect = (c.iter().zip(c.iter().cycle().skip(1)))
        .map(|(&from, &to)| Segment::line(from, to))
        .collect();
    let middle = Point2::new(0.5 * wide, 0.5 * HIGH);
    let round = vec![Segment::circle(middle, r, Sense::Forward)];
    let sections = [Section::new(at(0.0), rect), Section::new(at(long), round)];
    run(proofs, |cx| {
        let made = loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
        let base = Frame::new(Point3::new(-10.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&base, [10.0, wide, HIGH].map(Length::from_mm), cx).unwrap();
        let (one, other) = if loft_first {
            (&made, &block.body)
        } else {
            (&block.body, &made)
        };
        scx_boolean::boolean(one, other, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The part `[wide, long, r]` shells with `wall` to the volume `want`, within `off`, and is whole.
fn shells(size: [f64; 3], proofs: Proofs, wall: f64, want: f64, off: f64) {
    whole(
        &part(size, false, proofs),
        &format!("{size:?}"),
        proofs,
        wall,
        want,
        off,
    );
}

/// `body` shells with `wall` to the volume `want`, within `off`, and is whole.
fn whole(body: &Brep, name: &str, proofs: Proofs, wall: f64, want: f64, off: f64) {
    let name = format!("{name} {proofs:?} wall {wall}");
    let wall = Length::from_mm(-wall);
    let made = run(proofs, |cx| {
        scx_offset::shell(body, &[], wall, scx_offset::Join::Extend, cx)
    });
    let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
    let got = vol(&made);
    assert!((got - want).abs() < off, "{name}: {got}, {want}");
    assert_eq!(made.faces().count(), 20, "{name}");
    let read = run(Proofs::Prove, |cx| {
        scx_check::check(&made, cx, scx_check::Scope::Full)
    })
    .unwrap();
    assert!(
        read.is_clean() && read.class == scx_check::Class::Solid,
        "{name}: {read:?}"
    );
}

/// Every size shells with both kinds of proofs. The volumes are integrated apart from scx, to about 1e-3:
/// the body's less the hollow's, whose cross-section across the loft's way lies inside the four walls
/// moved in (each a ruled wall from a side of the face to its part of the circle, matched as the loft
/// matches them).
#[test]
fn a_block_and_the_loft_to_a_circle_as_high_are_shelled() {
    for (wide, want) in [(16.0, 1378.5392), (18.0, 1467.8125), (20.0, 1558.9897)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            shells([wide, 8.0, 8.0], proofs, 1.0, want, 2e-3);
        }
    }
}

/// The same with the loft half as long again.
#[test]
fn a_block_and_a_longer_loft_to_a_circle_as_high_are_shelled() {
    for (wide, want) in [(16.0, 1587.6256), (18.0, 1683.0843), (20.0, 1779.6484)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            shells([wide, 12.0, 8.0], proofs, 1.0, want, 2e-3);
        }
    }
}

/// The order the join is asked in makes no other shell.
#[test]
fn the_loft_joined_to_the_block_is_shelled_alike() {
    for (wide, want) in [(18.0, 1467.8125), (20.0, 1558.9897)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = part([wide, 8.0, 8.0], true, proofs);
            whole(
                &body,
                &format!("{wide}, loft first"),
                proofs,
                1.0,
                want,
                2e-3,
            );
        }
    }
}

/// What 0.4.0 built with a thinner wall, or with a circle clear of the block's top and bottom, stays.
#[test]
fn a_block_and_the_loft_to_a_circle_are_shelled_as_before() {
    use Proofs::{Prove, Sample};
    for (wide, r, proofs, wall, want) in [
        (18.0, 8.0, Prove, 0.5, 777.48735),
        (18.0, 8.0, Sample, 0.5, 777.48733),
        (16.0, 8.0, Sample, 0.5, 731.83139),
        (18.0, 7.0, Prove, 1.0, 1412.31732),
        (18.0, 7.0, Sample, 0.5, 748.51289),
    ] {
        shells([wide, 8.0, r], proofs, wall, want, 1e-4);
    }
}
