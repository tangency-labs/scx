// Written for solidcorex. Apache-2.0.
//! Three lines lofted to one, which is cut in half twice: the two halves are equally long, and
//! which of these two is cut again must not be their rounding's to say (`LoftRules::steady_halves`,
//! PF9965). Each sheet is held to the area of the three ruled walls between the given joints.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Line};
use scx_make::PatchSide;
use scx_make::loft::{
    Loft, LoftRules, OpenSection, Section, SectionPoint, SpaceSection, loft_open, loft_open_by,
    loft_open_space_by, loft_open_space_paired_points_by, loft_paired_points,
};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

const BENT: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 4.0], [20.0, -3.0], [30.0, 0.0]];
const HEIGHT: f64 = 20.0;

/// The straight section's ends, moved by `k` steps of a billionth of a millimetre or so.
fn straight(k: u32) -> [[f64; 2]; 2] {
    let e = f64::from(k) * 1.3e-9;
    [[0.1 + e, 0.3 + e], [30.7 - e, 0.7]]
}

fn level(z: f64, points: &[[f64; 2]]) -> Section {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let sides = points.windows(2).map(|w| Segment::line(at(w[0]), at(w[1])));
    Section::new(frame, sides.collect())
}

fn sections(k: u32) -> [Section; 2] {
    [level(0.0, &BENT), level(HEIGHT, &straight(k))]
}

/// The same with the straight section given as a curve in space.
fn in_space(k: u32) -> [OpenSection; 2] {
    let [a, b] = straight(k).map(|p| Point3::new(p[0], p[1], HEIGHT));
    let line = Curve::Line(Line::new(a, b - a).unwrap());
    let side = PatchSide::new(line, Extent1d::new(0.0, 1.0).unwrap());
    [
        OpenSection::Flat(level(0.0, &BENT)),
        OpenSection::Space(SpaceSection::new(vec![side])),
    ]
}

/// The area of the walls ruled from the bent section to the straight one, whose joints are at the
/// fractions `joints` of it, by the midpoint rule on each wall.
fn ruled(joints: [f64; 2]) -> f64 {
    const N: u32 = 400;
    let [a, b] = straight(0);
    let on = |t: f64| Vec3::new(a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, HEIGHT);
    let low = BENT.map(|p| Vec3::new(p[0], p[1], 0.0));
    let high = [0.0, joints[0], joints[1], 1.0].map(on);
    let mid = |i: u32| (f64::from(i) + 0.5) / f64::from(N);
    let mut sum = 0.0;
    for w in 0..3 {
        let (p, q) = (low[w + 1] - low[w], high[w + 1] - high[w]);
        for s in (0..N).map(mid) {
            let up = high[w] + q * s - (low[w] + p * s);
            for t in (0..N).map(mid) {
                sum += (p * (1.0 - t) + q * t).cross(up).length();
            }
        }
    }
    sum / f64::from(N * N)
}

fn area_of(body: &Brep) -> f64 {
    let within = RelAccuracy::new(1e-9).unwrap();
    let mut budget = Budget::unlimited();
    area(body, within, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

const STEADY: LoftRules = LoftRules::as_saved().with_steady_halves(true);

/// Without the rule both surfaces come out as the section moves; with it the last half is cut
/// again, in a plane or in space.
#[test]
fn a_section_moved_a_billionth_keeps_its_surface() {
    let doc = Document::default();
    let [first, last] = [ruled([0.25, 0.5]), ruled([0.5, 0.75])];
    assert!((first - last).abs() > 0.05, "{first} {last}");
    let near = |a: f64, b: f64| (a - b).abs() < 1e-3;
    let mut old = [0, 0];
    for k in 0..24 {
        let plain = loft_open(&sections(k), &[], &mut PlainCx::new().cx(&doc)).unwrap();
        let a = area_of(&plain.body);
        assert!(near(a, first) || near(a, last), "{k}: {a}");
        old[usize::from(near(a, last))] += 1;
        let made = loft_open_by(&sections(k), &[], STEADY, &mut PlainCx::new().cx(&doc)).unwrap();
        let a = area_of(&made.body);
        assert!(near(a, last), "{k}: {a}, expected {last}");
        let made = loft_open_space_by(&in_space(k), STEADY, &mut PlainCx::new().cx(&doc)).unwrap();
        let a = area_of(&made.body);
        assert!(near(a, last), "{k} in space: {a}, expected {last}");
    }
    assert!(old[0] > 0 && old[1] > 0, "the rounding decides: {old:?}");
}

/// The point of the straight section joined to each corner of the bent one is where the steady
/// cut has its joint.
#[test]
fn the_points_joined_are_the_steady_joints() {
    let doc = Document::default();
    let how = Loft::new(LoftRules::as_saved()).with_rules(STEADY);
    for k in 0..24 {
        for (segment, joint) in [(1, 0.5), (2, 0.75)] {
            let point = SectionPoint {
                segment,
                fraction: 0.0,
            };
            let mut run = PlainCx::new();
            let on = loft_paired_points(&sections(k), &how, &[], 0, point, &mut run.cx(&doc));
            let on = on.unwrap().unwrap()[1];
            assert!(
                (on.fraction - joint).abs() < 1e-9,
                "{k}: {on:?} for {joint}"
            );
            let on = loft_open_space_paired_points_by(
                &in_space(k),
                0,
                point,
                STEADY,
                &mut PlainCx::new().cx(&doc),
            );
            let on = on.unwrap().unwrap()[1];
            assert!(
                (on.fraction - joint).abs() < 1e-9,
                "{k}: {on:?} in space for {joint}"
            );
        }
    }
}
