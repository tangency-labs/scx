// Written for solidcorex. Apache-2.0.
//! A rod that dips a hair into a wall standing on a spline cuts it under `Proofs::Sample`, however
//! the rod is turned (row PF10311, #818). Each rim of the rod passes through the wall and comes back
//! within one piece of the circle, and the seeded search gave one of its two crossings: the groove's
//! outline was left open and the Boolean refused with `LooseSection`.
//!
//! Truth: the dent's section is the area between the wall's foot and the rim past it, integrated
//! along the spline, times the rod's length.
#![allow(clippy::unwrap_used, clippy::panic)]
// The integral the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_testkit::bodies::made::cylinder;
use scx_testkit::bodies::spline_block;

const KNOTS: [f64; 9] = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
const FOOT: [[f64; 2]; 5] = [
    [0.0, 1.0],
    [10.0, 3.5],
    [20.0, 1.0],
    [30.0, -0.5],
    [40.0, 1.5],
];
const RADIUS: f64 = 20.0;
const DEEP: f64 = 2e-3;
const LENGTH: f64 = 10.0;

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(about);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::mass(b, &spec, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .volume
}

#[test]
fn a_rod_that_dips_into_a_spline_wall_cuts_it_however_it_is_turned() {
    let doc = Document::default();
    let block = spline_block((3, &KNOTS), &FOOT, 20.0, [0.0, 30.0], &doc).unwrap();
    let (block, _) = block.draft.finish(&doc).unwrap();
    let knots = KnotVector::new(3, KNOTS.to_vec()).unwrap();
    let points = FOOT.iter().map(|[x, y]| [*x, *y, 0.0]).collect();
    let foot = Curve::from(NurbsCurve::new(knots, points, None).unwrap());
    let at = |t: f64| foot.jet::<1>(t, Approach::Above);

    let (p, d) = (at(0.95).point, at(0.95).d[0]);
    let out = *Vec3::new(d.y, -d.x, 0.0).normalized().unwrap();
    let centre = Point3::new(p.x, p.y, 8.0) + out * (RADIUS - DEEP);
    // the dent is under a millimetre wide, and the foot goes about 20 mm for a unit of `t`
    let steps = 200_000;
    let (from, wide) = (0.9, 0.1);
    let area: f64 = (0..steps)
        .map(|i| {
            let j = at(from + wide * (f64::from(i) + 0.5) / f64::from(steps));
            let x = j.point.x - centre.x;
            let past = centre.y + (RADIUS * RADIUS - x * x).sqrt() - j.point.y;
            past.max(0.0) * j.d[0].x * wide / f64::from(steps)
        })
        .sum();
    let dent = area * LENGTH;
    assert!(dent > 1e-3, "{dent}");

    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    for turned in 0..8 {
        let a = TAU * (f64::from(turned) + 0.3) / 8.0;
        let seam = Vec3::new(a.cos(), a.sin(), 0.0);
        let frame = Frame::new(centre, Vec3::Z, seam).unwrap();
        let (r, h) = (Length::from_mm(RADIUS), Length::from_mm(LENGTH));
        let rod = cylinder(&frame, r, h, &doc).unwrap().body;
        let [whole, round] = [&block, &rod].map(|b| volume(b, centre));
        for (x, y, op, want) in [
            (&block, &rod, BooleanOp::Subtract, whole - dent),
            (&block, &rod, BooleanOp::Union, whole + round - dent),
            (&rod, &block, BooleanOp::Union, whole + round - dent),
            (&block, &rod, BooleanOp::Intersect, dent),
            (&rod, &block, BooleanOp::Intersect, dent),
        ] {
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(x, y, op, &mut cx)
                .unwrap_or_else(|e| panic!("{turned} {op:?}: {e:?}"))
                .body;
            let found = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
            assert_eq!(
                found.class,
                Class::Solid,
                "{turned} {op:?}: {:?}",
                found.list
            );
            assert!(
                found.undecided.is_empty(),
                "{turned} {op:?}: {:?}",
                found.undecided
            );
            let got = volume(&got, centre);
            assert!(
                (got - want).abs() < 1e-5,
                "{turned} {op:?}: {got}, not {want}"
            );
        }
    }
}
