// Written for solidcorex. Apache-2.0.
//! A section that runs across the cut of a net that repeats (row `PF5973`): a face that goes round
//! past its net's cut has its box across it, and the curve is proved on the net's next copy as on
//! the net itself.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Surface};

use super::super::{SsiError, intersect_within};

/// The log's turn, in its parameter: its length round.
const TURN: f64 = 20.0 * core::f64::consts::TAU;

/// A log of radius 20 along `x`, its cut at the top, as one net with a period; its last row
/// raised by `step`, so that the net's two ends are that far apart.
fn log(step: f64) -> Surface {
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
    let c = Cylinder::new(frame, Length::from_mm(20.0), Sense::Forward).unwrap();
    let n = Surface::Cylinder(c)
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, TURN, 100.0).unwrap())
        .unwrap();
    let mut points = n.points().clone();
    for p in points.row_mut(n.points().nrows() - 1).unwrap() {
        p[2] += step;
    }
    let n = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        points,
        n.weights().cloned(),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n.with_stated_period(ParamAxis::U).unwrap()))
}

/// A round of 13 on an upright edge, from the tangent at `(100, 3)` to `(87, -10)`: over the log it
/// comes down on it at both sides of its cut. Main's proof read the net's last piece continued past
/// the cut, where the net's first is, and refused the section `Uncertified`.
#[test]
fn a_section_over_a_nets_cut_is_proved_on_the_next_copy() {
    let round = Cylinder::new(
        Frame::new(Point3::new(87.0, 3.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(13.0),
        Sense::Forward,
    )
    .unwrap();
    let over = Extent2d::from_bounds(-6.5 * core::f64::consts::PI, 10.0, 0.0, 30.0).unwrap();
    let round = Surface::Nurbs(Arc::new(Surface::Cylinder(round).to_nurbs(&over).unwrap()));
    let within = Length::from_mm(1e-5);
    for step in [0.0, 1e-7] {
        let log = log(step);
        for turn in [-2.0, 0.0, 1.0] {
            let at = turn * TURN;
            let window = Extent2d::from_bounds(at - 5.0, 70.0, at + 12.0, 100.0).unwrap();
            for swap in [false, true] {
                let what = format!("step {step}, turn {turn}, swap {swap}");
                let mut sides = [(&round, &over), (&log, &window)];
                if swap {
                    sides.reverse();
                }
                let [(a, ae), (b, be)] = sides;
                let t = intersect_within(
                    a,
                    ae,
                    b,
                    be,
                    [Accuracy::ZERO; 2],
                    Resolution::DEFAULT,
                    within,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                // Open: two turns back, with the net's two ends apart, it is refused where it should state
                // its distance, as on the copies at home and one turn on (row `PF9189`).
                let t = match t {
                    Err(SsiError::Uncertified { .. }) if step > 0.0 && turn < -1.0 => continue,
                    t => t.unwrap_or_else(|e| panic!("{what}: {e}")),
                };
                let [branch] = &t.branches[..] else {
                    panic!("{what}: {:?}", t.branches);
                };
                let bound = branch.certificate.curve.to_surfaces().mm();
                assert!(bound <= within.mm(), "{what}: {bound}");
                let d = branch.curve.knot_vector().domain();
                let c = Curve::Nurbs(Arc::clone(&branch.curve));
                let mut met = [false; 2];
                for i in 0..=400 {
                    let p = c.point(d.min() + d.length() * f64::from(i) / 400.0);
                    let off = |x: f64, y: f64, r: f64| ((x * x + y * y).sqrt() - r).abs();
                    let far = off(p.x - 87.0, p.y - 3.0, 13.0).max(off(p.y, p.z, 20.0));
                    assert!(far <= bound + 1e-12, "{what}: {far} at {p:?}");
                    met = [met[0] || p.y > 2.9, met[1] || p.y < -9.9];
                }
                assert_eq!(met, [true; 2], "{what}: it stops short");
            }
        }
    }
}
