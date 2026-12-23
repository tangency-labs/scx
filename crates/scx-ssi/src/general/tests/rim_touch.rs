// Written for solidcorex. Apache-2.0.
//! A plane tangent to a torus face's rim circle (row PF2606, the pin's #28050 boss foot round
//! at `r = 2`, scx-blend `boss_past_rim`): the block's side `y = 0` against the round's torus,
//! centre `(36, 4.5, 22)`, axis `z`, major `4.5`, minor `2`, the face its lower inner quarter
//! from the rim circle `z = 20` (radius `4.5`) to the boss. The side is tangent to that circle
//! at `(36, 0, 20)`. The plane cuts the tube in a curve whose points lie at radius at least
//! `4.5` from the axis, outside the face but for that one point, where it touches the face's
//! rim (and the side face's top edge, `z = 20`). The boxes and tolerances are the crease's ask.
//!
//! The face's box reaches a rounding (1.6e-14) past the rim circle's knot `v = 0.25`, so the
//! plane cuts that strip in a short curve about the touch, `1.3e-6` long each way at this
//! size: within the tolerance. Scaled up ten and a hundred times it is `1.3e-5` and `1.3e-4`,
//! past it, and the touch alone would be wrong there (the row's review): those must be
//! answered with the curve or refused.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface, Torus};

use super::super::{Traced, intersect};
use crate::SsiError;

/// The round's torus, of major and minor radii `[major, minor]`, resting on `z = 20` and
/// tangent to `y = 0` at `(36, 0, 20)`, its seam towards `seam` (`+x` or `-x`).
fn round(radii: [f64; 2], seam: f64) -> Surface {
    let [major, minor] = radii;
    let torus = Torus::new(
        frame(
            Point3::new(36.0, major, 20.0 + minor),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(seam, 0.0, 0.0),
        ),
        Length::from_mm(major),
        Length::from_mm(minor),
        Sense::Reversed,
    )
    .unwrap_or_else(|e| panic!("torus: {e:?}"));
    Surface::Torus(torus)
}

fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap_or_else(|| panic!("frame"))
}

/// The ask as the round's crease makes it against `round`, its box's low `v` side `v0` as
/// the face's enclosure rounds it.
fn ask(round: &Surface, v0: f64) -> Result<Traced, SsiError> {
    let side = Surface::Plane(Plane::new(frame(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )));
    let ae = Extent2d::from_bounds(
        -2.000_000_000_000_000_4e-300,
        -2.000_000_000_000_000_4e-300,
        40.000_000_000_000_014,
        20.000_000_000_000_007,
    );
    let be = Extent2d::from_bounds(0.0, v0, 1.0, 0.500_000_000_000_000_8);
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    let acc = Accuracy::new(Length::from_mm(0.0)).unwrap_or_else(|| panic!("accuracy"));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap_or_else(|| panic!("resolution"));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    intersect(
        &side,
        &ae,
        round,
        &be,
        [acc, acc],
        res,
        Length::from_mm(5e-6),
        &mut budget,
        &stop,
    )
}

/// The side meets the face only at the rim point `(36, 0, 20)`: no branch and no node, one
/// touch there; either way round the torus's seam.
#[test]
fn a_plane_tangent_to_a_torus_face_s_rim_circle_touches_it_at_one_point() {
    let at = Point3::new(36.0, 0.0, 20.0);
    for (seam, v0) in [
        (1.0, 0.249_999_999_999_984_15),
        (-1.0, 0.249_999_999_999_983_6),
    ] {
        let t = ask(&round([4.5, 2.0], seam), v0)
            .unwrap_or_else(|e| panic!("seam {seam}: refused: {e:?}"));
        assert!(
            t.branches.is_empty() && t.nodes.is_empty(),
            "seam {seam}: {t:?}"
        );
        let [touch] = &t.touches[..] else {
            panic!("seam {seam}: {t:?}")
        };
        assert!(touch.point.distance(at) <= 1e-5, "seam {seam}: {touch:?}");
    }
}

/// The two points where the plane `y = 0` cuts the row `v = v0` of `round` beside the touch
/// at `u = ut` (bisection, both a step `w` off the touch being above the plane).
fn row_zeros(round: &Surface, v0: f64, ut: f64) -> [Point3; 2] {
    let y = |u: f64| round.point(Point2::new(u, v0)).y;
    let root = |mut a: f64, mut b: f64| {
        for _ in 0..200 {
            let m = 0.5 * (a + b);
            if (y(m) > 0.0) == (y(a) > 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        round.point(Point2::new(0.5 * (a + b), v0))
    };
    let w = 1e-3;
    assert!(
        y(ut) < 0.0 && y(ut - w) > 0.0 && y(ut + w) > 0.0,
        "{v0} {ut}"
    );
    [root(ut - w, ut), root(ut, ut + w)]
}

/// Row PF2606 (the review): the same contact ten and a hundred times larger, where the
/// strip's curve reaches past the tolerance from the touch. Each ask is answered with every
/// point of that curve's ends within the tolerance of a touch or a branch, or refused; a
/// lone touch would leave them `1.3e-5` and more away.
#[test]
fn a_larger_round_s_strip_curve_is_not_taken_for_its_touch() {
    let tol = 1e-5;
    for radii in [[45.0, 20.0], [450.0, 200.0]] {
        for seam in [1.0, -1.0] {
            // The touch's `u`: the seam turns the torus's start by a half turn.
            let ut = if seam > 0.0 { 0.75 } else { 0.25 };
            for v0 in [0.249_999_999_999_984_15, 0.25 - 2e-13] {
                let round = round(radii, seam);
                let Ok(t) = ask(&round, v0) else { continue };
                for z in row_zeros(&round, v0, ut) {
                    let near_touch = t.touches.iter().any(|x| x.point.distance(z) <= tol);
                    let near_branch = t.branches.iter().any(|b| {
                        let d = b.curve.domain();
                        (0..=4096).any(|i| {
                            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 4096.0;
                            b.curve
                                .point(s, Approach::Below)
                                .is_ok_and(|[x, y, w]| Point3::new(x, y, w).distance(z) <= tol)
                        })
                    });
                    assert!(
                        near_touch || near_branch,
                        "{radii:?} seam {seam} v0 {v0}: {z:?} unanswered by {t:?}"
                    );
                }
            }
        }
    }
}

/// The plane meets the inner equator at a knot of both parameters,
/// just beyond the window. The two crossings *in* the window must
/// still be traced, one on each side of y = 0.
#[test]
fn a_grazed_knot_just_outside_a_plane_strip_leaves_both_cuts() {
    let plane = Surface::Plane(Plane::new(frame(Point3::ORIGIN, Vec3::Z, Vec3::X)));
    let torus = Surface::Torus(
        Torus::new(
            frame(Point3::ORIGIN, Vec3::new(-0.02, 0., 1.), Vec3::X),
            Length::from_mm(7.),
            Length::from_mm(2.),
            Sense::Forward,
        )
        .unwrap_or_else(|e| panic!("torus: {e:?}")),
    );
    let ae = Extent2d::from_bounds(-0.100_01, -6., -0.1, 6.).unwrap_or_else(|| panic!("strip"));
    let be = Extent2d::from_bounds(0., -0.6, 1., -0.01).unwrap_or_else(|| panic!("torus box"));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap_or_else(|| panic!("resolution"));
    for (a, x, b, y) in [(&plane, &ae, &torus, &be), (&torus, &be, &plane, &ae)] {
        let t = intersect(
            a,
            x,
            b,
            y,
            [Accuracy::ZERO; 2],
            res,
            Length::from_mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        assert!(t.nodes.is_empty() && t.touches.is_empty());
        assert_eq!(t.branches.len(), 2);
        let mut sides = [false; 2];
        for branch in &t.branches {
            let d = branch.curve.domain();
            let [x, y, z] = branch
                .curve
                .point(d.mid(), Approach::Below)
                .unwrap_or_else(|e| panic!("{e:?}"));
            assert!((-0.100_02..=-0.099_99).contains(&x) && z.abs() <= 1e-5);
            assert!((y.abs() - 5.).abs() < 0.002);
            sides[usize::from(y > 0.)] = true;
        }
        assert_eq!(sides, [true, true]);
    }
}
