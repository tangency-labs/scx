// Written for solidcorex. Apache-2.0.
//! A net whose side is a ruling of a cone, up to its apex and a few roundings past it (row
//! PF9329: the flat face of a weld round a post, and the corner cone it runs into). The run along
//! that side was bounded across it alone, by nothing, so its end `4e-13` past the apex kept the
//! `u` its foot's search fell on, a quarter turn off the ruling's, and its image on the cone was
//! said to be as far off as the ruling is long.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cone, Surface};

use super::super::{SsiError, Traced, intersect, intersect_sampled};

/// The post's radius.
const R: f64 = 15.0;

/// The cone at `(R, 0)` over a whole turn, from its radius `l` on the floor to its apex, and a
/// flat net with the ruling at `y = 0` for a side, `past` over the apex, leaning by `lean` from
/// the plane of the ruling and the axis.
fn sides(l: f64, past: f64, lean: f64) -> [(Surface, Extent2d); 2] {
    let f = Frame::new(Point3::new(R, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let cone = Cone::new(f, Length::from_mm(l), -FRAC_PI_4, Sense::Forward).unwrap();
    let top = cone.pole().v;
    let whole = Extent2d::from_bounds(0.0, top.min(0.0), 1.0, top.max(0.0)).unwrap();
    let (s, c) = (fmath::sin(lean), fmath::cos(lean));
    let out = Vec3::new(c * FRAC_1_SQRT_2, s, c * FRAC_1_SQRT_2) * 5.0;
    let (foot, tip) = (Point3::new(R + l, 0.0, 0.0), Point3::new(R, 0.0, l + past));
    let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let row = [foot, tip, foot + out, tip + out]
        .map(Point3::to_array)
        .to_vec();
    let net = NurbsSurface::new(kv(), kv(), Net::new(2, 2, row).unwrap(), None).unwrap();
    [
        (
            Surface::Nurbs(Arc::new(net)),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        ),
        (Surface::Cone(cone), whole),
    ]
}

fn met(sample: bool, [(s, se), (o, oe)]: &[(Surface, Extent2d); 2]) -> Result<Traced, SsiError> {
    let res = Resolution::DEFAULT;
    let (acc, stop) = ([Accuracy::ZERO; 2], Stop::new());
    let mut budget = Budget::new(3_000_000);
    if sample {
        intersect_sampled(s, se, o, oe, acc, res, res.approx(), &mut budget, &stop).map(|t| t.0)
    } else {
        intersect(s, se, o, oe, acc, res, res.approx(), &mut budget, &stop)
    }
}

/// The ruling is found whole, and its images name its points on both surfaces.
#[test]
fn a_side_on_a_ruling_keeps_its_image_up_to_the_apex() {
    let mut wrong = Vec::new();
    for l in [3.0, 4.0, 4.313_351_365_237_939] {
        for past in [0.0, 2e-13, 4e-13] {
            for lean in [-0.5, 0.3, 1.5] {
                for sample in [false, true] {
                    let pair = sides(l, past, lean);
                    let name = format!("{l} {past:e} {lean} {sample}");
                    let t = match met(sample, &pair) {
                        Ok(t) => t,
                        Err(e) => {
                            wrong.push(format!("{name}: {e:?}"));
                            continue;
                        }
                    };
                    let (mut length, mut off) = (0.0, 0.0_f64);
                    for b in &t.branches {
                        let (lo, hi) = b.curve.knot_vector().ends();
                        let at = |k: i32| lo + (hi - lo) * f64::from(k) / 64.0;
                        let p =
                            |k| Point3::from_array(b.curve.point(at(k), Approach::Above).unwrap());
                        length += (0..64).map(|k| (p(k + 1) - p(k)).length()).sum::<f64>();
                        for ((s, _), pc) in pair.iter().zip(&b.pcurves) {
                            for k in 0..=64 {
                                off = off.max((s.point(pc.point(at(k))) - p(k)).length());
                            }
                        }
                    }
                    if (length - l * 2f64.sqrt()).abs() > 1e-6 || off > 1e-5 {
                        wrong.push(format!("{name}: {length} long, {off:e} off"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
