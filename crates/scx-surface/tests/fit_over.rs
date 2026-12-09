// Written for solidcorex. Apache-2.0.
//! [`Procedural::fit_over`] for the fitted kinds with no exact image (row `PF2045`'s window
//! fit, carried to a sweep along a path, a screw sweep, an in-volume surface and an offset):
//! the net over a window about a point, aimed far below the resolution, is within its
//! certified bound of the definition at the same `uv` (the definition read on its own,
//! [`Procedural::point`]), the bound within the aim; the window may hold a joint of the
//! definition (a path's piece joint, a screw's station, a base's knot), and a reversed surface
//! is fitted in its own (negated) parameters; a window past the net's box is refused.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::frames::{Path, Piece};
use scx_surface::{
    Definition, InVolume, Offset, PathMotion, Procedural, Screw, Surface, SurfaceError, Sweep,
    Twist, VolumeMap,
};

/// The aim of a corner's window fit (scx-blend's `T_FIT_AIM` of a part about 10 across).
const AIM: f64 = 1e-11;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The fit over `window` within [`AIM`], checked against the definition on a 9 x 9 grid with
/// the window's corners and middles: the gap at most the bound (and a rounding of the
/// points' size), the bound at most the aim. Returns the bound.
fn fits(s: &Procedural, window: Extent2d, at: &str) -> f64 {
    let (net, bound) = s
        .fit_over(&window, AIM)
        .unwrap_or_else(|e| panic!("{at}: {e:?}"));
    assert!(bound <= AIM, "{at}: bound {bound} past the aim {AIM}");
    let (lo, hi) = (window.min(), window.max());
    for i in 0..=8 {
        for j in 0..=8 {
            let uv = Point2::new(
                lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
            );
            let want = s.point(uv);
            let [x, y, z] = net.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
            let got = Point3::new(x, y, z);
            let size = 1.0 + want.to_vec().length();
            let gap = got.distance(want);
            assert!(
                gap <= bound + 64.0 * f64::EPSILON * size,
                "{at}: gap {gap} past the bound {bound} at {uv:?}"
            );
        }
    }
    bound
}

/// A tilted line swept up a line and round a quarter bend (the path's joint at `u = 10`),
/// twisted and scaled.
fn path_sweep() -> Procedural {
    let p = Point3::new;
    let pieces = [
        Piece::Line {
            from: p(0.0, 0.0, 0.0),
            to: p(0.0, 10.0, 0.0),
        },
        Piece::Arc {
            centre: p(5.0, 10.0, 0.0),
            axis: Vec3::new(0.0, 0.0, -1.0).normalized().unwrap(),
            start: p(0.0, 10.0, 0.0),
            angle: PI / 2.0,
        },
    ];
    let path = Path::new(&pieces, res()).unwrap();
    let m = PathMotion::new(path, 0.3, 1.5, res()).unwrap();
    let g = Curve::Line(Line::new(p(-1.0, 0.0, -1.0), Vec3::new(2.0, 0.0, 2.0)).unwrap());
    Procedural::new(Sweep::new(&g, Extent1d::new(0.0, 1.0).unwrap(), m).unwrap()).unwrap()
}

/// The pitch-1 screw about `z` over two turns of a tilted line off the axis.
fn screw_sweep() -> Procedural {
    let m = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        1.0,
        Extent1d::new(0.0, 4.0 * PI).unwrap(),
        None,
        res(),
    )
    .unwrap();
    let g = Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.5)).unwrap());
    Procedural::new(Sweep::new(&g, Extent1d::new(0.0, 1.0).unwrap(), m).unwrap()).unwrap()
}

/// A bicubic patch over `[0, 1]^2` with a knot at `u = 1/2`, bulging in `z`.
fn bumpy() -> Surface {
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..5_u32 {
        for j in 0..4_u32 {
            let (x, y) = (f64::from(i) * 2.5, f64::from(j) * 10.0 / 3.0);
            let z = if (i + j) % 2 == 0 { 1.5 } else { -0.5 } + 0.2 * f64::from(i);
            pts.push([x, y, z]);
        }
    }
    let n = NurbsSurface::new(ku, kv, Net::new(5, 4, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

fn offset() -> Procedural {
    let o = Offset::new(
        bumpy(),
        Length::from_mm(0.75),
        boxed(0.0, 0.0, 1.0, 1.0),
        1e-3,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Procedural::new(o).unwrap()
}

fn in_volume() -> Procedural {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let map = VolumeMap::Twist(Twist::new(f, Length::from_mm(40.0)).unwrap());
    let v = InVolume::new(
        bumpy(),
        map,
        boxed(0.0, 0.0, 1.0, 1.0),
        1e-3,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Procedural::new(v).unwrap()
}

#[test]
fn a_path_sweep_is_fitted_over_a_window_across_its_joint() {
    let s = path_sweep();
    assert!(matches!(s.definition(), Definition::Sweep(_)));
    fits(&s, boxed(9.0, 0.2, 11.0, 0.6), "across the joint");
    fits(&s, boxed(2.0, 0.0, 3.0, 1.0), "on the line");
    let (r, _) = s.reversed(ParamAxis::U);
    fits(
        &r,
        boxed(-11.0, 0.2, -9.0, 0.6),
        "reversed, across the joint",
    );
}

#[test]
fn a_screw_sweep_is_fitted_over_a_window_across_its_stations() {
    let s = screw_sweep();
    let Definition::Sweep(_) = s.definition() else {
        panic!("a screw sweep")
    };
    // two whole spans and more, so stations lie inside
    fits(&s, boxed(1.0, 0.1, 3.0, 0.9), "across stations");
    let (r, _) = s.reversed(ParamAxis::V);
    fits(&r, boxed(1.0, -0.9, 3.0, -0.1), "reversed in v");
}

#[test]
fn an_offset_is_fitted_over_a_window_across_its_base_knot() {
    let s = offset();
    assert!(matches!(s.definition(), Definition::Offset(_)));
    fits(&s, boxed(0.46, 0.3, 0.54, 0.38), "across the knot");
    let (r, _) = s.reversed(ParamAxis::U);
    fits(
        &r,
        boxed(-0.54, 0.3, -0.46, 0.38),
        "reversed, across the knot",
    );
}

#[test]
fn an_in_volume_surface_is_fitted_over_a_window_across_its_base_knot() {
    let s = in_volume();
    assert!(matches!(s.definition(), Definition::InVolume(_)));
    fits(&s, boxed(0.46, 0.3, 0.54, 0.38), "across the knot");
    let (r, _) = s.reversed(ParamAxis::U);
    fits(
        &r,
        boxed(-0.54, 0.3, -0.46, 0.38),
        "reversed, across the knot",
    );
}

#[test]
fn a_window_past_the_net_is_refused() {
    let s = offset();
    assert!(matches!(
        s.fit_over(&boxed(0.8, 0.3, 1.2, 0.5), AIM),
        Err(SurfaceError::OutsideDomain {
            axis: ParamAxis::U,
            ..
        })
    ));
}

/// Row `PF2526`: a sweep's window image holds the definition's second derivatives too (a
/// corner patch's twists read them, scx-blend `algebra::twists`, within `1e-8` of the
/// corner's size): of degree five along the motion, the image's `S_uu`, `S_uv` and `S_vv` on
/// a 5 x 5 grid of the window are within `1e-8` of the size `1 + |S|` of the definition's
/// (the definition's own jet, [`Procedural::jet`]). A cubic image within the same aim was off
/// the definition's `S_uu` by up to `6.6e-6` on the twisted sweep of the row.
#[test]
fn a_sweeps_window_image_holds_its_second_derivatives() {
    let s = path_sweep();
    for (window, at) in [
        (boxed(2.0, 0.2, 2.4, 0.6), "on the line"),
        (boxed(12.0, 0.2, 12.4, 0.6), "on the bend"),
    ] {
        fits(&s, window, at);
        let (net, _) = s.fit_over(&window, AIM).unwrap();
        let image = Surface::Nurbs(Arc::new(net));
        let (lo, hi) = (window.min(), window.max());
        let mut worst: f64 = 0.0;
        for i in 0..=4 {
            for j in 0..=4 {
                let uv = Point2::new(
                    lo.x + (hi.x - lo.x) * f64::from(i) / 4.0,
                    lo.y + (hi.y - lo.y) * f64::from(j) / 4.0,
                );
                let want = s.jet::<2>(uv, [Approach::Above; 2]);
                let got = image.jet::<2>(uv, [Approach::Above; 2]);
                let size = 1.0 + want.get(0, 0).unwrap().length();
                for (a, b) in [(2, 0), (1, 1), (0, 2)] {
                    let d = (want.get(a, b).unwrap() - got.get(a, b).unwrap()).length() / size;
                    worst = worst.max(d);
                }
            }
        }
        eprintln!("{at}: second derivatives within {worst:e} of the size");
        assert!(
            worst <= 1e-8,
            "{at}: second derivatives off by {worst:e} of the size"
        );
    }
}
