// Written for solidcorex. Apache-2.0.
//! The one-sided gap of a surface's cell from another surface (row `PF6250`,
//! [`sheet_surface_gap`]) against closed-form truths: a plane strip off a cylinder's tangent
//! line, a torus against the revolution of its own circle, NURBS patches against analytic
//! kinds, a region narrower than the cell, the budget and the stop flag.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    CellPlace, Cylinder, GapError, Plane, Procedural, Region, Revolution, SheetGap, Short, Surface,
    Torus, WholeCell, sheet_surface_gap,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cell(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn gap(from: &Surface, c: Extent2d, to: &Surface, allowance: f64) -> Result<SheetGap, GapError> {
    sheet_surface_gap(
        from,
        c,
        &mut WholeCell,
        to,
        allowance,
        &mut Budget::new(1 << 22),
        &Stop::new(),
    )
}

/// `Within` with a bound at least `truth` (less a rounding) and at most `allowance`.
fn within(r: Result<SheetGap, GapError>, truth: f64, allowance: f64) -> f64 {
    let Ok(SheetGap::Within { bound }) = r else {
        panic!("not within: {r:?}");
    };
    assert!(bound <= allowance, "{bound} past {allowance}");
    assert!(
        bound >= truth - 1e-12 * (1.0 + truth),
        "{bound} under the truth {truth}"
    );
    bound
}

/// `Exceeds` with a witness above `allowance` and at most `truth`.
fn exceeds(r: Result<SheetGap, GapError>, truth: f64, allowance: f64) -> Point2 {
    let Ok(SheetGap::Exceeds { uv, lower, .. }) = r else {
        panic!("not exceeding: {r:?}");
    };
    assert!(lower > allowance, "{lower} not past {allowance}");
    assert!(
        lower <= truth + 1e-12 * (1.0 + truth),
        "{lower} past the truth {truth}"
    );
    uv
}

/// A cylinder of radius `r` about the x axis.
fn cylinder_x(r: f64) -> Surface {
    let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    Cylinder::new(f, mm(r), Sense::Forward).unwrap().into()
}

/// The plane `z = h`, `u` along x and `v` along y.
fn plane_z(h: f64) -> Surface {
    Plane::new(Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap()).into()
}

/// The plane's points `(x, y, h)` for `x` in `[0, 10]`, `|y| <= w`, as a cell of its uv
/// (its `u` along x, `v` along y, through its origin `(0, 0, h)`).
fn strip(w: f64) -> Extent2d {
    cell(0.0, -w, 10.0, w)
}

/// The slot tangent to a bore that 0.60.2 saved (the peer's `PF6091` case): a plane strip
/// `0.00013` wide each side of a radius-4 cylinder's tangent line lies within `4 - sqrt(16 -
/// 0.00013^2)`, about 2.1e-9, of it, and the plane `d` higher within that plus `d`.
#[test]
fn a_plane_strip_on_a_cylinder_tangent_line_is_within_its_sag() {
    let (r, w) = (4.0_f64, 0.00013_f64);
    for d in [0.0, 1e-8, 1e-4] {
        let truth = (w * w + (r + d) * (r + d)).sqrt() - r;
        let b = within(
            gap(&plane_z(r + d), strip(w), &cylinder_x(r), 1e-7 + d),
            truth,
            1e-7 + d,
        );
        assert!(b <= truth + 1e-9, "d {d}: bound {b} for {truth}");
    }
}

/// The same strip `0.5` wide: its edge is `sqrt(16.25) - 4`, about 0.0312, off; a
/// tolerance under that has a witness, one over it a bound.
#[test]
fn a_wide_plane_strip_on_a_cylinder_has_a_witness_past_its_sag() {
    let (r, w) = (4.0_f64, 0.5_f64);
    let truth = (w * w + r * r).sqrt() - r;
    let uv = exceeds(
        gap(&plane_z(r), strip(w), &cylinder_x(r), 0.03),
        truth,
        0.03,
    );
    assert!(
        uv.y.abs() > 0.48,
        "the witness {uv:?} is not by the strip's edge"
    );
    within(
        gap(&plane_z(r), strip(w), &cylinder_x(r), 0.032),
        truth,
        0.032,
    );
}

/// The other way: the cylinder's strip under the tangent plane, its angle cell the strip's
/// `|y| <= 0.00013`, within the same sag of the plane.
#[test]
fn a_cylinder_strip_under_its_tangent_plane_is_within_its_sag() {
    let (r, w) = (4.0_f64, 0.00013_f64);
    let cyl = cylinder_x(r);
    let Surface::Cylinder(c) = &cyl else {
        unreachable!()
    };
    // The strip's angles from the cylinder's own inversion of its two edges.
    let foot = |y: f64| {
        c.invert(Point3::new(0.0, y, (r * r - y * y).sqrt()), None)
            .foot()
            .at
    };
    let (a, b) = (foot(-w), foot(w));
    let (u0, u1) = (a.x.min(b.x), a.x.max(b.x));
    let truth = r - (r * r - w * w).sqrt();
    within(
        gap(&cyl, cell(u0, 0.0, u1, 10.0), &plane_z(r), 1e-7),
        truth,
        1e-7,
    );
}

/// A region narrower than the cell: the plane's cell is `|y| <= 1`, its region the strip
/// `|y| <= 0.00013`; a cell past the strip is dropped, one across its edge bounded whole.
struct Band(f64);

impl Region for Band {
    fn cell(&mut self, c: Extent2d) -> CellPlace {
        let (lo, hi) = (c.min().y, c.max().y);
        if hi < -self.0 || lo > self.0 {
            CellPlace::Outside
        } else if -self.0 < lo && hi < self.0 {
            CellPlace::Inside
        } else {
            CellPlace::Across
        }
    }
    fn point(&mut self, p: Point2) -> CellPlace {
        if p.y.abs() < self.0 {
            CellPlace::Inside
        } else if p.y.abs() > self.0 {
            CellPlace::Outside
        } else {
            CellPlace::Across
        }
    }
}

#[test]
fn a_region_inside_the_cell_bounds_only_its_points() {
    let (r, w) = (4.0_f64, 0.00013_f64);
    let truth = (w * w + r * r).sqrt() - r;
    let r = sheet_surface_gap(
        &plane_z(r),
        strip(1.0),
        &mut Band(w),
        &cylinder_x(r),
        1e-7,
        &mut Budget::new(1 << 22),
        &Stop::new(),
    );
    within(r, truth, 1e-7);
    // The whole cell reaches `sqrt(17) - 4`.
    let whole = 17.0_f64.sqrt() - 4.0;
    exceeds(
        gap(&plane_z(4.0), strip(1.0), &cylinder_x(4.0), 1e-7),
        whole,
        1e-7,
    );
}

/// A full circle of radius `minor` about `(major, 0, 0)` in the xz plane, four rational
/// quadratic arcs, as a NURBS curve.
fn circle_xz(major: f64, minor: f64) -> Curve {
    let (c, r, w) = (major, minor, FRAC_1_SQRT_2);
    let pts = vec![
        [c + r, 0.0, 0.0],
        [c + r, 0.0, r],
        [c, 0.0, r],
        [c - r, 0.0, r],
        [c - r, 0.0, 0.0],
        [c - r, 0.0, -r],
        [c, 0.0, -r],
        [c + r, 0.0, -r],
        [c + r, 0.0, 0.0],
    ];
    let k = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let wt = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let n = NurbsCurve::new(KnotVector::new(2, k).unwrap(), pts, Some(wt)).unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// The revolution about z of [`circle_xz`], as an older SolidCraft saved a bend.
fn revolution(major: f64, minor: f64) -> Surface {
    let r = Revolution::new(
        &circle_xz(major, minor),
        Extent1d::new(0.0, 4.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn torus(major: f64, minor: f64) -> Surface {
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    Torus::new(f, mm(major), mm(minor), Sense::Forward)
        .unwrap()
        .into()
}

/// A surface's whole uv box: a period from its base, or its bounded range.
fn whole(s: &Surface) -> Extent2d {
    let one = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        other => panic!("{other:?}"),
    };
    let d = s.domain();
    let ((u0, u1), (v0, v1)) = (one(d.u), one(d.v));
    cell(u0, v0, u1, v1)
}

/// 0.64.0's surface of revolution against scx's torus of the same circle (the peer's
/// mirrored bend): each lies on the other to within rounding, both ways.
#[test]
fn a_torus_and_the_revolution_of_its_circle_lie_on_each_other() {
    let (rev, tor) = (revolution(10.0, 2.0), torus(10.0, 2.0));
    let tol = 1e-9;
    within(gap(&rev, whole(&rev), &tor, tol), 0.0, tol);
    within(gap(&tor, whole(&tor), &rev, tol), 0.0, tol);
    // A tube `0.01` thicker is `0.01` off everywhere, and found so.
    let fat = torus(10.0, 2.01);
    exceeds(gap(&rev, whole(&rev), &fat, 0.009), 0.01, 0.009);
    within(gap(&rev, whole(&rev), &fat, 0.0101), 0.01, 0.0101);
}

/// A bi-quadratic patch over `[0, 1]^2` in the plane `z = 0` with its middle control point
/// raised `h`: its top, at the middle, is `h / 4` high.
fn bump(h: f64) -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut p = Vec::new();
    for x in [0.0, 0.5, 1.0] {
        for y in [0.0, 0.5, 1.0] {
            let z = if x == 0.5 && y == 0.5 { h } else { 0.0 };
            p.push([x, y, z]);
        }
    }
    Surface::from(NurbsSurface::new(k(), k(), Net::new(3, 3, p).unwrap(), None).unwrap())
}

#[test]
fn a_nurbs_bump_on_a_plane_exceeds_under_its_height_and_is_bounded_over_it() {
    let (h, flat) = (0.04, plane_z(0.0));
    let unit = cell(0.0, 0.0, 1.0, 1.0);
    let uv = exceeds(gap(&bump(h), unit, &flat, h / 8.0), h / 4.0, h / 8.0);
    assert!(
        (uv.x - 0.5).abs() < 0.4 && (uv.y - 0.5).abs() < 0.4,
        "{uv:?}"
    );
    within(
        gap(&bump(h), unit, &flat, 1.01 * h / 4.0),
        h / 4.0,
        1.01 * h / 4.0,
    );
    // The flat patch is on the plane.
    within(gap(&bump(0.0), unit, &flat, 1e-12), 0.0, 1e-12);
}

/// A cylinder's exact NURBS form against the cylinder: on it to rounding; against one
/// `0.001` larger, `0.001` off. Both ways for the NURBS one: the NURBS form as `to` takes the
/// feet.
#[test]
fn a_nurbs_cylinder_against_analytic_cylinders() {
    let cyl = cylinder_x(4.0);
    let Surface::Cylinder(c) = &cyl else {
        unreachable!()
    };
    let ParamDomain::Periodic { period, base, .. } = cyl.domain().u else {
        unreachable!()
    };
    let over = cell(base, 0.0, base + period, 10.0);
    let n = Surface::from(c.to_nurbs(&over).unwrap());
    let on = whole(&n);
    within(gap(&n, on, &cyl, 1e-9), 0.0, 1e-9);
    within(gap(&n, on, &cylinder_x(4.001), 1.01e-3), 1e-3, 1.01e-3);
    exceeds(gap(&n, on, &cylinder_x(4.001), 0.99e-3), 1e-3, 0.99e-3);
    // The plane strip against the NURBS form, through the feet.
    let (r, w) = (4.0_f64, 0.00013_f64);
    let truth = (w * w + r * r).sqrt() - r;
    within(gap(&plane_z(r), strip(w), &n, 1e-7), truth, 1e-7);
    exceeds(
        gap(&plane_z(r + 0.01), strip(w), &n, 0.009),
        0.01 + truth,
        0.009,
    );
}

/// The budget and the stop flag end the search undecided with the bracket reached; a bad
/// allowance and a cell not finite are refused.
#[test]
fn budget_stop_and_bad_input() {
    let (p, c) = (plane_z(4.0), cylinder_x(4.0));
    let r = sheet_surface_gap(
        &p,
        strip(1.0),
        &mut WholeCell,
        &c,
        // `sqrt(17) - 4`, the gap itself: never decided.
        17.0_f64.sqrt() - 4.0,
        &mut Budget::new(200),
        &Stop::new(),
    );
    let Err(GapError::Undecided {
        reached,
        why: Short::Exhausted(_),
    }) = r
    else {
        panic!("{r:?}")
    };
    assert!(reached.lower() <= reached.upper());
    let stop = Stop::new();
    stop.set();
    let r = sheet_surface_gap(
        &p,
        strip(1.0),
        &mut WholeCell,
        &c,
        1e-7,
        &mut Budget::unlimited(),
        &stop,
    );
    assert!(
        matches!(
            r,
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            })
        ),
        "{r:?}"
    );
    assert!(matches!(
        gap(&p, strip(1.0), &c, -1.0),
        Err(GapError::BadAim { .. })
    ));
    assert!(matches!(
        gap(&p, strip(1.0), &c, f64::NAN),
        Err(GapError::BadAim { .. })
    ));
}

/// Degree-one NURBS: the `xy` polyline `pts` (clamped, a unit knot span per leg, `u` along
/// it) swept along z from `z` to `z + 1` (`v` up).
fn fence(pts: &[[f64; 2]], z: f64) -> Surface {
    let n = pts.len();
    let mut ku = vec![0.0];
    ku.extend((0..n).map(|k| k as f64));
    ku.push((n - 1) as f64);
    let ku = KnotVector::new(1, ku).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut p = Vec::new();
    for &[x, y] in pts {
        for h in [z, z + 1.0] {
            p.push([x, y, h]);
        }
    }
    Surface::from(NurbsSurface::new(ku, kv, Net::new(n, 2, p).unwrap(), None).unwrap())
}

/// Review 1221zzPL: a leg running from one lip of an open channel to the other is `0.00025`
/// off at its middle, far from the world origin too. The feet of its two ends lie on
/// different lips; a foot moved to the other end of the channel's `u` is not the same point
/// there, so the chord bound reads the corners' residuals at the feet as moved.
#[test]
fn a_leg_across_an_open_channel_is_found_off_far_from_the_origin() {
    let channel = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.0005], [0.0, 0.0005]];
    for z in [0.0, 1e6] {
        let leg = fence(&[[0.0, 0.0], [0.5, 0.0005]], z);
        exceeds(
            gap(&leg, cell(0.0, 0.0, 1.0, 1.0), &fence(&channel, z), 1e-5),
            0.00025,
            1e-5,
        );
    }
}
