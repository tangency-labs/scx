// Written for solidcorex. Apache-2.0.
//! Truth tests for the exact pcurve of a NURBS surface's iso curve on that surface (row ST1):
//! the pin's `DropIsoCurve` with its exact ends. A curve that is the surface's iso curve at
//! `u = f` (or `v = f`) has the pcurve `t -> (f, t)` (or `(t, f)`): the expected lines are
//! the iso's own parameter, and every lift is checked against the surface evaluated at that
//! closed form. None is read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{PcurveError, Surface, pcurve_of};

fn res() -> Resolution {
    Resolution::default()
}

/// A clamped knot vector of degree `d` for `n` points, its inner knots uneven.
fn knots(d: usize, n: usize) -> KnotVector {
    let mut v = vec![0.0; d + 1];
    let inner = n - d - 1;
    for i in 1..=inner {
        let x = i as f64 / (inner + 1) as f64;
        v.push(x * x * 0.4 + x * 0.6);
    }
    v.extend(vec![1.0; d + 1]);
    KnotVector::new(d, v).unwrap()
}

/// A bicubic over `[0, 1]^2` with a curved net, polynomial, or rational with uneven weights.
fn surface(rational: bool) -> NurbsSurface<3> {
    let (rows, cols) = (5, 6);
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for i in 0..rows {
        for j in 0..cols {
            let (x, y) = (i as f64 * 2.0, j as f64 * 1.5);
            pts.push([
                x,
                y + 0.3 * x.sin(),
                0.4 * (x * 0.7).cos() * (y * 0.9).sin(),
            ]);
            w.push(1.0 + 0.25 * ((i + 2 * j) % 3) as f64);
        }
    }
    let weights = rational.then(|| Net::new(rows, cols, w).unwrap());
    NurbsSurface::new(
        knots(3, rows),
        knots(3, cols),
        Net::new(rows, cols, pts).unwrap(),
        weights,
    )
    .unwrap()
}

/// The pcurve of `curve` on `s` over `over` is the line `t -> (f, t)` (`ParamAxis::U`) or
/// `(t, f)`, `f` within `df`; it lifts onto the curve at every sampled `t`.
fn is_iso_line(
    s: &NurbsSurface<3>,
    curve: NurbsCurve<3>,
    over: Extent1d,
    axis: ParamAxis,
    f: f64,
    df: f64,
) {
    let surf = Surface::Nurbs(Arc::new(s.clone()));
    let c = Curve::Nurbs(Arc::new(curve));
    let pc = pcurve_of(&c, &surf, over, res()).unwrap();
    let Curve2::Line(_) = &pc else {
        panic!("not a line: {pc:?}")
    };
    for k in 0..=40 {
        let t = over.min() + (over.max() - over.min()) * (k as f64 / 40.0);
        let uv = pc.point(t);
        let want = match axis {
            ParamAxis::U => Point2::new(f, t),
            ParamAxis::V => Point2::new(t, f),
        };
        assert!(
            (uv.x - want.x).abs() <= df && (uv.y - want.y).abs() <= 1e-15,
            "{uv:?} against {want:?}"
        );
        let gap = (surf.point(uv) - c.point(t)).length();
        assert!(gap <= 1e-9, "lifts {gap} off at {t}");
    }
}

#[test]
fn a_side_row_is_the_exact_line_on_its_side() {
    for rational in [false, true] {
        let s = surface(rational);
        for (axis, f) in [
            (ParamAxis::U, 0.0),
            (ParamAxis::U, 1.0),
            (ParamAxis::V, 0.0),
            (ParamAxis::V, 1.0),
        ] {
            let iso = s.iso(axis, f).unwrap();
            // The whole row, and a piece of it (a split edge keeps the iso's parameter).
            for over in [
                Extent1d::new(0.0, 1.0).unwrap(),
                Extent1d::new(0.2, 0.65).unwrap(),
            ] {
                is_iso_line(&s, iso.clone(), over, axis, f, 0.0);
            }
        }
    }
}

#[test]
fn an_inner_iso_is_the_line_at_its_parameter() {
    // Not a knot: the iso is found from the start's nearest point, its `f` within the
    // inversion's gap of the parameter it was made at.
    for rational in [false, true] {
        let s = surface(rational);
        for (axis, f) in [(ParamAxis::U, 0.37), (ParamAxis::V, 0.61)] {
            let iso = s.iso(axis, f).unwrap();
            is_iso_line(&s, iso, Extent1d::new(0.1, 0.9).unwrap(), axis, f, 1e-7);
        }
    }
}

#[test]
fn a_row_of_other_knots_on_the_same_parameter_is_the_line() {
    // The side row raised a degree and given a knot: the same curve at the same parameter
    // in another basis, as a neighbour's row is.
    let s = surface(false);
    let iso = s.iso(ParamAxis::V, 1.0).unwrap();
    let other = iso.elevate(1).unwrap().insert_knot(0.5, 1).unwrap();
    assert_ne!(other.knots(), iso.knots());
    is_iso_line(
        &s,
        other,
        Extent1d::new(0.0, 1.0).unwrap(),
        ParamAxis::V,
        1.0,
        0.0,
    );
}

#[test]
fn a_curve_off_every_iso_has_no_closed_form() {
    let s = surface(false);
    let surf = Surface::Nurbs(Arc::new(s.clone()));
    // A diagonal of the surface, sampled into a cubic: on the surface but on no iso.
    let pts: Vec<[f64; 3]> = (0..6)
        .map(|k| {
            let t = k as f64 / 5.0;
            surf.point(Point2::new(t, t)).to_array()
        })
        .collect();
    let diag = NurbsCurve::new(knots(3, 6), pts, None).unwrap();
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(diag)),
        &surf,
        Extent1d::new(0.0, 1.0).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
    // The side row moved off the surface by ten times the tolerance is not it either.
    let iso = s.iso(ParamAxis::U, 0.0).unwrap();
    let moved: Vec<[f64; 3]> = iso
        .points()
        .iter()
        .map(|p| [p[0], p[1], p[2] + 1e-5])
        .collect();
    let off = NurbsCurve::new(iso.knot_vector().clone(), moved, None).unwrap();
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(off)),
        &surf,
        Extent1d::new(0.0, 1.0).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
}

/// The net with its last row along u moved onto its first, plus `off` in z.
fn closed_along_u(off: f64) -> NurbsSurface<3> {
    let s = surface(false);
    let (rows, cols) = (5, 6);
    let mut pts: Vec<[f64; 3]> = s.points().points().to_vec();
    for j in 0..cols {
        let [x, y, z] = pts[j];
        pts[(rows - 1) * cols + j] = [x, y, z + off];
    }
    s.with_points(Net::new(rows, cols, pts).unwrap()).unwrap()
}

#[test]
fn a_seam_row_on_both_sides_is_the_line_at_the_start_of_a_closed_net() {
    // The net closed along u (its last row its first), with no period: the row is the iso at
    // u = 0 and at u = 1, one curve on the surface. The line at u = 0 is given, and which copy a
    // use takes is the face loop's to decide (the pcurve writer, PF2718), as on a net with its
    // period.
    let closed = closed_along_u(0.0);
    assert!(closed.closes(ParamAxis::U) && closed.period(ParamAxis::U).is_none());
    let seam = closed.iso(ParamAxis::U, 0.0).unwrap();
    is_iso_line(
        &closed,
        seam,
        Extent1d::new(0.0, 1.0).unwrap(),
        ParamAxis::U,
        0.0,
        0.0,
    );
    // Rows within the tolerance of each other but apart by more than the rounding are not
    // proved one curve: which side the curve is on is left to the fit.
    let near = closed_along_u(1e-7);
    assert!(!near.closes(ParamAxis::U));
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(near.iso(ParamAxis::U, 0.0).unwrap())),
        &Surface::Nurbs(Arc::new(near.clone())),
        Extent1d::new(0.0, 1.0).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
    // Its other rows keep their lines.
    let side = closed.iso(ParamAxis::V, 1.0).unwrap();
    is_iso_line(
        &closed,
        side,
        Extent1d::new(0.0, 1.0).unwrap(),
        ParamAxis::V,
        1.0,
        0.0,
    );
}

/// The part of `c` over `[a, b]` as its own curve, on the domain `[a, b]`.
fn part(c: &NurbsCurve<3>, a: f64, b: f64) -> NurbsCurve<3> {
    let part = c.trimmed(Extent1d::new(a, b).unwrap()).unwrap();
    assert_eq!(part.domain(), Extent1d::new(a, b).unwrap());
    part
}

/// The rows the part tests take: two sides and an inner iso, its `f` within the inversion's
/// gap, and the parts of `[0, 1]`: at either end and in the middle.
const ROWS: [(ParamAxis, f64, f64); 3] = [
    (ParamAxis::U, 0.0, 0.0),
    (ParamAxis::V, 1.0, 0.0),
    (ParamAxis::U, 0.37, 1e-7),
];
const PARTS: [(f64, f64); 3] = [(0.0, 0.4), (0.2, 0.65), (0.6, 1.0)];

#[test]
fn a_curve_on_a_part_of_the_isos_domain_is_the_line() {
    // A split of a side row, or of an inner iso, keeps the parameter but not the domain.
    for rational in [false, true] {
        let s = surface(rational);
        for (axis, f, df) in ROWS {
            for (a, b) in PARTS {
                let piece = part(&s.iso(axis, f).unwrap(), a, b);
                for (a, b) in [(a, b), (a + 0.05, b - 0.1)] {
                    let over = Extent1d::new(a, b).unwrap();
                    is_iso_line(&s, piece.clone(), over, axis, f, df);
                }
            }
        }
    }
}

#[test]
fn a_reversed_iso_whole_or_in_part_is_the_line_run_backwards() {
    // `C(-t)` of the iso `C`: its pcurve is `t -> (f, -t)` or `(-t, f)`.
    for rational in [false, true] {
        let s = surface(rational);
        let surf = Surface::Nurbs(Arc::new(s.clone()));
        for (axis, f, df) in ROWS {
            for (a, b) in [(0.0, 1.0), PARTS[0], PARTS[1], PARTS[2]] {
                let back = part(&s.iso(axis, f).unwrap(), a, b).reversed();
                let c = Curve::Nurbs(Arc::new(back));
                let over = Extent1d::new(-b, -a).unwrap();
                let pc = pcurve_of(&c, &surf, over, res()).unwrap();
                assert!(matches!(pc, Curve2::Line(_)), "{pc:?}");
                for k in 0..=40 {
                    let t = -b + (b - a) * (k as f64 / 40.0);
                    let uv = pc.point(t);
                    let (fixed, moving) = match axis {
                        ParamAxis::U => (uv.x, uv.y),
                        ParamAxis::V => (uv.y, uv.x),
                    };
                    assert!((fixed - f).abs() <= df && (moving + t).abs() <= 1e-15);
                    let gap = (surf.point(uv) - c.point(t)).length();
                    assert!(gap <= 1e-9, "lifts {gap} off at {t}");
                }
            }
        }
    }
}

#[test]
fn a_part_off_the_iso_by_more_than_the_allowance_is_not_the_line() {
    // Lifted whole, so its distance from the iso is the lift at every parameter: under the
    // allowance it is the line, past it it is not, nor where one inner point alone is moved
    // (its ends stay on the iso).
    let s = surface(false);
    let surf = Surface::Nurbs(Arc::new(s.clone()));
    let allowed = res().approx().mm();
    for (a, b) in PARTS {
        let piece = part(&s.iso(ParamAxis::U, 0.0).unwrap(), a, b);
        let over = Extent1d::new(a, b).unwrap();
        let moved = |by: f64, all: bool| {
            let last = piece.points().len() - 1;
            let pts = piece.points().iter().enumerate().map(|(i, p)| {
                let d = if all || i == last / 2 { by } else { 0.0 };
                [p[0], p[1], p[2] + d]
            });
            let c = NurbsCurve::new(piece.knot_vector().clone(), pts.collect(), None).unwrap();
            pcurve_of(&Curve::Nurbs(Arc::new(c)), &surf, over, res())
        };
        assert!(matches!(moved(0.9 * allowed, true), Ok(Curve2::Line(_))));
        for r in [moved(1.1 * allowed, true), moved(10.0 * allowed, false)] {
            assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
        }
    }
}

#[test]
fn an_arc_of_a_tubes_section_is_the_line() {
    // A rational quadratic quarter on `[0, 1/4]`: the first span of the section of a tube of
    // radius 5, 7, 6 along z, whose section is on `[0, 1]`.
    let w = FRAC_1_SQRT_2;
    let ring = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (r, z) in [(5.0, 0.0), (7.0, 4.0), (6.0, 9.0)] {
        for (k, [x, y]) in ring.iter().enumerate() {
            points.push([r * x, r * y, z]);
            weights.push(if k % 2 == 1 { w } else { 1.0 });
        }
    }
    let quarters = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let tube = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, quarters).unwrap(),
        Net::new(3, 9, points).unwrap(),
        Some(Net::new(3, 9, weights).unwrap()),
    )
    .unwrap();
    let arc = |r: f64| {
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.25]).unwrap(),
            vec![[r, 0.0, 9.0], [r, r, 9.0], [0.0, r, 9.0]],
            Some(vec![1.0, w, 1.0]),
        )
        .unwrap()
    };
    let over = Extent1d::new(0.0, 0.25).unwrap();
    is_iso_line(&tube, arc(6.0), over, ParamAxis::U, 1.0, 0.0);
    // An arc of ten tolerances more radius is no iso of the tube.
    let off = Curve::Nurbs(Arc::new(arc(6.0 + 1e-5)));
    let r = pcurve_of(&off, &Surface::from(tube), over, res());
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
}

/// The pin's #18325 surface: control point `(0.01 i, 0.01 j, z[i][j])`, row 0 collapsed to the
/// point `(0, 0)` in x and y, biquadratic on interior knots `0.1116` and `0.4809`.
fn collapsed_row() -> NurbsSurface<3> {
    let z = [
        [
            -0.018312366950226835,
            0.01071154283020613,
            0.0025677038194224047,
            -0.012671751225806162,
        ],
        [
            0.007209397218335374,
            -0.0012793880455714746,
            0.01683268638338247,
            0.0070781513750238605,
        ],
        [
            0.003377609487654132,
            0.002398042956638,
            -0.00011398683205153581,
            -0.0052018205137808506,
        ],
        [
            -0.0036062392242838114,
            -0.016842755072325893,
            -0.012347925951995312,
            -0.013455795300022402,
        ],
    ];
    let mut pts = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            let (x, y) = if i == 0 {
                (0.0, 0.0)
            } else {
                (0.01 * i as f64, 0.01 * j as f64)
            };
            pts.push([x, y, h]);
        }
    }
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.1116114584111405, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.48093325471811293, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 4, pts).unwrap(), None).unwrap()
}

#[test]
fn a_side_of_a_restricted_box_on_a_collapsed_patch_is_the_line() {
    // The pin's `issue_18325_iso_drop_exact_ends.rs`: each side of the box
    // `[0.1, 0.8] x [0.2, 0.9]` of the patch, as its own curve on the box's own range, and
    // a shorter range of it.
    let n = collapsed_row();
    for (axis, f, (a, b)) in [
        (ParamAxis::U, 0.1, (0.2, 0.9)),
        (ParamAxis::U, 0.8, (0.2, 0.9)),
        (ParamAxis::V, 0.2, (0.1, 0.8)),
        (ParamAxis::V, 0.9, (0.1, 0.8)),
    ] {
        let side = part(&n.iso(axis, f).unwrap(), a, b);
        for over in [(a, b), (a + 0.1, b - 1e-9)] {
            let over = Extent1d::new(over.0, over.1).unwrap();
            is_iso_line(&n, side.clone(), over, axis, f, 1e-6);
        }
    }
    // The same side on a moved domain is no iso, parameter for parameter.
    let side = n.iso(ParamAxis::U, 0.1).unwrap();
    let knots = side.knot_vector();
    let moved: Vec<f64> = knots.knots().iter().map(|k| k + 0.05).collect();
    let moved = NurbsCurve::new(
        KnotVector::new(knots.degree(), moved).unwrap(),
        side.points().to_vec(),
        None,
    )
    .unwrap();
    let r = pcurve_of(
        &Curve::Nurbs(Arc::new(moved)),
        &Surface::from(n),
        Extent1d::new(0.2, 0.9).unwrap(),
        res(),
    );
    assert!(matches!(r, Err(PcurveError::NoClosedForm { .. })), "{r:?}");
}

/// A circle that is the iso curve of a quarter of a NURBS cylinder through the given point has the iso line for
/// its pcurve (`pcurve_through`, row PF896); one a little off the surface, a point off the
/// circle's iso and the analytic cylinder itself give none.
#[test]
fn a_circle_through_a_point_is_its_iso_line() {
    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, pcurve_through};

    let (o, z, x) = (
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, 0.4, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let r = 2.0;
    let k = Cylinder::new(
        Frame::new(o, z, x).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let dom =
        scx_num::extent2d::Extent2d::from_bounds(0.0, -1.0, std::f64::consts::PI, 4.0).unwrap();
    let nurbs = Surface::Nurbs(Arc::new(k.to_nurbs(&dom).unwrap()));
    let h = 1.25;
    let f = k.frame();
    let circle = |radius: f64| {
        let c = f.origin() + *f.z() * h;
        Curve::Circle(
            Circle::new(
                Frame::new(c, *f.z(), *f.x()).unwrap(),
                Length::from_mm(radius),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let over = Extent1d::new(0.2, 1.3).unwrap();
    let at = Point2::new(1.5, h);
    let good = circle(r);
    let pc = pcurve_through(&good, &nurbs, at, over, res()).unwrap();
    for i in 0..=20 {
        let t = over.min() + over.length() * f64::from(i) / 20.0;
        let uv = pc.point(t);
        assert!((uv.y - h).abs() < 1e-12, "{t} {uv:?}");
        let gap = (nurbs.point(uv) - good.point(t)).length();
        assert!(gap < 1e-12, "{t} {gap}");
    }
    assert!(pcurve_through(&circle(r + 1e-4), &nurbs, at, over, res()).is_none());
    assert!(pcurve_through(&good, &nurbs, Point2::new(1.5, h + 0.5), over, res()).is_none());
    assert!(pcurve_through(&good, &Surface::Cylinder(k), at, over, res()).is_none());
}

/// The same on a NURBS cylinder over a box a little past a quarter at each side, so the iso
/// runs over three spans (a sliver, the quarter, a sliver; row PF995): the circle on the
/// quarter's span has that span's iso line for its pcurve, and one whose interval runs past
/// the span's arc has none.
#[test]
fn a_circle_on_one_span_of_several_is_its_iso_line() {
    use core::f64::consts::{FRAC_PI_2, PI};
    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, pcurve_through};

    let r = 2.0;
    let k = Cylinder::new(
        Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    // u is the arc length: the second quarter is [pi, 2 pi] at r = 2
    let (lo, hi) = (PI - 2e-3, 2.0 * PI + 5e-3);
    let dom = scx_num::extent2d::Extent2d::from_bounds(lo, -1.0, hi, 4.0).unwrap();
    let image = k.to_nurbs(&dom).unwrap();
    assert_eq!(image.knot_vector(ParamAxis::U).span_count(), 3);
    let nurbs = Surface::Nurbs(Arc::new(image));
    let h = 1.25;
    let f = k.frame();
    let good = Curve::Circle(
        Circle::new(
            Frame::new(f.origin() + *f.z() * h, *f.z(), *f.x()).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let at = Point2::new(1.5 * PI, h);
    let over = Extent1d::new(FRAC_PI_2 + 0.1, PI - 0.1).unwrap();
    let pc = pcurve_through(&good, &nurbs, at, over, res()).unwrap();
    for i in 0..=20 {
        let t = over.min() + over.length() * f64::from(i) / 20.0;
        let uv = pc.point(t);
        assert!((uv.y - h).abs() < 1e-12, "{t} {uv:?}");
        let gap = (nurbs.point(uv) - good.point(t)).length();
        assert!(gap < 1e-12, "{t} {gap}");
    }
    // past the quarter's arc into a sliver's: no one span holds it
    let past = Extent1d::new(FRAC_PI_2 - 1e-3, PI - 0.1).unwrap();
    assert!(pcurve_through(&good, &nurbs, at, past, res()).is_none());
}

/// PF1794: the parabola sheet `z = x^2 / 20` over `0 <= x, y <= 10` (cubic in `u in [0, 1]`,
/// linear in `v in [0, 10]`), its side rows the lines `x = 0` and `x = 10` along `y` written
/// on `t in [0, 1]` (direction 10 long), forward and backward: each is the row at `u = 0` or
/// `1`, `v = 10 t` (or `10 - 10 t`), exactly; and a line at another pace inside, at
/// `x = 5` (`u = 1/2`).
#[test]
fn a_line_at_another_pace_along_a_straight_row_is_the_affine_line() {
    let pts = [
        [0.0, 0.0],
        [10.0 / 3.0, 0.0],
        [20.0 / 3.0, 5.0 / 3.0],
        [10.0, 5.0],
    ];
    let mut net = Vec::new();
    for [x, z] in pts {
        net.push([x, 0.0, z]);
        net.push([x, 10.0, z]);
    }
    let s = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
        Net::new(4, 2, net).unwrap(),
        None,
    )
    .unwrap();
    let surf = Surface::Nurbs(Arc::new(s));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for (x, u) in [(0.0, 0.0), (10.0, 1.0), (5.0, 0.5)] {
        let z = x * x / 20.0;
        for back in [false, true] {
            let (o, d) = if back {
                (Point3::new(x, 10.0, z), Vec3::new(0.0, -10.0, 0.0))
            } else {
                (Point3::new(x, 0.0, z), Vec3::new(0.0, 10.0, 0.0))
            };
            let c = Curve::Line(Line::new(o, d).unwrap());
            let pc = pcurve_of(&c, &surf, over, res()).unwrap();
            let Curve2::Line(_) = &pc else {
                panic!("not a line: {pc:?}")
            };
            for k in 0..=40 {
                let t = k as f64 / 40.0;
                let uv = pc.point(t);
                let v = if back { 10.0 - 10.0 * t } else { 10.0 * t };
                assert!(
                    (uv.x - u).abs() <= 1e-12 && (uv.y - v).abs() <= 1e-12,
                    "x {x} back {back}: {uv:?} at {t}"
                );
                let gap = (surf.point(uv) - c.point(t)).length();
                assert!(gap <= 1e-9, "lifts {gap} off at {t}");
            }
        }
    }
}
