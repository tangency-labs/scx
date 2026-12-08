// Written for solidcorex. Apache-2.0.
//! A NURBS face's point queries and pcurves on the cases that broke the pin's solver
//! (TP-surface-b E3), judged against truth:
//! - a point of a rational strip whose control net lies off the surface between knots (stacked
//!   straight runs joined by weighted turns, pin #1164) inverts to a foot at distance zero,
//!   wherever it is taken, with and without a warm start;
//! - a point of a biquadratic whose `u = 0` row collapses to a point (pin #18325) inverts with
//!   its own `uv` as a hint to a foot on it, at its own place;
//! - the iso-curve of that surface at a side of the face's box fits a pcurve whose image is
//!   within the aim of the edge, whose ends are the box's corner parameters, and the same
//!   edge reparameterised fits the same geometric ends at the shifted parameters.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{PcurveAim, Surface, spline_pcurve};

const ABOVE: [Approach; 2] = [Approach::Above; 2];

fn at(n: &NurbsSurface<3>, uv: Point2) -> Point3 {
    let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
    Point3::new(x, y, z)
}

/// The pin's #1164 strip: `runs` straight runs stacked 5 apart in z, joined end to end by
/// turns of weight 0.7; along a run the control points are 20 to 40 apart, staggered from one
/// run to the next, and the inner ones sit 1.5 above the run, so the net is off the surface
/// between knots. Quadratic in u, linear in v over `[0, 1]`.
fn stacked_runs(runs: usize) -> NurbsSurface<3> {
    let sag = 1.5;
    let mut path: Vec<(f64, f64, f64)> = Vec::new();
    for r in 0..runs {
        let z = 5.0 * r as f64;
        let xs: Vec<f64> = if r % 2 == 0 {
            vec![0.0, 40.0, 80.0, 120.0, 160.0]
        } else {
            vec![160.0, 140.0, 100.0, 60.0, 20.0, 0.0]
        };
        let n = xs.len();
        for (i, x) in xs.into_iter().enumerate() {
            let zz = if i > 0 && i + 1 < n { z + sag } else { z };
            path.push((x, zz, 1.0));
        }
        if r + 1 < runs {
            let xt = if r % 2 == 0 { 170.0 } else { -10.0 };
            path.push((xt, z + 2.5, 0.7));
        }
    }
    let n = path.len();
    let (mut pts, mut w) = (Vec::new(), Vec::new());
    for &(x, z, wt) in &path {
        for y in [0.0, 1.0] {
            pts.push([x, y, z]);
            w.push(wt);
        }
    }
    let spans = n - 2;
    let mut ku = vec![0.0; 3];
    ku.extend((1..spans).map(|i| i as f64));
    ku.extend(vec![spans as f64; 3]);
    let u = KnotVector::new(2, ku).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        u,
        v,
        Net::new(n, 2, pts).unwrap(),
        Some(Net::new(n, 2, w).unwrap()),
    )
    .unwrap()
}

#[test]
fn every_point_of_a_strip_with_its_net_off_the_surface_is_found_on_it() {
    let n = stacked_runs(4);
    let s = Surface::from(n.clone());
    let top = n.domain().max().x;
    let tol = 1e-6;
    let mut budget = Budget::unlimited();
    let mut check = |uv: Point2, near: Option<Point2>| {
        let target = at(&n, uv);
        let f = s
            .invert(target, near, None, &mut budget, &Stop::new())
            .unwrap()
            .into_foot();
        assert!(f.distance <= tol, "{uv:?}: the foot is {} away", f.distance);
        assert!((f.point - target).length() <= tol, "{uv:?} {f:?}");
        assert_eq!(
            f.point,
            at(&n, f.at),
            "{uv:?}: the foot is the surface's own point"
        );
        // The strip is a graph over its runs, so the foot's place is the point's own wherever
        // the runs are apart (5 in z); the places of a turn are within the tolerance.
        assert!((f.at.x - uv.x).abs() <= 1e-3, "{uv:?} {:?}", f.at);
        assert!((f.at.y - uv.y).abs() <= 1e-3, "{uv:?} {:?}", f.at);
    };
    // the point of the first run inside the second span, where the pin lost it
    // (`bug:spline-foot-lost-on-stacked-runs`)
    check(Point2::new(0.8395, 0.5), None);
    // every point along the strip, cold and warm-started at the wrong run
    for i in 0..400 {
        let u = top * (f64::from(i) + 0.5) / 400.0;
        check(Point2::new(u, 0.5), None);
        check(Point2::new(u, 0.5), Some(Point2::new(top - u, 0.5)));
    }
}

/// The pin's #18325 surface: control point `(0.01 i, 0.01 j, z[i][j])`, row 0 collapsed to the
/// point `(0, 0)` in x and y, biquadratic on interior knots `0.1116` and `0.4809`.
fn collapsed_row() -> NurbsSurface<3> {
    row_net(1.0, |_, _, z| [0.0, 0.0, z])
}

/// The #18325 net scaled by `scale`, row 0's points `row0(i, j, z)` (`i` is 0 there; not
/// scaled).
fn row_net(scale: f64, row0: impl Fn(usize, usize, f64) -> [f64; 3]) -> NurbsSurface<3> {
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
            pts.push(if i == 0 {
                row0(i, j, h)
            } else {
                [0.01 * i as f64, 0.01 * j as f64, h].map(|x| x * scale)
            });
        }
    }
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.1116114584111405, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.48093325471811293, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 4, pts).unwrap(), None).unwrap()
}

/// The face's box on the surface.
fn face_box() -> Extent2d {
    Extent2d::from_bounds(0.1, 0.2, 0.8, 0.9).unwrap()
}

#[test]
fn a_point_of_a_surface_with_a_collapsed_row_inverts_to_its_own_place_from_its_hint() {
    let n = collapsed_row();
    let s = Surface::from(n.clone());
    let b = face_box();
    let mut budget = Budget::unlimited();
    for i in 0..=10 {
        for j in 0..=10 {
            let uv = Point2::new(
                b.min().x + (b.max().x - b.min().x) * f64::from(i) / 10.0,
                b.min().y + (b.max().y - b.min().y) * f64::from(j) / 10.0,
            );
            let target = at(&n, uv);
            let f = s
                .invert(target, Some(uv), Some(&b), &mut budget, &Stop::new())
                .unwrap()
                .into_foot();
            assert!(f.distance <= 1e-12, "{uv:?}: {}", f.distance);
            assert!((f.at - uv).length() <= 1e-6, "{uv:?}: foot at {:?}", f.at);
        }
    }
}

fn resolution() -> Resolution {
    Resolution::new(Length::from_mm(2e-9)).unwrap()
}

/// The iso-curve `v -> S(f, v)` of the surface, as an edge curve whose parameter is `v + shift`.
fn iso_edge(n: &NurbsSurface<3>, f: f64, shift: f64) -> Curve {
    let c = n.iso(ParamAxis::U, f).unwrap();
    let knots: Vec<f64> = c.knots().iter().map(|k| k + shift).collect();
    let kv = KnotVector::new(c.degree(), knots).unwrap();
    let moved =
        NurbsCurve::<3>::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec)).unwrap();
    Curve::Nurbs(Arc::new(moved))
}

const AIM: f64 = 1e-7;

#[test]
fn an_iso_edge_of_a_face_fits_a_pcurve_between_its_exact_box_corners() {
    let n = collapsed_row();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let b = face_box();
    for f in [b.min().x, b.max().x] {
        let edge = iso_edge(&n, f, 0.0);
        // the whole side of the box, and a sub-interval of it
        for (t0, t1) in [(b.min().y, b.max().y), (b.min().y + 0.1, b.max().y - 1e-9)] {
            let over = Extent1d::new(t0, t1).unwrap();
            let fit = spline_pcurve(
                &edge,
                &s,
                over,
                PcurveAim::within(AIM),
                resolution(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(fit.bound <= AIM, "{}", fit.bound);
            let pc = fit.curve();
            for (t, want) in [(t0, Point2::new(f, t0)), (t1, Point2::new(f, t1))] {
                let got = pc.point(t);
                assert!((got - want).length() <= 1e-6, "side {f} at {t}: {got:?}");
            }
            // the image is the edge, at the same parameter, all along
            for i in 0..=200 {
                let t = t0 + (t1 - t0) * f64::from(i) / 200.0;
                let d = (s.point(pc.point(t)) - edge.point(t)).length();
                assert!(d <= AIM, "side {f} at {t}: {d}");
            }
        }
    }
}

#[test]
fn the_same_edge_with_its_parameter_shifted_fits_the_same_geometric_ends() {
    let n = collapsed_row();
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let b = face_box();
    let shift = 1.0;
    let edge = iso_edge(&n, b.min().x, shift);
    let over = Extent1d::new(b.min().y + shift, b.max().y + shift).unwrap();
    let fit = spline_pcurve(
        &edge,
        &s,
        over,
        PcurveAim::within(AIM),
        resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= AIM, "{}", fit.bound);
    let pc = fit.curve();
    // The pcurve's parameter is the edge's (shifted); its values are the surface's own uv, so
    // its end is the box's corner, not the edge's parameter.
    let end = pc.point(over.max());
    assert!(
        (end - Point2::new(b.min().x, b.max().y)).length() <= 1e-6,
        "{end:?}"
    );
    assert!(
        (end.y - over.max()).abs() > 0.5,
        "the pcurve ran off the edge's parameter"
    );
    let start = pc.point(over.min());
    assert!(
        (start - Point2::new(b.min().x, b.min().y)).length() <= 1e-6,
        "{start:?}"
    );
}

/// An edge off its face by `h`, far past the resolution but within the fit's aim (a STEP
/// edge within its zone, row SD157): its pcurve is fitted within the aim, no nearer than
/// `h` (the edge is that far off everywhere), and the samples' feet are taken by Newton from
/// the walk as on the face, not by a global search each: the fit charges no more than twice
/// the units of the same edge on the face.
#[test]
fn an_edge_off_its_face_within_the_aim_fits_as_cheaply_as_one_on_it() {
    let n = stacked_runs(3);
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let (f, h, aim) = (2.5, 1e-5, 1e-4);
    let on = iso_edge(&n, f, 0.0);
    // The strip is straight in v, so its normal along the iso line is one vector.
    let (a, b) = (
        at(&n, Point2::new(f - 1e-4, 0.5)),
        at(&n, Point2::new(f + 1e-4, 0.5)),
    );
    let t = (b - a) * (1.0 / (b - a).length());
    let normal = Point3::new(-t.z, 0.0, t.x) - Point3::new(0.0, 0.0, 0.0);
    let Curve::Nurbs(c) = &on else {
        panic!("an iso line is a NURBS curve")
    };
    let lifted: Vec<[f64; 3]> = c
        .points()
        .iter()
        .map(|p| {
            [
                p[0] + h * normal.x,
                p[1] + h * normal.y,
                p[2] + h * normal.z,
            ]
        })
        .collect();
    let off = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            c.knot_vector().clone(),
            lifted,
            c.weights().map(<[f64]>::to_vec),
        )
        .unwrap(),
    ));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let fit = |edge: &Curve| {
        let mut budget = Budget::new(1_000_000_000);
        let fit = spline_pcurve(
            edge,
            &s,
            over,
            PcurveAim::within(aim),
            resolution(),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        (fit.bound, budget.used())
    };
    let (bound_on, units_on) = fit(&on);
    let (bound_off, units_off) = fit(&off);
    assert!(bound_on <= aim, "{bound_on}");
    assert!(0.9 * h <= bound_off && bound_off <= aim, "{bound_off}");
    assert!(
        units_off <= 2 * units_on,
        "{units_off} units off the face, {units_on} on it"
    );
}

/// PF1977: an arc of the radius-5 circle crossing the seam of its cylinder's exact NURBS
/// form, the form's seam on the arc's own angle zero (the form turned from `u0`, a whole
/// number of periods), fits a pcurve whose image is the arc to the aim, as with the seam
/// anywhere else. Before, a warm foot held at the domain's edge within the resolution's
/// approximation of the arc was taken at each sample within it of the seam (the arc running
/// on across the seam, its nearest point on the far side), the samples there were off by up
/// to that, more than the aim, and the fit was refused `Missed`.
#[test]
fn an_arc_across_a_cylinder_forms_seam_on_its_own_angle_zero_fits_within_the_aim() {
    use core::f64::consts::PI;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::Cylinder;
    let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
    let arc = Curve::Circle(
        scx_curve::Circle::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap(),
    );
    // From below `-y` round through `+x` (angle 2 pi) to below `-y` on the other side.
    let a = 0.2_f64.asin();
    let over = Extent1d::new(1.5 * PI + a, 3.5 * PI - a).unwrap();
    let aim = 5e-7;
    let l = 10.0 * PI;
    for u0 in [0.0, -l, l, 1.0, 2.5 * PI] {
        let box_ = Extent2d::from_bounds(u0, 0.0, u0 + l, 20.0).unwrap();
        let s = Surface::Nurbs(Arc::new(cyl.to_nurbs(&box_).unwrap()).with_smooth_periods());
        let fit = spline_pcurve(
            &arc,
            &s,
            over,
            PcurveAim::within(aim),
            Resolution::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("u0 {u0}: {e:?}"));
        assert!(fit.bound <= aim, "u0 {u0}: {}", fit.bound);
        let pc = fit.curve();
        for i in 0..=400 {
            let t = over.min() + (over.max() - over.min()) * f64::from(i) / 400.0;
            let d = (s.point(pc.point(t)) - arc.point(t)).length();
            assert!(d <= aim, "u0 {u0} at {t}: {d}");
        }
    }
}

/// The #18325 net 1000 times over (tens of mm, as a cap is) with its `u = 0` row
/// `[0, side y_j, 0]`: a side about `side` long (a fitted cap's corner, SolidCraft eef-2
/// PF2216, where it was 2e-9).
fn short_row(side: f64, y: [f64; 4]) -> NurbsSurface<3> {
    row_net(1000.0, |_, j, _| [0.0, side * y[j], 0.0])
}

/// A straight side: its points evenly along y.
const STRAIGHT: [f64; 4] = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];

/// A side that runs out and back through its start: `S(0, 0)` is also `S(0, 1)` and a
/// point between, so the inverse of the start has three answers along the side.
const BACK: [f64; 4] = [0.0, 1.0, -1.0, 0.0];

/// The pcurve fitted on `n` to its iso line `v = c` over `u` in `[0, 1]`, at the default
/// resolution, sampled at `ts` (denser near the start).
fn fit_along(n: &NurbsSurface<3>, c: f64) -> Vec<(f64, Point2)> {
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let edge = Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, c).unwrap()));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let fit = spline_pcurve(
        &edge,
        &s,
        Extent1d::new(0.0, 1.0).unwrap(),
        PcurveAim::within(res.approx().mm()),
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    (0..=400)
        .map(|i| {
            let t = (f64::from(i) / 400.0).powi(3);
            (t, pc.point(t))
        })
        .collect()
}

/// An edge leaving a side that is one point to the resolution (1e-6 long, past the old
/// `1e-9` ratio of partials): its pcurve is its own iso line `v = c` (truth: the edge is
/// that line at its own parameter), from the side's `v` the edge tends to, not whatever
/// `v` along the side the inverse lands on there. A start elsewhere on the side is within
/// the aim in 3D but sends the trim's uv round a hook back to `v = c` (TrimShape, sharp).
#[test]
fn an_edge_leaving_a_pole_to_the_resolution_starts_on_its_own_line() {
    let n = short_row(1e-6, BACK);
    for c in [0.0, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0] {
        for (t, got) in fit_along(&n, c) {
            assert!(
                (got - Point2::new(t, c)).length() <= 1e-6,
                "v = {c} at {t}: {got:?}"
            );
        }
    }
}

/// The negative: a side 1e-4 long, short but past the resolution, is no pole. An edge
/// along that side keeps its own ends exactly (a pole's end would take its `v` from a
/// point along the edge instead).
#[test]
fn an_edge_along_a_short_side_past_the_resolution_keeps_its_own_ends() {
    let n = short_row(1e-4, STRAIGHT);
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let edge = Curve::Nurbs(Arc::new(n.iso(ParamAxis::U, 0.0).unwrap()));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let fit = spline_pcurve(
        &edge,
        &s,
        Extent1d::new(0.0, 1.0).unwrap(),
        PcurveAim::within(res.approx().mm()),
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    for (t, want) in [(0.0, Point2::new(0.0, 0.0)), (1.0, Point2::new(0.0, 1.0))] {
        let got = pc.point(t);
        assert!((got - want).length() <= 1e-9, "at {t}: {got:?}");
    }
}

/// A cubic-by-quadratic cap whose first three rows are each one point (the first, its
/// side, about 2e-9 long and running out and back through its start), a fitted cap's
/// corner as SolidCraft 0b7 (PF2312) has one: every iso line `u` stays within the
/// resolution of one point to `u` about 8e-3, not only the side itself.
fn pinched_corner(side: f64) -> NurbsSurface<3> {
    let l = 10.0;
    let mut pts = Vec::new();
    for i in 0..4 {
        for (j, back) in BACK.iter().enumerate() {
            let s = j as f64 / 3.0;
            pts.push(match i {
                0 => [0.0, side * back, 0.0],
                1 | 2 => [l * i as f64 / 3.0, 0.0, 0.0],
                _ => [l, l * (s - 0.5), 0.3 * (s * core::f64::consts::PI).sin()],
            });
        }
    }
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.48093325471811293, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 4, pts).unwrap(), None).unwrap()
}

/// PF2312 (SolidCraft 0b7): an edge leaving the pinched corner along its own iso line
/// `v = c`. Within about 8e-3 of the corner every `v` is a foot within the resolution, and
/// the fit's end and first samples took whatever `v` the search stopped at (0.37, 0.19,
/// 0.11 on the repro), so the trim hooked round to `v = c` (TrimShape, sharp). The trim
/// carries `v` in from where the curve determines it: truth is the line `(t, c)`; inside
/// the corner's band `v` is the curve's own at the band's edge.
#[test]
fn an_edge_leaving_a_pinched_corner_runs_straight_into_it() {
    let n = pinched_corner(2e-9);
    for c in [0.0, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0] {
        for (t, got) in fit_along(&n, c) {
            assert!(
                (got.x - t).abs() <= 1e-6 && (got.y - c).abs() <= 1e-3,
                "v = {c} at {t}: {got:?}"
            );
        }
    }
}
