// Written for solidcorex. Apache-2.0.
//! A round bar whose wall is the cylinder's own net, closed round it, in the cylinder's uv; the
//! wall's trims are 3-D curves read through the cylinder's chart ([`OnChart`]). The trims along
//! the net's cut pass it by a rounding, any number of times: the volume's enclosure has an end
//! there, holds the closed form, and the sign is told. The same goes for the cylinder itself, whose
//! seam is a line of it as well.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document};
use scx_curve::{Curve, Curve2, OnChart};
use scx_mass::{Settle, Sign, enclose_volume, volume_sign};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};
use std::f64::consts::PI;
use std::sync::Arc;

/// The curve that the wall reads along the cut, from the edge's two ends and the way round.
type Along = fn([Point3; 2], Vec3) -> NurbsCurve<3>;

/// `n` spans of a straight line, degree 1.
fn spans([a, b]: [Point3; 2], off: impl Fn(usize) -> Vec3, n: usize) -> NurbsCurve<3> {
    let at = |i: usize| i as f64 / n as f64;
    let points = (0..=n).map(|i| (a + (b - a) * at(i) + off(i)).to_array());
    let knots = [&[0.0][..], &(0..=n).map(at).collect::<Vec<_>>(), &[1.0]].concat();
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.collect(), None).unwrap()
}

/// In the plane of the line `u = const` all along, its spans meeting on it.
fn in_the_plane(ends: [Point3; 2], _: Vec3) -> NurbsCurve<3> {
    spans(ends, |_| Vec3::ZERO, 3)
}

/// Across that plane and back in each span, by less than the wall's rounding at the cut.
fn about_the_plane(ends: [Point3; 2], round: Vec3) -> NurbsCurve<3> {
    let side = |i: usize| if i.is_multiple_of(2) { 4e-14 } else { -4e-14 };
    spans(ends, |i| round * side(i), 40)
}

/// The line at the edge's own parameter as a rational cubic: `t w(t)` over `w(t)`, `w` the
/// quadratic of weights 1, 2, 1.
fn rational([a, b]: [Point3; 2], _: Vec3) -> NurbsCurve<3> {
    let points = [0.0, 0.2, 0.8, 1.0].map(|s| (a + (b - a) * s).to_array());
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let weights = vec![1.0, 5.0 / 3.0, 5.0 / 3.0, 1.0];
    NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap()
}

/// The testkit's bar of `seed`, its wall the net or the cylinder that it was, and its volume
/// `pi r^2 h`.
fn bar(along: Along, seed: u64, net: bool) -> (Brep, f64) {
    let doc = Document::default();
    let b = generate(Kind::Cylinder, seed, 1).unwrap().draft;
    let b = b.finish(&doc).unwrap().0;
    let mut d = b.edit();
    let mut exact = 0.0;
    for f in b.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let (r, chart) = (c.radius().mm(), f.surface().chart().unwrap());
        let turn = 2.0 * PI * r;
        let uv = f.uv_box().unwrap();
        let over = Extent2d::from_corners(
            Point2::new(uv.x_min(), uv.y_min()),
            Point2::new(uv.x_min() + turn, uv.y_max()),
        )
        .unwrap();
        exact = PI * r * r * (uv.y_max() - uv.y_min());
        let rec = d.face_mut(f.id()).unwrap();
        if net {
            let net = f.surface().to_nurbs_about(&over, &over, 1e-9).unwrap();
            rec.surface = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()));
        }
        for (lp, rl) in f.loops().zip(&mut rec.loops) {
            for (u, ru) in lp.uses().zip(&mut rl.uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    panic!("a bar's edge is a curve")
                };
                let (a, b) = (interval.min(), interval.max());
                let UseGeom::Pcurve { curve: own, .. } = u.geom() else {
                    panic!("a wall's use has a pcurve")
                };
                let ends = [a, b].map(|t| own.point(t));
                let on = if let Curve::Line(_) = curve {
                    let at = [a, b].map(|t| curve.point(t));
                    let out = at[0] - c.frame().origin();
                    let z = *c.frame().z();
                    let out = out - z * out.dot(z);
                    let path = along(at, z.cross(out * (1.0 / r)));
                    let unit = Extent1d::new(0.0, 1.0).unwrap();
                    let on = OnChart::new(Curve::Nurbs(Arc::new(path)), chart, unit, ends);
                    let shift = scx_curve::ParamShift::try_affine(a / (b - a), 1.0 / (b - a));
                    on.unwrap().reparametrized(shift.unwrap()).unwrap()
                } else {
                    OnChart::new(curve.clone(), chart, *interval, ends).unwrap()
                };
                ru.geom = UseGeom::Pcurve {
                    curve: Curve2::OnChart(Arc::new(on)),
                    interval: *interval,
                };
            }
        }
    }
    (d.finish(&doc).unwrap().0, exact)
}

/// The signs of the bars 0 (`r = 1`, `h = 2`) and 2 were not told in this work while such a trim's
/// crossings were not counted. Bar 2 is asked for a coarse width: a narrow one ends at the cap of the
/// cells, for trims that are counted as for those passed over.
#[test]
fn a_trim_through_the_chart_along_a_net_s_cut_has_a_bound() {
    let kinds = [
        ("in the plane", in_the_plane as Along),
        ("about the plane", about_the_plane),
        ("rational", rational),
    ];
    for (seed, (name, along)) in [0, 1, 2].into_iter().flat_map(|s| kinds.map(|k| (s, k))) {
        let ((b, exact), stop) = (bar(along, seed, true), Stop::new());
        let width = if seed == 2 { 0.1 } else { 1e-6 };
        let v = enclose_volume(&b, width, &mut Budget::new(3_000_000), &stop).unwrap();
        assert_eq!(v.settle, Settle::Reached, "{seed}, {name}: {v:?}");
        // The closed form is itself rounded.
        assert!(
            v.lo <= exact * (1.0 + 1e-15) && exact * (1.0 - 1e-15) <= v.hi,
            "{seed}, {name}: {v:?} misses {exact}"
        );
        for s in b.shells() {
            let want = if s.region().is_solid() {
                Sign::Positive
            } else {
                Sign::Negative
            };
            let mut budget = Budget::new(3_000_000);
            let sign = volume_sign(&b, s.id(), &mut Scratch::new(), &mut budget, &stop);
            assert_eq!(sign.unwrap(), want, "{seed}, {name}");
            // The work is told: a unit less ends it, and so does a stop.
            let mut short = Budget::new(budget.used() - 1);
            assert!(volume_sign(&b, s.id(), &mut Scratch::new(), &mut short, &stop).is_err());
            let set = Stop::new();
            set.set();
            let mut whole = Budget::unlimited();
            assert!(volume_sign(&b, s.id(), &mut Scratch::new(), &mut whole, &set).is_err());
        }
    }
}

/// `b` turned about an axis askew.
fn leaning(b: &Brep, angle: f64) -> Brep {
    let (doc, axis) = (Document::default(), Vec3::new(1.0, -2.0, 0.5));
    let mut d = b.edit();
    d.transform(
        &Affine::rotation(Point3::ORIGIN, axis, angle).unwrap(),
        &doc,
    )
    .unwrap();
    d.finish(&doc).unwrap().0
}

/// On the cylinder a cell under such a trim takes in no volume, and its enclosure was as wide as the
/// cell is long however short it was (#3629): where the axis leans, the products of the two ways along
/// it are each read alone. The seam of bar 0 is on a line of the cylinder. That of bar 1 is beside
/// one, and was enclosed as it is.
#[test]
fn a_trim_through_the_chart_along_a_cylinder_s_seam_encloses_nothing() {
    let kinds = [
        ("in the plane", in_the_plane as Along),
        ("about the plane", about_the_plane),
        ("rational", rational),
    ];
    for (name, along) in kinds {
        for (seed, angle) in [(0, 0.0), (0, 0.3), (0, 1.1), (0, 2.5), (1, 1.1)] {
            let ((b, exact), stop) = (bar(along, seed, false), Stop::new());
            let b = leaning(&b, angle);
            let what = format!("{seed}, {name}, {angle}");
            let mut budget = Budget::new(3_000_000);
            let v = enclose_volume(&b, 1e-3 * exact, &mut budget, &stop).unwrap();
            assert_eq!(v.settle, Settle::Reached, "{what}: {v:?}");
            assert!(v.holds(exact), "{what}: {v:?} misses {exact}");
            // The work is told: a unit less ends it.
            let mut short = Budget::new(budget.used() - 1);
            assert!(enclose_volume(&b, 1e-3 * exact, &mut short, &stop).is_err());
        }
    }
}

/// Off that line and back to it by a billionth, and by a millionth to both sides in turn.
fn beside_the_plane<const FAR: bool>(ends: [Point3; 2], round: Vec3) -> NurbsCurve<3> {
    let n = if FAR { 24 } else { 7 };
    let off = move |i: usize| match (FAR, i % 4) {
        _ if i == 0 || i == n => 0.0,
        (false, _) => 1e-9,
        (true, 1) => 1e-6,
        (true, 3) => -1e-6,
        (true, _) => 0.0,
    };
    spans(ends, |i| round * off(i), n)
}

/// A seam that is not the line itself: the cells under it take in a little, once each way round the
/// wall, and the factors may not call that nothing. What one use takes in the other gives back.
#[test]
fn a_seam_beside_a_cylinder_s_line_is_enclosed_with_what_it_takes_in() {
    for (name, along) in [
        ("a billionth", beside_the_plane::<false> as Along),
        ("a millionth", beside_the_plane::<true>),
    ] {
        for angle in [0.0, 1.1, 2.5] {
            let ((b, exact), stop) = (bar(along, 0, false), Stop::new());
            let b = leaning(&b, angle);
            let what = format!("{name}, {angle}");
            let mut budget = Budget::new(3_000_000);
            let v = enclose_volume(&b, 1e-4 * exact, &mut budget, &stop).unwrap();
            assert_eq!(v.settle, Settle::Reached, "{what}: {v:?}");
            assert!(v.holds(exact), "{what}: {v:?} misses {exact}");
            for s in b.shells() {
                let mut budget = Budget::new(3_000_000);
                let sign = volume_sign(&b, s.id(), &mut Scratch::new(), &mut budget, &stop);
                let want = if s.region().is_solid() {
                    Sign::Positive
                } else {
                    Sign::Negative
                };
                assert_eq!(sign.unwrap(), want, "{what}");
            }
        }
    }
}
