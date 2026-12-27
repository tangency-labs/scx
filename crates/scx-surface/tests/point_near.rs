// Written for solidcorex. Apache-2.0.
//! `Surface::point_near` and `Curve::point_near` (row PF4304): Newton alone from a start,
//! with no global search, finds the point of a screw sweep's wall and of a screw's path
//! nearest a point near them. Truth: points made on the definitions themselves, and the
//! wall's normal there.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Procedural, Revolution, Screw, Surface, Sweep};

const TURN: f64 = 6.0 * PI;

fn screw() -> Screw {
    Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        1.0,
        Extent1d::new(0.0, TURN).unwrap(),
        None,
        Resolution::new(Length::from_mm(1e-5)).unwrap(),
    )
    .unwrap()
}

/// The pitch-1 screw sweep about `z` over three turns of the line from (5, 0, 0) along `x`.
fn wall() -> Surface {
    let line = Curve::Line(Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::X).unwrap());
    let sweep = Sweep::new(&line, Extent1d::new(0.0, 1.0).unwrap(), screw()).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

#[test]
fn newton_from_a_near_start_finds_the_point_of_a_screw_wall() {
    let s = wall();
    for (u, v) in [(1.0, 0.3), (7.5, 0.5), (15.0, 0.9)] {
        let on = s.point(Point2::new(u, v));
        let h = 1e-6;
        let du = s.point(Point2::new(u + h, v)) - s.point(Point2::new(u - h, v));
        let dv = s.point(Point2::new(u, v + h)) - s.point(Point2::new(u, v - h));
        let n = du.cross(dv);
        let n = n * (1.0 / n.length());
        // a point a little off the wall along its normal has its foot where it was made
        let p = on + n * 0.01;
        let start = Point2::new(u + 0.05, v - 0.05);
        let mut budget = Budget::new(1_000);
        let uv = s
            .point_near(p, start, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        let q = s.point(uv);
        assert!((q - on).length() < 1e-6, "at ({u}, {v}): {q:?} for {on:?}");
        assert!(budget.used() < 1_000);
    }
}

#[test]
fn newton_from_a_near_start_finds_the_point_of_a_screw_path() {
    let path = Curve::Nurbs(Arc::new(screw().path(Point3::new(5.0, 0.0, 0.0)).unwrap()));
    let ParamDomain::Bounded(whole) = path.domain() else {
        panic!("a path is bounded");
    };
    for t in [0.2, 0.5, 0.8].map(|f| whole.min() + f * (whole.max() - whole.min())) {
        let on = path.point(t);
        // off the helix toward the axis, across it
        let p = on + Vec3::new(-on.x, -on.y, 0.0) * 0.01;
        let mut budget = Budget::new(1_000);
        let at = path
            .point_near(
                p,
                &whole,
                t + 0.01 * (whole.max() - whole.min()),
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
        assert!((path.point(at) - on).length() < 1e-6, "at {t}");
    }
}

fn quadratic() -> KnotVector {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap()
}

/// A hairpin: `x = w t`, `z = 10 (1 - 2 t)^2`, drawn out along `y`. Its two legs, at `t` and
/// `1 - t`, are under `w` apart.
fn hairpin(w: f64) -> Surface {
    let rows = [[0.0, 10.0], [0.5 * w, -10.0], [w, 10.0]];
    let points = rows
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(3, 2, points).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(quadratic(), across, net, None).unwrap(),
    ))
}

/// An arc turned about its chord: a cusp on the axis at (0, 0, 10) and at (0, 0, -10).
fn sharp_spindle() -> Surface {
    let arc = NurbsCurve::new(
        quadratic(),
        vec![[0.0, 0.0, -10.0], [6.0, 0.0, 0.0], [0.0, 0.0, 10.0]],
        None,
    )
    .unwrap();
    let turned = Revolution::new(
        &Curve::Nurbs(Arc::new(arc)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(turned).unwrap()))
}

/// Two samples running, the second on the other leg of a hairpin or past a spindle's cusp:
/// Newton from the first one's foot stays off the second, and the foot is found all the same.
#[test]
fn a_foot_along_a_run_crosses_to_another_sheet_and_over_a_cusp() {
    let within = 1e-5;
    let stop = Stop::new();
    let legs = [Point3::new(0.01, 0.5, 6.4), Point3::new(0.09, 0.5, 6.4)];
    // on the spindle at height 9, a side of the axis each, clear of its seam: t = 0.95
    let r = 12.0 * 0.95 * 0.05;
    let (c, s) = (r * 0.6, r * 0.8);
    let tip = [Point3::new(c, s, 9.0), Point3::new(-c, -s, 9.0)];
    for (name, on, [p, q]) in [
        ("hairpin", hairpin(0.1), legs),
        ("cusp", sharp_spindle(), tip),
    ] {
        let budget = &mut Budget::unlimited();
        let from = on.foot_along(p, None, within, budget, &stop).unwrap();
        assert!((on.point(from) - p).length() < 1e-9, "{name}: {from:?}");
        // the premise: Newton alone does not reach the second point
        let alone = on.point_near(q, from, budget, &stop).unwrap().unwrap();
        assert!((on.point(alone) - q).length() > 1e-3, "{name}: {alone:?}");
        let at = on.foot_along(q, Some(from), within, budget, &stop).unwrap();
        assert!((on.point(at) - q).length() < 1e-9, "{name}: {at:?}");
    }
}

/// A hairpin with legs 3.2e-6 apart: a point of one leg is within 1e-5 of the other, where
/// Newton from the last sample's foot stays. `foot_along` takes that foot; `invert_along` does
/// not, its nearest being on the point's own leg. A run along one leg is proved foot by foot
/// and gives the search's feet; so does one over a spindle's cusp.
#[test]
fn an_inversion_along_a_run_is_the_searched_one_beside_a_narrow_fold() {
    let stop = Stop::new();
    let budget = &mut Budget::unlimited();
    let fold = hairpin(4e-6);
    let (p, q) = (Point3::new(4e-7, 0.5, 6.4), Point3::new(3.6e-6, 0.5, 6.4));
    let from = fold.invert_along(p, None, budget, &stop).unwrap();
    assert!((from.x - 0.1).abs() < 1e-6, "{from:?}");
    let kept = fold.foot_along(q, Some(from), 1e-5, budget, &stop).unwrap();
    assert!(kept.x < 0.5, "the premise: {kept:?}");
    let at = fold.invert_along(q, Some(from), budget, &stop).unwrap();
    assert!((at.x - 0.9).abs() < 1e-6, "{at:?}");

    let tip = sharp_spindle();
    let mut last = None;
    for i in 0..=40 {
        // the spindle's own points up a meridian, over its cusp and down the other side
        let s = f64::from(i) / 20.0 - 1.0;
        let t = 1.0 - 0.3 * s.abs();
        let r = 12.0 * t * (1.0 - t) * s.signum();
        let p = Point3::new(0.6 * r, 0.8 * r, 20.0 * t - 10.0);
        let at = tip.invert_along(p, last, budget, &stop).unwrap();
        assert!((tip.point(at) - p).length() < 1e-9, "{i}: {at:?}");
        last = Some(at);
    }
}

/// The hairpin of [`hairpin`] turned about `z` from a radius of 5: two sheets under `w` apart.
fn hairpin_ring(w: f64) -> Surface {
    let arc = NurbsCurve::new(
        quadratic(),
        vec![
            [5.0, 0.0, 10.0],
            [5.0 + 0.5 * w, 0.0, -10.0],
            [5.0 + w, 0.0, 10.0],
        ],
        None,
    )
    .unwrap();
    let turned = Revolution::new(
        &Curve::Nurbs(Arc::new(arc)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(turned).unwrap()))
}

/// PF7284: the foot near the last one on a turned wall is the whole surface's nearest, from a
/// start on another sheet of it, across its seam and round its cusp as from one beside it.
#[test]
fn a_foot_near_the_last_on_a_turned_wall_is_never_another_sheets() {
    let stop = Stop::new();
    let (ring, spindle) = (hairpin_ring(0.1), sharp_spindle());
    // on the spindle at `t` = 0.95 and 0.5, turned `a` degrees from its seam
    let on = |r: f64, z: f64, a: f64| {
        let (s, c) = (fmath::sin(a.to_radians()), fmath::cos(a.to_radians()));
        Point3::new(r * c, r * s, z)
    };
    let tip = |a: f64| on(12.0 * 0.95 * 0.05, 9.0, a);
    let waist = |a: f64| on(3.5, 0.0, a);
    for (name, wall, from, p) in [
        (
            "the ring's other sheet",
            &ring,
            on(5.01, 6.4, 40.0),
            on(5.09, 6.4, 40.0),
        ),
        ("past the cusp", &spindle, tip(37.0), tip(217.0)),
        (
            "over the cusp's end",
            &spindle,
            tip(37.0),
            Point3::new(0.0, 0.0, 10.5),
        ),
        ("over the seam", &spindle, waist(-1.0), waist(1.0)),
        ("beside the last", &spindle, waist(40.0), waist(41.0)),
    ] {
        let start = wall
            .invert(from, None, None, &mut Budget::unlimited(), &stop)
            .unwrap()
            .foot()
            .at;
        let mut free = Budget::unlimited();
        let whole = wall.invert(p, None, None, &mut free, &stop).unwrap();
        let at = wall.foot_near(p, start, &mut free, &stop).unwrap();
        let off = (wall.point(at) - wall.point(whole.foot().at)).length();
        assert!(off <= 1e-6, "{name}: {off}");
    }
}
