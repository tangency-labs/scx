// Written for solidcorex. Apache-2.0.
//! `intersect_curve` against a procedural extrusion of a circle along a direction off its
//! plane (an elliptic cylinder, the wall a circle's edge sweeps slid aslant, row PF2021):
//! read by its closed form, not through its net.
//!
//! Truth, independent of the intersector: the definition itself. A point is on the
//! extrusion where, carried back along the direction onto the circle's plane, it lies on the
//! circle, at a multiple of the direction in the extrusion's range. The sign of the carried
//! point's distance from the centre less the radius changes at each crossing; the crossings
//! are counted by dense sampling of that sign, and each hit is checked on the surface by the
//! surface's own evaluation at the hit's uv.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_base::hash::Rng;
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Aim, CurveSurfaceHit, Extrusion, Procedural, Surface, intersect_curve, pcurve_edge_gap,
    pcurve_of, reads_exactly,
};

fn range(rng: &mut Rng, lo: f64, hi: f64) -> f64 {
    lo + (hi - lo) * rng.next_f64()
}

const CENTRE: Point3 = Point3::new(0.3, -0.2, 0.1);
const R: f64 = 2.0;
const V: [f64; 2] = [-1.0, 2.0];

fn normal() -> Vec3 {
    Vec3::new(0.2, -0.1, 1.0).normalized().unwrap().as_vec()
}

fn along() -> Vec3 {
    Vec3::new(0.9, -0.5, 1.3)
}

fn generator() -> Curve {
    let f = Frame::new(CENTRE, normal(), Vec3::new(1.0, 0.3, -0.17)).unwrap();
    Circle::new(f, Length::from_mm(R), Sense::Forward)
        .unwrap()
        .into()
}

/// The wall over the generator's `turn` (radians) and `V`, and its uv extent.
fn wall(turn: [f64; 2]) -> (Surface, Extent2d) {
    let e = Extrusion::new(
        &generator(),
        Extent1d::new(turn[0], turn[1]).unwrap(),
        along(),
        Extent1d::new(V[0], V[1]).unwrap(),
    )
    .unwrap();
    let (u, v) = (e.range(), e.v_range());
    let se = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
    (
        Surface::Procedural(Arc::new(Procedural::new(e).unwrap())),
        se,
    )
}

/// The signed gap of `p` carried back along the direction onto the circle's plane from the
/// circle (positive outside), or `None` past the extrusion's range.
fn gap(p: Point3) -> Option<f64> {
    let n = normal();
    let s = (p - CENTRE).dot(n) / along().dot(n);
    (V[0]..=V[1])
        .contains(&s)
        .then(|| (p - along() * s - CENTRE).length() - R)
}

fn hits(c: &Curve, ce: Extent1d, turn: [f64; 2]) -> Vec<CurveSurfaceHit> {
    let (s, se) = wall(turn);
    intersect_curve(
        c,
        &ce,
        &s,
        &se,
        Resolution::new(Length::from_mm(1e-7)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Each hit lies on the curve at its `t` and on the surface at its uv; the number of
/// crossings is the number of sign changes of [`gap`] along the curve.
#[track_caller]
fn check(c: &Curve, ce: Extent1d) -> usize {
    let (s, _) = wall([0.0, TAU]);
    let found = hits(c, ce, [0.0, TAU]);
    for h in &found {
        let CurveSurfaceHit::Point { t, uv, point, .. } = h else {
            panic!("an overlap where the curve crosses: {h:?}");
        };
        assert!(
            (c.point(*t) - *point).length() < 1e-9,
            "off the curve: {h:?}"
        );
        assert!(
            (s.point(*uv) - *point).length() < 1e-7,
            "off the surface: {h:?}"
        );
    }
    let n = 20_000;
    let mut changes = 0;
    let mut last: Option<f64> = None;
    for i in 0..=n {
        let t = ce.min() + (ce.max() - ce.min()) * f64::from(i) / f64::from(n);
        let g = gap(c.point(t));
        if let (Some(a), Some(b)) = (last, g)
            && a * b < 0.0
        {
            changes += 1;
        }
        last = g;
    }
    assert_eq!(found.len(), changes, "hits {found:?}");
    changes
}

#[test]
fn the_circle_slid_aslant_is_read_exactly() {
    assert!(reads_exactly(&wall([0.0, TAU]).0));
    assert!(reads_exactly(&wall([0.4, 1.9]).0));
}

/// Lines through the wall at random, against the definition's sign changes.
#[test]
fn lines_cross_the_wall_where_the_definition_says() {
    let mut rng = Rng::new(11);
    let mut any = 0;
    for _ in 0..60 {
        let p = Point3::new(
            range(&mut rng, -3.0, 3.0),
            range(&mut rng, -3.0, 3.0),
            range(&mut rng, -1.5, 2.5),
        );
        let d = Vec3::new(
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
        );
        let Ok(l) = Line::new(p, d) else { continue };
        any += check(&l.into(), Extent1d::new(-4.0, 4.0).unwrap());
    }
    assert!(any > 20, "too few crossings to test: {any}");
}

/// Circles through the wall at random (a conic against the elliptic cylinder, a quartic in
/// the half-angle), against the definition's sign changes.
#[test]
fn circles_cross_the_wall_where_the_definition_says() {
    let mut rng = Rng::new(23);
    let mut any = 0;
    for _ in 0..60 {
        let o = Point3::new(
            range(&mut rng, -1.5, 1.5),
            range(&mut rng, -1.5, 1.5),
            range(&mut rng, -0.5, 1.5),
        );
        let z = Vec3::new(
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
        );
        let Some(f) = Frame::new(o, z, z.cross(Vec3::new(0.3, 0.7, -0.2))) else {
            continue;
        };
        let r = range(&mut rng, 0.5, 3.0);
        let c: Curve = Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into();
        any += check(&c, Extent1d::new(0.0, TAU).unwrap());
    }
    assert!(any > 20, "too few crossings to test: {any}");
}

/// The generator's own circle, and its copy slid half way, lie on the wall: one overlap
/// over the part of the turn the wall spans.
#[test]
fn a_section_of_the_wall_lies_on_it_over_the_walls_turn() {
    for s in [0.0, 0.5] {
        let Curve::Circle(g) = generator() else {
            unreachable!()
        };
        let f = g.frame();
        let moved = Frame::new(f.origin() + along() * s, f.z().as_vec(), f.x().as_vec()).unwrap();
        let c: Curve = Circle::new(moved, Length::from_mm(R), Sense::Forward)
            .unwrap()
            .into();
        let found = hits(&c, Extent1d::new(0.0, TAU).unwrap(), [0.4, 1.9]);
        let [CurveSurfaceHit::Overlap { t }] = found.as_slice() else {
            panic!("not one overlap: {found:?}");
        };
        assert!(
            (t.min() - 0.4).abs() < 1e-9 && (t.max() - 1.9).abs() < 1e-9,
            "{t:?}"
        );
    }
}

/// The case of row PF2021: a circle's arc against the wall its neighbouring arc sweeps slid
/// aslant. The arc lies on the wall's surface past the wall's turn and meets the wall only
/// at its end, where the two arcs join.
#[test]
fn an_arc_meets_its_neighbours_wall_at_its_end() {
    let a = 1.892_546_881_191_538_7;
    let found = hits(&generator(), Extent1d::new(0.0, a).unwrap(), [a, a + 3.0]);
    assert!(
        found.iter().all(|h| match h {
            CurveSurfaceHit::Point { t, .. } => (t - a).abs() < 1e-9,
            CurveSurfaceHit::Overlap { t } =>
                (t.min() - a).abs() < 1e-9 && (t.max() - a).abs() < 1e-9,
        }),
        "{found:?}"
    );
}

/// Row PF2021: a ruling at the end of the wall's turn (a slid arc cut on its silhouette),
/// its pcurve a rounding either side of the range's end, is within roundings of the wall.
/// Read through the net, the pcurve's enclosure left the net's box and the gap was
/// unbounded (the slot across a mirror or a scale in scx-make's relations); the
/// definition's own `C(u) + v E` has no box.
#[test]
fn a_ruling_at_the_turns_end_is_on_the_wall() {
    let (s, se) = wall([0.3, 1.1]);
    let u0 = se.min().x;
    for u in [u0.next_down(), u0, u0.next_up(), se.max().x.next_up()] {
        let (a, b) = (s.point(Point2::new(u, V[0])), s.point(Point2::new(u, V[1])));
        let edge = Curve::Line(Line::new(a, b - a).unwrap());
        let pcurve =
            Curve2::Line(Line2::new(Point2::new(u, V[0]), Vec2::new(0.0, V[1] - V[0])).unwrap());
        let mut budget = Budget::new(1 << 20);
        let got = pcurve_edge_gap(
            &s,
            &pcurve,
            &edge,
            &Extent1d::new(0.0, 1.0).unwrap(),
            Aim::Decide {
                allowance: 1e-5,
                width: 1e-6,
            },
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(got.upper() < 1e-12, "{u}: {got:?}");
    }
}

/// Row PF2974: a ruling of a wall whose turn lies whole turns past `atan2`'s (an ellipse edge
/// of a body cut on its characteristic, over `[2.5 pi, 3.5 pi]`) has its exact pcurve, the
/// line of fixed `u` in the wall's range. Before, only the angle's own turn and one either
/// side were tried, and the ruling needed a fit.
#[test]
fn a_ruling_turns_away_from_atan2_has_its_pcurve() {
    let res = Resolution::default();
    for k in [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 5.0] {
        let turn = [0.3 + k * TAU, 1.1 + k * TAU];
        let (s, se) = wall(turn);
        for f in [0.0, 0.4, 1.0] {
            let u = se.min().x + f * (se.max().x - se.min().x);
            let (a, b) = (s.point(Point2::new(u, V[0])), s.point(Point2::new(u, V[1])));
            let edge = Curve::Line(Line::new(a, b - a).unwrap());
            let pc = pcurve_of(&edge, &s, Extent1d::new(0.0, 1.0).unwrap(), res)
                .unwrap_or_else(|e| panic!("turn {k}, {f}: {e:?}"));
            let Curve2::Line(l) = pc else {
                panic!("turn {k}, {f}: {pc:?}");
            };
            for t in [0.0, 0.5, 1.0] {
                let p = l.point(t);
                assert!((p.x - u).abs() < 1e-9, "turn {k}, {f}: u {} vs {u}", p.x);
                assert!(
                    (s.point(p) - edge.point(t)).length() < 1e-9,
                    "turn {k}, {f}, {t}"
                );
            }
        }
    }
}
