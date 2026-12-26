// Written for solidcorex. Apache-2.0.
//! The row bound (row PF4175) against sampled distances: it holds `|F - S|` on every cell of a
//! fit, of a fit moved off its definition, through twist, scale, a placement and a mirror,
//! across a profile's knot and a path's joint; it closes on the sampled distance; and it
//! applies only to a polynomial profile or a conic on a path.

use core::f64::consts::PI;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Carry, PathMotion};
use super::{applies, rows};
use crate::frames::{Path, Piece};
use crate::procedural::{Definition, Motion, Procedural, Sweep};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-3)).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A line along its start tangent, then half a turn of a helix of radius 3 and rise 0.4 per
/// radian: one joint.
fn coil() -> Path {
    let (a, b) = (3.0, 0.4);
    let start = p(a, 0.0, 0.0);
    let t = Vec3::new(0.0, a, b) / hypot(a, b);
    let pieces = [
        Piece::Line {
            from: start - t * 5.0,
            to: start,
        },
        Piece::Helix {
            centre: p(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start,
            angle: PI,
            rise: b,
        },
    ];
    Path::new(&pieces, res()).unwrap()
}

/// A straight path of length 10 along z, as the gear drop's walls.
fn straight() -> Path {
    Path::new(
        &[Piece::Line {
            from: p(0.0, 0.0, 0.0),
            to: p(0.0, 0.0, 10.0),
        }],
        res(),
    )
    .unwrap()
}

/// A cubic profile of two pieces (one inner knot) about `o`, in the plane square to `t`.
fn cubic(o: Point3, x: Vec3, y: Vec3) -> Curve {
    let at = |a: f64, b: f64| (o + x * a + y * b).to_array();
    let pts = vec![
        at(0.5, 0.0),
        at(0.7, 0.3),
        at(0.6, 0.7),
        at(0.2, 0.9),
        at(-0.3, 0.8),
    ];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

fn sweep(path: Path, profile: &Curve, range: (f64, f64), twist: f64, scale: f64) -> Procedural {
    carried(path, Carry::Minimising, profile, range, twist, scale)
}

fn carried(
    path: Path,
    carry: Carry,
    profile: &Curve,
    range: (f64, f64),
    twist: f64,
    scale: f64,
) -> Procedural {
    let m = PathMotion::carried(path, carry, twist, scale, res()).unwrap();
    let s = Sweep::new(profile, Extent1d::new(range.0, range.1).unwrap(), m).unwrap();
    Procedural::new(s).unwrap()
}

/// The sweeps: a twisted, scaled two-piece cubic up the coil, carried by the minimising
/// frame, upright and parallel; a cubic twisted along the straight (the gear wall's shape); a
/// line profile twisted up the coil; and the first moved, mirrored, moved far (coordinates
/// near 1e4) and reversed each way.
fn sweeps() -> Vec<(&'static str, Procedural)> {
    let c = coil();
    let start = p(3.0, 0.0, 0.0);
    let t = Vec3::new(0.0, 3.0, 0.4) / hypot(3.0, 0.4);
    let (x, y) = (Vec3::X, Vec3::Z.cross(t).cross(t) * -1.0);
    let coiled = sweep(c.clone(), &cubic(start, x, y), (0.0, 1.0), 0.7, 1.3);
    let gear = sweep(
        straight(),
        &cubic(p(18.0, -1.7, 0.0), Vec3::X * 2.0, Vec3::Y * 1.5),
        (0.0, 1.0),
        0.182,
        1.0,
    );
    let line = Curve::Line(Line::through(start, start + x * 0.8 + y * 0.3).unwrap());
    let ruled = sweep(c, &line, (0.0, 0.8), 0.4, 1.0);
    let place = Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        p(4.0, -3.0, 7.0),
    );
    let mirror = Affine::reflection(p(0.0, 0.0, 1.0), Vec3::Z).unwrap();
    let (moved, _) = coiled.transformed(&place).unwrap();
    let (mirrored, _) = coiled.transformed(&mirror).unwrap();
    let far = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, p(1e4, -2e4, 5e3));
    let (far, _) = coiled.transformed(&far).unwrap();
    let (back_u, _) = coiled.reversed(ParamAxis::U);
    let (back_v, _) = coiled.reversed(ParamAxis::V);
    let profile = cubic(start, x, y);
    let upright = carried(
        coil(),
        Carry::Upright { along: UnitVec3::Z },
        &profile,
        (0.0, 1.0),
        0.3,
        0.8,
    );
    let normal = x.cross(y).normalized().unwrap();
    let parallel = carried(
        coil(),
        Carry::Parallel { normal },
        &profile,
        (0.0, 1.0),
        0.5,
        1.1,
    );
    // an arc of 0.3 rad of a circle of radius 26 beside a bend, turned a quarter turn on the
    // way (the twisted star's wall, PF8132), and three quarters of a small circle, twisted and
    // scaled, across its own quarter arcs and the coil's joint
    let round = |centre: Point3, r: f64, (x, y): (Vec3, Vec3)| {
        let frame = scx_num::frame::Frame::new(centre, x.cross(y), x).unwrap();
        let sense = scx_num::frame::Sense::Forward;
        Curve::Circle(scx_curve::Circle::new(frame, Length::from_mm(r), sense).unwrap())
    };
    let bend = Path::new(
        &[Piece::Helix {
            centre: p(30.0, 0.0, 0.0),
            axis: UnitVec3::Y,
            start: p(0.0, 0.0, 0.0),
            angle: PI / 2.0,
            rise: 0.0,
        }],
        res(),
    )
    .unwrap();
    let wall = round(p(0.0, -24.0, 0.0), 26.0, (Vec3::X, Vec3::Y));
    let star = sweep(bend, &wall, (1.2, 1.5), PI / 2.0, 1.0);
    let ring = sweep(coil(), &round(start, 0.7, (x, y)), (0.4, 4.9), 0.7, 1.3);
    let (ring_moved, _) = ring.transformed(&place).unwrap();
    vec![
        ("star", star),
        ("ring", ring),
        ("moved ring", ring_moved),
        ("upright", upright),
        ("parallel", parallel),
        ("far", far),
        ("reversed in u", back_u),
        ("reversed in v", back_v),
        ("coiled", coiled),
        ("gear", gear),
        ("ruled", ruled),
        ("moved", moved),
        ("mirrored", mirrored),
    ]
}

fn parts(s: &Procedural) -> (&super::super::super::Profile, &PathMotion) {
    let Definition::Sweep(sw) = s.definition() else {
        unreachable!()
    };
    let Motion::Path(m) = &sw.motion else {
        unreachable!()
    };
    (&sw.profile, m)
}

/// The boxes the search bounds: each cell of `net` cut at the profile's knots and the
/// path's joints.
fn boxes(s: &Procedural, net: &NurbsSurface<3>) -> Vec<Extent2d> {
    let (profile, m) = parts(s);
    let cuts = |axis, extra: Vec<f64>| {
        let mut t: Vec<f64> = net
            .knot_vector(axis)
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        t.extend(extra);
        t.sort_by(f64::total_cmp);
        t.dedup();
        t
    };
    let us = cuts(ParamAxis::U, m.joints());
    let vs = cuts(ParamAxis::V, super::super::profile_breaks(profile));
    let mut out = Vec::new();
    for wu in us.windows(2) {
        for wv in vs.windows(2) {
            out.push(Extent2d::from_bounds(wu[0], wv[0], wu[1], wv[1]).unwrap());
        }
    }
    out
}

/// The largest `|F - S|` at a 13 x 13 grid on the box, its edges included.
fn sampled(s: &Procedural, net: &NurbsSurface<3>, b: Extent2d) -> f64 {
    let (lo, hi) = (b.min(), b.max());
    let mut most = 0.0_f64;
    for i in 0..=12 {
        for j in 0..=12 {
            let u = lo.x + (hi.x - lo.x) * f64::from(i) / 12.0;
            let v = lo.y + (hi.y - lo.y) * f64::from(j) / 12.0;
            let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
            let f = s.eval(u, v, mid);
            let g = net
                .point([u, v], [Approach::Above, Approach::Above])
                .unwrap();
            most = most.max((Point3::from_array(g) - f).length());
        }
    }
    most
}

/// The row bound of the box, the smaller of the whole's and the quarters' (as the search
/// takes it).
fn bound(s: &Procedural, net: &NurbsSurface<3>, b: Extent2d) -> f64 {
    let (profile, m) = parts(s);
    let r = rows(profile, m, &super::Kept::default(), net, b).unwrap();
    let whole = r.bound();
    let quarters = r
        .quarters()
        .iter()
        .map(super::Rows::bound)
        .fold(0.0, f64::max);
    whole.min(quarters)
}

/// `net` with its control point `(i, j)` moved by `d`: a net off its definition there.
fn nudged(net: &NurbsSurface<3>, i: usize, j: usize, d: Vec3) -> NurbsSurface<3> {
    let pts = net.points();
    let (nu, nv) = (pts.nrows(), pts.ncols());
    let mut all = pts.points().to_vec();
    let k = i.min(nu - 1) * nv + j.min(nv - 1);
    all[k] = (Point3::from_array(all[k]) + d).to_array();
    net.with_points(Net::new(nu, nv, all).unwrap()).unwrap()
}

/// On every box of every sweep's own net, and of the net with an inner point moved, the row
/// bound holds the sampled distance; on the fitted nets it is within 2.56 times it (plus the
/// rounding of the coordinates), so it decides as the distance does.
#[test]
fn the_rows_hold_the_distance_and_close_on_it() {
    for (name, s) in sweeps() {
        let (profile, m) = parts(&s);
        assert!(applies(profile, &Motion::Path(m.clone()), 3), "{name}");
        let net = s.net();
        let off = nudged(net, 2, 1, Vec3::new(3e-4, -2e-4, 1e-4));
        for (which, n) in [("fit", net), ("nudged", &off)] {
            for b in boxes(&s, n) {
                let (got, seen) = (bound(&s, n, b), sampled(&s, n, b));
                assert!(
                    got >= seen,
                    "{name} {which} {b:?}: bound {got} under {seen}"
                );
                if which == "fit" {
                    // a cubic with its source's values and rates at both ends is off by about
                    // c t^2 (1 - t)^2, at most c / 16; the largest coefficient of that in
                    // degree 5 is c / 10, 1.6 times as much, and so each way
                    let near = 1.6 * 1.6;
                    assert!(
                        got <= near * seen + 1e-12 * 64.0,
                        "{name} {b:?}: bound {got} far past {seen}"
                    );
                }
            }
        }
        // A fresh fit is within its bound, which is at most the aim.
        if !matches!(name, "moved" | "mirrored" | "far" | "moved ring") {
            assert!(
                s.bound() <= m.aim(),
                "{name}: {} past {}",
                s.bound(),
                m.aim()
            );
        }
    }
}

/// A weighted profile and a fit past quintic along keep the interval certificate.
#[test]
fn only_a_polynomial_profile_or_a_conic_on_a_path_is_bounded_by_rows() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[3.0, 0.0, 0.0], [3.5, 0.0, 0.0], [3.5, 0.0, 0.5]];
    let weighted = NurbsCurve::new(knots, pts, Some(vec![1.0, 0.5, 1.0])).unwrap();
    let ring = sweep(
        straight(),
        &Curve::Nurbs(Arc::new(weighted)),
        (0.0, 1.0),
        0.3,
        1.0,
    );
    let (profile, m) = parts(&ring);
    assert!(!applies(profile, &Motion::Path(m.clone()), 3));
    let all = sweeps();
    let (_, gear) = all.iter().find(|(n, _)| *n == "gear").unwrap();
    let (profile, m) = parts(gear);
    let motion = Motion::Path(m.clone());
    assert!(applies(profile, &motion, 3));
    assert!(applies(profile, &motion, super::super::WINDOW_ALONG));
    assert!(!applies(profile, &motion, 6));
}

/// An error that varies along the motion alone bends along it alone (row PF8132): the second
/// differences across stop at each row's end. Read past it into the next row, they gave half
/// the bend along to the direction across, and the search halved both ways for an error in one
/// (a 6 mm arc's wall on a bend took 390 spans across for 8).
#[test]
fn an_error_along_the_motion_does_not_bend_across() {
    for q in [1, 3, 5] {
        let e = (0..=super::ALONG)
            .flat_map(|j| {
                let x = f64::from(u32::try_from(j * j).unwrap());
                vec![[x, 0.0, 0.0].map(scx_num::interval::Ivl::from); q + 1]
            })
            .collect();
        let form = super::Rows {
            e,
            q,
            rounding: 0.0,
            left: 0.0,
        };
        assert_eq!(form.bends(), (2.5 * 2.0, 0.0), "degree {q} across");
    }
}

/// Between two neighbouring floats the middle rounds to an end, here the path's joint at 1 or
/// the conic's break at 0.25, where a series is the next piece's: a straight run into a tangent
/// arc, the profile off the axis, turns at another rate past the joint. No row is formed there,
/// before the joint, after it or on the motion reversed; two floats' width has a middle inside
/// and its rows hold the distance.
#[test]
fn a_box_between_neighbouring_floats_at_a_break_has_no_rows() {
    let path = Path::new(
        &[
            Piece::Line {
                from: p(0.0, 0.0, -1.0),
                to: p(0.0, 0.0, 0.0),
            },
            Piece::Helix {
                centre: p(2.0, 0.0, 0.0),
                axis: UnitVec3::Y,
                start: p(0.0, 0.0, 0.0),
                angle: PI / 2.0,
                rise: 0.0,
            },
        ],
        res(),
    )
    .unwrap();
    let line = Curve::Line(Line::through(p(0.5, 0.0, -1.0), p(0.5, 1.0, -1.0)).unwrap());
    let there = sweep(path, &line, (0.0, 1.0), 0.0, 1.0);
    let (back, _) = there.reversed(ParamAxis::U);
    let (below, above) = (1.0_f64.next_down(), 1.0_f64.next_up());
    for (name, s, joint, narrow) in [
        ("forward", &there, 1.0, [(below, 1.0), (1.0, above)]),
        ("reversed", &back, -1.0, [(-1.0, -below), (-above, -1.0)]),
    ] {
        let (_, m) = parts(s);
        assert_eq!(m.joints(), [joint], "{name}");
        let of = |(a, b): (f64, f64)| Extent2d::from_bounds(a, 0.25, b, 0.5).unwrap();
        for ends in narrow {
            assert!(bound(s, s.net(), of(ends)).is_infinite(), "{name} {ends:?}");
        }
        for ends in [
            (joint.next_down().next_down(), joint),
            (joint, joint.next_up().next_up()),
        ] {
            let b = of(ends);
            let (got, seen) = (bound(s, s.net(), b), sampled(s, s.net(), b));
            assert!(
                got.is_finite() && got >= seen,
                "{name} {ends:?}: {got} {seen}"
            );
        }
    }
    let (_, ring) = sweeps().swap_remove(1);
    let (profile, _) = parts(&ring);
    let formed = |c, d| super::profile_points(profile, c, d).is_some();
    let q = 0.25_f64;
    assert!(!formed(q.next_down(), q) && !formed(q, q.next_up()));
    assert!(formed(q.next_down().next_down(), q) && formed(q, q.next_up().next_up()));
}

/// The interval certificate's source reads a conic on the quarter arc its box is on, a box one
/// float wide before a break included: the arc's second derivative steps there.
#[test]
fn a_box_one_float_before_a_conics_break_is_read_on_its_own_arc() {
    use crate::approximate::SurfaceFn;
    use scx_num::interval::Ivl;
    let (_, ring) = sweeps().swap_remove(1);
    let Definition::Sweep(s) = ring.definition() else {
        unreachable!()
    };
    let source = super::super::Source::new(&s.profile, &s.motion, ring.net().domain());
    let q = 0.25_f64;
    let bend = |c: f64, d: f64| {
        let j = source.partials_over(Ivl::new(1.0, 1.5), Ivl::new(c, d));
        j.get(0, 2).unwrap()
    };
    let inside = bend(q - 1e-9, q - 1e-10);
    let last = bend(q.next_down(), q);
    let next = bend(q, q + 1e-10);
    let apart = |a: [Ivl; 3], b: [Ivl; 3]| {
        a.iter()
            .zip(&b)
            .map(|(a, b)| (a.mid() - b.mid()).abs())
            .fold(0.0, f64::max)
    };
    assert!(apart(inside, next) > 0.1, "the second derivative steps");
    assert!(apart(inside, last) < 1e-3 * apart(inside, next));
}
