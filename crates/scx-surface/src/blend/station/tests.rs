// Written for solidcorex. Apache-2.0.
//! Truths for the rails' crossing of a knot line (row `BL45c`): a round between a plate
//! creased along `x = 1/2` and the plane `y = 0`, its spine the line `(t, r, r)`. Where
//! the plate is flat the crossing is `t = 1/2` exactly; across a crease by `δ` the ball
//! rests on the crease while its centre turns about it, for `t` from `1/2` to
//! `1/2 + r sin δ` (convex) or from `1/2 - r sin δ` to `1/2` (concave), and the proved box
//! must hold that whole run.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::fmath::{sin, tan};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Blend, KnotLine, Section, Side, Size, Support};
use super::left;
use crate::patch::Patch;
use crate::{Plane, Surface};

const R: f64 = 0.1;

/// The plate `y` in `[-1, 2]`, flat for `x < 1/2` and turning by `bend` (radians, toward
/// `-z` where positive) beyond: degree one in both directions, `u = x` and
/// `v = (y + 1) / 3`, its normal `+z` on the flat piece.
fn plate(bend: f64) -> Surface {
    let z = -0.5 * tan(bend);
    let mut pts = Vec::new();
    for (x, zz) in [(0.0, 0.0), (0.5, 0.0), (1.0, z)] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, zz]);
        }
    }
    let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

fn wall() -> Surface {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Plane(Plane::new(f))
}

fn rail() -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

fn blend(bend: f64) -> Blend {
    let spine = Curve::Line(Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    Blend::new(
        [
            Support::new(Arc::new(plate(bend)), Side::Front, rail()),
            Support::new(Arc::new(wall()), Side::Front, rail()),
        ],
        spine,
        Size::Constant(Length::from_mm(R)),
        Section::Circle,
    )
    .unwrap()
}

const LINE: KnotLine = KnotLine {
    support: 0,
    axis: ParamAxis::U,
    knot: 0.5,
};

/// The crossing proved from the station at `t`.
fn crossing(b: &Blend, t: f64) -> Result<super::KnotCrossing, super::super::RailError> {
    let seed = [Point2::new(t, (R + 1.0) / 3.0), Point2::new(t, -R)];
    let s = b.station_from(t, seed).unwrap();
    b.knot_crossing(LINE, &s)
}

fn holds(i: Ivl, lo: f64, hi: f64) -> bool {
    i.lo <= lo && hi <= i.hi
}

/// The centre on a flat span is (t, R, R). The interval must agree
/// with an independent evaluation on the root box, on both sides of the knot.
#[test]
fn the_centre_over_a_span_uses_the_proved_root() {
    let b = blend(0.0);
    for t in [0.25, 0.75] {
        let ts = Ivl::new(t - 0.01, t + 0.01);
        let x = [t, (R + 1.0) / 3.0, t, -R];
        let radius = [0.02; 4];
        let (centre, region) = super::centre_over(&b, ts, x, radius).unwrap();
        let ov = super::over_box(&b, ts, x, radius).unwrap();
        let value = super::system_over(&b, ts, Approach::Above, x).unwrap();
        let v = value(ov.root).unwrap().unwrap();
        assert_eq!(region, ov.region);
        assert_eq!(centre, v.centres[0]);
        assert!(holds(centre.x, ts.lo, ts.hi));
        assert!(holds(centre.y, R, R) && holds(centre.z, R, R));
    }
}

#[test]
fn a_smooth_knot_line_is_crossed_where_the_foot_meets_it() {
    let b = blend(0.0);
    for t in [0.49, 0.5, 0.51] {
        let c = crossing(&b, t).unwrap();
        assert!(holds(c.t, 0.5, 0.5), "{t}: {:?}", c.t);
        assert!(c.t.hi - c.t.lo < 1e-9, "{t}: {:?}", c.t);
        assert_eq!(c.x[0], Ivl::from(0.5));
        let v = (R + 1.0) / 3.0;
        assert!(holds(c.x[1], v, v), "{:?}", c.x[1]);
    }
}

#[test]
fn a_crease_is_crossed_over_the_whole_run_on_it() {
    for bend in [1e-9, 1e-6, 1e-3, -1e-6, -1e-3] {
        let b = blend(bend);
        let run = R * sin(bend.abs());
        let (lo, hi) = if bend > 0.0 {
            (0.5, 0.5 + run)
        } else {
            (0.5 - run, 0.5)
        };
        for t in [lo - 1e-3, 0.5, hi + 1e-3] {
            let c = crossing(&b, t).unwrap_or_else(|e| panic!("{bend} {t}: {e}"));
            assert!(holds(c.t, lo, hi), "{bend} {t}: {:?} vs [{lo}, {hi}]", c.t);
            let w = c.t.hi - c.t.lo;
            assert!(w < 2.0 * run + 1e-9, "{bend} {t}: width {w} vs run {run}");
        }
    }
}

#[test]
fn a_crossing_is_proved_or_refused_by_name() {
    // a sharp crease: the run on it may be too long for one box, never a wrong one
    let b = blend(0.5);
    let run = R * sin(0.5);
    match crossing(&b, 0.5) {
        Ok(c) => assert!(holds(c.t, 0.5, 0.5 + run), "{:?}", c.t),
        Err(e) => assert_eq!(e.name(), "rail_no_box", "{e}"),
    }
    let s = b
        .station_from(0.4, [Point2::new(0.4, 0.3), Point2::new(0.4, -R)])
        .unwrap();
    let off = KnotLine { support: 2, ..LINE };
    assert_eq!(b.knot_crossing(off, &s).unwrap_err().name(), "rail_no_box");
}

#[test]
fn the_pieces_either_side_of_a_line_are_both_reached() {
    let bend = 0.25_f64;
    let s = plate(bend);
    let m = Point2::new(0.5, 0.5);
    let below = Patch::at_from(&s, m, [Approach::Below, Approach::Above]).unwrap();
    let above = Patch::at_from(&s, m, [Approach::Above, Approach::Above]).unwrap();
    let (u, v) = (Ivl::from(0.5), Ivl::from(0.5));
    let (jl, jh) = (below.jet(u, v).unwrap(), above.jet(u, v).unwrap());
    // the slopes along x of the flat and the turned piece
    assert!(holds(jl.su.z, 0.0, 0.0), "{:?}", jl.su.z);
    let dz = -tan(bend);
    assert!(holds(jh.su.z, dz, dz), "{:?}", jh.su.z);
    // the hull holds both, and the point the pieces share
    let h = jl.hull(&jh);
    assert!(holds(h.su.z, dz, 0.0), "{:?}", h.su.z);
    assert!(
        holds(h.p.x, 0.5, 0.5) && holds(h.p.z, 0.0, 0.0),
        "{:?}",
        h.p
    );
}

#[test]
fn a_joint_parts_the_blend_at_the_crossing() {
    for bend in [0.0, 1e-6, -1e-6] {
        let b = blend(bend);
        let seed = [Point2::new(0.5, (R + 1.0) / 3.0), Point2::new(0.5, -R)];
        let j = b
            .rail_joint(LINE, 0.5, seed, 1.0)
            .unwrap_or_else(|e| panic!("{bend}: {e}"));
        let c = crossing(&b, 0.5).unwrap();
        assert!(holds(c.t, j.t, j.t), "{bend}: {} vs {:?}", j.t, c.t);
        // marching up in t the foot runs up in u: the near piece is the flat one below
        let [s, _] = j.near.supports();
        let Surface::Nurbs(n) = s.surface() else {
            panic!("{bend}: a NURBS piece")
        };
        assert!(n.knot_vector(ParamAxis::U).domain().max() <= 0.5, "{bend}");
        assert!(j.net.low_below, "{bend}");
        // both pieces' knots at the joint, each within what the far span owes of the other
        let (xn, xf) = (j.near_knot.x(), j.far_knot.x());
        for i in 0..4 {
            assert!(j.near_end.by[i] <= j.far_end.by[i], "{bend} {i}");
            assert!((xn[i] - xf[i]).abs() <= j.far_end.by[i], "{bend} {i}");
            assert!(j.far_end.by[i] < 1e-6, "{bend} {i}: {}", j.far_end.by[i]);
        }
    }
}

#[test]
fn a_net_across_a_joint_is_certified_and_meets_the_cylinder() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::NetFit;

    let b = blend(0.0);
    let seed = [Point2::new(0.5, (R + 1.0) / 3.0), Point2::new(0.5, -R)];
    let j = b.rail_joint(LINE, 0.5, seed, 1.0).unwrap();
    let along = Extent1d::new(0.3, 0.7).unwrap();
    let tol = 1e-7;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let net = b
        .to_nurbs_across(along, &[j.net], &[], tol, NetFit::Exact, &mut budget, &stop)
        .unwrap();
    let bound = net.bound().expect("every span certified");
    assert!(bound <= tol, "{bound}");
    assert!(
        net.spans().iter().any(|s| s.along().max() == j.t),
        "{}",
        j.t
    );
    // stored and read back with its joint
    assert_eq!(net.joints(), [j.net]);
    assert_eq!(super::super::net::tests::stored(&net).unwrap(), net);
    // a run that begins or ends at the joint keeps it: its spans are the cut blend's
    for (lo, hi) in [(0.3, j.t), (j.t, 0.7)] {
        let end = b
            .to_nurbs_across(
                Extent1d::new(lo, hi).unwrap(),
                &[j.net],
                &[],
                tol,
                NetFit::Exact,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
        assert!(end.bound().is_some());
        assert_eq!(end.joints(), [j.net]);
        assert_eq!(super::super::net::tests::stored(&end).unwrap(), end);
    }
    // a joint's box narrower than its proof, or on the other side, buys no smaller bound
    let (ts, x) = j.net.over();
    let mid = |i: Ivl| Ivl::from(i.mid());
    let thin = super::super::NetJoint::new(ts.mid(), LINE, true, mid(ts), x.map(mid)).unwrap();
    let read = super::super::net::tests::stored_with(&net, vec![thin]).unwrap();
    assert!(read.bound().unwrap() >= bound, "{read:?}");
    // the box is kept as stored, so reading again proves the same
    assert_eq!(super::super::net::tests::stored(&read).unwrap(), read);
    // a span is held to the tolerance before what it owes the joint is added, as in the
    // build: a box so wide that a bound is past the tolerance makes no net unreadable
    let pad = |i: Ivl| Ivl::new(i.lo - tol, i.hi + tol);
    let wide = super::super::NetJoint::new(ts.mid(), LINE, true, ts, x.map(pad)).unwrap();
    let read = super::super::net::tests::stored_with(&net, vec![wide]).unwrap();
    assert!(read.bound().unwrap() > tol, "{read:?}");
    assert_eq!(super::super::net::tests::stored(&read).unwrap(), read);
    let flipped = super::super::NetJoint::new(ts.mid(), LINE, false, ts, x).unwrap();
    let e = super::super::net::tests::stored_with(&net, vec![flipped]).unwrap_err();
    assert!(
        matches!(e, super::super::NetError::NotProved { .. }),
        "{e:?}"
    );
    // the flat plate's round is the quarter cylinder about (t, r, r)
    let above = [Approach::Above, Approach::Above];
    for t in [0.31, 0.45, 0.5, 0.55, 0.69] {
        for v in [0.0, 0.3, 0.7, 1.0] {
            let [_, y, z] = net.net().point([t, v], above).unwrap();
            let d = ((y - R) * (y - R) + (z - R) * (z - R)).sqrt();
            assert!((d - R).abs() <= 2.0 * tol, "{t} {v}: {d}");
        }
    }
}

/// Measuring each unknown by how far it moves its foot, the contraction is the same
/// whatever unit a support's parameter is in, and the rows' sums are not (PF543).
#[test]
fn the_scaled_contraction_does_not_depend_on_a_parameters_unit() {
    // a system's Jacobian by columns, and `I - C F'` in units where it contracts evenly
    let columns = [
        [1.0, 0.0, 0.0, 0.5],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.6, 0.8, 0.0],
    ];
    let e = [[0.0625; 4]; 4];
    // the first unknown counted in units `k` times as long
    let with_unit = |k: f64| {
        let mut c = columns.map(|c| c.map(Ivl::from));
        c[0] = c[0].map(|x| x * Ivl::from(k));
        let mut m = e.map(|r| r.map(Ivl::from));
        for j in 1..4 {
            m[0][j] = m[0][j] / Ivl::from(k);
            m[j][0] = m[j][0] * Ivl::from(k);
        }
        (c, m)
    };
    for k in [0.0009765625, 1.0, 1024.0] {
        let (c, m) = with_unit(k);
        let d = super::foot_scales(&c).unwrap();
        let n = scx_algo::krawczyk::scaled_contraction(&m, &d);
        assert!((0.25..0.25 + 1e-12).contains(&n), "{k}: {n}");
        let plain = scx_algo::krawczyk::scaled_contraction(&m, &[1.0; 4]);
        assert!(k == 1.0 || plain > 1.0, "{k}: {plain}");
    }
    // an unknown that moves nothing has no scale
    let (mut c, _) = with_unit(1.0);
    c[2] = [Ivl::from(0.0); 4];
    assert!(super::foot_scales(&c).is_none());
}

/// Row PF1988: a joint met where the round leaves its edge (the spine a NURBS line ending at
/// `x = 1/2`, on the plate's knot line) is placed on the spine's end, which the net cuts at
/// too, not at the middle of its crossing's box a few ulps beside it: the net across it then
/// has no sliver span between the two, which the intersector cannot link through (the
/// spline prism's top rim mitre on a support continued past its side, G1R).
#[test]
fn a_joint_met_at_the_spine_s_end_is_placed_on_it() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::NurbsCurve;

    use super::super::NetFit;

    let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.5]).unwrap();
    let spine = NurbsCurve::new(kv, vec![[0.0, R, R], [0.5, R, R]], None).unwrap();
    for bend in [0.0, 1e-6, -1e-6] {
        let b = Blend::new(
            [
                Support::new(Arc::new(plate(bend)), Side::Front, rail()),
                Support::new(Arc::new(wall()), Side::Front, rail()),
            ],
            Curve::Nurbs(Arc::new(spine.clone())),
            Size::Constant(Length::from_mm(R)),
            Section::Circle,
        )
        .unwrap();
        let seed = [Point2::new(0.5, (R + 1.0) / 3.0), Point2::new(0.5, -R)];
        let Ok(j) = b.rail_joint(LINE, 0.5, seed, 1.0) else {
            // a crease too long for one box is refused by name, never placed off its end
            continue;
        };
        if holds(j.net.over().0, 0.5, 0.5) {
            assert_eq!(j.t, 0.5, "{bend}: the joint is on the spine's end");
        }
        let along = Extent1d::new(0.3, 0.7).unwrap();
        let net = b
            .to_nurbs_across(
                along,
                &[j.net],
                &[],
                1e-7,
                NetFit::Exact,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        let shortest = net
            .spans()
            .iter()
            .map(|s| s.along().length())
            .fold(f64::INFINITY, f64::min);
        assert!(shortest > 1e-9, "{bend}: a sliver span {shortest}");
    }
}

/// The blend of [`blend`] on `plate` in place of the creased one.
fn blend_on(plate: Surface) -> Blend {
    let spine = Curve::Line(Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    Blend::new(
        [
            Support::new(Arc::new(plate), Side::Front, rail()),
            Support::new(Arc::new(wall()), Side::Front, rail()),
        ],
        spine,
        Size::Constant(Length::from_mm(R)),
        Section::Circle,
    )
    .unwrap()
}

/// The flat plate `z = 0`, `y` in `[-1, 2]`, with columns at `x = 0, 1/2, 3/2` and `u`
/// knots `k - s/2, k, k + s/2` (t2's 1218zz3 reproducer): `u` runs at `s` per unit of `x`
/// below `k` and at `s / 2` above, the line `u = k` at `x = 1/2`.
fn shifted_plate(k: f64, s: f64) -> Surface {
    let mut pts = Vec::new();
    for x in [0.0, 0.5, 1.5] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let (a, b) = (k - 0.5 * s, k + 0.5 * s);
    let u = KnotVector::new(1, vec![a, a, k, b, b]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A rail that crosses its plate's knot line at `x = 1/2` crosses it whatever the line's
/// knot and the parameter's scale (t2 1218zz3, row PF5537): translated to `k = 2e6`, or
/// compressed to `s = 1e-6`, the crossed unknown's rate is `s` below and `s / 2` above, of
/// one strict sign on both pieces, so the rail does not run along the line and the joint
/// is proved there.
#[test]
fn a_translated_or_compressed_crossing_is_still_crossed() {
    for (k, s) in [(0.5, 1.0), (2.0e6, 1.0), (0.5, 1.0e-6)] {
        let b = blend_on(shifted_plate(k, s));
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: k,
        };
        let seed = [Point2::new(k, (1.0 + R) / 3.0), Point2::new(0.5, -R)];
        assert!(!b.runs_along(line, 0.5, seed), "k {k} s {s}: along");
        let j = b
            .rail_joint(line, 0.5, seed, 1.0)
            .unwrap_or_else(|e| panic!("k {k} s {s}: {e}"));
        assert!((j.t - 0.5).abs() < 1e-6, "k {k} s {s}: {}", j.t);
    }
}

/// The flat plate `z = 0`, `y` in `[-1, 2]`, degree two in `u` on knots `K, K + 1` and one
/// in `v` (t2's 1218zz89 reproducer): with `s = u - K` the plate's `x` is `3s / 2` and its
/// knot line `v = 1/2` the parabola `y = R + (1 - 3s)^2 / 32`, which the rail `y = R` touches
/// at `x = 1/2` (`s = 1/3`) for every `K`. The middle rows' offsets from `R` are exact in
/// binary64.
fn translated_touch_plate(k: f64) -> Surface {
    let mut pts = Vec::new();
    for (x, mid) in [
        (0.0, R + 1.0 / 32.0),
        (0.75, R - 1.0 / 16.0),
        (1.5, R + 1.0 / 8.0),
    ] {
        for y in [-1.0, mid, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let u = KnotVector::new(2, vec![k, k, k, k + 1.0, k + 1.0, k + 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 3, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A rail touching a knot line is not crossed to first order whatever the other parameter's
/// translation (t2 1218zz89, row PF5562), as a translated crossing stays crossed: from the
/// first station's feet (as `march_run` reads them), each piece's rate is enclosed over the
/// station's proved box projected onto the piece's side of the line, so the touch's true
/// zero rate stays in it. Read at the station's point in `f64`, the rates at `K >= 1000`
/// excluded zero (at `K = 2e6`, `[1.32256, 1.32325] 1e-11` below and
/// `[7.65688, 7.66093] 1e-12` above) and the rail was taken as crossing, where the joint is
/// not provable.
#[test]
fn a_translated_touch_is_not_crossed_to_first_order() {
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::V,
        knot: 0.5,
    };
    for k in [0.0, 1000.0, 10000.0, 100_000.0, 2.0e6] {
        let b = blend_on(translated_touch_plate(k));
        let seed = [Point2::new(k + 1.0 / 3.0, 0.5), Point2::new(0.5, -R)];
        let first = b
            .station_from(0.5, seed)
            .unwrap_or_else(|e| panic!("K {k}: {e}"));
        assert!(b.runs_along(line, 0.5, first.uv()), "K {k}: crossed");
    }
}

/// The bilinear plate whose knot line `v = 1/2` is the straight `y = R - 1e-12`, just below
/// the rail `y = R` and parallel to it (t2 1218zz89, row PF5562): the piece above reads the
/// rail at constant `v`, and the piece below, its feet's `v` projected onto the line, holds
/// no strict sign either (read past the line, its rate was about `-1.95e-13`). No joint is
/// provable, so the run is the sampled trace's.
#[test]
fn a_rail_parallel_to_a_knot_line_takes_the_sampled_run() {
    let mut pts = Vec::new();
    for x in [0.0, 1.0] {
        for y in [-1.0 - x, R - 1e-12, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(2, 3, pts).unwrap(), None).unwrap();
    let b = blend_on(Surface::Nurbs(Arc::new(n)));
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::V,
        knot: 0.5,
    };
    let seed = [Point2::new(0.5, 0.5), Point2::new(0.5, -R)];
    let first = b.station_from(0.5, seed).unwrap();
    assert!(b.runs_along(line, 0.5, first.uv()));
}

/// A rail read a little off its crossing, within the pin's on-knot margin of the line, so
/// that one piece's station stands past the line on that piece's polynomial continued (row
/// PF5562): at `t = 1/2 + d` the piece below has its foot at `k + s d`, past the line, and
/// the piece above at `k + s d / 2`; at `t = 1/2 - d` the piece above is the one past it.
/// Each piece's rate is read on its own side of the line (the foot past it moved onto the
/// line, the piece's end): `s` below and `s / 2` above, of one strict sign, so the rail still
/// crosses and the joint is proved at `x = 1/2`.
#[test]
fn a_crossing_read_with_one_piece_past_the_line_is_still_crossed() {
    for (k, s) in [(0.5, 1.0), (2.0e6, 1.0), (0.5, 1.0e-3)] {
        let b = blend_on(shifted_plate(k, s));
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: k,
        };
        // within the margin `1e-9 (1 + |k|)` in `u`
        let d = 0.25e-9 * (1.0 + k.abs()) / s;
        for t in [0.5 + d, 0.5 - d] {
            let seed = [
                Point2::new(k + s * (t - 0.5), (1.0 + R) / 3.0),
                Point2::new(t, -R),
            ];
            assert!(!b.runs_along(line, t, seed), "k {k} s {s} t {t}: along");
            let j = b
                .rail_joint(line, t, seed, 1.0)
                .unwrap_or_else(|e| panic!("k {k} s {s} t {t}: {e}"));
            assert!((j.t - 0.5).abs() < 1e-6, "k {k} s {s} t {t}: {}", j.t);
        }
    }
}

/// The flat plate `z = 0`, `y` in `[-1, 2]`, degree two in `u = x` and one in `v`, whose
/// knot line `v = 1/2` is the parabola `y = R + a (1 - 2x)^2`: the rail `y = R` touches it
/// at `x = 1/2` and (for `a > 0`) leaves it below on both sides; `a = 0` lays the line along
/// the rail.
fn touched_plate(a: f64) -> Surface {
    let mut pts = Vec::new();
    for (x, mid) in [(0.0, R + a), (0.5, R - a), (1.0, R + a)] {
        for y in [-1.0, mid, 2.0] {
            pts.push([x, y, 0.0]);
        }
    }
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 3, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A rail on a knot line whose crossed unknown has no first-order rate runs along it as far
/// as a first-order reading tells (row PF5537): no joint is provable there, whether the
/// rail stays on the line (`a = 0`) or leaves it at second order (`a = 0.1`, the foot's `v`
/// is `(1 + R) / (2 + 2 R + 2 a (1 - 2t)^2)` below, `1/2` only at `t = 1/2`). The trace
/// takes such a run sampled (`Owed::TraceAlongKnot`) rather than reading one piece.
#[test]
fn a_rail_touching_a_knot_line_is_not_crossed_to_first_order() {
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::V,
        knot: 0.5,
    };
    for a in [0.0, 0.1] {
        let b = blend_on(touched_plate(a));
        let seed = [Point2::new(0.5, 0.5), Point2::new(0.5, -R)];
        assert!(b.runs_along(line, 0.5, seed), "a {a}");
        assert!(b.rail_joint(line, 0.5, seed, 1.0).is_err(), "a {a}");
        // off the touching point the departing rail crosses nothing: its foot is below
        if a > 0.0 {
            let s = b.station_from(0.3, seed).unwrap();
            let v = s.uv()[0].y;
            let want = (1.0 + R) / (2.0 + 2.0 * R + 2.0 * a * 0.16);
            assert!((v - want).abs() < 1e-12, "{v} vs {want}");
        }
    }
}

/// A chamfer held from the edge ([`Size::Chords`], row `PF5145`) between the wall `y = 0` and
/// the round top of the unit cylinder about `(x, 0, -1)`, meeting along the spine `(t, 0, 0)`:
/// each foot stands its distance along its face's section by the plane `x = t`, so the foot on
/// the round is at angle `d1` from the top, `(t, sin d1, cos d1 - 1)`, and the wall's `d2` below
/// the edge, `(t, 0, -d2)`. Row `PF5609`: from a start `delta` along the run (each foot's root at
/// `t + delta`, as a trace seeds from its last station), or along the round's section, Newton
/// held the held distances fixed over each step and, on a section turned 2 rad or more, did not
/// settle (residuals to 1.3, the proof `Undecided`); with their change in its Jacobian both arms
/// settle at the root Newton reaches from the rails, to 1e-12.
#[test]
fn a_held_chamfer_on_a_round_settles_from_a_start_along_the_run() {
    use core::f64::consts::FRAC_PI_2;
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use crate::Cylinder;

    let x = Vec3::new(-1.0, 0.0, 0.0);
    let f = Frame::new(Point3::new(0.0, 0.0, -1.0), x, Vec3::new(0.0, -1.0, 0.0)).unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let spine = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let t = 0.3;
    for (d1, d2, held_true) in [(1.0, 0.5, true), (2.0, 0.5, false), (2.5, 1.0, false)] {
        // the rails near the feet: the round's u runs from (x, -1, -1), the top a quarter turn
        // on (u is not its angle, but near it), its v along -x; the wall's v runs down
        let on_round = Point2::new(FRAC_PI_2 + d1, 0.0);
        let rail_round = Curve2::Line(Line2::new(on_round, Vec2::new(0.0, -1.0)).unwrap());
        let rail_wall =
            Curve2::Line(Line2::new(Point2::new(0.0, d2), Vec2::new(1.0, 0.0)).unwrap());
        let b = Blend::new(
            [
                Support::new(Arc::new(round.clone()), Side::Front, rail_round),
                Support::new(Arc::new(wall()), Side::Front, rail_wall),
            ],
            spine.clone(),
            Size::Chords([Length::from_mm(d1), Length::from_mm(d2)]),
            Section::Chord,
        )
        .unwrap();
        let truth = [
            Point3::new(t, sin(d1), cos(d1) - 1.0),
            Point3::new(t, 0.0, -d2),
        ];
        let rails = [
            b.supports()[0].rail().point(t),
            b.supports()[1].rail().point(t),
        ];
        let from_rails = b.feet_from(t, rails).unwrap();
        let root = from_rails.uv;
        // the length's quadrature (eight Gauss nodes over the chord, `section_arc`) holds a
        // section turned 1 rad to 1e-10, one turned 2 rad to 3e-5 only: the truth is asserted
        // at 1 rad, the root reached from the rails at each
        if held_true {
            for (got, want) in from_rails.feet.iter().zip(&truth) {
                assert!((*got - *want).length() <= 1e-9, "{got:?} vs {want:?}");
            }
        }
        for delta in [0.02, 0.05, 0.1, 0.2, 0.5] {
            let [r1, r2] = root;
            let starts = [
                // both feet `delta` along the run
                [
                    Point2::new(r1.x, r1.y - delta),
                    Point2::new(r2.x + delta, r2.y),
                ],
                // the foot on the round `delta` along its section, toward the top
                [Point2::new(r1.x - delta, r1.y), r2],
            ];
            for seed in starts {
                let sampled = b.feet_from(t, seed).unwrap();
                let proved = b.station_from(t, seed).unwrap();
                // at the rounding of the length rows, |e|^2 up to 4
                assert!(
                    sampled.residual <= 16.0 * f64::EPSILON,
                    "{d1} {delta}: {}",
                    sampled.residual
                );
                assert_eq!(proved.feet(), sampled.feet, "{d1} {delta}");
                for (got, want) in sampled.feet.iter().zip(&from_rails.feet) {
                    let off = (*got - *want).length();
                    assert!(off <= 1e-12, "{d1} {delta}: {got:?} vs {want:?}");
                }
            }
        }
    }
}

/// Row PF5622: a chamfer held from the edge rolled off a unit round onto the plane tangent to
/// it along the seam 0.5 rad from the edge (F20 of hell.sc rolls off its wall onto the plane
/// F2 so): the foot's distance runs 0.5 over the round to the seam and on along the plane.
/// Held 0.5 the foot stands on the seam itself, a rolled-on piece's first station, where the
/// second leg's chord is none: the station is proved from the foot there and from starts a
/// few ulps off it along and across the seam, each at the same feet, both arms; held 1.0 the
/// foot stands 0.5 along the plane, the truth.
#[test]
fn a_held_chamfer_rolled_onto_a_plane_is_solved_on_its_seam_as_off_it() {
    use core::f64::consts::FRAC_PI_2;
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use super::super::RolledOff;
    use crate::Cylinder;

    let x = Vec3::new(-1.0, 0.0, 0.0);
    let f = Frame::new(Point3::new(0.0, 0.0, -1.0), x, Vec3::new(0.0, -1.0, 0.0)).unwrap();
    let round = Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let th = 0.5_f64;
    let (s, c) = (sin(th), cos(th));
    let seam_at = Point3::new(0.0, s, c - 1.0);
    // the plane tangent to the round along the seam, its u along x, its v on from the seam
    let fp = Frame::new(seam_at, Vec3::new(0.0, s, c), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let plane = Surface::Plane(Plane::new(fp));
    let seam = Curve::Line(Line::new(seam_at, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let spine = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let t = 0.3;
    let d2 = 0.5;
    let rail_wall = Curve2::Line(Line2::new(Point2::new(0.0, d2), Vec2::new(1.0, 0.0)).unwrap());
    let held = |d1: f64| {
        let along = d1 - th;
        let rail_plane =
            Curve2::Line(Line2::new(Point2::new(0.0, along), Vec2::new(1.0, 0.0)).unwrap());
        let lead = RolledOff {
            surface: Arc::new(round.clone()),
            seam: seam.clone(),
            span: [-10.0, 10.0],
            seed: Point2::new(FRAC_PI_2 + th, -t),
            past: None,
        };
        Blend::new(
            [
                Support::new(Arc::new(plane.clone()), Side::Front, rail_plane).led_by(lead),
                Support::new(Arc::new(wall()), Side::Front, rail_wall.clone()),
            ],
            spine.clone(),
            Size::Chords([Length::from_mm(d1), Length::from_mm(d2)]),
            Section::Chord,
        )
        .unwrap()
    };
    let wall_foot = Point3::new(t, 0.0, -d2);
    // held 1.0: 0.5 over the round and 0.5 on along the plane
    let b = held(1.0);
    let rails = [
        b.supports()[0].rail().point(t),
        b.supports()[1].rail().point(t),
    ];
    let got = b.station_from(t, rails).unwrap();
    let truth = [
        seam_at + Vec3::new(t, 0.0, 0.0) + Vec3::new(0.0, c, -s) * 0.5,
        wall_foot,
    ];
    for (g, w) in got.feet().iter().zip(&truth) {
        assert!((*g - *w).length() <= 1e-9, "{g:?} vs {w:?}");
    }
    // held 0.5: the foot on the seam, from the seam and a few ulps either side of it
    let b = held(th);
    let truth = [seam_at + Vec3::new(t, 0.0, 0.0), wall_foot];
    let on = Point2::new(t, 0.0);
    let ulps = 1e-14;
    for off in [
        Vec2::new(0.0, 0.0),
        Vec2::new(0.0, ulps),
        Vec2::new(0.0, -ulps),
        Vec2::new(ulps, 0.0),
        Vec2::new(-ulps, ulps),
    ] {
        let seed = [on + off, Point2::new(t, d2)];
        let proved = b
            .station_from(t, seed)
            .unwrap_or_else(|e| panic!("{off:?}: {e:?}"));
        let sampled = b.feet_from(t, seed).unwrap();
        assert_eq!(proved.feet(), sampled.feet, "{off:?}");
        for (g, w) in proved.feet().iter().zip(&truth) {
            assert!((*g - *w).length() <= 1e-12, "{off:?}: {g:?} vs {w:?}");
        }
    }
}

/// Row PF5622 (t2 1218zzA0): a chamfer held from the edge rolled off a plane onto the unit
/// cylinder tangent to it along the seam, its foot `th` round the cylinder past the seam. The
/// second leg's slope reads both its end tangents along one traversal: sensed by their dot
/// with each other, the foot's turned back past a quarter turn (1.58 rad: the foot 1.8e-3 off
/// its held length). The foot is asserted on both sides of `pi/2`, with the cylinder's
/// parameter sense either way, from a seed 0.001 short of it, both arms: within 1e-6 of the
/// circle's point, the length's eight-node quadrature over a turn of 1.6 rad.
#[test]
fn a_held_chamfer_rolled_past_a_quarter_turn_keeps_its_section_s_sense() {
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use super::super::RolledOff;
    use crate::Cylinder;

    let [x, y, z] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let c = Point3::new(1.0, -0.5, 0.0);
    let a = Point3::new(1.0, 0.0, 0.0);
    let lead_plane = Surface::Plane(Plane::new(Frame::new(a, x, y).unwrap()));
    let side = Surface::Plane(Plane::new(Frame::new(c, y, z).unwrap()));
    let spine = Curve::Line(Line::new(c, z).unwrap());
    // the cylinder's normal either way, and its angle run either way about its axis
    for (sense, axis) in [
        (Sense::Forward, z),
        (Sense::Reversed, z),
        (Sense::Forward, -z),
        (Sense::Reversed, -z),
    ] {
        let f = Frame::new(Point3::ORIGIN, axis, x).unwrap();
        let cyl = Cylinder::new(f, Length::from_mm(1.0), sense).unwrap();
        for th in [1.0, 1.56, 1.58] {
            let lead = RolledOff {
                surface: Arc::new(lead_plane.clone()),
                seam: Curve::Line(Line::new(a, z).unwrap()),
                span: [-1.0, 1.0],
                seed: Point2::new(0.0, 0.0),
                past: None,
            };
            let b = Blend::new(
                [
                    Support::new(Arc::new(Surface::Cylinder(cyl)), Side::Front, rail())
                        .led_by(lead),
                    Support::new(Arc::new(side.clone()), Side::Front, rail()),
                ],
                spine.clone(),
                Size::Chords([Length::from_mm(0.5 + th), Length::from_mm(0.5)]),
                Section::Chord,
            )
            .unwrap();
            let want = Point3::new(cos(th), sin(th), 0.0);
            let at = cyl.invert(want, None).foot().at;
            let seed = [Point2::new(at.x - 0.001, at.y), Point2::new(0.0, -0.5)];
            let sampled = b.feet_from(0.0, seed).unwrap();
            let proved = b
                .station_from(0.0, seed)
                .unwrap_or_else(|e| panic!("{sense:?} {axis:?} {th}: {e:?}"));
            assert_eq!(proved.feet(), sampled.feet, "{sense:?} {axis:?} {th}");
            let [f1, f2] = sampled.feet;
            assert!(
                (f1 - want).length() <= 1e-6,
                "{sense:?} {axis:?} {th}: {f1:?}"
            );
            assert!(
                ((f2 - c).length() - 0.5).abs() <= 1e-12,
                "{sense:?} {axis:?} {th}: {f2:?}"
            );
        }
    }
}

/// Compare the factored cylinder derivative on a box to the general
/// surface formula at individual points, including an almost focal
/// offset. The same input arc is used across a seam on its extension.
#[test]
fn the_offset_tangent_covers_both_senses_of_a_turned_cylinder() {
    use scx_num::frame::Sense;
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(2., -5., 7.),
        Vec3::new(3., 2., 1.),
    )
    .unwrap();
    for sense in [Sense::Forward, Sense::Reversed] {
        let cylinder = crate::Cylinder::new(frame, Length::from_mm(4.7), sense).unwrap();
        let surface = Surface::Cylinder(cylinder);
        let sign = -sense.sign();
        for near in [-9., 0., 3., 10., 16., 24.] {
            let patch = Patch::at(&surface, Point2::new(near, 0.)).unwrap();
            let u = Ivl::new(near - 0.01, near + 0.01);
            for r in [2., 4.69999, 5.] {
                let radius = Ivl::from(r);
                let over = super::offset_tangent(&cylinder, near, sign, radius, u).unwrap();
                for x in [u.lo, near, u.hi] {
                    let j = patch.jet(Ivl::from(x), Ivl::from(0.)).unwrap();
                    let f = super::foot(&j, sign);
                    let at = f.su + f.mu * radius;
                    for (a, b) in [(over.x, at.x), (over.y, at.y), (over.z, at.z)] {
                        assert!(a.is_finite() && a.lo <= b.hi && b.lo <= a.hi);
                    }
                }
            }
        }
    }
}

/// Row `PF7364`: each entry of the system as a distance: a foot 0.5 from the spine's point and held
/// at 1 is 0.5 off, one 0.25 off the station's plane is that at any length of the plane's normal,
/// the squares of which leave the range here. With no direction there is no distance.
#[test]
fn what_is_left_of_a_station_is_a_distance() {
    let held = Size::Chords([Length::from_mm(1.0); 2]);
    let f = [0.0, (0.25 - 1.0) / 2.0, 0.0, 0.0];
    assert_eq!(left(&held, f, [1.0, 1.0], Vec3::X), Some(0.5));
    let ball = Size::Constant(Length::from_mm(1.0));
    for speed in [1e-200, 1.0, 1e200] {
        let d = Vec3::new(3.0, 0.0, -4.0) * speed;
        let off = left(&ball, [0.0, 0.0, 0.0, 1.25 * speed], [1.0, 1.0], d).unwrap();
        assert!((off - 0.25).abs() < 1e-15, "{speed}: {off}");
    }
    for x in [0.0, f64::INFINITY, f64::NAN] {
        let d = Vec3::new(x, 0.0, 0.0);
        assert_eq!(left(&ball, [0.0; 4], [1.0, 1.0], d), None, "{x}");
    }
}
