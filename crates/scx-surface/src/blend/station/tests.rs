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
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Blend, KnotLine, SeamVertex, Section, Side, Size, Support};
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
        let (centre, region) = super::centre_over(&b, ts, x, radius, super::Held::Read).unwrap();
        let ov = super::over_box(&b, ts, x, radius, super::Held::Read).unwrap();
        let value = super::system_over(&b, ts, Approach::Above, x, super::Held::Read)
            .unwrap()
            .0;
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
            on: [None; 2],
            fin: Sense::Reversed,
            vertex: None,
            before: None,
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
                on: [None; 2],
                fin: Sense::Forward,
                vertex: None,
                before: None,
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

/// Row PF5703 (t2 1218zzEJ): a held chamfer asked past its wedge tapers on the face its chord
/// touches. A unit cylinder about `z` and a plane through the spine `x = 1, y = 0` along `z`,
/// the plane leaving the edge along `F_2 - c` with `F_1 = (cos 0.2, sin 0.2)` and `F_2 = F_1 -
/// 0.6 (-sin 0.2, cos 0.2)` on the cylinder's tangent line at `F_1`: asked twice the sections'
/// lengths there, `(0.4, 0.8037)`, the chord touches the cylinder at `F_1` at half of each,
/// both arms, from the feet themselves. Scored in millimetres the plane's shortfall outweighed
/// its clearance (scores `-0.2` and `-0.372`), the plane was picked and both calls settled
/// with the cylinder's foot at `-0.4` rad and the plane's at `-2 (F_2 - c)`, across the edge.
/// At 1.01 times the asks (the control) the same feet.
#[test]
fn a_held_chamfer_asked_past_its_wedge_tapers_on_the_face_it_touches() {
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use crate::Cylinder;

    let th = 0.2;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let c = Point3::new(1.0, 0.0, 0.0);
    let f1 = Point3::new(cos(th), sin(th), 0.0);
    let f2 = f1 - Vec3::new(-sin(th), cos(th), 0.0) * 0.6;
    let reach = (f2 - c).length();
    let u = (f2 - c) * (1.0 / reach);
    let plane = Surface::Plane(Plane::new(Frame::new(c, u.cross(z), u).unwrap()));
    let f = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let cyl = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
    let spine = Curve::Line(Line::new(c, z).unwrap());
    let seed = [cyl.invert(f1, None).foot().at, Point2::new(reach, 0.0)];
    for scale in [2.0, 2.02] {
        let b = Blend::new(
            [
                Support::new(Arc::new(Surface::Cylinder(cyl)), Side::Front, rail()),
                Support::new(Arc::new(plane.clone()), Side::Front, rail()),
            ],
            spine.clone(),
            Size::Chords([Length::from_mm(scale * th), Length::from_mm(scale * reach)]),
            Section::Chord,
        )
        .unwrap()
        .narrowing_to([true; 2]);
        let sampled = b.feet_from(0.0, seed).unwrap();
        let proved = b
            .station_from(0.0, seed)
            .unwrap_or_else(|e| panic!("{scale}: {e:?}"));
        assert_eq!(proved.feet(), sampled.feet, "{scale}");
        for (got, want) in sampled.feet.iter().zip([f1, f2]) {
            assert!(
                (*got - want).length() <= 1e-9,
                "{scale}: {got:?} vs {want:?}"
            );
        }
    }
}

/// Row PF5703 (t2 1218zzEU): the wedge's turn is the sections' where they leave the edge. A unit
/// cylinder about `z` (its `u = 0` at `+y`) and a plane leaving it at `c = (1, 0)` along `v =
/// (a, -1)`, asked a quarter turn round the cylinder and `|v|` along the plane: the chord's
/// clearance from the cylinder, `(1 + a s) cos(pi s / 2) - s sin(pi s / 2) - 1` at fraction `s`,
/// falls to zero at 0.3198 for `a = 0.99` (0.3224 for `a = 1`), so the chamfer tapers there.
/// Seeded at the full-size feet the feet's chords turned the other way about the spine (their
/// turn reverses at `s = 4 atan(a) / pi`), both normals turned with it, the clearance read `+2`
/// and both arms accepted the full size; seeded at 0.32 they tapered. Each seed now gives the
/// taper, both arms, and `a = 1.01` (the control) the same from either seed. With the
/// quarter turn asked at the length's own quadrature of it, `1.5707960137538457` against `a =
/// 1`'s plane, the wedge was not read at the full-size root and the root was accepted as it
/// stood: it tapers too.
#[test]
fn a_held_chamfer_s_wedge_turns_as_its_sections_leave_the_edge() {
    use core::f64::consts::FRAC_PI_2;

    let cases = [
        (0.99, FRAC_PI_2, Some(0.319_771)),
        (1.0, FRAC_PI_2, Some(0.322_435)),
        (1.0, 1.570_796_013_753_845_7, Some(0.322_435)),
        (1.01, FRAC_PI_2, None),
    ];
    for (a, quarter, want) in cases {
        let fractions = [1.0, 0.32].map(|seed| {
            let fraction = round_and_plane(a, quarter, 1.0, seed)
                .unwrap_or_else(|e| panic!("{a} {seed}: {e}"));
            assert!(fraction < 0.99, "{a} {seed}: full size {fraction}");
            if let Some(want) = want {
                assert!((fraction - want).abs() <= 1e-6, "{a} {seed}: {fraction}");
            }
            fraction
        });
        assert!(
            (fractions[0] - fractions[1]).abs() <= 1e-12,
            "{a}: {fractions:?}"
        );
    }
}

/// t2 1218zzEU's fixture ([`a_held_chamfer_s_wedge_turns_as_its_sections_leave_the_edge`]): the
/// unit cylinder about `Z` (frame X along `+Y`, forward), the spine `Line::new(c, Z * speed)`
/// from `c = (1, 0, 0)`, the plane through `c` and `c + v`, `v = (a, -1, 0)`, square to `u x Z`
/// (`u` along `v`), asked `(quarter, |v|)`, from the seed fraction `seed` (the cylinder's foot at
/// `((seed - 1) pi / 2, 0)`, the plane's at `((seed - 1) |v|, 0)`) at `t = 0`: the plane's foot's
/// fraction `|F_2 - c| / |v|` where both arms agree on the feet, else the error of either.
fn round_and_plane(a: f64, quarter: f64, speed: f64, seed: f64) -> Result<f64, String> {
    match round_and_plane_arms(a, quarter, speed, seed) {
        [Ok(sampled), Ok(proved)] if sampled == proved => Ok(sampled),
        arms => Err(format!("{arms:?}")),
    }
}

/// [`round_and_plane`]'s blend and seed, its faces tangent at both ends of its link.
fn round_and_plane_blend(a: f64, quarter: f64, speed: f64, seed: f64) -> (Blend, [Point2; 2]) {
    use core::f64::consts::FRAC_PI_2;
    use scx_num::frame::Sense;

    use crate::Cylinder;

    let z = Vec3::new(0.0, 0.0, 1.0);
    let c = Point3::new(1.0, 0.0, 0.0);
    let f = Frame::new(Point3::ORIGIN, z, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let cyl = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
    let spine = Curve::Line(Line::new(c, z * speed).unwrap());
    let v = Vec3::new(a, -1.0, 0.0);
    let reach = v.length();
    let u = v * (1.0 / reach);
    let plane = Surface::Plane(Plane::new(Frame::new(c + v, u.cross(z), u).unwrap()));
    let b = Blend::new(
        [
            Support::new(Arc::new(Surface::Cylinder(cyl)), Side::Front, rail()),
            Support::new(Arc::new(plane), Side::Front, rail()),
        ],
        spine,
        Size::Chords([Length::from_mm(quarter), Length::from_mm(reach)]),
        Section::Chord,
    )
    .unwrap()
    .narrowing_to([true; 2]);
    let at = [
        Point2::new((seed - 1.0) * FRAC_PI_2, 0.0),
        Point2::new((seed - 1.0) * reach, 0.0),
    ];
    (b, at)
}

/// [`round_and_plane`]'s fraction in each arm, sampled then proved.
fn round_and_plane_arms(
    a: f64,
    quarter: f64,
    speed: f64,
    seed: f64,
) -> [Result<f64, super::super::StationError>; 2] {
    let (b, at) = round_and_plane_blend(a, quarter, speed, seed);
    let (c, reach) = (Point3::new(1.0, 0.0, 0.0), Vec3::new(a, -1.0, 0.0).length());
    [
        b.feet_from(0.0, at).map(|n| n.feet[1]),
        b.station_from(0.0, at).map(|s| s.feet()[1]),
    ]
    .map(|f| f.map(|f| (f - c).length() / reach))
}

/// Row PF5703 (t2 1218zzFG): the wedge's turn is read in the heading's direction alone and
/// its sign kept wherever its reads resolve it. On the 45 deg fixture at `a = 0.99` with the
/// quadrature's ask, a spine of speed 1.3e-12 read a turn of 9.2e-13 through `C'` itself, took
/// the sections' bend for it, turned both normals and stood full size from seed 1 (a
/// clearance of -2 through the round; seed 0.32 was `Undecided`); and at speed 1 with `a =
/// 2^-41` the turn, -4.6e-13, was under the fixed in-line bound and full size was accepted
/// the same way. Both seeds taper, both arms: at 0.319771 on the slow spine, and short of
/// full size at `a = 2^-41` (its taper, about `0.357 a`, is under the rounding of the feet:
/// a root within `1e-6` of the edge, or refused).
#[test]
fn a_held_chamfer_s_wedge_turn_is_kept_wherever_it_is_resolved() {
    let quarter = 1.570_796_013_753_845_7;
    for seed in [1.0, 0.32] {
        let slow = round_and_plane(0.99, quarter, 1.3e-12, seed).unwrap();
        assert!((slow - 0.319_771).abs() <= 1e-6, "{seed}: {slow}");
        for arm in round_and_plane_arms(f64::from_bits((1023 - 41) << 52), quarter, 1.0, seed) {
            assert!(arm.as_ref().map_or(true, |f| *f <= 1e-6), "{seed}: {arm:?}");
        }
    }
}

/// Row PF5703 (t2 1218zzFG, ruling D75 b): the run-out's limit is the taper's, from the side
/// the wedge approaches on. The 45 deg fixture with the plane turned towards the round's
/// tangent plane, `a` down to 0: the wedge outside the round narrows to its tangent plane and
/// the chamfer tapers with it, its fraction `0.3566 a` to first order, the same from either
/// seed in both arms; at `a = 0` the faces are tangent all along the spine, no wedge
/// approaches and the sections' bend alone (which puts the wedge inside the round) decides
/// nothing: `Undecided` in both arms from either seed, where full size was accepted.
#[test]
fn a_held_chamfer_tapers_to_nothing_as_its_faces_turn_tangent() {
    use super::super::StationError;

    let quarter = 1.570_796_013_753_845_7;
    for a in [0.1, 1e-2, 1e-4] {
        let fractions = [1.0, 0.32].map(|seed| round_and_plane(a, quarter, 1.0, seed).unwrap());
        for f in fractions {
            assert!((f / a - 0.3566).abs() <= 2e-3, "{a}: {fractions:?}");
        }
        assert!(
            (fractions[0] - fractions[1]).abs() <= 1e-12,
            "{a}: {fractions:?}"
        );
    }
    for seed in [1.0, 0.32] {
        for arm in round_and_plane_arms(0.0, quarter, 1.0, seed) {
            assert!(
                matches!(arm, Err(StationError::Undecided { residual: None, .. })),
                "{seed}: {arm:?}"
            );
        }
    }
}

/// Row PF5703 (ruling D75's scope): only on a link its faces turn tangent at an end of is a
/// held chamfer narrowed. The plane turned to `a = 1.5`, where the chord at full size runs through the round
/// and still passes the edge on the wedge's side: named so at either end it narrows to 0.439155 of its asks, the station said
/// to; named at none it stands its whole distances (D59, D70) and the chord is refused.
#[test]
fn a_held_chamfer_narrows_only_on_a_link_with_a_tangent_end() {
    use scx_num::budget::{Budget, Stop};

    let quarter = 1.570_796_013_753_845_7;
    let (b, at) = round_and_plane_blend(1.5, quarter, 1.0, 1.0);
    let reach = Vec3::new(1.5, -1.0, 0.0).length();
    let read = |ends| {
        let b = b.clone().narrowing_to(ends);
        let near = b.feet_from(0.0, at).unwrap();
        let uv = near.uv;
        let crossed = b
            .chord_crosses(0.0, uv, 1e-9, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let length = (near.feet[1] - Point3::new(1.0, 0.0, 0.0)).length();
        (length / reach, b.narrowed(0.0, uv, 1e-9), crossed)
    };
    for ends in [[true, false], [false, true], [true, true]] {
        let (f, narrowed, crossed) = read(ends);
        assert!((f - 0.439_155).abs() <= 1e-6, "{ends:?}: {f}");
        assert!(narrowed && crossed.is_none(), "{ends:?}: {crossed:?}");
    }
    let (f, narrowed, crossed) = read([false; 2]);
    assert!((f - 1.0).abs() <= 1e-9 && !narrowed, "{f}");
    assert_eq!(crossed.map(|c| c.support), Some(0));
}

/// Row PF5703 (t2 1218zzGF): a taper's root is accepted only as the wedge's limit, a touch
/// whose clearance closes as the fraction grows. The 45 deg fixture's plane turned to `a` off
/// the round's tangent plane, asked the quadrature's quarter and the plane's reach: the plane's
/// foot at fraction `s` is `(1 + a s, -s)` and the round's `(cos q s, sin q s)`, and the chord
/// is clear of the round while `(1 + a s) cos q s - s sin q s >= 1` (its far foot on the round's
/// tangent line or outside it). That clearance is zero at `s = 0` with slope `a`, so the wedge
/// opens there, and closes again at its positive root `s*` (by bisection here: 0.0071311 at `a
/// = 0.02`, `0.35657 a` to first order). From a seed at the edge (`1e-10`, `1e-8`, `1e-12` of
/// the asks) both arms settled on the zero root, both faces touched at `1e-14` to `1e-12`, and
/// accepted it; now each refuses (`Undecided`) or finds `s*`, and from seed 1 finds `s*`. The
/// bound `1e-9` covers the clearance's rounding over its slope `a` at the root.
#[test]
fn a_held_chamfer_s_zero_root_on_an_opening_wedge_is_no_limit() {
    use scx_num::fmath::cos;

    let quarter = 1.570_796_013_753_845_7;
    for (a, tiny) in [(0.02, 1e-10), (1e-3, 1e-8), (1e-4, 1e-12)] {
        let clear = |s: f64| (1.0 + a * s) * cos(quarter * s) - s * sin(quarter * s) - 1.0;
        let (mut lo, mut hi) = (a / 10.0, a);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if clear(mid) > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let truth = 0.5 * (lo + hi);
        for arm in round_and_plane_arms(a, quarter, 1.0, 1.0) {
            let f = arm.unwrap();
            assert!((f - truth).abs() <= 1e-9, "{a}: {f} vs {truth}");
        }
        for arm in round_and_plane_arms(a, quarter, 1.0, tiny) {
            assert!(
                arm.as_ref().map_or(true, |f| (f - truth).abs() <= 1e-9),
                "{a} seed {tiny}: {arm:?} vs {truth}"
            );
        }
    }
}

/// The section's length on the leaning joint's cylinder `A` ([`leaning_joint_feet`]) from the
/// spine's point at `u` to the foot at `phi`, `int_phi^u sqrt(1 + (cos(u - p) / (k cos u))^2) dp`
/// (t2 1218zzHD), by Simpson's rule on 512 panels.
fn leaning_joint_length(k: f64, u: f64, phi: f64) -> f64 {
    use scx_num::fmath::cos;
    let n = 512;
    let h = (u - phi) / f64::from(n);
    let f = |p: f64| (1.0 + (cos(u - p) / (k * cos(u))) * (cos(u - p) / (k * cos(u)))).sqrt();
    let mut sum = f(phi) + f(u);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(phi + h * f64::from(i));
    }
    sum * h / 3.0
}

/// Row PF5703 (t2 1218zzHD): the leaning joint's station near its tangent point. Two unit
/// cylinders, `A` about the x axis and `B` its mirror in the plane `x = k z` (`k = cot 15
/// deg`), meet on the ellipse `(k cos t, sin t, cos t)`; at `u = t - 3 pi / 2` a section of `A`
/// is `(x, -cos phi, sin phi)`, `x = k sin u + sin(u - phi) / (k cos u)`, and `B`'s is its
/// mirror. The chord between mirrored feet touches both faces at `phi = 0` (both feet on `y =
/// -1`, clearances `2 k sin phi (x - k sin phi) / (1 + k^2)`, closing there), and full size
/// lies just past it: at t 4.760682743564306 a 0.05 chord crosses both faces by 9.3e-10, so the
/// chamfer tapers to the touch, 0.049999990006584 of 0.05 (at t 4.808961305178468, 0.0999999622
/// of 0.1). From a seed overshooting the touch Newton picked the distances, then the taper,
/// and its settling test, comparing the taper's first step with the distances' last, returned
/// the iterate before the taper's correction, which acceptance refused (`Undecided`): from
/// the joint trace's own starts at those stations (recorded), as from seeds derived past the
/// touch. Both arms, both support orders (the tie between the two touching faces), both sides
/// and both seam placements of `B` settle at the touch: the limiting length within 1e-9 (the Simpson
/// length's own error is under 1e-12) and both clearances within 1e-12 of zero, not below.
#[test]
fn a_leaning_joint_s_chamfer_tapers_to_its_touch_from_a_seed_past_it() {
    use core::f64::consts::PI;
    use scx_num::fmath::{atan2, cos};
    use scx_num::frame::Sense;

    use crate::Cylinder;
    use scx_curve::Ellipse;

    let k = 1.0 / tan(PI / 12.0);
    let s2 = 1.0 + k * k;
    let x_axis = Vec3::new(1.0, 0.0, 0.0);
    let y_axis = Vec3::new(0.0, 1.0, 0.0);
    let z_b = Vec3::new((k * k - 1.0) / s2, 0.0, 2.0 * k / s2);
    let major = Vec3::new(k, 0.0, 1.0) * (1.0 / s2.sqrt());
    let ellipse = Ellipse::new(
        Frame::new(Point3::ORIGIN, major.cross(y_axis), major).unwrap(),
        Length::from_mm(s2.sqrt()),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    // the frame's own x and y for a cylinder about `z` with `hint`
    let axes = |z: Vec3, hint: Vec3| {
        let x = hint - z * hint.dot(z);
        let x = x * (1.0 / x.length());
        (x, z.cross(x))
    };
    let uv_on = |z: Vec3, hint: Vec3, p: Vec3| {
        let (x, y) = axes(z, hint);
        // the angle in [0, 2 pi), as the joint's faces read it (`A`'s feet near pi)
        Point2::new(atan2(p.dot(y), p.dot(x)).rem_euclid(2.0 * PI), p.dot(z))
    };
    let mirror = |p: Vec3| {
        let n = Vec3::new(1.0, 0.0, -k) * (1.0 / s2.sqrt());
        p - n * (2.0 * p.dot(n))
    };
    // the joint trace's starts at the refused stations (lean_cylinders_joint, d 0.05 and
    // 0.1, `B`'s seam on y and on x): (ask, seam, t, A's uv, B's uv)
    let traces = [
        (
            0.05,
            x_axis,
            4.760_682_743_564_306,
            [3.141_592_665_502_664_7, 3.193_115_073_414_89],
            [4.712_388_968_471_818, 0.193_115_073_414_890_04],
        ),
        (
            0.05,
            y_axis,
            4.760_682_743_564_32,
            [3.141_592_665_502_647, 3.193_115_073_414_942_7],
            [3.141_592_641_676_939, 0.193_115_073_414_942_66],
        ),
        (
            0.1,
            x_axis,
            4.808_961_305_178_468,
            [3.141_592_703_598_941_5, 3.385_810_102_315_615],
            [4.712_388_930_375_541, 0.385_810_102_315_614_97],
        ),
        (
            0.1,
            y_axis,
            4.808_961_305_178_496,
            [3.141_592_703_598_904, 3.385_810_102_315_715_7],
            [3.141_592_603_580_682, 0.385_810_102_315_715_6],
        ),
    ];
    let mut failed = Vec::new();
    for (t, ask, limit) in [
        (4.760_682_743_564_306, 0.05, 0.049_999_990_006_584),
        (4.808_961_305_178_468, 0.1, 0.099_999_962_236_628),
    ] {
        let u = t - 1.5 * PI;
        for hint_b in [y_axis, x_axis] {
            let cyl_a = Cylinder::new(
                // `A` from x = -3, as the joint's fixture puts it (its v read from there)
                Frame::new(Point3::new(-3.0, 0.0, 0.0), x_axis, y_axis).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap();
            let cyl_b = Cylinder::new(
                Frame::new(Point3::ORIGIN, z_b, hint_b).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap();
            for (order, side) in [[0, 1], [1, 0]]
                .into_iter()
                .flat_map(|o| [(o, Side::Front), (o, Side::Back)])
            {
                let surfaces = [Surface::Cylinder(cyl_a), Surface::Cylinder(cyl_b)];
                let [first, second] = order.map(|i| surfaces[i].clone());
                let b = Blend::new(
                    [
                        Support::new(Arc::new(first), side, rail()),
                        Support::new(Arc::new(second), side, rail()),
                    ],
                    Curve::Ellipse(ellipse),
                    Size::Chords([Length::from_mm(ask), Length::from_mm(ask)]),
                    Section::Chord,
                )
                .unwrap()
                .narrowing_to([true; 2]);
                // seeds past the touch: at the full size's overshoot, well past it, and
                // apart; and the joint trace's own start at this station (its `B` on the
                // seam `hint_b` puts, its `A` from x = -3), whose first taper correction the
                // settling test skipped
                let at = |phi: f64| {
                    let foot_x = k * sin(u) + sin(u - phi) / (k * cos(u));
                    Vec3::new(foot_x, -cos(phi), sin(phi))
                };
                let mut starts: Vec<(f64, [Point2; 2])> =
                    [(-1e-8, -1e-8), (-1e-3, -1e-3), (-1e-3, -5e-4)]
                        .map(|(phi, phi_b)| {
                            let seeds = [
                                uv_on(x_axis, y_axis, at(phi)) + Vec2::new(0.0, 3.0),
                                uv_on(z_b, hint_b, mirror(at(phi_b))),
                            ];
                            (t, order.map(|i| seeds[i]))
                        })
                        .to_vec();
                let traced = traces
                    .iter()
                    .filter(|(ask_at, hint, ..)| *ask_at == ask && *hint == hint_b)
                    .map(|(_, _, t_at, a, b_uv)| {
                        let seeds = [Point2::new(a[0], a[1]), Point2::new(b_uv[0], b_uv[1])];
                        (*t_at, order.map(|i| seeds[i]))
                    });
                starts.extend(traced);
                for (t, seed) in starts {
                    let arms = [
                        b.feet_from(t, seed).map(|n| n.feet),
                        b.station_from(t, seed).map(|s| s.feet()),
                    ];
                    for arm in arms {
                        let feet = match arm {
                            Ok(feet) => feet,
                            Err(e) => {
                                failed.push(format!(
                                    "t {t} hint {hint_b:?} {order:?} {side:?} {seed:?}: {e:?}"
                                ));
                                continue;
                            }
                        };
                        let a_foot = feet[order.iter().position(|i| *i == 0).unwrap()];
                        let a_foot = Vec3::new(a_foot.x, a_foot.y, a_foot.z);
                        let phi_at = atan2(a_foot.z, -a_foot.y);
                        let len = leaning_joint_length(k, t - 1.5 * PI, phi_at);
                        let gap = 2.0 * k * sin(phi_at) * (a_foot.x - k * sin(phi_at)) / s2;
                        if !((len - limit).abs() <= 1e-9 && (-1e-12..=1e-12).contains(&gap)) {
                            failed.push(format!(
                                "t {t} hint {hint_b:?} {order:?} {side:?} {seed:?}: length {len} gap {gap}"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row PF1992: a held chamfer's mirror root, behind both faces, is refused whatever the start. The
/// leaning joint's fixture (two unit cylinders at 30 degrees, `u` along the edge from the end
/// where they turn tangent, asked 0.1): the chamfer stands on `A` from the edge toward its crest
/// (`phi` falling) and on `B` as mirrored; the mirror root stands on the two surfaces run on
/// past the edge (`phi` rising), at the same lengths, its chord clear of both. Started at it,
/// each arm finds it (checked: with the edge's opening not known it is the answer) and refuses
/// it once the opening is known; started at the chamfer's own feet the chamfer is found, narrowed
/// before the touch at `u` 0.0966 and whole past it.
#[test]
fn a_held_chamfer_s_mirror_root_behind_both_faces_is_refused() {
    use core::f64::consts::PI;
    use scx_num::fmath::{atan2, cos};
    use scx_num::frame::Sense;

    use super::super::StationError;
    use crate::Cylinder;
    use scx_curve::Ellipse;

    let k = 1.0 / tan(PI / 12.0);
    let s2 = 1.0 + k * k;
    let x_axis = Vec3::new(1.0, 0.0, 0.0);
    let y_axis = Vec3::new(0.0, 1.0, 0.0);
    let z_b = Vec3::new((k * k - 1.0) / s2, 0.0, 2.0 * k / s2);
    let major = Vec3::new(k, 0.0, 1.0) * (1.0 / s2.sqrt());
    let ellipse = Ellipse::new(
        Frame::new(Point3::ORIGIN, major.cross(y_axis), major).unwrap(),
        Length::from_mm(s2.sqrt()),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let uv_on = |z: Vec3, p: Vec3| {
        let y = z.cross(y_axis);
        Point2::new(
            atan2(p.dot(y), p.dot(y_axis)).rem_euclid(2.0 * PI),
            p.dot(z),
        )
    };
    let normal = Vec3::new(1.0, 0.0, -k) * (1.0 / s2.sqrt());
    let mirror = |p: Vec3| p - normal * (2.0 * p.dot(normal));
    let cylinder = |z: Vec3| {
        let frame = Frame::new(Point3::ORIGIN, z, y_axis).unwrap();
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap())
    };
    let ask = 0.1;
    for side in [Side::Front, Side::Back] {
        let blend = Blend::new(
            [x_axis, z_b].map(|z| Support::new(Arc::new(cylinder(z)), side, rail())),
            Curve::Ellipse(ellipse),
            Size::Chords([Length::from_mm(ask); 2]),
            Section::Chord,
        )
        .unwrap();
        // the edge's middle, `u = pi / 2` at `(k, 0, 1)`, where it runs along y: into `A` is
        // along its axis, into `B` the mirror image of that
        let out = Vec3::new(0.0, 0.0, 1.0);
        let read = |b: &Blend| {
            b.clone().opening(
                2.0 * PI,
                [x_axis, mirror(x_axis)],
                [out, mirror(out)],
                [1.5 * PI, 2.5 * PI],
            )
        };
        for (u, narrows) in [
            (0.0019, true),
            (0.03, true),
            (0.06, true),
            (0.12, true),
            (0.12, false),
        ] {
            let t = 1.5 * PI + u;
            // `A`'s point at angle `phi` in the plane square to the edge at `u`
            let at = |phi: f64| {
                let x = k * sin(u) + sin(u - phi) / (k * cos(u));
                Vec3::new(x, -cos(phi), sin(phi))
            };
            // where the section from the edge has the length asked, `way` round
            let far = |way: f64| {
                let (mut lo, mut hi) = (0.0, 0.3);
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let n = 4000;
                    let len: f64 = (0..n)
                        .map(|i| {
                            let p = |i: i32| at(u + way * mid * f64::from(i) / f64::from(n));
                            (p(i + 1) - p(i)).length()
                        })
                        .sum();
                    if len < ask { lo = mid } else { hi = mid }
                }
                at(u + way * lo)
            };
            let b = blend.clone().narrowing_to([narrows, false]);
            let known = read(&b);
            let feet = |p: Vec3| [uv_on(x_axis, p), uv_on(z_b, mirror(p))];
            let behind = far(1.0);
            let found = b.feet_from(t, feet(behind)).unwrap().feet[0];
            assert!(
                (found - Point3::ORIGIN - behind).length() < 1e-6,
                "{side:?} {u}: {found:?}, the mirror root {behind:?}"
            );
            for arm in [
                known.feet_from(t, feet(behind)).map(|n| n.feet),
                known.station_from(t, feet(behind)).map(|s| s.feet()),
            ] {
                assert!(
                    matches!(arm, Err(StationError::Undecided { .. })),
                    "{side:?} {u}: {arm:?}"
                );
            }
            let own = known.feet_from(t, feet(far(-1.0))).unwrap().feet[0];
            let phi = atan2(own.z, -own.y);
            assert!(
                phi < u && phi > -1e-9,
                "{side:?} {u}: the chamfer's angle {phi}"
            );
        }
    }
}

/// Row PF5703 (t2 1218zzEJ): the wedge's side of a face is read along its section's traversal,
/// not its chord from the spine. The quarter-turn case with the spine 4 from the seam: `c =
/// (1, -4)`, the lead plane `x = 1` up to the seam `(1, 0)`, then the unit cylinder round to
/// `(cos th, sin th)`; the side plane `y = -4`. Asked `(4 + th, 0.5)` from the feet themselves,
/// the chord's dot with the foot's tangent, `sin th + 4 cos th`, changes sign between 1.8 and 1.9
/// rad though the section runs on; read by it the cylinder's normal turned, the taper was
/// picked at 1.9 (its true clearance `1 - 0.5 cos th + 4 sin th = 4.95`) and the proof was
/// `Undecided` (residual 4.91), with the cylinder's sense and axis either way. Both feet stand
/// their distances, both arms, at 1.8 (the control) and 1.9.
#[test]
fn a_held_chamfer_after_a_long_lead_keeps_its_wedge_side_past_its_chord_s_turn() {
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use super::super::RolledOff;
    use crate::Cylinder;

    let [x, y, z] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let c = Point3::new(1.0, -4.0, 0.0);
    let a = Point3::new(1.0, 0.0, 0.0);
    let lead_plane = Surface::Plane(Plane::new(Frame::new(a, x, y).unwrap()));
    let side = Surface::Plane(Plane::new(Frame::new(c, y, z).unwrap()));
    let spine = Curve::Line(Line::new(c, z).unwrap());
    for (sense, axis) in [
        (Sense::Forward, z),
        (Sense::Reversed, z),
        (Sense::Forward, -z),
        (Sense::Reversed, -z),
    ] {
        let f = Frame::new(Point3::ORIGIN, axis, x).unwrap();
        let cyl = Cylinder::new(f, Length::from_mm(1.0), sense).unwrap();
        for th in [1.8, 1.9] {
            let lead = RolledOff {
                surface: Arc::new(lead_plane.clone()),
                seam: Curve::Line(Line::new(a, z).unwrap()),
                span: [-1.0, 1.0],
                seed: Point2::new(0.0, 0.0),
                on: [None; 2],
                fin: Sense::Forward,
                vertex: None,
                before: None,
            };
            let b = Blend::new(
                [
                    Support::new(Arc::new(Surface::Cylinder(cyl)), Side::Front, rail())
                        .led_by(lead),
                    Support::new(Arc::new(side.clone()), Side::Front, rail()),
                ],
                spine.clone(),
                Size::Chords([Length::from_mm(4.0 + th), Length::from_mm(0.5)]),
                Section::Chord,
            )
            .unwrap()
            .narrowing_to([true; 2]);
            let want = [
                Point3::new(cos(th), sin(th), 0.0),
                Point3::new(0.5, -4.0, 0.0),
            ];
            let seed = [cyl.invert(want[0], None).foot().at, Point2::new(0.0, -0.5)];
            let sampled = b.feet_from(0.0, seed).unwrap();
            let proved = b
                .station_from(0.0, seed)
                .unwrap_or_else(|e| panic!("{sense:?} {axis:?} {th}: {e:?}"));
            assert_eq!(proved.feet(), sampled.feet, "{sense:?} {axis:?} {th}");
            // the round's foot to the length's quadrature (eight nodes over the lead and a turn
            // of up to 1.9 rad: 4e-6), the plane's exactly
            for ((got, want), tol) in sampled.feet.iter().zip(want).zip([5e-5, 1e-12]) {
                assert!(
                    (*got - want).length() <= tol,
                    "{sense:?} {axis:?} {th}: {got:?} vs {want:?}"
                );
            }
        }
    }
}

/// Row PF5703 (t2 1218zzEJ): a held chamfer's switch between its distances and its wedge's
/// taper is not at a span's middle. A cone (half-angle 0.3 about `z`, radius 1 at `z = 0`) and a
/// plane through its generator `u = 0`, leaving it as the plane of
/// [`a_held_chamfer_asked_past_its_wedge_tapers_on_the_face_it_touches`] leaves its cylinder, asked
/// that test's `(0.4, 0.8037)`: the section's radius grows along the generator, so the stations
/// near the apex taper and those past radius about 2 hold their distances. Over the span from
/// 2.5 to 4.9 along the spine the switch falls in its first third; the span's middle holds the
/// distances. Each station solves its own system (the taper's chord touching the cone at one
/// fraction of both asks, or both distances with both clearances), and the switch, found by
/// bisecting the stations' systems, is off the middle: a box picked at the middle reads one
/// branch, which is why a held chamfer's span stays sampled (`Owed::ChamferAlong`).
#[test]
fn a_held_chamfer_s_switch_to_its_taper_lies_off_its_span_s_middle() {
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use super::{Held, heading, held_lengths, held_picked, wedge_read};
    use crate::Cone;

    let al = 0.3_f64;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let f = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let cone = Cone::new(f, Length::from_mm(1.0), al, Sense::Forward).unwrap();
    // the generator `u = 0`, its outward normal and the cone's way round from it
    let along = Vec3::new(sin(al), 0.0, cos(al));
    let out = Vec3::new(cos(al), 0.0, -sin(al));
    let round = Vec3::new(0.0, 1.0, 0.0);
    // the plane's way off the edge, as the cylinder's test leaves its unit circle
    let th = 0.2;
    let off = Vec3::new(cos(th) + 0.6 * sin(th) - 1.0, sin(th) - 0.6 * cos(th), 0.0);
    let reach = off.length();
    let w = (out * off.x + round * off.y) * (1.0 / reach);
    let p0 = Point3::new(1.0, 0.0, 0.0);
    let plane = Surface::Plane(Plane::new(Frame::new(p0, w.cross(along), w).unwrap()));
    let b = Blend::new(
        [
            Support::new(Arc::new(Surface::Cone(cone)), Side::Front, rail()),
            Support::new(Arc::new(plane), Side::Front, rail()),
        ],
        Curve::Line(Line::new(p0, along).unwrap()),
        Size::Chords([Length::from_mm(2.0 * th), Length::from_mm(2.0 * reach)]),
        Section::Chord,
    )
    .unwrap()
    .narrowing_to([true; 2]);
    // the station at `t`, from the feet a circle of the section's radius would take
    let station = |t: f64| {
        let rho = (1.0 + t * sin(al)) / cos(al);
        let edge = p0 + along * t;
        let phi = 0.4 / rho;
        let guess = edge + out * (rho * (cos(phi) - 1.0)) + round * (rho * sin(phi));
        let seed = [cone.invert(guess, None).foot().at, Point2::new(0.8, t)];
        let near = b
            .feet_from(t, seed)
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        let x = [near.uv[0].x, near.uv[0].y, near.uv[1].x, near.uv[1].y];
        (near, held_picked(&b, t, x))
    };
    // each station's own law at its root
    for t in [2.5, 2.7, 3.7, 4.9] {
        let (near, held) = station(t);
        let (c, d) = heading(&b, t);
        let lengths = super::alone(|work| held_lengths(&b, t, c, d, near.uv, work)).unwrap();
        let wedge = super::alone(|work| wedge_read(&b, t, c, d, near.uv, lengths, work)).unwrap();
        let s = [wedge.len[0] / wedge.ask[0], wedge.len[1] / wedge.ask[1]];
        match held {
            Held::Tapered(0) => {
                assert!(t < 3.0, "{t}: {held:?}");
                assert!(wedge.gap[0].abs() <= 1e-9, "{t}: {wedge:?}");
                assert!(wedge.gap[1] > 0.0, "{t}: {wedge:?}");
                assert!((s[0] - s[1]).abs() <= 1e-9 && s[0] < 1.0, "{t}: {s:?}");
            }
            Held::Chords => {
                assert!(t > 3.0, "{t}: {held:?}");
                assert!(wedge.gap.iter().all(|g| *g >= 0.0), "{t}: {wedge:?}");
                assert!(s.iter().all(|s| (s - 1.0).abs() <= 1e-9), "{t}: {s:?}");
            }
            Held::Tapered(_) | Held::Read => panic!("{t}: {held:?}"),
        }
    }
    // the switch, between the span's start (the taper's) and its middle (the distances')
    let (t0, t1) = (2.5, 4.9);
    let (mut lo, mut hi) = (t0, 0.5 * (t0 + t1));
    assert_eq!(station(lo).1, Held::Tapered(0));
    assert_eq!(station(hi).1, Held::Chords);
    for _ in 0..30 {
        let mid = 0.5 * (lo + hi);
        if station(mid).1 == Held::Chords {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let at = (lo - t0) / (t1 - t0);
    assert!((0.1..0.4).contains(&at), "the switch at {at} of the span");
    // row PF1992: that switch is found on the way to it, and not where there is none
    let seed = |t: f64| station(t).0.uv;
    let found = b.narrows_from(t1, t0, seed(t1), 1e-5).unwrap();
    assert!((found - lo).abs() <= 1e-8, "{found} against {lo}");
    assert_eq!(b.narrows_from(t1, 3.5, seed(t1), 1e-5), None);
    // not from where it is limited already
    assert_eq!(b.narrows_from(t0, t1, seed(t0), 1e-5), None);
    // row PF7444: the rails turn a corner at the switch, and the bound a span over it states holds
    // them all the same, wherever in the span the corner lies. The shorter span's ends lie within
    // a difference's step of it, so a slope there mixes both sides' and the miss is largest at the
    // corner, between two of the three stations
    for h in [1e-3, 4.5e-6] {
        for place in [0.1, 0.125, 0.2, 0.4, 0.6, 0.8, 0.875, 0.9] {
            let (from, to) = (lo - place * h, lo + (1.0 - place) * h);
            let knot = |t: f64, side| {
                let read = b.rail_knot_sampled_from(t, seed(t), side);
                read.unwrap().unwrap()
            };
            let (k0, k1) = (knot(from, Approach::Above), knot(to, Approach::Below));
            let span = b.rail_span_sampled(&k0, &k1).unwrap();
            let mut off = [0.0_f64; 2];
            for i in 1..256 {
                let t = from + (to - from) * f64::from(i) / 256.0;
                let fit = super::super::RailKnot::between(&k0, &k1, t);
                let near = station(t).0;
                for k in [0, 1] {
                    let p = b.supports()[k].surface().point(fit[k]);
                    off[k] = off[k].max((p - near.feet[k]).length());
                }
            }
            let said = span.bound();
            let what = format!("a span of {h}, the corner at {place}");
            assert!(off[0] > 1e-6 * h, "{what}: no corner to hold, {off:?}");
            for k in [0, 1] {
                assert!(off[k] <= said[k], "{what}: off {off:?}, said {said:?}");
            }
        }
    }
}

/// Row PF5629: a chamfer held from the edge, on its roll-on piece at an open end where the
/// edge's vertex lies on the round's seam (the tilted top's arc alone, `two_distance_rim`):
/// the station through the vertex meets the seam at the spine's point itself, its end, one ulp
/// off (the numbers are the ones read there). Told by the trace that this station passes
/// through the seam's vertex ([`SeamVertex`]), the section is the wall's own from the spine's
/// point, so the length to a foot 0.8 down the wall is 0.8. Without it nearness to the plane
/// is never read as the vertex (t2 1218zzAA): the seam's line is crossed (row PF5695), within
/// rounding of the spine's point, and the foot's side of the seam is the topology's (the round
/// lies on the far side of the seam from the wall, [`super::super::RolledOff::fin`]), so the
/// length is 0.8 there too. Read from the chord `X - c` (1e-15 long, its direction rounding) it
/// came out -0.8.
#[test]
fn a_led_section_through_the_seam_s_vertex_is_the_support_s_own() {
    let axis = Frame::new(
        Point3::new(15.0, 15.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let round = crate::Cylinder::new(axis, Length::from_mm(5.0), Sense::Forward).unwrap();
    let seam =
        Curve::Line(Line::new(Point3::new(20.0, 15.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap());
    let top = 4.540_446_486_006_964;
    let t = 1.5 * core::f64::consts::PI;
    let unknown = super::super::RolledOff {
        surface: Arc::new(Surface::Cylinder(round)),
        seam,
        span: [0.0, top],
        fin: Sense::Reversed,
        seed: Point2::new(0.0, top),
        on: [None; 2],
        vertex: None,
        before: None,
    };
    let known = super::super::RolledOff {
        vertex: Some(SeamVertex { t, at_end: true }),
        ..unknown.clone()
    };
    let wall = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(20.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
    ));
    let c = Vec3::new(20.0, 14.999_999_999_999_998, top);
    let d = Vec3::new(9.184_850_993_605_148e-16, 5.0, -1.819_851_171_331_012);
    let uv = Point2::new(14.726_383_862_612_808, 3.788_692_399_949_492_4);
    let f = wall.jet::<0>(uv, super::ABOVE).get(0, 0).unwrap();
    let chord = (f - c).length();
    assert!((chord - 0.8).abs() < 1e-8, "{chord}");
    let l = led_len(&known, &wall, t, c, d, uv).unwrap();
    assert!((l - chord).abs() < 1e-12, "{l} vs {chord}");
    // a station not told of the vertex crosses the seam's line at the spine's point, and the
    // foot lies past it by the topology's side, not the rounding's
    for l in [
        led_len(&unknown, &wall, t, c, d, uv),
        led_len(&known, &wall, t - 1e-3, c, d, uv),
    ] {
        let l = l.unwrap();
        assert!((l - chord).abs() < 1e-12, "{l} vs {chord}");
    }
    // the round on the wall's side of the seam (the other fin): the foot is short of the seam
    let other = super::super::RolledOff {
        fin: Sense::Forward,
        ..unknown.clone()
    };
    let l = led_len(&other, &wall, t, c, d, uv).unwrap();
    assert!((l + chord).abs() < 1e-12, "{l} vs -{chord}");
}

/// Two coplanar faces at height `z` (the plane `z`, `uv = (x, y)`), a led support on the one
/// with its face rolled off the other, across the line seam `seam`; the station through
/// `c = (0, 0, z)` square to `y` (t2 1218zzAA's probes for PF5629).
fn coplanar_lead(
    z: f64,
    seam: Line,
    span: [f64; 2],
    seed: Point2,
) -> (super::super::RolledOff, Surface) {
    let flat = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let lead = super::super::RolledOff {
        surface: Arc::new(flat.clone()),
        seam: Curve::Line(seam),
        span,
        fin: Sense::Forward,
        seed,
        on: [None; 2],
        vertex: None,
        before: None,
    };
    (lead, flat)
}

/// t2's first probe (1218zzAA): a seam nearly square to the station's plane, `C(t) = (x,
/// m (x - 1/8), z)`, `x = t - 5/4`, `m = 2^-43`, meets it once, at `x = 1/8`. The foot at
/// `x = 3/16` lies `1/8 + 1/16` along the section at every height: a residual of the plane
/// within rounding at a sample is not a crossing there (a scan that read it so took
/// `x = -1/4` and gave `-3/16` at `z = 32`).
#[test]
fn a_seam_nearly_square_to_the_plane_is_crossed_where_its_sign_changes() {
    let m = 1.0 / 8_796_093_022_208.0; // 2^-43
    for z in [0.0, 32.0] {
        let seam = Line::new(
            Point3::new(-1.25, m * (-1.25 - 0.125), z),
            Vec3::new(1.0, m, 0.0),
        )
        .unwrap();
        let (lead, flat) = coplanar_lead(z, seam, [0.0, 16.0], Point2::new(0.125, 0.0));
        let c = Vec3::new(0.0, 0.0, z);
        let l = led_len(
            &lead,
            &flat,
            0.0,
            c,
            Vec3::new(0.0, 1.0, 0.0),
            Point2::new(0.1875, 0.0),
        )
        .unwrap();
        assert!((l - 0.1875).abs() < 1e-12, "z {z}: {l}");
    }
}

/// t2's second probe (1218zzAA): the seam `C(t) = (2^-46, t, z)` meets the plane at `t = 0`,
/// 2^-46 from the spine's point. A foot at `x = -3/16`, on the support read back past the
/// seam, is short of it: its length is `-3/16` at every height (a nearness rule that read the
/// seam's point as the spine's point gave `+3/16` at `z = 32`, and the foot at `x = +3/16`
/// stays `+3/16`).
#[test]
fn a_seam_point_a_hair_from_the_spine_keeps_its_direction() {
    let tiny = 1.0 / 70_368_744_177_664.0; // 2^-46
    for z in [0.0, 32.0] {
        let seam = Line::new(Point3::new(tiny, 0.0, z), Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let (lead, flat) = coplanar_lead(z, seam, [-1.0, 1.0], Point2::new(tiny, 0.0));
        let c = Vec3::new(0.0, 0.0, z);
        let d = Vec3::new(0.0, 1.0, 0.0);
        for (x, expect) in [(-0.1875, -0.1875), (0.1875, 0.1875)] {
            let l = led_len(&lead, &flat, 0.0, c, d, Point2::new(x, 0.0)).unwrap();
            assert!((l - expect).abs() < 1e-12, "z {z}, x {x}: {l}");
        }
    }
}

/// Row PF5695: the spine's point already past the seam, on the support's side of it (near the
/// seam's end, `two_distance_rim`'s arc 9e-5 past it): the seam `x = -1/16` with the face rolled
/// off on `x < -1/16`, the spine's point `c = 0` and the foot at `x = 3/16`. The section lies
/// on the support alone, `3/16` long: the part from `c` back to the seam counts negative (read
/// unsigned it was `1/16 + 1/4`, and the foot's side read from the chord `X - c` negated it).
#[test]
fn a_spine_point_past_the_seam_reads_its_part_back() {
    let seam = Line::new(Point3::new(-0.0625, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let (lead, flat) = coplanar_lead(0.0, seam, [-1.0, 1.0], Point2::new(-0.0625, 0.0));
    let c = Vec3::new(0.0, 0.0, 0.0);
    let d = Vec3::new(0.0, 1.0, 0.0);
    let l = led_len(&lead, &flat, 0.0, c, d, Point2::new(0.1875, 0.0)).unwrap();
    assert!((l - 0.1875).abs() < 1e-12, "{l}");
}

/// Row PF7802: the seam `x = 1` drawn 1e-8 off the support rolled onto, as an edge may stand off
/// a face within its accuracy. The length to a foot at `x` is `x` right through the seam. Measured
/// from the seam's point the second leg was never shorter than 1e-8: the length jumped from
/// `1 - 1e-8` to `1 + 1e-8` there, and no foot stood at a length of 1.
#[test]
fn a_length_runs_on_through_a_seam_that_stands_off_the_support() {
    let seam = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let (lead, _) = coplanar_lead(0.0, seam, [-1.0, 1.0], Point2::new(1.0, 0.0));
    let up = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, 1e-8), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let on = Surface::Plane(Plane::new(frame));
    let (c, d) = (Vec3::ZERO, Vec3::new(0.0, 1.0, 0.0));
    for past in [-1e-3, -1e-8, -1e-10, 0.0, 1e-10, 1e-8, 1e-3] {
        let l = led_len(&lead, &on, 0.0, c, d, Point2::new(1.0 + past, 0.0)).unwrap();
        assert!((l - 1.0 - past).abs() < 1e-14, "{past}: {l}");
    }
}

/// A seam farther off the support than a sound body's edge stands has no place on it: the length
/// is refused, where the place square across the section's way on would give a foot 0.25 away a
/// length of 1.
#[test]
fn a_length_does_not_jump_to_a_support_the_seam_is_not_on() {
    let seam = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let (lead, _) = coplanar_lead(0.0, seam, [-1.0, 1.0], Point2::new(1.0, 0.0));
    let (c, d) = (Vec3::ZERO, Vec3::new(0.0, 1.0, 0.0));
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (z, held) in [(9e-6, true), (-9e-6, true), (1.1e-5, false), (0.25, false)] {
        let at = Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let on = Surface::Plane(Plane::new(at));
        for x in [1.0, 1.5] {
            let l = led_len(&lead, &on, 0.0, c, d, Point2::new(x, 0.0));
            assert_eq!(l.is_some(), held, "{z}, {x}: {l:?}");
            assert!(l.is_none_or(|l| (l - x).abs() < 1e-14), "{z}, {x}: {l:?}");
        }
    }
}

/// The seam `x = 1` lies on the support all along its trim `|y| <= 1`, and past it the support
/// `z = max(y - 1, 0)^2 / 4` curves away from the seam's line. A station past the trim is read
/// while the line is still on the support to an edge's accuracy, and refused beyond: at `y = 2` the
/// line stands 0.25 off.
#[test]
fn a_seam_run_on_past_its_trim_is_read_while_the_support_holds_it() {
    let seam = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let (lead, _) = coplanar_lead(0.0, seam, [-1.0, 1.0], Point2::new(1.0, 0.0));
    let mut net = Vec::new();
    for x in [-1.0, 3.0] {
        net.extend([[x, -1.0, 0.0], [x, 0.0, 0.0], [x, 2.0, 0.0], [x, 3.0, 1.0]]);
    }
    let u = KnotVector::new(1, vec![-1.0, -1.0, 3.0, 3.0]).unwrap();
    let v = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 3.0, 3.0, 3.0]).unwrap();
    let sheet = NurbsSurface::new(u, v, Net::new(2, 4, net).unwrap(), None).unwrap();
    let on = Surface::Nurbs(Arc::new(sheet));
    let d = Vec3::new(0.0, 1.0, 0.0);
    for (y, held) in [
        (0.5, true),
        (1.0, true),
        (1.004, true),
        (1.01, false),
        (2.0, false),
    ] {
        let l = led_len(
            &lead,
            &on,
            0.0,
            Vec3::new(0.0, y, 0.0),
            d,
            Point2::new(1.5, y),
        );
        assert_eq!(l.is_some(), held, "{y}: {l:?}");
        assert!(l.is_none_or(|l| (l - 1.5).abs() < 1e-12), "{y}: {l:?}");
    }
}

/// t2's reproducer (1218zzB5) for PF5629's vertex shortcut: a curved seam through the vertex
/// that meets the section's plane twice. The face rolled off is `z = (y + x - x^2)^2 / 4` on
/// `y >= x^2 - x` (one Bezier patch of degree (4, 2), `u = x`, `v = y`), the face beyond it the
/// plane `z = 0`, tangent to it along the seam `C(s) = (s, s^2 - s, 0)`, `s` in `[0, 1.5]`,
/// which starts at the spine's point `c = 0`. The plane `y = 0` through `c` meets the seam at
/// `x = 0` and again at `x = 1`; the section runs on the curved face from 0 to 1 and only
/// there reaches the plane. The length to the foot at `x = 1.25` is the curved arc from 0 to
/// 1, `integral of sqrt(1 + (x (1 - x) (1 - 2x) / 2)^2)`, plus 0.25: 1.250594978190 (t2, by
/// 100,000 midpoint panels). Told the seam ends at the station's vertex, a shortcut that read
/// the section as the plane's own from `c` gave 1.25: only a straight seam crossing the plane
/// meets it at the vertex alone.
#[test]
fn a_curved_seam_through_the_vertex_is_crossed_where_the_section_reaches_the_face() {
    let mut pts = Vec::new();
    let rows = [
        (0.0, 0.0, 0.0),
        (0.5, 0.5, 0.0),
        (1.0, 1.0 / 3.0, 2.0 / 3.0),
        (1.5, -0.5, -2.0),
        (2.0, -2.0, 4.0),
    ];
    for (x, p, q) in rows {
        for (y, r) in [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)] {
            pts.push([x, y, (q + 2.0 * p * y + r) / 4.0]);
        }
    }
    let u = KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
    let v = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    let bump = NurbsSurface::new(u, v, Net::new(5, 3, pts).unwrap(), None).unwrap();
    let bump = Surface::Nurbs(Arc::new(bump));
    // the patch is the graph asked for, on the seam and off it
    for (x, y) in [(0.5, -0.25), (1.25, 0.3125), (1.0, 0.5), (0.3, 0.9)] {
        let p = bump
            .jet::<0>(Point2::new(x, y), super::ABOVE)
            .get(0, 0)
            .unwrap();
        let want = (y + x - x * x) * (y + x - x * x) / 4.0;
        assert!((p.x - x).abs() < 1e-12 && (p.y - y).abs() < 1e-12, "{p:?}");
        assert!((p.z - want).abs() < 1e-12, "({x}, {y}): {} vs {want}", p.z);
    }
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0]).unwrap();
    let seam = scx_nurbs::NurbsCurve::new(
        kv,
        vec![[0.0, 0.0, 0.0], [1.0, -1.0, 0.0], [2.0, 2.0, 0.0]],
        None,
    )
    .unwrap();
    let unknown = super::super::RolledOff {
        surface: Arc::new(bump),
        seam: Curve::Nurbs(Arc::new(seam)),
        span: [0.0, 1.5],
        fin: Sense::Forward,
        seed: Point2::new(1.25, 0.3125),
        on: [None; 2],
        vertex: None,
        before: None,
    };
    let known = super::super::RolledOff {
        vertex: Some(SeamVertex {
            t: 0.0,
            at_end: false,
        }),
        ..unknown.clone()
    };
    let flat = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let (c, d, uv) = (Vec3::ZERO, Vec3::new(0.0, 1.0, 0.0), Point2::new(1.25, 0.0));
    let truth = 1.250_594_978_190;
    for lead in [&unknown, &known] {
        let l = led_len(lead, &flat, 0.0, c, d, uv).unwrap();
        assert!(
            (l - truth).abs() < 1e-9,
            "{:?}: {l} vs {truth}",
            lead.vertex
        );
    }
}

/// Row PF1992: a lead rolled off a face that was itself rolled off another
/// ([`super::super::RolledOff::before`], a roll-on piece that rolls on again) measures over
/// each face in turn. In the plane `y = 0` of the station through `c = 0` the section runs 1
/// along the plane `z = 0` to the seam `x = 1`, `sqrt(2)` up the 45 degree plane to the seam
/// `x = 2, z = 1`, and 0.5 along the plane `z = 1` to the foot at `x = 2.5`. Read from the
/// middle face alone, as before the chain was kept, it is not that length.
#[test]
fn a_chain_of_leads_measures_over_each_face_rolled_off() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let plane =
        |o: Point3, n: Vec3, u: Vec3| Surface::Plane(Plane::new(Frame::new(o, n, u).unwrap()));
    let floor = plane(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let ramp = plane(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(-h, 0.0, h),
        Vec3::new(h, 0.0, h),
    );
    let top = plane(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let seam = |x: f64, z: f64| {
        Curve::Line(Line::new(Point3::new(x, -8.0, z), Vec3::new(0.0, 1.0, 0.0)).unwrap())
    };
    let first = super::super::RolledOff {
        surface: Arc::new(floor),
        seam: seam(1.0, 0.0),
        span: [0.0, 16.0],
        fin: Sense::Forward,
        seed: Point2::new(1.0, 0.0),
        on: [None; 2],
        vertex: None,
        before: None,
    };
    let alone = super::super::RolledOff {
        surface: Arc::new(ramp),
        seam: seam(2.0, 1.0),
        seed: Point2::new(core::f64::consts::SQRT_2, 0.0),
        ..first.clone()
    };
    let chained = super::super::RolledOff {
        before: Some(Arc::new(first)),
        ..alone.clone()
    };
    let c = Vec3::new(0.0, 0.0, 0.0);
    let d = Vec3::new(0.0, 1.0, 0.0);
    let foot = Point2::new(2.5, 0.0);
    let l = led_len(&chained, &top, 0.0, c, d, foot).unwrap();
    let want = 1.0 + core::f64::consts::SQRT_2 + 0.5;
    assert!((l - want).abs() < 1e-12, "{l} vs {want}");
    let one = led_len(&alone, &top, 0.0, c, d, foot);
    assert!(one.is_none_or(|one| (one - want).abs() > 0.1), "{one:?}");
}

/// Row PF5695: a straight seam is its line, also past its edge's span. The seam `x = 1` on
/// the plane `z = 0`, its edge's span reaching only `y` in `[-8, -2]`, short of the station's
/// plane `y = 0` through `c = 0` (a held neighbour run's station near the vertex its seam
/// ends at): the section runs 1 along the plane rolled off to the seam's line and 0.5 up the
/// 45 degree plane to the foot. Read over the span alone no sample changed sign and the
/// station refused `NoSection`.
#[test]
fn a_straight_seam_is_crossed_past_its_edge_s_span() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let plane =
        |o: Point3, n: Vec3, u: Vec3| Surface::Plane(Plane::new(Frame::new(o, n, u).unwrap()));
    let floor = plane(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let ramp = plane(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(-h, 0.0, h),
        Vec3::new(h, 0.0, h),
    );
    let lead = super::super::RolledOff {
        surface: Arc::new(floor),
        seam: Curve::Line(
            Line::new(Point3::new(1.0, -8.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap(),
        ),
        span: [0.0, 6.0],
        fin: Sense::Forward,
        seed: Point2::new(1.0, -2.0),
        on: [None; 2],
        vertex: None,
        before: None,
    };
    let c = Vec3::new(0.0, 0.0, 0.0);
    let d = Vec3::new(0.0, 1.0, 0.0);
    let l = led_len(&lead, &ramp, 0.0, c, d, Point2::new(0.5, 0.0)).unwrap();
    assert!((l - 1.5).abs() < 1e-12, "{l}");
    // the foot back on the far side of the seam's line, 0.25 short of it: signed, 0.75
    let back = led_len(&lead, &ramp, 0.0, c, d, Point2::new(-0.25, 0.0)).unwrap();
    assert!((back - 0.75).abs() < 1e-12, "{back}");
}

/// Issue 3695: a seam that is no line as written and whose edge ends short of the station's plane
/// within the vertex's accuracy is crossed just past that end. The planes of
/// [`a_straight_seam_is_crossed_past_its_edge_s_span`], the seam `x = 1` a net's own ruling (a
/// NURBS curve of degree 1) that ends 2e-11 short of the station's plane `y = 0`: the section runs
/// 1 to the seam and 0.5 up the ramp. One that ends 1e-4 short ends elsewhere, and no length is
/// read.
#[test]
fn a_seam_that_ends_just_short_of_the_plane_is_crossed_past_its_end() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let plane =
        |o: Point3, n: Vec3, u: Vec3| Surface::Plane(Plane::new(Frame::new(o, n, u).unwrap()));
    let floor = plane(Point3::ORIGIN, Vec3::Z, Vec3::new(1.0, 0.0, 0.0));
    let ramp = plane(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(-h, 0.0, h),
        Vec3::new(h, 0.0, h),
    );
    let (c, d) = (Vec3::ZERO, Vec3::new(0.0, 1.0, 0.0));
    let read = |short: f64, turned: bool| {
        let mut ends = [[1.0, -8.0, 0.0], [1.0, -short, 0.0]];
        let mut fin = Sense::Forward;
        if turned {
            ends.reverse();
            fin = Sense::Reversed;
        }
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let seam = scx_nurbs::NurbsCurve::new(kv, ends.to_vec(), None).unwrap();
        let lead = super::super::RolledOff {
            surface: Arc::new(floor.clone()),
            seam: Curve::Nurbs(Arc::new(seam)),
            span: [0.0, 1.0],
            fin,
            seed: Point2::new(1.0, 0.0),
            on: [None; 2],
            vertex: None,
            before: None,
        };
        led_len(&lead, &ramp, 0.0, c, d, Point2::new(0.5, 0.0))
    };
    for turned in [false, true] {
        let l = read(2e-11, turned).unwrap();
        assert!((l - 1.5).abs() < 1e-12, "{l}");
        assert_eq!(read(1e-4, turned), None);
    }
}

/// Issue 3695: a seam whose two ends both stand 2e-11 short of the station's plane `y = 0`, at
/// `x = 1` and `x = 3`, and which bows 8 away between, is crossed at the end nearest the foot,
/// whichever way it runs: at 1 for a foot at 0.5, at 3 for one at 3.5.
#[test]
fn of_two_seam_ends_at_the_plane_the_one_nearest_the_foot_is_crossed() {
    let flat = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    let (c, d) = (Vec3::ZERO, Vec3::new(0.0, 1.0, 0.0));
    let bow = [[1.0, -2e-11, 0.0], [2.0, -16.0, 0.0], [3.0, -2e-11, 0.0]];
    let mut back = bow;
    back.reverse();
    for poles in [bow, back] {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let seam = scx_nurbs::NurbsCurve::new(kv, poles.to_vec(), None).unwrap();
        let lead = super::super::RolledOff {
            surface: Arc::new(flat.clone()),
            seam: Curve::Nurbs(Arc::new(seam)),
            span: [0.0, 1.0],
            fin: Sense::Forward,
            seed: Point2::new(1.0, 0.0),
            on: [None; 2],
            vertex: None,
            before: None,
        };
        for (foot, want) in [(0.5, 1.0), (3.5, 3.0)] {
            let (x, _) = super::seam_met(&lead, &flat, 0.0, c, d, Point2::new(foot, 0.0))
                .unwrap()
                .unwrap();
            let off = (x - Point3::new(want, 0.0, 0.0)).length();
            assert!(off < 1e-11, "foot {foot}: {x:?}");
        }
    }
}

/// `2^34`: a height whose rounding is 4e-6.
const FAR: f64 = 17_179_869_184.0;

/// The unit circle about the axis at height `z`, its start `k` degrees round, over `span`, as the
/// seam of a flat face rolled off onto the plane `z`; the way out through its start and the
/// station's direction there.
fn ring_lead(k: u32, z: f64, span: [f64; 2]) -> (super::super::RolledOff, Surface, [Vec3; 2]) {
    let (sin, cos) = scx_num::fmath::sin_cos(f64::from(k).to_radians());
    let (out, d) = (Vec3::new(cos, sin, 0.0), Vec3::new(-sin, cos, 0.0));
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, out).unwrap();
    let flat = Surface::Plane(Plane::new(frame));
    let one = Length::from_mm(1.0);
    let lead = super::super::RolledOff {
        surface: Arc::new(flat.clone()),
        seam: Curve::Circle(scx_curve::Circle::new(frame, one, Sense::Forward).unwrap()),
        span,
        fin: Sense::Forward,
        seed: Point2::new(1.0, 0.0),
        on: [None; 2],
        vertex: None,
        before: None,
    };
    (lead, flat, [out, d])
}

/// Row PF11352: a closed seam crossed by the station's plane at its own end. The seam is the unit
/// circle, its ends on the plane through the axis turned `k` degrees, the spine's point 0.5 out
/// and the foot 1.5: the section is 1 long, through the seam's ends. Read there the plane's
/// residual is rounding, and where each end had the sign of its own side no interval changed sign
/// but the one across the circle. At height 0 and 2^34, the plane told either way round.
#[test]
fn a_closed_seam_is_crossed_at_its_own_ends() {
    let span = [0.0, core::f64::consts::TAU];
    for z in [0.0, FAR] {
        let mut hidden = [0; 2];
        for k in 0..360 {
            let (lead, flat, [out, d]) = ring_lead(k, z, span);
            let c = Vec3::new(0.0, 0.0, z) + out * 0.5;
            let foot = Point2::new(1.5, 0.0);
            for (d, hidden) in [d, -d].into_iter().zip(&mut hidden) {
                let off = span.map(|t| (lead.seam.point(t) - Point3::ORIGIN - c).dot(d));
                let within = span.map(|t| {
                    let inside = if t == 0.0 { 0.4 } else { t - 0.4 };
                    (lead.seam.point(inside) - Point3::ORIGIN - c).dot(d)
                });
                *hidden += usize::from((0..2).all(|i| off[i] * within[i] > 0.0));
                let (x, _) = super::seam_met(&lead, &flat, 0.0, c, d, foot)
                    .unwrap()
                    .unwrap();
                assert!(
                    (x - Point3::ORIGIN - c - out * 0.5).length() < 1e-12,
                    "{k} {z}: {x:?}"
                );
                if z == 0.0 {
                    let l = led_len(&lead, &flat, 0.0, c, d, foot).unwrap();
                    assert!((l - 1.0).abs() < 1e-12, "{k}: {l}");
                }
            }
        }
        assert!(hidden.iter().all(|&n| n > 0), "{z}: {hidden:?}");
    }
}

/// Row PF11352, t2's control (1370N): the same circle open by 1e-4 at each end. The plane through
/// the gap crosses it once, on the far side: the ends beside the gap, 1e-4 off the plane, are no
/// crossing at any height, however near they stand for the size of the coordinates.
#[test]
fn an_open_seam_is_not_crossed_in_its_gap() {
    let span = [1e-4, core::f64::consts::TAU - 1e-4];
    for z in [0.0, FAR] {
        let (lead, flat, [out, d]) = ring_lead(0, z, span);
        let c = Vec3::new(0.0, 0.0, z) + out * 0.5;
        for d in [d, -d] {
            let foot = Point2::new(1.5, 0.0);
            let (x, t) = super::seam_met(&lead, &flat, 0.0, c, d, foot)
                .unwrap()
                .unwrap();
            assert!((t - core::f64::consts::PI).abs() < 1e-12, "{z}: {t}");
            assert!(
                (x - Point3::ORIGIN - c + out * 1.5).length() < 1e-12,
                "{z}: {x:?}"
            );
        }
    }
}

/// Row PF11352, t2's trim (1372F): the unit circle from `2^44` on for a turn, whose end rounds to
/// 6.28125 past its start: 0.0019 of it is open. The plane through the middle of that arc has the
/// ends 0.00097 to either side, and neither is a crossing.
#[test]
fn a_turn_told_far_from_zero_is_not_closed() {
    use core::f64::consts::TAU;
    let a = 17_592_186_044_416.0;
    let (mut lead, flat, _) = ring_lead(0, 0.0, [a, a + TAU]);
    assert!((lead.span[1] - lead.span[0] - 6.28125).abs() < 1e-12);
    let [p, q] = lead.span.map(|t| lead.seam.point(t) - Point3::ORIGIN);
    let e = (p + q) * (1.0 / (p + q).length());
    lead.seed = Point2::new(e.x, e.y);
    let (c, foot) = (e * 0.5, Point2::new(1.5 * e.x, 1.5 * e.y));
    for d in [Vec3::new(-e.y, e.x, 0.0), Vec3::new(e.y, -e.x, 0.0)] {
        for end in [p, q] {
            assert!(((end - c).dot(d).abs() - 9.6765e-4).abs() < 1e-7);
        }
        assert!((p - c).dot(d) * (q - c).dot(d) < 0.0);
        if let Some(met) = super::seam_met(&lead, &flat, 0.0, c, d, foot) {
            let (x, _) = met.unwrap();
            assert!((x - Point3::ORIGIN).dot(e) < 0.0, "{x:?}");
        }
    }
}

/// Row PF11352, t2's ellipse (1372X): semi-axes 1 and 0.00025, a turn from `2^50` on, 0.033 of it left
/// open near the end of the long axis. There the curve is slow at its start and leaves 5.5e-4 mm
/// open: neither end is a crossing, though the start is 1.9e-6 off the plane. The one inside the
/// span is on the far side.
#[test]
fn a_slender_ellipse_is_not_closed_by_its_slow_end() {
    use core::f64::consts::TAU;
    let (high, a) = (536_870_912.0, 1_125_899_906_842_624.0 + 19325.0 / 4.0);
    let (mut lead, flat, _) = ring_lead(0, 0.0, [a, a + TAU]);
    let frame = Frame::new(Point3::new(0.0, high, 0.0), Vec3::Z, Vec3::X).unwrap();
    let [long, short] = [1.0, 0.00025].map(Length::from_mm);
    lead.seam =
        Curve::Ellipse(scx_curve::Ellipse::new(frame, long, short, Sense::Forward).unwrap());
    let [p, q] = lead.span.map(|t| lead.seam.point(t));
    assert!((p.x - q.x).abs() > 5.5e-4 && p.x > 0.9, "{p:?} {q:?}");
    let at = high - 1.0 / 524_288.0;
    let c = Vec3::new(0.5, at, 0.0);
    let off = [p, q].map(|x| x.y - at);
    assert!(off[0] > 0.0 && off[0] < 2e-6 && off[1] < 0.0, "{off:?}");
    for d in [Vec3::Y, -Vec3::Y] {
        let met = super::seam_met(&lead, &flat, 0.0, c, d, Point2::new(1.5, at));
        let (x, _) = met.unwrap().unwrap();
        assert!(x.x < -0.9, "{x:?}");
    }
}

/// Row PF11352, t2's net (1372F): a square's quadratic, its control points repeated, on knots `2^40 +
/// i` but for the eighth, `2^-10` later. Its ends stand 2.4e-4 apart, and the plane between them
/// crosses it once, on the far side. A NURBS seam is read over its span alone, as it always was.
#[test]
fn a_nurbs_seam_is_not_read_round_its_joint() {
    let square = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ];
    let first = 1_099_511_627_776.0;
    let mut knots: Vec<f64> = (0..9).map(|i| first + f64::from(i)).collect();
    knots[7] += 1.0 / 1024.0;
    let (mut lead, flat, _) = ring_lead(0, 0.0, [knots[2], knots[6]]);
    let kv = KnotVector::new(2, knots).unwrap();
    lead.seam = Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(kv, square.to_vec(), None).unwrap(),
    ));
    let [p, q] = lead.span.map(|t| lead.seam.point(t));
    assert!((p.y - 0.5).abs() < 1e-12 && (q.y - 1.0 / (2.0 + 1.0 / 1024.0)).abs() < 1e-12);
    let c = Vec3::new(0.0, 0.5 * (p.y + q.y), 0.0);
    for d in [Vec3::Y, -Vec3::Y] {
        let foot = Point2::new(0.6, 0.5);
        let met = super::seam_met(&lead, &flat, 0.0, c, d, foot);
        let (x, _) = met.unwrap().unwrap();
        assert!(x.x < -0.49 && (x.y - c.y).abs() < 1e-3, "{x:?}");
    }
}

/// Row PF11352: a circle's span is whole where its end is its start and the period exactly, from any
/// start; a span one step short is not, nor any NURBS curve's.
#[test]
fn a_seam_is_whole_by_its_period_alone() {
    use core::f64::consts::{PI, TAU};
    let circle = ring_lead(0, 0.0, [0.0, TAU]).0.seam;
    for a in [0.0, -PI, PI, 0.6108652381980153, -2.5, 5.0] {
        let lost = super::whole_but(&circle, [a, a + TAU]).unwrap();
        assert!(lost < 1e-15, "{a}: {lost}");
        let short = [a, (a + TAU).next_down()];
        assert!(super::whole_but(&circle, short).is_none(), "{a}");
        assert!(super::whole_but(&circle, [a, a + PI]).is_none(), "{a}");
    }
}

/// t2's reproducer (1218zzEH, row PF5695): the edge ends at an interior C0 knot of its stored
/// curve. A degree-one seam, knots `[0, 0, 1, 2, 2]`, poles `(1/8, -1)`, `(1/8, 0)`, `(1/4, q)`
/// in the plane `z = 0`, its edge the trim `[0, 1]`: it runs up `y` and ends on the station's
/// plane `y = 0` at `X = (1/8, 0)`. The section from `c = 0` runs 1/8 to `X` and 1/16 on to the
/// foot at `x = 3/16`: `3/16` whatever the curve does past the trim, whichever way the curve is
/// stored (the same edge as the reversed poles trimmed to `[1, 2]`, its fin reversed), and
/// whichever way `d` points. Read past the trim (the piece beyond the knot, turning back down
/// for `q = -1`) the section's way across the seam reversed and the length was `-3/16`.
/// Also with the first knot at `a = -1.2` and `-1.3` (knots `[a, a, 1, 2, 2]`, trim `[a, 1]`;
/// t2 1218zzEZ), whose last sample `a + (1 - a) * 16 / 16` rounded past 1 or short of it.
#[test]
fn an_edge_ending_at_a_knot_of_its_curve_reads_its_own_tangent() {
    let flat = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let seam = |a: f64, poles: [[f64; 3]; 3]| {
        let kv = KnotVector::new(1, vec![a, a, 1.0, 2.0, 2.0]).unwrap();
        Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(kv, poles.to_vec(), None).unwrap(),
        ))
    };
    let (c, foot) = (Vec3::ZERO, Point2::new(0.1875, 0.0));
    // t2 1218zzEZ: a first knot whose span's last sample `a + (1 - a) * 16 / 16` rounds off 1
    for (a, q) in [0.0, -1.2, -1.3]
        .into_iter()
        .flat_map(|a| [(a, 1.0), (a, -1.0)])
    {
        let poles = [[0.125, -1.0, 0.0], [0.125, 0.0, 0.0], [0.25, q, 0.0]];
        let [p0, p1, p2] = poles;
        let forward = super::super::RolledOff {
            surface: Arc::new(flat.clone()),
            seam: seam(a, poles),
            span: [a, 1.0],
            fin: Sense::Forward,
            seed: Point2::new(0.125, 0.0),
            on: [None; 2],
            vertex: None,
            before: None,
        };
        let reversed = super::super::RolledOff {
            seam: seam(a, [p2, p1, p0]),
            span: [1.0, 2.0],
            fin: Sense::Reversed,
            ..forward.clone()
        };
        for (name, lead) in [("forward", &forward), ("reversed", &reversed)] {
            for d in [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, -1.0, 0.0)] {
                let l = led_len(lead, &flat, 0.0, c, d, foot).unwrap();
                assert!(
                    (l - 0.1875).abs() < 1e-12,
                    "a {a}, q {q}, {name}, d {d:?}: {l}"
                );
            }
        }
    }
}

/// t2's reproducer (1218zzBX): [`a_chain_of_leads_measures_over_each_face_rolled_off`]'s chain
/// with the earliest lead rolled off only below spine parameter 1 (its stretch `[None, Some(1)]`), read at
/// the spine's `t = 0`, where it holds. The length is `1 + sqrt(2) + 0.5` however the outer
/// seam is parameterized: its crossing at seam parameter 8 (origin `y = -8`) or 0.5 (origin
/// `y = -1/2`). Judged at the seam's root instead of the station, the earlier lead was dropped
/// at 8 (2.736) and kept at 0.5.
#[test]
fn an_earlier_lead_is_judged_at_the_station_not_the_seam_s_root() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let plane =
        |o: Point3, n: Vec3, u: Vec3| Surface::Plane(Plane::new(Frame::new(o, n, u).unwrap()));
    let floor = plane(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let ramp = plane(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(-h, 0.0, h),
        Vec3::new(h, 0.0, h),
    );
    let top = plane(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let seam = |x: f64, y: f64, z: f64| {
        Curve::Line(Line::new(Point3::new(x, y, z), Vec3::new(0.0, 1.0, 0.0)).unwrap())
    };
    let first = Arc::new(super::super::RolledOff {
        surface: Arc::new(floor),
        seam: seam(1.0, -8.0, 0.0),
        span: [0.0, 16.0],
        fin: Sense::Forward,
        seed: Point2::new(1.0, 0.0),
        on: [None, Some(1.0)],
        vertex: None,
        before: None,
    });
    let want = 1.0 + core::f64::consts::SQRT_2 + 0.5;
    for (y, span) in [(-8.0, [0.0, 16.0]), (-0.5, [-7.5, 8.5])] {
        let chained = super::super::RolledOff {
            surface: Arc::new(ramp.clone()),
            seam: seam(2.0, y, 1.0),
            span,
            fin: Sense::Forward,
            seed: Point2::new(core::f64::consts::SQRT_2, 0.0),
            on: [None; 2],
            vertex: None,
            before: Some(first.clone()),
        };
        let (c, d) = (Vec3::ZERO, Vec3::new(0.0, 1.0, 0.0));
        let l = led_len(&chained, &top, 0.0, c, d, Point2::new(2.5, 0.0)).unwrap();
        assert!((l - want).abs() < 1e-12, "origin y {y}: {l} vs {want}");
    }
}

/// Row `PF1992`: a support rolled onto off one led past each end of its link is led, at each
/// station, over the lead that held there on the support left ([`super::super::Support::led_over`]):
/// the start's before the first joint, the end's past the second, none between. Its first
/// lead read everywhere was the start's past the end too.
#[test]
fn a_support_rolled_onto_keeps_the_leads_of_each_end() {
    let plane = |z: f64| {
        let (o, up) = (Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0));
        Surface::Plane(Plane::new(
            Frame::new(o, up, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        ))
    };
    let lead = |z: f64, on| super::super::RolledOff {
        surface: Arc::new(plane(z)),
        seam: Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap()),
        span: [-1.0, 1.0],
        fin: Sense::Forward,
        seed: Point2::new(0.0, 0.0),
        on,
        vertex: None,
        before: None,
    };
    let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap());
    let bare = |z: f64| Support::new(Arc::new(plane(z)), Side::Front, rail.clone());
    let (start, end) = (lead(1.0, [None, Some(0.0)]), lead(2.0, [Some(1.0), None]));
    let off = bare(3.0).led_by_all(vec![start.clone(), end.clone()]);
    let on = bare(4.0).led_over(&off, lead(3.0, [None; 2]));
    let before = |t: f64| on.lead_at(t).unwrap().before.as_deref().cloned();
    assert_eq!(before(-0.5), Some(start));
    assert_eq!(before(0.5), None);
    assert_eq!(before(1.5), Some(end));
}

/// [`super::led_arc`]'s length alone (its gradient is the station's, tested there).
fn led_len(
    lead: &super::super::RolledOff,
    s: &Surface,
    t: f64,
    c: Vec3,
    d: Vec3,
    uv: Point2,
) -> Option<f64> {
    super::alone(|work| super::led_arc(lead, s, t, c, d, uv, work)).map(|(l, _)| l)
}

/// Row PF6126: the feet's rate along a chamfer held from the edge whose foot nears, stands on
/// and passes the seam it was rolled over: the plane `x = 1` rolled onto the unit cylinder
/// about `z`, the spine running to the seam at slope `k` in the plane. The section over the
/// cylinder is `z = z_c - k (sin th - y_c)`, of speed `sqrt(1 + k^2 cos^2 th)` along the angle
/// `th`, and the length held gives `th' = k sqrt(1 + k^2) / sqrt(1 + k^2 cos^2 th)` and `z' =
/// 1 + k^2 - k cos th th'` for the spine's unit rate in `z`. The rate is a central difference
/// (row PF1992): the feet's second derivative jumps at the seam, by less than 1 here, so within a
/// step of it the difference is off by up to a quarter of the step times the jump.
#[test]
fn a_held_chamfers_rate_is_its_own_up_to_the_seam_it_rolled_over() {
    use scx_num::fmath::cos;
    use scx_num::frame::Sense;

    use super::super::RolledOff;
    use crate::Cylinder;

    let [x, z] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
    let k = 0.5_f64;
    let long = (1.0 + k * k).sqrt();
    let along = Vec3::new(0.0, k, 1.0) * (1.0 / long);
    let c = Point3::new(1.0, -0.5, 0.0);
    let a = Point3::new(1.0, 0.0, 0.0);
    let cyl = Cylinder::new(
        Frame::new(Point3::ORIGIN, z, x).unwrap(),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let lead_plane = Plane::new(Frame::new(a, x, Vec3::new(0.0, 1.0, 0.0)).unwrap());
    let side = Plane::new(Frame::new(c, Vec3::new(0.0, 1.0, -k), along).unwrap());
    let speed = |th: f64| (1.0 + k * k * cos(th) * cos(th)).sqrt();
    // the difference's step grows with the parameter
    for t in [0.0, 12.0] {
        let spine = Curve::Line(Line::new(c - along * t, along).unwrap());
        for th in [-1e-3, -2e-5, -1e-6, 0.0, 1e-6, 2e-5, 1e-3, 0.3] {
            // the section's length from the seam to `th`, by Simpson's rule
            let n = 200;
            let arc: f64 = (0..=n)
                .map(|i| {
                    let w = match i {
                        0 => 1.0,
                        i if i == n => 1.0,
                        i if i % 2 == 1 => 4.0,
                        _ => 2.0,
                    };
                    w * speed(th * f64::from(i) / f64::from(n))
                })
                .sum::<f64>()
                * th
                / f64::from(3 * n);
            let lead = RolledOff {
                surface: Arc::new(Surface::Plane(lead_plane)),
                seam: Curve::Line(Line::new(a, z).unwrap()),
                span: [-1.0, 1.0],
                // the plane's normal is `x` and the seam runs along `z`: rolled off is `y < 0`
                fin: Sense::Forward,
                seed: Point2::new(0.0, 0.0),
                on: [None, None],
                vertex: None,
                before: None,
            };
            let b = Blend::new(
                [
                    Support::new(Arc::new(Surface::Cylinder(cyl)), Side::Front, rail())
                        .led_by(lead),
                    Support::new(Arc::new(Surface::Plane(side)), Side::Front, rail()),
                ],
                spine.clone(),
                Size::Chords([Length::from_mm(0.5 * long + arc), Length::from_mm(0.5)]),
                Section::Chord,
            )
            .unwrap();
            // compared in space: the cylinder's `u` is its rational arc's, not the angle
            let feet = [
                Vec3::new(cos(th), sin(th), -k * (sin(th) + 0.5)),
                Vec3::new(0.5, -0.5, 0.0),
            ];
            let seed = [Point2::new(th, feet[0].z), Point2::new(0.0, -0.5)];
            let [p, q] = b.feet_from(t, seed).unwrap().uv;
            let dth = k * long / speed(th);
            let dz = 1.0 + k * k - k * cos(th) * dth;
            let rates = [
                Vec3::new(-sin(th) * dth, cos(th) * dth, dz) * (1.0 / long),
                along,
            ];
            for on in [Approach::Above, Approach::Below] {
                let x = [p.x, p.y, q.x, q.y];
                let near = |u: f64| {
                    let [p, q] = b.feet_from(u, [p, q])?.uv;
                    Ok::<_, super::StationError>([p.x, p.y, q.x, q.y])
                };
                let got = b.rate_on(t, x, on, false, None, near).unwrap().unwrap();
                for (k, uv) in [p, q].into_iter().enumerate() {
                    let j = b.supports()[k].surface().jet::<1>(uv, [Approach::Above; 2]);
                    let at = j.get(0, 0).unwrap();
                    let rate =
                        j.get(1, 0).unwrap() * got[2 * k] + j.get(0, 1).unwrap() * got[2 * k + 1];
                    let (off, slip) = ((at - feet[k]).length(), (rate - rates[k]).length());
                    assert!(off <= 1e-9, "t {t} th {th} foot {k}: {at:?}, {off}");
                    let step = super::super::rail::SAMPLED_STEP * (1.0 + t);
                    let most = 1e-7 + if th.abs() <= step { 0.25 * step } else { 0.0 };
                    assert!(slip <= most, "t {t} th {th} foot {k}: {rate:?}, {slip}");
                }
            }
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

/// The section's length to a foot that is the point it is measured from, the two read apart by
/// a rounding along the edge's own direction `d`, is that rounding and no refusal, on a curved
/// face as on a plane: a roll-on piece's first station stands on the seam (row `PF1992`, the
/// slanted strip's chamfer of 1.5 rolling onto its rim's round).
#[test]
fn the_length_to_a_foot_on_the_seam_is_none_of_the_round() {
    use crate::Cylinder;
    let round = Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap();
    let round = Surface::Cylinder(round);
    let uv = Point2::new(0.3, 2.5);
    let foot = round.point(uv) - Point3::ORIGIN;
    for by in [0.0, 4.4e-16, -4.4e-16, 1e-14] {
        let from = foot + Vec3::Z * by;
        let len =
            super::alone(|work| super::section_arc(&round, foot, Vec3::Z * 10.0, from, uv, work))
                .unwrap();
        assert!(len <= 1.1e-14, "{by}: {len}");
    }
    // and just past it the arc, its chord's length to the chord's cube over 24 radii squared
    let from = round.point(Point2::new(0.3 - 1e-6, 2.5)) - Point3::ORIGIN;
    let len = super::alone(|work| super::section_arc(&round, foot, Vec3::Z * 10.0, from, uv, work))
        .unwrap();
    let chord = (foot - from).length();
    assert!(chord > 1e-7 && (len - chord).abs() < 1e-14, "{len} {chord}");
}

/// Row `PF1992`: where a held chamfer closes at a tangent end its section is its two feet, one
/// point, with no chord for a held length to be read along: the section's own limit. There the
/// feet stand on the edge exactly; a little before the end the points are the ones the whole
/// section reads, and they run to the edge as the chord does.
#[test]
fn a_closed_chord_section_is_its_two_feet() {
    let c = Vec3::new(1.0, 0.0, 0.0);
    let reach = Vec3::new(0.99, -1.0, 0.0).length();
    // the seed fraction 1 puts both feet at the asked distance, 0 on the edge
    let (b, whole) = round_and_plane_blend(0.99, 1.57, 1.0, 1.0);
    assert!((super::points_at(&b, whole).unwrap()[1] - c).length() > 0.99 * reach);
    let (b, at_end) = round_and_plane_blend(0.99, 1.57, 1.0, 0.0);
    let closed = super::points_at(&b, at_end).unwrap();
    // the whole section has an answer there only where the length to a foot on the edge is read
    // as none ([`super::section_arc`]), and then the same points
    assert!(super::feet_at(&b, 0.0, at_end).is_none_or(|f| f.p == closed));
    for p in closed {
        assert!((p - c).length() <= 1e-15, "{p:?}");
    }
    for short in [1e-3, 1e-6] {
        let (b, near) = round_and_plane_blend(0.99, 1.57, 1.0, short);
        let read = super::feet_at(&b, 0.0, near).unwrap().p;
        assert_eq!(super::points_at(&b, near).unwrap(), read, "{short}");
        let off = (read[1] - c).length() / reach;
        assert!((off - short).abs() <= 1e-9, "{short}: {off}");
    }
}

/// Two equal round bars of 10 mitred square, a chamfer of 0.5 along the hollow half: from the
/// half's middle to its end, where the bars turn tangent, the chamfer starts to narrow where its
/// chord lies along the bars, its feet on their top lines. There the edge stands `0.5 / sqrt 2`
/// off each line to the third order, so `0.5 / (10 sqrt 2)` of a turn's angle from the end. The
/// search steps along the edge further than the chamfer is wide, and no start was found.
#[test]
fn a_hollow_mitre_s_chamfer_starts_to_narrow_where_its_feet_reach_the_bars_top_lines() {
    use crate::Cylinder;
    use core::f64::consts::{FRAC_PI_2, SQRT_2};
    use scx_curve::Ellipse;

    let o = Point3::ORIGIN;
    let [x, y, z] =
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|[x, y, z]| Vec3::new(x, y, z));
    let r = Length::from_mm(10.0);
    let bar =
        |axis, from| Cylinder::new(Frame::new(o, axis, from).unwrap(), r, Sense::Forward).unwrap();
    let (down, along) = (bar(z, x), bar(x, z));
    let e = Vec3::new(1.0, 0.0, -1.0) * (1.0 / SQRT_2);
    let spine = Ellipse::new(
        Frame::new(o, e.cross(y), e).unwrap(),
        Length::from_mm(10.0 * SQRT_2),
        r,
        Sense::Forward,
    )
    .unwrap();
    for d in [0.5, 0.05] {
        let b = Blend::new(
            [down, along]
                .map(|c| Support::new(Arc::new(Surface::Cylinder(c)), Side::Front, rail())),
            Curve::Ellipse(spine),
            Size::Chords([d; 2].map(Length::from_mm)),
            Section::Chord,
        )
        .unwrap()
        .narrowing_to([true; 2]);
        let seed = [
            down.invert(Point3::new(10.0, 0.0, -10.0 - d), None)
                .foot()
                .at,
            along
                .invert(Point3::new(10.0 + d, 0.0, -10.0), None)
                .foot()
                .at,
        ];
        let want = d / (10.0 * SQRT_2);
        for end in [FRAC_PI_2, -FRAC_PI_2] {
            let found = b.narrows_from(0.0, end, seed, 1e-5).unwrap();
            let left = (end - found).abs();
            assert!(
                (left - want).abs() < 2.0 * want * want * want,
                "{d} {end}: {left}, {want}"
            );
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

/// t2 1245A point 2: a Newton step whose end has no foot is halved into one that has, and the
/// station is found: the first end's reason is not the answer. The floor `z = 0` stands still
/// across its last strip (every `v` below 0.3 is `y = 2`), so no normal is there. From the slow
/// strip near `y = 0.3` the full step ends in it, half of it at `y > 1` on the steep strip, and the
/// next step is the root `y = 1`: for a chamfer held 1 from the edge along the `x` axis, and for
/// a ball of radius 1 along `(t, 1, -1)`.
#[test]
fn a_step_halved_back_onto_the_face_is_no_missing_foot() {
    let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![0.0, 0.0, 0.3, 0.6, 0.9, 1.0, 1.0]).unwrap();
    let ys = [2.0, 2.0, 0.5, 0.2, 0.0];
    let net = [0.0, 1.0].iter().flat_map(|&x| ys.map(|y| [x, y, 0.0]));
    let net = Net::new(2, 5, net.collect()).unwrap();
    let floor = NurbsSurface::new(us, vs, net, None).unwrap();
    let floor = Surface::Nurbs(Arc::new(floor));
    let t = 0.5;
    let mm = Length::from_mm;
    let held = (
        Point3::ORIGIN,
        Size::Chords([mm(1.0), mm(1.0)]),
        Section::Chord,
    );
    let ball = (
        Point3::new(0.0, 1.0, -1.0),
        Size::Constant(mm(1.0)),
        Section::Circle,
    );
    for (from, size, section) in [held, ball] {
        let spine = Curve::Line(Line::new(from, Vec3::X).unwrap());
        let b = Blend::new(
            [floor.clone(), wall()].map(|s| Support::new(Arc::new(s), Side::Front, rail())),
            spine,
            size,
            section,
        )
        .unwrap();
        let start = [Point2::new(t, 0.8), Point2::new(t, 1.0)];
        let near = b.feet_settled_from(t, start).unwrap();
        for (got, want) in near
            .feet
            .iter()
            .zip([Point3::new(t, 1.0, 0.0), Point3::new(t, 0.0, -1.0)])
        {
            assert!((*got - want).length() < 1e-12, "{got:?} for {want:?}");
        }
        // a start on the strip itself has no foot, and says so
        let none = b.feet_settled_from(t, [Point2::new(t, 0.1), Point2::new(t, 1.0)]);
        assert_eq!(
            none,
            Err(super::super::StationError::NoFoot { t, support: 0 })
        );
    }
}

/// The face `y = h(x)` along `z`, `h` the cubic B-spline bump on the knots 0.45, 0.475, 0.5, 0.525,
/// 0.55 with `peak` at 0.5, over `x` in `[0, 1]`: as a sweep of its curve and as a net.
fn rib(peak: f64) -> [Surface; 2] {
    rib_on([0.45, 0.475, 0.5, 0.525, 0.55], peak)
}

/// [`rib`] on the five even knots `inner` about 0.5.
fn rib_on(inner: [f64; 5], peak: f64) -> [Surface; 2] {
    let knots: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
    // the point over each basis function at its Greville abscissa, so `x` is the parameter
    let points: Vec<[f64; 3]> = (0..9)
        .map(|i| {
            let x = (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
            [x, if i == 4 { 1.5 * peak } else { 0.0 }, 0.0]
        })
        .collect();
    let kv = KnotVector::new(3, knots).unwrap();
    let curve = scx_nurbs::NurbsCurve::new(kv.clone(), points.clone(), None).unwrap();
    let range = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let up = scx_num::extent1d::Extent1d::new(-2.0, 2.0).unwrap();
    let swept = crate::Extrusion::new(&Curve::Nurbs(Arc::new(curve)), range, Vec3::Z, up).unwrap();
    let swept = Surface::Procedural(Arc::new(crate::Procedural::new(swept).unwrap()));
    let net = points
        .iter()
        .flat_map(|&[x, y, _]| [[x, y, -2.0], [x, y, 2.0]]);
    let net = Net::new(9, 2, net.collect()).unwrap();
    let across = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
    let net = NurbsSurface::new(kv, across, net, None).unwrap();
    [swept, Surface::Nurbs(Arc::new(net))]
}

/// Row `PF5973`: a section that starts on a line of a net and leaves it by a hair over its whole
/// length is read. On the net of a tube of radius 2, closed at 0, the plane leans off the ruling by
/// 1e-9 down to 1e-12, to either side, through a point a rounding beside it, as an edge's is; the
/// length to the foot 1 up is 1.
#[test]
fn a_section_all_but_along_the_line_it_starts_on_is_read() {
    use scx_num::extent2d::Extent2d;
    let tube = crate::Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap();
    let tube = Surface::Cylinder(tube);
    let turn = tube.domain().u.period().unwrap();
    let over = Extent2d::from_bounds(0.0, -3.0, turn, 3.0).unwrap();
    let net = tube.to_nurbs(&over).unwrap();
    let net = Surface::Nurbs(Arc::new(net.with_period(ParamAxis::U).unwrap()));
    for line in [0.0, 0.25 * turn, turn] {
        let from = net.point(Point2::new(line, 0.0)) - Point3::ORIGIN;
        let round = Vec3::Z.cross(from) * 0.5;
        let from = from + round * 3e-15;
        for lean in [1e-9, 1.5e-11, 1e-12] {
            for lean in [lean, -lean] {
                let foot = Point2::new(line + lean, 1.0);
                let square = round - Vec3::Z * lean;
                let len = super::alone(|w| super::section_arc(&net, from, square, from, foot, w));
                let len = len.unwrap_or_else(|| panic!("line {line}, lean {lean}: not read"));
                assert!((len - 1.0).abs() < 1e-9, "line {line}, lean {lean}: {len}");
            }
        }
    }
}

/// t2 1288T point 2: the section `y = 0` of a sheet creased along `x = 0`, from `x = -1` to 1, is cut
/// at the crease wherever the net's own parameters start, `x = 256 (u - k)` at `k` 0 and 2^35. There
/// both ends stand within a thousand roundings of the crease's line and a millimetre from it, and
/// neither is its crossing. The chord is `(2, 0, 1/4)`: the crease is `2 / 4.0625` along it.
#[test]
fn a_crease_far_out_in_the_parameters_is_crossed_where_it_stands() {
    for k in [0.0, 34_359_738_368.0] {
        let points = [-0.25, 0.0, 0.25].into_iter().flat_map(|u: f64| {
            let x = 256.0 * u;
            [-1.0, 1.0].map(|y| [x, y, 0.25 * x.max(0.0)])
        });
        let net = NurbsSurface::new(
            KnotVector::new(1, vec![k - 0.25, k - 0.25, k, k + 0.25, k + 0.25]).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, points.collect()).unwrap(),
            None,
        )
        .unwrap();
        let sheet = Surface::Nurbs(Arc::new(net));
        let from = Vec3::new(-1.0, 0.0, 0.0);
        let foot = Point2::new(k + 0.003_906_25, 0.0);
        let g = super::cover::Graph::new(&sheet, (Vec3::ZERO, Vec3::Y), from, foot).unwrap();
        let places = super::alone(|w| super::cover::cover(&g, foot, w)).unwrap();
        assert_eq!(places.len(), 3, "{k}: {places:?}");
        assert!((places[1].tau - 2.0 / 4.0625).abs() < 1e-12, "{places:?}");
        assert_eq!(places[1].at, Some(Point2::new(k, 0.0)), "{places:?}");
        assert_eq!((places[0].tau, places[2].tau), (1.0, 0.0), "{places:?}");
        let len = super::alone(|w| super::section_arc(&sheet, Vec3::ZERO, Vec3::Y, from, foot, w));
        // the two legs; at 2^35 a place between the ends has no parameter to write it by, and a
        // length then is not read
        let want = 1.0 + scx_num::fmath::hypot(1.0, 0.25);
        assert!(len.is_some() || k > 0.0, "no length");
        assert!(
            len.is_none_or(|len| (len - want).abs() < 1e-12),
            "{k}: {len:?}, not {want}"
        );
    }
}

/// t2 1245A point 1: a rib between two of the nodes a section's length was read at. Its two sides
/// count: the length to `(1, 0)` past a rib 0.2 high on a foot 0.1 wide is 1.33, not 1, by the
/// bump's own closed slope summed apart from any surface. And a rib 0.6 high comes through the
/// chord from `(1, 0)` to `(0, 1)`, which one 0.2 high does not reach.
#[test]
fn a_rib_between_two_nodes_is_part_of_the_section() {
    let (o, up) = (Vec3::ZERO, Vec3::Z);
    // the slope of the bump of height 1 at `x`, by the cardinal cubic spline's two pieces
    let slope = |x: f64| {
        let s = (x - 0.5) / 0.025;
        let a = s.abs();
        let by = if a < 1.0 {
            2.0 * a - 1.5 * a * a
        } else {
            0.5 * (2.0 - a) * (2.0 - a)
        };
        -1.5 * by * s.signum() / 0.025
    };
    let truth = |peak: f64| {
        let n = 4000;
        let h = 0.1 / f64::from(n);
        let speed = |k: i32| scx_num::fmath::hypot(peak * slope(0.45 + h * f64::from(k)), 1.0);
        let inner: f64 = (1..n)
            .map(|k| speed(k) * if k % 2 == 0 { 2.0 } else { 4.0 })
            .sum();
        0.9 + (speed(0) + speed(n) + inner) * h / 3.0
    };
    assert!(truth(0.2) > 0.9 + 2.0 * scx_num::fmath::hypot(0.05, 0.2));
    let side = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let side = Surface::Plane(Plane::new(side));
    // and t2 1257M point 1: the same rib on five knots 2^-33 apart, all within 1e-9 of the chord, is
    // up and down again, twice its peak on a foot of no width to speak of. As a sweep its rates are
    // not enclosed over spans so thin, and it is not read: never read as the flat face beside it
    let close = [-2.0, -1.0, 0.0, 1.0, 2.0].map(|k| 0.5 + k * scx_num::fmath::powi(2.0, -33));
    let mut ribs = Vec::new();
    for (peak, crossed) in [(0.2, false), (0.6, true)] {
        ribs.extend(rib(peak).map(|face| (peak, crossed, face, truth(peak))));
        let [swept, net] = rib_on(close, peak);
        let foot = Point2::new(1.0, 0.0);
        let read = super::alone(|w| super::section_arc(&swept, o, up, o, foot, w));
        assert_eq!(read, None, "{peak}");
        ribs.push((peak, crossed, net, 1.0 + 2.0 * peak));
    }
    for (peak, crossed, face, want) in ribs {
        let foot = Point2::new(1.0, 0.0);
        let len = super::alone(|w| super::section_arc(&face, o, up, o, foot, w))
            .unwrap_or_else(|| panic!("{peak}, want {want}: not read"));
        assert!((len - want).abs() < 2e-3 * want, "{peak}: {len} for {want}");
        let on_side = side.invert(
            Point3::new(0.0, 1.0, 0.0),
            None,
            None,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        );
        let feet = [foot, on_side.unwrap().foot().at];
        let b = Blend::new(
            [face, side.clone()].map(|s| Support::new(Arc::new(s), Side::Front, rail())),
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap()),
            Size::Chords([want, 1.0].map(Length::from_mm)),
            Section::Chord,
        )
        .unwrap();
        let cross = b
            .chord_crosses(
                0.0,
                feet,
                1e-9,
                &mut scx_num::budget::Budget::unlimited(),
                &scx_num::budget::Stop::new(),
            )
            .unwrap();
        assert_eq!(cross.map(|c| c.support), crossed.then_some(0), "{peak}");
    }
}

/// A length asked for again at the same station and foot is the one read before, to the bit and for no
/// work; at another foot, another station or by another direction it is read anew, and after the work
/// has ended it is not given.
#[test]
fn a_length_read_twice_at_one_foot_is_followed_once() {
    let [_, net] = rib(0.2);
    let side = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let side = Surface::Plane(Plane::new(side));
    let b = Blend::new(
        [net, side].map(|s| Support::new(Arc::new(s), Side::Front, rail())),
        Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap()),
        Size::Chords([1.0, 1.0].map(Length::from_mm)),
        Section::Chord,
    )
    .unwrap();
    let (o, up) = (Vec3::ZERO, Vec3::Z);
    let leant = Vec3::new(0.0, 0.0, 2.0);
    let feet = |x: f64| [Point2::new(x, 0.0); 2];
    let alone = |t, d, uv| super::alone(|w| super::held_length(&b, 0, t, o, d, uv, w)).unwrap();
    super::alone(|w| {
        let first = super::held_length(&b, 0, 0.0, o, up, feet(1.0), w).unwrap();
        let used = w.budget.used();
        assert!(used > 0);
        let again = super::held_length(&b, 0, 0.0, o, up, feet(1.0), w).unwrap();
        assert_eq!((again, w.budget.used()), (first, used));
        let mut used = used;
        for (t, d, uv) in [
            (0.0, up, feet(0.9)),
            (0.5, up, feet(0.9)),
            (0.5, leant, feet(0.9)),
        ] {
            let read = super::held_length(&b, 0, t, o, d, uv, w).unwrap();
            assert_eq!(read, alone(t, d, uv), "{t}, {d:?}");
            assert!(w.budget.used() > used, "{t}, {d:?}");
            used = w.budget.used();
        }
        assert!(w.charge(u64::MAX).is_none());
        let ended = super::held_length(&b, 0, 0.5, o, leant, feet(0.9), w);
        assert_eq!(ended, Err(0));
    });
}

/// t2 1245A point 1, a span entered and left again between two nodes: the face is flat up to its
/// knot line and rises at `steep` beyond it, and its parameters are bent so that the section passes
/// the line by 0.00064 over the 0.08 about its middle, where no node of the whole stands. Its length
/// is the flat part's and twice a parabola's arm.
#[test]
fn a_span_touched_between_two_nodes_is_part_of_the_section() {
    let (o, d) = (Vec3::ZERO, Vec3::Y);
    let (line, steep) = (0.09936, 100.0);
    // `y = v - 0.4 u (1 - u)`, `z = steep (v - line)` past the line
    let bend = [0.0, 0.2, 0.0];
    let rows = [(-0.5, 0.0), (line, 0.0), (0.6, steep * (0.6 - line))];
    let net = [0.0, 0.5, 1.0]
        .into_iter()
        .zip(bend)
        .flat_map(|(x, q)| rows.map(|(v, z)| [x, v - q, z]));
    let net = Net::new(3, 3, net.collect()).unwrap();
    let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![-0.5, -0.5, line, 0.6, 0.6]).unwrap();
    let face = Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()));
    let len =
        super::alone(|w| super::section_arc(&face, o, d, o, Point2::new(1.0, 0.0), w)).unwrap();
    // z' = steep * 0.4 (1 - 2u): from the middle out, the slope runs from 0 to `most`
    let half = 0.04;
    let most: f64 = steep * 0.8 * half;
    let edge = scx_num::fmath::hypot(most, 1.0);
    let arm = 0.5 * half * (edge + scx_num::fmath::ln(most + edge) / most);
    let want = 1.0 - 2.0 * half + 2.0 * arm;
    assert!(want > 1.07, "{want}");
    // four nodes on the bent part, which the quadrature reads to 1.1e-3
    assert!((len - want).abs() < 2e-3, "{len} for {want}");
}

/// A section along a knot line, and one on a slant over many, are read as on the one span the same
/// face is with no lines: a bent sheet `z = x (1 - x)` cut into spans.
#[test]
fn a_section_along_a_knot_line_reads_as_on_one_span() {
    let sheet = |cuts: usize| {
        let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = [[0.0, 0.0], [0.5, 0.5], [1.0, 0.0]];
        let net = net.iter().flat_map(|&[x, z]| [[x, -1.0, z], [x, 1.0, z]]);
        let net = Net::new(3, 2, net.collect()).unwrap();
        let mut n = NurbsSurface::new(us, vs, net, None).unwrap();
        for k in 1..cuts {
            let k = k as f64 / cuts as f64;
            for axis in [ParamAxis::U, ParamAxis::V] {
                n = n.insert_knot(axis, k, 1).unwrap();
            }
        }
        Surface::Nurbs(Arc::new(n))
    };
    for (d, to) in [
        (Vec3::Y, Point2::new(1.0, 0.5)),
        (Vec3::new(-0.7, 1.0, 0.0), Point2::new(1.0, 0.85)),
    ] {
        let read = |cuts: usize| {
            let s = sheet(cuts);
            super::alone(|w| super::section_arc(&s, Vec3::ZERO, d, Vec3::ZERO, to, w)).unwrap()
        };
        let whole = read(1);
        for cuts in [2, 8] {
            let len = read(cuts);
            assert!((len - whole).abs() < 1e-7, "{cuts}: {len} for {whole}");
        }
    }
    // the plane leaned by a rounding or more, so the section drifts off the line it starts on, and
    // started off the line by less than its parameter shows, so the plane meets the line a little
    // before the start or after it (row PF8352): a hole's mouth met its shaft's net's line so, its
    // plane 4.9e-14 off the line and its start 5.6e-17
    let mut lost = Vec::new();
    for k in 1..=16 {
        for lean in [1.0, -1.0].map(|s| s * 4.9 * scx_num::fmath::powi(10.0, -k)) {
            for start in [0.0, 5.6e-17, -5.6e-17, 1e-15, 1e-12] {
                let from = Vec3::new(0.0, start, 0.0);
                let read = |cuts: usize| {
                    let (s, d) = (sheet(cuts), Vec3::new(lean, 1.0, 0.0));
                    let to = Point2::new(1.0, 0.5 + 0.5 * (start - lean));
                    super::alone(|w| super::section_arc(&s, from, d, from, to, w))
                };
                let whole = read(1).unwrap();
                for cuts in [2, 8] {
                    let len = read(cuts);
                    if !len.is_some_and(|l| (l - whole).abs() < 1e-7) {
                        lost.push((lean, start, cuts, len));
                    }
                }
            }
        }
    }
    assert!(lost.is_empty(), "{lost:?}");
}

/// t2 1277O: a rib on a flat strip, whole, within a rounding of the section's start in the parameter.
/// The strip is `x = u / h`, so at `h = 2^-35` the rib's three lines are within 1.8e-13 of `u = 0`
/// and 6e-3 mm off it in space. It is up and down again, whatever the parameters' scale.
#[test]
fn a_rib_within_a_rounding_of_the_start_is_part_of_the_section() {
    let foot = 1.0 / 512.0;
    let want = 1.0 - 2.0 * foot + 2.0 * scx_num::fmath::hypot(foot, 0.2);
    let rows = [
        (-1.0, 0.0),
        (foot, 0.0),
        (2.0 * foot, 0.2),
        (3.0 * foot, 0.0),
        (2.0, 0.0),
    ];
    for k in [0, 20, 35] {
        let h = scx_num::fmath::powi(2.0, -k);
        let ends = [-1.0, -1.0, foot, 2.0 * foot, 3.0 * foot, 2.0, 2.0];
        let along = KnotVector::new(1, ends.map(|x| x * h).to_vec()).unwrap();
        let up = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        for axis in [0, 1] {
            let (net, us, vs, at) = if axis == 0 {
                let net = (rows.iter()).flat_map(|&(x, y)| [[x, y, -1.0], [x, y, 1.0]]);
                let net = Net::new(5, 2, net.collect()).unwrap();
                (net, along.clone(), up.clone(), Point2::new(h, 0.0))
            } else {
                let net = [-1.0, 1.0].into_iter();
                let net = net.flat_map(|z| rows.map(|(x, y)| [x, y, z]));
                let net = Net::new(2, 5, net.collect()).unwrap();
                (net, up.clone(), along.clone(), Point2::new(0.0, h))
            };
            let face = Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()));
            let len =
                super::alone(|w| super::section_arc(&face, Vec3::ZERO, Vec3::Z, Vec3::ZERO, at, w))
                    .unwrap_or_else(|| panic!("h 2^-{k}, axis {axis}: not read"));
            assert!(
                (len - want).abs() < 1e-9,
                "h 2^-{k}, axis {axis}: {len} for {want}"
            );
        }
    }
}

/// The nets of t2 1279K and 1282Z, by `u` then by `v` in the first direction, with the foot at
/// `(q, 1)`: `(v, max(u, 0) - q v, min(u, 0) + h max(u, 0) - h f(v))`, `f = (v + 5/8)^2 - (r + 5/8)^2`
/// up to 3/2 and from there constant, or with `runs_on` a straight line that would be 0 at 1/10;
/// `q = f(1)`, `r = 127/128`.
fn beside_then_across(h: f64, runs_on: bool) -> [(Surface, Point2); 2] {
    let (r, m) = (127.0 / 128.0, 0.625);
    let from_r = -(r + m) * (r + m);
    let f = |v: f64| (v + m) * (v + m) + from_r;
    let (q, top): (f64, f64) = (f(1.0), f(1.5));
    let slope = if runs_on { top / 1.4 } else { 0.0 };
    // the poles of `v` and of `f` on the two quadratic spans
    let poles = [
        (-0.5, f(-0.5)),
        (0.5, (m - 0.5) * (m + 1.5) + from_r),
        (1.5, top),
        (2.25, top + 0.75 * slope),
        (3.0, top + 1.5 * slope),
    ];
    let at = |u: f64, (v, f): (f64, f64)| {
        let (up, down) = (u.max(0.0), u.min(0.0));
        [v, up - q * v, down + h * up - h * f]
    };
    let us = KnotVector::new(1, vec![-8.0, -8.0, 0.0, 8.0, 8.0]).unwrap();
    let vs = vec![-0.5, -0.5, -0.5, 1.5, 1.5, 3.0, 3.0, 3.0];
    let vs = KnotVector::new(2, vs).unwrap();
    let rows = [-8.0, 0.0, 8.0];
    let by_u = rows.iter().flat_map(|&u| poles.map(|p| at(u, p)));
    let by_v = poles.iter().flat_map(|&p| rows.map(|u| at(u, p)));
    let by_u = Net::new(3, 5, by_u.collect()).unwrap();
    let by_v = Net::new(5, 3, by_v.collect()).unwrap();
    let face = |us: &KnotVector, vs: &KnotVector, net| {
        let net = NurbsSurface::new(us.clone(), vs.clone(), net, None).unwrap();
        Surface::Nurbs(Arc::new(net))
    };
    [
        (face(&us, &vs, by_u), Point2::new(q, 1.0)),
        (face(&vs, &us, by_v), Point2::new(1.0, q)),
    ]
}

/// t2 1279K: a section that keeps beside a line for most of its way and then crosses it. On
/// [`beside_then_across`] the section by `z = 0` has `u = h f(v)` up to `r` and `u = f(v)` past it, so
/// at `h = 2^-35` its start stands 6.5e-11 off the line it crosses at `r = 127/128`. Newton along the
/// line from that start ends where `f` is constant; where it runs on (t2 1282Z) it goes to and fro
/// between 1.54 and 0.1, 6.1e-11 off the plane there.
#[test]
fn a_line_crossed_far_from_the_end_beside_it_is_crossed_there() {
    let (r, m): (f64, f64) = (127.0 / 128.0, 0.625);
    let q = (1.0 + m) * (1.0 + m) - (r + m) * (r + m);
    let arc = |s: f64| 0.5 * (s * scx_num::fmath::hypot(1.0, s) + scx_num::fmath::asinh(s));
    let slope = |v: f64| 2.0 * (v + m) - q;
    let want = r * scx_num::fmath::hypot(1.0, q) + 0.5 * (arc(slope(1.0)) - arc(slope(r)));
    assert!((want - 1.018_823_748).abs() < 1e-9, "{want}");
    for k in [0, 20, 35] {
        for runs_on in [false, true] {
            let faces = beside_then_across(scx_num::fmath::powi(2.0, -k), runs_on);
            for (axis, (face, foot)) in faces.into_iter().enumerate() {
                let what = format!("h 2^-{k}, axis {axis}, runs on {runs_on}");
                let len = super::alone(|w| {
                    super::section_arc(&face, Vec3::ZERO, Vec3::Z, Vec3::ZERO, foot, w)
                })
                .unwrap_or_else(|| panic!("{what}: not read"));
                assert!((len - want).abs() < 1e-8, "{what}: {len} for {want}");
            }
        }
    }
}

/// The same crossing asked for by itself: it is found where it is, over the whole section and from any
/// box of `v` that holds it, and there is none in a box that ends before it, however near the plane
/// the line is there.
#[test]
fn a_crossing_is_located_along_its_line_or_not_given() {
    let r = 127.0 / 128.0;
    for k in [0, 20, 35] {
        for runs_on in [false, true] {
            let faces = beside_then_across(scx_num::fmath::powi(2.0, -k), runs_on);
            for (axis, (face, foot)) in faces.into_iter().enumerate() {
                let plane = (Vec3::ZERO, Vec3::Z);
                let g = super::cover::Graph::new(&face, plane, Vec3::ZERO, foot).unwrap();
                let cut = super::cover::Cut::of(&face).unwrap();
                let a = g.settled(foot, 1.0).unwrap();
                let b = super::alone(|w| g.node(&a, 0.0, w)).unwrap_or_else(|| {
                    let start = Point2::new(0.0, 0.0);
                    g.settled(start, 0.0).unwrap()
                });
                let found = |lo: f64, hi: f64| {
                    let (u, v) = (Ivl::new(-1.0, 1.0), Ivl::new(lo, hi));
                    let held = if axis == 0 { [u, v] } else { [v, u] };
                    super::alone(|w| g.crossing(&cut, (axis, 0.0), [&a, &b], held, w))
                };
                for (lo, hi) in [(-0.25, 1.25), (0.05, 1.01), (0.99, 1.49)] {
                    let what = format!("h 2^-{k}, axis {axis}, runs on {runs_on}, {lo} to {hi}");
                    let Some(super::cover::Met::At(tau, at)) = found(lo, hi) else {
                        panic!("{what}: {:?}", found(lo, hi));
                    };
                    let (across, along) = if axis == 0 {
                        (at.x, at.y)
                    } else {
                        (at.y, at.x)
                    };
                    assert_eq!(across, 0.0, "{what}");
                    assert!((along - r).abs() < 1e-9, "{what}: at {along}");
                    assert!((tau - r).abs() < 1e-9, "{what}: tau {tau}");
                }
                assert_eq!(found(-0.25, 0.9), None, "h 2^-{k}, axis {axis}");
            }
        }
    }
}

/// t2 1285W: points known no better than the rounding of where they stand. The face is
/// `(v, u, z + h (2 v - 1) + u (1 + e sign u))`, `h = 2^-28`, `e = 2^-16`, its section by the plane at
/// `z` crosses `u = 0` at `v = 1/2`, 7.5e-9 off the line at each end. At `z = 1536` the line's point a
/// first guess comes to, 7.6e-6 before that, reads as on the plane exactly. The crossing is then said
/// to be near, not there, by as much as it may be off; at `z = 0` it is located. Both are read whole.
#[test]
fn a_point_that_reads_as_on_the_plane_is_no_crossing_located() {
    use super::cover::{Cut, Graph, Met};
    let (h, e) = (
        scx_num::fmath::powi(2.0, -28),
        scx_num::fmath::powi(2.0, -16),
    );
    let us = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    for z in [1536.0, -1536.0, 0.0] {
        let at = |u: f64, v: f64| [v, u, z + h * (2.0 * v - 1.0) + u * (1.0 + e * u)];
        for axis in [0, 1] {
            for turned in [false, true] {
                let what = format!("z {z}, axis {axis}, turned {turned}");
                let (rows, cols) = ([-1.0, 0.0, 1.0], [0.0, 1.0]);
                let by = |u: f64, v: f64| {
                    if axis == 0 {
                        Point2::new(u, v)
                    } else {
                        Point2::new(v, u)
                    }
                };
                let face = if axis == 0 {
                    let net = rows.iter().flat_map(|&u| cols.map(|v| at(u, v)));
                    let net = Net::new(3, 2, net.collect()).unwrap();
                    NurbsSurface::new(us.clone(), vs.clone(), net, None).unwrap()
                } else {
                    let net = cols.iter().flat_map(|&v| rows.map(|u| at(u, v)));
                    let net = Net::new(2, 3, net.collect()).unwrap();
                    NurbsSurface::new(vs.clone(), us.clone(), net, None).unwrap()
                };
                let face = Surface::Nurbs(Arc::new(face));
                // the section's ends at `v = 0` and `v = 1`
                let ends = [(h / (1.0 + e), 0.0), (-h / (1.0 - e), 1.0)];
                let [from, to] = if turned { [ends[1], ends[0]] } else { ends };
                let (start, foot) = (Vec3::new(from.1, from.0, z), by(to.0, to.1));
                let plane = (Vec3::new(0.0, 0.0, z), Vec3::Z);
                let g = Graph::new(&face, plane, start, foot).unwrap();
                let cut = Cut::of(&face).unwrap();
                let a = g.settled(foot, 1.0).unwrap();
                let b = g.settled(by(from.0, from.1), 0.0).unwrap();
                let (u, v) = (Ivl::new(-2.0 * h, 2.0 * h), Ivl::new(0.0, 1.0));
                let held = if axis == 0 { [u, v] } else { [v, u] };
                let met = super::alone(|w| g.crossing(&cut, (axis, 0.0), [&a, &b], held, w));
                match met {
                    Some(Met::At(tau, _)) => {
                        assert!(z == 0.0, "{what}: {met:?}");
                        assert!((tau - 0.5).abs() < 2e-9, "{what}: {met:?}");
                    }
                    Some(Met::Near(tau, _, part)) => {
                        assert!(z != 0.0, "{what}: {met:?}");
                        assert!((tau - 0.5).abs() <= part, "{what}: {met:?}");
                    }
                    // the net is told well enough here: what is not known is where along the line
                    Some(Met::Rounded(..)) | None => panic!("{what}: {met:?}"),
                }
                let len =
                    super::alone(|w| super::section_arc(&face, plane.0, plane.1, start, foot, w))
                        .unwrap_or_else(|| panic!("{what}: not read"));
                assert!((len - 1.0).abs() < 1e-9, "{what}: {len}");
            }
        }
    }
}

/// Row `PF9581`: a section that runs beside a line of its surface, on neither it nor across it. A
/// turned ball's net has a line at each quarter turn, a meridian, and a plane through its axis `10^-k`
/// rad from one cuts a meridian beside it. The box of parameters a stretch is held in grows apart from
/// the line by the square of its length where the partials are enclosed before they are multiplied
/// by the plane's normal, and one reading took up to 4145 units of a station's 65536, which some
/// sixteen readings then spent. With the products enclosed it took 1073, a longer stretch tried in vain
/// after each that held, and a rim's chamfer whose Newton read its section 36 times still ran out. It
/// takes 932 now; a sixty-fourth part is asked.
#[test]
fn a_section_beside_a_line_of_a_ball_is_read_within_a_stations_work() {
    use core::f64::consts::PI;
    use scx_num::budget::{Budget, Stop};
    let (r, lat) = (5.0, 0.4);
    let turned = [
        (Vec3::new(0.3, -0.4, 0.86), Vec3::new(1.0, 0.2, 0.0)),
        (Vec3::new(-0.5, 0.2, 0.7), Vec3::new(0.3, 1.0, 0.1)),
        (Vec3::new(0.87, -0.31, -0.42), Vec3::new(0.11, 0.93, 0.35)),
    ];
    for (z, x) in turned {
        let f = Frame::new(Point3::new(0.7, -1.3, 2.9), z, x).unwrap();
        let ball =
            Surface::Sphere(crate::Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        let over = Extent2d::from_bounds(0.0, 0.1, 1.0, 0.9).unwrap();
        let net = Surface::Nurbs(Arc::new(ball.to_nurbs(&over).unwrap()));
        let [ax, ay, az] = [f.x(), f.y(), f.z()].map(Vec3::from);
        for quarter in 1..4 {
            for k in 1..=12 {
                for side in [-1.0, 1.0] {
                    let at = 0.5 * PI * f64::from(quarter) + side * scx_num::fmath::powi(10.0, -k);
                    let (sn, cs) = scx_num::fmath::sin_cos(at);
                    let (out, d) = (ax * cs + ay * sn, ay * cs - ax * sn);
                    let start = f.origin() - Point3::ORIGIN + out * r;
                    let (up, across) = scx_num::fmath::sin_cos(lat);
                    let foot = f.origin() + (out * across - az * up) * r;
                    let what = format!("z {z:?}, quarter {quarter}, {side} 1e-{k}");
                    let uv = super::alone(|w| w.foot(&net, foot)).unwrap();
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let work = &mut super::Work::new(&mut budget, &stop);
                    let len = super::section_arc(&net, start, d, start, uv, work)
                        .unwrap_or_else(|| panic!("{what}: not read"));
                    let used = budget.used();
                    assert!(used <= super::STATION_WORK / 64, "{what}: work {used}");
                    assert!((len - r * lat).abs() < 1e-8, "{what}: {len}");
                }
            }
        }
    }
}

/// The line the section runs along may be a crease: a roof `z = x (1 - x) + slope |y|`, its slopes
/// apart, cut along its ridge and leaned off it by a rounding and more, either way. The section's
/// points are the ridge's, one curve read from either side, so its length is that of the parabola
/// to what the lean moves it, and the roof seen from its other end (slopes, lean and start turned
/// round) reads the same.
#[test]
fn a_section_along_a_crease_reads_alike_from_both_sides() {
    let roof = |below: f64, above: f64| {
        let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let vs = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
        let net = [[0.0, 0.0], [0.5, 0.5], [1.0, 0.0]];
        let net = (net.iter())
            .flat_map(|&[x, z]| [[x, -1.0, z + below], [x, 0.0, z], [x, 1.0, z + above]]);
        let net = Net::new(3, 3, net.collect()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()))
    };
    // the arc of `z = x (1 - x)` from 0 to 1
    let ridge = 0.5 * (2.0_f64.sqrt() + scx_num::fmath::ln(1.0 + 2.0_f64.sqrt()));
    let read = |below: f64, above: f64, lean: f64, start: f64| {
        let slope = if start < 0.0 { below } else { above };
        let from = Vec3::new(0.0, start, slope * start.abs());
        let (s, d) = (roof(below, above), Vec3::new(lean, 1.0, 0.0));
        let to = Point2::new(1.0, start - lean);
        super::alone(|w| super::section_arc(&s, from, d, from, to, w))
    };
    for (below, above) in [(0.5, -0.25), (-1.0, -1.0), (0.0, 1.0)] {
        for k in 5..=16 {
            for lean in [1.0, -1.0].map(|s| s * 4.9 * scx_num::fmath::powi(10.0, -k)) {
                for start in [0.0, 5.6e-17, -5.6e-17, 1e-12, -1e-12] {
                    let what = format!("{below} {above}, lean {lean}, start {start}");
                    let one = read(below, above, lean, start).expect(&what);
                    let other = read(above, below, -lean, -start).expect(&what);
                    let moved = 2.0 * (lean.abs() + start.abs());
                    assert!((one - other).abs() < 1e-12, "{what}: {one}, {other}");
                    assert!((one - ridge).abs() < 1e-6 + moved, "{what}: {one}, {ridge}");
                }
            }
        }
    }
}

/// Row PF8946: a section along a knot line whose plane is off it, and turned from it, by rounding
/// alone passes from one side of the line to the other by an ulp of its parameter, and the plane
/// meets the line itself elsewhere or nowhere. It is read as on one span. The line is `v = 128.5`,
/// where an ulp is coarse, as on a cylinder's net by its length (the wrapped slot's floor, whose seam
/// is at 137).
#[test]
fn a_section_a_rounding_off_a_knot_line_reads_as_on_one_span() {
    let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![128.0, 128.0, 129.0, 129.0]).unwrap();
    let net = [[0.0, 0.0], [0.5, 0.5], [1.0, 0.0]];
    let net = net.iter().flat_map(|&[x, z]| [[x, -1.0, z], [x, 1.0, z]]);
    let net = Net::new(3, 2, net.collect()).unwrap();
    let one = NurbsSurface::new(us, vs, net, None).unwrap();
    let two = one.insert_knot(ParamAxis::V, 128.5, 1).unwrap();
    let [one, two] = [one, two].map(|n| Surface::Nurbs(Arc::new(n)));
    for off in [-2e-14, 0.0, 2e-14] {
        for turn in [-2e-14, -1e-14, 1e-14, 2e-14] {
            let (c, d) = (Vec3::new(0.0, off, 0.0), Vec3::new(-turn, 1.0, 0.0));
            let to = Point2::new(1.0, 128.5 + 0.5 * (off + turn));
            let read = |s| super::alone(|w| super::section_arc(s, c, d, c, to, w));
            let whole = read(&one).unwrap();
            let len = read(&two).unwrap_or_else(|| panic!("off {off}, turned {turn}: not read"));
            assert!(
                (len - whole).abs() < 1e-12,
                "{off} {turn}: {len} for {whole}"
            );
        }
    }
}

/// t2 1290G: a section across spans a rounding wide in the parameter, their lines nearer its plane than
/// a node may stand off it, is as long as on wide ones. The surface climbs almost along the plane
/// there: its rows stand `2^-32` apart along `y`, and what bends is `z`. Straight across the lines, over
/// one bend and over a narrow rib, and in over a line and out again.
#[test]
fn a_section_across_spans_narrow_in_the_parameter_has_its_own_length() {
    let m = scx_num::fmath::powi(2.0, -32);
    let narrow = scx_num::fmath::powi(2.0, -43);
    // rows `(y / m, z)` at the knots `at h`; along `x` straight, or `y` falling by a parabola to `-m / 2`
    let read = |rows: &[(f64, f64, f64)], bent: bool, (d, foot): (Vec3, f64), h: f64| {
        let (degree, columns) = if bent {
            (2, vec![(0.0, 0.0), (0.5, -m), (1.0, 0.0)])
        } else {
            (1, vec![(0.0, 0.0), (1.0, 0.0)])
        };
        let us = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let mut vs = vec![0.0];
        vs.extend(rows.iter().map(|(at, _, _)| at * h));
        vs.push(h);
        let net = columns
            .iter()
            .flat_map(|&(x, by)| rows.iter().map(move |&(_, y, z)| [x, y * m + by, z]))
            .collect();
        let net = Net::new(columns.len(), rows.len(), net).unwrap();
        let us = KnotVector::new(degree, us).unwrap();
        let s = NurbsSurface::new(us, KnotVector::new(1, vs).unwrap(), net, None).unwrap();
        let s = Surface::Nurbs(Arc::new(s));
        let (o, to) = (Vec3::ZERO, Point2::new(1.0, foot * h));
        super::alone(|w| super::section_arc(&s, o, d, o, to, w))
    };
    let hypot = scx_num::fmath::hypot;
    let bend = [(0.0, 0.0, 0.0), (0.25, 0.25, 0.125), (1.0, 1.0, 0.0)];
    let rib = [
        (0.0, 0.0, 0.0),
        (0.25, 0.25, 0.0),
        (0.375, 0.375, 0.25),
        (0.5, 0.5, 0.0),
        (1.0, 1.0, 0.0),
    ];
    let slant = (Vec3::new(-m, 1.0, 0.0), 1.0);
    // in the plane `y = 0` the row at `x` is `2 x (1 - x)`: over the bend's line at 1/4 and back
    let level = (Vec3::Y, 0.0);
    let turn = 0.5 - 0.125_f64.sqrt();
    // the integral of `(1 + (k (1 - 2 x))^2)^(1/2)` from `x` to 1/2
    let arc = |k: f64, x: f64| {
        let w = k * (1.0 - 2.0 * x);
        (w * hypot(w, 1.0) + scx_num::fmath::ln(w + hypot(w, 1.0))) / (4.0 * k)
    };
    let third = 1.0 / 3.0;
    let over_and_back = 2.0 * (arc(1.0, 0.0) - arc(1.0, turn) + arc(third, turn));
    let cases = [
        (
            "bend",
            &bend[..],
            false,
            slant,
            hypot(0.25, 0.125) + hypot(0.75, 0.125),
        ),
        (
            "rib",
            &rib[..],
            false,
            slant,
            0.75 + 2.0 * hypot(0.125, 0.25),
        ),
        ("over and back", &bend[..], true, level, over_and_back),
    ];
    for (name, rows, bent, at, want) in cases {
        for h in [1.0, narrow] {
            let len = read(rows, bent, at, h).unwrap_or_else(|| panic!("{name}, {h:e}: not read"));
            assert!((len - want).abs() < 1e-7, "{name}, {h:e}: {len} for {want}");
        }
    }
}

/// t2 1245C: a point's distance is read at a station the chamfer has. Along the `x` axis over
/// `[0, 1]` the point `(100, 1, 0)` of the plane stands 1 from the axis, at `t = 100`: no distance of
/// this chamfer's, as it is over a span that holds that station, or its end.
#[test]
fn a_distance_is_read_only_at_a_station_of_the_span() {
    let floor = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let floor = Surface::Plane(Plane::new(floor));
    let b = Blend::new(
        [floor, wall()].map(|s| Support::new(Arc::new(s), Side::Front, rail())),
        Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
        Size::Chords([Length::from_mm(1.0); 2]),
        Section::Chord,
    )
    .unwrap();
    let past = |x: f64, over, past| {
        b.held_to(0, Point3::new(x, 1.0, 0.0), Point2::new(x, 1.0), over, past)
    };
    let read = |x: f64, over| past(x, over, [0.0; 2]);
    // where the chamfer runs on past its span, as far as that and no farther
    assert_eq!(past(3.0, [0.0, 1.0], [2.5, 1.5]), None);
    assert_eq!(past(3.0, [0.0, 1.0], [0.0, 2.5]), Some(1.0));
    assert_eq!(past(-2.0, [0.0, 1.0], [2.5, 0.0]), Some(1.0));
    assert_eq!(read(100.0, [0.0, 1.0]), None);
    assert_eq!(read(-0.5, [0.0, 1.0]), None);
    for (x, over) in [(100.0, [0.0, 100.0]), (0.5, [0.0, 1.0]), (1.0, [0.0, 1.0])] {
        let d = read(x, over).unwrap();
        assert!((d - 1.0).abs() < 1e-12, "{x}: {d}");
    }
}

/// t2 1246W: the length along a face's section is the same however thin the net's knots make a span
/// across the section. A parabola of `x` to 1, extruded over two spans in `z`, the first of
/// parameter width `h`, whose foot moves at a speed of `1/h` there.
#[test]
fn a_section_across_a_thin_span_has_its_own_length() {
    // to eight Gauss nodes' own error on this arc, 1.4e-12, which is a sampled length's
    let truth = 0.25 * (2.0_f64.sqrt() + scx_num::fmath::ln(1.0 + 2.0_f64.sqrt()));
    let side = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let side = Surface::Plane(Plane::new(side));
    for h in [0.5, scx_num::fmath::powi(2.0, -48)] {
        let points = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]];
        let net = points
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0, 2.0].map(|z| [x, y, z]));
        let net = Net::new(3, 3, net.collect()).unwrap();
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, h, 1.0, 1.0]).unwrap();
        let face = NurbsSurface::new(along, across, net, None).unwrap();
        let face = Surface::Nurbs(Arc::new(face));
        let (c, d) = (Vec3::new(0.0, 0.0, 0.5), Vec3::Z);
        let foot = Point2::new(0.5, 0.5 * h);
        let len = super::alone(|w| super::section_arc(&face, c, d, c, foot, w));
        assert!(
            len.is_some_and(|l| (l - truth).abs() < 1e-11),
            "{h}: {len:?} for {truth}"
        );
        // and in what a station takes off the chord, 5^(1/2) / 4
        let b = Blend::new(
            [face, side.clone()].map(|s| Support::new(Arc::new(s), Side::Front, rail())),
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap()),
            Size::Chords([1.0; 2].map(Length::from_mm)),
            Section::Chord,
        )
        .unwrap();
        let feet = [foot, Point2::new(0.5, 0.0)];
        let held = super::alone(|w| Some(super::held_lengths(&b, 0.5, c, d, feet, w))).unwrap();
        let short = held.map(|[(short, _), _]| short);
        assert!(
            short.is_ok_and(|s| (s - (truth - 0.25 * 5.0_f64.sqrt())).abs() < 1e-11),
            "{h}: {short:?}"
        );
    }
}

/// Case 15858: the length is read at Newton's iterates too, whose feet stand off the station's plane.
/// A plate of two spans in `z` that lean against each other at the line `z = 1`; the plane just above
/// the line, the foot read just below it. The length is the one to the foot's place on the plane.
#[test]
fn a_foot_off_its_plane_across_a_line_has_a_length() {
    let net = [0.0, 1.0]
        .iter()
        .flat_map(|&x| [0.0, 1.0, 2.0].map(|z| [x, 0.1 * (1.0_f64 - z).abs(), z]));
    let net = Net::new(2, 3, net.collect()).unwrap();
    let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let face = Surface::Nurbs(Arc::new(NurbsSurface::new(along, up, net, None).unwrap()));
    for off in [0.0, 1e-7, 1e-6, 1e-4] {
        // a plane that leans by a rounding of the iso-line's own way, as a fitted spine's does
        let (c, d) = (
            Vec3::new(0.0, 0.1 * off, 1.0 + off),
            Vec3::new(3e-5, 0.0, 1.0),
        );
        let foot = Point2::new(1.0, 1.0 - 6.5e-7);
        let len = super::alone(|w| super::section_arc(&face, c, d, c, foot, w));
        assert!(
            len.is_some_and(|l| (l - 1.0).abs() < 1e-4),
            "{off}: {len:?}"
        );
    }
}

/// Row PF7444: a section's length to a foot that is its start but for rounding, in any
/// direction: no more than that rounding, and never no length. Off along the cylinder's normal
/// the chord is square to the section and the walk along it has no step (the chamfer of 4 round
/// a hole's rim 12 up over a round of 10, whose foot stands on the round's seam, was refused).
/// At any size, far from the origin, and by the origin of a cylinder whose axis is far from it.
/// Past the rounding, in the section, the length is the arc's.
#[test]
fn a_section_that_starts_at_its_foot_has_a_length_whichever_way_it_rounds() {
    use scx_num::frame::Sense;

    let [x, y, z] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    for (r, at) in [
        (10.0, Vec3::ZERO),
        (1e-3, Vec3::ZERO),
        (1e5, Vec3::ZERO),
        (10.0, Vec3::new(-3e6, 2e6, 5e6)),
        // the foot is within a millimetre of the origin, the axis 1e6 off
        (1e6, Vec3::new(-1e6, 0.5, 0.5)),
    ] {
        let f = Frame::new(Point3::ORIGIN + at, z, x).unwrap();
        let cyl = crate::Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let exact = Surface::Cylinder(cyl);
        let over = Extent2d::from_bounds(-r, -r, r, r).unwrap();
        let net = exact.to_nurbs(&over).unwrap();
        let uv = cyl.invert(Point3::ORIGIN + at + x * r, None).foot().at;
        // two readings of one point: no more apart than two evaluations round
        let ulps = 2.0 * f64::EPSILON * (r + at.length());
        for s in [exact, Surface::Nurbs(Arc::new(net))] {
            let what = format!("r {r}, at {at:?}, net {}", matches!(s, Surface::Nurbs(_)));
            let foot = s.jet::<0>(uv, [Approach::Above; 2]).get(0, 0).unwrap();
            for off in [Vec3::ZERO, x, -x, y, -y, z, -z, x + y, z - x] {
                let from = foot + off * ulps;
                let got = super::alone(|work| super::section_arc(&s, from, z, from, uv, work));
                let got = got.unwrap_or_else(|| panic!("{what}, {off:?}: no length"));
                // measured aslant of the section it is up to twice the way between them, and their
                // coordinates round
                assert!(
                    (0.0..=3.0 * ulps).contains(&got),
                    "{what}, {off:?}: {got:e}"
                );
            }
            // a leg of a thousandth of the radius, all of it past any rounding here
            let (sin, cos) = (sin(1e-3), scx_num::fmath::cos(1e-3));
            let from = at + (x * cos - y * sin) * r;
            let got = super::alone(|work| super::section_arc(&s, from, z, from, uv, work)).unwrap();
            assert!((got - 1e-3 * r).abs() <= 16.0 * ulps, "{what}: {got:e}");
        }
    }
}

/// Row PF7444: a section's length does not depend on how its surface is parametrized. The
/// parabola `(u, u^2)` raised from 0 to 2 on the knots `0, h, 1`, cut at the height 1/2 and read
/// from its vertex to `u = 1/2`: `(sqrt 2 + asinh 1) / 4` long, on a chord of `sqrt 5 / 4`. At
/// `h = 2^-48` the wall runs `2^48` a unit of `v` there, across the section.
#[test]
fn a_sections_length_does_not_read_the_knots_across_it() {
    let want = (2.0_f64.sqrt() + scx_num::fmath::asinh(1.0)) / 4.0;
    let two = |n: i32| scx_num::fmath::powi(2.0, n);
    // the wall's heights, its inner knot and the foot's `v` at the height 1/2: the last wall stands
    // 2^47 tall, all of it across the section, whose points are summed from numbers of one there
    for (heights, h, v) in [
        ([0.0, 1.0, 2.0], two(-48), two(-49)),
        ([0.0, 1.0, 2.0], 0.5, 0.25),
        ([0.0, two(46), two(47)], 0.5, two(-48)),
    ] {
        let xy = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]];
        let pts = xy.iter().flat_map(|&[x, y]| heights.map(|z| [x, y, z]));
        let n = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, h, 1.0, 1.0]).unwrap(),
            Net::new(3, 3, pts.collect()).unwrap(),
            None,
        )
        .unwrap();
        let from = Vec3::new(0.0, 0.0, 0.5);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let s = Surface::Nurbs(Arc::new(n));
        let got =
            super::alone(|work| super::section_arc(&s, from, up, from, Point2::new(0.5, v), work));
        let got = got.unwrap_or_else(|| panic!("h {h:e}, {heights:?}: no length"));
        // the eight nodes' own error on this arc is 1.4e-12
        assert!(
            (got - want).abs() <= 1e-11,
            "h {h:e}, {heights:?}: {got}, not {want}"
        );
    }
}

/// Row PF7444 (t2 1288Z): a cylinder's quarter circle is as long wherever its frame's origin
/// stands along the axis, across the section.
#[test]
fn a_quarter_circle_is_as_long_wherever_its_axis_starts() {
    use scx_num::frame::Sense;

    let [x, z] = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)];
    let quarter = core::f64::consts::FRAC_PI_2;
    let round = |at: Vec3| {
        let f = Frame::new(Point3::ORIGIN + at, z, x).unwrap();
        Surface::Cylinder(crate::Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    };
    let far = scx_num::fmath::powi(2.0, 47);
    let long = |along: f64| {
        let uv = Point2::new(quarter, -along);
        super::alone(|work| super::section_arc(&round(z * along), x, z, x, uv, work))
    };
    // the eight nodes' own error on a whole quarter is 3.2e-7
    let there = long(0.0).unwrap();
    assert!((there - quarter).abs() <= 1e-6, "{there}");
    for along in [far, -far] {
        let got = long(along).unwrap_or_else(|| panic!("origin at {along:e}: no length"));
        // a node lands on the section to `cover`'s tolerance
        assert!((got - there).abs() <= 1e-9, "origin at {along:e}: {got}");
    }
}

/// Row PF7444 (t2 1292I): a section has one length from either end, whatever stands in the net with
/// no weight there. The net's rows are `y = (1 - x)^3` at height 0 and the same `K` further on in `y`
/// at height 1; the section at height 0 is measured from each of its ends.
#[test]
fn a_section_has_one_length_from_either_end_beside_a_far_control() {
    for k in [0.0, scx_num::fmath::powi(2.0, 47)] {
        let pts = [0.0_f64, 1.0, 2.0, 3.0].into_iter().flat_map(|i| {
            [0.0_f64, 1.0, 2.0].map(|j| {
                let y = if i == 0.0 { 1.0 } else { 0.0 } + if j == 2.0 { k } else { 0.0 };
                [i / 3.0, y, 0.5 * j]
            })
        });
        let n = NurbsSurface::new(
            KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap(),
            KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap(),
            Net::new(4, 3, pts.collect()).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let (a, b) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        for (from, to) in [(a, 1.0), (b, 0.0)] {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let got = super::alone(|work| {
                super::section_arc(&s, from, up, from, Point2::new(to, 0.0), work)
            });
            let got = got.unwrap_or_else(|| panic!("K {k:e}, to u {to}: no length"));
            // the integral of `sqrt(1 + 9 (1 - x)^4)`; the eight nodes are 1.5e-5 off it
            assert!(
                (got - 1.547_865_65).abs() <= 2e-5,
                "K {k:e}, to u {to}: {got}"
            );
        }
    }
}

/// Two cones of radius 10 at `z = 0`, axes 40 apart, that lose 0.1 and 0.5 per height, and a ball
/// of 50 that touches both with its centre at `z = 0` (issue 718). The rails start at the feet's
/// own heights, their angles as `turned` gives them from the feet's direction about each axis.
/// The first cone's `u` starts so that its foot lies `past` a quarter turn (radians), or on the
/// `x` axis. The feet and the blend.
fn between_cones(turned: impl Fn(f64, f64) -> f64, past: Option<f64>) -> ([Point3; 2], Blend) {
    let (apart, ball, fall) = (40.0_f64, 50.0_f64, [0.1_f64, 0.5]);
    let secant = fall.map(|t| (1.0 + t * t).sqrt());
    // the centre's distances from the axes, and the way it goes
    let [a, b] = secant.map(|s| 10.0 + ball * s);
    let x = (apart * apart + a * a - b * b) / (2.0 * apart);
    let y = (a * a - x * x).sqrt();
    let dx = (-fall[0] * a + fall[1] * b) / apart;
    let dy = (-fall[0] * a - x * dx) / y;
    let spine = Line::new(Point3::new(x, y, 0.0), Vec3::new(dx, dy, 1.0)).unwrap();
    let sides = [(0.0, a, 0), (apart, b, 1)];
    let feet = sides.map(|(axis, reach, i)| {
        let k = ball / secant[i] / reach;
        Point3::new(x + k * (axis - x), y - k * y, -ball * fall[i] / secant[i])
    });
    let supports = sides.map(|(axis, reach, i)| {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let (dx, dy) = ((x - axis) / reach, y / reach);
        let ahead = match past.filter(|_| i == 0) {
            Some(past) => Vec3::new(dy - past * dx, -dx - past * dy, 0.0),
            None => Vec3::new(1.0, 0.0, 0.0),
        };
        let frame = Frame::new(Point3::new(axis, 0.0, 0.0), up, ahead).unwrap();
        let ex = *frame.x();
        let ey = up.cross(ex);
        let half = -scx_num::fmath::atan(fall[i]);
        let cone = crate::Cone::new(frame, Length::from_mm(10.0), half, Sense::Forward).unwrap();
        let start = Point2::new(
            turned(dx * ex.x + dy * ex.y, dx * ey.x + dy * ey.y),
            feet[i].z,
        );
        let rail = Line2::new(start, Vec2::new(0.0, 1.0)).unwrap();
        Support::new(
            Arc::new(Surface::Cone(cone)),
            Side::Front,
            Curve2::Line(rail),
        )
    });
    let size = Size::Constant(Length::from_mm(ball));
    let blend = Blend::new(supports, Curve::Line(spine), size, Section::Circle).unwrap();
    (feet, blend)
}

/// From rails 2e-3 of a turn off, Newton's second step moves the heights back as far as its first
/// moved them off, and it stopped there, 3e-3 mm off the feet it proves.
#[test]
fn a_station_runs_on_to_the_feet_it_proves() {
    let exact = |x: f64, y: f64| crate::Cone::arcs().of_direction(x, y);
    let turn = |x: f64, y: f64| scx_num::fmath::atan2(y, x) / core::f64::consts::TAU;
    for (what, (feet, blend)) in [
        ("on the feet", between_cones(exact, None)),
        ("beside them", between_cones(turn, None)),
    ] {
        let station = super::solve(&blend, 0.0).unwrap();
        for (got, want) in station.feet().into_iter().zip(feet) {
            let off = (got - want).length();
            assert!(off < 1e-9, "{what}: {off:e}");
        }
        assert!(station.bound() < 1e-9, "{what}: {:e}", station.bound());
        let [a, b] = station.uv();
        assert!(
            super::holds(&station.proved(), [a.x, a.y, b.x, b.y]),
            "{what}: {:?} {:?}",
            station.uv(),
            station.proved()
        );
    }
}

/// A plate of degree one, flat for `x < 0.52` and rising by `slope` beyond, its knots at
/// `u = x = 1/2` and `0.52`, with the wall `y = 0`; the ball rolls along `(t, R, R)`.
fn rising_plate(slope: f64) -> Blend {
    let mut pts = Vec::new();
    for (x, z) in [(-4.5, 0.0), (0.5, 0.0), (0.52, 0.0), (1.0, 0.48 * slope)] {
        for y in [-1.0, 2.0] {
            pts.push([x, y, z]);
        }
    }
    let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.52, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(4, 2, pts).unwrap(), None).unwrap();
    let spine = Curve::Line(Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let supports = [
        Support::new(Arc::new(Surface::Nurbs(Arc::new(n))), Side::Front, rail()),
        Support::new(Arc::new(wall()), Side::Front, rail()),
    ];
    let size = Size::Constant(Length::from_mm(R));
    Blend::new(supports, spine, size, Section::Circle).unwrap()
}

/// Newton stops at `u = 0.505`, where the plate is flat; its proof carries the flat piece on past
/// `0.52`, to a foot at `0.55`. The rising piece's own foot is `R sin(atan slope)` further on, in
/// the first proof's region too, and a root of other equations: their boxes are apart.
#[test]
fn a_station_is_not_read_again_by_another_piece() {
    let start = [0.49, (1.0 + R) / 3.0, 0.55, -R];
    for slope in [1e-11, -1e-11] {
        let b = rising_plate(slope);
        let first = super::proved_at_newtons(&b, 0.55, start, false).unwrap();
        let foot = 0.55 + R * slope;
        let beyond = [foot, (1.0 + R) / 3.0, 0.55, -R];
        let again = super::proved_at_newtons(&b, 0.55, beyond, false).unwrap();
        let ([a, ..], [c, ..]) = (first.station.proved, again.station.proved);
        assert!(a.hi < c.lo || c.hi < a.lo, "{slope:e}: {a:?} {c:?}");
        assert!(again.station.bound < first.station.bound);
        assert!(super::within(&again.station.proved, &first.region));
        assert!(!super::same_root(&b, &first, &again), "{slope:e}");
        let got = super::solve_from(&b, 0.55, start).unwrap();
        assert_eq!(got.uv(), first.station.uv, "{slope:e}");
        assert_eq!(got.proved(), first.station.proved, "{slope:e}");
    }
}

/// A cone's `u` is read by another formula on each quarter turn. Newton stops past the quarter,
/// 2.6e-3 mm off. Where the foot lies past it too, the station runs on to it; where the foot
/// lies before it, the two proofs would be of two formulas, and the first station stays.
#[test]
fn a_station_is_not_read_again_on_another_arc() {
    let beside = |x: f64, y: f64| crate::Cone::arcs().of_direction(x, y) - 2.1e-3;
    for past in [1e-7, -1e-7] {
        let (feet, b) = between_cones(beside, Some(past));
        let [p, q] = b.supports().each_ref().map(|s| s.rail().point(0.0));
        let start = [p.x, p.y, q.x, q.y];
        let first = super::proved_at_newtons(&b, 0.0, start, false).unwrap();
        assert!(first.station.uv[0].x > 0.25, "{:?}", first.station.uv);
        let got = super::solve(&b, 0.0).unwrap();
        let off = (got.feet()[0] - feet[0]).length();
        if past > 0.0 {
            assert!(off < 1e-9, "{off:e}");
        } else {
            assert_eq!(got.uv(), first.station.uv);
            assert!(
                off > 1e-3 && off <= got.bound(),
                "{off:e} {:e}",
                got.bound()
            );
        }
    }
}

/// A box that leaves another in one unknown alone, at either end, does not lie in it.
#[test]
fn a_box_past_a_region_in_one_unknown_is_not_within_it() {
    let region = [Ivl::new(-1.0, 1.0); 4];
    assert!(super::within(&region, &region));
    for i in 0..4 {
        for past in [
            Ivl::new(0.0, 1.0_f64.next_up()),
            Ivl::new((-1.0_f64).next_down(), 0.0),
        ] {
            let mut root = [Ivl::new(-0.5, 0.5); 4];
            root[i] = past;
            assert!(!super::within(&root, &region), "{i}: {past:?}");
        }
    }
}
