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
