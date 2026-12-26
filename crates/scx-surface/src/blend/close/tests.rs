// Written for solidcorex. Apache-2.0.
//! The closing piece against closed forms: the tee of two equal cylinders, whose round
//! ends where they touch, and the wedge of two planes, whose feet run straight.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Ellipse, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{Blend, RailError, Section, Side, Size, Support, station};
use crate::patch::Patch;
use crate::{Cylinder, Plane, Surface};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rail(origin: Point2) -> Curve2 {
    Curve2::Line(Line2::new(origin, Vec2::new(0.0, 1.0)).unwrap())
}

fn side_towards(s: &Surface, uv: Point2, centre: Point3) -> Side {
    let n = Vec3::from(s.normal(uv, ABOVE).unwrap());
    if n.dot(centre - s.point(uv)) > 0.0 {
        Side::Front
    } else {
        Side::Back
    }
}

/// Two cylinders of radius `R` about the x and y axes: they meet in the ellipses of the
/// planes `x = y` and `x = -y`, which cross where both touch the plane `z = R`. The round of
/// radius `r` outside both along the first, its spine `(R sin t, R sin t, R cos t)`, ends
/// at `t = 0` with its ball's centre at `(0, 0, R + r)`: both offset cylinders of radius
/// `R + r` meet there tangentially.
///
/// The cylinders' quarter-turn lines at the top, at the end for `turn = 0`, are turned by
/// `turn` the way the feet go.
struct Tee {
    big: f64,
    r: f64,
    turn: f64,
}

impl Tee {
    fn cylinders(&self) -> [Surface; 2] {
        let o = Point3::ORIGIN;
        // the seam `u = 0` along `-z`, away from the round
        let along = |axis: Vec3, across: Vec3| {
            let up = Vec3::new(0.0, 0.0, -cos(self.turn)) - across * sin(self.turn);
            Surface::Cylinder(
                Cylinder::new(
                    Frame::new(o, axis, up).unwrap(),
                    mm(self.big),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        [
            along(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
            along(Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
        ]
    }

    /// The centre's angle `psi` at the spine's `t`: the offset ellipse's point
    /// `R' (sin psi, sin psi, cos psi)` on the plane through the spine's point normal to its
    /// tangent, `R' (2 sin psi cos t - cos psi sin t) = R sin t cos t`, by Newton from `t`.
    fn centre(&self, t: f64) -> Point3 {
        let (big, out) = (self.big, self.big + self.r);
        let mut psi = t;
        for _ in 0..60 {
            let f = out * (2.0 * sin(psi) * cos(t) - cos(psi) * sin(t)) - big * sin(t) * cos(t);
            let df = out * (2.0 * cos(psi) * cos(t) + sin(psi) * sin(t));
            psi -= f / df;
        }
        Point3::new(out * sin(psi), out * sin(psi), out * cos(psi))
    }

    /// The feet of a ball centred at `c`, on each cylinder: `c` pulled in to radius `R`.
    fn feet(&self, c: Point3) -> [Point3; 2] {
        let k = self.big / (self.big + self.r);
        [
            Point3::new(c.x, c.y * k, c.z * k),
            Point3::new(c.x * k, c.y, c.z * k),
        ]
    }

    fn uv(&self, cyls: &[Surface; 2], c: Point3) -> [Point2; 2] {
        let feet = self.feet(c);
        core::array::from_fn(|i| {
            let Surface::Cylinder(k) = &cyls[i] else {
                unreachable!()
            };
            k.invert(feet[i], None).into_foot().at
        })
    }

    fn blend(&self) -> Blend {
        let cyls = self.cylinders();
        let c = self.centre(0.1);
        let uv = self.uv(&cyls, c);
        let sides: [Side; 2] = core::array::from_fn(|i| side_towards(&cyls[i], uv[i], c));
        let spine = self.spine();
        let [a, b] = cyls;
        Blend::new(
            [
                Support::new(Arc::new(a), sides[0], rail(uv[0])),
                Support::new(Arc::new(b), sides[1], rail(uv[1])),
            ],
            spine,
            Size::Constant(mm(self.r)),
            Section::Circle,
        )
        .unwrap()
    }

    /// The spine, `(R sin t, R sin t, R cos t)`.
    fn spine(&self) -> Curve {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(-1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        Curve::Ellipse(
            Ellipse::new(
                frame,
                mm(self.big),
                mm(self.big * 2.0_f64.sqrt()),
                Sense::Forward,
            )
            .unwrap(),
        )
    }

    /// The offset points of the feet `uv` on the two cylinders, by the closed-form normal.
    fn offsets(&self, cyls: &[Surface; 2], uv: [Point2; 2]) -> [Point3; 2] {
        let out = |p: Point3, keep: Vec3| {
            let radial = p - Point3::ORIGIN - keep * keep.dot(p - Point3::ORIGIN);
            p + radial * (self.r / radial.length())
        };
        [
            out(cyls[0].point(uv[0]), Vec3::new(1.0, 0.0, 0.0)),
            out(cyls[1].point(uv[1]), Vec3::new(0.0, 1.0, 0.0)),
        ]
    }
}

const fn tee(big: f64, r: f64, turn: f64) -> Tee {
    Tee { big, r, turn }
}

/// The last two close across the cylinders' quarter-turn lines (row `PF791`).
const TEES: [Tee; 4] = [
    tee(5.0, 1.0, 0.0),
    tee(2.0, 0.75, 0.0),
    tee(5.0, 1.0, 4e-4),
    tee(2.0, 0.75, 4e-5),
];

/// The tee's round closes from a certified knot short of the end to the tangent point: the
/// piece's bound holds the offset points' distance at every sample of it, by the
/// cylinders' closed-form normals, the end's offset points meet at `(0, 0, R + r)`, and
/// the bound is far below the tolerance.
#[test]
fn closes_an_equal_tee_at_its_tangent_point() {
    for tee in &TEES {
        let b = tee.blend();
        let cyls = tee.cylinders();
        let end = tee.uv(&cyls, tee.centre(0.0));
        let [e1, e2] = tee.offsets(&cyls, end);
        let top = Point3::new(0.0, 0.0, tee.big + tee.r);
        assert!(e1.distance(top) <= 1e-12 && e2.distance(top) <= 1e-12);
        for t0 in [1e-3, 1e-4, 1e-5] {
            let c = tee.centre(t0);
            let s = b.station_from(t0, tee.uv(&cyls, c)).unwrap();
            assert!(s.centre().distance(c) <= s.bound() + 1e-12);
            let k = b.rail_knot(&s, Approach::Above).unwrap();
            let close = b.tangent_close(&k, 0.0, end, 1e-6).unwrap();
            assert_eq!(close.t(), [t0, 0.0]);
            assert!(close.gap() <= 1e-6, "{}", close.gap());
            for i in 0..=64 {
                let t = t0 * f64::from(i) / 64.0;
                let [v1, v2] = tee.offsets(&cyls, close.at(t));
                assert!(v1.distance(v2) <= close.gap() + 1e-12, "{t0} {t}");
            }
        }
    }
}

/// Row PF5223: each rail of the closing piece is the parabola that leaves the knot's feet
/// along their derivative, the feet's second-order closure toward the tangent end, so the
/// piece certifies from a knot ten times as far as the straight chord of the feet would (the
/// chord's offset points stand 1.5e-5 to 3.6e-5 apart from `t = 0.01`, against a tolerance of
/// 1e-6; it held only from `t = 0.001`). The piece's bound holds the offset points' distance
/// at every sample, by the cylinders' closed-form normals, and is within the tolerance.
#[test]
fn closes_an_equal_tee_from_a_knot_its_chord_does_not_reach() {
    let t0 = 0.01;
    for tee in &TEES {
        let b = tee.blend();
        let cyls = tee.cylinders();
        let end = tee.uv(&cyls, tee.centre(0.0));
        let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
        let k = b.rail_knot(&s, Approach::Above).unwrap();
        let close = b.tangent_close(&k, 0.0, end, 1e-6).unwrap();
        assert!(close.gap() <= 1e-6, "{}", close.gap());
        let ([a0, a1], [b0, b1]) = (close.from(), close.to());
        let mut chord = 0.0_f64;
        for i in 0..=64 {
            let t = t0 * f64::from(i) / 64.0;
            let u = 1.0 - t / t0;
            let [c1, c2] = tee.offsets(&cyls, [a0 + (b0 - a0) * u, a1 + (b1 - a1) * u]);
            chord = chord.max(c1.distance(c2));
            let [v1, v2] = tee.offsets(&cyls, close.at(t));
            assert!(v1.distance(v2) <= close.gap() + 1e-12, "{t}");
        }
        assert!(chord > 1e-5, "{chord}");
        // the piece leaves the knot along the knot's own derivative
        let [d0, _] = close.cubic();
        let v = k.velocity();
        let along = (d0[1] - d0[0]) * (3.0 / (0.0 - t0));
        assert!(
            (along.x - v[0]).abs() <= 1e-9 * v[0].abs().max(1.0),
            "{along:?} {v:?}"
        );
        assert!(
            (along.y - v[1]).abs() <= 1e-9 * v[1].abs().max(1.0),
            "{along:?} {v:?}"
        );
    }
}

/// The net run on over the closing piece, stored and read back, is the net: a second build
/// could not give it, the blend having no section at the tangent point.
#[test]
fn a_closed_net_reads_back_the_same() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::{NetFit, SpanProof};

    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let t0 = 1e-3;
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let k = b.rail_knot(&s, Approach::Above).unwrap();
    let close = b
        .tangent_close(&k, 0.0, tee.uv(&cyls, tee.centre(0.0)), 1e-6)
        .unwrap();
    let closing = |s: &super::super::SpanBound| matches!(s.proof(), SpanProof::Closing { .. });
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut closed = |run, fit| {
        let net = b.to_nurbs(run, 1e-12, fit, &mut budget, &stop).unwrap();
        net.closed(&[close]).unwrap()
    };
    let check = |n: &super::super::BlendNet| {
        assert!(closing(&n.spans()[0]) && !closing(&n.spans()[n.spans().len() - 1]));
        assert_eq!(super::super::net::tests::stored(n).unwrap(), *n);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut edit = |end| {
            let run = Extent1d::new(0.0, end).unwrap();
            n.edited(run, &mut budget, &stop).unwrap()
        };
        let end = n.along().max();
        assert_eq!(edit(end), *n);
        for part in [0.3, 0.5, 1.2] {
            let cut = edit(part * end);
            assert!(closing(&cut.spans()[0]));
            assert_eq!(super::super::net::tests::stored(&cut).unwrap(), cut);
        }
    };
    let run = Extent1d::new(t0, 0.1).unwrap();
    check(&closed(run, NetFit::Reduce { bound: 1e-6 }));
    // a tapered allowance is measured over the run less its closing piece: of these bounds, the
    // first whose net has a span allowed over that run and not over all of it
    let run = Extent1d::new(t0, 5e-3).unwrap();
    let n = (0..200)
        .find_map(|k| {
            let fit = NetFit::Taper {
                bound: 1e-6 * scx_num::fmath::powi(0.95, k),
            };
            let n = closed(run, fit);
            let only_open = n.spans().iter().any(|s| {
                let (a, b) = (s.along().min(), s.along().max());
                matches!(s.proof(), SpanProof::Certified { bound }
                    if fit.allowance(1e-12, n.along(), a, b) < bound)
            });
            only_open.then_some(n)
        })
        .unwrap();
    check(&n);
}

/// The net's last knot is the end its closing piece was given, also where stepping there from
/// the piece's other end rounds off it: the run is the net's own, read back and
/// trimmed.
#[test]
fn a_closed_net_ends_at_the_end_it_was_given() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::NetFit;

    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let (t0, end) = (1e-3_f64, -1.743_152_798_421_049_5e-32_f64);
    assert_ne!((t0 + (end - t0)).to_bits(), end.to_bits());
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let k = b.rail_knot(&s, Approach::Above).unwrap();
    let close = b
        .tangent_close(&k, end, tee.uv(&cyls, tee.centre(0.0)), 1e-6)
        .unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let net = b
        .to_nurbs(
            Extent1d::new(t0, 0.1).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut budget,
            &stop,
        )
        .unwrap();
    let n = net.closed(&[close]).unwrap();
    assert_eq!(n.along().min().to_bits(), end.to_bits());
    assert_eq!(n.net().domain().x_interval().min().to_bits(), end.to_bits());
    assert_eq!(super::super::net::tests::stored(&n).unwrap(), n);
    // a trim from the closed end keeps its spans: there is nothing between it and the net
    let half = n
        .edited(Extent1d::new(end, 0.05).unwrap(), &mut budget, &stop)
        .unwrap();
    assert_eq!(half.spans()[0], n.spans()[0]);
    assert!(half.spans().len() <= n.spans().len());
}

/// An end that is not where the supports touch leaves a gap no cell closes: the piece from
/// near the tangent point to a station's feet well along the edge is refused by name.
#[test]
fn refuses_an_end_off_the_tangent_point() {
    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let t0 = 1e-3;
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let k = b.rail_knot(&s, Approach::Above).unwrap();
    let wrong = tee.uv(&cyls, tee.centre(0.05));
    let err = b.tangent_close(&k, 0.0, wrong, 1e-6).unwrap_err();
    assert!(
        matches!(err, RailError::Open { gap, .. } if gap > 1e-6),
        "{err}"
    );
    assert_eq!(err.name(), "rail_tangent_open");
    assert!(matches!(
        b.tangent_close(&k, t0, wrong, 1e-6),
        Err(RailError::Order { .. })
    ));
    assert!(matches!(
        b.tangent_close(&k, f64::NAN, wrong, 1e-6),
        Err(RailError::Order { .. })
    ));
}

fn plane(z: Vec3) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ))
}

/// The right-angled wedge of `z = 0` and `y = 0` (inside `y, z > 0`): the round of radius
/// `r` has its feet at `(t, r)` on each plane, straight along the spine, so a piece to the
/// exact feet further on is the exact rail and its gap only rounding; feet moved by `1e-3`
/// off it stand that far apart at the end and are refused at a tolerance below that.
#[test]
fn a_wedge_closes_on_its_straight_rails() {
    let r = 1.5;
    let floor = plane(Vec3::new(0.0, 0.0, 1.0));
    let wall = plane(Vec3::new(0.0, -1.0, 0.0));
    let c0 = Point3::new(0.0, r, r);
    let feet = |t: f64| [Point2::new(t, r), Point2::new(t, r)];
    let sides = [
        side_towards(&floor, feet(0.0)[0], c0),
        side_towards(&wall, feet(0.0)[1], c0),
    ];
    let b = Blend::new(
        [
            Support::new(Arc::new(floor), sides[0], rail(feet(0.0)[0])),
            Support::new(Arc::new(wall), sides[1], rail(feet(0.0)[1])),
        ],
        Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let s = b.station_from(0.0, feet(0.0)).unwrap();
    assert!(s.centre().distance(c0) <= s.bound() + 1e-12);
    let k = b.rail_knot(&s, Approach::Above).unwrap();
    let close = b.tangent_close(&k, 2.0, feet(2.0), 1e-9).unwrap();
    assert!(close.gap() <= 1e-12, "{}", close.gap());
    let [p, q] = feet(2.0);
    let off = [Point2::new(p.x, p.y + 1e-3), q];
    let err = b.tangent_close(&k, 2.0, off, 1e-5).unwrap_err();
    assert!(
        matches!(err, RailError::Open { gap, .. } if gap > 1e-5),
        "{err}"
    );
}

/// The tee's net run on over its closing piece (research 80 `BL52d`): the piece's spans
/// carry the backward bound, not a forward one; the net reaches the tangent point, where
/// every section stands at the cylinders' common point; and each rail runs on to the end's
/// feet.
#[test]
fn closes_an_equal_tee_net_and_rails_at_the_tangent_point() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::{NetFit, SpanProof, rail_curve_closed};

    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let end = tee.uv(&cyls, tee.centre(0.0));
    let t0 = 1e-3;
    let along = Extent1d::new(t0, 0.2).unwrap();
    let open = b
        .to_nurbs(
            along,
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(open.backward().is_none());
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let close = b
        .tangent_close(&b.rail_knot(&s, Approach::Above).unwrap(), 0.0, end, 1e-6)
        .unwrap();
    let net = open.closed(&[close]).unwrap();
    assert!(net.bound().is_none());
    assert_eq!(net.bound_open(), open.bound());
    assert_eq!(net.backward(), Some(0.5 * close.gap()));
    let closing = net
        .spans()
        .iter()
        .filter(|x| matches!(x.proof(), SpanProof::Closing { .. }))
        .count();
    assert_eq!(closing, super::super::net::CLOSE_SPANS);
    let d = net.net().domain();
    assert_eq!(d.x_interval().min(), 0.0);
    let touch = Point3::new(0.0, 0.0, tee.big);
    for i in 0..=8 {
        let v = d.y_interval().min() + d.y_interval().length() * f64::from(i) / 8.0;
        let [x, y, z] = net.net().point_over([0.0, v], ABOVE);
        assert!(Point3::new(x, y, z).distance(touch) <= 1e-9, "{v}");
    }
    for (k, e) in end.iter().enumerate() {
        let c = rail_curve_closed(&[], &[close], k);
        assert!(c.is_none(), "a piece needs spans to run on from");
        let at = close.at(0.0)[k];
        assert!(at.distance(*e) <= 1e-15);
    }
}

/// Row PF5223: the net over a long closing piece (from `t = 0.01`, where the straight chord
/// did not certify) stands within the tolerance of the piece's own sections, not only its
/// balls within the gap of tangent: each sampled point of the closing spans lies on the ball
/// about the middle of the piece's offset points (the cylinders' closed-form normals at the
/// parabola's feet), to within the tolerance and the gap.
#[test]
fn a_long_closing_piece_s_net_stands_within_the_tolerance_of_its_sections() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::{NetFit, SpanProof};

    let t0 = 0.01;
    for tee in &TEES {
        let b = tee.blend();
        let cyls = tee.cylinders();
        let end = tee.uv(&cyls, tee.centre(0.0));
        let open = b
            .to_nurbs(
                Extent1d::new(t0, 0.2).unwrap(),
                1e-6,
                NetFit::Exact,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
        let close = b
            .tangent_close(&b.rail_knot(&s, Approach::Above).unwrap(), 0.0, end, 1e-6)
            .unwrap();
        let net = open.closed(&[close]).unwrap();
        let d = net.net().domain();
        let mut most = 0.0_f64;
        for span in net.spans() {
            if !matches!(span.proof(), SpanProof::Closing { .. }) {
                continue;
            }
            let a = span.along();
            for i in 0..=8 {
                let t = a.min() + a.length() * f64::from(i) / 8.0;
                let [c1, c2] = tee.offsets(&cyls, close.at(t));
                let c = c1 + (c2 - c1) * 0.5;
                for j in 0..=8 {
                    let v = d.y_interval().min() + d.y_interval().length() * f64::from(j) / 8.0;
                    let [x, y, z] = net.net().point_over([t, v], ABOVE);
                    most = most.max((Point3::new(x, y, z).distance(c) - tee.r).abs());
                }
            }
        }
        assert!(most <= 1e-6 + close.gap(), "{most:e} {:e}", close.gap());
    }
}

/// A closing piece so near the tangent point that its even cuts' sections would each be one
/// point within the surface check's net tolerance (row PF2141): the net is cut into fewer
/// spans, so it has no internal pole (`HasInternalPole`), and still reaches the end's point.
#[test]
fn a_closing_piece_near_the_tangent_point_leaves_no_internal_pole() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::{NetFit, SpanProof};
    use crate::{Flaw, nurbs_health};

    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let end = tee.uv(&cyls, tee.centre(0.0));
    // the rails' width at `t`: the section spans at least the feet's distance
    let width = |t: f64| {
        let [f0, f1] = tee.feet(tee.centre(t));
        f0.distance(f1)
    };
    // the knot where the section is 2.5 times the net tolerance wide: a quarter cut there
    // is narrower than the tolerance, a half cut wider
    let tol = crate::health::NET_TOL;
    let mut t0 = 1e-3;
    while width(t0) > 2.5 * tol {
        t0 *= 0.5;
    }
    t0 *= 2.0;
    assert!(
        width(t0) > 2.5 * tol && width(t0) < 5.0 * tol,
        "{}",
        width(t0)
    );
    assert!(width(0.25 * t0) < tol, "{}", width(0.25 * t0));
    let along = Extent1d::new(t0, 0.2).unwrap();
    let open = b
        .to_nurbs(
            along,
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let close = b
        .tangent_close(&b.rail_knot(&s, Approach::Above).unwrap(), 0.0, end, 1e-6)
        .unwrap();
    let net = open.closed(&[close]).unwrap();
    let closing = net
        .spans()
        .iter()
        .filter(|x| matches!(x.proof(), SpanProof::Closing { .. }))
        .count();
    assert!(
        (1..super::super::net::CLOSE_SPANS).contains(&closing),
        "{closing}"
    );
    let health = nurbs_health(net.net());
    assert!(
        !health
            .flaws
            .iter()
            .any(|f| matches!(f, Flaw::InternalPole { .. })),
        "{:?}",
        health.flaws
    );
    let d = net.net().domain();
    assert_eq!(d.x_interval().min(), 0.0);
    let [x, y, z] = net.net().point_over([0.0, d.y_interval().min()], ABOVE);
    assert!(Point3::new(x, y, z).distance(Point3::new(0.0, 0.0, tee.big)) <= 1e-9);
}

/// A closing piece that ends on a NURBS support's interior knot line (row `PF3894`, #31207: a
/// pinch at a vertex on the support's seam, the end's foot on the line itself) closes: the
/// piece's points lie between its ends, so its enclosure is read on the home piece up to the
/// line, not a rounding past it into the next piece.
#[test]
fn a_closing_piece_ending_on_a_knot_line_closes() {
    use scx_num::extent2d::Extent2d;
    use scx_nurbs_surface::ParamAxis;
    let tee = &TEES[0];
    let cyls = tee.cylinders();
    let period = 2.0 * core::f64::consts::PI * tee.big;
    let over = Extent2d::from_bounds(0.0, -2.0 * tee.big, period, 2.0 * tee.big).unwrap();
    let nets: [Surface; 2] = core::array::from_fn(|i| {
        let Surface::Cylinder(k) = &cyls[i] else {
            unreachable!()
        };
        Surface::Nurbs(Arc::new(k.to_nurbs(&over).unwrap()))
    });
    let c = tee.centre(0.1);
    let uv = tee.uv(&cyls, c);
    let sides: [Side; 2] = core::array::from_fn(|i| side_towards(&nets[i], uv[i], c));
    let b = Blend::new(
        [
            Support::new(Arc::new(nets[0].clone()), sides[0], rail(uv[0])),
            Support::new(Arc::new(nets[1].clone()), sides[1], rail(uv[1])),
        ],
        tee.spine(),
        Size::Constant(mm(tee.r)),
        Section::Circle,
    )
    .unwrap();
    // the top, a half turn from the seam, is on an interior knot line of each net: the end's
    // `u` there exactly
    let mut end = tee.uv(&cyls, tee.centre(0.0));
    for (e, s) in end.iter_mut().zip(&nets) {
        let Surface::Nurbs(n) = s else { unreachable!() };
        let knot = n
            .knots(ParamAxis::U)
            .iter()
            .copied()
            .find(|k| (k - e.x).abs() <= 1e-9 * period)
            .unwrap();
        assert!(knot > 0.0 && knot < period);
        e.x = knot;
    }
    for t0 in [1e-3, 1e-4] {
        let c = tee.centre(t0);
        let s = b.station_from(t0, tee.uv(&cyls, c)).unwrap();
        let k = b.rail_knot(&s, Approach::Above).unwrap();
        let close = b.tangent_close(&k, 0.0, end, 1e-6).unwrap();
        assert!(close.gap() <= 1e-6, "{}", close.gap());
    }
}

/// A closing piece's own end is one point where its feet lie apart within the tolerance, past
/// the rounding a run's own end keeps to (the pin's WR-594 test whole, row `PF3894`): the
/// feet given 2e-11 apart (two inversions of a pinch's vertex on a net support, #31207,
/// 1.2e-11) make the net's end row one point, every control point the feet's midpoint.
#[test]
fn a_closing_piece_s_end_within_the_tolerance_is_one_point() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::NetFit;

    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let t0 = 1e-3;
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let k = b.rail_knot(&s, Approach::Above).unwrap();
    let mut end = tee.uv(&cyls, tee.centre(0.0));
    // the second foot moved along its cylinder's axis, 2e-11 in space
    end[1].y += 2e-11;
    let feet = [cyls[0].point(end[0]), cyls[1].point(end[1])];
    let apart = feet[0].distance(feet[1]);
    assert!(apart > 1e-11 && apart < 3e-11, "{apart}");
    let close = b.tangent_close(&k, 0.0, end, 1e-6).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let net = b
        .to_nurbs(
            Extent1d::new(t0, 0.1).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut budget,
            &stop,
        )
        .unwrap();
    let n = net.closed(&[close]).unwrap();
    let row = n.net().points().row(0).unwrap().to_vec();
    let mid = feet[0].midpoint(feet[1]);
    for p in &row {
        let d = Point3::new(p[0], p[1], p[2]).distance(mid);
        assert!(d <= 1e-14 * (1.0 + mid.distance(Point3::ORIGIN)), "{row:?}");
    }
}

/// A closing piece whose even cuts' sections are each wider than the surface check's net
/// tolerance, but whose four cubic spans would store an inner row beside the end's point
/// (about a twelfth of the piece's first width) within it (row PF3893, #31466's R0.1 round,
/// where the torus and the cone touch: `DegenerateRow`, the pin's
/// `HasDegenerateControlPointRow`). The piece is cut into fewer spans, so no row the net
/// stores but its end's point is that narrow, and the net still reaches the end's point.
#[test]
fn a_closing_piece_leaves_no_degenerate_inner_row_beside_its_end() {
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;

    use super::super::{NetFit, SpanProof};
    use crate::{Flaw, nurbs_health};

    let tee = &TEES[0];
    let b = tee.blend();
    let cyls = tee.cylinders();
    let end = tee.uv(&cyls, tee.centre(0.0));
    let width = |t: f64| {
        let [f0, f1] = tee.feet(tee.centre(t));
        f0.distance(f1)
    };
    // the knot where the rails are 8 net tolerances apart: each even quarter cut's section is
    // wider than the tolerance (so the cuts alone would keep four spans), the four spans'
    // inner row beside the end is not
    let tol = crate::health::NET_TOL;
    let (mut lo, mut hi) = (0.0, 1e-3);
    assert!(width(hi) > 8.0 * tol);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if width(mid) > 8.0 * tol {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let t0 = hi;
    assert!(width(0.25 * t0) > tol, "{}", width(0.25 * t0));
    let along = Extent1d::new(t0, 0.2).unwrap();
    let open = b
        .to_nurbs(
            along,
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let s = b.station_from(t0, tee.uv(&cyls, tee.centre(t0))).unwrap();
    let close = b
        .tangent_close(&b.rail_knot(&s, Approach::Above).unwrap(), 0.0, end, 1e-6)
        .unwrap();
    let net = open.closed(&[close]).unwrap();
    let closing = net
        .spans()
        .iter()
        .filter(|x| matches!(x.proof(), SpanProof::Closing { .. }))
        .count();
    assert!(
        (1..super::super::net::CLOSE_SPANS).contains(&closing),
        "{closing}"
    );
    let health = nurbs_health(net.net());
    assert!(
        !health
            .flaws
            .iter()
            .any(|f| matches!(f, Flaw::DegenerateRow { .. } | Flaw::InternalPole { .. })),
        "{:?}",
        health.flaws
    );
    let d = net.net().domain();
    let [x, y, z] = net.net().point_over([0.0, d.y_interval().min()], ABOVE);
    assert!(Point3::new(x, y, z).distance(Point3::new(0.0, 0.0, tee.big)) <= 1e-9);
}

/// The wedge of [`a_wedge_closes_on_its_straight_rails`] on two bilinear patches, `(x, v, 0)`
/// and `(x, 0, v)` with `x = 4 (u - a) / w` and `v` from 0 to 4: `u` clamped to `[a, a + w]`,
/// an interior knot at each fraction of `at`.
struct Strips {
    a: f64,
    w: f64,
    at: Vec<f64>,
}

impl Strips {
    fn u(&self, x: f64) -> f64 {
        self.a + self.w * (x / 4.0)
    }

    fn x(&self, u: f64) -> f64 {
        4.0 * (u - self.a) / self.w
    }

    fn feet(&self, x: f64) -> [Point2; 2] {
        [Point2::new(self.u(x), 1.5); 2]
    }

    /// The widest gap the rounding of a closing piece between two of these feet can show,
    /// where the offset points meet exactly. An interval operation moves each end out by
    /// [`WIDEN`] of its value; `h` is that at the largest `u`, in mm along the edge. Of
    /// `x = a + s (c1 + s c2)`, `c2 = a - 2m + b` is out by `3 h` (`2m`, twice `a`'s size,
    /// by two), so `x(1/2)` by `2.5 h`, and the two rails' difference there by twice it,
    /// `5 h`. The slope `c1 + 2 s c2` over `s` in `[0, 1]` is out by `7 h` (`c2`'s `3 h`, and
    /// at most `h / 2` it truly holds, its middle control rounded), the difference by twice
    /// it, over a half step either way: `7 h`. The rest is at the scale of the wedge in
    /// space, as on [`a_wedge_closes_on_its_straight_rails`]'s planes: that test's limit.
    fn rounding(&self) -> f64 {
        let h = WIDEN * self.a.abs().max((self.a + self.w).abs()) * 4.0 / self.w;
        1e-12 + 12.0 * h
    }

    fn blend(&self) -> Blend {
        let rows: Vec<f64> = std::iter::once(0.0)
            .chain(self.at.iter().copied())
            .chain([4.0])
            .map(|x| self.u(x))
            .collect();
        let mut knots = vec![rows[0]];
        knots.extend(&rows);
        knots.push(*rows.last().unwrap());
        let strip = |lift: fn(f64, f64) -> [f64; 3]| {
            let net: Vec<[f64; 3]> = rows
                .iter()
                .flat_map(|&u| [0.0, 4.0].map(|v| lift(self.x(u), v)))
                .collect();
            let ku = KnotVector::new(1, knots.clone()).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0]).unwrap();
            let net = Net::new(rows.len(), 2, net).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
        };
        let [floor, wall] = [strip(|x, v| [x, v, 0.0]), strip(|x, v| [x, 0.0, v])];
        let [f, g] = self.feet(1.0);
        let c = Point3::new(1.0, 1.5, 1.5);
        let sides = [side_towards(&floor, f, c), side_towards(&wall, g, c)];
        Blend::new(
            [
                Support::new(Arc::new(floor), sides[0], rail(f)),
                Support::new(Arc::new(wall), sides[1], rail(g)),
            ],
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
            Size::Constant(mm(1.5)),
            Section::Circle,
        )
        .unwrap()
    }
}

/// How far an interval operation moves its result's ends out, of their value
/// ([`scx_num::interval::round_up`]).
const WIDEN: f64 = 2.3e-16;

/// The run of a closing piece straight from the foot `from` to `foot`: its foot and its
/// middle control.
fn straight(from: Point2, foot: Point2) -> [Point2; 2] {
    [from, from + (foot - from) * 0.5]
}

/// The points of `s`'s feet at `x` on the floor and on the wall.
fn stands(x: f64) -> [Point3; 2] {
    [Point3::new(x, 1.5, 0.0), Point3::new(x, 0.0, 1.5)]
}

fn knot_at(s: &Strips, b: &Blend, x: f64) -> super::super::rail::RailKnot {
    let at = b.station_from(x, s.feet(x)).unwrap();
    b.rail_knot(&at, Approach::Above).unwrap()
}

/// Row PF6047 (review 1221zzTQ): the closing piece ends at the feet it is given, on every
/// scale and place of the supports' parameters. The knot margin `1e-9 (1 + |k|)` is a length
/// of the parameter: it holds the whole patch `1e-9` wide, a quarter of the one `4` wide at
/// `1e9`, and the high end from `x = 3.5` of the one `5e-9` wide. Feet moved onto a line by
/// it alone went up to 0.01 mm along the edge at a tolerance of 1e-5 with no gap to show.
#[test]
fn a_closing_piece_ends_at_the_feet_it_is_given() {
    for (a, w, x) in [
        (0.0, 4.0, 3.99),
        (0.0, 1e-9, 3.99),
        (0.0, 5e-9, 3.99),
        (1e9, 4.0, 3.99),
        (0.0, 5e-9, 3.5),
    ] {
        let s = Strips { a, w, at: vec![] };
        let b = s.blend();
        let end = s.feet(x);
        let c = b
            .tangent_close(&knot_at(&s, &b, 1.0), x, end, 1e-5)
            .unwrap();
        assert_eq!(c.to(), end, "{a} {w} {x}");
        assert!(c.gap() <= s.rounding(), "{a} {w} {x}: {}", c.gap());
        // and no foot of it is placed elsewhere
        for (k, p) in stands(x).into_iter().enumerate() {
            let placed = b.end_on_line(k, straight(s.feet(1.0)[k], end[k]), end[k], [p, p], 1e-5);
            assert_eq!(placed, None, "{a} {w} {x}");
        }
    }
}

/// Row PF6047: a foot read a unit in the last place past the interior line it stands on is off
/// the piece its run arrives on, and refused; placed on the line it closes, from either side
/// and on each parameter scale, the feet's distance from the end reported.
#[test]
fn an_end_a_rounding_past_its_line_is_placed_on_it() {
    for (a, w) in [
        (0.0, 4.0),
        (0.0, 1e-9),
        (0.0, 5e-9),
        (1e9, 4.0),
        (-7.0, 4.0),
    ] {
        for from in [1.0, 3.0] {
            let s = Strips {
                a,
                w,
                at: vec![2.0],
            };
            let b = s.blend();
            let line = s.u(2.0);
            let past = if from < 2.0 {
                line.next_up()
            } else {
                line.next_down()
            };
            let end = [Point2::new(past, 1.5); 2];
            let k = knot_at(&s, &b, from);
            assert!(
                matches!(
                    b.tangent_close(&k, 2.0, end, 1e-5),
                    Err(RailError::KnotLine { .. })
                ),
                "{a} {w} {from}"
            );
            let placed = [0, 1].map(|i| {
                let p = stands(2.0)[i];
                b.end_on_line(i, straight(s.feet(from)[i], end[i]), end[i], [p, p], 1e-5)
                    .unwrap()
            });
            // the foot's own point is the end: what is left is its enclosure's rounding, of a
            // sum of positive terms, each out by at most 24 operations of `WIDEN`: six for
            // each direction's basis function, two products, four sums, the middle's point
            // off and on, the net's stored `x` (two) and the distance's own (two)
            let rounding = 24.0 * WIDEN * stands(2.0)[0].distance(Point3::ORIGIN);
            for on in &placed {
                assert_eq!(on.foot, Point2::new(line, 1.5), "{a} {w} {from}");
                assert!(on.off <= rounding, "{a} {w} {from}: {}", on.off);
            }
            let c = b
                .tangent_close(&k, 2.0, placed.map(|on| on.foot), 1e-5)
                .unwrap();
            assert!(c.gap() <= s.rounding(), "{a} {w} {from}: {}", c.gap());
        }
    }
}

/// Row PF6047: the ends that are not placed. Each foot is by an interior line within the knot
/// margin, or past it, and none names that line as the one its run arrives at.
#[test]
fn an_end_is_kept_where_no_one_line_is_its_own() {
    let placed = |s: &Strips, from: f64, u: f64, end: Point3| {
        let b = s.blend();
        let foot = Point2::new(u, 1.5);
        b.end_on_line(0, straight(s.feet(from)[0], foot), foot, [end, end], 1e-5)
    };
    let unit = |at: Vec<f64>| Strips { a: 0.0, w: 4.0, at };
    let at = |x: f64| stands(x)[0];
    let s = unit(vec![2.0]);
    // short of the line, on the piece the run is on already: from below and from above
    assert_eq!(placed(&s, 1.0, 2.0f64.next_down(), at(2.0)), None);
    assert_eq!(placed(&s, 3.0, 2.0f64.next_up(), at(2.0)), None);
    // past it by more than the allowance: the run crosses the line
    assert_eq!(placed(&s, 1.0, 2.0 + 2e-5, at(2.0 + 2e-5)), None);
    // a rounding past the domain's end, where the end piece runs on, and it closes there
    let over = 4.0f64.next_up();
    assert_eq!(placed(&s, 3.0, over, at(4.0)), None);
    let b = s.blend();
    let end = [Point2::new(over, 1.5); 2];
    let c = b
        .tangent_close(&knot_at(&s, &b, 3.0), 4.0, end, 1e-5)
        .unwrap();
    assert_eq!(c.to(), end);

    // within the margin and past the line, but away from it in space
    let small = Strips {
        a: 0.0,
        w: 1e-9,
        at: vec![2.0],
    };
    assert_eq!(placed(&small, 1.0, small.u(3.99), at(3.99)), None);
    let far = Strips {
        a: 1e9,
        w: 4.0,
        at: vec![3.5],
    };
    assert_eq!(placed(&far, 1.0, far.u(3.625), at(3.625)), None);

    // a second line, or the domain's end, as near past the foot in parameter and in space
    let twin = unit(vec![2.0, 2.0 + 2e-9]);
    assert_eq!(placed(&twin, 1.0, 2.0f64.next_up(), at(2.0)), None);
    // both crossed
    assert_eq!(placed(&twin, 1.0, 2.0 + 2.5e-9, at(2.0)), None);
    let last = unit(vec![4.0 - 2e-9]);
    let u = last.u(4.0 - 2e-9).next_up();
    assert_eq!(placed(&last, 1.0, u, at(4.0)), None);
    // one as near in parameter and a millimetre off is no rival
    let apart = Strips {
        a: 0.0,
        w: 1e-9,
        at: vec![2.0, 3.0],
    };
    let on = placed(&apart, 1.0, apart.u(2.0).next_up(), at(2.0)).unwrap();
    assert_eq!(on.foot.x, apart.u(2.0));
}

/// Row PF9556: an end past its line by less than the allowance, though by a thousand times the
/// knot margin, is placed on it, and how far that moved it is reported; a line the run crossed
/// well before is not the end's. With two lines inside the allowance the foot is kept.
#[test]
fn an_end_past_its_line_within_the_allowance_is_placed_on_it() {
    let placed = |at: Vec<f64>, x: f64, within: f64| {
        let s = Strips { a: 0.0, w: 4.0, at };
        let end = stands(x)[0];
        let foot = Point2::new(s.u(x), 1.5);
        let run = straight(s.feet(1.0)[0], foot);
        s.blend().end_on_line(0, run, foot, [end, end], within)
    };
    for lines in [vec![2.0], vec![1.5, 2.0], vec![1.25, 1.5, 2.0]] {
        let on = placed(lines, 2.0 + 1.5e-6, 5e-6).unwrap();
        assert_eq!(on.foot, Point2::new(2.0, 1.5));
        assert!((on.off - 1.5e-6).abs() < 1e-14, "{}", on.off);
    }
    assert_eq!(placed(vec![2.0], 2.0 + 1.5e-6, 1.4e-6), None);
    // two lines crossed, and one crossed with one as near past the foot
    assert_eq!(placed(vec![2.0 - 1e-6, 2.0], 2.0 + 1.5e-6, 5e-6), None);
    assert_eq!(placed(vec![2.0, 2.0 + 2.5e-6], 2.0 + 1.5e-6, 5e-6), None);
}

/// Row PF9556 (review 1316S): the foot beside a placed one, read on a plane 7.2e-6 mm off along
/// `y` and square to (1, 1, 0), stands `7.2e-6 / sqrt 2 = 5.0911688245e-6` mm off, past the
/// allowance of 5e-6. At `x = 2^35` its rounded point has lost the part along `x` and reads
/// 3.6e-6; the enclosed distance has not. The end's farther point decides, in either place.
#[test]
fn a_foot_beside_a_placed_one_is_measured_enclosed() {
    const OFF: f64 = 5.091_168_824_54e-6;
    for h in [0.0, 34_359_738_368.0] {
        let end = Point3::new(h, 0.0, 0.0);
        let plane = |n: Vec3| {
            let at = Point3::new(h, 7.2e-6, 0.0);
            Surface::Plane(Plane::new(Frame::new(at, n, Vec3::Z).unwrap()))
        };
        let on = |s: Surface| Support::new(Arc::new(s), Side::Front, rail(Point2::new(0.0, 0.0)));
        let b = Blend::new(
            [on(plane(Vec3::new(1.0, 1.0, 0.0))), on(plane(Vec3::Y))],
            Curve::Line(Line::new(end, Vec3::Z).unwrap()),
            Size::Constant(mm(1.5)),
            Section::Circle,
        )
        .unwrap();
        let Surface::Plane(p) = b.supports()[0].surface() else {
            unreachable!()
        };
        let foot = p.invert(end, None).foot().at;
        let rounded = p.point(foot).distance(end);
        let true_at_the_origin = if h == 0.0 { OFF } else { 3.6e-6 };
        assert!(
            (rounded - true_at_the_origin).abs() < 1e-15,
            "{h}: {rounded}"
        );
        let from = Point2::new(-1.0, 0.0);
        let off = |ends, within| b.end_off(0, straight(from, foot), foot, ends, within);
        assert_eq!(off([end, end], 5e-6), None, "{h}");
        let read = off([end, end], 1.0).unwrap();
        assert!(read >= OFF, "{h}: {read}");
        if h == 0.0 {
            assert!(read < OFF + 1e-15, "{read}");
            let far = Point3::new(0.0, 0.0, 1e-3);
            for ends in [[end, far], [far, end]] {
                assert_eq!(off(ends, 5e-4), None);
                assert!(off(ends, 1.0).unwrap() >= 1e-3);
            }
        }
    }
}

/// Row PF9556 (review 1318A): at the cut of a net closed along `u`, whose two end rows stand
/// `step` apart in `y`, a foot is measured on the side its closing piece runs on, and on both
/// where the piece stands still on the cut or runs on either side of it. The two rules that
/// measure a foot, one kept and one placed on a line along `v`, give one answer.
#[test]
fn a_foot_on_a_stepped_cut_is_measured_on_the_side_its_piece_runs_on() {
    let blend = |step: f64| {
        let ring = [
            [0.0, step],
            [1.0, step],
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let net = ring
            .iter()
            .flat_map(|&[x, y]| [1e4, 1e4 + 0.5, 1e4 + 1.0].map(|z| [x, y, z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(ku, kv, Net::new(6, 3, net).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        let on = |s: Surface| Support::new(Arc::new(s), Side::Front, rail(Point2::new(0.0, 0.0)));
        Blend::new(
            [on(Surface::Nurbs(Arc::new(n))), on(plane(Vec3::Y))],
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 1e4), Vec3::Z).unwrap()),
            Size::Constant(mm(1.5)),
            Section::Circle,
        )
        .unwrap()
    };
    let ends = [3.8e-6, 0.0].map(|y| Point3::new(0.0, y, 1e4 + 0.5));
    // the `u` of the piece's foot and control, and whether it reads the row at `step`
    let runs = [
        ([0.0, 0.0], true),
        ([0.01, 0.005], true),
        ([0.0, 0.01], true),
        ([0.01, 0.0], true),
        ([0.01, -0.01], true),
        ([-0.01, 0.01], true),
        ([-0.01, -0.005], false),
        ([0.0, -0.01], false),
        ([-0.01, 0.0], false),
    ];
    for (step, [a, m], stepped) in runs
        .iter()
        .flat_map(|&(run, on)| [(6e-6, run, on), (0.0, run, false)])
    {
        let b = blend(step);
        let run = [Point2::new(a, 0.4), Point2::new(m, 0.45)];
        let kept = b.end_off(0, run, Point2::new(0.0, 0.5), ends, 5e-6);
        let over = Point2::new(0.0, 0.5 + 1e-9);
        let placed = b.end_on_line(0, run, over, ends, 5e-6);
        assert_eq!(kept, placed.map(|on| on.off), "{step} {a} {m}");
        assert_eq!(kept.is_none(), stepped, "{step} {a} {m}: {kept:?}");
        if let (Some(off), Some(on)) = (kept, placed) {
            assert!((off - 3.8e-6).abs() < 1e-14, "{step} {a} {m}: {off}");
            assert_eq!(on.foot, Point2::new(0.0, 0.5));
        }
    }
    // the inversion reads the foot on the cut (its start or, a period on, its end) from above
    let b = blend(6e-6);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let s = b.supports()[0].surface();
    let seed = Some(Point2::new(0.0, 0.4));
    let read = s.invert(ends[0], seed, None, &mut budget, &stop).unwrap();
    let foot = read.foot();
    assert!([0.0, 5.0].contains(&foot.at.x), "{foot:?}");
    assert!((foot.at.y - 0.5).abs() < 1e-8, "{foot:?}");
    assert!((foot.point.y - 6e-6).abs() < 1e-15, "{foot:?}");
}

/// Row PF6047 (review 1221zzWE): a second line is ruled out only where it is proved past the
/// allowance. One whose enclosed distance from the end straddles the allowance may be the
/// end's, and the foot is kept, though the line after it is a millimetre off; an allowance the
/// whole enclosure is past, or a second point of the end it is past, rules it out.
#[test]
fn a_second_line_straddling_the_allowance_keeps_the_end() {
    let s = Strips {
        a: 0.0,
        w: 1e-9,
        at: vec![2.0, 2.0 + 1e-5, 3.0],
    };
    let b = s.blend();
    let [p, _] = stands(2.0);
    let (from, line) = (s.feet(1.0)[0], s.u(2.0));
    let foot = Point2::new(line.next_up(), 1.5);
    let second = Point2::new(s.u(2.0 + 1e-5), 1.5);
    let on = Patch::at_from(
        b.supports()[0].surface(),
        second,
        [Approach::Below, Approach::Below],
    )
    .unwrap()
    .jet1(Ivl::from(second.x), Ivl::from(second.y))
    .unwrap()
    .p;
    let (least, most) = (station::clearance(on, p), station::reach(on, p));
    assert!(least < most && most - least < 1e-12, "{least} {most}");
    let within = 0.5 * (least + most);
    assert!(least <= within && within < most, "{least} {most}");
    let placed = |ends, within| {
        b.end_on_line(0, straight(from, foot), foot, ends, within)
            .map(|on| on.foot)
    };
    assert_eq!(placed([p, p], within), None);
    // the lower distance itself is not past the allowance
    assert_eq!(placed([p, p], least), None);
    let at_line = Some(Point2::new(line, 1.5));
    assert_eq!(placed([p, p], least.next_down()), at_line);
    // one point of the end past the allowance is enough, in either place
    let [q, _] = stands(2.0 - 5e-6);
    assert_eq!(placed([p, q], within), at_line);
    assert_eq!(placed([q, p], within), at_line);
}

/// Row PF6047 (review 1221zzWE): a foot past a line along both parameters. The second `u` line
/// is 8e-6 from the end along `x`, and the foot as read 8e-6 along `y`: 1.13e-5 off together,
/// past the allowance, but 8e-6 once `v` is on its line, so either `u` line may be the end's
/// and the foot is kept; so too with the parameters exchanged. With no second line near, both
/// coordinates are placed.
#[test]
fn a_foot_past_lines_along_both_parameters_is_placed_only_on_one_pair() {
    let u = |x: f64| 1e-9 * (x / 4.0);
    let (one, two) = (vec![2.0], vec![2.0, 2.0 + 8e-6]);
    let blend = |us: &[f64], vs: &[f64]| {
        let clamped = |at: &[f64]| -> Vec<f64> {
            [0.0, 0.0]
                .iter()
                .chain(at)
                .chain(&[4.0, 4.0])
                .map(|&x| u(x))
                .collect()
        };
        let rows =
            |at: &[f64]| -> Vec<f64> { [0.0].iter().chain(at).chain(&[4.0]).copied().collect() };
        let (xs, ys) = (rows(us), rows(vs));
        let net: Vec<[f64; 3]> = xs
            .iter()
            .flat_map(|&x| ys.iter().map(move |&y| [x, y, 0.0]))
            .collect();
        let floor = Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                KnotVector::new(1, clamped(us)).unwrap(),
                KnotVector::new(1, clamped(vs)).unwrap(),
                Net::new(xs.len(), ys.len(), net).unwrap(),
                None,
            )
            .unwrap(),
        ));
        let wall = plane(Vec3::new(0.0, 1.0, 0.0));
        let c = Point3::new(1.0, 1.5, 1.5);
        let f = Point2::new(u(1.0), u(1.5));
        let sides = [
            side_towards(&floor, f, c),
            side_towards(&wall, Point2::ORIGIN, c),
        ];
        Blend::new(
            [
                Support::new(Arc::new(floor), sides[0], rail(f)),
                Support::new(Arc::new(wall), sides[1], rail(Point2::ORIGIN)),
            ],
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
            Size::Constant(mm(1.5)),
            Section::Circle,
        )
        .unwrap()
    };
    let p = Point3::new(2.0, 2.0, 0.0);
    let from = Point2::new(u(1.0), u(1.0));
    let (line, over) = (u(2.0), u(2.0 + 8e-6));
    let on = Some(Point2::new(line, line));
    let placed = |us: &[f64], vs: &[f64], foot| {
        blend(us, vs)
            .end_on_line(0, straight(from, foot), foot, [p, p], 1e-5)
            .map(|on| on.foot)
    };
    let past = line.next_up();
    assert_eq!(placed(&one, &one, Point2::new(past, over)), on);
    assert_eq!(placed(&two, &one, Point2::new(past, over)), None);
    assert_eq!(placed(&one, &two, Point2::new(over, past)), None);
}

/// Row PF6047: what a placed foot is out by is its whole distance from the farther of the
/// end's points, the coordinate that was not moved and the reading's error in it, and it is
/// placed only below the allowance.
#[test]
fn a_placed_ends_distance_is_all_of_it() {
    let s = Strips {
        a: 0.0,
        w: 4.0,
        at: vec![2.0],
    };
    let b = s.blend();
    let foot = Point2::new(2.0f64.next_up(), 1.5 + 6e-6);
    let from = s.feet(1.0)[0];
    let [p, _] = stands(2.0);
    let q = Point3::new(2.0 + 8e-6, 1.5 + 6e-6, 0.0);
    let on = b
        .end_on_line(0, straight(from, foot), foot, [p, p], 1e-5)
        .unwrap();
    assert_eq!(on.foot, Point2::new(2.0, foot.y));
    assert!((on.off - 6e-6).abs() < 1e-14, "{}", on.off);
    let on = b
        .end_on_line(0, straight(from, foot), foot, [p, q], 1e-5)
        .unwrap();
    assert!((on.off - 8e-6).abs() < 1e-14, "{}", on.off);
    assert_eq!(
        b.end_on_line(0, straight(from, foot), foot, [p, q], 7e-6),
        None
    );
}

/// A distance that is no finite number refuses the piece (t2 1278V): a maximum passes a NaN over.
#[test]
fn a_distance_that_is_no_number_is_not_passed_over() {
    use super::farther;
    assert_eq!(farther(1.0, 2.0), Some(2.0));
    assert_eq!(farther(2.0, 1.0), Some(2.0));
    assert_eq!(farther(1.0, f64::NAN), None);
    assert_eq!(farther(1.0, f64::INFINITY), None);
}
