// Written for solidcorex. Apache-2.0.
//! The closing piece against closed forms: the tee of two equal cylinders, whose round
//! ends where they touch, and the wedge of two planes, whose feet run straight.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Ellipse, Line, Line2};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::super::{Blend, RailError, Section, Side, Size, Support};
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
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(-1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let spine = Curve::Ellipse(
            Ellipse::new(
                frame,
                mm(self.big),
                mm(self.big * 2.0_f64.sqrt()),
                Sense::Forward,
            )
            .unwrap(),
        );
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
/// every section stands at the cylinders' common point; and each rail runs on straight to
/// the end's feet.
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
