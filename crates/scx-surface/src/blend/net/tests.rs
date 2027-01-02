// Written for solidcorex. Apache-2.0.
//! The blend net's truths (row BL3): the bound is at least the sampled distance on every
//! span; a cylinder round's net is within its bound of the cylinder (and a rim round's of
//! its torus); an edit certifies only the spans it touches; a Gⁿ section is certified by
//! the feet's series (row `BL3b`), and unproven by name where it has none.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::corrected::Corrected;
use super::super::spine::{Piece, Spine};
use super::super::{
    Blend, Fullness, KnotLine, Law, LawRound, Measure, Section, Side, Size, SmoothOrder, Support,
};

use super::{
    BlendNet, Folding, Hom, Laid, NetError, NetFit, NetJoint, NetParts, PartsCause, SpanClaim,
    SpanProof, Undecided,
    bend::{REACH, Turn},
    forward::{End, keep_forward, regular},
    meet_at_end, meet_within,
    revolve::Writer,
};
use crate::one_to_one::Halted;
use crate::sweep_along::SMOOTH_ANGLE;
use crate::{Cylinder, Plane, Surface};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(origin: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Frame::new(origin, z, hint).unwrap()
}

fn plane(o: Point3, z: Vec3) -> Surface {
    Surface::Plane(Plane::new(frame(o, z)))
}

fn edge_rail() -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

#[test]
fn cylinder_foot_normals_follow_the_angle_at_every_order() {
    use super::{Home, K, Ser, foot_series};

    for z in [Vec3::new(0., 0., 1.), Vec3::new(2., -3., 4.)] {
        let frame = frame(Point3::new(5., -3., 7.), z);
        for sense in [Sense::Forward, Sense::Reversed] {
            let cylinder = Cylinder::new(frame, mm(2.), sense).unwrap();
            for side in [Side::Front, Side::Back] {
                let support =
                    Support::new(Arc::new(Surface::Cylinder(cylinder)), side, edge_rail());
                for t in [-1.5, 0.5, 4., 7., 11.] {
                    let home = Home {
                        at: Point2::new(t, 0.),
                        sides: ABOVE,
                        on_line: [false; 2],
                    };
                    let mut co = [Ivl::from(0.); K];
                    co[0] = Ivl::new(t - 0.001, t + 0.001);
                    co[1] = Ivl::from(1.);
                    let u = Ser::of(co);
                    for order in 1..=K {
                        let v = Ser::of([Ivl::new(-1., 1.); K]).to_order(order);
                        let (p, m) = foot_series(&support, home, u, v).unwrap();
                        assert_eq!(p, cylinder.eval(u, v, home.at).to_vec());
                        for at in [co[0].lo, t, co[0].hi] {
                            let arc = cylinder.arcs().trig::<K>(at, Approach::Above);
                            let mut fact = 1.;
                            for j in 0..order {
                                let (c, s) = arc.nth(j);
                                let radial = frame.x().as_vec() * c + frame.y().as_vec() * s;
                                let want = radial * (sense.sign() * side.sign() / fact);
                                for (x, y) in m.to_array().into_iter().zip(want.to_array()) {
                                    assert_eq!(x.order(), order);
                                    let range = x.at(j);
                                    assert!(
                                        range.is_finite() && range.lo <= y && y <= range.hi,
                                        "{sense:?} {side:?} {t} {at} {j}: {range:?} vs {y}"
                                    );
                                }
                                fact *= (j + 1) as f64;
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_plane_foot_has_a_constant_signed_normal_at_every_order() {
    use super::{Home, K, Ser, foot_series};

    let home = Home {
        at: Point2::new(0.0, 0.0),
        sides: ABOVE,
        on_line: [false; 2],
    };
    for z in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(2.0, -3.0, 4.0)] {
        let plane = Plane::new(frame(Point3::new(5.0, -3.0, 7.0), z));
        let normal = plane.frame().z().as_vec();
        for side in [Side::Front, Side::Back] {
            let s = Support::new(Arc::new(Surface::Plane(plane)), side, edge_rail());
            for order in 1..=K {
                let u = Ser::of([Ivl::new(-0.5, 1.0); K]).to_order(order);
                let v = Ser::of([Ivl::new(-2.0, -1.0); K]);
                let (p, m) = foot_series(&s, home, u, v).unwrap();
                assert_eq!(p, plane.eval(u, v, home.at).to_vec());
                for (x, want) in m.to_array().into_iter().zip(normal.to_array()) {
                    assert_eq!(x.order(), order);
                    let a = x.value();
                    let d = want * side.sign();
                    assert!(a.lo <= d && d <= a.hi && a.hi - a.lo < 1e-12);
                    for k in 1..order {
                        assert_eq!(x.at(k), Ivl::from(0.0));
                    }
                }
            }
        }
    }
}

/// The plane's foot encloses the unit of the exact cross product of the frame's stored axes
/// (exact arithmetic, no rounding of the test's own), at every coefficient within what the
/// partials' series give and at the same point. The frames: tilted at random, their axes
/// off unit and off square by as much as a frame may be, about origins from 1e-12 to 1e12.
#[test]
fn a_plane_foot_encloses_the_exact_normal_of_a_rounded_frame() {
    use super::{D1, Home, K, Ser, foot_series};
    use scx_num::expansion::Expansion;
    use scx_num::ring::Ring as _;

    let home = Home {
        at: Point2::new(0.0, 0.0),
        sides: ABOVE,
        on_line: [false; 2],
    };
    // the sign of `v - b sqrt(n)`
    let against = |v: &Expansion, b: f64, n: &Expansion| {
        let b = Expansion::of(b);
        if v.sign() != b.sign() {
            return (v.sign() - b.sign()).signum();
        }
        v.sign() * v.mul(v).sub(&b.mul(&b).mul(n)).sign()
    };
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut unit = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let e = f64::EPSILON;
    let mut taken = 0;
    for i in 0..400 {
        let scale = [1e-12, 1.0, 1e6, 1e12][i % 4];
        let o = Point3::new(unit() * scale, unit() * scale, unit() * scale);
        let f = frame(o, Vec3::new(unit(), unit(), unit()));
        let (x, z) = (f.x().as_vec(), f.z().as_vec());
        let (x, z) = (
            x * (1.0 + 3.0 * e * unit()) + z * (3.0 * e * unit()),
            z * (1.0 + 3.0 * e * unit()),
        );
        let Ok(f) = Frame::from_axes(o, x, z) else {
            continue;
        };
        taken += 1;
        let plane = Plane::new(f);
        let [a, b] = [f.x().as_vec(), f.y().as_vec()].map(|v| v.to_array().map(Expansion::of));
        let n: [Expansion; 3] = core::array::from_fn(|k| {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            a[i].mul(&b[j]).sub(&a[j].mul(&b[i]))
        });
        let square = n[0].mul(&n[0]).add(&n[1].mul(&n[1])).add(&n[2].mul(&n[2]));
        let (c, d) = (unit() * 50.0, unit() * 50.0);
        let u = Ser::of([Ivl::new(c, c + 1.0); K]);
        let v = Ser::of([Ivl::new(d, d + 1e-9); K]).to_order(K - 1);
        let [px, py, pz] = plane
            .eval(D1::variable(u, 0), D1::variable(v, 1), home.at)
            .to_array();
        let cross = Vec3::new(px.u, py.u, pz.u).cross(Vec3::new(px.v, py.v, pz.v));
        for side in [Side::Front, Side::Back] {
            let s = Support::new(Arc::new(Surface::Plane(plane)), side, edge_rail());
            let (p, m) = foot_series(&s, home, u, v).unwrap();
            assert_eq!(p, Vec3::new(px.f, py.f, pz.f));
            let by_partials = cross * (Ser::lift(side.sign()) / cross.dot(cross).sqrt());
            for ((got, was), n) in (m.to_array().iter().zip(by_partials.to_array())).zip(&n) {
                assert_eq!(got.order(), was.order());
                for k in 0..got.order() {
                    let (got, was) = (got.at(k), was.at(k));
                    assert!(was.lo <= got.lo && got.hi <= was.hi);
                }
                let n = if side.sign() < 0.0 {
                    n.neg()
                } else {
                    n.clone()
                };
                let got = got.value();
                assert!(against(&n, got.lo, &square) >= 0 && against(&n, got.hi, &square) <= 0);
            }
        }
    }
    assert!(taken > 200, "{taken}");
}

/// A cylinder's foot encloses the exact point and unit normal of its stored axes (exact
/// arithmetic, no rounding of the test's own) at the ends and the middle of its range. Every
/// coefficient of the normal lies within what the partials' series give, and of the point too but
/// for a few roundings. The frames: tilted at random, their axes off unit and off square by as much
/// as a frame may be, about origins from 1e-12 to 1e12; radii from 0.005 to 2500, on every arc,
/// over a point and up to half an arc.
#[test]
fn a_cylinder_foot_encloses_the_exact_normal_of_a_rounded_frame() {
    use super::{D1, Home, K, Ser, foot_series};
    use scx_num::expansion::Expansion;
    use scx_num::ring::Ring as _;

    // the sign of `v - b sqrt(n)`
    let against = |v: &Expansion, b: f64, n: &Expansion| {
        let b = Expansion::of(b);
        if v.sign() != b.sign() {
            return (v.sign() - b.sign()).signum();
        }
        v.sign() * v.mul(v).sub(&b.mul(&b).mul(n)).sign()
    };
    let cross = |a: &[Expansion; 3], b: &[Expansion; 3]| -> [Expansion; 3] {
        core::array::from_fn(|k| {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            a[i].mul(&b[j]).sub(&a[j].mul(&b[i]))
        })
    };
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut unit = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    };
    let e = f64::EPSILON;
    let mut taken = 0;
    for i in 0..200 {
        let scale = [1e-12, 1.0, 1e6, 1e12][i % 4];
        let o = Point3::new(unit() * scale, unit() * scale, unit() * scale);
        let f = frame(o, Vec3::new(unit(), unit(), unit()));
        let (x, z) = (f.x().as_vec(), f.z().as_vec());
        let (x, z) = (
            x * (1.0 + 3.0 * e * unit()) + z * (3.0 * e * unit()),
            z * (1.0 + 3.0 * e * unit()),
        );
        let Ok(f) = Frame::from_axes(o, x, z) else {
            continue;
        };
        taken += 1;
        let radius = [0.01, 0.7, 5.0, 1000.0][i / 4 % 4] * (1.5 + unit());
        let sense = [Sense::Forward, Sense::Reversed][i / 16 % 2];
        let cylinder = Cylinder::new(f, mm(radius), sense).unwrap();
        let span = cylinder.arcs().span();
        let k = (i % 11) as f64 - 5.0;
        let width = [0.0, 1e-9, 0.01, 0.5][i / 32 % 4];
        let t = (k + 0.5 + 0.24 * unit()) * span;
        let home = Home {
            at: Point2::new(t, 0.0),
            sides: ABOVE,
            on_line: [false; 2],
        };
        let mut co: [Ivl; K] = core::array::from_fn(|_| Ivl::from(unit() * span));
        co[0] = Ivl::new(t - 0.5 * width * span, t + 0.5 * width * span);
        let u = Ser::of(co);
        let height = 50.0 * unit();
        let mut dv = [Ivl::new(-1.0, 1.0); K];
        dv[0] = Ivl::from(height);
        let v = Ser::of(dv).to_order(1 + i % K);
        // A = Y x Z and B = Z x X; the normal is along c A + s B, with c and s by the arc's
        // own formula, whose common denominator is positive
        let axes = cylinder.axes();
        let [ax, ay, az] = [axes.x, axes.y, axes.z].map(|v| v.to_array().map(Expansion::of));
        let (a, b) = (cross(&ay, &az), cross(&az, &ax));
        let q = core::f64::consts::FRAC_1_SQRT_2;
        let (cm, sm) = [(q, q), (-q, q), (-q, -q), (q, -q)][k.rem_euclid(4.0) as usize];
        let (cm, sm) = (Expansion::of(cm), Expansion::of(sm));
        let rate = Expansion::of(2.0 * 0.414_213_562_373_095_05 / span);
        let truth = [co[0].lo, t, co[0].hi].map(|t| {
            let tau = Expansion::difference(t, (k + 0.5) * span).mul(&rate);
            let one = Expansion::of(1.0).sub(&tau.mul(&tau));
            let two = tau.add(&tau);
            let c = cm.mul(&one).sub(&sm.mul(&two));
            let s = sm.mul(&one).add(&cm.mul(&two));
            let n: [Expansion; 3] = core::array::from_fn(|j| c.mul(&a[j]).add(&s.mul(&b[j])));
            let square = n[0].mul(&n[0]).add(&n[1].mul(&n[1])).add(&n[2].mul(&n[2]));
            // the point times the denominator `1 + tau^2`
            let d = Expansion::of(1.0).add(&tau.mul(&tau));
            let (c, s) = [c, s].map(|w| w.mul(&Expansion::of(radius))).into();
            let g = d.mul(&Expansion::of(height));
            let p: [Expansion; 3] = core::array::from_fn(|j| {
                let o = d.mul(&Expansion::of(o.to_array()[j]));
                let round = c.mul(&ax[j]).add(&s.mul(&ay[j]));
                o.add(&round).add(&g.mul(&az[j]))
            });
            (n, square, p, d)
        });
        let [px, py, pz] = cylinder
            .eval(D1::variable(u, 0), D1::variable(v, 1), home.at)
            .to_array();
        let n = Vec3::new(px.u, py.u, pz.u).cross(Vec3::new(px.v, py.v, pz.v));
        for side in [Side::Front, Side::Back] {
            let s = Support::new(Arc::new(Surface::Cylinder(cylinder)), side, edge_rail());
            let (p, m) = foot_series(&s, home, u, v).unwrap();
            for (j, (got, was)) in (p.to_array().iter().zip([px.f, py.f, pz.f])).enumerate() {
                assert_eq!(got.order(), was.order());
                for k in 0..got.order() {
                    let (got, was) = (got.at(k), was.at(k));
                    let size = if k == 0 { o.to_array()[j].abs() } else { 0.0 };
                    let slack = 32.0 * e * (size + 50.0 + radius + got.mag());
                    assert!(was.lo - slack <= got.lo && got.hi <= was.hi + slack);
                }
                for (_, _, p, d) in &truth {
                    let over = |b: f64| p[j].sub(&d.mul(&Expansion::of(b))).sign();
                    assert!(over(got.value().lo) >= 0 && over(got.value().hi) <= 0);
                }
            }
            let by_partials = n * (Ser::lift(side.sign()) / n.dot(n).sqrt());
            for (j, (got, was)) in (m.to_array().iter().zip(by_partials.to_array())).enumerate() {
                assert_eq!(got.order(), was.order());
                for k in 0..got.order() {
                    let (got, was) = (got.at(k), was.at(k));
                    assert!(was.lo <= got.lo && got.hi <= was.hi);
                }
                for (n, square, ..) in &truth {
                    let n = if side.sign() < 0.0 {
                        n[j].neg()
                    } else {
                        n[j].clone()
                    };
                    let got = got.value();
                    assert!(against(&n, got.lo, square) >= 0 && against(&n, got.hi, square) <= 0);
                }
            }
        }
    }
    assert!(taken > 100, "{taken}");
}

/// The round of the edge between `z = 0` and `y = 0` with the spine `spine`: its surface is
/// the cylinder of radius `r` about the line `(x, r, r)`.
fn square(r: f64, section: Section, spine: impl Into<Spine>) -> Blend {
    let o = Point3::ORIGIN;
    Blend::new(
        [
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 1.0, 0.0))),
                Side::Front,
                edge_rail(),
            ),
        ],
        spine,
        Size::Constant(mm(r)),
        section,
    )
    .unwrap()
}

fn x_line(r: f64) -> Curve {
    Curve::Line(Line::new(Point3::new(0.0, r, r), Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// A circle spine in the plane `z = r` through `(0, r, r)` at the angle `pi / 2`: the
/// stations' planes turn, so the feet's series are not linear in `t`.
fn bent(r: f64) -> Curve {
    let c = Point3::new(0.0, -10.0, r);
    Curve::Circle(
        Circle::new(
            frame(c, Vec3::new(0.0, 0.0, 1.0)),
            mm(10.0 + r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// The round on a bore's rim: the plane `z = 10`, the bore of radius 5 about `(15, 15)`,
/// rounded by 0.3 on the circle spine its centre runs on; its surface is the torus about
/// the bore's axis of major radius 5.3 and minor 0.3, centred at height 9.7.
fn rim() -> Blend {
    // the reversed bore's height runs down its axis, and its u is arc length round the bore
    // (radius 5), not the angle
    rim_on(Curve2::Line(
        Line2::new(Point2::new(0.0, -9.7), Vec2::new(5.0, 0.0)).unwrap(),
    ))
}

/// [`rim`] with the bore's rail `bore_rail`.
fn rim_on(bore_rail: Curve2) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let axis = Point3::new(15.0, 15.0, 0.0);
    let bore = Surface::Cylinder(Cylinder::new(frame(axis, z), mm(5.0), Sense::Reversed).unwrap());
    let top = plane(Point3::new(15.0, 15.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(15.0, 15.0, 9.7), z),
            mm(5.3),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            Support::new(
                Arc::new(top),
                // the ball sits below the top, in the stock
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(5.0), Sense::Forward).unwrap()),
            ),
            Support::new(Arc::new(bore), Side::Back, bore_rail),
        ],
        spine,
        Size::Constant(mm(0.3)),
        Section::Circle,
    )
    .unwrap()
}

fn run(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// `b` with the section `section`.
fn with_section(b: &Blend, section: Section) -> Blend {
    Blend::new(
        b.supports().clone(),
        b.spine().clone(),
        b.size().clone(),
        section,
    )
    .unwrap()
}

fn net(b: &Blend, along: Extent1d, tol: f64) -> BlendNet {
    b.to_nurbs(
        along,
        tol,
        NetFit::Exact,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The net's points over a grid of each span, with the span's bound.
fn grid(n: &BlendNet, each: usize) -> Vec<(Point3, f64)> {
    let mut out = Vec::new();
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("unproven span {s:?}");
        };
        let (a, b) = (s.along().min(), s.along().max());
        for i in 0..=each {
            let t = a + (b - a) * i as f64 / each as f64;
            for j in 0..=each {
                let tau = j as f64 / each as f64;
                let [x, y, z] = n.net().point([t, tau], ABOVE).unwrap();
                out.push((Point3::new(x, y, z), bound));
            }
        }
    }
    out
}

/// Truth row: a cylinder round's net is within its bound of the cylinder, on a straight
/// spine and on a turning one, for an arc and for a chord-free wide section.
#[test]
fn a_cylinder_rounds_net_is_within_bound_of_the_cylinder() {
    for r in [0.5, 2.0] {
        for (spine, along) in [(x_line(r), run(-1.0, 3.0)), (bent(r), run(1.3, 1.8))] {
            let n = net(&square(r, Section::Circle, spine), along, 1e-6);
            assert!(n.bound().is_some_and(|b| b <= 1e-6), "{:?}", n.spans());
            for (p, bound) in grid(&n, 6) {
                let off = Vec2::new(p.y - r, p.z - r).length();
                let gap = (off - r).abs();
                assert!(gap <= bound + 1e-12, "{gap} > {bound} at {p:?}");
                // on the quarter between the feet
                assert!(p.y <= r + 1e-9 && p.z <= r + 1e-9, "{p:?}");
            }
        }
    }
}

/// The rim round's net (circle spine, a plane and a cylinder) is within its bound of the
/// torus over the whole turn, through `t = 0` and each quarter, where a foot crosses an axis
/// of the top's frame and the feet's Krawczyk test closes only by widening what pokes out
/// (80, "`BL3c` as built").
#[test]
fn a_rims_net_is_within_bound_of_its_torus() {
    let n = net(&rim(), run(0.0, core::f64::consts::TAU), 1e-6);
    assert!(n.bound().is_some_and(|b| b <= 1e-6), "{:?}", n.spans());
    for (p, bound) in grid(&n, 5) {
        let rho = Vec2::new(p.x - 15.0, p.y - 15.0).length();
        let gap = (Vec2::new(rho - 5.3, p.z - 9.7).length() - 0.3).abs();
        assert!(gap <= bound + 1e-12, "{gap} > {bound}");
    }
}

/// Truth row: the bound is at least the sampled distance on every span.
#[test]
fn the_bound_is_at_least_the_sampled_distance() {
    let cases = [
        (square(1.0, Section::Circle, bent(1.0)), run(1.2, 1.9)),
        (square(1.0, Section::Chord, bent(1.0)), run(1.2, 1.9)),
        // the rim's round is its revolution net (ruled 12-06): its chord's is the Hermite net
        (
            with_section(&rim(), Section::Chord),
            run(0.0, core::f64::consts::FRAC_PI_2),
        ),
    ];
    for (b, along) in cases {
        let n = net(&b, along, 1e-5);
        let mut memo = super::SectionMemo::new();
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let [lo, hi] = [s.along().min(), s.along().max()].map(|t| {
                super::knot(
                    &b,
                    n.layout,
                    t,
                    &mut memo,
                    super::How::Certified,
                    &Stop::new(),
                )
                .unwrap()
            });
            let seen = super::sampled(
                &b,
                n.layout,
                &lo,
                &hi,
                &mut memo,
                super::How::Certified,
                &Stop::new(),
            )
            .unwrap();
            assert!(seen <= bound, "{seen} > {bound}");
        }
    }
}

/// Row PF3856: the sampled fit solves its stations as the pin does, Newton's feet with no
/// proof, and they are the proved stations' own values where the proof holds, so the
/// sections read the same from either. Row PF5247: the sampled knots read the station's
/// series about Newton's point, as the proved knots read it about the proved box, so they
/// are the proved knots to the rounding of the box's middle (`1e-12` of their size here),
/// and so is the sampled distance of a span read from either.
#[test]
fn a_sampled_station_is_the_proved_one_without_its_proof() {
    let cases = [
        (square(1.0, Section::Circle, bent(1.0)), run(1.2, 1.9)),
        (square(1.0, g(SmoothOrder::G2), bent(1.0)), run(1.2, 1.9)),
        (
            with_section(&rim(), Section::Chord),
            run(0.0, core::f64::consts::FRAC_PI_2),
        ),
    ];
    for (b, along) in cases {
        let (lo, hi) = (along.min(), along.max());
        let mut memo = super::SectionMemo::new();
        for i in 0..=8 {
            let t = lo + (hi - lo) * f64::from(i) / 8.0;
            let proved = super::station::solve(&b, t).unwrap();
            let sampled = super::station::sampled(&b, t).unwrap();
            assert_eq!(sampled, proved.near(), "at {t}");
            let a = b.section_at(&proved, &mut memo).unwrap();
            let s = b.section_near(&sampled, &mut memo).unwrap();
            assert_eq!(a.curve(), s.curve(), "at {t}");
        }
        let n = net(&b, along, 1e-5);
        for s in n.spans() {
            let [a, z] = [s.along().min(), s.along().max()];
            let [pa, pz] = [a, z].map(|t| {
                super::knot(
                    &b,
                    n.layout,
                    t,
                    &mut memo,
                    super::How::Certified,
                    &Stop::new(),
                )
                .unwrap()
            });
            let [sa, sz] = [a, z].map(|t| {
                super::knot(
                    &b,
                    n.layout,
                    t,
                    &mut memo,
                    super::How::Sampled,
                    &Stop::new(),
                )
                .unwrap()
            });
            for (p, q) in [(&pa, &sa), (&pz, &sz)] {
                assert_eq!((p.t, p.before.is_some()), (q.t, q.before.is_some()));
                for (a, b) in p.x.iter().zip(&q.x) {
                    assert!((a - b).abs() <= 1e-12 * (1.0 + a.abs()), "{p:?} vs {q:?}");
                }
                let rows = [(&p.q, &q.q), (&p.after.dq, &q.after.dq)];
                for (u, v) in rows {
                    for (hu, hv) in u.iter().zip(v) {
                        for (cu, cv) in hu.iter().zip(hv) {
                            assert!(
                                (cu - cv).abs() <= 1e-12 * (1.0 + cu.abs()),
                                "at {}: {p:?} vs {q:?}",
                                p.t
                            );
                        }
                    }
                }
            }
            let proved = super::sampled(
                &b,
                n.layout,
                &pa,
                &pz,
                &mut memo,
                super::How::Certified,
                &Stop::new(),
            )
            .unwrap();
            let sampled = super::sampled(
                &b,
                n.layout,
                &sa,
                &sz,
                &mut memo,
                super::How::Sampled,
                &Stop::new(),
            )
            .unwrap();
            assert!(
                (proved - sampled).abs() <= 1e-12 * (1.0 + proved.abs()),
                "{proved} vs {sampled}"
            );
        }
    }
}

/// Row PF4142 (3366's tapered vase, its chamfered rim under `Proofs::Defer`): a sampled knot
/// at the run's end reads the station a step past it as its own station's continuation, not
/// from the rails there. The bore's rail here is [`rim`]'s, on `0..1`, as a cubic NURBS
/// whose last piece is a sliver of a few roundings (as the vase's traced rails end): read
/// 1e-5 past the end its polynomial is far off, no seed. Seeded there, Newton found another
/// station or none, and the end knot's derivative was off with it; every span over it was
/// halved to the floor and kept off the round. Read from the knot's own feet, the sampled
/// derivative is the proved one's (the series) to the difference's own error.
#[test]
fn a_sampled_knot_at_a_run_s_end_reads_past_it_from_its_own_feet() {
    // the bore's rail of [`rim`], `u = 5 t` at the height `-9.7`, as a cubic on `0..1` whose
    // last piece is a sliver
    let a = 0.999_999_999_999_999_3;
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, a, a, a, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let u = |t: f64| [5.0 * t, -9.7];
    let points = vec![
        u(0.0),
        u(a / 3.0),
        u(2.0 * a / 3.0),
        u(a),
        u(a),
        u(1.0),
        u(1.0),
    ];
    let rail = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
    let past = rail.point(1.0 + 1e-5);
    assert!(
        past.x.abs() > 1e6,
        "past its end the rail is no seed: {past:?}"
    );
    let b = rim_on(rail);
    let layout = b.layout();
    let mut memo = super::SectionMemo::new();
    let proved = super::knot(
        &b,
        layout,
        1.0,
        &mut memo,
        super::How::Certified,
        &Stop::new(),
    )
    .unwrap();
    for how in [super::How::Sampled, super::How::Deferred] {
        let k = super::knot(&b, layout, 1.0, &mut memo, how, &Stop::new()).unwrap();
        let near = |a: &[[f64; 4]], b: &[[f64; 4]], tol: f64| {
            a.iter()
                .zip(b)
                .all(|(s, p)| s.iter().zip(p).all(|(x, y)| (x - y).abs() <= tol))
        };
        assert!(
            near(&k.q, &proved.q, 1e-9),
            "{how:?}: {:?} against {:?}",
            k.q,
            proved.q
        );
        let (dq, want) = (&k.after.dq, &proved.after.dq);
        assert!(near(dq, want, 1e-5), "{how:?}: {dq:?} against {want:?}");
    }
}

/// The step into a run from a knot beside an end the blend narrows into (row `PF9401`): away from
/// that end, from the nearer one where both are near, short of the other end after two steps, and
/// none from a knot off the run, or where the edge's own range is not known.
#[test]
fn a_knot_beside_a_narrow_end_steps_into_the_run_and_stays_in_it() {
    let step = 1e-5;
    let of = |over: [f64; 2], narrows: [bool; 2]| {
        let line = Line::new(Point3::new(0.0, 1.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let mut b = square(1.0, Section::Chord, Curve::Line(line));
        // of all sizes only a chamfer's two distances narrow
        b.size = Size::Chords([mm(1.0); 2]);
        b = b.narrowing_to(narrows);
        b.opens.over = over;
        b
    };
    // a run shorter than the step's reach, from a knot nearer either end
    let short = [1.0, 1.000_015];
    for (t, up) in [(1.000_009, false), (1.000_006, true)] {
        let h = of(short, [true; 2]).step_off_narrow_end(t, step).unwrap();
        assert_eq!(h > 0.0, up, "{t}: {h}");
        assert!(h.abs() < step, "{h}");
        for at in [t + h, t + 2.0 * h] {
            assert!(short[0] < at && at < short[1], "{at} from {t}");
        }
    }
    // the only end that narrows is stepped away from, though the other is nearer
    let h = of(short, [true, false]).step_off_narrow_end(1.000_009, step);
    assert!(h.unwrap() > 0.0, "{h:?}");
    // with room, the whole step
    let long = of([1.0, 2.0], [true; 2]);
    assert_eq!(long.step_off_narrow_end(1.000_001, step), Some(step));
    assert_eq!(long.step_off_narrow_end(1.999_999, step), Some(-step));
    // away from both ends, on one, past one, and at an end that does not narrow
    for t in [1.5, 1.0, 2.0, 0.999_999, 2.000_001] {
        assert_eq!(long.step_off_narrow_end(t, step), None, "{t}");
    }
    let one = of([1.0, 2.0], [false, true]);
    assert_eq!(one.step_off_narrow_end(1.000_001, step), None);
    // no known range: its default is no end at 0
    assert_eq!(
        of([0.0; 2], [true; 2]).step_off_narrow_end(1e-6, step),
        None
    );
}

/// The derivative read into the run (row `PF9401`): exact on a quadratic from two rows, up and down;
/// of the first order, at its own distance, from the farther row where the nearer does not read;
/// and refused with the nearer row's cause where neither does. No row is asked for outside the run.
#[test]
fn an_inward_derivative_reads_only_the_run() {
    let over = [1.0, 1.5];
    let value = |t: f64| vec![[2.0 * t * t - t, 3.0, t, 1.0]];
    let sum = |rows: &[(&Vec<Hom<f64>>, f64)], h: f64| -> Vec<Hom<f64>> {
        vec![core::array::from_fn(|i| {
            rows.iter().map(|(r, c)| c * r[0][i]).sum::<f64>() / h
        })]
    };
    let lost = |t| super::StationError::Undecided {
        t,
        residual: Some(1.0),
    };
    for (t, h) in [(1.125, 0.125), (1.375, -0.125)] {
        let read = |fails: &[f64]| {
            let mut asked = Vec::new();
            let out = super::inward(&value(t), t, h, over, sum, |at| {
                asked.push(at);
                if fails.contains(&at) {
                    Err(lost(at))
                } else {
                    Ok(Some(value(at)))
                }
            });
            assert!(
                asked.iter().all(|&x| over[0] < x && x < over[1]),
                "{asked:?}"
            );
            out
        };
        let near = |got: &[Hom<f64>], want: f64| {
            let [x, y, z, w] = got[0];
            assert!((x - want).abs() < 1e-12, "{x} against {want}");
            assert!(y == 0.0 && w == 0.0 && (z - 1.0).abs() < 1e-12, "{got:?}");
        };
        // d/dt (2 t^2 - t) = 4 t - 1; over a chord of length d from t, 2 d more
        near(&read(&[]).unwrap(), 4.0 * t - 1.0);
        near(&read(&[t + 2.0 * h]).unwrap(), 4.0 * t - 1.0 + 2.0 * h);
        near(&read(&[t + h]).unwrap(), 4.0 * t - 1.0 + 4.0 * h);
        let none = read(&[t + h, t + 2.0 * h]).unwrap_err();
        assert_eq!(none, NetError::Station(lost(t + h)));
    }
    // a step that would leave the run reads nothing past it
    let out = super::inward(&value(1.25), 1.25, 0.5, over, sum, |at| {
        panic!("read at {at}, off the run")
    });
    assert!(matches!(out, Err(NetError::Station(_))), "{out:?}");
}

/// A cubic spine in the plane `z = 1` along `x`, with a knot of multiplicity `m` at `t = 1`
/// where the derivative of order `4 - m` is the first to jump: at 3 the two pieces share only
/// their point and tangent line, one twice as fast as the other.
fn knotted(m: usize) -> Curve {
    let points: &[[f64; 2]] = match m {
        1 => &[[-2.0, 1.1], [-1.2, 1.3], [0.0, 1.1], [1.2, 1.2], [2.0, 1.3]],
        2 => &[
            [-2.0, 1.1],
            [-1.4, 1.3],
            [-0.6, 1.2],
            [0.3, 1.05],
            [1.2, 1.2],
            [2.0, 1.3],
        ],
        _ => &[
            [-2.0, 1.1],
            [-1.4, 1.3],
            [-0.6, 1.2],
            [0.0, 1.1],
            [0.3, 1.05],
            [1.2, 1.2],
            [2.0, 1.3],
        ],
    };
    let mut k = vec![0.0; 4];
    k.resize(4 + m, 1.0);
    k.resize(8 + m, 2.0);
    let points = points.iter().map(|&[x, y]| [x, y, 1.0]).collect();
    let kv = KnotVector::new(3, k).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
}

/// Row PF4398 (the tangent creased island's chamfer under `Proofs::Defer`): a sampled knot at
/// a knot of the spine takes each side's own derivative, as the proved knot does (its series
/// read from above and from below). A central difference across the knot took their mean, so
/// a span beside it left its section by a distance proportional to its length, halving with
/// each halving: under the pin's stall stop (row PF3494) the island's net was refused.
#[test]
fn a_sampled_knot_at_a_spines_knot_takes_each_side_s_derivative() {
    let near = |a: &[[f64; 4]], b: &[[f64; 4]], tol: f64| {
        a.iter()
            .zip(b)
            .all(|(s, p)| s.iter().zip(p).all(|(x, y)| (x - y).abs() <= tol))
    };
    for m in 1..=3 {
        let b = square(1.0, Section::Circle, knotted(m));
        let layout = b.layout();
        let mut memo = super::SectionMemo::new();
        let proved = super::knot(
            &b,
            layout,
            1.0,
            &mut memo,
            super::How::Certified,
            &Stop::new(),
        )
        .unwrap();
        let below = proved
            .before
            .as_ref()
            .expect("a proved knot of the spine has two sides");
        for how in [super::How::Sampled, super::How::Deferred] {
            let k = super::knot(&b, layout, 1.0, &mut memo, how, &Stop::new()).unwrap();
            assert!(near(&k.q, &proved.q, 1e-9), "{how:?} at {m}");
            let (after, before) = (&k.after.dq, &k.below().dq);
            assert!(
                near(after, &proved.after.dq, 1e-6),
                "{how:?} at {m}: above {after:?} against {:?}",
                proved.after.dq
            );
            assert!(
                near(before, &below.dq, 1e-6),
                "{how:?} at {m}: below {before:?} against {:?}",
                below.dq
            );
        }
    }
    // where the spine's second derivative jumps (multiplicity 2 and 3), so do the sections'
    // derivatives: the sides differ by more than the tolerance checked above
    let b = square(1.0, Section::Circle, knotted(3));
    let mut memo = super::SectionMemo::new();
    let proved = super::knot(
        &b,
        b.layout(),
        1.0,
        &mut memo,
        super::How::Certified,
        &Stop::new(),
    )
    .unwrap();
    let below = proved.before.as_ref().unwrap();
    assert!(!near(&proved.after.dq, &below.dq, 1e-3));
}

/// Truth row (`PF790`): across a knot of the spine where a derivative jumps, of any
/// multiplicity, each span's bound is at least the sampled distance. Each span reads the
/// spine's piece it lies on: with the piece above read for both, the span below stores the
/// other piece's slope and is compared with that same slope, so its bound is false.
#[test]
fn a_bound_holds_on_both_sides_of_a_spines_knot() {
    for (section, tol) in [
        (Section::Circle, 1e-5),
        (Section::Chord, 1e-5),
        (g(SmoothOrder::G2), 1e-4),
    ] {
        for m in 1..=3 {
            let b = square(1.0, section, knotted(m));
            let n = net(&b, run(0.0, 2.0), tol);
            let mut memo = super::SectionMemo::new();
            for s in n.spans() {
                let SpanProof::Certified { bound } = s.proof() else {
                    panic!("unproven {s:?} at multiplicity {m}");
                };
                let [lo, hi] = [s.along().min(), s.along().max()].map(|t| {
                    super::knot(
                        &b,
                        n.layout,
                        t,
                        &mut memo,
                        super::How::Certified,
                        &Stop::new(),
                    )
                    .unwrap()
                });
                let seen = super::sampled(
                    &b,
                    n.layout,
                    &lo,
                    &hi,
                    &mut memo,
                    super::How::Certified,
                    &Stop::new(),
                )
                .unwrap();
                assert!(seen <= bound, "{seen} > {bound} at {m} on {:?}", s.along());
            }
        }
    }
}

/// Truth row (`PF790`): the net's normals on the two sides of a spine's knot are one: the
/// sections turn with the spine's tangent line, which does not jump, and only how fast they
/// are run along does.
#[test]
fn the_normals_agree_on_both_sides_of_a_spines_knot() {
    for m in 1..=3 {
        let b = square(1.0, Section::Circle, knotted(m));
        let n = net(&b, run(0.0, 2.0), 1e-5);
        let at = |tau: f64, side: Approach| {
            let j = n
                .net()
                .jet::<1>([1.0, tau], [side, Approach::Above])
                .unwrap();
            let v = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
            let (du, dv) = (v(j.get(1, 0).unwrap()), v(j.get(0, 1).unwrap()));
            (du, du.cross(dv) * (1.0 / du.cross(dv).length()))
        };
        let mut jump = 0.0_f64;
        for i in 0..=8 {
            let tau = f64::from(i) / 8.0;
            let ((da, na), (db, nb)) = (at(tau, Approach::Below), at(tau, Approach::Above));
            assert!(
                na.cross(nb).length() < 1e-12 && na.dot(nb) > 0.0,
                "{na:?} {nb:?}"
            );
            jump = jump.max((da - db).length());
        }
        // the parameter's speed does jump where the spine's second derivative can: the
        // feet's rate reads how fast the station's plane turns
        assert_eq!(jump > 1e-3, m >= 2, "{jump} at multiplicity {m}");
    }
}

/// The knot the turns below are read at, and the speed there of both feet.
const TURNED: (f64, f64) = (1.0, 100.0);

/// A ruling of length 1 along `y`.
const RULING: [[f64; 4]; 2] = [[0.0, 0.0, 0.0, 1.0], [0.0, 1.0, 0.0, 1.0]];

/// The turn of [`RULING`] whose feet move by `below` and then by `above`, each an angle in the
/// plane square to it and a speed.
fn turn(below: [[f64; 2]; 2], above: [[f64; 2]; 2]) -> Turn {
    let row = |[angle, speed]: [f64; 2]| {
        let (s, c) = (fmath::sin(angle), fmath::cos(angle));
        [speed * c, 0.0, speed * s, 0.0]
    };
    Turn::of(&RULING, &below.map(row), &above.map(row)).unwrap()
}

/// Room for any bend, below and above the knot.
const ROOM: [f64; 2] = [f64::INFINITY; 2];

/// Whether the net bends over `t` at [`TURNED`]'s knot of `spine`, the spans beside it `room` long.
fn bends_at(t: &Turn, spine: &Spine, tolerance: f64, room: [f64; 2]) -> bool {
    let h = room.map(|room| t.length(tolerance, room));
    t.bends(spine, TURNED.0, tolerance, h)
}

/// Both feet turned by `angle`, no speed changed.
fn swung(angle: f64) -> Turn {
    let v = TURNED.1;
    turn([[0.0, v]; 2], [[angle, v]; 2])
}

/// A circle of radius 1 about `z`, as a spine.
fn ring() -> Curve {
    let c = frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    Curve::Circle(Circle::new(c, mm(1.0), Sense::Forward).unwrap())
}

/// Row `PF7141`: a chamfer's net bends over a knot of its spine below half a degree, and keeps
/// its edge at half a degree and past it. The tolerance is large, so nothing else decides.
#[test]
fn a_turn_of_half_a_degree_keeps_its_edge() {
    let spine = Spine::from(ring());
    for (share, bends) in [
        (0.95, true),
        (1.0 - 1e-9, true),
        (1.0, false),
        (1.0 + 1e-9, false),
    ] {
        for angle in [share * SMOOTH_ANGLE, -share * SMOOTH_ANGLE] {
            let t = swung(angle);
            assert!((t.normal - angle.abs()).abs() <= 1e-15, "{t:?}");
            assert_eq!(bends_at(&t, &spine, 8e-3, ROOM), bends, "{share}: {t:?}");
        }
    }
    // no edge is there to lose where the normal opens by no more than the tolerance
    assert!(!bends_at(&swung(7.9e-3), &spine, 8e-3, ROOM));
    // each foot's own path counts too: here both turn along the ruling, where no normal shows it
    let v = TURNED.1;
    let along = |a: f64| [v * fmath::cos(a), v * fmath::sin(a), 0.0, 0.0];
    let slid = Turn::of(&RULING, &[along(0.0); 2], &[along(1.1 * SMOOTH_ANGLE); 2]).unwrap();
    assert!(slid.normal <= 1e-15 && !slid.small, "{slid:?}");
}

/// Row `PF7141`: the angle a ruling turns by is its largest anywhere on it. Two feet keep their
/// directions, a degree and a half apart, while one goes `k` times as fast: the normals agree at
/// both ends and part between them. Against a scan of the ruling; the edge is kept where the
/// peak is past half a degree though both ends turn by nothing.
#[test]
fn a_turn_is_read_at_its_peak_inside_the_ruling() {
    let v = TURNED.1;
    let spine = Spine::from(ring());
    let apart = 3.0 * SMOOTH_ANGLE;
    let mut seen = [0; 2];
    for k in [1.5, 2.0, 3.0, 4.1, 5.0, 9.0] {
        let t = turn([[0.0, v], [apart, v]], [[0.0, v], [apart, k * v]]);
        let normal = |share: f64, k: f64| {
            let (x, y) = (1.0 - share, share * k);
            fmath::atan2(y * fmath::sin(apart), x + y * fmath::cos(apart))
        };
        let at = |share: f64| (normal(share, k) - normal(share, 1.0)).abs();
        let most = (0..=20_000)
            .map(|i| at(f64::from(i) / 20_000.0))
            .fold(0.0, f64::max);
        assert!(
            t.normal >= most - 1e-15 && t.normal <= most * (1.0 + 1e-6),
            "{k}: {t:?} {most}"
        );
        assert!(at(0.0) <= 1e-15 && at(1.0) <= 1e-15);
        if most >= SMOOTH_ANGLE {
            assert!(!bends_at(&t, &spine, 8e-3, ROOM), "{k}: {t:?}");
        }
        seen[usize::from(most >= SMOOTH_ANGLE)] += 1;
    }
    assert!(seen[0] > 0 && seen[1] > 0, "{seen:?}");
}

/// Rows `PF7141` and `PF8973`: a kink between evenly spaced stations is not missed. The two sides
/// of a bilinear pair `(-0.05 u, (v - a) u, v)` with `a` 0.125 and 0.126: at the ruling's quarters
/// the normals part by less than a third of the limit, at `v = 0.1255` by 1.146 degrees, over
/// twice it. With `a` 0.125 and 0.1253 the peak is 0.34 degrees, and the net bends.
#[test]
fn a_kink_between_the_stations_of_a_ruling_keeps_its_edge() {
    let ruling = [[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0]];
    let spine = Spine::from(ring());
    let side = |a: f64| [0.0, 1.0].map(|v| [-0.05, v - a, 0.0, 0.0]);
    let parted = |a: f64, v: f64| {
        let [x, y] = [0.125, a].map(|a| v - a);
        fmath::atan2(0.05 * (y - x).abs(), 0.05 * 0.05 + x * y)
    };
    for (a, bends) in [(0.126, false), (0.1253, true)] {
        let t = Turn::of(&ruling, &side(0.125), &side(a)).unwrap();
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            assert!(parted(a, v) < SMOOTH_ANGLE / 3.0, "{a} {v}");
        }
        let most = parted(a, 0.5 * (0.125 + a));
        assert!((t.normal - most).abs() <= 1e-12, "{a}: {t:?} {most}");
        assert_eq!(bends_at(&t, &spine, 4e-3, ROOM), bends, "{a}: {t:?}");
    }
}

/// Row `PF7141`: the limit on the turn is proved, not read at one computed peak. Two sides whose
/// normals are `1e-8` long beside derivatives of order one, parted by 0.51566 degrees halfway
/// between `a` and `b`: the dot there is `1e-16` left of terms of order one, so the computed peak
/// is 0.464 degrees read from one end of the ruling and 0.5125 from the other. The edge is kept
/// from either end; with room for the rounding (`1e-5`, the same angle) it is as well, and at
/// half of that angle the net bends.
#[test]
fn a_turn_lost_in_rounding_keeps_its_edge_from_either_end() {
    let ruling = [[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0]];
    let spine = Spine::from(ring());
    let swap = |[x, y]: [[f64; 4]; 2]| [y, x];
    for (thin, apart, bends) in [
        (1e-8, 9e-11, false),
        (1e-5, 9e-8, false),
        (1e-5, 4.5e-8, true),
    ] {
        let side = |a: f64| [0.0, 1.0].map(|v| [-thin, v - a, 0.0, 0.0]);
        let (below, above) = (side(0.875), side(0.875 + apart));
        let peak = 2.0 * fmath::atan2(apart, 2.0 * thin);
        assert_eq!(peak < SMOOTH_ANGLE, bends, "{peak}");
        for t in [
            Turn::of(&ruling, &below, &above),
            Turn::of(&swap(ruling), &swap(below), &swap(above)),
        ] {
            let t = t.unwrap();
            assert_eq!(t.small, bends, "{t:?}");
            assert!(bends || !bends_at(&t, &spine, 4e-3, ROOM), "{t:?}");
        }
    }
}

/// Row `PF7141`: the bend needs room along the spine. A cut beside the knot, on either side,
/// leaves the bend that much less length, so it is tighter in proportion: the edge stays from
/// where the bend would be tighter than the spine's own radius of 1, and a cut farther than the
/// bend is long changes nothing.
#[test]
fn a_bend_needs_room_beside_its_knot() {
    let (spine, tolerance) = (Spine::from(ring()), 8e-3);
    let turn = swung(0.95 * SMOOTH_ANGLE);
    let reach = REACH * tolerance / turn.moved;
    let of = |room: [f64; 2]| turn.radius(room.map(|r| turn.length(tolerance, r)));
    // the bend with room to spare, against the radius of 1 it may not go under
    let free = of(ROOM);
    assert!(free > 100.0, "{free}");
    for (lengths, bends) in [
        (0.1 / free, false),
        (0.99 / free, false),
        (1.01 / free, true),
        (1.0, true),
        (3.0, true),
    ] {
        for room in [
            [lengths * reach, f64::INFINITY],
            [f64::INFINITY, lengths * reach],
        ] {
            let want = free * lengths.min(1.0);
            assert!((of(room) - want).abs() <= 1e-9 * want, "{room:?}");
            assert_eq!(bends_at(&turn, &spine, tolerance, room), bends, "{room:?}");
        }
    }
    // a held station 0.0005 past the knot, the next cuts 1 away: a radius of 0.125 beside a
    // ruling 1 wide
    let near = turn_of_unit_feet();
    assert!(!bends_at(&near, &spine, 5e-6, [1.0, 0.0005]), "{near:?}");
    let radius = near.radius([1.0, 0.0005].map(|r| near.length(5e-6, r)));
    assert!((radius - 0.125).abs() <= 1e-3, "{radius}");
}

/// Both feet of [`RULING`] at speed 1, turned by a milliradian.
fn turn_of_unit_feet() -> Turn {
    turn([[0.0, 1.0]; 2], [[0.001, 1.0]; 2])
}

/// A plan curve that bends to a radius of 10 up to `t = 1` and runs on straight along `x`, its
/// cubic pieces each a unit of `t`, 3 long.
fn cove_line() -> Vec<[f64; 2]> {
    let (a, r) = (0.3_f64, 10.0);
    let k = 4.0 / 3.0 * fmath::sin(0.25 * a) / fmath::cos(0.25 * a) * r;
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    vec![
        [-r * s, r - r * c],
        [-r * s + k * c, r - r * c - k * s],
        [-k, 0.0],
        [0.0, 0.0],
        [1.0, 0.0],
        [2.0, 0.0],
        [3.0, 0.0],
    ]
}

/// The twist of a [`cove`]'s floor, `z = TWIST x y`.
const TWIST: f64 = 0.12;

/// The product of two cubics by their Bernstein coefficients, of degree 6.
fn product(a: [f64; 4], b: [f64; 4]) -> [f64; 7] {
    let (three, six) = ([1.0, 3.0, 3.0, 1.0], [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0]);
    let mut out = [0.0; 7];
    for i in 0..4 {
        for j in 0..4 {
            out[i + j] += three[i] * a[i] * three[j] * b[j] / six[i + j];
        }
    }
    out
}

/// The chamfer of `d` held from the edge where an upright wall over [`cove_line`] meets a floor
/// that twists about the straight stretch of the edge: the two feet run in directions a little
/// apart, and their speeds are in another ratio on the bent stretch than on the straight one, so
/// the chamfer's normal turns at the knot between them.
fn cove(d: f64) -> Blend {
    let cubic = || KnotVector::new(3, [vec![0.0; 4], vec![1.0; 3], vec![2.0; 4]].concat()).unwrap();
    let line = cove_line();
    // the edge on the floor, exactly: a cubic in plan, of degree 6 in height
    let mut on_edge = Vec::new();
    for from in [0, 3] {
        let of = |k: usize| core::array::from_fn(|i| line[from + i][k]);
        let (x, y, one) = (of(0), of(1), [1.0; 4]);
        let (px, py, pz) = (product(x, one), product(y, one), product(x, y));
        let skip = usize::from(from > 0);
        on_edge.extend((skip..7).map(|i| [px[i], py[i], TWIST * pz[i]]));
    }
    let sixth = KnotVector::new(6, [vec![0.0; 7], vec![1.0; 6], vec![2.0; 7]].concat()).unwrap();
    let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(sixth, on_edge, None).unwrap()));
    // each foot is sought from its distance off the edge: the floor's on the side the wall's
    // normal shows to, the wall's above the floor
    let off = line.iter().map(|&[x, y]| [x, y - d]).collect();
    let on_floor = Curve2::Nurbs(Arc::new(NurbsCurve::new(cubic(), off, None).unwrap()));
    let on_wall = Curve2::Line(Line2::new(Point2::new(0.0, d), Vec2::new(1.0, 0.0)).unwrap());
    let straight = || KnotVector::new(1, vec![-5.0, -5.0, 5.0, 5.0]).unwrap();
    let points = (line.iter())
        .flat_map(|&[x, y]| [[x, y, -5.0], [x, y, 5.0]])
        .collect();
    let net = Net::new(7, 2, points).unwrap();
    let wall = NurbsSurface::new(cubic(), straight(), net, None).unwrap();
    let points = [-5.0, 5.0]
        .into_iter()
        .flat_map(|x| [-5.0, 5.0].map(|y| [x, y, TWIST * x * y]))
        .collect();
    let net = Net::new(2, 2, points).unwrap();
    let floor = NurbsSurface::new(straight(), straight(), net, None).unwrap();
    let support = |s, rail| Support::new(Arc::new(Surface::Nurbs(Arc::new(s))), Side::Front, rail);
    Blend::new(
        [support(floor, on_floor), support(wall, on_wall)],
        edge,
        Size::Chords([mm(d); 2]),
        Section::Chord,
    )
    .unwrap()
}

/// A chamfer of 0.2 along the edge of an upright plane and a floor that leaves its level `z = 0` by
/// `c x^4` from `x = 0`, or by `c (1 - x)^4` from `x = 1`: its line on the floor is `(x, -0.2, c x^4)`.
fn off_level(c: f64, from_one: bool) -> Blend {
    let heights = if from_one {
        [c, 0.0, 0.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 0.0, 0.0, c]
    };
    let places = || (0..5_u32).map(|i| f64::from(i) / 4.0).zip(heights);
    let quartic = || KnotVector::new(4, [vec![0.0; 5], vec![1.0; 5]].concat()).unwrap();
    let straight = || KnotVector::new(1, vec![-5.0, -5.0, 5.0, 5.0]).unwrap();
    let along = places().map(|(x, z)| [x, 0.0, z]).collect();
    let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(quartic(), along, None).unwrap()));
    let floor = places()
        .flat_map(|(x, z)| [[x, -5.0, z], [x, 5.0, z]])
        .collect();
    let floor = Net::new(5, 2, floor).unwrap();
    let floor = NurbsSurface::new(quartic(), straight(), floor, None).unwrap();
    let wall = [-5.0, 5.0]
        .into_iter()
        .flat_map(|x| [-5.0, 5.0].map(|z| [x, 0.0, z]))
        .collect();
    let wall = Net::new(2, 2, wall).unwrap();
    let wall = NurbsSurface::new(straight(), straight(), wall, None).unwrap();
    let d = 0.2;
    let support = |s, v| {
        let rail = Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).unwrap();
        let s = Arc::new(Surface::Nurbs(Arc::new(s)));
        Support::new(s, Side::Front, Curve2::Line(rail))
    };
    Blend::new(
        [support(floor, -d), support(wall, d)],
        edge,
        Size::Chords([mm(d); 2]),
        Section::Chord,
    )
    .unwrap()
}

/// Row PF13965: one cubic over the whole run is 3.1e-6 off such a line, within the tolerance, and goes
/// 1.9e-6 to the other side of the level at a third of it. The spans at the level end are halved until
/// what is left is rounding, `5e-5 h^4 / 27` under `16 eps` of the largest coordinate, 0.2 at the one end
/// and 1 at the other: to 1/256 of the run at both, the others not at
/// all, whichever end is level and whichever way the floor leaves it.
#[test]
fn a_sampled_line_stays_on_its_side_of_the_level_it_leaves() {
    for (c, from_one) in [(-5e-5, false), (5e-5, false), (-5e-5, true), (5e-5, true)] {
        let b = off_level(c, from_one);
        let build = |budget: &mut Budget, stop: &Stop| {
            let (along, how) = (run(0.0, 1.0), super::How::Sampled);
            b.nurbs(along, &[], 1e-5, NetFit::Exact, budget, stop, how, true)
        };
        let (mut free, stop) = (Budget::unlimited(), Stop::new());
        let n = build(&mut free, &stop).unwrap();
        let what = format!("{c} {from_one}");
        let mut long: Vec<f64> = n.spans().iter().map(|s| s.along().length()).collect();
        if from_one {
            long.reverse();
        }
        let halved = [256.0, 256.0, 128.0, 64.0, 32.0, 16.0, 8.0, 4.0, 2.0];
        assert_eq!(long, halved.map(|h| 1.0 / h), "{what}");
        for i in 0..=4096 {
            let u = f64::from(i) / 4096.0;
            for v in [0.0, 1.0] {
                let [_, y, z] = n.net().point([u, v], [Approach::Below; 2]).unwrap();
                if y < -0.1 {
                    assert!(z * c.signum() >= -1e-15, "{what}: {z} at {u}");
                }
            }
        }
        // what it used is enough and one less is not, and a stop comes out as itself
        let used = free.used();
        assert!(build(&mut Budget::new(used), &stop).is_ok(), "{what}");
        for short in [used - 1, used / 2, 1] {
            let got = build(&mut Budget::new(short), &stop);
            assert!(
                matches!(got, Err(NetError::Exhausted(_))),
                "{what}, {short}"
            );
        }
        let stopped = Stop::new();
        stopped.set();
        let got = build(&mut Budget::unlimited(), &stopped);
        assert!(matches!(got, Err(NetError::Stopped)), "{what}");
    }
}

/// How the net of a [`cove`] stands at its knot: the largest angle its normals part by there, and
/// the largest curvature across its ruling on either side, both over nine points of the ruling.
fn at_the_knot(n: &BlendNet) -> (f64, f64) {
    let (mut parted, mut bend) = (0.0_f64, 0.0_f64);
    for i in 0..=8 {
        let tau = f64::from(i) / 8.0;
        let normals = [Approach::Below, Approach::Above].map(|side| {
            let j = (n.net())
                .jet::<2>([1.0, tau], [side, Approach::Above])
                .unwrap();
            let v = |a, b| Vec3::from_array(j.get(a, b).unwrap());
            let along = v(0, 1).normalized().unwrap().as_vec();
            let m = v(1, 0).cross(along);
            let l = m.length();
            bend = bend.max(v(2, 0).dot(m).abs() / (l * l * l));
            m * (1.0 / l)
        });
        parted = parted.max(normals[0].cross(normals[1]).length());
    }
    (parted, bend)
}

/// Row `PF7141`: what the net stores beside a bent knot is the bend the rule allowed. On a chamfer
/// of 0.2 over the end of a cove of radius 10, by both sampled fits: one normal at the knot, and
/// the face bends there to no less than the cove's radius beyond what the cove itself bends to.
/// A station held 0.0005 past the knot leaves no room, so the crease stays; and a net edited over
/// another run has one normal at the knot or the whole crease, never a part of it.
#[test]
fn a_bend_stands_on_the_spans_the_net_stores() {
    let (b, tolerance) = (cove(0.2), 5e-6);
    let whole = run(0.0, 2.0);
    for how in [super::How::Sampled, super::How::Deferred] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut build = |along: Extent1d, stations: &[f64]| {
            b.nurbs(
                along,
                stations,
                tolerance,
                NetFit::Exact,
                &mut budget,
                &stop,
                how,
                false,
            )
            .unwrap()
        };
        let free = build(whole, &[]);
        let (parted, bend) = at_the_knot(&free);
        assert!(parted <= 1e-9, "{how:?}: {parted}");
        assert!(bend <= 1.0 / 9.7 + 1.0 / 10.0, "{how:?}: {bend}");
        assert!(!free.is_over_tolerance(), "{how:?}");
        let held = build(whole, &[1.0005]);
        let (crease, bend) = at_the_knot(&held);
        // by the feet solved from the curve, the two surfaces and the distance alone, differenced
        assert!((crease / 8.400e-5 - 1.0).abs() <= 1e-2, "{how:?}: {crease}");
        assert!(bend <= 1.0 / 9.7, "{how:?}: {bend}");
        // where the bend ends above the knot
        let ends = free.spans().iter().map(|s| s.along().max());
        let end = ends.filter(|&t| t > 1.0).fold(f64::INFINITY, f64::min);
        assert!(end < 1.1, "{how:?}: {end}");
        let half = build(run(0.0, 1.0), &[]);
        for (from, along, bent) in [
            (&free, run(0.5, 1.5), true),
            (&free, run(0.0, end), true),
            (&free, run(0.0, 1.0 + 0.1 * (end - 1.0)), false),
            (&half, whole, true),
        ] {
            let n = from.edited(along, &mut Budget::unlimited(), &stop).unwrap();
            let (parted, _) = at_the_knot(&n);
            if bent {
                assert!(parted <= 1e-9, "{how:?} {along:?}: {parted}");
            } else {
                assert!(
                    (parted - crease).abs() <= 1e-3 * crease,
                    "{how:?} {along:?}: {parted} {crease}"
                );
            }
        }
    }
}

/// Row `PF7141`: a blend told to keep the creases of its spine ([`Blend::keeping_creases`]) has the whole one
/// at the knot, in its net and in every edit of it. So has the net alone, once stored: read back,
/// the blend no longer says it was told, and an edit still leaves the crease. New ground bends.
#[test]
fn a_crease_a_net_stores_stays_one() {
    let (tolerance, whole, stop) = (5e-6, run(0.0, 2.0), Stop::new());
    for how in [super::How::Sampled, super::How::Deferred] {
        let build = |b: &Blend, along: Extent1d| {
            let mut budget = Budget::unlimited();
            b.nurbs(
                along,
                &[],
                tolerance,
                NetFit::Exact,
                &mut budget,
                &stop,
                how,
                false,
            )
            .unwrap()
        };
        let edited = |n: &BlendNet, along: Extent1d| {
            n.edited(along, &mut Budget::unlimited(), &stop).unwrap()
        };
        let creased = |n: &BlendNet, what: &str| {
            let (parted, _) = at_the_knot(n);
            // as in `a_bend_stands_on_the_spans_the_net_stores`
            assert!(
                (parted / 8.400e-5 - 1.0).abs() <= 1e-2,
                "{how:?} {what}: {parted}"
            );
        };
        let told = build(&cove(0.2).keeping_creases(), whole);
        creased(&told, "told");
        assert_eq!(told.blend(), &cove(0.2));
        // as read back from a record
        let mut stored = told.clone();
        stored.blend = cove(0.2);
        assert!(told.blend().keeps_creases() && !stored.blend().keeps_creases());
        for n in [&told, &stored] {
            creased(&edited(n, run(0.5, 1.5)), "less");
            creased(&edited(&edited(n, run(0.5, 1.5)), whole), "less and more");
            creased(&edited(n, run(0.0, 1.001)), "cut close");
        }
        let half = build(&cove(0.2).keeping_creases(), run(0.0, 1.0));
        creased(&edited(&half, whole), "told, new ground");
        let mut half = half;
        half.blend = cove(0.2);
        let (parted, _) = at_the_knot(&edited(&half, whole));
        assert!(parted <= 1e-9, "{how:?}: {parted}");
    }
}

/// Row `PF7141`: the same edge is kept or lost however the chain is run: end for end, and with
/// the two faces changed over.
#[test]
fn a_turn_reads_the_same_from_every_side() {
    let v = TURNED.1;
    let row = |[x, y, z]: [f64; 3]| [x * v, y * v, z * v, 0.0];
    let below = [[1.0, 0.001, 0.0], [1.01, 0.0, 0.002]].map(row);
    let above = [[1.002, 0.001, 0.003], [1.0, 0.0, 0.001]].map(row);
    let back = |x: [[f64; 4]; 2]| x.map(|r| r.map(|c| -c));
    let over = |[a, b]: [[f64; 4]; 2]| [b, a];
    let first = Turn::of(&RULING, &below, &above).unwrap();
    for other in [
        Turn::of(&RULING, &back(above), &back(below)).unwrap(),
        Turn::of(&over(RULING), &over(below), &over(above)).unwrap(),
    ] {
        for (x, y) in [
            (first.wide, other.wide),
            (first.normal, other.normal),
            (first.moved, other.moved),
            (first.radius([1.0; 2]), other.radius([1.0; 2])),
        ] {
            assert!((x - y).abs() <= 1e-12 * v, "{first:?} {other:?}");
        }
    }
}

/// Row `PF7141`: the radius the rule reads is the one its spans bend to. A straight stretch before
/// the knot and one after it, each a cubic of the length the rule gives it: at every point of the
/// ruling the path bends to no less than that radius, and leaves its line by no more than 0.95 of
/// half the tolerance. The radius is the less the more the feet's speeds differ, up to a fifth here.
#[test]
fn a_bend_built_is_no_tighter_than_the_one_allowed() {
    let v = TURNED.1;
    let tolerance = 5e-6;
    for speeds in [[1.0, 1.006], [1.0, 1.05], [1.2, 0.9]] {
        for angle in [0.0, 1e-4, 4e-3] {
            // the feet's directions a little apart, as a chamfer's normal turns only then
            let was = [
                [[0.0, 1.0], [0.3, 1.0]],
                [[angle, speeds[0]], [0.3 + angle, speeds[1]]],
            ]
            .map(|side| side.map(|[a, s]| [a, s * v]));
            let t = turn(was[0], was[1]);
            let h = t.length(tolerance, f64::INFINITY);
            let radius = t.radius([h; 2]);
            let mut tightest = f64::INFINITY;
            for (was, now) in was.into_iter().zip(t.now) {
                let was = was.map(|[a, s]| Vec3::new(fmath::cos(a) * s, 0.0, fmath::sin(a) * s));
                for i in 0..=20 {
                    let share = f64::from(i) / 20.0;
                    let mix = |x: [Vec3; 2]| x[0] * (1.0 - share) + x[1] * share;
                    let (line, end) = (mix(was), mix(now));
                    let d = end - line;
                    let off = 4.0 / 27.0 * h * d.length();
                    assert!(off <= 0.95 * 0.5 * tolerance * (1.0 + 1e-12), "{off}");
                    // the cubic's second derivative at the knot, across its path
                    let second = d * (4.0 / h);
                    let along = end * (1.0 / end.length());
                    let across = (second - along * along.dot(second)).length();
                    tightest = tightest.min(end.dot(end) / across);
                }
            }
            assert!(
                radius <= tightest * (1.0 + 1e-12) && radius >= 0.8 * tightest,
                "{speeds:?} {angle}: {radius} for {tightest}"
            );
        }
    }
}

/// A wall that is a parabola along `x` on each side of its knot line `x = 1/2`, bent up
/// before it and down after it.
fn bent_wall() -> NurbsSurface<3> {
    let points = [(0.0, 0.02), (0.25, 0.0), (0.75, 0.0), (1.0, -0.05)]
        .into_iter()
        .flat_map(|(x, z)| [-1.0, 2.0].map(|y| [x, y, z]))
        .collect();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap()
}

/// A ball of `r` on [`bent_wall`] and against the upright plane square to `n`, its centre at
/// `(1/2, r, r)`, over the wall's knot line, at 0 of its spine along `way`.
fn over_the_bend(wall: NurbsSurface<3>, r: f64, n: Vec3, way: Vec3) -> Blend {
    let line = Line::new(Point3::new(0.5, r, r), way).unwrap();
    over_the_bend_along(Curve::Line(line), wall, r, n, way)
}

/// [`over_the_bend`] along a `spine` that runs as its line does.
fn over_the_bend_along(spine: Curve, wall: NurbsSurface<3>, r: f64, n: Vec3, way: Vec3) -> Blend {
    let c = Point3::new(0.5, r, r);
    let foot = Line2::new(
        Point2::new(0.5, (1.0 + r) / 3.0),
        Vec2::new(way.x, way.y / 3.0),
    );
    let plane = Plane::new(Frame::new(c - n * r, n, way).unwrap());
    Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Front,
                Curve2::Line(foot.unwrap()),
            ),
            Support::new(Arc::new(Surface::Plane(plane)), Side::Front, edge_rail()),
        ],
        spine,
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap()
}

const TURN: f64 = 1.0 - 0.998 * (1.0 - scx_curve::COSINE_TOL);

/// Row PF9437: a rail that turns where its foot crosses a line of its wall is found wherever the
/// line lies against the places the run is read at: on one, a rounding off it, or well clear.
/// Square to the line it does not turn.
#[test]
fn a_rails_corner_is_found_on_a_place_read_and_beside_it() {
    let (n, way) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(0.8, -0.6, 0.0));
    let square = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    for r in [0.1, 0.3, 0.6] {
        let turned = over_the_bend(bent_wall(), r, n, way);
        let level = over_the_bend(bent_wall(), r, square.0, square.1);
        for s in [0.0, 1e-10, 1e-6, 1e-4] {
            let corners = |b: &Blend| {
                let over = [-0.25 + s, 0.25 + s];
                b.rail_corners(over, TURN, 5e-6, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
            };
            let at = corners(&turned);
            assert_eq!(at.len(), 1, "r {r} s {s}: {at:?}");
            assert!(at[0].abs() < 1e-14, "r {r} s {s}: {at:?}");
            assert_eq!(corners(&level), [], "r {r} s {s}");
        }
    }
}

/// Row PF9437: many lines passed between two of the places read are listed once, so the work grows
/// with their number, and it ends at the budget and at the caller's stop.
#[test]
fn a_cluster_of_lines_is_read_in_proportion_to_its_number() {
    // `m` knots within 1e-3 about the middle, less than an eighth of a part of the run
    let wall = |m: usize| {
        let mut knots = vec![0.0; 3];
        knots.extend((0..m).map(|i| 0.5 + 1e-3 * ((i as f64 + 0.5) / m as f64 - 0.5)));
        knots.extend([1.0; 3]);
        let greville = |i: usize| 0.5 * (knots[i + 1] + knots[i + 2]);
        let points = (0..m + 3)
            .flat_map(|i| {
                let x = greville(i);
                [-1.0, 2.0].map(|y| [x, y, -0.2 * (x - 0.5) * (x - 0.5)])
            })
            .collect();
        let ku = KnotVector::new(2, knots.clone()).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(ku, kv, Net::new(m + 3, 2, points).unwrap(), None).unwrap()
    };
    let (n, way) = (Vec3::new(0.6, 0.8, 0.0), Vec3::new(0.8, -0.6, 0.0));
    let read = |m: usize, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let found = over_the_bend(wall(m), 0.3, n, way).rail_corners(
            // the cluster in the middle of a part
            [-0.246_093_75, 0.253_906_25],
            TURN,
            5e-6,
            &mut budget,
            stop,
        );
        (found, budget.used())
    };
    let work = |m: usize| {
        let (found, used) = read(m, u64::MAX, &Stop::new());
        assert!(found.is_ok(), "{m}: {found:?}");
        used
    };
    let (few, many) = (work(100), work(800));
    assert!(few > 100 && many < 9 * few, "{few} {many}");
    let (found, used) = read(800, many / 2, &Stop::new());
    assert!(matches!(found, Err(Halted::Exhausted(_))), "{found:?}");
    assert!(used <= many / 2 + 100, "{used}");
    let stop = Stop::new();
    stop.set();
    let (found, used) = read(800, u64::MAX, &stop);
    assert_eq!(found, Err(Halted::Stopped));
    assert!(used < 100, "{used}");
}

/// Row PF9437: a spine of many knots on a short polygon, whose unit and end speed are each a walk of
/// all its legs. The legs are read once however many knots are compared, the budget and the caller's
/// stop end the walk as it goes, and what is read stays in proportion to what is charged.
#[test]
fn a_dense_spine_is_walked_once_and_stopped_on_the_way() {
    use super::super::walk::seen;

    let dense = |n: usize| {
        let t = |i: usize| 0.008 * i as f64 / n as f64;
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(t));
        knots.push(t(n));
        let points = (0..=n).map(|i| [0.5 + t(i), 0.1, 0.1]).collect();
        let spine = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let (n, way) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        over_the_bend_along(Curve::Nurbs(Arc::new(spine)), bent_wall(), 0.1, n, way)
    };
    let read = |b: &Blend, limit: u64, stop: Option<(usize, Arc<Stop>)>| {
        let mut budget = Budget::new(limit);
        let flag = stop.as_ref().map_or_else(Arc::default, |s| s.1.clone());
        let (found, seen) = seen::within(stop, || {
            b.rail_corners([0.0, 0.008], TURN, 5e-6, &mut budget, &flag)
        });
        (found, budget.used(), seen)
    };
    for n in [256, 1024, 4096] {
        let b = dense(n);
        // every knot is a corner tried: the legs are read once and the inner knots once
        if n <= 1024 {
            let (found, used, seen) = read(&b, u64::MAX, None);
            assert_eq!(found, Ok(vec![]), "{n}");
            assert!(seen < 2 * n + 64, "{n}: {seen} read for {used}");
        }
        // the budget runs out: past both walks, and within the first
        for limit in [700, 80] {
            let (found, used, seen) = read(&b, limit, None);
            let out = matches!(found, Err(Halted::Exhausted(_)));
            assert!(out || (n == 256 && limit == 80), "{n} {limit}: {found:?}");
            assert!(used <= limit + 16, "{n} {limit}: {used}");
            assert!(seen <= 64 * used as usize, "{n} {limit}: {seen} for {used}");
        }
    }
    // stopped at a leg, and at a knot
    let b = dense(4096);
    for at in [1000, 5000] {
        let (found, _, seen) = read(&b, u64::MAX, Some((at, Arc::new(Stop::new()))));
        assert_eq!(found, Err(Halted::Stopped), "{at}");
        assert!((at..at + 64).contains(&seen), "{at}: {seen}");
    }
    // the lengths read at once are those read each time
    let (spine, free) = (b.spine(), |_| Ok::<_, core::convert::Infallible>(()));
    let Ok(scales) = spine.scales(free);
    assert_eq!(scales.unit.to_bits(), spine.unit().to_bits());
    assert_eq!(scales.even_end_run, spine.even_end_run());
}

/// Row PF2589: a rail that crosses a support's knot line and crosses it back (a foot that
/// dips into a cluster of knots and out again) puts the run on the far side between the two
/// joints and on the near side again past the second. Each region's support is cut to the
/// side the nearest joint on the line names; the farther joint used to cut the last region to
/// the middle's side first, after which the near side's cut found the support wholly on the
/// other side and the net was refused.
#[test]
fn a_line_crossed_and_crossed_back_cuts_each_region_to_its_own_side() {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(bent_wall()))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(Surface::Plane(Plane::new(f))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 0.1, 0.1), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(0.1)),
        Section::Circle,
    )
    .unwrap();
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.5,
    };
    let i = |a: f64, b: f64| Ivl { lo: a, hi: b };
    // down across the line at 0.3 (the stations before it above the line), back up at 0.7
    let down = NetJoint::new(0.3, line, false, i(0.29, 0.31), [i(0.0, 1.0); 4]).unwrap();
    let up = NetJoint::new(0.7, line, true, i(0.69, 0.71), [i(0.0, 1.0); 4]).unwrap();
    let at = super::JointsAt::of(run(0.0, 1.0), &[down, up])
        .unwrap()
        .unwrap();
    let regions = at.regions(&b, run(0.0, 1.0), None).unwrap();
    let domains: Vec<[f64; 2]> = regions
        .iter()
        .map(|(r, _)| {
            let Surface::Nurbs(n) = r.supports()[0].surface() else {
                panic!("{r:?}");
            };
            let d = n.knot_vector(ParamAxis::U).domain();
            [d.min(), d.max()]
        })
        .collect();
    assert_eq!(domains, [[0.5, 1.0], [0.0, 0.5], [0.5, 1.0]]);

    // of a line crossed `n` times each region is cut for the crossing beside it alone, two at most,
    // so the work grows with their number; it is paid before the first
    let used = [7_u32, 31].map(|n| {
        let at = |i: u32| f64::from(i) / f64::from(n + 1);
        let joints: Vec<NetJoint> = (1..=n)
            .map(|k| {
                let ts = i(at(k) - 1e-3, at(k) + 1e-3);
                NetJoint::new(at(k), line, k % 2 == 0, ts, [i(0.0, 1.0); 4]).unwrap()
            })
            .collect();
        let at = super::JointsAt::of(run(0.0, 1.0), &joints)
            .unwrap()
            .unwrap();
        let (go, mut budget) = (Stop::new(), Budget::unlimited());
        let mut spend = super::Spend::reading(&mut budget, &go);
        let regions = at.regions(&b, run(0.0, 1.0), Some(&mut spend)).unwrap();
        assert_eq!(regions.len(), joints.len() + 1);
        for (k, (r, _)) in regions.iter().enumerate() {
            let Surface::Nurbs(n) = r.supports()[0].surface() else {
                panic!("{r:?}");
            };
            let low = n.knot_vector(ParamAxis::U).domain().min();
            assert_eq!(low, if k % 2 == 0 { 0.5 } else { 0.0 }, "{k}");
        }
        let none = &mut Budget::new(0);
        let ended = at.regions(
            &b,
            run(0.0, 1.0),
            Some(&mut super::Spend::reading(none, &go)),
        );
        assert!(matches!(ended, Err(NetError::Exhausted(_))));
        budget.used()
    });
    // one for each region, and in each a cut of the wall's 8 points with two more, in all but the
    // first and the last also the look at the other crossing, 3, whose side is cut already
    let of = |n: u64| (n + 1) * (1 + 8 + 2) + (n - 1) * 3;
    assert_eq!(used, [of(7), of(31)]);
}

/// [`bent_wall`] with `n` equal spans across, the same surface.
fn bent_wall_across(n: u32) -> NurbsSurface<3> {
    let points = [(0.0, 0.02), (0.25, 0.0), (0.75, 0.0), (1.0, -0.05)]
        .into_iter()
        .flat_map(|(x, z)| (0..=n).map(move |j| [x, 3.0 * f64::from(j) / f64::from(n) - 1.0, z]))
        .collect();
    let inner = (0..=n).map(|j| f64::from(j) / f64::from(n));
    let kv = [0.0].into_iter().chain(inner).chain([1.0]).collect();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(4, n as usize + 1, points).unwrap();
    NurbsSurface::new(ku, KnotVector::new(1, kv).unwrap(), net, None).unwrap()
}

/// A ball of 0.1 along x in the corner of `wall` and the upright plane `y = 0`, of `size`.
fn in_the_corner(wall: NurbsSurface<3>, size: Size) -> Blend {
    let (y, x) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let floor = Plane::new(Frame::new(Point3::ORIGIN, y, x).unwrap());
    Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(Arc::new(Surface::Plane(floor)), Side::Front, edge_rail()),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 0.1, 0.1), x).unwrap()),
        size,
        Section::Circle,
    )
    .unwrap()
}

/// `n` read back: what comes, the units it took and how often it asked; `stop` set at an asking.
fn read_back(
    n: &BlendNet,
    limit: u64,
    stop_at: Option<usize>,
) -> (Result<BlendNet, NetError>, u64, usize) {
    let (stop, mut budget) = (Arc::new(Stop::new()), Budget::new(limit));
    let at = stop_at.map(|at| (at, stop.clone()));
    let (back, asked) = crate::blend::seen::within(at, || {
        BlendNet::from_parts_within(parts(n), &mut budget, &stop)
    });
    (back, budget.used(), asked)
}

/// A joint's proof and each region beside it cut the whole wall: the cuts are paid by the wall's
/// points, so a wall four times as fine across takes more by just those. The one cut of a proof
/// makes both its pieces.
#[test]
fn a_joint_is_paid_by_the_size_of_the_wall_it_cuts() {
    let taken = [16_u32, 64].map(|n| {
        let b = in_the_corner(bent_wall_across(n), Size::Constant(mm(0.1)));
        let made = crossed(&b, 1e-7).0;
        let (back, used, asked) = read_back(&made, u64::MAX, None);
        assert_eq!(back.unwrap(), stored(&made).unwrap(), "{n}");
        assert!(read_back(&made, used, None).0.is_ok());
        for limit in [0, used / 3, used / 2, used - 1] {
            let (back, ..) = read_back(&made, limit, None);
            assert!(
                matches!(back, Err(NetError::Exhausted(_))),
                "{limit} of {used}"
            );
        }
        for at in 1..=asked {
            let (back, ..) = read_back(&made, u64::MAX, Some(at));
            assert!(matches!(back, Err(NetError::Stopped)), "{at} of {asked}");
        }
        used
    });
    // the proof's cut and the two regions', each of 4 rows more by 48 points
    assert_eq!(taken[1] - taken[0], 3 * 4 * 48, "{taken:?}");
}

/// Both pieces of a long cut are those each is by itself, and the cut asks before each block of it.
#[test]
fn a_long_cut_asks_as_it_goes() {
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.5,
    };
    let b = in_the_corner(bent_wall_across(1023), Size::Constant(mm(0.1)));
    let mut asked = Vec::new();
    let pay = &mut |n| {
        asked.push(n);
        Ok::<_, ()>(())
    };
    let pieces = b.pieces_paid(line, pay).unwrap().unwrap();
    assert_eq!(
        pieces,
        [true, false].map(|below| b.piece(line, below).unwrap())
    );
    assert_eq!(asked, [2, 1024, 1024, 1024, 1024, 0]);
    for end in 0..asked.len() {
        let mut n = 0;
        let pay = &mut |_| {
            n += 1;
            if n > end { Err(end) } else { Ok(()) }
        };
        assert!(matches!(b.pieces_paid(line, pay), Err(e) if e == end));
        assert_eq!(n, end + 1);
    }
}

/// The corrected net a varying ball's proofs read is paid before it is made, its points once and each
/// again for the line it stands on, and it is the one a proof makes for itself.
#[test]
fn a_corrected_net_is_paid_before_it_is_made() {
    let size = || {
        let law = Law::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[0.1, 0.12],
            0.0,
            1.0,
        );
        Size::Law(law.unwrap())
    };
    for n in [16_u32, 64, 1024] {
        let b = || in_the_corner(bent_wall_across(n), size());
        let mut asked = Vec::new();
        let paid = b();
        let pay = &mut |n| {
            asked.push(n);
            Ok::<_, ()>(())
        };
        paid.corrected_paid(pay).unwrap();
        let (one, other) = (paid.supports()[0].corrected(), b());
        let other = other.supports()[0].corrected();
        assert!(one.is_some() && format!("{one:?}") == format!("{other:?}"));
        // the knots, the points, and 4 points on each line between two spans
        let (knots, points) = (7 + n as usize + 3, 4 * (n as usize + 1));
        assert_eq!(
            asked.iter().sum::<usize>(),
            knots + points + 4 * (n as usize - 1)
        );
        for end in (0..asked.len()).step_by(asked.len() / 20 + 1) {
            let (fresh, mut left) = (b(), end);
            let pay = &mut |_| {
                left = left.checked_sub(1).ok_or(end)?;
                Ok(())
            };
            assert_eq!(fresh.corrected_paid(pay), Err(end));
        }
        // made once
        let pay = &mut |_| Err(());
        assert_eq!(paid.corrected_paid(pay), Ok(()));
    }
}

/// Over many lines every joint cuts the whole wall, and every region cuts it once for each line:
/// both are paid by the points they read.
#[test]
fn many_joints_are_each_paid_by_the_wall() {
    for (m, across) in [(4_u32, 8_u32), (4, 32), (12, 8)] {
        let inner = (1..m).map(|i| f64::from(i) / f64::from(m));
        let ends = |x: f64| core::iter::repeat_n(x, 3);
        let knots: Vec<f64> = ends(0.0).chain(inner.clone()).chain(ends(1.0)).collect();
        // over the knots' mean places, bent by turns up and down
        let points: Vec<[f64; 3]> = (knots.windows(4).take(m as usize + 2).enumerate())
            .flat_map(|(i, w)| {
                let (x, z) = (0.5 * (w[1] + w[2]), if i % 2 == 0 { 1e-3 } else { -1e-3 });
                (0..=across).map(move |j| [x, 3.0 * f64::from(j) / f64::from(across) - 1.0, z])
            })
            .collect();
        let size = points.len() as u64;
        let kv = [0.0]
            .into_iter()
            .chain((0..=across).map(|j| f64::from(j) / f64::from(across)))
            .chain([1.0]);
        let wall = NurbsSurface::new(
            KnotVector::new(2, knots).unwrap(),
            KnotVector::new(1, kv.collect()).unwrap(),
            Net::new(m as usize + 2, across as usize + 1, points).unwrap(),
            None,
        )
        .unwrap();
        let b = in_the_corner(wall, Size::Constant(mm(0.1)));
        let joints: Vec<NetJoint> = inner
            .map(|k| {
                let line = KnotLine {
                    support: 0,
                    axis: ParamAxis::U,
                    knot: k,
                };
                let seed = [Point2::new(k, 1.1 / 3.0), Point2::new(k, -0.1)];
                b.rail_joint(line, k, seed, 1.0).unwrap().net
            })
            .collect();
        let (along, free) = (run(0.05, 0.95), &mut Budget::unlimited());
        let made = b
            .to_nurbs_across(along, &joints, &[], 1e-6, NetFit::Exact, free, &Stop::new())
            .unwrap();
        assert_eq!(made.joints().len(), m as usize - 1);
        let (back, used, asked) = read_back(&made, u64::MAX, None);
        assert_eq!(back.unwrap(), stored(&made).unwrap());
        // the proofs' cuts read the wall once each, and the first cut of each region once more
        let cuts = u64::from(m - 1) + u64::from(m);
        assert!(used > cuts * size, "{used} for {size}");
        // no region cuts more than the whole wall at each of the lines
        let most = u64::from(m - 1) * (1 + u64::from(m)) * (size + 20);
        assert!(
            used < most + 20 * made.spans().len() as u64,
            "{used}, {most}"
        );
        assert!(read_back(&made, used, None).0.is_ok());
        assert!(matches!(
            read_back(&made, used - 1, None).0,
            Err(NetError::Exhausted(_))
        ));
        for at in (1..asked).step_by(asked / 40 + 1) {
            let (back, ..) = read_back(&made, u64::MAX, Some(at));
            assert!(matches!(back, Err(NetError::Stopped)), "{at} of {asked}");
        }
    }
}

/// The net of a ball of radius 0.1 on [`bent_wall`] and a plane over 0.2 to 0.8, its foot crossing
/// the wall's line at 1/2, and that joint.
fn crossed(b: &Blend, tol: f64) -> (BlendNet, NetJoint) {
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.5,
    };
    let seed = [Point2::new(0.5, 1.1 / 3.0), Point2::new(0.5, -0.1)];
    let j = b.rail_joint(line, 0.5, seed, 1.0).unwrap().net;
    let (along, budget) = (run(0.2, 0.8), &mut Budget::unlimited());
    let n = b.to_nurbs_across(along, &[j], &[], tol, NetFit::Exact, budget, &Stop::new());
    (n.unwrap(), j)
}

/// Truth row (`PF790`): across a knot line of a support where only its second derivatives
/// jump, the spans on both sides are certified and each one's bound is at least the stored
/// net's distance from the blend. The wall is a parabola along `x` on each side of `x = 1/2`,
/// bent up before it and down after it, and the ball's foot crosses the line.
#[test]
fn a_bound_holds_on_both_sides_of_a_supports_knot_line() {
    const R: f64 = 0.1;
    let wall = bent_wall();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let spine = Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    for (section, tol) in [(Section::Circle, 1e-7), (Section::Chord, 1e-7)] {
        let b = Blend::new(
            [
                Support::new(
                    Arc::new(Surface::Nurbs(Arc::new(wall.clone()))),
                    Side::Front,
                    edge_rail(),
                ),
                Support::new(
                    Arc::new(Surface::Plane(Plane::new(f))),
                    Side::Front,
                    edge_rail(),
                ),
            ],
            Curve::Line(spine),
            Size::Constant(mm(R)),
            section,
        )
        .unwrap();
        let (n, j) = crossed(&b, tol);
        let mut memo = super::SectionMemo::new();
        let mut sides = [0; 2];
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let (lo, hi) = (s.along().min(), s.along().max());
            sides[usize::from(lo >= j.t)] += 1;
            for i in 1..16 {
                let t = lo + (hi - lo) * f64::from(i) / 16.0;
                let st = super::station::solve(&b, t).unwrap();
                let exact =
                    super::section_controls(&b, n.layout, &st.near(), Approach::Above, &mut memo)
                        .unwrap();
                for k in 0..=8 {
                    let tau = f64::from(k) / 8.0;
                    let p = super::eval_layout(n.layout, &exact, tau).unwrap();
                    let [x, y, z] = n.net().point([t, tau], [Approach::Above; 2]).unwrap();
                    let seen = (p - Vec3::new(x, y, z)).length();
                    assert!(seen <= bound, "{seen} > {bound} at {t} {tau}");
                }
            }
        }
        assert!(sides.iter().all(|&k| k > 0), "{sides:?}");
    }
}

/// Truth row: a Gⁿ net's bound is at least the sampled distance on every span, on a
/// straight spine, a turning one and a bore's rim.
#[test]
fn a_smooth_bound_is_at_least_the_sampled_distance() {
    let cases = [
        (
            square(1.0, g(SmoothOrder::G2), x_line(1.0)),
            run(0.0, 2.0),
            1e-7,
        ),
        (
            square(1.0, g(SmoothOrder::G3), bent(1.0)),
            run(0.2, 0.5),
            1e-4,
        ),
    ];
    for (b, along, tol) in cases {
        let n = net(&b, along, tol);
        let mut memo = super::SectionMemo::new();
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let [lo, hi] = [s.along().min(), s.along().max()].map(|t| {
                super::knot(
                    &b,
                    n.layout,
                    t,
                    &mut memo,
                    super::How::Certified,
                    &Stop::new(),
                )
                .unwrap()
            });
            let seen = super::sampled(
                &b,
                n.layout,
                &lo,
                &hi,
                &mut memo,
                super::How::Certified,
                &Stop::new(),
            )
            .unwrap();
            assert!(seen <= bound, "{seen} > {bound}");
        }
    }
}

/// A conic section's net is certified too.
#[test]
fn a_conic_net_is_certified() {
    let rho = super::super::Rho::new(0.6).unwrap();
    let n = net(
        &square(1.0, Section::Conic(rho), bent(1.0)),
        run(1.3, 1.8),
        1e-6,
    );
    assert!(n.bound().is_some_and(|b| b <= 1e-6), "{:?}", n.spans());
}

/// Truth row: an edit certifies only the spans it touches, keeping the rest to the bit.
#[test]
fn an_edit_recertifies_only_the_touched_spans() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let n = net(&b, run(1.2, 1.8), 1e-7);
    let spans = n.spans().len();
    let wider = n
        .edited(run(1.2, 1.9), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let fresh = net(&b, run(1.8, 1.9), 1e-7);
    assert_eq!(wider.spans().len(), spans + fresh.spans().len());
    assert_eq!(&wider.spans()[..spans], n.spans());
    assert!(wider.bound().is_some_and(|x| x <= 1e-7));
    // cutting inside one span recertifies just its kept part
    let cut = n.spans()[0].along();
    let mid = 0.5 * (cut.min() + cut.max());
    let shorter = n
        .edited(run(mid, 1.8), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!((spans..=spans + 1).contains(&shorter.spans().len()));
    assert_eq!(
        &shorter.spans()[shorter.spans().len() - (spans - 1)..],
        &n.spans()[1..]
    );
}

/// A section with no series is unproven, by name, with a small sampled distance (a Gⁿ round
/// of a fullness the series does not solve for); a spent budget names the budget.
#[test]
fn undecided_spans_are_named() {
    let section = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::MiddleRadius(mm(2.0)),
    };
    let n = net(&square(1.0, section, x_line(1.0)), run(0.0, 1.0), 1e-4);
    assert_eq!(n.undecided(), Some(Undecided::NoSeries));
    assert!(n.bound().is_none());
    for s in n.spans() {
        let SpanProof::Unproven { sampled, why } = s.proof() else {
            panic!("{s:?}");
        };
        assert_eq!(why, Undecided::NoSeries);
        assert!(sampled <= 1e-4, "{sampled}");
    }
    let b = square(1.0, Section::Circle, bent(1.0));
    let n = b
        .to_nurbs(
            run(1.2, 1.9),
            1e-9,
            NetFit::Exact,
            &mut Budget::new(1),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(n.undecided(), Some(Undecided::Budget));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        b.to_nurbs(
            run(1.2, 1.9),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &stop
        ),
        Err(NetError::Stopped)
    );
    assert_eq!(
        b.to_nurbs(
            run(1.0, 1.0),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(NetError::Refused)
    );
}

/// A net's run is its end knots: a run they differ from by the last place is refused by
/// name, either end, and a zero's sign is the knot's.
#[test]
fn a_run_off_the_nets_end_knots_is_refused() {
    let b = square(1.0, Section::Circle, x_line(1.0));
    let n = b
        .to_nurbs(
            run(0.0, 1.0),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let done: Vec<_> = n.laid().collect();
    let made = |lo: f64, hi: f64, done: &[_]| {
        super::build(
            &n.blend,
            run(lo, hi),
            n.tolerance,
            n.fit,
            n.layout,
            done,
            Vec::new(),
            n.how,
            super::FRESH,
        )
    };
    assert_eq!(made(0.0, 1.0, &done).unwrap(), n);
    let off = -1.743_152_798_421_049_5e-32;
    assert_eq!(
        made(off, 1.0, &done),
        Err(NetError::Ends {
            run: off,
            knot: 0.0
        })
    );
    assert_eq!(
        made(0.0, 1.0_f64.next_down(), &done),
        Err(NetError::Ends {
            run: 1.0_f64.next_down(),
            knot: 1.0
        })
    );
    let signed = made(-0.0, 1.0, &done).unwrap();
    assert_eq!(signed.along().min().to_bits(), 0.0_f64.to_bits());
}

fn g(order: SmoothOrder) -> Section {
    Section::Smooth {
        order,
        fullness: Fullness::EqualArea,
    }
}

/// A Gⁿ round between two planes on a straight spine is certified, in one span (its control
/// points do not move along the spine, so the Hermite interpolant is exact), and its bound is
/// at least the sampled distance (truth row).
#[test]
fn a_smooth_round_on_a_straight_spine_is_certified() {
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let b = square(1.0, g(order), x_line(1.0));
        let n = net(&b, run(0.0, 3.0), 1e-7);
        assert_eq!(n.undecided(), None, "{order:?}");
        let bound = n.bound().unwrap();
        assert!(bound <= 1e-7, "{order:?}: {bound}");
        assert_eq!(n.spans().len(), 1, "{order:?}");
    }
}

/// On a rim, whose walls are straight across it, the section held in between them is the one scx up to
/// 0.6.0 had, to the bit, and is certified in the same spans with the same bounds: an enclosure of
/// what is kept there would only be as narrow as its span.
#[test]
fn a_smooth_round_on_a_rim_is_certified_as_a_saved_one() {
    use super::super::SavedFullness;
    for (order, tol) in [(SmoothOrder::G2, 1e-5), (SmoothOrder::G4, 1e-3)] {
        for (now, saved) in [
            (Fullness::EqualArea, SavedFullness::EqualArea),
            (Fullness::Unimodal, SavedFullness::Unimodal),
        ] {
            let [now, saved] = [now, Fullness::Saved(saved)].map(|fullness| {
                let b = with_section(&rim(), Section::Smooth { order, fullness });
                (net(&b, run(0.0, core::f64::consts::TAU), tol), b)
            });
            assert_eq!(now.0.undecided(), None, "{order:?}");
            assert!(now.0.net() == saved.0.net(), "{order:?}");
            assert_eq!(now.0.spans(), saved.0.spans(), "{order:?}");
            assert!(now.1 == saved.1, "one surface");
        }
    }
}

fn lead_in(order: SmoothOrder, length: f64) -> Section {
    Section::Smooth {
        order,
        fullness: Fullness::LeadIn(super::super::LeadIn::new(length).unwrap()),
    }
}

/// A lead-in is certified as the other Gⁿ sections are, a short one with its one degree more: in
/// one span on a straight spine, and with its bound over the sampled distance on every span of a
/// turning one and of a bore's rim.
#[test]
fn a_lead_in_is_certified() {
    for (length, degree) in [(0.2, 8), (0.5, 8), (1.0, 7), (3.0, 7)] {
        let section = lead_in(SmoothOrder::G2, length);
        let n = net(&square(1.0, section, x_line(1.0)), run(0.0, 3.0), 1e-7);
        assert_eq!(n.undecided(), None, "{length}");
        assert_eq!(n.spans().len(), 1, "{length}");
        assert_eq!(n.net().knot_vector(ParamAxis::V).degree(), degree);
        let rim = rim();
        let rim = Blend::new(
            rim.supports().clone(),
            rim.spine().clone(),
            rim.size().clone(),
            section,
        )
        .unwrap();
        for (b, along, tol) in [
            (square(1.0, section, bent(1.0)), run(0.2, 0.5), 1e-4),
            (rim, run(0.3, 0.8), 1e-3),
        ] {
            let n = net(&b, along, tol);
            assert_eq!(n.undecided(), None, "{length}");
            assert!(n.bound().unwrap() <= tol, "{length}");
            let mut memo = super::SectionMemo::new();
            for s in n.spans() {
                let SpanProof::Certified { bound } = s.proof() else {
                    panic!("unproven {s:?}");
                };
                let [lo, hi] = [s.along().min(), s.along().max()].map(|t| {
                    super::knot(
                        &b,
                        n.layout,
                        t,
                        &mut memo,
                        super::How::Certified,
                        &Stop::new(),
                    )
                    .unwrap()
                });
                let seen = super::sampled(
                    &b,
                    n.layout,
                    &lo,
                    &hi,
                    &mut memo,
                    super::How::Certified,
                    &Stop::new(),
                )
                .unwrap();
                assert!(seen <= bound, "{length}: {seen} > {bound}");
            }
        }
    }
}

/// A Gⁿ round on a turning spine (the planes meet at a right angle along an edge the spine
/// leaves) is certified, with the bound over the sampled distance on every span.
#[test]
fn a_smooth_round_on_a_turning_spine_is_certified() {
    let b = square(1.0, g(SmoothOrder::G2), bent(1.0));
    // the planes' edge is a line, but this spine turns away from it: the stations' planes
    // turn, and the section slides unevenly along the run
    let n = net(&b, run(0.2, 0.7), 1e-4);
    assert_eq!(n.undecided(), None);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-4, "{bound}");
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("{s:?}");
        };
        assert!(bound.is_finite() && bound >= 0.0);
    }
}

/// Row `PF5084`: between two planes the Gⁿ section is one planar curve square to their edge
/// whatever the spine, so over a spine that turns away from the edge the net's section at
/// every parameter lies in a plane `x = const` and is the straight spine's in `(y, z)`: the
/// control points' slopes along the spine (the series form) and the stations' sections (the
/// point form) both read the section's own plane.
#[test]
fn a_smooth_round_on_a_turning_spine_is_the_edges_own() {
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let straight = net(&square(1.0, g(order), x_line(1.0)), run(0.0, 1.0), 1e-7);
        let turning = net(&square(1.0, g(order), bent(1.0)), run(1.2, 1.9), 1e-6);
        assert_eq!(turning.undecided(), None, "{order:?}");
        let point = |n: &BlendNet, u: f64, v: f64| {
            Surface::Nurbs(Arc::new(n.net().clone())).point(Point2::new(u, v))
        };
        for u in [1.2, 1.31, 1.5, 1.66, 1.9] {
            let x = point(&turning, u, 0.0).x;
            for v in [0.0, 0.2, 0.5, 0.7, 1.0] {
                let (p, q) = (point(&turning, u, v), point(&straight, 0.5, v));
                assert!((p.x - x).abs() <= 1e-10, "{order:?} {u} {v}: {p:?}");
                let gap = (p.y - q.y).abs().max((p.z - q.z).abs());
                assert!(gap <= 1e-10, "{order:?} {u} {v}: {p:?} against {q:?}");
            }
        }
    }
}

/// A Gⁿ round between a plane and a cylinder (the bore's rim, a turning spine on a curved
/// support) is certified over the whole turn's span it is run on.
#[test]
fn a_smooth_rim_is_certified() {
    let mut b = rim();
    b = Blend::new(
        b.supports().clone(),
        b.spine().clone(),
        b.size().clone(),
        g(SmoothOrder::G2),
    )
    .unwrap();
    let n = net(&b, run(0.3, 0.8), 1e-3);
    assert_eq!(n.undecided(), None);
    assert!(n.bound().unwrap() <= 1e-3);
}

// ---- fit modes (row BL26) ------------------------------------------------------------------

fn fitted(b: &Blend, along: Extent1d, tol: f64, fit: NetFit) -> BlendNet {
    b.to_nurbs(along, tol, fit, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// Every span's certificate is within its fit's allowance, and every sampled point of the net
/// is within its span's certificate of the cylinder the blend defines (the definition's
/// closed form), so the net is within the stated bound of the definition.
fn within_stated_bound(n: &BlendNet, r: f64, tol: f64, fit: NetFit) -> f64 {
    let mut most = 0.0_f64;
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("unproven {s:?}");
        };
        let allow = fit.allowance(tol, n.along(), s.along().min(), s.along().max());
        assert!(bound <= allow, "{bound} > allowance {allow}");
    }
    for (p, bound) in grid(n, 6) {
        let gap = (Vec2::new(p.y - r, p.z - r).length() - r).abs();
        assert!(gap <= bound + 1e-12, "{gap} > {bound} at {p:?}");
        most = most.max(gap);
    }
    most
}

/// Truth row: exact reproduces the definition to rounding (a straight spine's net is the
/// cylinder itself), and is what `to_nurbs` built before the fit argument.
#[test]
fn exact_reproduces_the_definition_to_rounding() {
    let n = fitted(
        &square(1.0, Section::Circle, x_line(1.0)),
        run(-1.0, 3.0),
        1e-9,
        NetFit::Exact,
    );
    assert_eq!(n.fit(), NetFit::Exact);
    assert!(n.bound().is_some_and(|b| b <= 1e-12), "{:?}", n.bound());
    let most = within_stated_bound(&n, 1.0, 1e-9, NetFit::Exact);
    assert!(most <= 1e-12, "{most}");
}

/// Truth row: reduce and taper stay within their stated bound of the definition (certified
/// span by span, and sampled against the cylinder), with fewer spans than exact.
#[test]
fn reduce_and_taper_stay_within_their_stated_bound() {
    let (r, tol, loose) = (1.0, 1e-9, 1e-4);
    let b = square(r, Section::Circle, bent(r));
    let along = run(0.8, 1.9);
    let exact = fitted(&b, along, tol, NetFit::Exact);
    let reduce = fitted(&b, along, tol, NetFit::Reduce { bound: loose });
    let taper = fitted(&b, along, tol, NetFit::Taper { bound: loose });
    for (n, fit) in [
        (&exact, NetFit::Exact),
        (&reduce, NetFit::Reduce { bound: loose }),
        (&taper, NetFit::Taper { bound: loose }),
    ] {
        assert_eq!(n.fit(), fit);
        let most = within_stated_bound(n, r, tol, fit);
        assert!(most <= loose, "{most}");
    }
    let (e, rd, tp) = (
        exact.spans().len(),
        reduce.spans().len(),
        taper.spans().len(),
    );
    assert!(rd < e, "reduce {rd} spans, exact {e}");
    assert!(
        tp < e && rd <= tp,
        "taper {tp} spans, reduce {rd}, exact {e}"
    );
    // taper is tight at the ends of the run: its end spans are within the tolerance
    let first = taper.spans().first().unwrap().proof();
    let last = taper.spans().last().unwrap().proof();
    for p in [first, last] {
        assert!(
            matches!(p, SpanProof::Certified { bound } if bound <= tol),
            "{p:?}"
        );
    }
}

/// A bound below the tolerance, or not finite, is refused.
#[test]
fn a_fit_bound_below_the_tolerance_is_refused() {
    let b = square(1.0, Section::Circle, bent(1.0));
    for bound in [1e-9, f64::NAN, f64::INFINITY] {
        for fit in [NetFit::Reduce { bound }, NetFit::Taper { bound }] {
            assert_eq!(
                b.to_nurbs(
                    run(1.2, 1.9),
                    1e-6,
                    fit,
                    &mut Budget::unlimited(),
                    &Stop::new()
                ),
                Err(NetError::Refused),
                "{fit:?}"
            );
        }
    }
}

/// Truth row (62 F16): a Gⁿ face asked with reduce or taper answers by name, with the order
/// and the fit; asked exact it builds.
#[test]
fn a_smooth_face_with_reduce_or_taper_answers_by_name() {
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let b = square(1.0, g(order), x_line(1.0));
        for fit in [
            NetFit::Reduce { bound: 1e-3 },
            NetFit::Taper { bound: 1e-3 },
        ] {
            let err = b
                .to_nurbs(
                    run(0.0, 2.0),
                    1e-7,
                    fit,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_err();
            assert_eq!(err, NetError::ContactNeedsExact { fit, order });
            assert_eq!(err.name(), "blend_net_contact_needs_exact");
            assert_eq!(err.kind(), scx_num::error::ErrorKind::Refused);
        }
        assert_eq!(
            fitted(&b, run(0.0, 2.0), 1e-7, NetFit::Exact).undecided(),
            None
        );
    }
}

/// A tapered net's edit keeps only the spans still within the moved allowance; every span of
/// the edited net is within it, and the net is the same as a fresh one over the run for the
/// spans it recertified.
#[test]
fn a_tapered_edit_holds_the_moved_allowance() {
    let (r, tol, loose) = (1.0, 1e-9, 1e-4);
    let fit = NetFit::Taper { bound: loose };
    let b = square(r, Section::Circle, bent(r));
    let n = fitted(&b, run(1.0, 1.5), tol, fit);
    let wider = n
        .edited(run(1.0, 1.9), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert_eq!(wider.fit(), fit);
    within_stated_bound(&wider, r, tol, fit);
    assert!(wider.spans().iter().any(|s| !n.spans().contains(s)));
}

/// A blend's face is exactly its net (research 74 §89): as a procedural surface it takes
/// the net's box, normal box and gaps, the same answers as the net read as a NURBS
/// surface, where it had no gap or normal and a box widened by the net's gap to the
/// rolling-ball surface (none where that gap is unproven). The round's foot line on `z = 0` is on the net within the
/// net's bound.
#[test]
fn a_blend_face_answers_as_its_net() {
    use crate::gap::{Aim, curve_surface_gap};
    use crate::procedural::{BlendSurface, Procedural};
    use scx_num::extent2d::Extent2d;
    let n = net(
        &square(1.0, Section::Circle, x_line(1.0)),
        run(-1.0, 3.0),
        1e-6,
    );
    let bound = n.bound().unwrap();
    let d = n.net().domain();
    let (lo, hi) = (d.min(), d.max());
    let uv = Extent2d::from_bounds(lo.x, lo.y, lo.x + 0.3 * (hi.x - lo.x), hi.y).unwrap();
    let nurbs = Surface::Nurbs(Arc::new(n.net().clone()));
    let face = Surface::Procedural(Arc::new(Procedural::new(BlendSurface::from(n)).unwrap()));
    assert!(!face.is_analytic());
    assert_eq!(face.exact_net(), nurbs.exact_net());
    let want = nurbs.normal_over(uv).unwrap();
    assert_eq!(face.normal_over(uv), Some(want));
    // The face's box is the net's, rounded outward (no bound added).
    let (got, net_box) = (face.box_over(uv).unwrap(), nurbs.box_over(uv).unwrap());
    for k in scx_num::vector3d::Axis::ALL {
        let (g0, g1) = (got.min_at(k), got.max_at(k));
        let (n0, n1) = (net_box.min_at(k), net_box.max_at(k));
        assert!(g0 <= n0 && n1 <= g1, "{got:?} against {net_box:?}");
        assert!(
            n0 - g0 <= 1e-12 && g1 - n1 <= 1e-12,
            "{got:?} against {net_box:?}"
        );
    }
    let foot =
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = run(0.0, 2.0);
    let gap = |s: &Surface| {
        curve_surface_gap(
            &foot,
            &over,
            s,
            Aim::Width(1e-7),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
    };
    let got = gap(&face).unwrap();
    assert_eq!(Ok(got), gap(&nurbs));
    assert!(got.upper() <= bound + 1e-7, "{got:?} against {bound:e}");
}

/// Row SD249: a blend face's hulls, Bézier patches and distance floor are its net's, with no
/// pad, whatever the net's bound to the rolling-ball surface (research 74 §89): the face is its
/// net. A net unproven over a span (here every span: a Gⁿ section with no series, bound
/// none, as the elbow rounds' vanishing ends are) left them all `None` before, its infinite
/// bound padding every control point.
#[test]
fn a_blend_faces_hulls_and_floor_are_its_nets_unproven_or_not() {
    use crate::procedural::{BlendSurface, Procedural};
    use scx_num::extent2d::Extent2d;
    let section = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::MiddleRadius(mm(2.0)),
    };
    let unproven = net(&square(1.0, section, x_line(1.0)), run(0.0, 1.0), 1e-4);
    assert!(unproven.bound().is_none());
    let proven = net(
        &square(1.0, Section::Circle, x_line(1.0)),
        run(-1.0, 3.0),
        1e-6,
    );
    assert!(proven.bound().unwrap() > 0.0);
    for n in [unproven, proven] {
        let d = n.net().domain();
        let nurbs = Surface::Nurbs(Arc::new(n.net().clone()));
        let p = Procedural::new(BlendSurface::from(n)).unwrap();
        assert_eq!(p.net_pad(), 0.0);
        let face = Surface::Procedural(Arc::new(p));
        let (lo, hi) = (d.min(), d.max());
        let uv = Extent2d::from_bounds(lo.x, lo.y, 0.5 * (lo.x + hi.x), hi.y).unwrap();
        let boxes = |h: &crate::hull::Hulls| {
            (0..)
                .map_while(|k| h.get(k))
                .map(|c| c.bbox().unwrap())
                .collect::<Vec<_>>()
        };
        let over = boxes(&nurbs.hulls_over(&uv).unwrap());
        assert!(!over.is_empty());
        assert_eq!(boxes(&face.hulls_over(&uv).unwrap()), over);
        assert_eq!(
            boxes(&face.hulls().unwrap()),
            boxes(&nurbs.hulls().unwrap())
        );
        assert_eq!(
            face.bezier_patches().unwrap().len(),
            nurbs.bezier_patches().unwrap().len()
        );
        // A point 5 above the face: the floor proves it at least 4 away, as the net's does.
        let far = Point3::new(1.0, 1.0, 5.0);
        let floor = face.distance_floor(far, Some(&uv), 4.0).unwrap();
        assert_eq!(Some(floor), nurbs.distance_floor(far, Some(&uv), 4.0));
        assert!(floor >= 4.0, "{floor}");
    }
}

// ---- a stored net (row PF729) ----------------------------------------------------------------

/// What a record stores of `n`.
fn parts(n: &BlendNet) -> NetParts {
    NetParts {
        blend: n.blend().clone(),
        tolerance: n.tolerance(),
        fit: n.fit(),
        joints: n.joints().to_vec(),
        claims: n.spans().iter().map(|s| s.proof().into()).collect(),
        net: n.hermite().clone(),
        revolved: n.revolved_run(),
        reserve: n.reserve(),
    }
}

/// Inward rounds of radius `r` on two equal rims of radius 4.7 that meet square. The offsets
/// of the rims meet in an ellipse; the spine is that ellipse with its long and short axes
/// scaled by `stretch`.
fn mitred(r: f64, stretch: [f64; 2]) -> Blend {
    mitred_leaning(r, stretch, 0.)
}

/// [`mitred`] with the spine's axes turned by `lean` in its own plane.
fn mitred_leaning(r: f64, stretch: [f64; 2], lean: f64) -> Blend {
    use core::f64::consts::{PI, SQRT_2};
    use scx_curve::{AngleWave2, Ellipse};

    let o = Point3::new(4.7, 4.7, 15.3);
    let f = Sense::Forward;
    let gap = 4.7 - r;
    let rail = |base, axis, x, mean, a| {
        let c = Cylinder::new(Frame::new(base, axis, x).unwrap(), mm(4.7), f).unwrap();
        let w = AngleWave2::new(c.arcs(), PI, f, mean, a, 0.).unwrap();
        Support::new(
            Arc::new(Surface::Cylinder(c)),
            Side::Back,
            Curve2::AngleWave(w),
        )
    };
    let (s, c) = fmath::sin_cos(lean);
    let long = (-Vec3::X - Vec3::Y) * c - Vec3::Z * (SQRT_2 * s);
    let plane = Frame::new(o, Vec3::X - Vec3::Y, long).unwrap();
    let [long, short] = stretch;
    let spine = Ellipse::new(plane, mm(SQRT_2 * gap * long), mm(gap * short), f).unwrap();
    Blend::new(
        [
            rail(o + Vec3::Y * 15.3, -Vec3::Y, Vec3::X, 15.3, gap),
            rail(o - Vec3::X * 4.7, Vec3::X, Vec3::Y, 4.7, -gap),
        ],
        Curve::Ellipse(spine),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap()
}

/// The point at `v` of the section of [`mitred`] at `t`, from the rims' normal angle in the
/// station's plane, solved on its own.
fn mitred_truth(r: f64, [long, short]: [f64; 2], t: f64, v: f64) -> Point3 {
    let (s, c) = fmath::sin_cos(t);
    let mut angle = t;
    for _ in 0..40 {
        let (sn, cs) = fmath::sin_cos(angle);
        let off = (sn - short * s) * short * c - 2. * long * (cs - long * c) * s;
        angle -= off / (short * cs * c + 2. * long * sn * s);
    }
    let (sn, cs) = fmath::sin_cos(angle);
    let centre = Point3::new(4.7, 4.7, 15.3) - Vec3::new(cs, cs, sn) * (4.7 - r);
    let (a, b) = (Vec3::new(-cs, 0., -sn), Vec3::new(0., -cs, -sn));
    let w = ((1. + sn * sn) * 0.5).sqrt();
    let u = 1. - v;
    centre
        + (a * (u * u + u * v / w) + b * (v * v + u * v / w))
            * (r / (u * u + 2. * u * v * w + v * v))
}

/// A spine near the offsets' intersection but not on it is certified on every span, whichever
/// side of the angle chart's limit it is on. At 1.15 the station's angle is within the
/// chart's box and Newton's image of the box is not; from 1.2 up the angle itself is outside.
#[test]
fn a_stretched_mitre_is_certified_on_every_span() {
    let long = [0.8, 0.9, 1., 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.4, 1.5].map(|s| [s, 1.]);
    let short = [0.8, 0.95, 1.05, 1.2].map(|s| [1., s]);
    for stretch in long.into_iter().chain(short) {
        let n = net(&mitred(2., stretch), run(-0.5, -0.49), 5e-6);
        for span in n.spans() {
            let SpanProof::Certified { bound } = span.proof() else {
                panic!("{stretch:?}: {:?}", span.proof());
            };
            assert!(bound <= 5e-6);
            let along = span.along();
            for k in 0..=8 {
                let t = along.min() + (along.max() - along.min()) * f64::from(k) / 8.;
                for j in 0..=8 {
                    let v = f64::from(j) / 8.;
                    let [x, y, z] = n.net().point([t, v], ABOVE).unwrap();
                    let error = Point3::new(x, y, z).distance(mitred_truth(2., stretch, t, v));
                    assert!(error <= bound + 1e-12, "{stretch:?} {t} {v}: {error:e}");
                }
            }
        }
        assert_eq!(stored(&n).as_ref(), Ok(&n), "{stretch:?}");
    }
}

/// The angle chart is taken from the geometry alone, and where it is taken it holds the
/// station at every parameter, up to the poles and at the very edge of the neighbourhood.
#[test]
fn the_mitre_chart_holds_every_station_of_a_spine_it_takes() {
    use super::{How, SectionMemo, knot_with, mitre};
    let takes = |b: &Blend| mitre::frame(b, b.layout()).is_some();
    for r in [0.5, 2., 3.9, 4.69, 4.6999] {
        for stretch in [[1., 1.], [1.0001, 1.], [1.05, 1.], [0.95, 1.], [1., 1.05]] {
            assert!(takes(&mitred(r, stretch)), "{r} {stretch:?}");
        }
        for stretch in [[1.1, 1.], [1.15, 1.], [0.8, 1.], [1.5, 1.], [1., 1.3]] {
            assert!(!takes(&mitred(r, stretch)), "{r} {stretch:?}");
        }
        assert!(!takes(&mitred_leaning(r, [1., 1.], 1e-6)), "{r}");
        for way in [[0.2, 0.], [-0.2, 0.], [0., 0.2], [0., -0.2]] {
            let at = |k: f64| mitred(r, [1. + k * way[0], 1. + k * way[1]]);
            // the last stretch this way that the chart takes
            let (mut lo, mut hi) = (0., 1.);
            assert!(takes(&at(lo)) && !takes(&at(hi)));
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                *(if takes(&at(mid)) { &mut lo } else { &mut hi }) = mid;
            }
            let b = at(lo);
            let layout = b.layout();
            let frame = mitre::frame(&b, layout).unwrap();
            let mut memo = SectionMemo::new();
            for t in [0.01, 0.1, 0.3, 0.6, 0.9, 1., 1.05, 1.1, 1.3, 1.5, 1.56] {
                for t in [-t, t] {
                    let k = knot_with(
                        &b,
                        layout,
                        t,
                        &mut memo,
                        How::Certified,
                        Some(&frame),
                        super::Radii::Common,
                        &Stop::new(),
                    );
                    assert!(k.unwrap().after.exact.is_some(), "{r} {way:?} {lo} {t}");
                }
            }
        }
    }
}

/// Neither proof that a stored mitre may be read by takes a net off its blend: with one
/// interior control point moved by ten allowances the net is refused, in the span that
/// holds the point.
#[test]
fn a_stored_mitre_with_a_control_point_moved_is_refused() {
    for stretch in [1., 1.05, 1.2] {
        let n = net(&mitred(2., [stretch, 1.]), run(-0.5, -0.49), 5e-6);
        let s = n.hermite();
        let (rows, cols) = (s.points().nrows(), s.points().ncols());
        for row in (1..rows - 1).filter(|r| r % 3 != 0) {
            for col in 1..cols - 1 {
                let mut pts = s.points().clone().into_points();
                pts[row * cols + col][2] += 5e-5;
                let [ku, kv] = [ParamAxis::U, ParamAxis::V].map(|a| s.knot_vector(a).clone());
                let net = Net::new(rows, cols, pts).unwrap();
                let moved = NurbsSurface::new(ku, kv, net, s.weights().cloned()).unwrap();
                let got = BlendNet::from_parts(NetParts {
                    net: moved,
                    ..parts(&n)
                });
                let Err(NetError::NotProved { t: [a, _], .. }) = got else {
                    panic!("{stretch} {row} {col}: {got:?}");
                };
                assert_eq!(n.spans()[row / 3].along().min(), a);
            }
        }
    }
}

// Records from the four-foot writer have no certificate tag. In
// particular the slack for knot removal must survive a round trip.
#[test]
fn a_stored_mitre_keeps_the_bounds_that_paid_for_its_coarsening() {
    use super::{Cert, How, Laid, SectionMemo, build, certify_with, knot_with};

    let b = mitred(2., [1., 1.]);
    let layout = b.layout();
    let tol = 5e-6;
    let mut memo = SectionMemo::new();
    let mut spans = Vec::new();
    let mut lo = knot_with(
        &b,
        layout,
        -0.08,
        &mut memo,
        How::Certified,
        None,
        super::Radii::Common,
        &Stop::new(),
    )
    .unwrap();
    for i in 1..=32 {
        let t = 0.0025 * f64::from(i - 32);
        let hi = knot_with(
            &b,
            layout,
            t,
            &mut memo,
            How::Certified,
            None,
            super::Radii::Common,
            &Stop::new(),
        )
        .unwrap();
        let rows = super::coefs(&lo, &hi);
        let Cert::Within(bound) = certify_with(
            &b,
            layout,
            [&lo, &hi],
            &rows,
            tol,
            &mut memo,
            None,
            super::Radii::Common,
        ) else {
            panic!("the stored span needs a four-foot certificate");
        };
        spans.push(Laid::of(&lo, &hi, SpanProof::Certified { bound }));
        lo = hi;
    }
    let old = build(
        &b,
        run(-0.08, 0.),
        tol,
        NetFit::Exact,
        layout,
        &spans,
        Vec::new(),
        How::Certified,
        super::FRESH,
    )
    .unwrap();
    // A new writer can extend either end of a stored net. Each kept
    // span must retain the very rows its certificate covered, even at
    // a join with a span made with a different section construction.
    for along in [run(-0.1, 0.), run(-0.08, 0.02), run(-0.1, 0.02)] {
        let longer = old
            .edited(along, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let kept: Vec<_> = longer
            .laid()
            .filter(|s| s.t[0] >= -0.08 && s.t[1] <= 0.)
            .collect();
        assert_eq!(kept.len(), spans.len());
        for (before, after) in spans.iter().zip(kept) {
            assert_eq!(before.rows, after.rows);
        }
        let read = stored(&longer).unwrap();
        assert_eq!(read.spans(), longer.spans());
        assert_eq!(read.net(), longer.net());
    }
    for reserve in [0., 2.5e-6, 4.9e-6] {
        let written = old.coarsened(reserve);
        let read = stored(&written).unwrap();
        assert_eq!(read.spans(), written.spans());
        assert_eq!(read.net(), written.net());
    }
}

/// `n` as it reads back from a record.
pub(in crate::blend) fn stored(n: &BlendNet) -> Result<BlendNet, NetError> {
    BlendNet::from_parts(parts(n))
}

/// `n` as it reads back from a record that gives it `joints`.
pub(in crate::blend) fn stored_with(
    n: &BlendNet,
    joints: Vec<NetJoint>,
) -> Result<BlendNet, NetError> {
    BlendNet::from_parts(NetParts { joints, ..parts(n) })
}

/// Every way a net comes to be reads back as that net, what it was decided by included, so an
/// edit of the one read is the edit of the one written.
#[test]
fn a_stored_net_reads_back_the_same() {
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let all = Budget::unlimited;
    let exact = net(&b, along, 1e-7);
    let sampled = b
        .to_nurbs_sampled(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    assert_ne!(exact.spans().len(), sampled.spans().len());
    let spent = b
        .to_nurbs(along, 1e-9, NetFit::Exact, &mut Budget::new(0), &stop)
        .unwrap();
    let smooth = net(&square(1.0, g(SmoothOrder::G3), bent(1.0)), along, 1e-6);
    for n in [
        &exact,
        &sampled,
        &spent,
        &smooth,
        &fitted(&b, along, 1e-7, NetFit::Reduce { bound: 1e-3 }),
        &fitted(&b, along, 1e-7, NetFit::Taper { bound: 1e-3 }),
        &net(&rim(), run(0.0, 1.2), 1e-6),
        &exact.edited(run(1.2, 1.9), &mut all(), &stop).unwrap(),
    ] {
        let back = stored(n).unwrap();
        assert_eq!(&back, n);
        assert_eq!(format!("{back:?}"), format!("{n:?}"));
    }
}

/// A net read within a budget is the net read without one, a unit for each certified span at
/// least. One unit short of what it takes it is no net, nor is it one once the stop is set.
#[test]
fn a_stored_net_is_proved_again_within_the_budget() {
    use crate::blend::seen;
    let b = square(1.0, Section::Circle, bent(1.0));
    let exact = net(&b, run(1.2, 1.8), 1e-7);
    let round = net(&rim(), run(0.0, 1.2), 1e-6);
    let wall = Arc::new(Surface::Nurbs(Arc::new(bent_wall())));
    let (y, x) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let floor = Plane::new(Frame::new(Point3::ORIGIN, y, x).unwrap());
    let over_a_line = Blend::new(
        [
            Support::new(wall, Side::Front, edge_rail()),
            Support::new(Arc::new(Surface::Plane(floor)), Side::Front, edge_rail()),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 0.1, 0.1), x).unwrap()),
        Size::Constant(mm(0.1)),
        Section::Circle,
    )
    .unwrap();
    let crossed = crossed(&over_a_line, 1e-7).0;
    assert_eq!(crossed.joints().len(), 1);
    for n in [&exact, &exact.coarsened(5e-8), &round, &crossed] {
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let back = BlendNet::from_parts_within(parts(n), &mut budget, stop);
            (back, budget.used())
        };
        let (go, set) = (Stop::new(), Stop::new());
        set.set();
        let (back, used) = read(u64::MAX, &go);
        assert_eq!(back.unwrap(), stored(n).unwrap());
        assert!(used >= u64::try_from(n.spans().len()).unwrap(), "{used}");
        assert!(read(used, &go).0.is_ok());
        for limit in [0, used / 3, used / 2, used - 1] {
            assert!(matches!(read(limit, &go).0, Err(NetError::Exhausted(_))));
        }
        assert!(matches!(read(u64::MAX, &set).0, Err(NetError::Stopped)));
        // a stop set at any asking, or in the work after the last one
        let (_, asked) = seen::within(None, || read(u64::MAX, &go));
        for at in (1..asked).step_by(asked / 8 + 1).chain([asked]) {
            let stop = Arc::new(Stop::new());
            let (made, _) = seen::within(Some((at, stop.clone())), || read(u64::MAX, &stop));
            assert!(matches!(made.0, Err(NetError::Stopped)), "{at} of {asked}");
        }
    }
}

/// A net that is not one a build gives is refused, each fault by its name.
#[test]
fn a_net_that_is_not_a_blends_is_refused() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let n = net(&b, run(1.2, 1.8), 1e-7);
    let refused = |change: &dyn Fn(&mut NetParts)| {
        let mut p = parts(&n);
        change(&mut p);
        BlendNet::from_parts(p).unwrap_err()
    };
    let is = |cause, change: &dyn Fn(&mut NetParts)| {
        assert_eq!(refused(change), NetError::Parts(cause));
    };
    let [inner, next] = [1, 2].map(|i| n.spans()[i].along().min());
    is(PartsCause::ProofCount, &|p| {
        p.claims.pop();
    });
    for claim in [
        SpanClaim::Closing {
            gap: -1.0,
            sampled: 0.0,
        },
        // sampled among certified
        SpanClaim::Unproven {
            sampled: 0.0,
            why: Undecided::Sampled,
        },
    ] {
        is(PartsCause::Proof, &|p| p.claims[1] = claim);
    }
    // the section's other way, and another section's form
    is(PartsCause::Spans, &|p| p.net = p.net.swapped());
    is(PartsCause::Section, &|p| {
        p.blend = square(1.0, g(SmoothOrder::G2), bent(1.0));
    });
    is(PartsCause::Section, &|p| {
        p.blend = square(1.0, Section::Chord, bent(1.0));
    });
    let joint = |t: f64, w: f64| {
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: 0.5,
        };
        let i = |a: f64, b: f64| Ivl { lo: a, hi: b };
        NetJoint::new(t, line, true, i(t - w, t + w), [i(0.0, 1.0); 4]).unwrap()
    };
    // well formed, but the blend crosses no knot line there
    assert!(matches!(
        refused(&|p| p.joints = vec![joint(inner, 1e-9), joint(next, 1e-9)]),
        NetError::NotProved { .. }
    ));
    for joints in [
        vec![joint(0.5 * (inner + next), 1e-9)],
        vec![joint(next, 1e-9), joint(inner, 1e-9)],
        vec![joint(inner, 1.0)],
        vec![joint(inner, 1e-9), joint(inner, 1e-9)],
    ] {
        is(PartsCause::Joint, &|p| p.joints.clone_from(&joints));
    }
    assert_eq!(refused(&|p| p.tolerance = 0.0), NetError::Refused);
    let low = NetFit::Reduce { bound: 1e-9 };
    assert_eq!(refused(&|p| p.fit = low), NetError::Refused);
}

/// A span is certified on reading by its own proof, never by the record's word: one with a
/// control point moved, and a sampled net called certified, are refused or proved, and a
/// bound given is that proof's.
#[test]
fn a_claim_of_a_certificate_is_proved() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let along = run(1.2, 1.8);
    let n = net(&b, along, 1e-7);
    let spans = n.spans().len();
    let cols = n.net().points().rows().next().unwrap().len();
    for row in 0..=3 * spans {
        let mut p = parts(&n);
        let mut pts = n.net().points().clone().into_points();
        pts[row * cols + 1][2] += 1e-4;
        let w = n.net().weights().unwrap().clone();
        let net = |pts| Net::new(3 * spans + 1, cols, pts).unwrap();
        let [ku, kv] = [ParamAxis::U, ParamAxis::V].map(|a| n.net().knot_vector(a).clone());
        p.net = NurbsSurface::new(ku, kv, net(pts), Some(w)).unwrap();
        // called unproven, the same net is taken as what it says
        let mut q = p.clone();
        q.claims.fill(SpanClaim::Unproven {
            sampled: 1e-4,
            why: Undecided::Sampled,
        });
        assert_eq!(BlendNet::from_parts(q).unwrap().bound(), None);
        match BlendNet::from_parts(p) {
            Err(NetError::NotProved { t: [a, b], bound }) => {
                assert!(bound > 1e-7, "{row}: {bound:e}");
                let k = n.spans().iter().position(|s| s.along().min() == a).unwrap();
                assert_eq!(n.spans()[k].along().max(), b);
                assert!((3 * k..=3 * k + 3).contains(&row), "{row} in span {k}");
            }
            r => panic!("{row}: {r:?}"),
        }
    }
    // a net of the sampled fit, coarser than its tolerance proves
    let coarse = b
        .to_nurbs_sampled(
            along,
            &[],
            &[],
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let mut p = parts(&coarse);
    p.claims.fill(SpanClaim::Certified);
    assert!(matches!(
        BlendNet::from_parts(p),
        Err(NetError::NotProved { .. })
    ));
}

/// A net across a spine's knot reads back the same, and one whose span below the knot holds
/// the slope of the piece above, as nets were built before row `PF790`, is refused: that
/// span's proof reads the spine's piece it lies on.
#[test]
fn a_stored_span_is_proved_on_its_side_of_a_spines_knot() {
    let tol = 1e-5;
    let b = square(1.0, Section::Circle, knotted(3));
    let n = net(&b, run(0.0, 2.0), tol);
    assert_eq!(stored(&n).as_ref(), Ok(&n));
    let i = n
        .spans()
        .iter()
        .position(|s| s.along().max() == 1.0)
        .unwrap();
    let a = n.spans()[i].along().min();
    let mut memo = super::SectionMemo::new();
    let k = super::knot(
        &b,
        n.layout,
        1.0,
        &mut memo,
        super::How::Certified,
        &Stop::new(),
    )
    .unwrap();
    let step = (1.0 - a) / 3.0;
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for (j, s) in n.laid().enumerate() {
        let mut rows = s.rows;
        if j == i {
            for ((p, q), d) in rows[2].iter_mut().zip(&k.q).zip(&k.after.dq) {
                *p = core::array::from_fn(|c| q[c] - step * d[c]);
            }
        }
        let keep = if j + 1 == n.spans().len() { 4 } else { 3 };
        for &[x, y, z, w] in rows.iter().take(keep).flatten() {
            pts.push([x / w, y / w, z / w]);
            ws.push(w);
        }
    }
    let cols = k.q.len();
    let rows = pts.len() / cols;
    let [ku, kv] = [ParamAxis::U, ParamAxis::V].map(|x| n.net().knot_vector(x).clone());
    let mut p = parts(&n);
    p.net = NurbsSurface::new(
        ku,
        kv,
        Net::new(rows, cols, pts).unwrap(),
        Some(Net::new(rows, cols, ws).unwrap()),
    )
    .unwrap();
    match BlendNet::from_parts(p) {
        Err(NetError::NotProved { t, bound }) => {
            assert_eq!(t, [a, 1.0]);
            assert!(bound > tol, "{bound:e}");
        }
        r => panic!("{r:?}"),
    }
}

/// However many maps moved a face, its net is the blend's mapped once by the placement they
/// make: the face a record of the definition, the net and the placement reads back as.
#[test]
fn a_face_moved_again_is_the_face_placed_once() {
    use crate::procedural::BlendSurface;
    let n = net(
        &square(1.0, Section::Circle, bent(1.0)),
        run(1.2, 1.8),
        1e-7,
    );
    let (s, c) = fmath::sin_cos(0.01);
    let turn = Affine::from_axes(
        Vec3::new(c, s, 0.0),
        Vec3::new(-s, c, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.1, -0.2, 0.3),
    );
    let mut f = BlendSurface::from(n.clone());
    for i in 0..100 {
        f = f.transformed(&turn).unwrap();
        if i == 50 {
            f = f.reversed(ParamAxis::U);
        }
    }
    let once = BlendSurface::placed(n.clone(), f.place(), f.flip()).unwrap();
    assert_eq!(once, f);
    // one map's norm (Frobenius', sqrt 3 for a turn) and rounding, not a hundred's
    let most = 1.7321 * n.bound().unwrap() + 1e-12;
    assert!(f.bound() <= most, "{:e} over {most:e}", f.bound());
}

// ---- placement (row MR1z) --------------------------------------------------------------------

/// [`rim`] moved by `d`: the plane, the bore and the spine's circle carried along, the rails
/// in the supports' own parameters unchanged.
fn rim_at(d: Vec3, section: Section) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let axis = Point3::new(15.0, 15.0, 0.0) + d;
    let bore = Surface::Cylinder(Cylinder::new(frame(axis, z), mm(5.0), Sense::Reversed).unwrap());
    let top = plane(Point3::new(15.0, 15.0, 10.0) + d, z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(15.0, 15.0, 9.7) + d, z),
            mm(5.3),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            Support::new(
                Arc::new(top),
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(5.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(bore),
                Side::Back,
                Curve2::Line(Line2::new(Point2::new(0.0, -9.7), Vec2::new(5.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        Size::Constant(mm(0.3)),
        section,
    )
    .unwrap()
}

/// Truth row (MR1z): a net's certificate does not depend on where the blend stands. The
/// rim's round, an arc and a G2 section, is certified a million out as it is in place, within
/// the same tolerance: each knot's exact control points are enclosed about its own station's
/// centre, so no weight's enclosure is multiplied by the distance from the origin.
#[test]
fn a_far_nets_certificate_is_its_certificate_in_place() {
    let far = Vec3::new(1.0e6, -1.0e6, 1.0e6);
    let cases = [(Section::Circle, 1e-6), (g(SmoothOrder::G2), 1e-5)];
    for (section, tol) in cases {
        let mut spans = Vec::new();
        for d in [Vec3::new(0.0, 0.0, 0.0), far] {
            let n = net(&rim_at(d, section), run(0.3, 0.8), tol);
            assert_eq!(n.undecided(), None, "{section:?} at {d:?}: {:?}", n.spans());
            assert!(n.bound().is_some_and(|b| b <= tol), "{section:?} at {d:?}");
            let o = Vec2::new(15.0 + d.x, 15.0 + d.y);
            // the arc's net lies on the torus; the G2 section is not a circle
            let on_torus = if matches!(section, Section::Circle) {
                grid(&n, 4)
            } else {
                Vec::new()
            };
            for (p, bound) in on_torus {
                let rho = Vec2::new(p.x - o.x, p.y - o.y).length();
                let gap = (Vec2::new(rho - 5.3, p.z - d.z - 9.7).length() - 0.3).abs();
                // the point's own rounding at its distance, and the bound
                assert!(gap <= bound + 1e-9, "{gap} > {bound} at {p:?}");
            }
            spans.push(n.spans().len());
        }
        eprintln!("MR1Z spans {section:?}: {spans:?}");
    }
}

/// A span with a knot of the spine inside it is not proved, at any allowance: the certificate
/// takes the sections as smooth there, and a net read back may hold such a span where one
/// being built never does (row `PF791`).
#[test]
fn a_span_over_a_spines_knot_is_not_proved() {
    let b = square(1.0, Section::Circle, knotted(3));
    let layout = b.layout();
    let mut memo = super::SectionMemo::new();
    let mut span = |t0: f64, t1: f64| {
        let [p, q] = [t0, t1].map(|t| {
            super::knot(
                &b,
                layout,
                t,
                &mut memo,
                super::How::Certified,
                &Stop::new(),
            )
            .unwrap()
        });
        let rows = super::coefs(&p, &q);
        super::certify(&b, layout, &p, &q, &rows, 1.0, &mut memo)
    };
    // the knot is at 1
    assert!(matches!(span(0.9, 1.0), super::Cert::Within(_)));
    assert!(matches!(span(1.0, 1.1), super::Cert::Within(_)));
    assert!(matches!(
        span(0.95, 1.05),
        super::Cert::Failed(Undecided::Break)
    ));
}

/// The round at the foot of a post, whose normal planes each hold two balls, one either side
/// of the post: rails that lead a station to the far one past `t = 0.5` give a run with two
/// branches, and no span is proved from a section of one to a section of the other (row
/// `PF791`). The round itself is in the revolution class, whose net is the revolution decided
/// from the definition (ruled 12-06), so the branches are shown on its chord's Hermite net.
#[test]
fn a_span_between_two_branches_is_not_proved() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let post = Cylinder::new(frame(Point3::ORIGIN, z), mm(10.0), Sense::Forward).unwrap();
    let ring = Circle::new(
        frame(Point3::new(0.0, 0.0, 1.0), z),
        mm(11.0),
        Sense::Forward,
    )
    .unwrap();
    // each rail's point in the spine's plane at the angle `t`, or across the post from it
    let rail = |at: fn(f64) -> [f64; 2], jump: f64| {
        let pi = core::f64::consts::PI;
        let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.5 + 1e-9, 1.0, 1.0]).unwrap();
        let points = vec![at(0.0), at(0.5), at(0.5 + jump * pi), at(1.0 + jump * pi)];
        Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
    };
    let blend = |jump: f64| {
        Blend::new(
            [
                Support::new(
                    Arc::new(plane(Point3::ORIGIN, z)),
                    Side::Front,
                    rail(|a| [11.0 * fmath::cos(a), 11.0 * fmath::sin(a)], jump),
                ),
                Support::new(
                    Arc::new(Surface::Cylinder(post)),
                    Side::Front,
                    rail(|a| [10.0 * a, 1.0], jump),
                ),
            ],
            Curve::Circle(ring),
            Size::Constant(mm(1.0)),
            Section::Circle,
        )
        .unwrap()
    };
    let one = net(&blend(0.0), run(0.4, 0.61), 1e-4);
    assert!(one.bound().is_some(), "{:?}", one.spans());
    // the round's net is its revolution, whatever its rails' seeds
    assert!(blend(1.0).revolves(run(0.4, 0.61)));
    assert!(matches!(one.leader(), super::Leader::Arcs(_)));
    let two = with_section(&blend(1.0), Section::Chord);
    let x = |t: f64| super::station::solve(&two, t).unwrap().feet()[1].x;
    assert!(x(0.4) > 5.0 && x(0.61) < -5.0, "{} {}", x(0.4), x(0.61));
    let got = two.to_nurbs(
        run(0.4, 0.61),
        1e-4,
        NetFit::Exact,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let n = got.unwrap();
    assert!(n.bound().is_none());
    for s in n.spans() {
        let (lo, hi) = (s.along().min(), s.along().max());
        let across = lo <= 0.5 && hi > 0.5;
        let proved = matches!(s.proof(), SpanProof::Certified { .. });
        assert!(proved != across, "{s:?}");
    }
}

/// The rolling ball of the Bernstein radius law `values` over `x` from 0 to 20 along the edge
/// between `z = 0` and `y = 0` (row `PF1092`), the ball on the planes' fronts.
fn law_round(values: &[f64]) -> Blend {
    law_round_at(Point3::ORIGIN, values)
}

/// [`law_round`] with its spine from `o` (the planes through it).
fn law_round_at(o: Point3, values: &[f64]) -> Blend {
    let law = Law::new(Measure::Radius, LawRound::RollingBall, values, 0.0, 0.05).unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 1.0, 0.0))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (blend-exec7 slice 1): the fold is named at its onset, solved inside the scan's
/// bracket, whatever the run's start (so wherever the scan's stations fall), to 1e-9; a law
/// whose balls do not fold is certified clear.
#[test]
fn a_folds_onset_does_not_hang_on_the_scans_stations() {
    let b = law_round(&[2.0, 2.0, 40.0, 3.0]);
    let onset = |b: &Blend, along| match b.balls_fold(along, AIM, [false; 2], &Stop::new()) {
        Ok(Folding::Folds { radius }) => radius,
        x => panic!("{x:?}"),
    };
    let whole = onset(&b, run(0.0, 20.0));
    assert!(whole > 3.0 && whole < 40.0, "{whole}");
    for a in [0.3, 1.1, 2.7] {
        let r = onset(&b, run(a, 20.0));
        assert!(
            (r - whole).abs() <= 1e-9 * whole,
            "from {a}: {r} vs {whole}"
        );
    }
    let clear = law_round(&[2.0, 3.0, 3.0, 2.0]);
    assert_eq!(
        clear.balls_fold(run(0.0, 20.0), AIM, [false; 2], &Stop::new()),
        Ok(Folding::Clear)
    );
}

/// The rolling ball of the Bernstein radius law `values` over half the turn of the top rim of
/// a cylinder of radius 10 and height 10, the ball inside: the wall as `wall` gives it.
fn rim_law_round(wall: Surface, values: &[f64]) -> Blend {
    rim_law_round_on(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), 1.0, wall, values)
}

/// [`rim_law_round`] of the half cylinder of radius `10 k` about `axis` from `o`, `10 k` high.
fn rim_law_round_on(o: Point3, axis: Vec3, k: f64, wall: Surface, values: &[f64]) -> Blend {
    use core::f64::consts::PI;
    let z = axis * (1.0 / axis.length());
    let top = o + z * (10.0 * k);
    let values: Vec<f64> = values.iter().map(|r| r * k).collect();
    let law = Law::new(
        Measure::Radius,
        LawRound::RollingBall,
        &values,
        0.0,
        1.0 / PI,
    )
    .unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(plane(top, z)),
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(8.0 * k), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(wall),
                Side::Back,
                Curve2::Line(
                    Line2::new(Point2::new(0.0, 8.0 * k), Vec2::new(10.0 * k, 0.0)).unwrap(),
                ),
            ),
        ],
        Curve::Circle(Circle::new(frame(top, z), mm(10.0 * k), Sense::Forward).unwrap()),
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (PF6407): a round whose balls do not fold is clear on a wall given as its NURBS
/// twin, whose knot line lies across the run (inside a span, at a span's end, and at the run's
/// own end), as it is on the cylinder; and a law that folds folds at the same radius on both.
#[test]
fn a_walls_knot_line_is_not_a_fold() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let cylinder = Surface::Cylinder(
        Cylinder::new(
            frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
            mm(10.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let over = Extent2d::from_bounds(0.0, 0.0, 10.0 * PI, 10.0).unwrap();
    let twin = Surface::Nurbs(Arc::new(cylinder.to_nurbs(&over).unwrap()));
    let stop = Stop::new();
    for law in [vec![2.0, 3.0], vec![1.0, 5.0], vec![2.0, 3.0, 3.0, 2.0]] {
        for along in [
            run(0.0, PI),
            run(0.0, FRAC_PI_2),
            run(FRAC_PI_2, PI),
            run(0.3, 2.9),
        ] {
            for wall in [&cylinder, &twin] {
                let b = rim_law_round(wall.clone(), &law);
                let got = b.refused_at(along, AIM, &stop).unwrap();
                assert_eq!(got, None, "{law:?} over {along:?}");
            }
        }
    }
    // 2 -> 9 -> 2, a hump whose balls fold as it nears its top (the closed form: between 8.72 and 8.93)
    let steep = [2.0, 34.0 / 3.0, 34.0 / 3.0, 2.0];
    let [on_cylinder, on_twin] = [&cylinder, &twin].map(|wall| {
        let b = rim_law_round(wall.clone(), &steep);
        b.refused_at(run(0.0, PI), AIM, &stop).unwrap().unwrap()
    });
    assert!(8.72 < on_cylinder && on_cylinder < 8.93, "{on_cylinder}");
    assert!(
        (on_cylinder - on_twin).abs() <= 1e-9 * on_cylinder,
        "{on_cylinder} vs {on_twin}"
    );
}

/// Row `PF6060`: the image of a whole cylinder is closed, and its knot lines between two quarters
/// are no more a fold where a round is read on another copy of it than on its own: the corrected
/// wall is found on the net's own chart. A round over the place one copy meets the next is
/// not cleared: the corrected wall says nothing of it.
#[test]
fn a_closed_walls_knot_line_is_not_a_fold_on_any_copy() {
    use core::f64::consts::{FRAC_PI_2, TAU};
    let turn = Cylinder::new(
        frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
        mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, 10.0 * TAU, 10.0).unwrap();
    let net = Surface::Cylinder(turn).to_nurbs(&over).unwrap();
    let net = net.with_period(ParamAxis::U).unwrap();
    let period = net.period(ParamAxis::U).unwrap();
    let wall = Surface::Nurbs(Arc::new(net));
    let stop = Stop::new();
    for copy in [-2.0, -1.0, 0.0, 1.0, 2.0] {
        let mut b = rim_law_round(wall.clone(), &[2.0, 3.0]);
        let [cap, side] = b.supports.clone();
        let on = Point2::new(copy * period, 8.0);
        let rail = Line2::new(on, Vec2::new(10.0, 0.0)).unwrap();
        b.supports = [cap, side.with_rail(Curve2::Line(rail))];
        // over the lines at one and two quarters
        for along in [run(0.3, 3.3), run(FRAC_PI_2, 3.3)] {
            let got = b.balls_fold(along, AIM, [false; 2], &stop).unwrap();
            assert_eq!(got, Folding::Clear, "copy {copy} over {along:?}");
        }
        let got = b
            .balls_fold(run(-0.3, 0.3), AIM, [false; 2], &stop)
            .unwrap();
        assert!(!got.is_clear(), "copy {copy}, over the seam");
        // how far the wall may stand from the stored one, read on the copy and at home
        let off = |copy: f64| {
            let at = Point2::new(copy * period + 0.25 * period, 8.0);
            let on = |x: f64| Ivl::from(x);
            let w = side.wall(at, [Approach::Below, Approach::Above]).unwrap();
            let j = w.apart(on(at.x), on(at.y)).ok().unwrap();
            j.map(|j| [j.p.x, j.p.y, j.p.z].map(Ivl::mag))
        };
        let (here, home) = (off(copy), off(0.0));
        assert_eq!(here.is_some(), home.is_some(), "copy {copy}");
        for (a, b) in here.iter().flatten().zip(home.iter().flatten()) {
            assert!(
                (a - b).abs() <= 1e-6 * b,
                "copy {copy}: {a:e} at home {b:e}"
            );
        }
    }
}

/// Truth row (PF6407): the touch circle at a station on the wall's knot line, read from either
/// side, is the one on the cylinder itself (a law's joint there ends both its rounds on it).
#[test]
fn a_touch_circle_on_a_walls_knot_line_is_the_cylinders() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let cylinder = Surface::Cylinder(
        Cylinder::new(
            frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
            mm(10.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let over = Extent2d::from_bounds(0.0, 0.0, 10.0 * PI, 10.0).unwrap();
    let twin = Surface::Nurbs(Arc::new(cylinder.to_nurbs(&over).unwrap()));
    for side in [Approach::Below, Approach::Above] {
        let [on_cylinder, on_twin] = [&cylinder, &twin].map(|wall| {
            let b = rim_law_round(wall.clone(), &[2.0, 3.0]);
            let st = super::station::solve(&b, FRAC_PI_2).unwrap();
            b.section_circle(&st, side).unwrap()
        });
        assert!(
            (on_cylinder.0 - on_twin.0).length() <= 1e-12,
            "{on_cylinder:?} vs {on_twin:?}"
        );
        assert!((on_cylinder.1 - on_twin.1).abs() <= 1e-12);
    }
}

impl Blend {
    /// The radius [`Blend::balls_fold`] refuses the run `along` at, folded or undecided; `None`
    /// where it is clear.
    fn refused_at(&self, along: Extent1d, tol: f64, stop: &Stop) -> Result<Option<f64>, Stopped> {
        Ok(match self.balls_fold(along, tol, [false; 2], stop)? {
            Folding::Clear => None,
            Folding::Folds { radius } | Folding::Undecided { radius } => Some(radius),
            Folding::ClearToClose { .. } => panic!("no end is tangent"),
        })
    }
}

/// An operation's accuracy, in mm, as [`Blend::balls_fold`] takes it.
const AIM: f64 = 1e-5;

/// A wall standing near `y = 0`, the ball on its `+y` side: `u` runs along `x` on the knots
/// `along`, `v` along `z` on the knots `up` (degree 1), its points `[i along][j up]`.
fn standing_wall(degree: usize, along: &[f64], up: &[f64], points: &[[f64; 3]]) -> Surface {
    let u = KnotVector::new(degree, along.to_vec()).unwrap();
    let v = KnotVector::new(1, up.to_vec()).unwrap();
    let rows = up.len() - 2;
    let net = Net::new(points.len() / rows, rows, points.to_vec()).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
}

/// The rolling ball of the linear radius law `values` over `x` from 0 to 20 between the plane
/// `z = 0` and `wall` ([`standing_wall`]), whose foot at `x = 10` is near `at`.
fn wall_law_round(wall: Surface, at: Point2, values: [f64; 2]) -> Blend {
    wall_law_round_up(wall, at, values, 0.0)
}

/// [`wall_law_round`] with the plane, and the spine on it, at the height `up`.
fn wall_law_round_up(wall: Surface, at: Point2, values: [f64; 2], up: f64) -> Blend {
    wall_round_by(Measure::Radius, wall, at, values, up)
}

/// [`wall_law_round_up`] with the law read as `measure`.
fn wall_round_by(measure: Measure, wall: Surface, at: Point2, values: [f64; 2], up: f64) -> Blend {
    let floor = Point3::new(0.0, 0.0, up);
    let law = Law::new(measure, LawRound::RollingBall, &values, 0.0, 0.05).unwrap();
    let rail = Line2::new(Point2::new(at.x - 10.0, at.y), Vec2::new(1.0, 0.0)).unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(plane(floor, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(Arc::new(wall), Side::Back, Curve2::Line(rail)),
        ],
        Curve::Line(Line::new(floor, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (PF6407, t2 1222aQ): a wall flat to `x = 19.5` and, past a `C1` knot line there,
/// `y = a s^2 (1 - s / 0.75)`, `s = x - 19.5`: at the line its curvature is `2 a`, hollow
/// toward the ball. The knot stands at `1e6` and `x` runs 1000 to one in `u`, so the run's end,
/// half a unit past the line, is `5e-4` past it in `u`, inside the margin a foot is looked for
/// near a knot by (`1e-9 (1 + |k|)`, `1e-3`). A ball of radius 1.4 to 1.6 does not fit the hollow
/// of radius 0.5 (`a = 1`) and does fit one of radius 5 (`a = 0.1`) and the flat wall: the
/// piece past the line is judged however near the feet end to it.
#[test]
fn a_hollow_just_past_a_far_off_knot_is_judged() {
    let k = 1.0e6;
    let (lo, hi) = (k - 0.0195, k + 0.01);
    let along = [lo, lo, lo, lo, k, k, hi, hi, hi, hi];
    let round = |a: f64| {
        // the second piece's Bezier heights over `s` from 0 to 10
        let high = [
            0.0,
            0.0,
            0.0,
            0.0,
            a * 100.0 / 3.0,
            a * (100.0 - 1000.0 / 0.75),
        ];
        let x = [0.0, 6.5, 13.0, 19.5 + 10.0 / 3.0, 19.5 + 20.0 / 3.0, 29.5];
        let points: Vec<[f64; 3]> = x
            .iter()
            .zip(high)
            .flat_map(|(&x, y)| [[x, y, 0.0], [x, y, 10.0]])
            .collect();
        let wall = standing_wall(3, &along, &[0.0, 0.0, 10.0, 10.0], &points);
        wall_law_round(wall, Point2::new(lo + 0.01, 1.5), [1.4, 1.6])
    };
    let stop = Stop::new();
    for a in [0.0, 0.1] {
        assert_eq!(
            round(a).refused_at(run(0.0, 20.0), AIM, &stop).unwrap(),
            None,
            "{a}"
        );
    }
    let got = round(1.0).refused_at(run(0.0, 20.0), AIM, &stop).unwrap();
    assert!(got.is_some_and(|r| (1.4..=1.6).contains(&r)), "{got:?}");
}

/// Two knot lines `4e-4` apart at `1e6`, both within the margin a foot is looked for near a
/// knot by, on a flat wall: each span is judged across the line its feet reach.
#[test]
fn two_knot_lines_nearer_than_the_margin_are_no_fold() {
    let k = 1.0e6;
    let along = [k - 0.01, k - 0.01, k, k + 4e-4, k + 0.02, k + 0.02];
    let points: Vec<[f64; 3]> = [0.0, 10.0, 10.4, 30.0]
        .iter()
        .flat_map(|&x| [[x, 0.0, 0.0], [x, 0.0, 10.0]])
        .collect();
    let wall = standing_wall(1, &along, &[0.0, 0.0, 10.0, 10.0], &points);
    let b = wall_law_round(wall, Point2::new(k, 2.5), [2.0, 3.0]);
    assert_eq!(
        b.refused_at(run(0.0, 20.0), AIM, &Stop::new()).unwrap(),
        None
    );
}

/// Truth row (PF6407, t2 1222aQ): two flat walls meeting on a full knot at 0.75 degrees, less
/// than the surface check calls a crease. A ball of radius 2.5 has two centres off the line,
/// 0.033 apart: hollow, it cannot stand in the corner; proud, it rolls on it. Neither is a round
/// of the two walls alone, so neither is clear. With no angle the line is no fold.
#[test]
fn a_wall_bent_less_than_a_degree_at_a_knot_is_not_clear() {
    let slope = fmath::tan(0.75_f64.to_radians());
    let stop = Stop::new();
    for (bend, clear) in [(0.0, true), (slope, false), (-slope, false)] {
        let points: Vec<[f64; 3]> = [(0.0, 0.0), (10.0, 0.0), (30.0, 20.0 * bend)]
            .iter()
            .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 10.0]])
            .collect();
        let along = [0.0, 0.0, 10.0, 30.0, 30.0];
        let wall = standing_wall(1, &along, &[0.0, 0.0, 10.0, 10.0], &points);
        let b = wall_law_round(wall, Point2::new(10.0, 2.5), [2.0, 3.0]);
        let got = b.refused_at(run(0.0, 20.0), AIM, &stop).unwrap();
        assert_eq!(got.is_none(), clear, "{bend}: {got:?}");
    }
}

/// Truth row (PF6407, t2 1222dU): two flat walls meeting on a full knot at 1e-4 rad, a ball of
/// radius 3 there. Its foot jumps by `3 x 1e-4` mm, hollow or proud, thirty times an accuracy
/// of 1e-5, wherever the body stands: moved `1e9` along the knot line it is no more clear. Nor is
/// it at an accuracy of 1e-2, which holds the jump.
#[test]
fn a_jump_is_no_clearer_far_from_the_origin() {
    let stop = Stop::new();
    let round = |bend: f64, up: f64| {
        let points: Vec<[f64; 3]> = [(0.0, 0.0), (10.0, 0.0), (30.0, 20.0 * bend)]
            .iter()
            .flat_map(|&(x, y)| [[x, y, up], [x, y, up + 10.0]])
            .collect();
        let along = [0.0, 0.0, 10.0, 30.0, 30.0];
        let wall = standing_wall(1, &along, &[0.0, 0.0, 10.0, 10.0], &points);
        wall_law_round_up(wall, Point2::new(10.0, 3.0), [2.9, 3.1], up)
    };
    for bend in [1e-4, -1e-4] {
        for up in [0.0, 1e9] {
            // undecided at 1e-2 too, though the jump is under it: proud, the ball rolls on the
            // line while neither piece holds its foot, and hollow it touches both at once. How
            // small the jump is does not say the section went forward over it (t2 1222mX)
            for tol in [AIM, 1e-2] {
                let got = round(bend, up).refused_at(run(0.0, 20.0), tol, &stop);
                assert!(got.unwrap().is_some(), "{bend} at {up} within {tol}");
            }
        }
    }
    let flat = round(0.0, 0.0).refused_at(run(0.0, 20.0), AIM, &stop);
    assert_eq!(flat.unwrap(), None);
}

/// Truth row (PF6407, t2 1222mX): the wall falls away by 1e-7 past `x = 10`. At
/// `t = 10.00000015` the flat's root is `x = t`, past its end, and the tilted piece's, with a
/// normal leaning by `r b`, is `9.99999985`, before its start: neither stands on its own piece, and
/// the foot read from one to the other steps back. So the crossing is not certified, though the
/// step is far under the accuracy.
#[test]
fn a_foot_read_past_both_pieces_ends_is_no_crossing() {
    let b = 1e-7;
    let points: Vec<[f64; 3]> = [(0.0, 0.0), (10.0, 0.0), (30.0, -20.0 * b)]
        .iter()
        .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 10.0]])
        .collect();
    let along = [0.0, 0.0, 10.0, 30.0, 30.0];
    let wall = standing_wall(1, &along, &[0.0, 0.0, 10.0, 10.0], &points);
    let round = wall_law_round(wall, Point2::new(10.0, 3.0), [2.9, 3.1]);
    // the two required feet, from the closed form
    let t = 10.0 + 1.5e-7;
    let r = 2.9 + 0.2 * t / 20.0;
    assert!(t > 10.0 && t - r * b / (1.0 + b * b).sqrt() < 10.0);
    let got = round.refused_at(run(0.0, 20.0), AIM, &Stop::new()).unwrap();
    assert!(got.is_some());
}

/// Truth row (PF6407, t2 1222dU): the ball's jump is not the residual the bend leaves. Past
/// `x = 10` the wall leaves its flat at `t = 2e-6` and hollows as `y = t s + s^2 / (2 R)`,
/// `R = 4`, for a ball of radius 3. Its offset point there misses by `6e-6`, under the
/// accuracy of 1e-5, but the offset curve's radius is only 1, so the foot runs on by
/// `6e-6 / (1 - 3 / 4)`, `2.4e-5`. With no bend the same hollow is clear, so the bend alone is
/// what the run is refused for. The run ends at 10.072 so that
/// the scan's first station past the line is 0.005 past it: Newton from the flat side stops short
/// at one farther (its next step, on the hollow, is longer than its first).
#[test]
fn a_small_bend_before_a_tight_hollow_is_a_long_jump() {
    let stop = Stop::new();
    for (bend, clear) in [(2e-6, false), (0.0, true)] {
        let x = [0.0, 5.0, 10.0, 11.0, 12.0];
        let high = [0.0, 0.0, 0.0, bend, 2.0 * bend + 4.0 / 8.0];
        let points: Vec<[f64; 3]> = (x.iter().zip(high))
            .flat_map(|(&x, y)| [[x, y, 0.0], [x, y, 10.0]])
            .collect();
        let along = [0.0, 0.0, 0.0, 10.0, 10.0, 12.0, 12.0, 12.0];
        let wall = standing_wall(2, &along, &[0.0, 0.0, 10.0, 10.0], &points);
        let b = wall_law_round(wall, Point2::new(10.0, 3.0), [3.1, 2.9]);
        // bent, it is undecided at 1e-3 too, which holds the whole jump: at the line the ball
        // touches both pieces at once and its foot jumps from one to the other, and an accuracy
        // that holds the jump does not say the section went forward over it (t2 1222mX)
        for tol in [AIM, 1e-3] {
            let got = b.refused_at(run(9.0, 10.072), tol, &stop).unwrap();
            assert_eq!(got.is_none(), clear, "{bend} within {tol}: {got:?}");
        }
    }
}

/// Truth row (PF6407): a wall flat to a `C1` knot line and `y = s^2 / 16` past it, a hollow of
/// 8, the line leaning by `x = 10 + z / 2`. A ball by a radius law crosses it with its touch
/// circle turning evenly: the circle's plane follows the normals, which meet there. By a
/// chord's width the radius is `w / |m1 - m2|`, whose rate starts to change by `0.5 / 8 / 2` of
/// it at the line, so the circle's plane jumps there with the ball at rest. That jump is not
/// enclosed, so the round is not certified clear.
#[test]
fn a_chords_width_is_not_certified_where_the_curvature_jumps() {
    let points: Vec<[f64; 3]> = [(0.0, 0.0), (5.0, 0.0), (12.0, 0.0), (14.0, 1.0)]
        .iter()
        .flat_map(|&(x, y)| [[x, y, 0.0], [x + 5.0, y, 10.0]])
        .collect();
    let along = [0.0, 0.0, 0.0, 10.0, 14.0, 14.0, 14.0];
    let wall = standing_wall(2, &along, &[0.0, 0.0, 10.0, 10.0], &points);
    let stop = Stop::new();
    let folds = |measure: Measure, scale: f64| {
        let at = Point2::new(8.75, 2.5);
        let b = wall_round_by(measure, wall.clone(), at, [2.0 * scale, 3.0 * scale], 0.0);
        b.refused_at(run(10.0, 12.5), AIM, &stop).unwrap()
    };
    assert_eq!(folds(Measure::Radius, 1.0), None);
    assert!(folds(Measure::ChordWidth, core::f64::consts::SQRT_2).is_some());
}

/// Truth row (PF6407, t2 1222aQ): a wall with a knot line each way, `x = 10` and `z = 2.5`, the
/// ball's foot crossing both at one station (its height is the radius, 2 to 3 over the run).
/// Flat, it is clear; with the part past `x = 10` turned by 0.75 degrees from `z = 2.5` up (less
/// below), the feet cross the corner onto a turned wall, and it is not.
#[test]
fn a_bend_met_at_a_corner_of_two_knot_lines_is_not_clear() {
    let slope = fmath::tan(0.75_f64.to_radians());
    let stop = Stop::new();
    for (bend, clear) in [(0.0, true), (slope, false), (-slope, false)] {
        let y = 10.5 * bend;
        let points = [
            [0.0, 0.0, -10.0],
            [0.0, 0.0, 2.5],
            [0.0, 0.0, 5.0],
            [10.0, 0.0, -10.0],
            [10.0, 0.0, 2.5],
            [10.0, 0.0, 5.0],
            [20.5, 0.0, -10.0],
            [20.5, y, 2.5],
            [20.5, y, 5.0],
        ];
        let along = [0.0, 0.0, 10.0, 20.5, 20.5];
        let wall = standing_wall(1, &along, &[-10.0, -10.0, 2.5, 5.0, 5.0], &points);
        let b = wall_law_round(wall, Point2::new(10.0, 2.5), [2.0, 3.0]);
        let got = b.refused_at(run(0.0, 20.0), AIM, &stop).unwrap();
        assert_eq!(got.is_none(), clear, "{bend}: {got:?}");
    }
}

/// Row PF6407 (t2 1222oF): the same half cylinder's round is judged on its NURBS form as on the
/// cylinder wherever it stands: turned, moved, 2000 times as large, and at `z = 1e9`.
#[test]
fn a_turned_or_far_walls_knot_line_is_not_a_fold() {
    use core::f64::consts::PI;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let turned = (Point3::new(3.7, -91.3, 12.9), Vec3::new(0.3, -0.7, 0.65));
    for ((o, axis), k) in [
        (turned, 1.0),
        (turned, 2000.0),
        ((Point3::new(0.0, 0.0, 1e9), up), 1.0),
    ] {
        let wall = Cylinder::new(frame(o, axis), mm(10.0 * k), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 10.0 * k * PI, 10.0 * k).unwrap();
        let wall = Surface::Cylinder(wall);
        let twin = Surface::Nurbs(Arc::new(wall.to_nurbs(&over).unwrap()));
        for (form, wall) in [("cylinder", wall), ("twin", twin)] {
            let b = rim_law_round_on(o, axis, k, wall, &[2.0, 3.0]);
            let got = b.refused_at(run(0.0, PI), AIM * k, &Stop::new()).unwrap();
            assert_eq!(got, None, "{form} at {o:?}, {k} times");
        }
    }
}

/// Row PF6407 (t2 1222oF): a point moved by less than the accuracy beside a line can still turn
/// the wall by more. The last flat, `1e-3` long, rises by `6.4e-12`: the corrected wall is flat
/// there, `6.4e-12` from the stored one, and the ball of 3, its normal turned by `6.4e-9`,
/// stands `1.9e-8` aside. Cleared at an accuracy of `1e-6`, not at `1e-9`; with no rise at both.
#[test]
fn a_short_handles_turn_is_held_to_the_accuracy() {
    let (h, rise) = (1e-3, 6.4e-12);
    for (rise, tol, clear) in [
        (rise, 1e-6, true),
        (rise, 1e-9, false),
        (0.0, 1e-6, true),
        (0.0, 1e-9, true),
    ] {
        // the wall's far end gives its `y` a room of `7.1e-12`
        let points: Vec<[f64; 3]> = [(-50.0, -1000.0), (-5.0, 0.0), (10.0, 0.0), (10.0 + h, rise)]
            .iter()
            .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 10.0]])
            .collect();
        let along = [-50.0, -50.0, -5.0, 10.0, 10.0 + h, 10.0 + h];
        let wall = standing_wall(1, &along, &[0.0, 0.0, 10.0, 10.0], &points);
        let round = wall_law_round(wall, Point2::new(10.0, 3.0), [2.9, 3.1]);
        let got = round
            .refused_at(run(0.0, 10.0 + 0.5 * h), tol, &Stop::new())
            .unwrap();
        assert_eq!(
            got.is_none(),
            clear,
            "a rise of {rise:e} at {tol:e}: {got:?}"
        );
    }
}

/// `n`'s corrected net, one with no smooth line where there is none.
fn corrected(n: &NurbsSurface<3>) -> Corrected {
    super::super::corrected::corrected(n).unwrap_or(Corrected {
        smooth: [Vec::new(), Vec::new()],
        moved: Vec::new(),
    })
}

/// The largest of a corrected net's moves, by coordinate.
fn most_moved(c: &Corrected) -> [f64; 3] {
    c.moved.iter().fold([0.0; 3], |[a, b, d], [x, y, z]| {
        [a.max(*x), b.max(*y), d.max(*z)]
    })
}

/// Row PF6407 (t2 1222oF): the NURBS form of a turned, moved and scaled half cylinder has its
/// quarters' line smooth on the corrected net, no point of which stands further from its stored
/// place than 64 half units in the last place of the net's largest value of that coordinate.
#[test]
fn a_turned_cylinders_quarters_meet_on_the_corrected_net() {
    use core::f64::consts::PI;
    for (o, axis, r) in [
        (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), 10.0),
        (
            Point3::new(3.7, -91.3, 12.9),
            Vec3::new(0.3, -0.7, 0.65),
            10.1,
        ),
        (Point3::new(1e6, -1e6, 0.0), Vec3::new(0.6, 0.0, 0.8), 0.37),
        (Point3::new(0.0, 0.0, 1e9), Vec3::new(0.0, 0.0, 1.0), 7.3),
        (
            Point3::new(7400.0, 1.0, -2e4),
            Vec3::new(-0.2, 0.9, 0.4),
            20_200.0,
        ),
    ] {
        let wall = Cylinder::new(frame(o, axis), mm(r), Sense::Forward).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, r * PI, r).unwrap();
        let twin = Surface::Cylinder(wall).to_nurbs(&over).unwrap();
        let c = corrected(&twin);
        assert_eq!(c.smooth[0].len(), 1, "{o:?} {axis:?} {r}");
        let size = twin.points().points().iter().fold([0.0_f64; 3], |m, p| {
            core::array::from_fn(|i| m[i].max(p[i].abs()))
        });
        for (d, s) in most_moved(&c).iter().zip(size) {
            // the size is read back rounded
            assert!(*d <= 32.01 * f64::EPSILON * s, "{d:e} of {s}");
        }
    }
}

/// Row PF6407 (t2 1222oF): a wall whose second flat turns away by a rise of `d` at its end is
/// smooth on the corrected net up to the permitted move, both ways, and a bend just beyond it
/// is a bend. A coordinate has its own allowance: the wall standing at `z = 1e9` does not let its
/// `y` move further. Three lines in a row add their moves, held to the same allowance.
#[test]
fn a_correction_is_held_to_the_stored_points_rounding() {
    let wall = |high: &[f64], up: f64| {
        let points: Vec<[f64; 3]> = (high.iter().enumerate())
            .flat_map(|(i, &y)| [up, up + 10.0].map(|z| [10.0 * i as f64, 4.0 + y, z]))
            .collect();
        let last = (high.len() - 1) as f64;
        let mut along: Vec<f64> = (0..high.len()).map(|i| i as f64).collect();
        along.insert(0, 0.0);
        along.push(last);
        let Surface::Nurbs(n) = standing_wall(1, &along, &[0.0, 0.0, 1.0, 1.0], &points) else {
            unreachable!("a NURBS wall")
        };
        n
    };
    // 32 units of `EPSILON` at 4, whose own rounding is 4 `EPSILON`
    let room = 128.0 * f64::EPSILON;
    for sign in [1.0, -1.0] {
        for up in [0.0, 1e9] {
            let within = corrected(&wall(&[0.0, 0.0, sign * 0.9 * room], up));
            assert_eq!(within.smooth[0], [1.0], "{sign} {up}");
            let [x, y, z] = most_moved(&within);
            assert!((y - 0.9 * room).abs() <= 8.0 * f64::EPSILON, "{y:e}");
            assert!(x <= 1e-13 && z <= 1e-15 * (up + 10.0), "{x:e} {z:e}");
            for d in [1.1 * room, 1e-7] {
                let past = corrected(&wall(&[0.0, 0.0, sign * d], up));
                assert!(past.smooth[0].is_empty(), "{sign} {d:e} {up}");
                assert_eq!(most_moved(&past), [0.0; 3]);
            }
        }
        // each line's bend alone fits; put straight in turn, the points stand 1, 3 and 6 off
        let bent = |d: f64| corrected(&wall(&[0.0, 0.0, d, 3.0 * d, 6.0 * d], 0.0));
        let three = bent(sign * 0.15 * room);
        assert_eq!(three.smooth[0], [1.0, 2.0, 3.0]);
        let y = most_moved(&three)[1];
        assert!((y - 0.9 * room).abs() <= 0.05 * room, "{y:e}");
        assert_eq!(bent(sign * 0.25 * room).smooth[0].len(), 2);
    }
}

/// Row PF6407 (t2 1222wJ): a move too small for `f64` is a move. The step in `x` is one half, so
/// the last row's `y` moves by half the least subnormal, which rounds to nought. Where `y` has no
/// room the line is a bend; where the other column's `y` gives it some, the move is enclosed.
#[test]
fn a_move_under_the_least_subnormal_is_not_nought() {
    let least = f64::from_bits(1);
    for (y, smooth) in [(0.0, 0), (1.0, 1)] {
        let points: Vec<[f64; 3]> = [(0.0, -least), (2.0, 0.0), (3.0, 0.0)]
            .iter()
            .flat_map(|&(x, low)| [[x, low, 0.0], [x, if y > 0.0 { y } else { low }, 1.0]])
            .collect();
        let Surface::Nurbs(n) = standing_wall(
            1,
            &[0.0, 0.0, 1.0, 2.0, 2.0],
            &[0.0, 0.0, 1.0, 1.0],
            &points,
        ) else {
            unreachable!("a NURBS wall")
        };
        let c = corrected(&n);
        assert_eq!(c.smooth[0].len(), smooth, "{y}");
        if smooth > 0 {
            // the last row's first point
            let [x, up, z] = c.moved[4];
            assert!(up > 0.0 && up <= 1e-299, "{up:e}");
            assert_eq!([x, z], [0.0; 2]);
        }
    }
}

/// Row PF6407 (t2 1222xJ): the allowance of a coordinate near the end of the range is its share
/// all the same. The last row's `y` stands `2^1019` up, a bend, and is not put back to nought.
#[test]
fn a_bend_near_the_end_of_the_range_is_a_bend() {
    let high = f64::from_bits((1019 + 1023) << 52);
    let points: Vec<[f64; 3]> = [(0.0, 0.0), (2.0, 0.0), (3.0, high)]
        .iter()
        .flat_map(|&(x, y)| [0.0, 1.0].map(|z| [x, y, z]))
        .collect();
    let along = [0.0, 0.0, 1.0, 2.0, 2.0];
    let Surface::Nurbs(n) = standing_wall(1, &along, &[0.0, 0.0, 1.0, 1.0], &points) else {
        unreachable!("a NURBS wall")
    };
    let c = super::super::corrected::corrected(&n);
    assert!(c.is_none(), "{c:?}");
}

/// The rolling ball of the linear law `law` over the spine that runs straight, `x = t`, to 10 and
/// bends, `y = 0.04 (t - 10)^2`, past it, between `z = 0` and `y = 0`; the same `backwards`.
fn round_on_a_bend(law: [f64; 2], backwards: bool) -> Blend {
    let mut p = vec![
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [15.0, 0.0, 0.0],
        [20.0, 4.0, 0.0],
    ];
    let mut law = law;
    if backwards {
        p.reverse();
        law.reverse();
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 10.0, 20.0, 20.0, 20.0]).unwrap();
    let spine = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, p, None).unwrap()));
    let law = Law::new(Measure::Radius, LawRound::RollingBall, &law, 0.0, 0.05).unwrap();
    let on = |z: Vec3| Support::new(Arc::new(plane(Point3::ORIGIN, z)), Side::Front, edge_rail());
    Blend::new(
        [on(Vec3::new(0.0, 0.0, 1.0)), on(Vec3::new(0.0, 1.0, 0.0))],
        spine,
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (PF6966): the touch circle jumps where the spine of
/// `a_touch_circle_where_the_spine_starts_to_bend_is_its_own_sides` starts to bend, its centre by
/// 0.031 and the middle of its arc by 0.0129, its feet and the ball's centre staying: the balls are not one round across it, whichever way the radius goes. A
/// law whose circle turns by less than the accuracy is, and so is either part by itself.
#[test]
fn a_round_does_not_run_over_a_jump_of_its_touch_circle() {
    for law in [[2.0, 3.0], [3.0, 2.0]] {
        for backwards in [false, true] {
            let b = round_on_a_bend(law, backwards);
            let folds = |a: f64, z: f64| {
                b.balls_fold(run(a, z), AIM, [false; 2], &Stop::new())
                    .unwrap()
            };
            let over = folds(2.0, 13.0);
            assert!(
                matches!(over, Folding::Undecided { radius } if (radius - 2.5).abs() < 1e-9),
                "{law:?} {backwards}: {over:?}"
            );
            assert_eq!(folds(2.0, 10.0), Folding::Clear, "{law:?} {backwards}");
            assert_eq!(folds(10.0, 13.0), Folding::Clear, "{law:?} {backwards}");
        }
    }
    let slight = round_on_a_bend([2.0, 2.0 + 1e-7], false);
    assert_eq!(
        slight
            .balls_fold(run(2.0, 13.0), AIM, [false; 2], &Stop::new())
            .unwrap(),
        Folding::Clear
    );
}

/// Truth row (PF6407, t2 1222aQ): a touch circle at a spine's knot where the spine starts to
/// bend is its own side's. The spine is `x = t` to 10 and `y = 0.04 (t - 10)^2` past it, the
/// supports `z = 0` and `y = 0`, the radius 2.5 there and growing by `r' = 0.05`. The centre's
/// tangent is `(1 - 0.08 r, r', r')` above the knot (the station's plane turns at 0.08) and
/// `(1, r', r')` below. The same spine run backwards gives each circle from the other side, so a
/// round ending at its high parameter reads it from below and one starting there from above.
#[test]
fn a_touch_circle_where_the_spine_starts_to_bend_is_its_own_sides() {
    let blend = |backwards: bool| round_on_a_bend([2.0, 3.0], backwards);
    let (r, dr) = (2.5, 0.05);
    let want = |along: f64| {
        let d = Vec3::new(along, dr, dr);
        // from the centre to the foot on `z = 0`
        let m = Vec3::new(0.0, 0.0, -r);
        let off = d * (m.dot(d) / d.dot(d));
        (Point3::new(10.0, r, r) + off, (m - off).length())
    };
    let (straight, bending) = (want(1.0), want(1.0 - 0.08 * r));
    assert!((straight.0 - bending.0).length() > 0.02);
    for (backwards, side, (centre, radius)) in [
        (false, Approach::Below, straight),
        (false, Approach::Above, bending),
        (true, Approach::Above, straight),
        (true, Approach::Below, bending),
    ] {
        let b = blend(backwards);
        let st = super::station::solve(&b, 10.0).unwrap();
        let (c, got) = b.section_circle(&st, side).unwrap();
        assert!(
            (c - centre).length() <= 1e-9,
            "{backwards} {side:?}: {c:?} vs {centre:?}"
        );
        assert!(
            (got - radius).abs() <= 1e-9,
            "{backwards} {side:?}: {got} vs {radius}"
        );
    }
}

/// Truth row (PF6966): a net that ends at the knot of
/// `a_touch_circle_where_the_spine_starts_to_bend_is_its_own_sides` ends on the circle of its own
/// side, in every mode. Its last row read from the knot's far side is the next round's circle,
/// 0.0129 away half way round, and the spans beside it halve toward the knot to the floor.
#[test]
fn a_net_ends_on_its_own_sides_touch_circle_at_a_spines_knot() {
    let (r, dr) = (2.5, 0.05);
    for backwards in [false, true] {
        for from_below in [true, false] {
            let b = round_on_a_bend([2.0, 3.0], backwards);
            let turns = from_below == backwards;
            let along = if from_below {
                run(if backwards { 7.0 } else { 2.0 }, 10.0)
            } else {
                run(10.0, if backwards { 18.0 } else { 13.0 })
            };
            let d = Vec3::new(if turns { 1.0 - 0.08 * r } else { 1.0 }, dr, dr);
            let m = Vec3::new(0.0, 0.0, -r);
            let off = d * (m.dot(d) / d.dot(d));
            let (centre, radius) = (Point3::new(10.0, r, r) + off, (m - off).length());
            let proved = net(&b, along, 1e-6);
            let sampled = b
                .to_nurbs_sampled(
                    along,
                    &[],
                    &[],
                    1e-6,
                    NetFit::Exact,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
            for n in [&proved, &sampled] {
                let dom = n.net().domain();
                let u = if from_below {
                    dom.x_interval().max()
                } else {
                    dom.x_interval().min()
                };
                for k in 0..=8 {
                    let v = dom.y_interval().min() + dom.y_interval().length() * f64::from(k) / 8.0;
                    let p = Point3::from_array(n.net().point([u, v], ABOVE).unwrap()) - centre;
                    let apart = (p.length() - radius).abs().max(p.dot(d).abs());
                    assert!(apart <= 1e-9, "{backwards} {from_below} {v}: {apart}");
                }
                let least = (n.spans().iter())
                    .map(|s| s.along().length())
                    .fold(f64::INFINITY, f64::min);
                assert!(least > 0.1, "{backwards} {from_below}: a span of {least}");
            }
        }
    }
}

/// A span's control points that make no net are refused by what is wrong with them.
#[test]
fn a_spans_fault_is_named() {
    use super::{SpanCause, coefs_fault};
    let row = |w: f64| vec![[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, w]];
    assert_eq!(coefs_fault(&[row(1.0), row(0.5)]), None);
    assert_eq!(
        coefs_fault(&[row(1.0), row(-0.5)]),
        Some(SpanCause::Weight(-0.5))
    );
    assert_eq!(coefs_fault(&[row(f64::NAN)]), Some(SpanCause::NotFinite));
}

/// The sections a sampled span end is differenced from are refused where one has other control
/// points than the rest: a touch circle of five beside a great circle of three was read as if the
/// missing two stood at nought (row PF6966). Every section of one blend now has as many, so no
/// blend reaches the refusal.
#[test]
fn sections_of_other_lengths_have_no_difference() {
    use super::{NetError, SpanCause, rows_alike};
    let row = |n: usize| vec![[0.0, 0.0, 0.0, 1.0]; n];
    let (q, t) = (row(5), [0.5, 0.75]);
    assert_eq!(rows_alike(&q, [&row(5), &row(5)], t), Ok(()));
    assert_eq!(rows_alike(&q, [], t), Ok(()));
    for beside in [[&row(5), &row(3)], [&row(6), &row(5)]] {
        let cause = SpanCause::Shape;
        assert_eq!(rows_alike(&q, beside, t), Err(NetError::Span { t, cause }));
    }
}

/// The rolling ball of a radius from 1 to 2 over half the turn of the top rim of a cylinder of
/// radius 10 and height 10 whose axis stands at `x = off`, the ball inside.
fn rim_law_round_off(off: f64) -> Blend {
    use core::f64::consts::PI;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let top = Point3::new(off, 0.0, 10.0);
    let wall = Cylinder::new(
        frame(Point3::new(off, 0.0, 0.0), z),
        mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    let law = Law::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[1.0, 2.0],
        0.0,
        1.0 / PI,
    )
    .unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(plane(top, z)),
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(8.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(Surface::Cylinder(wall)),
                Side::Back,
                Curve2::Line(Line2::new(Point2::new(0.0, 8.0), Vec2::new(10.0, 0.0)).unwrap()),
            ),
        ],
        Curve::Circle(Circle::new(frame(top, z), mm(10.0), Sense::Forward).unwrap()),
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (PF6858): moving a body moves its balls and changes nothing else, so a span's
/// proved progress is the same wherever the body stands, but for the coordinates' rounding (a
/// tenth is allowed for it). A law from 1 to 2 round half a cylinder's top, 2000 off: read about
/// the world's origin the bound fell with the distance, and the run was cut into some forty
/// times the spans.
#[test]
fn a_spans_progress_does_not_fall_far_from_the_origin() {
    use core::f64::consts::PI;
    let stop = Stop::new();
    let least = |off: f64| {
        let b = rim_law_round_off(off);
        let seeds = super::Seeds::marched(&b, 0.0, PI, &stop).unwrap();
        let (from, to) = (PI / 4.0, PI / 4.0 + PI / 1024.0);
        super::progress_over(&b, [from, to], &seeds, AIM)
            .unwrap_or_else(|| panic!("no feet proved at {off}"))
            .least
    };
    let near = least(0.0);
    assert!(near > 0.0, "{near}");
    for off in [500.0, -2000.0] {
        let far = least(off);
        assert!(far >= 0.9 * near, "{far} at {off}, {near} at 0");
    }
}

/// The round where a post's cavity (radius 10 about `z`) meets its ceiling `z = 10`, rounded
/// by 6 (PF1552's one-post shell): the ball's centre runs on the circle of radius 4 at height
/// 4, inside the ball's own radius, so the round is a spindle torus, no analytic kind.
fn post_rim() -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let wall = Surface::Cylinder(
        Cylinder::new(frame(Point3::ORIGIN, z), mm(10.0), Sense::Forward).unwrap(),
    );
    let ceiling = plane(Point3::new(0.0, 0.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 0.0, 4.0), z),
            mm(4.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            Support::new(
                Arc::new(ceiling),
                // the ball is below the ceiling and inside the wall
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(4.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(wall),
                Side::Back,
                // the wall's u is arc length round it (radius 10), its v the height
                Curve2::Line(Line2::new(Point2::new(0.0, 4.0), Vec2::new(10.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        Size::Constant(mm(6.0)),
        Section::Circle,
    )
    .unwrap()
}

/// The point of `n` at the spine parameter `t` and the section's `tau`, through its leader.
fn led_point(n: &BlendNet, t: f64, tau: f64) -> Point3 {
    let [x, y, z] = n.net().point([n.leader().u(t), tau], ABOVE).unwrap();
    Point3::new(x, y, z)
}

/// Truth row (PF1552, the pin's exact round of class Circle with a revolution net): the post
/// rim's spindle round is revolved exactly, 3 spans for three quarters of a turn (the pin's
/// 3) and 4 for the whole turn, each within its rounding of the spindle torus; its feet at
/// every spine parameter are the station's, through the leader map.
#[test]
fn a_spindle_rounds_revolution_net_is_exact() {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    let b = post_rim();
    let three = b
        .to_nurbs_revolved(run(0.0, 1.5 * PI), 1e-9)
        .unwrap()
        .unwrap();
    assert!(matches!(three.leader(), super::Leader::Arcs(_)));
    assert_eq!(three.spans().len(), 3);
    let ends: Vec<f64> = three.spans().iter().map(|s| s.along().max()).collect();
    for (got, want) in ends.iter().zip([FRAC_PI_2, PI, 1.5 * PI]) {
        assert!((got - want).abs() <= 1e-15 * TAU, "{got} vs {want}");
    }
    assert_eq!(
        three.spans().last().map(|s| s.along().max()),
        Some(1.5 * PI)
    );
    let bound = three.bound().unwrap();
    assert!(bound <= 1e-12, "{bound}");
    let whole = b.to_nurbs_revolved(run(0.0, TAU), 1e-9).unwrap().unwrap();
    assert_eq!(whole.spans().len(), 4);
    for k in 0..=24 {
        let t = 1.5 * PI * f64::from(k) / 24.0;
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        // the station's feet are the net's ends down `v`
        let st = super::station::solve(&b, t).unwrap();
        for (tau, foot) in [(0.0, st.feet()[0]), (1.0, st.feet()[1])] {
            let gap = (led_point(&three, t, tau) - foot).length();
            assert!(gap <= 1e-9, "t {t} tau {tau}: {gap}");
        }
        for j in 0..=8 {
            let p = led_point(&three, t, f64::from(j) / 8.0);
            // in the meridian plane at `t`, on the ball about `(4, 4)` there
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let gap = (Vec2::new(rho - 4.0, p.z - 4.0).length() - 6.0).abs();
            assert!(off <= 1e-12 && gap <= bound + 1e-12, "{off} {gap} at {p:?}");
            // between the feet: below the ceiling, inside the wall
            assert!(p.z <= 10.0 + 1e-12 && rho <= 10.0 + 1e-12, "{p:?}");
        }
    }
}

/// Row PF9133: a round that ends `1e-13` past a quarter, at either end, is one span (its last one
/// was `1e-12` mm long, its tangent a rounding of its rows), on the torus to its bound with no
/// flaw, and leaves its ends along the circle; one that ends past it by a real part keeps its
/// span. A net written with the short span reads back as it was.
#[test]
fn a_revolved_round_a_hair_past_a_quarter_has_no_short_span() {
    use core::f64::consts::FRAC_PI_2;
    let b = post_rim();
    let hair = 1e-13;
    for (lo, hi, at) in [(-hair, FRAC_PI_2, 0.0), (0.0, FRAC_PI_2 + hair, FRAC_PI_2)] {
        let n = b.to_nurbs_revolved(run(lo, hi), 1e-9).unwrap().unwrap();
        assert_eq!(n.spans().len(), 1);
        assert_eq!(crate::nurbs_health(n.net()).flaws, []);
        let bound = n.bound().unwrap();
        for (k, j) in (0..=16).flat_map(|k| (0..=8).map(move |j| (k, j))) {
            let t = lo + (hi - lo) * f64::from(k) / 16.0;
            let p = led_point(&n, t, f64::from(j) / 8.0);
            let (c, s) = (fmath::cos(t), fmath::sin(t));
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let gap = (Vec2::new(rho - 4.0, p.z - 4.0).length() - 6.0).abs();
            assert!(off <= 1e-13 && gap <= bound + 1e-13, "{off} {gap} at {p:?}");
        }
        // the unit tangents either side of the quarter
        let turn = |n: &BlendNet| {
            let side = |a| {
                let u = n.leader().u(at);
                let jet = n.net().jet::<1>([u, 0.0], [a, Approach::Above]).unwrap();
                Vec3::from(jet.get(1, 0).unwrap())
            };
            let (x, y) = (side(Approach::Below), side(Approach::Above));
            x.cross(y).length() / (x.length() * y.length())
        };
        let split = b
            .revolved_by(run(lo, hi), 1e-9, Writer::SpanPastQuarter)
            .unwrap()
            .unwrap();
        assert_eq!(split.spans().len(), 2);
        assert!(
            turn(&n) <= 1e-12 && turn(&split) > 1e-6,
            "{} {}",
            turn(&n),
            turn(&split)
        );
        for n in [n, split] {
            assert_eq!(stored(&n).unwrap().net(), n.net());
        }
    }
    let far = b.to_nurbs_revolved(run(-1e-6, FRAC_PI_2), 1e-9);
    assert_eq!(far.unwrap().unwrap().spans().len(), 2);
}

/// A revolution net read back pays its spans for each writer tried, and a run of more quarter
/// turns than it claims spans for is told before its arcs are built: a billion here.
#[test]
fn a_revolution_net_read_back_pays_its_arcs_first() {
    use core::f64::consts::FRAC_PI_2;
    let b = post_rim();
    let n = net(&b, run(0.0, 3.0), 1e-9);
    let past = b.revolved_by(run(0.0, FRAC_PI_2 + 3e-8), 1e-9, Writer::SpanPastQuarter);
    let old = past.unwrap().unwrap();
    for (n, want) in [(&n, 2), (&old, 4)] {
        let read = |limit: u64| {
            let mut budget = Budget::new(limit);
            let back = BlendNet::from_parts_within(parts(n), &mut budget, &Stop::new());
            (back, budget.used())
        };
        let (back, used) = read(u64::MAX);
        assert_eq!(back.unwrap(), stored(n).unwrap());
        assert_eq!(used, want);
        assert!(read(used).0.is_ok());
        for limit in 0..used {
            assert!(matches!(read(limit).0, Err(NetError::Exhausted(_))));
        }
    }
    let wide = |claims: Vec<SpanClaim>| NetParts {
        revolved: Some(run(0.0, 1.5e9)),
        claims,
        ..parts(&n)
    };
    for claims in [Vec::new(), parts(&n).claims] {
        let (mut budget, go) = (Budget::new(0), Stop::new());
        for back in [
            BlendNet::from_parts(wide(claims.clone())),
            BlendNet::from_parts_within(wide(claims.clone()), &mut budget, &go),
        ] {
            assert!(
                matches!(back, Err(NetError::Parts(PartsCause::ProofCount))),
                "{back:?}"
            );
        }
    }
}

/// The revolution net is the class's alone: a round along a line or a bent spine between two
/// planes has none, and a bore's rim (a ring torus) has one within its rounding of the torus.
#[test]
fn only_coaxial_rounds_are_revolved() {
    assert!(
        square(1.0, Section::Circle, x_line(1.0))
            .to_nurbs_revolved(run(0.0, 1.0), 1e-9)
            .unwrap()
            .is_none()
    );
    assert!(
        square(1.0, Section::Circle, bent(1.0))
            .to_nurbs_revolved(run(1.2, 1.9), 1e-9)
            .unwrap()
            .is_none()
    );
    let n = rim()
        .to_nurbs_revolved(run(0.3, 2.0), 1e-9)
        .unwrap()
        .unwrap();
    let bound = n.bound().unwrap();
    for s in n.spans() {
        let [lo, hi] = [s.along().min(), s.along().max()];
        for k in 0..=6 {
            let t = lo + (hi - lo) * f64::from(k) / 6.0;
            for j in 0..=6 {
                let p = led_point(&n, t, f64::from(j) / 6.0);
                let rho = Vec2::new(p.x - 15.0, p.y - 15.0).length();
                let gap = (Vec2::new(rho - 5.3, p.z - 9.7).length() - 0.3).abs();
                assert!(gap <= bound + 1e-12, "{gap} > {bound}");
            }
        }
    }
}

/// Row PF10176: a revolved round moved to another radius folds where its section passes the axis on
/// the way. The centre stands 3 off the axis, the feet in the directions given.
#[test]
fn a_moved_section_is_told_to_pass_its_axis() {
    use crate::blend::exact::Revolved;
    let off = |radius: f64, dirs: [[f64; 2]; 2], to: f64| {
        let centre = Point2::new(3.0, 1.0);
        let r = Revolved {
            o: Point3::ORIGIN,
            a: Vec3::Z,
            x: Vec3::X,
            y: Vec3::Y,
            centre,
            radius,
            feet: dirs.map(|[x, y]| centre + Vec2::new(x, y) * radius),
            tol: 1e-12,
            conic: None,
        };
        super::revolve::off_axis(&r, to)
    };
    // outward of the centre: a spindle's outer sheet, clear at every radius
    let outer = [[1.0, 0.0], [0.0, 1.0]];
    assert!(off(5.0, outer, 3.0) && off(5.0, outer, 0.1) && off(0.1, outer, 50.0));
    assert!(!off(5.0, outer, 0.0) && !off(5.0, outer, -1.0));
    // toward the axis by 0.6 of the radius: it stands on the axis at 5
    let inner = [[0.0, 1.0], [-0.6, 0.8]];
    assert!(off(4.0, inner, 4.9) && !off(4.0, inner, 5.0) && !off(4.0, inner, 6.0));
    // already past the axis: its other sheet, or both at once
    let past = [[-0.8, 0.6], [-0.6, 0.8]];
    assert!(off(6.0, past, 7.0) && !off(6.0, past, 4.0) && !off(6.0, inner, 7.0));
    // round the point nearest the axis: the feet clear it and the arc between does not
    let round = [[-0.6, 0.8], [-0.6, -0.8]];
    assert!(off(1.0, round, 2.9) && !off(1.0, round, 3.1) && !off(1.0, round, 4.0));
}

/// Wiring (PF1552 slice 2): the certified exact net of a round in the revolution class is
/// its revolution net, chosen up front by [`Blend::to_nurbs`] (one span per quarter, led by
/// the arcs map), and it reads back from its parts as built, to the bit; the sampled fit
/// and a fitted net keep the Hermite net, led by the spine.
#[test]
fn the_class_takes_its_revolution_net_and_reads_back() {
    use core::f64::consts::PI;
    let b = post_rim();
    let along = run(0.0, 1.5 * PI);
    let mut budget = Budget::unlimited();
    let n = b
        .to_nurbs(along, 1e-9, NetFit::Exact, &mut budget, &Stop::new())
        .unwrap();
    assert!(matches!(n.leader(), super::Leader::Arcs(_)));
    assert_eq!(n.spans().len(), 3);
    assert_eq!(n.revolved_run(), Some(along));
    assert!(b.revolves(along));
    let back = stored(&n).unwrap();
    assert!(back.net() == n.net() && back.leader() == n.leader());
    assert_eq!(back.along(), along);
    // the Hermite parts of the same net are not a build's
    let hermite = BlendNet::from_parts(NetParts {
        revolved: None,
        reserve: None,
        ..parts(&n)
    });
    assert!(hermite.is_err());
    let sampled = b
        .to_nurbs_sampled(
            run(0.0, 0.1),
            &[],
            &[],
            1e-6,
            NetFit::Exact,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(sampled.leader(), super::Leader::Spine);
    assert_eq!(sampled.revolved_run(), None);
}

/// A run past one turn (a face run on past its ends, PF1552's post rim over
/// `[-0.2146, 6.4978]`) is revolved too, the quarter arcs taken round again: one span per
/// quarter it meets, every point on the spindle within the bound, the feet the station's.
#[test]
fn a_revolution_net_runs_on_past_a_turn() {
    let b = post_rim();
    let along = run(-0.2146018366025516, 6.497787143782138);
    let n = net(&b, along, 1e-9);
    assert!(matches!(n.leader(), super::Leader::Arcs(_)));
    assert_eq!(n.spans().len(), 6);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-12, "{bound}");
    for k in 0..=48 {
        let t = along.min() + along.length() * f64::from(k) / 48.0;
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let st = super::station::solve(&b, t).unwrap();
        for (tau, foot) in [(0.0, st.feet()[0]), (1.0, st.feet()[1])] {
            let gap = (led_point(&n, t, tau) - foot).length();
            assert!(gap <= 1e-9, "t {t} tau {tau}: {gap}");
        }
        for j in 0..=8 {
            let p = led_point(&n, t, f64::from(j) / 8.0);
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let gap = (Vec2::new(rho - 4.0, p.z - 4.0).length() - 6.0).abs();
            assert!(off <= 1e-12 && gap <= bound + 1e-12, "{off} {gap} at {p:?}");
        }
    }
}

// ------------------------------------------------------------------- the walled net

/// The pin's blob (`wall_plane` tests): a closed cubic profile, counter-clockwise from `+z`
/// with a C0 seam, pushed from `z = -5` to the plane `z = 0`, moved by `at`; rounded by 1
/// inside under the plane (the top edge of a boss rounded). The spine is the profile in the
/// plane.
fn blob(at: Vec3) -> Blend {
    let pts = [
        (10.0, 0.0),
        (10.0, 6.0),
        (4.0, 9.0),
        (-6.0, 8.0),
        (-10.0, 0.0),
        (-7.0, -8.0),
        (3.0, -9.0),
        (10.0, -6.0),
        (10.0, 0.0),
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0, 6.0, 6.0,
    ];
    pushed(&pts, knots, at)
}

/// [`blob`]'s round on the cubic profile of points `pts` and knots `knots`, its inside on its
/// left.
fn pushed(pts: &[(f64, f64)], knots: Vec<f64>, at: Vec3) -> Blend {
    let p = |x: f64, y: f64, z: f64| [x + at.x, y + at.y, z + at.z];
    let mut cps = Vec::new();
    for &(x, y) in pts {
        cps.push(p(x, y, -5.0));
        cps.push(p(x, y, 0.0));
    }
    let wall = NurbsSurface::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(pts.len(), 2, cps).unwrap(),
        None,
    )
    .unwrap();
    let spine = NurbsCurve::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        pts.iter().map(|&(x, y)| p(x, y, 0.0)).collect(),
        None,
    )
    .unwrap();
    // the rails: the profile in the plane's uv, the wall's top line
    let o = Point3::new(at.x, at.y, at.z);
    let top = plane(o, Vec3::new(0.0, 0.0, 1.0));
    let Surface::Plane(pl) = &top else {
        unreachable!()
    };
    let uv: Vec<[f64; 2]> = pts
        .iter()
        .map(|&(x, y)| {
            let q = pl.frame().to_local(Point3::new(x + at.x, y + at.y, at.z));
            [q.x, q.y]
        })
        .collect();
    let on_plane = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), uv, None).unwrap(),
    ));
    let on_wall = Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
    Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Back,
                on_wall,
            ),
            Support::new(Arc::new(top), Side::Back, on_plane),
        ],
        Curve::Nurbs(Arc::new(spine)),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap()
}

/// The walled net of the blob (row PF2149): quintic along `u`, every span certified within
/// the tolerance, and every point of it on the ball's circle about the closed form's centre
/// (the truth: the centre is `c + a r n + b r N`, here inside the blob and below the plane),
/// within its bound.
#[test]
fn a_walled_round_is_its_closed_form_within_its_bound() {
    let b = blob(Vec3::new(0.0, 0.0, 0.0));
    let along = run(0.0, 6.0);
    assert!(b.walled(along).is_some());
    let n = net(&b, along, 1e-3);
    assert_eq!(n.net().knot_vector(ParamAxis::U).degree(), 5);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-3, "{bound}");
    let Some(Curve::Nurbs(spine)) = b.spine().single() else {
        unreachable!()
    };
    let z = Vec3::new(0.0, 0.0, 1.0);
    for i in 0..=240 {
        let t = 6.0 * f64::from(i) / 240.0;
        let [x, y, w] = spine.point(t, Approach::Above).unwrap();
        let [_, d] = spine.derivs::<2>(t, Approach::Above).unwrap();
        let c = Vec3::new(x, y, w);
        let big_n = z
            .cross(Vec3::new(d[0], d[1], d[2]))
            .normalized()
            .unwrap()
            .as_vec();
        // inside (left of the counter-clockwise profile) and below the plane
        let centre = c - z + big_n;
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let [px, py, pz] = n.net().point([t, v], ABOVE).unwrap();
            let p = Vec3::new(px, py, pz);
            let off = ((p - centre).length() - 1.0).abs();
            assert!(off <= bound, "t {t} v {v}: {off} over {bound}");
            // in the spine's normal plane
            assert!(
                (p - c)
                    .dot(Vec3::new(d[0], d[1], d[2]).normalized().unwrap().as_vec())
                    .abs()
                    <= bound
            );
        }
    }
}

/// A walled net read back pays for its spine before it is copied and cut, and finds each span's
/// piece by halving: what it asks and reads grows with the spine's pieces, not with their square.
/// The spine is `n` straight cubic pieces, three knots at each joint.
#[test]
fn a_walled_net_read_back_walks_in_step_with_its_spine() {
    use crate::blend::seen;
    let work = [16_u32, 64].map(|n| {
        let pts: Vec<(f64, f64)> = (0..=3 * n).map(|i| (f64::from(i), 0.0)).collect();
        let joints = (0..=n).flat_map(|i| [f64::from(i); 3]);
        let knots = [0.0].into_iter().chain(joints).chain([f64::from(n)]);
        let b = pushed(&pts, knots.collect(), Vec3::new(0.0, 0.0, 0.0));
        let made = net(&b, run(0.0, f64::from(n)), 1e-3);
        assert!(made.walled_foot().is_some());
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let back = BlendNet::from_parts_within(parts(&made), &mut budget, stop);
            (back, budget.used())
        };
        let go = Stop::new();
        let ((back, used), seen_all) = seen::within(None, || read(u64::MAX, &go));
        assert_eq!(back.unwrap().spans(), made.spans());
        assert!(read(used, &go).0.is_ok());
        for limit in [0, u64::from(n), used / 2, used - 1] {
            assert!(matches!(read(limit, &go).0, Err(NetError::Exhausted(_))));
        }
        // on no grant nothing is read but the first asking
        let ((back, _), first) = seen::within(None, || read(0, &go));
        assert!(back.is_err() && first == 1, "{first}");
        // a stop in the last span's work, after the last asking, is told too
        let stop = Arc::new(Stop::new());
        let ((back, _), _) = seen::within(Some((seen_all, stop.clone())), || read(u64::MAX, &stop));
        assert!(matches!(back, Err(NetError::Stopped)));
        (used, seen_all)
    });
    let [(few, little), (many, much)] = work;
    assert!(many < 5 * few && much < 8 * little, "{work:?}");
}

/// The pin's `a_closed_form_round_is_proved_again_by_its_own_certificate`: the walled net
/// reads back as itself, its bounds proved again by its own certificate, and so does the
/// same round far from the origin.
#[test]
fn a_walled_net_is_proved_again_by_its_own_certificate() {
    for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(4.0e3, -2.5e3, 7.0e2)] {
        let b = blob(at);
        let n = net(&b, run(0.0, 6.0), 1e-3);
        assert_eq!(n.net().knot_vector(ParamAxis::U).degree(), 5);
        assert!(n.bound().is_some_and(|x| x <= 1e-3));
        assert_eq!(stored(&n).as_ref(), Ok(&n), "at {at:?}");
    }
}

/// The pin's `a_closed_form_net_moved_off_its_definition_is_refused`: a plane-row control
/// point moved in the plane by twice the tolerance is not proved on reading back (the pin
/// moved it by ten of the net's bounds; here a read-back span is proved against its
/// allowance, the tolerance, as the Hermite net's).
#[test]
fn a_walled_net_moved_off_its_definition_is_refused() {
    let b = blob(Vec3::new(0.0, 0.0, 0.0));
    let n = net(&b, run(0.0, 6.0), 1e-3);
    let s = n.net();
    let (wp, w) = (s.weighted_points().unwrap(), s.weights().unwrap());
    let mut pts = wp.points().to_vec();
    // the middle row's plane foot (the plane is support 1, its foot the last column)
    let i = 3 * (pts.len() / 6) + 2;
    pts[i][0] += 2.0e-3;
    let moved = NurbsSurface::from_homogeneous(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        Net::new(pts.len() / 3, 3, pts).unwrap(),
        Net::new(w.points().len() / 3, 3, w.points().to_vec()).unwrap(),
    )
    .unwrap();
    let got = BlendNet::from_parts(NetParts {
        net: moved,
        ..parts(&n)
    });
    assert!(matches!(got, Err(NetError::NotProved { .. })), "{got:?}");
}

/// A run past the spine's domain, or a fit other than exact, keeps the Hermite net.
#[test]
fn a_walled_round_past_its_spine_keeps_the_hermite_net() {
    let b = blob(Vec3::new(0.0, 0.0, 0.0));
    assert!(b.walled(run(-0.1, 6.0)).is_none());
    let n = net(&b, run(0.5, 1.5), 1e-3);
    assert_eq!(n.net().knot_vector(ParamAxis::U).degree(), 5);
    let reduced = b
        .to_nurbs(
            run(0.5, 1.5),
            1e-3,
            NetFit::Reduce { bound: 1e-2 },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(reduced.net().knot_vector(ParamAxis::U).degree(), 3);
}

/// The distinct span ends of a net's `u` knots.
fn span_count(s: &NurbsSurface<3>) -> usize {
    let mut k = s.knots(ParamAxis::U).to_vec();
    k.dedup();
    k.len() - 1
}

/// Truth row (PF2287): a certified net coarsened with no reserve has far fewer spans, its
/// bound is the certified bound plus how far it moved and within the tolerance, and every
/// point of the coarse net over a fine grid lies within that bound of the cylinder.
#[test]
fn a_coarse_net_is_within_its_bound_of_the_cylinder() {
    for r in [0.5, 2.0] {
        for (spine, along) in [(x_line(r), run(-1.0, 3.0)), (bent(r), run(1.3, 1.8))] {
            let fine = net(&square(r, Section::Circle, spine), along, 1e-7);
            let coarse = fine.coarsened(0.0);
            let (before, after) = (span_count(fine.net()), span_count(coarse.net()));
            assert_eq!(before, fine.spans().len());
            assert_eq!(coarse.spans(), fine.spans());
            assert_eq!(coarse.hermite(), fine.hermite());
            assert!(after < before, "{after} of {before}");
            let bound = coarse.bound().unwrap();
            assert!(bound >= fine.bound().unwrap() + coarse.removed(), "{bound}");
            assert!(bound <= 1e-7, "{bound}");
            let d = coarse.net().domain();
            for i in 0..=400 {
                let t = d.x_interval().min() + d.x_interval().length() * f64::from(i) / 400.0;
                for j in 0..=8 {
                    let tau = f64::from(j) / 8.0;
                    let [x, y, z] = coarse.net().point([t, tau], ABOVE).unwrap();
                    let gap = (Vec2::new(y - r, z - r).length() - r).abs();
                    assert!(gap <= bound + 1e-12, "{gap} > {bound} at {x} {t}");
                }
            }
        }
    }
}

/// A reserve that leaves no budget keeps the certified net, the reserve recorded; a reserve
/// that leaves some coarsens less than none.
#[test]
fn the_reserve_limits_the_coarse_net() {
    let fine = net(
        &square(1.0, Section::Circle, bent(1.0)),
        run(1.2, 1.8),
        1e-7,
    );
    let none = fine.coarsened(1e-7);
    assert_eq!(none.net(), fine.net());
    assert_eq!(none.removed(), 0.0);
    assert_eq!(none.reserve(), Some(1e-7));
    assert_eq!(none.bound(), fine.bound());
    let [all, half] = [0.0, 0.5e-7].map(|r| fine.coarsened(r));
    assert!(span_count(all.net()) <= span_count(half.net()));
    assert!(half.bound().unwrap() + 0.5e-7 <= 1e-7);
    // not a reserve: kept as built
    assert_eq!(fine.coarsened(f64::NAN).net(), fine.net());
}

/// The coarse net keeps a spine's knot as a span end, and a sampled or revolution net is not
/// coarsened.
#[test]
fn the_coarse_net_keeps_its_breaks_and_leaves_other_nets() {
    for m in 1..=3 {
        let fine = net(
            &square(1.0, Section::Circle, knotted(m)),
            run(0.0, 2.0),
            1e-6,
        );
        let coarse = fine.coarsened(0.0);
        assert!(coarse.net().knots(ParamAxis::U).contains(&1.0), "{m}");
        assert!(span_count(coarse.net()) <= fine.spans().len(), "{m}");
        assert!(coarse.bound().unwrap() <= 1e-6, "{m}");
    }
    let b = square(1.0, Section::Circle, bent(1.0));
    let sampled = b
        .to_nurbs_sampled(
            run(1.2, 1.8),
            &[],
            &[],
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(sampled.coarsened(0.0).net(), sampled.net());
    let revolved = net(&rim(), run(0.0, 1.2), 1e-6);
    assert_eq!(revolved.coarsened(0.0).net(), revolved.net());
}

/// A coarse net reads back the same from its parts (the certified net and the reserve), and
/// an edit keeps coarsening it with its reserve.
#[test]
fn a_coarse_net_reads_back_and_edits_coarse() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let fine = net(&b, run(1.2, 1.8), 1e-7);
    for n in [
        fine.coarsened(0.0),
        fine.coarsened(0.3e-7),
        fitted(&b, run(1.2, 1.8), 1e-7, NetFit::Taper { bound: 1e-5 }).coarsened(0.0),
    ] {
        assert!(n.removed() > 0.0);
        let back = stored(&n).unwrap();
        assert_eq!(back, n);
        let edited = n
            .edited(run(1.2, 1.9), &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(edited.reserve(), n.reserve());
        assert!(edited.removed() > 0.0);
        assert!(span_count(edited.net()) < edited.spans().len());
    }
}

/// Row PF2811: a station asked for strictly inside the run is a span end of the sampled net,
/// its row there the exact station's feet (to rounding), where without it the fit's row
/// between its own knots stands off them; one at the run's end or outside it adds nothing.
#[test]
fn a_station_inside_the_run_holds_the_exact_feet() {
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let all = Budget::unlimited;
    let plain = b
        .to_nurbs_sampled(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    let t = plain
        .spans()
        .iter()
        .find_map(|s| {
            let a = s.along();
            (a.length() > 0.0).then(|| a.min() + 0.37 * a.length())
        })
        .unwrap();
    let held = b
        .to_nurbs_sampled(
            along,
            &[],
            &[t, 1.2, 2.5],
            1e-7,
            NetFit::Exact,
            &mut all(),
            &stop,
        )
        .unwrap();
    assert_eq!(held.spans().len(), plain.spans().len() + 1);
    assert!(held.spans().iter().any(|s| s.along().min() == t));
    let st = super::station::solve(&b, t).unwrap();
    for (tau, foot) in [(0.0, st.feet()[0]), (1.0, st.feet()[1])] {
        let gap = (led_point(&held, t, tau) - foot).length();
        assert!(gap <= 1e-14, "tau {tau}: {gap}");
    }
}

/// Row PF2811: a station a hair from a cut is that cut, whether the hair is its spine point
/// within the tolerance or a span shorter than `SHORT_SPAN` in the parameter (near-tangent
/// joins put the crossing `8.9e-8` past the edge's end); one clear of both is a new cut.
#[test]
fn a_station_beside_a_cut_is_that_cut() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let cuts = vec![1.2, 1.5, 1.8];
    let kept = |st: &[f64]| super::stationed(b.spine(), cuts.clone(), st, 1e-9).0;
    assert_eq!(kept(&[1.5 + 3e-15]), cuts);
    assert_eq!(kept(&[1.5 - 8.9e-8, 1.8 - 5.8e-7]), cuts);
    assert_eq!(kept(&[1.5 + 1e-4]), vec![1.2, 1.5, 1.5 + 1e-4, 1.8]);
    assert_eq!(kept(&[1.2, 1.9]), cuts);
}

/// Row PF1992: two breaks of the spine a rounding apart (an edge's end beside a knot of its curve)
/// are one to a sampled net, the first of them. One beside the run's own end stays, for
/// [`super::drop_end_slivers`] to hand the end its side.
#[test]
fn two_breaks_a_rounding_apart_are_one() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let kept = |mut cuts: Vec<f64>| {
        super::one_break(b.spine(), &mut cuts, 1e-5);
        cuts
    };
    let near = 1.5 + 8e-10;
    assert_eq!(kept(vec![1.2, 1.5, near, 1.8]), [1.2, 1.5, 1.8]);
    let ends = vec![1.2, 1.2 + 8e-10, 1.5, 1.8 - 8e-10, 1.8];
    assert_eq!(kept(ends.clone()), ends);
    // 1.1e-5 mm along the circle of radius 11: two breaks
    let clear = vec![1.2, 1.5, 1.5 + 1e-6, 1.8];
    assert_eq!(kept(clear.clone()), clear);
}

/// Row `PF7499`: on a spine 20 mm long a station 5 mm from every cut is its own, however near them
/// its parameter stands: in a first span `2e-6` of the knots long that runs 10 of the 20 mm, and on
/// knots a thousandth long far from zero. One near a cut on the spine as well is still that cut.
#[test]
fn a_station_apart_on_the_spine_is_not_a_cut_near_in_parameter() {
    let spine = |k: [f64; 3]| {
        let knots = KnotVector::new(1, vec![k[0], k[0], k[1], k[2], k[2]]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]];
        let n = NurbsCurve::new(knots, points, None).unwrap();
        Spine::from(Curve::Nurbs(Arc::new(n)))
    };
    let fast = [0.0, 2e-6, 1.0];
    let far = [1_000.0, 1_000.000_5, 1_000.001];
    for (k, t) in [(fast, 1e-6), (far, 1_000.000_25)] {
        let s = spine(k);
        let (cuts, held) = super::stationed(&s, k.to_vec(), &[t], 1e-6);
        assert_eq!(cuts, vec![k[0], t, k[1], k[2]]);
        assert_eq!(held, vec![t]);
    }
    // 5e-6 mm into the fast span, 1e-6 mm past it
    for (t, cut) in [(1e-12, 0.0), (2e-6 + 1e-7, 2e-6)] {
        let (cuts, held) = super::stationed(&spine(fast), fast.to_vec(), &[t], 1e-9);
        assert_eq!((cuts, held), (fast.to_vec(), vec![cut]));
    }
    // the end of a clamped cubic runs faster than its average: `8.9e-6` short of it is that end,
    // though 1.6e-3 mm off
    let ends = [0.0, 1.0].map(|k| [k; 4]);
    let knots = [&ends[0][..], &[1.0 / 3.0, 2.0 / 3.0], &ends[1]].concat();
    let points = [0.0, 20.0, 40.0, 60.0, 80.0, 100.0].map(|x| [x, 0.0, 0.0]);
    let n = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points.to_vec(), None).unwrap();
    let s = Spine::from(Curve::Nurbs(Arc::new(n)));
    let (cuts, held) = super::stationed(&s, vec![0.0, 1.0], &[1.0 - 8.9e-6], 5e-6);
    assert_eq!((cuts, held), (vec![0.0, 1.0], vec![1.0]));
}

/// Row PF2482 (research 99 §9.1a option (b), §9.2): under `Proofs::Defer` a net is the pin's
/// sampled fit, as [`Blend::to_nurbs_sampled`] builds it, but every span says it is
/// [`Undecided::Deferred`], not parity debt: [`BlendNet::sampled`] gives nothing and
/// [`BlendNet::deferred`] gives its largest estimate with the basis a record of it carries.
/// Row PF3494: each span's estimate is the pin's `SAMPLED_SAFETY` (2) times its largest
/// sampled distance (`sampled_span_error` with "Certify geometry" off), so the deferred net at
/// a tolerance is the sampled fit at half of it, span for span, each estimate exactly twice
/// the sampled distance. It proves nothing (no bound), and reads back from its parts as built.
#[test]
fn a_deferred_net_is_the_sampled_fit_marked_deferred() {
    use scx_num::cert::{Basis, Owed};
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let all = Budget::unlimited;
    let deferred = b
        .to_nurbs_deferred(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    let sampled = b
        .to_nurbs_sampled(along, &[], &[], 0.5e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    let coarse = b
        .to_nurbs_sampled(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    assert_eq!(deferred.net(), sampled.net());
    assert_eq!(deferred.spans().len(), sampled.spans().len());
    assert!(deferred.spans().len() >= coarse.spans().len());
    for (d, s) in deferred.spans().iter().zip(sampled.spans()) {
        assert_eq!(d.along(), s.along());
        let SpanProof::Unproven { sampled: ds, why } = d.proof() else {
            panic!("a deferred span is unproven: {d:?}");
        };
        assert_eq!(why, Undecided::Deferred);
        assert!(ds <= 1e-7, "{ds}");
        assert!(
            matches!(s.proof(), SpanProof::Unproven { sampled, why: Undecided::Sampled } if 2.0 * sampled == ds)
        );
    }
    assert_eq!(deferred.sampled(), None);
    assert_eq!(deferred.undecided(), Some(Undecided::Deferred));
    assert!(deferred.bound().is_none());
    let most = sampled.sampled().unwrap();
    assert!(2.0 * most <= 1e-7, "{most}");
    assert_eq!(
        deferred.deferred(),
        Some((
            2.0 * most,
            Basis::Deferred {
                owed: Owed::BlendNet
            }
        ))
    );
    assert_eq!(sampled.deferred(), None);
    assert_eq!(net(&b, along, 1e-7).deferred(), None);
    let back = stored(&deferred).unwrap();
    assert_eq!(back, deferred);
    assert_eq!(back.deferred(), deferred.deferred());
}

/// Row PF3494: the pin's stalled-halving count (`sampled_span_error`'s refinement,
/// `MAX_STALLED_HALVINGS`): a halving counts as stalled where both estimates are finite and
/// the half's is above half its parent's; a fall to half or below, or an infinite estimate
/// (a sample not solved), starts the count again; a span not halved from another has none.
#[test]
fn a_deferred_span_s_halvings_stall_as_the_pin_counts_them() {
    use super::Stall;
    let first = Stall::default();
    assert_eq!(first.after(1.0), 0);
    let halved = |parent: f64, run: u32| Stall {
        parent: Some(parent),
        run,
    };
    assert_eq!(halved(1.0, 0).after(0.6), 1);
    assert_eq!(halved(1.0, 3).after(0.6), 4);
    assert_eq!(halved(1.0, 3).after(0.5), 0);
    assert_eq!(halved(1.0, 3).after(0.1), 0);
    assert_eq!(halved(f64::INFINITY, 3).after(0.6), 0);
    assert_eq!(halved(1.0, 3).after(f64::INFINITY), 0);
}

/// Row PF2482: a round of the revolution class keeps its exact revolution net under
/// `Proofs::Defer`, as under Prove (it proves nothing by refinement): the same net, nothing
/// deferred.
#[test]
fn a_deferred_round_of_the_revolution_class_keeps_its_exact_net() {
    use core::f64::consts::PI;
    let b = post_rim();
    let along = run(0.0, 1.5 * PI);
    let all = Budget::unlimited;
    let proved = b
        .to_nurbs(along, 1e-9, NetFit::Exact, &mut all(), &Stop::new())
        .unwrap();
    let deferred = b
        .to_nurbs_deferred(
            along,
            &[],
            &[],
            1e-9,
            NetFit::Exact,
            &mut all(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(deferred, proved);
    assert_eq!(deferred.deferred(), None);
    assert!(deferred.bound().is_some());
}

/// Row PF2482 (research 99 §9.2): a procedural face on a deferred net says so
/// ([`NetProof::Deferred`], with the net's estimate), so a reader that needs a proved bound
/// never reads it as certified; a use on one of its rows records the estimate as deferred.
#[test]
fn a_face_on_a_deferred_net_is_deferred_not_certified() {
    use crate::procedural::{BlendSurface, NetProof, Procedural};
    use scx_num::cert::{Basis, Owed};
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let n = b
        .to_nurbs_deferred(
            along,
            &[],
            &[],
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
    let (estimate, basis) = n.deferred().unwrap();
    let p = Procedural::new(BlendSurface::from(n)).unwrap();
    assert_eq!(p.proof(), NetProof::Deferred { estimate, basis });
    let row = p.row_record().unwrap();
    assert_eq!(
        row.basis,
        Basis::Deferred {
            owed: Owed::BlendNet
        }
    );
    assert_eq!(row.acc.length().mm(), estimate);
    let proved = Procedural::new(BlendSurface::from(net(&b, along, 1e-7))).unwrap();
    assert!(matches!(proved.proof(), NetProof::Certified { .. }));
}

/// The pin's `wr_594_rails_meet_at_one_end_point` (WR-594, row PF2122): a round whose
/// section closes to a point at an end of its run, where each foot, solved on its own
/// support, misses the other by about the point's rounding. Here the run starts at
/// `x = 30` (`AT`), where the law's radius is `R0`, so the feet `(30, R0, 0)` and
/// `(30, 0, R0)` are `R0 sqrt 2` (4.2e-12) apart: past the effective zero (1e-12) and within
/// the rounding of their point (`1024 eps (1 + 30)`, 7.1e-12). The net's end row is one
/// exact point, the feet's midpoint, and the span there is still certified (the moved row
/// is the stored data its certificate holds). The other end, whose feet are `2 sqrt 2`
/// apart, is a full section.
#[test]
fn rails_that_meet_at_an_end_end_at_one_point() {
    const R0: f64 = 3e-12;
    const TOL: f64 = 1e-7;
    let first = end_row(R0, TOL);
    let bits = |p: &[f64; 3]| p.map(f64::to_bits);
    // the corners (weight one) to the bit, the middle pole to its weight's rounding
    assert_eq!(bits(&first[0]), bits(&first[first.len() - 1]), "{first:?}");
    let meet = [AT, R0 / 2.0, R0 / 2.0];
    for p in &first {
        let d = (0..3).map(|i| (p[i] - meet[i]).abs()).fold(0.0, f64::max);
        assert!(d <= 64.0 * f64::EPSILON * AT, "an exact pole: {first:?}");
    }
    let b = law_round_at(Point3::new(AT, 0.0, 0.0), &[R0, 2.0, 2.0, 2.0]);
    let n = net(&b, run(0.0, 20.0), TOL);
    let pts = n.net().points();
    let last = pts.row(pts.nrows() - 1).unwrap();
    let (a, z) = (last[0], last[last.len() - 1]);
    let apart = (0..3)
        .map(|i| (a[i] - z[i]) * (a[i] - z[i]))
        .sum::<f64>()
        .sqrt();
    assert!((apart - 2.0 * 2.0_f64.sqrt()).abs() < 1e-9, "{last:?}");
    for s in n.spans() {
        assert!(
            matches!(s.proof(), SpanProof::Certified { bound } if bound <= TOL),
            "{s:?}"
        );
    }
}

/// Feet that already agree to the effective zero (`R0 sqrt 2`, 7.1e-13, below 1e-12), or
/// that differ by more than the rounding of their point (1.4e-9, inside the tolerance but
/// past 7.1e-12), are left as solved (row PF2122): the first row's corners are the feet,
/// apart by their own distance. The vertex the rails end on is made apart from the net, so a
/// wider move would leave it.
#[test]
fn feet_at_one_point_or_past_its_rounding_are_left_as_solved() {
    const TOL: f64 = 1e-7;
    for r0 in [5e-13, 1e-9] {
        let first = end_row(r0, TOL);
        let (a, z) = (first[0], first[first.len() - 1]);
        let apart = (0..3)
            .map(|i| (a[i] - z[i]) * (a[i] - z[i]))
            .sum::<f64>()
            .sqrt();
        let want = r0 * 2.0_f64.sqrt();
        assert!((apart - want).abs() <= 1e-3 * want, "r0 {r0}: {first:?}");
    }
}

/// Row `PF8632`: a row whose control points differ in their last places only is stored as one
/// point: one control point and one weight, to the bit. A row a tenth of the effective zero wide,
/// and one whose middle weight is an arc's, stay as solved.
#[test]
fn a_row_that_is_one_point_to_its_last_places_is_one_exactly() {
    let at = [3.535_533_905_932_73, -3.535_533_905_932_73, 20.0];
    let row = |off: f64, w: f64| -> Vec<Hom<f64>> {
        let end = [at[0] + off, at[1], at[2], 1.0];
        vec![
            [at[0], at[1], at[2], 1.0],
            [at[0] * w, at[1] * w, at[2] * w, w],
            end,
        ]
    };
    let mut q = row(4.0 * f64::EPSILON, 1.0 + 15.0 * f64::EPSILON);
    meet_at_end(&mut q, 1e-5);
    assert_eq!(q, vec![[at[0], at[1], at[2], 1.0]; 3]);
    for kept in [row(1e-13, 1.0), row(0.0, 0.9)] {
        let mut q = kept.clone();
        meet_at_end(&mut q, 1e-5);
        assert_eq!(q, kept);
    }
}

/// Row `PF8632`: a row with a width of its own keeps it wherever the part stands. Six times the
/// tolerance wide in `y`, it stays as solved at `x` = 0 and at 2^35, where `16 eps |p|` is 1.2e-4;
/// so does one apart by last places of its `x` alone that are past the tolerance (2^-17 there),
/// at a foot or at the middle control point. Either foot first, at an end and at a closing end.
#[test]
fn a_wide_row_far_from_the_origin_is_not_one_point() {
    let far = fmath::powi(2.0, 35);
    let (y, x) = (fmath::powi(2.0, -15), fmath::powi(2.0, -16));
    let rows = [
        [[0.0, 0.0], [0.0, y], [0.0, 2.0 * y]],
        [[far, 0.0], [far, y], [far, 2.0 * y]],
        [[far, 0.0], [far, 0.0], [far + x, 0.0]],
        [[far, 0.0], [far + x, 0.0], [far, 0.0]],
    ];
    for row in rows {
        for back in [false, true] {
            let mut row: Vec<Hom<f64>> = row.iter().map(|&[x, y]| [x, y, 0.0, 1.0]).collect();
            if back {
                row.reverse();
            }
            for rounding in [true, false] {
                let mut q = row.clone();
                meet_within(&mut q, 1e-5, rounding);
                assert_eq!(q, row, "{back} {rounding}");
            }
        }
    }
    // one last place apart, within the tolerance, it is one point there too
    let near = far + fmath::powi(2.0, -17);
    for rounding in [true, false] {
        let mut q: Vec<Hom<f64>> = vec![[far, 1.0, 0.0, 1.0], [near, 1.0, 0.0, 1.0]];
        meet_within(&mut q, 1e-5, rounding);
        assert_eq!(q, vec![[far, 1.0, 0.0, 1.0]; 2], "{rounding}");
    }
}

/// Where the rails' run starts in [`rails_that_meet_at_an_end_end_at_one_point`].
const AT: f64 = 30.0;

/// The first row of the net of the law round from `AT` whose radius there is `r0`.
fn end_row(r0: f64, tol: f64) -> Vec<[f64; 3]> {
    let b = law_round_at(Point3::new(AT, 0.0, 0.0), &[r0, 2.0, 2.0, 2.0]);
    let n = net(&b, run(0.0, 20.0), tol);
    n.net().points().row(0).unwrap().to_vec()
}

/// The pin's `non_finite_tolerance_is_refused_and_rails_kept` (WR-594): a tolerance that
/// is not finite decides no meeting of the feet, so the net is refused by name before any
/// row is built (the pin refused it before either rail was edited).
#[test]
fn a_tolerance_not_finite_is_refused_before_the_ends_meet() {
    let b = law_round(&[R0_FAR, 2.0, 2.0, 2.0]);
    for tol in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let got = b.to_nurbs(
            run(0.0, 20.0),
            tol,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(matches!(got, Err(NetError::Refused)), "tol {tol}: {got:?}");
    }
}

/// A start radius whose feet no finite tolerance below it joins.
const R0_FAR: f64 = 0.5;

/// Row `SD3`: a constant ball's progress read from the supports' jets at the feet (the pin's
/// `judge_ball_at`, [`super::ball_progress`]) is the station's series reading of it
/// ([`super::progress_of`]) to rounding, over the feet and over the arc: a square edge's round
/// on a turning spine, a bore's rim (its progress `rho / (rho + r)`-type closed form is
/// checked in `blend_exact`), and a round on a curved NURBS wall, whose normal turns along
/// both parameters.
#[test]
fn a_balls_progress_from_the_feet_jets_is_the_series_progress() {
    const R: f64 = 0.1;
    let points = [(0.0, 0.02), (0.25, -0.03), (0.75, 0.04), (1.0, -0.05)]
        .into_iter()
        .flat_map(|(x, z)| [(-1.0, 0.0), (0.5, 0.03), (2.0, -0.02)].map(|(y, dz)| [x, y, z + dz]))
        .collect();
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(4, 3, points).unwrap(), None).unwrap();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let spine = Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let curved = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(Surface::Plane(Plane::new(f))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(spine),
        Size::Constant(mm(R)),
        Section::Circle,
    )
    .unwrap();
    let blends = [
        (
            "bent",
            square(1.0, Section::Circle, bent(1.0)),
            [1.35, 1.55, 1.75],
        ),
        ("rim", rim(), [0.5, 2.0, 4.0]),
        ("curved", curved, [0.2, 0.5, 0.8]),
    ];
    let mut judged = 0;
    for (what, b, ts) in &blends {
        for &t in ts {
            let s = super::station::solve(b, t).unwrap().near();
            for arc in [false, true] {
                let (Some((jl, jc)), Some((sl, sc))) = (
                    super::ball_progress(b, &s, arc),
                    super::progress_of(b, &s, arc),
                ) else {
                    panic!("{what} {t} {arc}: not read");
                };
                let (jet, series) = (jl / jc, sl / sc);
                assert!(
                    (jet - series).abs() <= 1e-9 * (1.0 + series.abs()),
                    "{what} {t} {arc}: {jet} against {series}"
                );
                judged += 1;
            }
        }
    }
    assert_eq!(judged, 18);
}

/// A span end at `t` whose row holds the two rail points `rails` (weight one) and a middle
/// point between them, for the joint rules' unit tests.
fn rail_knot(t: f64, rails: [[f64; 3]; 2]) -> super::Knot {
    let [a, b] = rails;
    let mid: [f64; 3] = core::array::from_fn(|i| 0.5 * (a[i] + b[i]) + 0.1);
    let q = [a, mid, b].map(|[x, y, z]| [x, y, z, 1.0]).to_vec();
    super::Knot {
        t,
        x: [0.0; 4],
        after: super::Side {
            dq: vec![[0.0; 4]; q.len()],
            exact: None,
        },
        q,
        before: None,
        q_below: None,
    }
}

/// Row `PF2585`: at a rail joint the sampled fit's two regions share the midpoint of their
/// rows, so each is half the jump from its own section (a valley's foot jumps across it);
/// a certified net keeps the row below, whose spread its spans owe.
#[test]
fn a_sampled_net_shares_the_midpoint_row_at_a_joint() {
    let below = rail_knot(1.0, [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let above = rail_knot(1.0, [[0.0, 6.7e-6, 0.0], [1.0, 0.0, 0.0]]);
    for how in [super::How::Sampled, super::How::Deferred] {
        let (mut b, mut a) = (below.clone(), above.clone());
        super::share_joint_row(&mut b, &mut a, how);
        assert_eq!(a.q, b.q, "{how:?}");
        assert_eq!(a.q[0], [0.0, 3.35e-6, 0.0, 1.0], "{how:?}");
        assert_eq!(a.q[2], below.q[2], "{how:?}");
        assert_eq!(
            (a.after, b.after),
            (above.after.clone(), below.after.clone())
        );
    }
    let (mut b, mut a) = (below.clone(), above);
    super::share_joint_row(&mut b, &mut a, super::How::Certified);
    assert_eq!((&a.q, &b.q), (&below.q, &below.q));
}

/// Row `PF2584`: under the sampled fit a spine's knot within the curve check's inner pole
/// zone of a rail joint, at either rail, is not a span end; one past the zone, one that is
/// not the spine's knot, or one beside an end that is not a joint is kept.
#[test]
fn a_sampled_net_drops_a_spines_knot_that_leaves_a_pole_beside_a_joint() {
    let b = square(1.0, Section::Circle, knotted(1));
    let zone = scx_curve::INNER_POLE_ZONE;
    let ends = |gap: f64, knot: f64| {
        vec![
            rail_knot(0.5, [[-0.5, 0.0, 0.0], [-0.5, 1.0, 0.0]]),
            rail_knot(knot, [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            rail_knot(1.0 + 4e-7, [[0.0, 0.0, gap], [0.0, 1.0, 1e-3]]),
        ]
    };
    let ts = |k: &[super::Knot]| k.iter().map(|k| k.t).collect::<Vec<_>>();
    let mut near = ends(0.9 * zone, 1.0);
    super::drop_pole_cuts(b.spine(), &mut near, [false, true]);
    assert_eq!(ts(&near), [0.5, 1.0 + 4e-7]);
    for (gap, knot, joint) in [
        (1.1 * zone, 1.0, [false, true]),
        (0.9 * zone, 1.0 - 1e-7, [false, true]),
        (0.9 * zone, 1.0, [true, false]),
    ] {
        let mut kept = ends(gap, knot);
        super::drop_pole_cuts(b.spine(), &mut kept, joint);
        assert_eq!(kept.len(), 3, "{gap} {knot} {joint:?}");
    }
    // the joint below the region: the knot after it is dropped the same way
    let mut after = ends(0.9 * zone, 1.0);
    after.reverse();
    for (k, t) in after.iter_mut().zip([0.9, 1.0, 1.5]) {
        k.t = t;
    }
    super::drop_pole_cuts(b.spine(), &mut after, [true, false]);
    assert_eq!(ts(&after), [0.9, 1.5]);
}

/// Row `PF2687`: a run that ends one rounding past a knot of the spine (an edge the Boolean
/// cut at a closed face's seam, ending `3.6e-15` past its intersection curve's knot there)
/// leaves a sliver span whose rails are inner poles. The sampled fit drops the knot; a
/// certified net keeps it and refuses ([`super::end_sliver`]); a knot past the zone, or an
/// end that is a joint, is no sliver.
#[test]
fn a_run_ending_a_rounding_past_a_spines_knot_leaves_no_sliver() {
    let b = square(1.0, Section::Circle, knotted(1));
    let zone = scx_curve::INNER_POLE_ZONE;
    let end = 1.0_f64.next_up();
    let ends = |gap: f64| {
        vec![
            rail_knot(0.5, [[-0.5, 0.0, 0.0], [-0.5, 1.0, 0.0]]),
            rail_knot(1.0, [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            rail_knot(end, [[0.0, 0.0, gap], [0.0, 1.0, gap]]),
        ]
    };
    let ts = |k: &[super::Knot]| k.iter().map(|k| k.t).collect::<Vec<_>>();
    for how in [super::How::Sampled, super::How::Deferred] {
        let mut sampled = ends(0.9 * zone);
        super::drop_end_slivers(b.spine(), &mut sampled, [false, true], how);
        assert_eq!(ts(&sampled), [0.5, end], "{how:?}");
        assert_eq!(super::end_sliver(b.spine(), &sampled, [false, true]), None);
    }
    let mut certified = ends(0.9 * zone);
    super::drop_end_slivers(
        b.spine(),
        &mut certified,
        [false, true],
        super::How::Certified,
    );
    assert_eq!(ts(&certified), [0.5, 1.0, end]);
    assert_eq!(
        super::end_sliver(b.spine(), &certified, [false, true]),
        Some(end)
    );
    // past the zone, or the end a joint (not the run's own end): kept, no sliver
    for (gap, outer) in [(1.1 * zone, [false, true]), (0.9 * zone, [true, false])] {
        for how in [super::How::Sampled, super::How::Certified] {
            let mut kept = ends(gap);
            super::drop_end_slivers(b.spine(), &mut kept, outer, how);
            assert_eq!(kept.len(), 3, "{gap} {outer:?} {how:?}");
            assert_eq!(super::end_sliver(b.spine(), &kept, outer), None);
        }
    }
}

/// Row PF6437: a run ending one rounding past a knot of the spine where the spine's
/// derivatives jump, or beginning one before it, is fitted by samples as the run ending at the
/// knot itself: the end whose sliver to the knot is dropped reads the span's own piece's
/// derivative. Read on the sliver's piece, the span stood off its sections by the jump times
/// its length, each halving only halved the estimate, and the deferred fit refused
/// ([`NetError::Stalled`]). The truth is the certified net
/// over the run cut at the knot, bounded on that one piece.
#[test]
fn a_run_ending_a_rounding_past_a_spines_knot_reads_its_own_piece() {
    let stop = Stop::new();
    for m in [2, 3] {
        let b = square(1.0, Section::Circle, knotted(m));
        for (along, cut) in [
            (run(1.0_f64.next_down(), 1.8), run(1.0, 1.8)),
            (run(0.2, 1.0_f64.next_up()), run(0.2, 1.0)),
        ] {
            let tol = 1e-7;
            let made = b
                .to_nurbs_deferred(
                    along,
                    &[],
                    &[],
                    tol,
                    NetFit::Exact,
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap_or_else(|e| panic!("multiplicity {m}, {along:?}: {e:?}"));
            let truth = net(&b, cut, tol);
            for i in 0..=64 {
                let t = cut.min() + (cut.max() - cut.min()) * f64::from(i) / 64.0;
                for j in 0..=8 {
                    let at = [t, f64::from(j) / 8.0];
                    let [p, q] = [&made, &truth]
                        .map(|n| Point3::from_array(n.net().point(at, ABOVE).unwrap()));
                    // each net within `tol` of the blend at the station
                    let d = (p - q).length();
                    assert!(d <= 2.0 * tol, "multiplicity {m}, {along:?} at {at:?}: {d}");
                }
            }
        }
    }
}

/// [`square`]'s blend on a line joined at `joint` by [`knotted`]`(2)`, whose double knot is at
/// its parameter 1, read at `scale` times the spine's speed (backwards where negative). The
/// line only holds the spine up to the joint; no station here is on it.
fn joined_knotted(joint: f64, scale: f64) -> Blend {
    let piece = Piece {
        curve: knotted(2),
        joint,
        at: if scale > 0.0 { 0.0 } else { 2.0 },
        scale,
        gap: 0.0,
    };
    let start = piece.curve.point(piece.at);
    let d = Vec3::new(scale, 0.0, 0.0);
    let line = Curve::Line(Line::new(start - d * joint, d).unwrap());
    let spine = Spine::from_pieces(line, Vec::new(), vec![piece]).unwrap();
    square(1.0, Section::Circle, spine)
}

/// Row PF6437 (t2, 1221zzYO): every break a joined spine returns over a run is found again
/// where it is asked about by itself, whatever the map's inverse rounds to; the net's knot there
/// keeps both sides, each the piece's own; and a knot dropped beside a joint hands the end the
/// side of the span that runs on. The truth is the same knot of the piece as its own spine.
#[test]
fn a_joined_spines_break_is_a_knot_of_the_net_from_both_sides() {
    let alone = square(1.0, Section::Circle, knotted(2));
    let mut memo = super::SectionMemo::new();
    let k = super::knot(
        &alone,
        alone.layout(),
        1.0,
        &mut memo,
        super::How::Sampled,
        &Stop::new(),
    )
    .unwrap();
    let (below, above) = (k.below().dq.clone(), k.after.dq.clone());
    let off = |a: &[[f64; 4]], b: &[[f64; 4]], by: f64| {
        a.iter()
            .flatten()
            .zip(b.iter().flatten())
            .map(|(x, y)| (x - by * y).abs())
            .fold(0.0, f64::max)
    };
    let jump = off(&below, &above, 1.0);
    assert!(jump > 1e-2, "the piece's sides differ: {jump}");

    // the first is t2's: the inverse of the break's upper neighbour is the knot itself
    let mut maps = vec![(1.0, 1.5), (1.0, -1.5)];
    for i in 1..60 {
        let (joint, scale) = (f64::from(i) * 0.153_711, 0.4 + f64::from(i) * 0.037);
        maps.extend([(joint, scale), (joint, -scale)]);
    }
    let mut hidden = [0, 0];
    for (joint, scale) in maps {
        let what = format!("joint {joint}, scale {scale}");
        let b = joined_knotted(joint, scale);
        let breaks = b.spine().breaks(joint, f64::INFINITY);
        assert_eq!(breaks.len(), 1, "{what}: {breaks:?}");
        let t = breaks[0];
        assert!(b.at_spine_knot(t), "{what}: {t}");
        // the piece's far end is no break (its near one is the joint)
        let far_end = b.spine().after()[0].t(if scale > 0.0 { 2.0 } else { 0.0 });
        assert!(!b.at_spine_knot(far_end), "{what}");
        // the maps where the neighbours' inverses do not stand either side of the knot
        let p = &b.spine().after()[0];
        let (u0, u1) = (p.u(t.next_down()), p.u(t.next_up()));
        if !(u0.min(u1) < 1.0 && 1.0 < u0.max(u1)) {
            hidden[usize::from(scale < 0.0)] += 1;
        }

        let want = if scale > 0.0 {
            [&below, &above]
        } else {
            [&above, &below]
        };
        for how in [super::How::Sampled, super::How::Certified] {
            let mut memo = super::SectionMemo::new();
            let k = super::knot(&b, b.layout(), t, &mut memo, how, &Stop::new()).unwrap();
            let before = k.before.clone().expect("the side below the knot");
            let tol = 1e-7 * (1.0 + scale.abs());
            let far = [
                off(&before.dq, want[0], scale),
                off(&k.after.dq, want[1], scale),
            ];
            assert!(far[0] <= tol && far[1] <= tol, "{what} {how:?}: {far:?}");
            if how == super::How::Certified {
                continue;
            }
            // a sliver past the knot dropped beside a joint, above the region and below it
            let far_end = |t| {
                let mut far = k.clone();
                far.t = t;
                for q in &mut far.q {
                    q[0] += 1.0;
                }
                far
            };
            for up in [true, false] {
                let past = if up { t.next_up() } else { t.next_down() };
                let mut memo = super::SectionMemo::new();
                let end = super::knot(&b, b.layout(), past, &mut memo, how, &Stop::new()).unwrap();
                let mut knots = if up {
                    vec![far_end(t - 0.1), k.clone(), end.clone()]
                } else {
                    vec![end.clone(), k.clone(), far_end(t + 0.1)]
                };
                super::drop_pole_cuts(b.spine(), &mut knots, [!up, up]);
                assert_eq!(knots.len(), 2, "{what} up {up}");
                let kept = &knots[usize::from(up)];
                assert_eq!((kept.t, &kept.q), (past, &end.q), "{what} up {up}");
                let side = if up { kept.below() } else { &kept.after };
                let own = if up { &before } else { &k.after };
                assert_eq!(side, own, "{what} up {up}");
            }
        }
    }
    // the maps the test is about are among them, in both directions of travel
    assert!(hidden[0] > 0 && hidden[1] > 0, "{hidden:?}");
}

/// A cylinder's rim (radius 10, top at 10) under the two-distance conic (row `SD32`, the
/// pin's `two_distance_fillet_of_a_cylinder_rim_revolves_the_conic`): setbacks 4 along the
/// top and 2 down the wall, so the centre stands 2 below the top and 4 inside the wall, at
/// `(rho, h) = (6, 8)`, and the section is the quarter ellipse about it with semi-axes 4 and
/// 2, the middle weight `cos 45`.
fn conic_rim(size: Size) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let wall = Surface::Cylinder(
        Cylinder::new(frame(Point3::ORIGIN, z), mm(10.0), Sense::Forward).unwrap(),
    );
    let top = plane(Point3::new(0.0, 0.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 0.0, 8.0), z),
            mm(6.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let rho = super::super::Rho::new(w / (1.0 + w)).unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(top),
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(6.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(wall),
                Side::Back,
                Curve2::Line(Line2::new(Point2::new(0.0, 8.0), Vec2::new(10.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        size,
        Section::Conic(rho),
    )
    .unwrap()
}

/// Truth row (`SD32`, the pin's exact conic on a circle spine): the two-distance conic about
/// a cylinder's rim takes its revolution net up front, one span per quarter, every point on
/// the quarter ellipse about `(6, 8)` with semi-axes 4 and 2 in the meridian within the
/// bound, and at every spine parameter the net's section is the generator's at that station
/// (feet, apex and weight). Equal offsets (a constant radius with the conic) revolve too;
/// a conic along a line has no revolution net.
#[test]
fn a_conic_rims_revolution_net_is_the_quarter_ellipse() {
    use core::f64::consts::PI;
    let b = conic_rim(Size::Offsets([mm(2.0), mm(4.0)]));
    let along = run(0.0, 1.5 * PI);
    let n = net(&b, along, 1e-9);
    assert!(matches!(n.leader(), super::Leader::Arcs(_)));
    assert_eq!(n.spans().len(), 3);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-12, "{bound}");
    let back = stored(&n).unwrap();
    assert!(back.net() == n.net() && back.leader() == n.leader());
    let mut memo = super::SectionMemo::new();
    for k in 0..=24 {
        let t = along.min() + along.length() * f64::from(k) / 24.0;
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let st = super::station::solve(&b, t).unwrap();
        let section = b.section_at(&st, &mut memo).unwrap();
        for j in 0..=8 {
            let tau = f64::from(j) / 8.0;
            let p = led_point(&n, t, tau);
            let [x, y, z] = section.curve().point(tau, Approach::Above).unwrap();
            let gap = (p - Point3::new(x, y, z)).length();
            assert!(gap <= 1e-9, "t {t} tau {tau}: {gap}");
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let e = {
                let (x, y) = ((rho - 6.0) / 4.0, (p.z - 8.0) / 2.0);
                x * x + y * y
            } - 1.0;
            assert!(off <= 1e-12 && e.abs() <= 1e-12, "{off} {e} at {p:?}");
        }
    }
    let round = conic_rim(Size::Constant(mm(3.0)));
    assert!(round.revolves(along));
    let rho = super::super::Rho::new(0.6).unwrap();
    assert!(
        square(1.0, Section::Conic(rho), x_line(1.0))
            .to_nurbs_revolved(run(0.0, 1.0), 1e-9)
            .unwrap()
            .is_none()
    );
}

/// The principal curvatures' magnitudes at each point of a grid over the face `face` of the net
/// `n` (`each` points a side, the ends left out), the smaller first, with the point.
fn curvature_grid(n: &BlendNet, face: &Surface, each: u32) -> Vec<([f64; 2], Point3)> {
    let d = n.net().domain();
    let (lo, hi) = (d.min(), d.max());
    let mut out = Vec::new();
    for i in 1..each {
        for j in 1..each {
            let (a, b) = (
                f64::from(i) / f64::from(each),
                f64::from(j) / f64::from(each),
            );
            let uv = Point2::new(lo.x + a * (hi.x - lo.x), lo.y + b * (hi.y - lo.y));
            let [k1, k2] = face.principal_curvatures(uv, ABOVE).unwrap();
            let (p, q) = (k1.abs(), k2.abs());
            out.push(([p.min(q), p.max(q)], face.point(uv)));
        }
    }
    out
}

fn blend_face(n: BlendNet) -> Surface {
    use crate::procedural::{BlendSurface, Procedural};
    Surface::Procedural(Arc::new(Procedural::new(BlendSurface::from(n)).unwrap()))
}

/// Row PF5633 (the pin's `face_evaluation::principal_curvatures`): a round's face bends across
/// at its ball's radius, read on the blend's definition, not on the net that is only within its
/// bound of it. The round of the edge between two square planes is the cylinder of radius `r`
/// about `(x, r, r)` whatever the spine (here a circle, so the stations' planes turn and the
/// feet's series are not linear in `t`): its principal curvatures are `1 / r` and `0`.
#[test]
fn a_rounds_curvatures_are_its_definitions_on_a_turning_spine() {
    for r in [1.0, 2.5] {
        let n = net(&square(r, Section::Circle, bent(r)), run(1.4, 1.75), 1e-6);
        for ([k0, k1], p) in curvature_grid(&n, &blend_face(n.clone()), 8) {
            assert!(k0 <= 1e-9 / r, "{k0} at {p:?}");
            assert!(
                (k1 * r - 1.0).abs() <= 1e-12,
                "r {r}: {} at {p:?}",
                1.0 / k1
            );
        }
    }
}

/// Row PF5633: the round on a bore's rim ([`rim`]) is the torus about the bore's axis of major
/// radius `R = 5.3` and minor `r = 0.3`: at a point `rho` from the axis its principal curvatures
/// are `1 / r` across and `|rho - R| / (r rho)` along the rim (the parallel's normal curvature).
#[test]
fn a_rim_rounds_curvatures_are_its_toruss() {
    let n = net(&rim(), run(0.4, 2.2), 1e-6);
    for ([k0, k1], p) in curvature_grid(&n, &blend_face(n.clone()), 8) {
        let rho = fmath::hypot(p.x - 15.0, p.y - 15.0);
        let along = (rho - 5.3).abs() / (0.3 * rho);
        assert!((k1 * 0.3 - 1.0).abs() <= 1e-12, "{} at {p:?}", 1.0 / k1);
        assert!((k0 - along).abs() <= 1e-12, "{k0} != {along} at {p:?}");
    }
}

/// Row PF5633: a rolling ball of the linear radius law `r(t) = 1 + t / 20` between the
/// square planes (its centres on the line `(t, r, r)`) sweeps a circular cone. The ball at `t`
/// touches it along a characteristic circle, a line of curvature (Joachimsthal), where the
/// surface bends as the ball does: `1 / r(t)` across; the cone's ruling does not bend, `0`.
/// The section at `t` is that touch circle, so the point at `(t, tau)` is on ball `t`'s.
#[test]
fn a_variable_rounds_curvatures_are_its_balls() {
    let n = net(&law_round(&[1.0, 2.0]), run(0.0, 20.0), 1e-6);
    let d = n.net().domain();
    let face = blend_face(n.clone());
    for i in 1..8 {
        for j in 1..8 {
            let (u, v) = (
                d.min().x + f64::from(i) / 8.0 * (d.max().x - d.min().x),
                f64::from(j) / 8.0,
            );
            let [k1, k2] = face.principal_curvatures(Point2::new(u, v), ABOVE).unwrap();
            let (a, b) = (k1.abs().min(k2.abs()), k1.abs().max(k2.abs()));
            let r = 1.0 + u / 20.0;
            assert!(a <= 1e-9, "{a} at {u} {v}");
            assert!(
                (b * r - 1.0).abs() <= 1e-12,
                "{} != {r} at {u} {v}",
                1.0 / b
            );
        }
    }
}

/// Row PF5633: the curvatures are about the face's normal (its net's), signed as the net's
/// own reading signs them, on a face flipped and moved as on one placed as made; the net's
/// reading is within its bound's effect of the definition's.
#[test]
fn a_placed_rounds_curvatures_keep_the_nets_signs() {
    use crate::procedural::{BlendSurface, Procedural};
    let n = net(
        &square(1.0, Section::Circle, bent(1.0)),
        run(1.4, 1.75),
        1e-6,
    );
    let place =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 0.0), 0.7).unwrap();
    for flip in [[false, false], [true, false], [false, true], [true, true]] {
        let b = BlendSurface::placed(n.clone(), &place, flip).unwrap();
        let mesh = Surface::Nurbs(Arc::new(b.net().clone()));
        let d = b.net().domain();
        let (lo, hi) = (d.min(), d.max());
        let face = Surface::Procedural(Arc::new(Procedural::new(b).unwrap()));
        for (a, c) in [(0.3, 0.2), (0.5, 0.5), (0.8, 0.9)] {
            let uv = Point2::new(lo.x + a * (hi.x - lo.x), lo.y + c * (hi.y - lo.y));
            let got = face.principal_curvatures(uv, ABOVE).unwrap();
            let was = mesh.principal_curvatures(uv, ABOVE).unwrap();
            for (g, w) in got.iter().zip(was) {
                assert!(
                    (g - w).abs() <= 1e-5,
                    "{flip:?}: {got:?} against the net's {was:?}"
                );
            }
            assert!(
                (got[0].abs().max(got[1].abs()) - 1.0).abs() <= 1e-12,
                "{got:?}"
            );
        }
    }
}

/// Row PF5581 (the pin's `span_is_internal_pole`, #30534): a span is an inner pole where all
/// four Bézier control points of one of its rails (the first or last homogeneous point of each
/// row) lie within the zone of that rail's first; the net's flush merges such a span
/// ([`super::collapse_pole_spans`]). A rail moving 4e-8 over the span (20176's narrow corner,
/// whose short links' feet run a thousandth as fast as the spine) is one even where the other
/// rail and the section's middle move far; a rail moving by the zone's own length is not; the
/// homogeneous points are read as points (their weight divided out).
#[test]
fn a_span_is_an_inner_pole_where_one_rail_stays_within_the_zone() {
    use scx_curve::INNER_POLE_ZONE;
    let row = |x0: f64, x1: f64, w: f64| {
        vec![
            [x0 * w, 0.0, 0.0, w],
            [0.5, 1.0, 0.0, 1.0],
            [x1 * w, 0.0, 2.0 * w, w],
        ]
    };
    let span = |d0: f64, d1: f64| -> Vec<Vec<[f64; 4]>> {
        (0..4)
            .map(|i| {
                let s = f64::from(i) / 3.0;
                row(s * d0, 1.0 + s * d1, 1.0 + 0.25 * s)
            })
            .collect()
    };
    // the first rail creeps 4e-8, the last moves 1
    assert!(super::rail_pole(&span(4e-8, 1.0)));
    // the last rail creeps, the first moves
    assert!(super::rail_pole(&span(1.0, 4e-8)));
    // neither creeps: one moves by twice the zone
    assert!(!super::rail_pole(&span(2.0 * INNER_POLE_ZONE, 1.0)));
    // not a cubic span's four rows
    assert!(!super::rail_pole(&span(0.0, 0.0)[..3]));
}

/// t2's reproducers (review 1218zzBN): the round of [`square`] whose spine is the forward
/// circle of radius `10 r` about `+z` through the cylinder's axis point `(0, r, r)` at a
/// quarter turn (centre `(0, -9r, r)`). At `r = 1e-6` the whole round is inside the inner
/// pole zone, so every span is a pole span the net's flush tries to merge.
fn pole_circle(r: f64) -> Blend {
    let c = Point3::new(0.0, -9.0 * r, r);
    let spine = Curve::Circle(
        Circle::new(
            frame(c, Vec3::new(0.0, 0.0, 1.0)),
            mm(10.0 * r),
            Sense::Forward,
        )
        .unwrap(),
    );
    square(r, Section::Circle, spine)
}

/// Whether `span` is one of the bisection's spans of `[t0, t0 + len]`: a power-of-two part of
/// it, at a multiple of its own length. A span the flush merged from two is not.
fn dyadic(span: Extent1d, t0: f64, len: f64) -> bool {
    let w = span.max() - span.min();
    let mut part = len;
    while part > 1.5 * w {
        part *= 0.5;
    }
    let at = (span.min() - t0) / w;
    (part / w - 1.0).abs() < 1e-6 && (at - at.round()).abs() < 1e-6
}

/// Row PF5581 (t2 1218zzBN, 1): a merged sampled span is accepted and stored on the estimate
/// every sampled span is decided on: under `Proofs::Defer` the pin's `SAMPLED_SAFETY` (2) times
/// its sampled distance (row PF3494). On the pole circle at `r = 1e-6`, tolerance `1e-12`,
/// the whole run's raw distance `8.7e-13` is in the allowance but twice it is not: the merge
/// of the two halves was accepted on the raw distance and stored with it. Now no deferred span
/// has an estimate over the tolerance, and the deferred net is still the sampled fit at half
/// the tolerance span for span, each estimate exactly twice the sampled distance, on a run
/// whose flush does merge spans (one not a bisection's).
#[test]
fn a_merged_deferred_span_keeps_the_deferred_estimate() {
    let (b, stop) = (pole_circle(1e-6), Stop::new());
    let all = Budget::unlimited;
    for (t0, t1) in [(1.5, 1.6), (0.2, 2.9)] {
        let along = run(t0, t1);
        let deferred = b
            .to_nurbs_deferred(along, &[], &[], 1e-12, NetFit::Exact, &mut all(), &stop)
            .unwrap();
        let sampled = b
            .to_nurbs_sampled(along, &[], &[], 0.5e-12, NetFit::Exact, &mut all(), &stop)
            .unwrap();
        assert_eq!(deferred.spans().len(), sampled.spans().len());
        for (d, s) in deferred.spans().iter().zip(sampled.spans()) {
            assert_eq!(d.along(), s.along());
            let SpanProof::Unproven { sampled: ds, why } = d.proof() else {
                panic!("a deferred span is unproven: {d:?}");
            };
            assert_eq!(why, Undecided::Deferred);
            assert!(ds <= 1e-12, "{t0}..{t1}: {ds}");
            assert!(
                matches!(s.proof(), SpanProof::Unproven { sampled, .. } if 2.0 * sampled == ds),
                "{s:?} {ds}"
            );
        }
        if t1 - t0 > 1.0 {
            assert!(
                deferred
                    .spans()
                    .iter()
                    .any(|s| !dyadic(s.along(), t0, t1 - t0)),
                "the flush merges a span on the long run"
            );
        }
    }
}

/// Row PF5581 (t2 1218zzBN, 2): the flush never drops a requested station's row (row PF2811:
/// another face meets the rail there exactly). On the pole circle at `r = 0.001`, tolerance
/// `1e-8`, stations `1.55` and `1.55004` (about `4e-7` apart, a pole span between them) both
/// stay span ends under every proof mode; the pole span between them stays as laid.
#[test]
fn the_flush_keeps_requested_stations() {
    let (b, stop) = (pole_circle(0.001), Stop::new());
    let along = run(1.5, 1.6);
    let stations = [1.55, 1.55004];
    let all = Budget::unlimited;
    for net in [
        b.to_nurbs_sampled(
            along,
            &[],
            &stations,
            1e-8,
            NetFit::Exact,
            &mut all(),
            &stop,
        ),
        b.to_nurbs_deferred(
            along,
            &[],
            &stations,
            1e-8,
            NetFit::Exact,
            &mut all(),
            &stop,
        ),
        b.to_nurbs_across(
            along,
            &[],
            &stations,
            1e-8,
            NetFit::Exact,
            &mut all(),
            &stop,
        ),
    ] {
        let net = net.unwrap();
        let ends: Vec<f64> = net.spans().iter().map(|s| s.along().min()).collect();
        for t in stations {
            assert!(ends.contains(&t), "{t} in {ends:?}");
        }
    }
}

/// Row PF5581 (t2 1218zzBN, 3): the flush charges the caller's budget one unit a certificate
/// attempted, as the decision does, and makes none once it has run out. With no budget the
/// stationed line round's spans (spine through `(0, r, r)` along `(0.01, 0, 0)`, `r = 0.001`)
/// are all unproven for the budget, and nothing more is charged than the one unit that ran
/// out: the merge across the pole span was certified unpaid before.
#[test]
fn the_flush_certifies_nothing_without_budget() {
    let r = 0.001;
    let spine = Curve::Line(Line::new(Point3::new(0.0, r, r), Vec3::new(0.01, 0.0, 0.0)).unwrap());
    let (b, stop) = (square(r, Section::Circle, spine), Stop::new());
    let mut budget = Budget::new(0);
    let net = b
        .to_nurbs_across(
            run(1.5, 1.6),
            &[],
            &[1.55, 1.55004],
            1e-8,
            NetFit::Exact,
            &mut budget,
            &stop,
        )
        .unwrap();
    assert_eq!(budget.used(), 1);
    for s in net.spans() {
        assert!(
            matches!(
                s.proof(),
                SpanProof::Unproven {
                    why: Undecided::Budget,
                    ..
                }
            ),
            "{s:?}"
        );
    }
}

/// Row PF5581 (t2 1218zzBN, 3): a budget that runs out partway through the decision or the
/// flush stays out. On the pole circle at `r = 1e-6` over `[1, 2.2]`, decided left to right,
/// every limit below the whole run's work charges exactly one unit past it and no more, and
/// after the first span left unproven for the budget every span is: the flush merges such
/// spans unproven (one not a bisection's, at some limit) and certifies none of them.
#[test]
fn a_budget_run_out_in_the_flush_stays_out() {
    let (b, stop) = (pole_circle(1e-6), Stop::new());
    let (t0, t1) = (1.0, 2.2);
    let along = run(t0, t1);
    let net = |budget: &mut Budget| {
        b.to_nurbs_across(along, &[], &[], 1e-12, NetFit::Exact, budget, &stop)
            .unwrap()
    };
    let mut whole = Budget::unlimited();
    let full = net(&mut whole);
    let work = whole.used();
    assert!(full.spans().len() > 2, "{}", full.spans().len());
    let mut merged_unpaid = false;
    for limit in (0..work).step_by(3).chain([work - 1, work]) {
        let mut budget = Budget::new(limit);
        let n = net(&mut budget);
        assert_eq!(budget.used(), (limit + 1).min(work), "limit {limit}");
        let out = |s: &super::SpanBound| {
            matches!(
                s.proof(),
                SpanProof::Unproven {
                    why: Undecided::Budget,
                    ..
                }
            )
        };
        let first = n
            .spans()
            .iter()
            .position(out)
            .unwrap_or_else(|| n.spans().len());
        assert!(n.spans()[first..].iter().all(out), "limit {limit}");
        merged_unpaid |= n.spans()[first..]
            .iter()
            .any(|s| !dyadic(s.along(), t0, t1 - t0));
    }
    assert!(merged_unpaid);
}

/// Two cylinders of radius 5 about `z` and `y` through `(o, 0, 0)` and a ball of the Bernstein
/// law `values` inside both, over the quarter of their crossing `(5 cos t, 5 sin t, 5 sin t)`
/// from the point `(o + 5, 0, 0)`, where their walls are tangent, to `t = pi / 2` (row PF7169).
fn crossed_law_round(o: f64, values: &[f64]) -> Blend {
    crossed_law_round_on(o, values, |_, wall| wall)
}

/// [`crossed_law_round`] with each wall as `wall` gives it, from its place and its cylinder.
fn crossed_law_round_on(o: f64, values: &[f64], wall: impl Fn(usize, Surface) -> Surface) -> Blend {
    use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, SQRT_2};
    let centre = Point3::new(o, 0.0, 0.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    // the feet of the edge's points, near enough for Newton: the turn `t`, the height `5 sin t`
    let support = |i: usize, z: Vec3, turn: f64| {
        let f = Frame::new(centre, z, x).unwrap();
        let rail = Line2::new(Point2::new(0.0, 0.0), Vec2::new(turn, 4.5)).unwrap();
        let cylinder = Cylinder::new(f, mm(5.0), Sense::Forward).unwrap();
        Support::new(
            Arc::new(wall(i, Surface::Cylinder(cylinder))),
            Side::Back,
            Curve2::Line(rail),
        )
    };
    let f = Frame::new(centre, Vec3::new(0.0, -FRAC_1_SQRT_2, FRAC_1_SQRT_2), x).unwrap();
    let edge = scx_curve::Ellipse::new(f, mm(5.0), mm(5.0 * SQRT_2), Sense::Forward).unwrap();
    let law = Law::new(
        Measure::Radius,
        LawRound::RollingBall,
        values,
        0.0,
        1.0 / FRAC_PI_2,
    )
    .unwrap();
    Blend::new(
        [
            support(0, Vec3::new(0.0, 0.0, 1.0), 1.0),
            support(1, Vec3::new(0.0, 1.0, 0.0), -1.0),
        ],
        Curve::Ellipse(edge),
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (PF7169): a ball whose radius changes toward a point where its walls are tangent
/// does not fold there. At that point the centre moves by `G = (10 - r) / sqrt 2` along the
/// edge and by `r'` toward the axis, and the progress is `G^2 (1 + r / (2 (5 - r)))`: well above
/// zero for any slope. Proved clear either way round, for a small change as for a large one,
/// far from the origin too.
#[test]
fn a_changing_ball_is_proved_not_to_fold_into_a_tangent_point() {
    let quarter = run(0.0, core::f64::consts::FRAC_PI_2);
    for o in [0.0, 2000.0] {
        for law in [[1.0, 2.0], [2.0, 1.0], [0.1, 0.2], [1.0, 1.01]] {
            let b = crossed_law_round(o, &law);
            let got = b
                .balls_fold(quarter, AIM, [true, false], &Stop::new())
                .unwrap();
            // clear, but for the piece it closes on the point by, named by the radius there
            let Folding::ClearToClose { radius } = got else {
                panic!("{law:?} at {o}: {got:?}");
            };
            assert!((radius - law[0]).abs() < 1e-9, "{law:?} at {o}: {radius}");
        }
    }
}

/// Row PF7169 (t2 1223O): a wall's knot line across the narrow part of the arc, at no halving's
/// end, is crossed as one farther on is. Each wall is one rational arc about the tangent point,
/// and the same arc with a knot put in at `u = 0.1183`, which the foot crosses near `t = 0.02`,
/// or at -0.0371 on the other wall, or both. The shape is the same, and so is the answer.
#[test]
fn a_knot_line_across_the_narrow_arc_is_not_a_fold() {
    let along = run(0.0, 0.5);
    // the wall some 0.75 rad either way of `u = 0`, as one arc: [`Cylinder::to_nurbs`] breaks there
    let one_arc = |wall: &Surface| {
        let turn = 3.75;
        // `u` is a length only at the quarters' ends, so the half angle's cosine is the points'
        let [p, q, across] =
            [0.0, turn, 5.0 * core::f64::consts::PI].map(|u| wall.point(Point2::new(u, 0.0)));
        let axis = p + (across - p) * 0.5;
        let weight = (p - axis).dot(q - axis) / 25.0;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (u, w) in [(-turn, 1.0), (0.0, weight), (turn, 1.0)] {
            for v in [-1.0, 4.5] {
                let p = wall.point(Point2::new(u, v));
                // half a turn on, the point across the axis
                let across = wall.point(Point2::new(u + 5.0 * core::f64::consts::PI, v));
                let axis = p + (across - p) * 0.5;
                points.push((axis + (p - axis) * (1.0 / w)).to_array());
                weights.push(w);
            }
        }
        NurbsSurface::new(
            KnotVector::new(2, vec![-turn, -turn, -turn, turn, turn, turn]).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 4.5, 4.5]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            Some(Net::new(3, 2, weights).unwrap()),
        )
        .unwrap()
    };
    for law in [[1.0, 2.0], [2.0, 1.0]] {
        for knots in [
            [None, None],
            [Some(0.1183), None],
            [None, Some(-0.0371)],
            [Some(0.1183), Some(-0.0371)],
        ] {
            let b = crossed_law_round_on(0.0, &law, |i, wall| {
                let one = one_arc(&wall);
                // the same wall, to the rounding: 5 from its axis
                let [p, across] =
                    [0.0, 5.0 * core::f64::consts::PI].map(|u| wall.point(Point2::new(u, 2.0)));
                let on = Surface::Nurbs(Arc::new(one.clone())).point(Point2::new(1.0, 2.0));
                let off = (on - (p + (across - p) * 0.5)).length();
                assert!((off - 5.0).abs() < 1e-12, "{off}");
                Surface::Nurbs(Arc::new(match knots[i] {
                    Some(k) => one.insert_knot(ParamAxis::U, k, 1).unwrap(),
                    None => one,
                }))
            });
            let got = b
                .balls_fold(along, AIM, [true, false], &Stop::new())
                .unwrap();
            assert!(
                matches!(got, Folding::ClearToClose { radius } if (radius - law[0]).abs() < 1e-9),
                "{law:?} {knots:?}: {got:?}"
            );
        }
    }
}

/// The narrow arc's bound is a lower bound: on boxes about stations beside the tangent point it
/// is above zero and at most the progress read at every station inside (the pin's closed
/// form). At the point itself, over the box the feet close in, at most the closed form's value.
#[test]
fn the_narrow_arcs_bound_is_below_the_progress_read() {
    use super::super::{narrow, station};
    for law in [[1.0, 2.0], [2.0, 1.0], [0.5, 3.0]] {
        let b = crossed_law_round(0.0, &law);
        let at = |t: f64| {
            let s = station::solve_from(&b, t, [t, 4.5 * t, -t, 4.5 * t]).unwrap();
            let [p, q] = s.uv();
            ([p.x, p.y, q.x, q.y], b.progress(&s.near(), true).unwrap())
        };
        for t in [0.01, 0.03, 0.06] {
            let (a, c) = (0.99 * t, 1.01 * t);
            let (x, _) = at(t);
            let ts = Ivl::new(a, c);
            // the box the feet sweep, as the span's test takes it
            let mut wide = [1e-12_f64; 4];
            for (y, _) in [at(a), at(c)] {
                for ((w, y), x) in wide.iter_mut().zip(y).zip(x) {
                    *w = w.max(1.5 * (y - x).abs());
                }
            }
            let ov = station::over_box(&b, ts, x, wide, station::Held::Read).unwrap();
            let lo = narrow::progress_over(&b, ts, x, ov.root).unwrap();
            assert!(lo > 0.0, "{law:?} at {t}: {lo}");
            for s in [a, t, c] {
                let (_, read) = at(s);
                assert!(lo <= read, "{law:?} at {s}: {lo} over {read}");
            }
        }
        let (x, _) = at(1e-3);
        let y = narrow::closing_box(&b, x, [0.0; 4]).unwrap();
        let lo = narrow::progress_over(&b, Ivl::new(0.0, 1e-3), x, y).unwrap();
        let (r, slope) = (law[0], (law[1] - law[0]) / core::f64::consts::FRAC_PI_2);
        let g2 = (10.0 - r) * (10.0 - r) / 2.0;
        let truth = g2 * (1.0 + r / (2.0 * (5.0 - r))) / (g2 + slope * slope);
        assert!(lo > 0.0 && lo <= truth, "{law:?}: {lo} over {truth}");
    }
}

/// Truth row (PF7169): a round that is regular at the tangent point and folds farther on is
/// still named, by the radius it folds at. From 0.5 to 3 the touch arc opens to a half turn at
/// the radius 2.80, read outside the kernel (progress 0.50 at 2.7998, below -2 at 2.8077).
#[test]
fn a_fold_far_from_a_tangent_point_is_found() {
    let quarter = run(0.0, core::f64::consts::FRAC_PI_2);
    let b = crossed_law_round(0.0, &[0.5, 3.0]);
    let got = b
        .balls_fold(quarter, AIM, [true, false], &Stop::new())
        .unwrap();
    let Folding::Folds { radius } = got else {
        panic!("{got:?}");
    };
    assert!((radius - 2.8037).abs() < 4.0e-3, "{radius}");
}

/// A ball that stops fitting between the walls is not called a fold. On this edge the progress
/// at a foot is `mu (|c'|^2 - r'^2)`, above zero wherever a ball fits, and read outside the
/// kernel it stays above 0.7 of `|c'|^2` up to the radius 3.4, past which no ball touches both
/// walls: what is not known there is said to be undecided, by the radius reached.
#[test]
fn a_ball_that_stops_fitting_is_undecided_and_no_fold() {
    let quarter = run(0.0, core::f64::consts::FRAC_PI_2);
    let b = crossed_law_round(0.0, &[0.2, 0.2, 9.0, 0.2]);
    let got = b
        .balls_fold(quarter, AIM, [true, false], &Stop::new())
        .unwrap();
    let Folding::Undecided { radius } = got else {
        panic!("{got:?}");
    };
    assert!(radius > 3.3 && radius < 3.5, "{radius}");
}

/// Row PF7425: a sampled net over a wall whose curvature jumps at a knot line is cut where the
/// foot crosses the line, and each span beside it reads its own side's rate, so it stands within
/// its tolerance of the blend everywhere, in few spans. The run is no dyadic multiple of the
/// line's place, so no halving lands on it. The truth is the station solved at each parameter.
#[test]
fn a_sampled_net_is_cut_where_a_foot_crosses_a_walls_knot_line() {
    const R: f64 = 0.1;
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(bent_wall()))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(Surface::Plane(Plane::new(f))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(R)),
        Section::Circle,
    )
    .unwrap();
    for tol in [1e-6, 1e-8, 1e-9] {
        let n = b
            .to_nurbs_sampled(
                run(0.2, 0.83),
                &[],
                &[],
                tol,
                NetFit::Exact,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        let mut memo = super::SectionMemo::new();
        let mut worst: f64 = 0.0;
        for s in n.spans() {
            let (lo, hi) = (s.along().min(), s.along().max());
            for i in 0..=16 {
                let t = lo + (hi - lo) * f64::from(i) / 16.0;
                let Ok(st) = super::station::solve(&b, t) else {
                    // a foot on the line itself: no box about it lies in one piece
                    continue;
                };
                let exact =
                    super::section_controls(&b, n.layout, &st.near(), Approach::Above, &mut memo)
                        .unwrap();
                for k in 0..=8 {
                    let tau = f64::from(k) / 8.0;
                    let p = super::eval_layout(n.layout, &exact, tau).unwrap();
                    let [x, y, z] = n.net().point([t, tau], [Approach::Above; 2]).unwrap();
                    worst = worst.max((p - Vec3::new(x, y, z)).length());
                }
            }
        }
        let spans = n.spans().len();
        eprintln!(
            "NETLINE tol {tol} spans {spans} worst {worst} stated {:?}",
            n.sampled()
        );
        assert!(worst <= tol, "{worst} > {tol} over {spans} spans");
    }
}

/// Row PF7425: where a wall turns at a knot line the foot jumps, and no halving brings the span
/// over the jump nearer. Four in a row that gain nothing end it, so the net stays small. It
/// says it is over its tolerance, and the gap it states is no less than one read at points off
/// its own grid.
#[test]
fn a_net_over_a_jump_stops_halving_and_states_its_gap() {
    const R: f64 = 0.1;
    // flat, then rising by 0.08 to the unit from x = 1/2
    let points = [
        (0.0, 0.0),
        (0.25, 0.0),
        (0.5, 0.0),
        (0.75, 0.02),
        (1.0, 0.04),
    ]
    .into_iter()
    .flat_map(|(x, z)| [-1.0, 2.0].map(|y| [x, y, z]))
    .collect();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(5, 2, points).unwrap(), None).unwrap();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(Surface::Plane(Plane::new(f))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(R)),
        Section::Circle,
    )
    .unwrap();
    let n = b
        .to_nurbs_sampled(
            run(0.2, 0.83),
            &[],
            &[],
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let mut memo = super::SectionMemo::new();
    let mut worst: f64 = 0.0;
    for s in n.spans() {
        let (lo, hi) = (s.along().min(), s.along().max());
        for i in 0..97 {
            let t = lo + (hi - lo) * (f64::from(i) + 0.41) / 97.0;
            let Ok(st) = super::station_as(&b, t, super::How::Sampled) else {
                continue;
            };
            let exact =
                super::section_controls(&b, n.layout, &st, Approach::Above, &mut memo).unwrap();
            for k in 0..=11 {
                let tau = f64::from(k) / 11.0;
                let p = super::eval_layout(n.layout, &exact, tau).unwrap();
                let [x, y, z] = n.net().point([t, tau], [Approach::Above; 2]).unwrap();
                worst = worst.max((p - Vec3::new(x, y, z)).length());
            }
        }
    }
    let (spans, stated) = (n.spans().len(), n.sampled().unwrap());
    eprintln!("NETJUMP spans {spans} worst {worst} stated {stated}");
    assert!(n.is_over_tolerance(), "{stated} over {spans} spans");
    assert!(1e-6 < worst && worst <= stated, "{worst}, {stated} stated");
    assert!(spans < 100, "{spans}");
    // The foot jumps by R 0.08, so no net is nearer than half of that there. One cut at the jump is
    // the whole of it off, on the side it does not run on from.
    assert!(worst < 0.6 * R * 0.08, "{worst}");
    // A face short of the jump keeps the net's run up to it, one across it the whole (row PF1992).
    let jump = n.spans().iter().find(|s| n.is_over(s)).unwrap().along();
    let part = n.clear_about(run(0.2, 0.3)).unwrap();
    assert_eq!((part.min(), part.max()), (0.2, jump.min()));
    assert_eq!(n.clear_about(run(0.2, 0.83)), None);
    let cut = n
        .edited(part, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!(!cut.is_over_tolerance() && cut.sampled().unwrap() <= 1e-6);
}

/// The face ends at the foot itself.
const FOOT: End = End { foot: 0, part: 0.0 };

/// A held chamfer's foot whose rate at the span's end came out `-9e-5` where the rail goes on
/// as `0.027 s^3` (row `PF5548`, `hole_rim_over_round` at 9.999), beside a rail that runs
/// steadily. The knot's rate is written again on a short part of the span: the rail never goes
/// back, its points move by no more than the distance recorded, the other rail's by nothing,
/// and the parts join `C1`. Within a tolerance smaller than the move nothing is written.
#[test]
fn a_foot_that_turns_back_at_a_knot_goes_forward() {
    let (back, up) = (-9e-5, 0.027);
    let span = || Laid {
        t: [0.0, 1.0],
        rows: vec![
            vec![[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0]],
            vec![[back / 3.0, 0.0, 0.0, 1.0], [1.0 / 3.0, 0.0, 1.0, 1.0]],
            vec![
                [2.0 * back / 3.0, 0.0, 0.0, 1.0],
                [2.0 / 3.0, 0.0, 1.0, 1.0],
            ],
            vec![[back + up, 0.0, 0.0, 1.0], [1.0, 0.0, 1.0, 1.0]],
        ],
        proof: SpanProof::Unproven {
            sampled: 1e-7,
            why: Undecided::Sampled,
        },
    };
    // a rail's point and rate by the parameter
    let at = |spans: &[Laid], j: usize, t: f64| {
        let s = spans.iter().find(|s| t <= s.t[1]).unwrap();
        let w = s.t[1] - s.t[0];
        let x = (t - s.t[0]) / w;
        let q: Vec<f64> = s.rows.iter().map(|r| r[j][0]).collect();
        let y = 1.0 - x;
        (
            y * y * y * q[0] + 3.0 * x * y * y * q[1] + 3.0 * x * x * y * q[2] + x * x * x * q[3],
            3.0 / w * (y * y * (q[1] - q[0]) + 2.0 * x * y * (q[2] - q[1]) + x * x * (q[3] - q[2])),
        )
    };
    let was = [span()];
    let mut now = vec![span()];
    // the span records the whole move of its control point, 1.75e-5, of which its row moves 4/9
    assert!(keep_forward(&mut now, FOOT, 2e-5));
    assert!(now.len() > 1);
    let SpanProof::Unproven { sampled, .. } = now[0].proof else {
        panic!("{:?}", now[0].proof);
    };
    let mut most = 0.0_f64;
    for i in 0..=4000 {
        let t = f64::from(i) / 4000.0;
        let ((p, rate), (q, _)) = (at(&now, 0, t), at(&was, 0, t));
        assert!(rate > 0.0, "{t}: {rate}");
        most = most.max((p - q).abs());
        assert!((at(&now, 1, t).0 - t).abs() < 1e-15, "{t}");
    }
    assert!(
        most < 1e-5 && most <= sampled - 1e-7 + 1e-15,
        "{most} {sampled}"
    );
    for w in now.windows(2) {
        let t = w[0].t[1];
        let (a, b) = (at(&w[..1], 0, t).1, at(&w[1..], 0, t).1);
        assert!((a - b).abs() < 1e-12, "{a} {b}");
    }

    let mut kept = vec![span()];
    assert!(!keep_forward(&mut kept, FOOT, 1.1e-7));
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].rows, was[0].rows);
}

/// The same foot where the knot's rate came out just above nothing and the rail turns back
/// inside the span (row `PF5548`, at 10, where the true rate at the knot is nothing): a rate
/// of `1e-6` at the knot, then back by a rate of `-2e-5` before it goes on. It goes forward all
/// along after, moved by no more than the tolerance.
#[test]
fn a_foot_that_turns_back_beside_a_knot_goes_forward() {
    let x = [0.0, 1e-6 / 3.0, -2e-5, 0.02];
    let mut now = vec![Laid {
        t: [0.0, 1.0],
        rows: x
            .iter()
            .zip(0..)
            .map(|(&x, i)| vec![[x, 0.0, 0.0, 1.0], [f64::from(i) / 3.0, 0.0, 1.0, 1.0]])
            .collect(),
        proof: SpanProof::Unproven {
            sampled: 0.0,
            why: Undecided::Sampled,
        },
    }];
    assert!(keep_forward(&mut now, FOOT, 1e-5));
    let at = |t: f64| {
        let s = now.iter().find(|s| t <= s.t[1]).unwrap();
        let w = s.t[1] - s.t[0];
        let (z, y) = ((t - s.t[0]) / w, 1.0 - (t - s.t[0]) / w);
        let q: Vec<f64> = s.rows.iter().map(|r| r[0][0]).collect();
        (
            y * y * y * q[0] + 3.0 * z * y * y * q[1] + 3.0 * z * z * y * q[2] + z * z * z * q[3],
            y * y * (q[1] - q[0]) + 2.0 * z * y * (q[2] - q[1]) + z * z * (q[3] - q[2]),
        )
    };
    for i in 0..=4000 {
        let t = f64::from(i) / 4000.0;
        let y = 1.0 - t;
        let was = 3.0 * t * y * y * x[1] + 3.0 * t * t * y * x[2] + t * t * t * x[3];
        let (p, rate) = at(t);
        assert!(rate > 0.0, "{t}: {rate}");
        assert!((p - was).abs() < 1e-5, "{t}: {p} {was}");
    }
}

/// A chamfer deeper than its wall (row `PF5548`, past 10): the foot goes back beside the knot by
/// a rate of `-1e-3`, as it truly does below the floor, and the row the face ends at, a
/// thousandth of the way across, stands still there but for the fit's error, `-1e-6`. That row
/// goes forward after, at every row from it to the held rail the sheet turns back nowhere, the
/// foot below still goes back, and what the foot's point moved by is in the record. Asked of
/// the foot itself the same net would be moved by far more, which is not within the room.
#[test]
fn a_row_the_face_ends_at_goes_forward_and_the_foot_below_it_does_not() {
    let part = 1e-3;
    let held = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    // the kept row's rate is -1e-6 at the knot and its rail goes on as 0.02 s^2
    let row = [0.0, -1e-6 / 3.0, 0.02 / 3.0 - 2e-6 / 3.0, 0.02 - 1e-6];
    let foot = |i: usize| (row[i] - part * held[i]) / (1.0 - part);
    let span = || Laid {
        t: [0.0, 1.0],
        rows: (0..4)
            .map(|i| vec![[foot(i), 0.0, 0.0, 1.0], [held[i], 0.0, 1.0, 1.0]])
            .collect(),
        proof: SpanProof::Unproven {
            sampled: 1e-7,
            why: Undecided::Sampled,
        },
    };
    let end = End { foot: 0, part };
    assert!(!regular(&span(), end));
    let mut now = vec![span()];
    assert!(keep_forward(&mut now, end, 1e-6));
    assert!(now.iter().all(|s| regular(s, end)));
    // the rate along x of the row `p` of the way across, at the part x of a span
    let rate = |s: &Laid, p: f64, x: f64| {
        let q: Vec<f64> = s
            .rows
            .iter()
            .map(|r| (1.0 - p) * r[0][0] + p * r[1][0])
            .collect();
        let y = 1.0 - x;
        y * y * (q[1] - q[0]) + 2.0 * x * y * (q[2] - q[1]) + x * x * (q[3] - q[2])
    };
    for s in &now {
        for i in 0..=100 {
            for j in 0..=20 {
                let p = part + (1.0 - part) * f64::from(j) / 20.0;
                assert!(rate(s, p, f64::from(i) / 100.0) > 0.0, "{:?} {i} {j}", s.t);
            }
        }
    }
    assert!(rate(&now[0], 0.0, 0.0) < 0.0);
    // the first part's own foot point against the unmoved net's, split there
    let w = now[0].t[1];
    let SpanProof::Unproven { sampled, .. } = now[0].proof else {
        panic!("{:?}", now[0].proof);
    };
    let moved = (now[0].rows[1][0][0] - w * foot(1)).abs();
    assert!(moved > 0.0 && sampled >= 1e-7 + moved, "{moved} {sampled}");
    assert!(!keep_forward(&mut vec![span()], FOOT, 1e-6));
}

/// Two rows that each go forward and cancel halfway: straight steps opposite ways, at right
/// angles to the section. Neither turns, and the sheet between them does (row `PF5548`, t2 1228K).
#[test]
fn rows_that_go_opposite_ways_are_no_regular_sheet() {
    let span = |way: f64| Laid {
        t: [0.0, 1.0],
        rows: (0..4)
            .map(|i| {
                let x = f64::from(i) / 3.0;
                vec![[x, 0.0, 0.0, 1.0], [way * x, 0.0, 1.0, 1.0]]
            })
            .collect(),
        proof: SpanProof::Unproven {
            sampled: 0.0,
            why: Undecided::Sampled,
        },
    };
    assert!(regular(&span(0.5), FOOT));
    assert!(!regular(&span(-0.5), FOOT));
}

/// A row that goes forward all along while its control points step back (row `PF5548`,
/// `hole_rim_over_round` at 10.001, hole first: steps of 26, -7 and 10 nm from the joint). The
/// span is split where it is, no point of it moved and nothing charged, and no control point
/// steps back after.
#[test]
fn a_row_whose_control_points_zigzag_is_split_and_not_moved() {
    let x = [0.0, 2.6e-8, 1.9e-8, 2.9e-8];
    let span = || Laid {
        t: [0.0, 1.468e-4],
        rows: (0..4)
            .map(|i| {
                let h = 1.468e-4 * f64::from(u32::try_from(i).unwrap()) / 3.0;
                vec![[x[i], 0.0, 0.0, 1.0], [h, 0.0, 1.0, 1.0]]
            })
            .collect(),
        proof: SpanProof::Unproven {
            sampled: 1e-9,
            why: Undecided::Sampled,
        },
    };
    assert!(regular(&span(), FOOT));
    let mut now = vec![span()];
    assert!(keep_forward(&mut now, FOOT, 1e-6));
    assert!(now.len() > 1);
    for s in &now {
        assert!(matches!(s.proof, SpanProof::Unproven { sampled, .. } if sampled == 1e-9));
        assert!(
            s.rows.windows(2).all(|r| r[1][0][0] > r[0][0][0]),
            "{:?}",
            s.rows
        );
        let at = s.t[1] / 1.468e-4;
        let y = 1.0 - at;
        let was = 3.0 * at * y * y * x[1] + 3.0 * at * at * y * x[2] + at * at * at * x[3];
        assert!((s.rows[3][0][0] - was).abs() < 1e-22, "{at}");
    }
}

/// A row that stands still at the knot and goes on as the cube of the way (row `PF5548`,
/// `hole_rim_over_round` at 10, turned): the control points beside the knot are 4e-12 and
/// 5.6e-9 back, the first within the coordinates' rounding, against 6.9e-6 on. The knot's rate is
/// written again from a part whose rise is over rounding, and the sheet turns back nowhere.
#[test]
fn a_row_that_stands_still_at_a_knot_goes_forward() {
    let steps = [-4.45e-12, -5.6e-9, 6.927e-6];
    let mut x = 25.0;
    let mut rows = vec![vec![[x, 0.0, 0.0, 1.0], [x, 0.0, 14.0, 1.0]]];
    for (s, i) in steps.iter().zip(1..) {
        x += s;
        rows.push(vec![
            [x, 0.0, 0.0, 1.0],
            [25.0 + 0.0611 * f64::from(i), 0.0, 14.0, 1.0],
        ]);
    }
    let span = Laid {
        t: [0.0, 0.075],
        rows,
        proof: SpanProof::Unproven {
            sampled: 1.9e-8,
            why: Undecided::Sampled,
        },
    };
    assert!(!regular(&span, FOOT));
    let mut now = vec![span];
    assert!(keep_forward(&mut now, FOOT, 5e-6));
    assert!(now.iter().all(|s| regular(s, FOOT)));
}

/// The round of the edge a plane leaning by `a` cuts across the end of a rod of radius `big`
/// about the x axis, from the inside: a ball of `r`, its centre on the ellipse where the cylinder
/// of radius `big - r` meets the plane moved in by `r`.
fn rod_end(big: f64, r: f64, a: f64) -> Blend {
    use core::f64::consts::FRAC_PI_2;
    use scx_curve::Ellipse;

    let (s, c) = fmath::sin_cos(a);
    let (d, f) = (big - r, Sense::Forward);
    let rod = Cylinder::new(
        Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        mm(big),
        f,
    )
    .unwrap();
    let end = Plane::new(Frame::new(Point3::ORIGIN, Vec3::new(-c, 0.0, s), Vec3::Y).unwrap());
    // the edge at t is `big / c` cos t up the lean and `big` sin t along -y
    let edge = Ellipse::new(
        Frame::new(Point3::ORIGIN, Vec3::new(c, 0.0, -s), Vec3::new(s, 0.0, c)).unwrap(),
        mm(big / c),
        mm(big),
        f,
    )
    .unwrap();
    let along_rod = Line2::new(Point2::new(big * FRAC_PI_2, r / c), Vec2::new(big, 0.0)).unwrap();
    let on_end = Circle2::new(
        Frame2::new(Point2::new(0.0, -r * s / c), Vec2::new(0.0, -1.0)).unwrap(),
        mm(d),
        Sense::Reversed,
    )
    .unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(Surface::Cylinder(rod)),
                Side::Back,
                Curve2::Line(along_rod),
            ),
            Support::new(
                Arc::new(Surface::Plane(end)),
                Side::Back,
                Curve2::Circle(on_end),
            ),
        ],
        Curve::Ellipse(edge),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap()
}

/// Row `PF8010`: a ball nearly as wide as the round it rolls inside has a proved net: at 1.85 and
/// 1.9 inside 2 none of its spans was before, and from 1.97 to 1.99 it takes hundreds
/// of spans, not thousands (row `PF8113`; 109 at 1.0, 351 at 1.99). Every point of it is the ball's radius from the curve
/// its centre runs on, known in closed form. The end leans less than `(big - r) / r`: past that the
/// ball leaves the section's plane, and there is no round.
#[test]
fn a_ball_nearly_as_wide_as_its_round_has_a_proved_net() {
    let (big, a) = (2.0, 0.004);
    for r in [1.0, 1.85, 1.9, 1.95, 1.97, 1.98, 1.99] {
        let b = rod_end(big, r, a);
        let n = net(&b, run(0.2, 1.4), 1e-6);
        assert!(
            n.bound().is_some_and(|b| b <= 1e-6),
            "r {r}: {:?}",
            n.bound()
        );
        assert!(n.spans().len() <= 512, "r {r}: {} spans", n.spans().len());
        let ((s, c), d) = (fmath::sin_cos(a), big - r);
        let centre = |f: f64| {
            let (sf, cf) = fmath::sin_cos(f);
            Point3::new((r + s * d * sf) / c, d * cf, d * sf)
        };
        for (p, bound) in grid(&n, 3) {
            let to = |f: f64| (p - centre(f)).length();
            let near = (0..=72)
                .map(|i| f64::from(i) * core::f64::consts::TAU / 72.0)
                .min_by(|x, y| to(*x).total_cmp(&to(*y)))
                .unwrap();
            // the nearest of the curve's points, by halving the step about the nearest of 72
            let (mut at, mut step) = (near, core::f64::consts::TAU / 72.0);
            while step > 1e-9 {
                match [at - step, at + step].into_iter().find(|f| to(*f) < to(at)) {
                    Some(f) => at = f,
                    None => step *= 0.5,
                }
            }
            let off = (to(at) - r).abs();
            assert!(off <= bound + 1e-9, "r {r}: {off} > {bound} at {p:?}");
        }
    }
}

/// A straight stretch of 12 along `x`, then a cubic that leaves its end with the bend `lift` sets
/// (none at 0, as a fitted spline ends) and turns left; run the other way, mirrored, where
/// `straight_last`. Rounded by 1 under the plane as [`blob`]; the knot between is at 1.
fn run_on(lift: f64, straight_last: bool, at: Vec3) -> Blend {
    let mut pts = vec![
        (-12.0, 0.0),
        (-8.0, 0.0),
        (-4.0, 0.0),
        (0.0, 0.0),
        (4.0, 0.0),
        (8.0, lift),
        (12.0, 3.0),
    ];
    if straight_last {
        for p in &mut pts {
            p.0 = -p.0;
        }
        pts.reverse();
    }
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    pushed(&pts, knots, at)
}

/// The curvatures per mm either side of `t = 1` of the net's row on the plane, by its own
/// control points.
fn plane_bends(n: &BlendNet) -> [f64; 2] {
    let laid: Vec<Laid> = n.laid().collect();
    let i = laid.iter().position(|l| l.t[0] == 1.0).unwrap();
    let foot = |r: &Vec<Hom<f64>>| {
        let [x, y, _, w] = *r.last().unwrap();
        Vec2::new(x / w, y / w)
    };
    let bend = |p: Vec2, q: Vec2, r: Vec2| {
        let (d, e) = (q - p, r - q);
        2.0 / 3.0 * (d.x * e.y - d.y * e.x) / fmath::powi(d.length(), 3)
    };
    let (a, b) = (&laid[i - 1].rows, &laid[i].rows);
    [
        // read from the knot back, which turns the sign
        -bend(foot(&a[3]), foot(&a[2]), foot(&a[1])),
        bend(foot(&b[0]), foot(&b[1]), foot(&b[2])),
    ]
}

/// The Hermite nets of `b` over its spine, certified and sampled.
fn hermite_nets(b: &Blend) -> [BlendNet; 2] {
    [super::How::Certified, super::How::Sampled].map(|how| {
        b.nurbs_hermite(
            run(0.0, 2.0),
            &[],
            1e-5,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
            how,
            false,
        )
        .unwrap()
    })
}

/// The spans of `n` on the bent side of `t = 1` (`above` it or below) over three times shorter
/// than the next one on: a cut's, never a division's of a smooth side.
fn cut_spans(n: &BlendNet, above: bool) -> usize {
    let mut w: Vec<f64> = n
        .spans()
        .iter()
        .map(super::SpanBound::along)
        .filter(|e| (e.mid() > 1.0) == above)
        .map(|e| e.length())
        .collect();
    if !above {
        w.reverse();
    }
    w.windows(2).filter(|p| p[1] > 3.0 * p[0]).count()
}

/// Truth row (PF7661): a side that ends without curvature and runs on straight has a contact
/// line without curvature there (an offset's is `k / (1 - r k)`), so the net's row on the plane
/// meets the straight stretch within the step the wall rule takes as none, on either side of the
/// knot, far from the origin too. One short span is cut for it. A cubic over the
/// divisions alone steps by 1e-6 and more.
#[test]
fn a_contact_line_runs_on_straight_without_a_step_in_its_curvature() {
    for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(2000.0, -300.0, 50.0)] {
        for straight_last in [false, true] {
            for n in hermite_nets(&run_on(0.0, straight_last, at)) {
                let [below, above] = plane_bends(&n);
                assert!(
                    below.abs() <= 5e-8 && above.abs() <= 5e-8,
                    "{below:e} {above:e} at {at:?}, last {straight_last}"
                );
                assert_eq!(
                    cut_spans(&n, !straight_last),
                    1,
                    "at {at:?}, last {straight_last}"
                );
            }
        }
    }
}

/// A side whose own end is bent has a true step there and keeps it, and its net is cut for
/// its tolerance alone (PF7661): the lift 0.01 gives the side `2/3 * 4 * 0.01 / 4^3` per mm, the contact line
/// that over one less it.
#[test]
fn a_true_step_in_curvature_stays_a_step() {
    let side = 2.0 / 3.0 * 0.01 / 16.0;
    for n in hermite_nets(&run_on(0.01, false, Vec3::new(0.0, 0.0, 0.0))) {
        let [below, above] = plane_bends(&n);
        assert!(below.abs() <= 2e-8, "{below:e}");
        assert!((above - side / (1.0 - side)).abs() <= 1e-4, "{above:e}");
        assert_eq!(cut_spans(&n, true), 0);
    }
}

/// A coarser net keeps the short span that holds the step away (PF7661).
#[test]
fn a_coarse_net_runs_on_straight_as_the_fine_one() {
    let [n, _] = hermite_nets(&run_on(0.0, false, Vec3::new(0.0, 0.0, 0.0)));
    let c = n.coarsened(0.0);
    let k = |n: &BlendNet| n.net().knots(ParamAxis::U).to_vec();
    let next = k(&n).into_iter().find(|&t| t > 1.0).unwrap();
    assert!(k(&c).contains(&next), "{:?}", k(&c));
}

/// A cut beside a run-on may not leave a part whose other rail stands still (PF7661). Over a
/// unit span one rail runs 1 mm and ends with a curvature of 2e-5 per mm, so its cut lies
/// `sqrt(0.9 * 4e-8 / 2e-5)` of the way in; the other runs straight. At 2e-5 mm in all that one
/// is no pole over the span, and one over the short part. At 2e-3 mm it is none over either.
#[test]
fn a_cut_beside_a_run_on_leaves_no_rail_standing_still() {
    let h = scx_num::vector3d::sqrt(0.9 * 4e-8 / 2e-5);
    let proof = SpanProof::Certified { bound: 0.0 };
    for (slow, fits) in [(2e-5, false), (2e-3, true)] {
        for (bent_first, at_end) in [(true, false), (true, true), (false, false), (false, true)] {
            // both rails' points and rates at `t`, the bend at the end `at_end`
            let at = |t: f64| {
                let s = if at_end { 1.0 - t } else { t };
                let bow = 1e-5 * s * s * (1.0 - s);
                let rate = 1e-5 * s * (2.0 - 3.0 * s) * if at_end { -1.0 } else { 1.0 };
                let rails = [
                    ([t, bow, 0.0], [1.0, rate]),
                    ([slow * t, 1.0, 0.0], [slow, 0.0]),
                ];
                let [(p, dp), (q, dq)] = if bent_first {
                    rails
                } else {
                    let [bent, still] = rails;
                    [still, bent]
                };
                let mut k = rail_knot(t, [p, q]);
                let mid = [0.5 * (dp[0] + dq[0]), 0.5 * (dp[1] + dq[1])];
                k.after.dq = [dp, mid, dq].map(|[x, y]| [x, y, 0.0, 0.0]).to_vec();
                k
            };
            let what = format!("{slow} mm, bent first {bent_first}, at the end {at_end}");
            let ends = [at(0.0), at(if at_end { 1.0 - h } else { h }), at(1.0)];
            assert!(
                !super::rail_pole(&super::coefs(&ends[0], &ends[2])),
                "{what}"
            );
            let parts = super::in_two(&ends, |_, _| Some(proof));
            assert_eq!(parts.is_some(), fits, "{what}");
            for l in parts.iter().flatten() {
                assert!(!super::rail_pole(&l.rows), "{what}");
            }
        }
    }
}

/// On a tilted cap the rim's feet travel much further along the wall
/// than their radius. The size of a certified net should not grow in
/// inverse proportion to the radius. Check both support orders.
#[test]
fn a_small_round_on_a_sloping_cap_keeps_a_compact_certified_net() {
    use scx_curve::{Ellipse, Ellipse2};
    let slope = 0.05;
    let radius = 0.01;

    let frame = Frame::new(Point3::ORIGIN, Vec3::new(-slope, 0., 1.), Vec3::X).unwrap();
    let post = Cylinder::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        mm(10.),
        Sense::Forward,
    )
    .unwrap();
    let major = mm(10. * fmath::hypot(1., slope));
    let spine = Ellipse::new(frame, major, mm(10.), Sense::Forward).unwrap();
    let mut supports = [
        Support::new(
            Arc::new(Surface::Cylinder(post)),
            Side::Back,
            Curve2::Line(Line2::new(Point2::new(0., 0.), Vec2::new(10., 0.)).unwrap()),
        ),
        Support::new(
            Arc::new(Surface::Plane(Plane::new(frame))),
            Side::Back,
            Curve2::Ellipse(Ellipse2::new(Frame2::WORLD, major, mm(10.), Sense::Forward).unwrap()),
        ),
    ];

    for _ in 0..2 {
        let b = Blend::new(
            supports.clone(),
            Curve::Ellipse(spine),
            Size::Constant(mm(radius)),
            Section::Circle,
        )
        .unwrap();
        let n = net(&b, run(0.0, 1.5), 5e-6);
        assert!(n.spans().len() < 512, "{} spans", n.spans().len());
        assert!(n.bound().is_some_and(|v| v <= 5e-6));
        let mut memo = super::SectionMemo::new();
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let [lo, hi] = [s.along().min(), s.along().max()].map(|t| {
                super::knot(
                    &b,
                    n.layout,
                    t,
                    &mut memo,
                    super::How::Certified,
                    &Stop::new(),
                )
                .unwrap()
            });
            let seen = super::sampled(
                &b,
                n.layout,
                &lo,
                &hi,
                &mut memo,
                super::How::Certified,
                &Stop::new(),
            )
            .unwrap();
            assert!(seen <= bound, "{seen} > {bound}");
        }
        supports.reverse();
    }
}

/// The round of radius `r` on the rim a lid of slope `slope` cuts on a post of radius 10, on
/// the `sides` of post and lid.
fn on_sloping_lid(slope: f64, r: f64, sides: [Side; 2], post_first: bool) -> Blend {
    use scx_curve::{Ellipse, Ellipse2};
    let lid = Frame::new(Point3::ORIGIN, Vec3::new(-slope, 0.0, 1.0), Vec3::X).unwrap();
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let post = Cylinder::new(up, mm(10.0), Sense::Forward).unwrap();
    let major = mm(10.0 * fmath::hypot(1.0, slope));
    let rim = Ellipse2::new(Frame2::WORLD, major, mm(10.0), Sense::Forward).unwrap();
    let mut supports = [
        Support::new(
            Arc::new(Surface::Cylinder(post)),
            sides[0],
            Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(10.0, 0.0)).unwrap()),
        ),
        Support::new(
            Arc::new(Surface::Plane(Plane::new(lid))),
            sides[1],
            Curve2::Ellipse(rim),
        ),
    ];
    if !post_first {
        supports.reverse();
    }
    Blend::new(
        supports,
        Curve::Ellipse(Ellipse::new(lid, major, mm(10.0), Sense::Forward).unwrap()),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap()
}

/// The net of `spans` equal spans over `along` as its writer laid it with the radii enclosed
/// apart alone, each span certified by them.
fn laid_apart(b: &Blend, along: Extent1d, spans: u32, tol: f64) -> BlendNet {
    use super::{Cert, How, Laid, Radii, SectionMemo, build, certify_with, knot_with};
    let layout = b.layout();
    let mut memo = SectionMemo::new();
    let at = |i: u32| {
        let t = along.min() + (along.max() - along.min()) * f64::from(i) / f64::from(spans);
        t.min(along.max())
    };
    let knots: Vec<_> = (0..=spans)
        .map(|i| {
            let how = How::Certified;
            knot_with(
                b,
                layout,
                at(i),
                &mut memo,
                how,
                None,
                Radii::Apart,
                &Stop::new(),
            )
            .unwrap()
        })
        .collect();
    let laid: Vec<_> = knots
        .windows(2)
        .map(|w| {
            let [lo, hi] = w else { unreachable!() };
            let rows = super::coefs(lo, hi);
            let by = Radii::Apart;
            let cert = certify_with(b, layout, [lo, hi], &rows, tol, &mut memo, None, by);
            let Cert::Within(bound) = cert else {
                panic!("a span the radii apart certify");
            };
            Laid::of(lo, hi, SpanProof::Certified { bound })
        })
        .collect();
    let (fit, how) = (NetFit::Exact, How::Certified);
    build(
        b,
        along,
        tol,
        fit,
        layout,
        &laid,
        Vec::new(),
        how,
        super::FRESH,
    )
    .unwrap()
}

/// A net certified before the normals were read is certified still, with no looser a bound:
/// where the ball nearly fills the post its radii by the normals alone are the wider form, and
/// refused such nets.
#[test]
fn a_net_certified_by_the_radii_apart_reads_back() {
    let sides = [Side::Back, Side::Back];
    for (slope, r) in [(0.001, 9.9), (0.0, 9.9), (0.05, 1.0), (0.25, 4.0)] {
        for post_first in [true, false] {
            let b = on_sloping_lid(slope, r, sides, post_first);
            let old = laid_apart(&b, run(0.0, 0.1), 24, 5e-6);
            let read = stored(&old).unwrap();
            assert_eq!(read.net(), old.net());
            for (now, then) in read.spans().iter().zip(old.spans()) {
                let (SpanProof::Certified { bound: now }, SpanProof::Certified { bound: then }) =
                    (now.proof(), then.proof())
                else {
                    panic!("not certified");
                };
                assert!(now <= then, "slope {slope} r {r}: {now:e} > {then:e}");
            }
        }
    }
}

/// The slack a net was coarsened with is the one it is read with, though the spans are proved
/// tighter now: another slack merges other spans, and the face is not the one that was saved.
#[test]
fn a_coarse_round_on_a_sloping_lid_reads_back_as_the_same_net() {
    let mut merged = 0;
    for (slope, r) in [(0.05, 1.0), (0.25, 4.0), (0.001, 9.9)] {
        for post_first in [true, false] {
            let b = on_sloping_lid(slope, r, [Side::Back, Side::Back], post_first);
            let old = laid_apart(&b, run(0.0, 0.1), 32, 5e-6);
            for reserve in [0.0, 1e-6] {
                let written = old.coarsened(reserve);
                merged += usize::from(written.net() != written.hermite());
                let read = stored(&written).unwrap();
                assert_eq!(read.net(), written.net());
                assert_eq!(read.removed().to_bits(), written.removed().to_bits());
            }
        }
    }
    assert!(merged > 0, "no net was coarsened");
}

/// An edit pays for the proof its net is coarsened by, a certificate a span, a span kept from
/// before too, and asks the stop flag before each. A grant that ends in it is no net kept fine:
/// that is the geometry's answer alone.
#[test]
fn a_coarse_nets_edit_pays_for_every_span_it_proves_again() {
    use super::Spend;
    let b = on_sloping_lid(0.05, 1.0, [Side::Back, Side::Back], true);
    let old = laid_apart(&b, run(0.0, 0.1), 32, 5e-6).coarsened(0.0);
    assert_ne!(old.net(), old.hermite(), "nothing was merged");
    // on a span end, so every span left is kept, and the edit itself has nothing to certify
    let along = run(old.spans()[2].along().max(), 0.1);
    let (go, set) = (Stop::new(), Stop::new());
    set.set();
    let all = &mut Budget::unlimited();
    let kept = old.edited(along, all, &go).unwrap();
    assert_eq!(kept.spans(), &old.spans()[3..]);
    assert_eq!(all.used(), 29);
    assert_ne!(kept.net(), kept.hermite(), "nothing was merged");
    assert_eq!(kept, kept.coarsened(0.0));
    let read = stored(&kept).unwrap();
    assert_eq!(read.net(), kept.net());
    assert_eq!(read.removed().to_bits(), kept.removed().to_bits());

    let just = &mut Budget::new(29);
    assert_eq!(old.edited(along, just, &go).as_ref(), Ok(&kept));
    for limit in [0, 1, 28] {
        let short = &mut Budget::new(limit);
        let ended = old.edited(along, short, &go);
        assert!(matches!(ended, Err(NetError::Exhausted(e)) if e.limit == limit));
        // the certificate that was not paid for is not made, nor any after it
        assert_eq!(short.used(), limit + 1);
    }
    // a flag set once the edit's own spans are done: the proof asks it before it pays
    let fine = old.edited_fine(along, &mut Budget::unlimited(), &go, false);
    let paid = &mut Budget::new(29);
    let ended = fine.and_then(|n| n.coarsened_by(0.0, Some(&mut Spend::new(paid, &set))));
    assert_eq!((ended, paid.used()), (Err(NetError::Stopped), 0));

    // for a caller with no use for a net the budget ran out on, one unit more for the edit, and no
    // net of any shorter grant; the stop is asked first
    let just = &mut Budget::new(30);
    assert_eq!(old.edited_paid(along, just, &go).as_ref(), Ok(&kept));
    for limit in 0..30 {
        let ended = old.edited_paid(along, &mut Budget::new(limit), &go);
        assert!(
            matches!(ended, Err(NetError::Exhausted(e)) if e.limit == limit),
            "{limit}"
        );
    }
    let unasked = &mut Budget::new(30);
    let ended = old.edited_paid(along, unasked, &set);
    assert_eq!((ended, unasked.used()), (Err(NetError::Stopped), 0));
}

/// A paid edit that builds the net afresh (across a rail joint, past it, a walled round) is refused
/// at every grant short of what it takes, soon, and its rebuild hears a stop.
#[test]
fn a_paid_edit_built_afresh_is_no_net_of_a_short_grant() {
    const R: f64 = 0.1;
    let (all, go, set) = (Budget::unlimited, Stop::new(), Stop::new());
    set.set();
    let paid = |n: &BlendNet, along: Extent1d, what: &str| {
        let plenty = &mut all();
        let made = n.edited_paid(along, plenty, &go).unwrap();
        let need = plenty.used();
        assert!(need > 1, "{what}: {need}");
        let just = &mut Budget::new(need);
        assert_eq!(n.edited_paid(along, just, &go), Ok(made), "{what}");
        assert_eq!(just.used(), need, "{what}");
        for limit in 0..need {
            let short = &mut Budget::new(limit);
            let ended = n.edited_paid(along, short, &go);
            assert!(
                matches!(ended, Err(NetError::Exhausted(e)) if e.limit == limit),
                "{what} at {limit} of {need}: {ended:?}"
            );
            assert!(short.used() <= limit + 2, "{what}: {}", short.used());
        }
        // a flag set once the edit itself is paid for
        let unasked = &mut all();
        let ended = n.edited_fine(along, unasked, &set, true);
        let stopped = NetError::Offset(scx_curve::CurveError::Stopped);
        assert!(
            matches!(&ended, Err(e) if *e == NetError::Stopped || *e == stopped),
            "{what}: {ended:?}"
        );
        assert!(unasked.used() < need, "{what}");
    };

    let floor = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let spine = Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    for section in [Section::Circle, Section::Chord] {
        let on = |s: Surface| Support::new(Arc::new(s), Side::Front, edge_rail());
        let b = Blend::new(
            [
                on(Surface::Nurbs(Arc::new(bent_wall()))),
                on(Surface::Plane(Plane::new(floor))),
            ],
            Curve::Line(spine),
            Size::Constant(mm(R)),
            section,
        )
        .unwrap();
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: 0.5,
        };
        let seed = [Point2::new(0.5, (R + 1.0) / 3.0), Point2::new(0.5, -R)];
        let j = [b.rail_joint(line, 0.5, seed, 1.0).unwrap().net];
        let (over, tol, fit) = (run(0.2, 0.8), 1e-7, NetFit::Exact);
        let sampled = b
            .to_nurbs_sampled(over, &j, &[], tol, fit, &mut all(), &go)
            .unwrap();
        let proved = b
            .to_nurbs_across(over, &j, &[], tol, fit, &mut all(), &go)
            .unwrap();
        for (n, how) in [(&sampled, "sampled"), (&proved, "proved")] {
            paid(n, run(0.19, 0.81), &format!("{section:?} {how} across"));
            paid(n, run(0.55, 0.81), &format!("{section:?} {how} past"));
        }
    }

    // a round on the edge between a floor and an extruded wall, a parabola
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
    let poles = [[0.0, 0.0], [0.5, 0.0], [1.0, 0.05]];
    let up = poles.iter().flat_map(|&[x, y]| [[x, y, -1.0], [x, y, 2.0]]);
    let up = Net::new(3, 2, up.collect()).unwrap();
    let wall = NurbsSurface::new(ku.clone(), kv, up, None).unwrap();
    let edge = poles.iter().map(|&[x, y]| [x, y, 0.0]).collect();
    let edge = NurbsCurve::new(ku, edge, None).unwrap();
    let b = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Back,
                edge_rail(),
            ),
            Support::new(
                Arc::new(plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Nurbs(Arc::new(edge)),
        Size::Constant(mm(R)),
        Section::Circle,
    )
    .unwrap();
    let n = b
        .to_nurbs(run(0.2, 0.8), 1e-6, NetFit::Exact, &mut all(), &go)
        .unwrap();
    assert!(n.walled_foot().is_some());
    paid(&n, run(0.1, 0.9), "walled");
}

/// The geometry's answer and the grant's stay apart: a net whose spans the radii apart do not
/// certify is kept fine, the certificate that failed paid for.
#[test]
fn a_net_the_radii_apart_do_not_prove_is_kept_fine() {
    use super::Spend;
    let b = on_sloping_lid(0.25, 0.01, [Side::Back, Side::Back], true);
    let n = net(&b, run(0.0, 0.5), 5e-6);
    assert!(n.bound().is_some());
    let (paid, go) = (&mut Budget::unlimited(), Stop::new());
    let kept = n
        .coarsened_by(0.0, Some(&mut Spend::new(paid, &go)))
        .unwrap();
    assert_eq!((kept.net(), kept.reserve()), (n.hermite(), Some(0.0)));
    assert!((1..=n.spans().len() as u64).contains(&paid.used()));
    let none = &mut Budget::new(0);
    let ended = n.coarsened_by(0.0, Some(&mut Spend::new(none, &go)));
    assert!(matches!(ended, Err(NetError::Exhausted(_))));
}

/// A read ended by the stop is no distance and no missing knot: a span would be cut, or kept with an
/// infinite one, for it.
#[test]
fn a_stop_between_the_sections_of_a_span_is_no_distance() {
    let along = run(1.2, 1.9);
    let (go, set) = (Stop::new(), Stop::new());
    set.set();
    for section in [Section::Circle, g(SmoothOrder::G2)] {
        let b = square(1.0, section, bent(1.0));
        let n = net(&b, along, 1e-5);
        let mut memo = super::SectionMemo::new();
        let how = super::How::Sampled;
        let [lo, hi] = [along.min(), along.max()]
            .map(|t| super::knot(&b, n.layout, t, &mut memo, how, &go).unwrap());
        for read in [super::sampled, super::kept_gap, super::estimate] {
            let mut read = |stop| read(&b, n.layout, &lo, &hi, &mut memo, how, stop);
            assert!(read(&go).unwrap().is_finite());
            assert!(read(&set).is_err());
        }
    }
}
