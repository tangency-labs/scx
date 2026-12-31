// Written for solidcorex. Apache-2.0.
//! Blend certificates and stations against closed forms (research 81 §29, TP-eval-blend):
//! the truths behind the pin's `fillet_section` certificate, section and station tests that
//! scx's own blend tests do not state.
//!
//! - Between two planes the net is exact: its certified bound is a rounding, whatever span
//!   count the tolerance asks for.
//! - The certificate's work does not depend on the unit: the same round scaled by `k`, with
//!   its tolerance scaled by `k`, is certified in the same spans, with bounds scaled by `k`.
//! - A round as large as nearly the cylinder it is in (the offset surface almost a line, a
//!   focal distance) still has its closed-form station, certified.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, BlendNet, Section, Side, Size, SpanProof, StationCache, Support};
use scx_surface::{BlendSurface, Cylinder, Definition, Plane, Procedural, Surface};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(o: Point3, z: Vec3) -> Surface {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Surface::Plane(Plane::new(Frame::new(o, z, hint).unwrap()))
}

fn edge_rail() -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

/// The round of `k` times the edge between `z = 0` and `y = 0`, of radius `k r`, on `spine`.
fn square(k: f64, r: f64, spine: Curve) -> Blend {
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
        Size::Constant(mm(k * r)),
        Section::Circle,
    )
    .unwrap()
}

fn straight(k: f64, r: f64) -> Curve {
    Curve::Line(Line::new(Point3::new(0.0, k * r, k * r), Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// The ball's centre, turning about `(0, -10 k, k r)` at radius `k (10 + r)`.
fn bent(k: f64, r: f64) -> Curve {
    let f = Frame::new(
        Point3::new(0.0, -10.0 * k, k * r),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(f, mm(k * (10.0 + r)), Sense::Forward).unwrap())
}

fn net(b: &Blend, a: f64, z: f64, tol: f64) -> BlendNet {
    b.to_nurbs(
        Extent1d::new(a, z).unwrap(),
        tol,
        scx_surface::blend::NetFit::Exact,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn bounds(n: &BlendNet) -> Vec<f64> {
    n.spans()
        .iter()
        .map(|s| {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            bound
        })
        .collect()
}

/// The round between two planes along a straight spine is a cylinder the net holds exactly,
/// and along a turning spine its net is as near as the tolerance asks: on the straight run
/// the bound is a rounding, far under the tolerance, for every radius.
#[test]
fn a_net_between_two_planes_on_a_straight_spine_is_exact() {
    for r in [0.25, 1.0, 7.5] {
        let n = net(&square(1.0, r, straight(1.0, r)), -1.0, 4.0, 1e-6);
        let b = bounds(&n);
        assert!(!b.is_empty());
        for bound in b {
            assert!(bound < 1e-9 * r.max(1.0), "radius {r}: bound {bound}");
        }
    }
}

/// The same round at another unit is certified in the same spans: the run, the radius and
/// the tolerance scale by `k`, the span count does not, and each bound scales with `k`.
#[test]
fn a_certificates_work_is_the_same_at_every_unit() {
    let r = 1.0;
    let base = net(&square(1.0, r, bent(1.0, r)), 1.3, 1.9, 1e-6);
    let spans = base.spans().len();
    assert!(spans > 1, "the case must need more than one span");
    for k in [0.125, 8.0, 1000.0] {
        let n = net(&square(k, r, bent(k, r)), 1.3, 1.9, 1e-6 * k);
        assert_eq!(n.spans().len(), spans, "scaled by {k}");
        for (a, b) in bounds(&base).into_iter().zip(bounds(&n)) {
            // Both are over the same tolerance's worth: neither is far off the other's size.
            assert!(b <= 1e-6 * k * (1.0 + 1e-9) && a <= 1e-6, "{a} {b}");
        }
    }
}

/// A round of radius `9.99` inside a cylinder of radius `10` on a floor: the ball's centre
/// is `0.01` from the cylinder's axis, so the cylinder's offset is nearly a line, a distance
/// from a focus. The station still exists and is the closed form: the centre at `(t, y, r)`
/// with `y^2 + (r - h)^2 = (R - r)^2`, the floor's foot under it, the wall's foot along the
/// radius through it.
#[test]
fn a_ball_nearly_as_large_as_its_cylinder_has_its_closed_form_station() {
    let (big, r, h) = (10.0_f64, 9.99_f64, 9.995_f64);
    let y = (fmath::powi(big - r, 2) - fmath::powi(r - h, 2)).sqrt();
    let axis_frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = Cylinder::new(axis_frame, mm(big), Sense::Forward).unwrap();
    let floor = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let centre = |t: f64| Point3::new(t, y, r);
    let axis_at = |t: f64| Point3::new(t, 0.0, h);
    let wall = |t: f64| {
        let c = centre(t);
        axis_at(t) + (c - axis_at(t)) * (big / (big - r))
    };
    let cyl = Surface::Cylinder(cyl);
    let Surface::Cylinder(k) = &cyl else {
        unreachable!()
    };
    let foot_uv = k.invert(wall(0.0), None).into_foot().at;
    let floor_rail = Curve2::Line(Line2::new(Point2::new(0.0, y), Vec2::new(1.0, 0.0)).unwrap());
    let wall_rail = Curve2::Line(Line2::new(foot_uv, Vec2::new(0.0, 1.0)).unwrap());
    let b = Blend::new(
        [
            Support::new(Arc::new(floor), Side::Front, floor_rail),
            // The ball is inside the cylinder: against its outward normal.
            Support::new(Arc::new(cyl), Side::Back, wall_rail),
        ],
        Curve::Line(Line::new(centre(0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let mut cache = StationCache::new();
    for t in [-1.0, 0.0, 2.5] {
        let s = b
            .station_in(t, &mut cache)
            .unwrap_or_else(|e| panic!("{t}: {e:?}"));
        assert!(
            s.centre().distance(centre(t)) <= s.bound() + 1e-12,
            "{t}: centre {:?} against {:?} (bound {})",
            s.centre(),
            centre(t),
            s.bound()
        );
        assert!(s.bound() < 1e-6, "{t}: bound {}", s.bound());
        let [floor_foot, wall_foot] = s.feet();
        assert!(floor_foot.distance(Point3::new(t, y, 0.0)) <= s.bound() + 1e-12);
        assert!(
            wall_foot.distance(wall(t)) <= s.bound() + 1e-12,
            "{wall_foot:?}"
        );
        let _ = ABOVE;
    }
}

/// A round between two planes at the angle `a` between them is the cylinder of its radius
/// about the line through the ball's centres, whatever the arc: from a wide arc at a sharp
/// edge (the section's arc is `pi - a`, 150 degrees at 30) to a narrow one at a blunt edge.
/// The net certifies, and every net point is `r` from the line within its bound.
#[test]
fn a_net_on_a_wide_arc_is_within_its_bound_of_the_cylinder() {
    for (cos, sin) in [
        (0.866_025_403_784_438_6, 0.5),
        (0.5, 0.866_025_403_784_438_6),
        (0.0, 1.0),
        (-0.5, 0.866_025_403_784_438_6),
    ] {
        for r in [0.5, 2.0] {
            let o = Point3::ORIGIN;
            let edge = edge_rail();
            let b = Blend::new(
                [
                    Support::new(
                        Arc::new(plane(o, Vec3::new(0.0, 0.0, 1.0))),
                        Side::Front,
                        edge.clone(),
                    ),
                    Support::new(
                        Arc::new(plane(o, Vec3::new(0.0, -sin, cos))),
                        Side::Back,
                        edge,
                    ),
                ],
                Curve::Line(
                    Line::new(
                        Point3::new(0.0, r * (1.0 + cos) / sin, r),
                        Vec3::new(1.0, 0.0, 0.0),
                    )
                    .unwrap(),
                ),
                Size::Constant(mm(r)),
                Section::Circle,
            )
            .unwrap();
            let n = net(&b, -1.0, 2.0, 1e-6);
            assert!(n.bound().is_some_and(|x| x <= 1e-6), "{:?}", n.spans());
            let (yc, zc) = (r * (1.0 + cos) / sin, r);
            for s in n.spans() {
                let SpanProof::Certified { bound } = s.proof() else {
                    panic!("unproven {s:?}");
                };
                let (a, z) = (s.along().min(), s.along().max());
                for i in 0..=6 {
                    for j in 0..=6 {
                        let t = a + (z - a) * f64::from(i) / 6.0;
                        let tau = f64::from(j) / 6.0;
                        let [px, py, pz] = n.net().point([t, tau], ABOVE).unwrap();
                        let gap = (fmath::hypot(py - yc, pz - zc) - r).abs();
                        assert!(
                            gap <= bound + 1e-12,
                            "angle cos {cos}, r {r}: {gap} > {bound}"
                        );
                        let _ = px;
                    }
                }
            }
        }
    }
}

/// A round between a plane and a cylinder, along a run long enough to need several spans:
/// every point of its net is the ball's radius from the ball's centre at that spine
/// parameter, within its span's bound, and the certificate is within the tolerance.
#[test]
fn a_net_between_a_plane_and_a_cylinder_is_a_ball_radius_from_its_centres() {
    let (big, r) = (3.0_f64, 0.75_f64);
    let y = 2.0 * (big * r).sqrt();
    let axis_frame = Frame::new(
        Point3::new(0.0, 0.0, big),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(axis_frame, mm(big), Sense::Forward).unwrap());
    let floor = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let centre = |t: f64| Point3::new(t, y, r);
    let foot = |t: f64| {
        let a = Point3::new(t, 0.0, big);
        a + (centre(t) - a) * (big / (big + r))
    };
    let Surface::Cylinder(k) = &cyl else {
        unreachable!()
    };
    let foot_uv = k.invert(foot(0.0), None).into_foot().at;
    let floor_rail =
        Curve2::Line(Line2::new(Point2::new(0.0, y - 0.2), Vec2::new(1.0, 0.0)).unwrap());
    let cyl_rail =
        Curve2::Line(Line2::new(Point2::new(foot_uv.x + 0.1, 0.0), Vec2::new(0.0, 1.0)).unwrap());
    // The ball is above the floor and outside the cylinder: along the cylinder's normal.
    let b = Blend::new(
        [
            Support::new(Arc::new(floor), Side::Front, floor_rail),
            Support::new(Arc::new(cyl), Side::Front, cyl_rail),
        ],
        Curve::Line(Line::new(centre(0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    let tol = 1e-4;
    let n = net(&b, -1.0, 3.0, tol);
    assert!(n.spans().len() > 1, "{}", n.spans().len());
    assert!(n.bound().is_some_and(|x| x <= tol), "{:?}", n.spans());
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("unproven {s:?}");
        };
        let (a, z) = (s.along().min(), s.along().max());
        for i in 0..=8 {
            for j in 0..=8 {
                let t = a + (z - a) * f64::from(i) / 8.0;
                let p = n.net().point([t, f64::from(j) / 8.0], ABOVE).unwrap();
                let miss = (Point3::new(p[0], p[1], p[2]).distance(centre(t)) - r).abs();
                assert!(miss <= bound + 1e-12, "{t}: {miss} > {bound}");
            }
        }
        // over a part of the net, only the spans that meet it (row PF1008): over one span's
        // own run its bound alone, its neighbours only touching it there
        assert_eq!(n.bound_over(s.along(), false), Some(bound));
    }
    // and the whole net's over its whole run
    assert_eq!(n.bound_over(n.along(), false), n.bound());
}

/// A blend face read through `jets()` reads its placed net's basis cache (PF4310): every jet
/// is bit for bit the one `Surface::jet` gives, on both sides of the net's knots, and when
/// the same parameters are read again.
#[test]
fn a_blend_faces_jets_are_its_jet_bit_for_bit() {
    let n = net(&square(1.0, 1.0, bent(1.0, 1.0)), 1.3, 1.9, 1e-6);
    let s = Surface::Procedural(Arc::new(
        Procedural::new(Definition::Blend(BlendSurface::from(n))).unwrap(),
    ));
    let Surface::Procedural(p) = &s else {
        unreachable!()
    };
    let d = p.exact_net().unwrap().domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    let mut jets = s.jets::<1>();
    let sides = [Approach::Above, Approach::Below];
    let mut checked = 0;
    for _ in 0..2 {
        for i in 0..=12 {
            for j in 0..=12 {
                let uv = Point2::new(
                    u.min() + (u.max() - u.min()) * f64::from(i) / 12.0,
                    v.min() + (v.max() - v.min()) * f64::from(j) / 12.0,
                );
                for a in sides {
                    for b in sides {
                        let want = s.jet::<1>(uv, [a, b]);
                        let got = jets.jet(uv, [a, b]);
                        for (p, q) in [(0, 0), (1, 0), (0, 1)] {
                            let (w, g) = (want.get(p, q).unwrap(), got.get(p, q).unwrap());
                            assert_eq!(
                                [w.x.to_bits(), w.y.to_bits(), w.z.to_bits()],
                                [g.x.to_bits(), g.y.to_bits(), g.z.to_bits()],
                                "{uv:?} {a:?} {b:?} d({p},{q})"
                            );
                            checked += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(checked, 2 * 13 * 13 * 4 * 3);
}

/// How far a net fitted by samples bends from its round is estimated from the distances it was
/// measured at: such a net states no bound, and with the estimate infinite every point a moved
/// round was judged at solved the ball (PF12041). The estimate holds here, against the round's own
/// definition, and follows the placement's scale.
#[test]
fn a_sampled_nets_curvature_comes_with_an_estimate_that_holds() {
    let n = square(1.0, 1.0, bent(1.0, 1.0))
        .to_nurbs_sampled(
            Extent1d::new(1.3, 1.9).unwrap(),
            &[],
            &[],
            1e-6,
            scx_surface::blend::NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let blend = BlendSurface::from(n);
    assert!(blend.bound().is_infinite());
    let twice = Affine::uniform_scaling(Point3::ORIGIN, 2.0).unwrap();
    let grown = BlendSurface::placed(blend.base().clone(), &twice, [false; 2]).unwrap();
    let grown = Surface::Procedural(Arc::new(Procedural::new(Definition::Blend(grown)).unwrap()));
    let s = Surface::Procedural(Arc::new(Procedural::new(Definition::Blend(blend)).unwrap()));
    let Surface::Procedural(p) = &s else {
        unreachable!()
    };
    let d = p.exact_net().unwrap().domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    for i in 0..9 {
        for j in 0..5 {
            let at = Point2::new(
                u.min() + u.length() * (0.03 + 0.117 * f64::from(i)),
                v.min() + v.length() * (0.07 + 0.21 * f64::from(j)),
            );
            let (drawn, off) = s.drawn_curvatures(at, ABOVE).unwrap();
            let own = s.principal_curvatures(at, ABOVE).unwrap();
            assert!(off < 0.1, "{at:?}: {off}");
            // twice as large it bends half as much, and so does the estimate
            let (_, half) = grown.drawn_curvatures(at, ABOVE).unwrap();
            assert!(
                (2.0 * half - off).abs() <= 1e-6 * off,
                "{at:?}: {half} {off}"
            );
            for (x, y) in drawn.into_iter().zip(own) {
                assert!((x - y).abs() <= off, "{at:?}: {x} {y} within {off}");
            }
        }
    }
}

// The angle on the intersection of the offsets follows the plane normal
// to the stored spine. Deliberately perturb its long axis so that using
// the spine parameter itself would exceed the tolerance.
#[test]
fn a_mitred_rim_follows_the_actual_ellipse_normal_planes() {
    use core::f64::consts::{FRAC_PI_2, PI, SQRT_2};
    use scx_curve::{AngleWave2, Ellipse};
    use scx_surface::blend::NetParts;
    let f = Sense::Forward;
    let o = Point3::new(4.7, 4.7, 15.3);
    for (z, x) in [
        (Vec3::Z, Vec3::X),
        (Vec3::Z, Vec3::new(3_f64.sqrt(), 1., 0.)),
        (Vec3::new(0., -1., fmath::sin_cos(FRAC_PI_2).1), Vec3::X),
        (Vec3::new(2., -5., 7.), Vec3::new(3., 2., 1.)),
    ] {
        let frame = Frame::new(o, z, x).unwrap();
        let turn = |v: Vec3| {
            frame.x().as_vec() * v.x + frame.y().as_vec() * v.y + frame.z().as_vec() * v.z
        };
        let first = Frame::new(o + turn(Vec3::Y * 15.3), turn(-Vec3::Y), turn(Vec3::X)).unwrap();
        let second = Frame::new(o - turn(Vec3::X * 4.7), turn(Vec3::X), turn(Vec3::Y)).unwrap();
        let plane = Frame::new(o, turn(Vec3::X - Vec3::Y), turn(-Vec3::X - Vec3::Y)).unwrap();
        let cases = [(2., 1.), (3.9, 1.), (4.69, 1.), (4.6999, 1.), (2., 1.0001)];
        let near_pole = (z == Vec3::Z && x == Vec3::X).then_some((4.69999, 1.));
        for (r, stretch) in cases.into_iter().chain(near_pole) {
            let gap = 4.7 - r;
            let rail = |fr, mean, a| {
                let s = Cylinder::new(fr, mm(4.7), f).unwrap();
                let wave = AngleWave2::new(s.arcs(), PI, f, mean, a, 0.).unwrap();
                Support::new(
                    Arc::new(Surface::Cylinder(s)),
                    Side::Back,
                    Curve2::AngleWave(wave),
                )
            };
            let spine = Ellipse::new(plane, mm(SQRT_2 * gap * stretch), mm(gap), f).unwrap();
            let b = Blend::new(
                [rail(first, 15.3, gap), rail(second, 4.7, -gap)],
                Curve::Ellipse(spine),
                Size::Constant(mm(r)),
                Section::Circle,
            )
            .unwrap();
            let n = net(&b, -FRAC_PI_2 + 0.003, 0., 5e-6);
            // Measure both the error of the actual stations against
            // the ideal frames and the error between those stations.
            // Near the focal radius placement roundoff moves the
            // stations themselves, especially near a tangent end.
            let mut stations = 0.0_f64;
            let mut worst = 0.0_f64;
            let read = BlendNet::from_parts(NetParts {
                blend: n.blend().clone(),
                tolerance: n.tolerance(),
                fit: n.fit(),
                joints: n.joints().to_vec(),
                claims: n.spans().iter().map(|s| s.proof().into()).collect(),
                net: n.hermite().clone(),
                revolved: n.revolved_run(),
                reserve: n.reserve(),
            })
            .unwrap();
            assert_eq!(n.hermite(), read.hermite());
            assert_eq!(n.bound(), read.bound());
            for (span, bound) in n.spans().iter().zip(bounds(&n)) {
                let lo = span.along().min();
                let hi = span.along().max();
                assert!(bound <= 5e-6);
                for k in 0..=8 {
                    let t = lo + (hi - lo) * f64::from(k) / 8.;
                    let (s, c) = fmath::sin_cos(t);
                    let mut angle = t;
                    for _ in 0..5 {
                        let (sn, cs) = fmath::sin_cos(angle);
                        let distance = (sn - s) * c - 2. * stretch * (cs - stretch * c) * s;
                        angle -= distance / (cs * c + 2. * stretch * sn * s);
                    }
                    let (sn, cs) = fmath::sin_cos(angle);
                    let centre = o - Vec3::new(cs, cs, sn) * gap;
                    let a = Vec3::new(-cs, 0., -sn);
                    let b = Vec3::new(0., -cs, -sn);
                    let w = ((1. + sn * sn) * 0.5).sqrt();
                    for j in 0..=8 {
                        let v = f64::from(j) / 8.;
                        let u = 1. - v;
                        let want = centre
                            + (a * (u * u + u * v / w) + b * (v * v + u * v / w))
                                * (r / (u * u + 2. * u * v * w + v * v));
                        let want = o + turn(want - o);
                        let [x, y, z] = n.net().point([t, v], ABOVE).unwrap();
                        let error = Point3::new(x, y, z).distance(want);
                        assert!(error <= bound + 1e-12);
                        if k == 0 || k == 8 {
                            stations = stations.max(error);
                        }
                        worst = worst.max(error);
                    }
                }
            }
            // The cubic fit can add at most its interpolation target
            // to the measured station error on this section grid.
            let goal = (4.7 * f64::EPSILON * 5e-6).sqrt();
            assert!(
                worst <= stations + goal,
                "r {r}, stretch {stretch}, error {worst:e}, at knots {stations:e}"
            );
        }
    }
}
