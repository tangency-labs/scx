// Written for solidcorex. Apache-2.0.
//! Truth tests for the curve kinds (TP-curve-a2, research 81 §15; 83 §5): each kind's points lie
//! on its analytic locus, its derivatives obey the kind's identities, curvature is the closed
//! form, every point inverts to its own parameter, a projection along a plane's normal gives
//! the closed-form shadow ellipse, and an enclosure of a huge-scale line holds the exact
//! product. No number is read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Inversion, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::{Affine, PI, TWO_PI};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

/// A frame turned and moved off the world frame.
fn frames() -> Vec<Frame> {
    vec![
        Frame::WORLD,
        Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(1.0, 2.0, -0.5),
            Vec3::new(0.0, 1.0, 1.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(-40.0, 7.5, 0.25),
            Vec3::new(-0.3, 0.1, 1.0),
            Vec3::X,
        )
        .unwrap(),
    ]
}

const SENSES: [Sense; 2] = [Sense::Forward, Sense::Reversed];

/// The point's coordinates in the frame's x and y (y turned by the sense) and z.
fn local(f: &Frame, sense: Sense, p: Point3) -> (f64, f64, f64) {
    let d = p - f.origin();
    (
        d.dot(f.x().as_vec()),
        d.dot(f.y().as_vec()) * sense.sign(),
        d.dot(f.z().as_vec()),
    )
}

fn close(a: f64, b: f64, scale: f64) -> bool {
    (a - b).abs() <= 64.0 * f64::EPSILON * scale.max(1.0)
}

/// Every point of a circle, ellipse, parabola and hyperbola satisfies the kind's implicit
/// equation in its own frame, whatever the frame and the sense, and lies in the frame's plane.
#[test]
fn points_lie_on_each_kinds_implicit_locus() {
    let ts = [-2.5, -1.0, -0.3, 0.0, 0.4, 1.0, 2.0, 3.5, 6.0];
    for f in frames() {
        for s in SENSES {
            let (a, b, focal) = (3.0, 1.25, 0.75);
            let circle = Circle::new(f, Length::from_mm(a), s).unwrap();
            let ellipse = Ellipse::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
            let parabola = Parabola::new(f, Length::from_mm(focal), s).unwrap();
            let hyperbola = Hyperbola::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
            for t in ts {
                let (x, y, z) = local(&f, s, circle.point(t));
                assert!(close(x * x + y * y, a * a, a * a) && z.abs() < 1e-14, "{t}");
                let (x, y, z) = local(&f, s, ellipse.point(t));
                let e = (x / a).powi(2) + (y / b).powi(2);
                assert!(close(e, 1.0, 1.0) && z.abs() < 1e-14, "{t} {e}");
                // The parabola's vertex form is y^2 = 4 F x.
                let (x, y, z) = local(&f, s, parabola.point(t));
                assert!(
                    close(y * y, 4.0 * focal * x, y * y + x.abs()) && z.abs() < 1e-13,
                    "{t}"
                );
                // The hyperbola's right branch: (x/a)^2 - (y/b)^2 = 1 with x > 0.
                let (x, y, z) = local(&f, s, hyperbola.point(t));
                let h = (x / a).powi(2) - (y / b).powi(2);
                assert!(x > 0.0 && close(h, 1.0, (x / a).powi(2)) && z.abs() < 1e-13);
            }
        }
    }
}

/// The derivative identities. A circle or ellipse: `p'' = -(p - c)` (the point and the second
/// derivative are opposite about the centre) and the third derivative is `-p'`. A hyperbola:
/// `p'' = p - c`. A parabola: `p'' = 2 F x` is constant and `p''' = 0`. A line: `p'' = 0`.
#[test]
fn derivative_identities_of_each_kind() {
    for f in frames() {
        for s in SENSES {
            let (a, b, focal) = (2.0, 0.8, 1.5);
            let circle = Circle::new(f, Length::from_mm(a), s).unwrap();
            let ellipse = Ellipse::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
            let parabola = Parabola::new(f, Length::from_mm(focal), s).unwrap();
            let hyperbola = Hyperbola::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
            for t in [-1.7, -0.2, 0.0, 0.9, 2.4] {
                let near = |u: Vec3, v: Vec3| (u - v).length() <= 1e-13 * (1.0 + u.length());
                let o = f.origin();
                let j = circle.jet::<3>(t, Approach::Above);
                assert!(near(j.d[1], -(j.point - o)) && near(j.d[2], -j.d[0]));
                let j = ellipse.jet::<3>(t, Approach::Above);
                assert!(near(j.d[1], -(j.point - o)) && near(j.d[2], -j.d[0]));
                let j = hyperbola.jet::<3>(t, Approach::Above);
                assert!(near(j.d[1], j.point - o) && near(j.d[2], j.d[0]));
                let j = parabola.jet::<3>(t, Approach::Above);
                assert!(near(j.d[1], f.x().as_vec() * (2.0 * focal)) && j.d[2] == Vec3::ZERO);
            }
        }
    }
    let line = Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.5, -1.0, 2.0)).unwrap();
    let j = line.jet::<3>(7.0, Approach::Above);
    assert_eq!(
        (j.d[0], j.d[1], j.d[2]),
        (Vec3::new(0.5, -1.0, 2.0), Vec3::ZERO, Vec3::ZERO)
    );
}

/// Curvature `|p' x p''| / |p'|^3` against each kind's closed form: a circle `1/r`; an ellipse
/// `ab / (a^2 sin^2 t + b^2 cos^2 t)^(3/2)` (so `a/b^2` at the end of the major axis and `b/a^2`
/// at the minor's); a parabola `1 / (2 F (1 + t^2)^(3/2))` (so `1/(2F)` at the vertex); a hyperbola
/// `ab / (a^2 sinh^2 t + b^2 cosh^2 t)^(3/2)` (so `a/b^2` at the vertex); a line 0.
#[test]
fn curvature_is_the_closed_form() {
    let kappa =
        |j: &scx_num::jet::CurveJet<2>| j.d[0].cross(j.d[1]).length() / j.d[0].length().powi(3);
    for f in frames() {
        for s in SENSES {
            let (a, b, focal) = (2.5, 0.9, 1.25);
            let circle = Circle::new(f, Length::from_mm(a), s).unwrap();
            let ellipse = Ellipse::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
            let parabola = Parabola::new(f, Length::from_mm(focal), s).unwrap();
            let hyperbola = Hyperbola::new(f, Length::from_mm(a), Length::from_mm(b), s).unwrap();
            for t in [-2.0, -0.7, 0.0, 0.5, 1.3, 3.0] {
                let want = 1.0 / a;
                assert!(close(
                    kappa(&circle.jet::<2>(t, Approach::Above)),
                    want,
                    want
                ));
                let (st, ct) = t.sin_cos();
                let want = a * b / (a * a * st * st + b * b * ct * ct).powf(1.5);
                assert!(close(
                    kappa(&ellipse.jet::<2>(t, Approach::Above)),
                    want,
                    want
                ));
                let want = 1.0 / (2.0 * focal * (1.0 + t * t).powf(1.5));
                assert!(close(
                    kappa(&parabola.jet::<2>(t, Approach::Above)),
                    want,
                    want
                ));
                let want = a * b / (a * a * t.sinh().powi(2) + b * b * t.cosh().powi(2)).powf(1.5);
                assert!(close(
                    kappa(&hyperbola.jet::<2>(t, Approach::Above)),
                    want,
                    want
                ));
            }
            assert!(close(
                kappa(&ellipse.jet::<2>(0.0, Approach::Above)),
                a / (b * b),
                1.0
            ));
            assert!(close(
                kappa(&ellipse.jet::<2>(0.5 * PI, Approach::Above)),
                b / (a * a),
                1.0
            ));
            assert!(close(
                kappa(&hyperbola.jet::<2>(0.0, Approach::Above)),
                a / (b * b),
                1.0
            ));
        }
    }
    let line = Line::new(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0)).unwrap();
    assert_eq!(kappa(&line.jet::<2>(0.3, Approach::Above)), 0.0);
}

/// A point of each curve inverts to its own parameter inside its domain, and a point of the
/// curve outside the domain inverts to its parameter and is reported outside, not moved to the
/// domain's end. A circle's, ellipse's and line's parameter is read to the period for a point on
/// the seam, and a point a hair below the whole turn (`atan2 = -1e-20`) is the angle 0 or `2 pi`.
#[test]
fn every_point_inverts_to_its_parameter_and_is_classified_by_the_domain() {
    for f in frames() {
        for s in SENSES {
            let circle = Circle::new(f, Length::from_mm(2.0), s).unwrap();
            let ellipse = Ellipse::new(f, Length::from_mm(3.0), Length::from_mm(1.0), s).unwrap();
            let parabola = Parabola::new(f, Length::from_mm(0.6), s).unwrap();
            let hyperbola =
                Hyperbola::new(f, Length::from_mm(2.0), Length::from_mm(1.5), s).unwrap();
            let dom = Extent1d::new(-0.5, 1.5).unwrap();
            let curves = [
                Curve::Circle(circle),
                Curve::Ellipse(ellipse),
                Curve::Parabola(parabola),
                Curve::Hyperbola(hyperbola),
            ];
            for c in &curves {
                // The domain's own ends are read from `at` against the domain with no slack, so a
                // foot a rounding past the end is Outside (a hyperbola at 1.5 is one ulp past it):
                // the ends are asserted for the parameter only.
                for t in [-0.5, -0.1, 0.0, 0.7, 1.5] {
                    let i = c.invert(c.point(t), Some(&dom)).unwrap();
                    if t.abs() < 1.0 {
                        assert!(matches!(i, Inversion::Inside(_)) || t == -0.5, "{c:?} {t}");
                    }
                    let foot = i.foot();
                    let period = match c {
                        Curve::Circle(_) | Curve::Ellipse(_) => TWO_PI,
                        _ => 0.0,
                    };
                    // A periodic kind reads its parameter to the period (a domain end that
                    // rounds a hair outside is read a turn on).
                    let off = foot.at - t;
                    let off = if period > 0.0 {
                        off - period * (off / period).round()
                    } else {
                        off
                    };
                    assert!(
                        off.abs() <= 1e-8 && foot.distance <= 1e-11,
                        "{c:?} {t}: {foot:?}"
                    );
                }
                for t in [-0.9, 1.9] {
                    let i = c.invert(c.point(t), Some(&dom)).unwrap();
                    assert!(matches!(i, Inversion::Outside(_)), "{c:?} {t}");
                    // A periodic kind reads its parameter to the period.
                    let period = match c {
                        Curve::Circle(_) | Curve::Ellipse(_) => TWO_PI,
                        _ => 0.0,
                    };
                    let off = i.foot().at - t;
                    let off = if period > 0.0 {
                        off - period * (off / period).round()
                    } else {
                        off
                    };
                    assert!(off.abs() <= 1e-9, "{c:?} {t}: {}", i.foot().at);
                }
            }
            let line = Line::new(f.origin(), f.x().as_vec() * 2.0).unwrap();
            for t in [-0.5, 0.3, 1.5] {
                let i = line.invert(line.point(t), Some(&dom));
                assert!(matches!(i, Inversion::Inside(_)) || t != 0.3);
                assert!((i.foot().at - t).abs() <= 1e-13);
            }
            assert!(matches!(
                line.invert(line.point(1.9), Some(&dom)),
                Inversion::Outside(_)
            ));
        }
    }
    // The seam: a point a hair below the x axis is the angle `2 pi - 1e-20`, which is 0 or `2 pi`
    // on the circle's own parameter, never a value outside one turn of it.
    let c = Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let foot = *c.invert(Point3::new(1.0, -1e-20, 0.0), None).foot();
    let a = foot.at.rem_euclid(TWO_PI);
    assert!(a < 1e-12 || TWO_PI - a < 1e-12, "{}", foot.at);
    assert!(
        foot.at >= -1e-12 && foot.at <= TWO_PI + 1e-12,
        "{}",
        foot.at
    );
    assert!(foot.point.distance(Point3::new(1.0, 0.0, 0.0)) < 1e-12);
}

/// A circle closes after one turn: the point at `t + 2 pi` is the point at `t`, to the rounding
/// of the angle's own size, and every point of a full-turn arc from any start is the same circle.
#[test]
fn a_full_turn_closes() {
    for f in frames() {
        let c = Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap();
        for t0 in [0.0, 1.0, -3.0, 40.0] {
            let (p, q) = (c.point(t0), c.point(t0 + TWO_PI));
            assert!(
                p.distance(q) <= 64.0 * f64::EPSILON * (2.0 + t0.abs()),
                "{t0}"
            );
            // The half turn is the point across the centre.
            let m = c.point(t0 + PI);
            let mid = Point3::new(0.5 * (p.x + m.x), 0.5 * (p.y + m.y), 0.5 * (p.z + m.z));
            assert!(
                mid.distance(f.origin()) <= 64.0 * f64::EPSILON * (2.0 + t0.abs()),
                "{t0}"
            );
        }
    }
}

/// An enclosure of a line over a short parameter span at a huge scale holds both ends' exact
/// positions and is tight: the line `x = 1e12 t` over `[0, 2^-54]` holds `0` and `1e12 * 2^-54`
/// (both exact in binary), and is not wider than a few ulps of its size.
#[test]
fn a_huge_scale_line_enclosure_holds_the_exact_ends_and_is_tight() {
    let t = 2f64.powi(-54);
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1e12, 0.0, 0.0)).unwrap());
    let p = line.enclose_over(0.0, t);
    let exact_hi = 1e12 * t;
    assert!(
        p.x.lo <= 0.0 && p.x.hi >= exact_hi,
        "{:?} against {exact_hi}",
        p.x
    );
    assert!(
        p.x.hi - exact_hi <= 4.0 * f64::EPSILON * exact_hi,
        "{:?}",
        p.x
    );
    assert!(p.x.lo.abs() <= 4.0 * f64::EPSILON * exact_hi, "{:?}", p.x);
    assert!(
        p.y.lo <= 0.0 && p.y.hi >= 0.0 && p.y.hi - p.y.lo <= 1e-12,
        "{:?}",
        p.y
    );
    // An origin far from zero: the enclosure holds the exact sum.
    let far = Curve::Line(Line::new(Point3::new(1e9, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)).unwrap());
    for (a, b) in [(0.0, 0.5), (-2.0, 2.0)] {
        let p = far.enclose_over(a, b);
        assert!(
            p.x.lo <= 1e9 + 3.0 * a && p.x.hi >= 1e9 + 3.0 * b,
            "{:?}",
            p.x
        );
    }
}

/// The ellipse a plane cuts from a cylinder, scaled square to the cylinder's axis, stays on that
/// plane's image: its axes stay square, so each point keeps its parameter (a shift of exactly 0),
/// whichever way the plane leans. With the shorter axis turned by 1e-12 in the plane they aren't square,
/// and the image is turned: its shift is that of the closed form, `atan2(2 U.V, |U|^2 - |V|^2) / 2`.
#[test]
fn an_ellipse_scaled_about_its_cylinders_axis_keeps_its_parameter() {
    let r = 30.0;
    for factor in [29.0 / 30.0, 31.0 / 30.0, 0.5, 3.0] {
        let scale = Affine::from_axes(Vec3::X * factor, Vec3::Y * factor, Vec3::Z, Point3::ORIGIN);
        for slope in [0.001_f64, 0.1, 0.5, 1.0, 3.0] {
            for k in 0..72 {
                let (sn, cs) = (f64::from(k) * PI / 36.0).sin_cos();
                // The plane rises by `slope` towards (cs, sn): the long axis runs that way.
                let (long, across) = (Vec3::new(cs, sn, slope), Vec3::new(-sn, cs, 0.0));
                let frame = Frame::new(Point3::new(0.0, 0.0, 20.0), long.cross(across), long);
                let (a, b) = (Length::from_mm(r * long.length()), Length::from_mm(r));
                for sense in SENSES {
                    let e = Ellipse::new(frame.unwrap(), a, b, sense).unwrap();
                    let (image, shift) = e.transformed(&scale).unwrap();
                    assert_eq!(shift.by(), 0.0, "{factor} {slope} {k} {sense:?}");
                    for t in [-1.0, 0.0, 0.8, 2.0, 5.0] {
                        let want = scale.apply(Curve::Ellipse(e).point(t));
                        let off = Curve::Ellipse(image).point(t).distance(want);
                        assert!(
                            off <= 1e-14 * a.mm() * factor.max(1.0),
                            "{factor} {slope} {k}: {off}"
                        );
                    }
                }
            }
        }
    }
    // x to (1, 0, 0), y to (tilt, 1, 0): U = 4 (1, 0), V = 1.5 (tilt, 1).
    for tilt in [1e-12, 1e-6, 0.3] {
        let shear = Affine::from_axes(Vec3::X, Vec3::new(tilt, 1.0, 0.0), Vec3::Z, Point3::ORIGIN);
        let (a, b) = (Length::from_mm(4.0), Length::from_mm(1.5));
        let e = Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap();
        let (_, shift) = e.transformed(&shear).unwrap();
        let (across, apart) = (4.0 * 1.5 * tilt, 16.0 - 2.25 * (1.0 + tilt * tilt));
        let want = -0.5 * (2.0 * across).atan2(apart);
        assert!(
            (shift.by() - want).abs() <= 1e-14 * want.abs(),
            "{tilt}: {} {want}",
            shift.by()
        );
    }
}

/// What the limit on `U.V` leaves out moves no point by more than the limit: axes that lean by up to 15
/// roundings keep the parameter, those that lean by 17 or more are turned, and either way each point
/// stands within 20 roundings of the ellipse's size of where the map puts it. That holds as the image
/// comes near a circle, where the turn of the principal axes left out is up to an eighth of a turn.
#[test]
fn axes_a_rounding_off_square_keep_each_point_however_round_the_image() {
    for size in [1e-2, 1.0, 1e5] {
        for apart in [0.0, 1e-15, 1e-12, 1e-6, 0.5, 0.999] {
            // x is doubled, so the half axes of the image are 2 a and b.
            let (a, b) = (0.5 * size * (1.0 - apart), size);
            let sizes = (Length::from_mm(a), Length::from_mm(b));
            for lean in [0.0, 1.0, 8.0, 15.0, 17.0, 64.0, 1e6] {
                let y = Vec3::new(lean * f64::EPSILON, 1.0, 0.0);
                let map = Affine::from_axes(Vec3::X * 2.0, y, Vec3::Z, Point3::ORIGIN);
                for sense in SENSES {
                    let e = Ellipse::new(Frame::WORLD, sizes.0, sizes.1, sense).unwrap();
                    let (image, shift) = e.transformed(&map).unwrap();
                    assert_eq!(shift.by() == 0.0, lean < 16.0, "{size} {apart} {lean}");
                    for k in 0..24 {
                        let t = f64::from(k) * PI / 12.0;
                        let want = map.apply(Curve::Ellipse(e).point(t));
                        let off = Curve::Ellipse(image).point(shift.apply(t)).distance(want);
                        assert!(
                            off <= 20.0 * f64::EPSILON * size,
                            "{size} {apart} {lean} at {t}: {off}"
                        );
                    }
                }
            }
        }
    }
}

/// The shadow of a tilted circle or ellipse on its own plane's projection along z. A circle of
/// radius `r` turned by `theta` about the x axis projects to an ellipse of semi-axes `r` along x and
/// `r cos theta` along y, a shadow of area `pi r^2 |cos theta|`; each point of the image is the
/// shadow of the point at the same parameter (shifted by the image's `ParamShift`); and an edge-on
/// circle (`theta = pi/2`) has no shadow ellipse.
#[test]
fn the_shadow_of_a_tilted_circle_is_the_closed_form_ellipse() {
    let shadow = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::ZERO, Point3::ORIGIN);
    for theta in [0.2, 0.5, 1.0, 1.4, -0.9] {
        for s in SENSES {
            let r = 2.0;
            let tilt = Affine::rotation(Point3::ORIGIN, Vec3::X, theta).unwrap();
            let (tilted, _) =
                Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), s).unwrap())
                    .transformed(&tilt)
                    .unwrap();
            let (image, shift) = tilted.transformed(&shadow).unwrap();
            let (a, b) = match &image {
                Curve::Ellipse(e) => (e.semi_x().mm(), e.semi_y().mm()),
                Curve::Circle(c) => (c.radius().mm(), c.radius().mm()),
                other => panic!("{other:?}"),
            };
            let (big, small) = (a.max(b), a.min(b));
            assert!(close(big, r, r), "{theta}: {big}");
            assert!(close(small, r * theta.cos().abs(), r), "{theta}: {small}");
            assert!(close(a * b, r * r * theta.cos().abs(), r * r));
            for t in [-1.0, 0.0, 0.8, 2.0, 5.0] {
                let want = shadow.apply(tilted.point(t));
                let got = image.point(shift.apply(t));
                assert!(got.distance(want) <= 1e-13 * r, "{theta} {t}");
            }
        }
    }
    // An ellipse of semi-axes 4 and 1.5 turned about its major axis: the axes stay square in
    // the shadow, so its semi-axes are 4 and 1.5 |cos theta| (perpendicular projected axes).
    for theta in [0.3, 1.047_197_551_196_597_7, 1.5] {
        let tilt = Affine::rotation(Point3::ORIGIN, Vec3::X, theta).unwrap();
        let e = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(4.0),
                Length::from_mm(1.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let (tilted, _) = e.transformed(&tilt).unwrap();
        let (image, shift) = tilted.transformed(&shadow).unwrap();
        let Curve::Ellipse(k) = &image else {
            panic!("{image:?}")
        };
        let (a, b) = (k.semi_x().mm(), k.semi_y().mm());
        assert!(
            close(a.max(b), 4.0, 4.0) && close(a.min(b), 1.5 * theta.cos(), 4.0),
            "{theta}"
        );
        for t in [-1.0, 0.3, 2.2] {
            assert!(
                image
                    .point(shift.apply(t))
                    .distance(shadow.apply(tilted.point(t)))
                    <= 1e-13
            );
        }
    }
    // A circle turned about an oblique axis: the shadow's semi-axes are r and r |n_z|, with n the
    // circle's normal turned, whichever way it is turned.
    for (axis, theta) in [
        (Vec3::new(1.0, 2.0, 0.5), 0.7),
        (Vec3::new(-0.3, 1.0, 1.0), 2.1),
        (Vec3::new(0.0, 1.0, 0.0), -0.4),
    ] {
        let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, theta).unwrap();
        let n = turn.apply_vec(Vec3::Z).normalized().unwrap();
        let c =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap());
        let (turned, _) = c.transformed(&turn).unwrap();
        let (image, _) = turned.transformed(&shadow).unwrap();
        let (a, b) = match &image {
            Curve::Ellipse(e) => (e.semi_x().mm(), e.semi_y().mm()),
            Curve::Circle(c) => (c.radius().mm(), c.radius().mm()),
            other => panic!("{other:?}"),
        };
        assert!(
            close(a.max(b), 3.0, 3.0) && close(a.min(b), 3.0 * n.z.abs(), 3.0),
            "{axis:?}"
        );
    }
    let edge_on = Affine::rotation(Point3::ORIGIN, Vec3::X, PI / 2.0).unwrap();
    let (c, _) =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
            .transformed(&edge_on)
            .unwrap();
    assert!(c.transformed(&shadow).is_err());
}

/// A line's enclosure jet holds its point and its first derivative (the pin's
/// `native_line_jets_follow_stored_mapping`, 81 §33): on dyadic data `o + d t` is exact, so the
/// point and `d` must lie inside the interval jet; a reversed line's jet at `t` holds the
/// original's point at `-t` and `-d`; every derivative past the first is zero.
#[test]
fn a_lines_interval_jet_holds_its_point_and_direction() {
    use scx_num::interval::Ivl;
    let inside = |b: Ivl, v: f64| b.lo <= v && v <= b.hi;
    let o = Point3::new(1.0, 2.0, 3.0);
    let d = Vec3::new(4.0, 2.0, 0.0);
    let l = Line::new(o, d).unwrap();
    let r = l.reversed();
    for t in [-3.5, -0.25, 0.0, 0.25, 0.75, 1024.125] {
        let want = [o.x + d.x * t, o.y + d.y * t, o.z + d.z * t];
        let j = l.jet_over::<Ivl, 2>(Ivl::from(t));
        let jr = r.jet_over::<Ivl, 2>(Ivl::from(-t));
        let (p, pr) = (j.point.to_array(), jr.point.to_array());
        let (d1, d1r) = (j.d[0].to_array(), jr.d[0].to_array());
        let dd = d.to_array();
        for i in 0..3 {
            assert!(inside(p[i], want[i]), "{t} {i}");
            assert!(inside(pr[i], want[i]), "reversed {t} {i}");
            assert!(inside(d1[i], dd[i]));
            assert!(inside(d1r[i], -dd[i]));
            assert_eq!(j.d[1].to_array()[i], Ivl::from(0.0));
        }
        // A parameter interval holds the line over it.
        let w = l.point_over(Ivl::new(t, t + 0.5)).to_array();
        for s in 0..=4 {
            let ts = t + 0.125 * f64::from(s);
            let at = [o.x + d.x * ts, o.y + d.y * ts, o.z + d.z * ts];
            for i in 0..3 {
                assert!(inside(w[i], at[i]));
            }
        }
    }
}
