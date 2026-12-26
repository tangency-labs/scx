// Written for solidcorex. Apache-2.0.
//! The spindle torus's parts against the torus formula and against Pappus's closed forms.

use super::*;
use core::f64::consts::PI;
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
const TURN: Arcs = Arcs::turn(1.0);

/// A frame askew to the world, off its origin.
fn frame() -> Frame {
    Frame::new(
        Point3::new(1.5, -2.0, 0.75),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn part(major: f64, minor: f64, part: TorusPart) -> SpindlePart {
    SpindlePart::new(&frame(), mm(major), mm(minor), part).unwrap()
}

/// The torus formula's point and normal direction (`S_u x S_v`, unit; `None` on the axis)
/// at the angles `(u, v)`.
fn torus(major: f64, minor: f64, u: f64, v: f64) -> (Point3, Option<Vec3>) {
    let f = frame();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let d = x * fmath::cos(u) + y * fmath::sin(u);
    let rho = major + minor * fmath::cos(v);
    let p = f.origin() + d * rho + z * (minor * fmath::sin(v));
    let n = (d * fmath::cos(v) + z * fmath::sin(v)) * rho.signum();
    (p, (rho.abs() > 1e-9).then_some(n))
}

/// Whether the part lies on the torus's own meridian (`u = 0`) or the one across the axis.
fn own(major: f64, p: TorusPart) -> bool {
    (p == TorusPart::Apple) == (major >= 0.0)
}

/// A grid of the face box.
fn grid(s: &SpindlePart) -> Vec<Point2> {
    let o = s.over();
    let mut out = Vec::new();
    for i in 0..=16 {
        for j in 0..=12 {
            let (a, b) = (f64::from(i) / 16.0, f64::from(j) / 12.0);
            out.push(Point2::new(
                o.x_min() + a * (o.x_max() - o.x_min()),
                o.y_min() + b * (o.y_max() - o.y_min()),
            ));
        }
    }
    out
}

const CASES: [(f64, f64); 5] = [
    (1.0, 2.0),
    (-1.0, 2.0),
    (0.5, 3.0),
    (-1.75, 2.0),
    (0.0, 1.5),
];

/// Each part is the torus formula, point and normal, at the torus's angles: `(u, t)` on the
/// torus's own meridian and `(u + pi, t + pi)` across the axis.
#[test]
fn each_part_is_the_torus_formula_with_its_normal() {
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            assert_eq!(s.part(), p);
            let shift = if own(major, p) { 0.0 } else { PI };
            for uv in grid(&s) {
                let (u, t) = (TURN.angle(uv.x) + shift, TURN.angle(uv.y) + shift);
                let (want, n) = torus(major, minor, u, t);
                let got = s.surface().point(uv);
                assert!((got - want).length() <= 1e-13 * 8.0, "{major} {p:?} {uv:?}");
                if let (Some(n), Some(m)) = (n, s.surface().normal(uv, ABOVE)) {
                    assert!((*m - n).length() <= 1e-9, "{major} {p:?} {uv:?}");
                }
            }
        }
    }
}

/// The ends of `v` are the apexes, on the axis.
#[test]
fn the_face_box_runs_apex_to_apex() {
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let f = frame();
            let o = s.over();
            assert_eq!((o.x_min(), o.x_max()), (0.0, 1.0));
            for v in [o.y_min(), o.y_max()] {
                let w = s.surface().point(Point2::new(0.3, v)) - f.origin();
                let off = w - f.z().as_vec() * w.dot(f.z().as_vec());
                assert!(off.length() <= 1e-14 * 8.0, "{major} {p:?} {v}");
            }
        }
    }
}

/// The 10-point Gauss-Legendre rule on `[-1, 1]`.
const GAUSS: [(f64, f64); 5] = [
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_3),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_1),
];

/// `(area, volume)` of the part by quadrature over its face box: the area the integral of
/// `|S_u x S_v|`, the volume `1/3` of the integral of `(S - O) . (S_u x S_v)`, signed by the
/// normal (positive where it points out of what the part bounds).
fn measured(s: &SpindlePart) -> (f64, f64) {
    let o = s.over();
    let origin = frame().origin();
    let cuts = |lo: f64, hi: f64| {
        // The quarter arcs, each cut in four.
        let mut c = vec![lo];
        let mut k = (lo * 4.0).floor() + 1.0;
        while k / 4.0 < hi {
            c.push(k / 4.0);
            k += 1.0;
        }
        c.push(hi);
        c.windows(2)
            .flat_map(|w| (0..4).map(move |i| (w[0], w[1], i)))
            .map(|(a, b, i)| {
                let h = (b - a) / 4.0;
                (a + h * f64::from(i), a + h * f64::from(i + 1))
            })
            .collect::<Vec<_>>()
    };
    let (us, vs) = (cuts(o.x_min(), o.x_max()), cuts(o.y_min(), o.y_max()));
    let nodes = |(a, b): (f64, f64)| {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        GAUSS
            .iter()
            .flat_map(move |&(x, w)| [(m - h * x, w * h), (m + h * x, w * h)])
    };
    let (mut area, mut vol) = (0.0, 0.0);
    for &iu in &us {
        for (u, wu) in nodes(iu) {
            for &iv in &vs {
                for (v, wv) in nodes(iv) {
                    let uv = Point2::new(u, v);
                    let j = s.surface().jet::<1>(uv, ABOVE);
                    let n = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap());
                    area += wu * wv * n.length();
                    vol += wu * wv * (s.surface().point(uv) - origin).dot(n) / 3.0;
                }
            }
        }
    }
    (area, vol)
}

/// Pappus: the arc `rho = c + r cos t, z = r sin t`, `|t| <= theta`, turned about the axis.
fn pappus(c: f64, r: f64) -> (f64, f64) {
    let theta = fmath::acos(-c / r);
    let (s, co) = (fmath::sin(theta), fmath::cos(theta));
    let area = 4.0 * PI * r * (c * theta + r * s);
    let vol = PI
        * r
        * (2.0 * c * c * s + 2.0 * c * r * (theta + s * co) + 2.0 * r * r * (s - s * s * s / 3.0));
    (area, vol)
}

/// Truth: each part's area and enclosed volume are Pappus's, the volume signed by the torus's
/// normal (out of the apple and into the lemon for `R > 0`, the other way for `R < 0`).
#[test]
fn areas_and_volumes_are_pappus() {
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let c = if p == TorusPart::Apple {
                major.abs()
            } else {
                -major.abs()
            };
            let (area, vol) = pappus(c, minor);
            let sign = if own(major, p) { 1.0 } else { -1.0 };
            let (a, v) = measured(&s);
            let tol = 1e-10 * minor * minor * minor;
            assert!((a - area).abs() <= tol, "{major} {p:?} {a} {area}");
            assert!((v - sign * vol).abs() <= tol, "{major} {p:?} {v} {vol}");
        }
    }
    // The sphere, both ways.
    let (a, v) = measured(&part(0.0, 2.0, TorusPart::Apple));
    assert!((a - 16.0 * PI).abs() <= 1e-9 && (v - 32.0 * PI / 3.0).abs() <= 1e-9);
}

/// The two parts, each signed by the torus's normal, are the whole torus: their volumes add
/// to Pappus on the tube's disc, `2 pi^2 R r^2` (the part of the disc past the axis counted
/// negative, as the formula's normal does).
#[test]
fn apple_and_lemon_add_to_the_torus() {
    let (major, minor) = (1.0, 2.0);
    let (_, apple) = measured(&part(major, minor, TorusPart::Apple));
    let (_, lemon) = measured(&part(major, minor, TorusPart::Lemon));
    let disc = 2.0 * PI * PI * major * minor * minor;
    assert!(
        (apple + lemon - disc).abs() <= 1e-9,
        "{apple} {lemon} {disc}"
    );
}

/// The NURBS form is the surface over the face box, in the same uv.
#[test]
fn the_nurbs_form_is_the_surface() {
    for (major, minor) in CASES.into_iter().chain([(2.0, 2.0)]) {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let Ok(s) = SpindlePart::new(&frame(), mm(major), mm(minor), p) else {
                assert_eq!((major, p), (2.0, TorusPart::Lemon));
                continue;
            };
            let n = s.to_nurbs().unwrap();
            for uv in grid(&s) {
                let q = n.point([uv.x, uv.y], ABOVE).unwrap();
                let d = (Point3::from_array(q) - s.surface().point(uv)).length();
                assert!(d <= 1e-13 * 16.0, "{major} {p:?} {uv:?} {d}");
            }
        }
    }
}

/// A side point picks the part whose tube circle passes nearer it; an apex, or any point of
/// a torus with zero major radius, picks neither.
#[test]
fn a_side_point_picks_its_part() {
    let f = frame();
    for (major, minor) in CASES {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let o = s.over();
            let uv = Point2::new(
                0.4,
                0.5 * (o.y_min() + o.y_max()) + 0.1 * (o.y_max() - o.y_min()),
            );
            let at = SpindlePart::at(&f, mm(major), mm(minor), s.surface().point(uv));
            if major == 0.0 {
                let e = at.unwrap_err();
                assert_eq!(
                    (e.name(), e.kind()),
                    ("spindle_side_ambiguous", ErrorKind::Refused)
                );
                continue;
            }
            assert_eq!(at.unwrap().part(), p, "{major} {p:?}");
        }
        let apex = s_apex(major, minor);
        let e = SpindlePart::at(&f, mm(major), mm(minor), apex).unwrap_err();
        assert!(matches!(e, SurfaceError::SideAmbiguous { .. }), "{major}");
    }
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    let e = SpindlePart::at(&f, mm(1.0), mm(2.0), nan).unwrap_err();
    assert!(matches!(e, SurfaceError::SideAmbiguous { .. }));
}

/// The upper apex: on the axis at `sqrt(r^2 - R^2)`.
fn s_apex(major: f64, minor: f64) -> Point3 {
    let f = frame();
    f.origin() + f.z().as_vec() * (minor * minor - major * major).sqrt()
}

/// A ring torus has no apex, and a horn torus's lemon is a point: both refused; the horn's
/// apple is the whole tube.
#[test]
fn ring_tori_and_the_horns_lemon_are_refused() {
    let f = frame();
    for (major, p) in [
        (3.0, TorusPart::Apple),
        (-3.0, TorusPart::Lemon),
        (2.0, TorusPart::Lemon),
    ] {
        let e = SpindlePart::new(&f, mm(major), mm(2.0), p).unwrap_err();
        assert_eq!(
            (e.name(), e.kind()),
            ("size_degenerate", ErrorKind::Refused)
        );
    }
    let e = SpindlePart::new(&f, mm(1.0), mm(0.0), TorusPart::Apple).unwrap_err();
    assert_eq!(e.name(), "size_degenerate");
    let e = SpindlePart::new(&f, mm(f64::INFINITY), mm(1.0), TorusPart::Apple).unwrap_err();
    assert_eq!(e.name(), "size_not_finite");
    let horn = part(2.0, 2.0, TorusPart::Apple);
    let (a, v) = measured(&horn);
    let (area, vol) = pappus(2.0, 2.0);
    assert!(
        (a - area).abs() <= 1e-9 && (v - vol).abs() <= 1e-9,
        "{a} {area} {v} {vol}"
    );
    assert!((area - 4.0 * PI * PI * 2.0 * 2.0).abs() <= 1e-12);
}

/// PF1069: the NURBS form of an apple at 1e4 from the origin, its tube well past a horn, has no
/// crease. The u lines at the apex are points up to the rounding of the far-off centre, so
/// their tangents are noise; the health check skips them, as the pin's `CalculateContinuities`
/// skips a degenerate iso line, and reads the smooth revolution elsewhere.
#[test]
fn an_apple_far_off_has_no_crease_at_its_apex() {
    let far = Frame::new(
        Point3::new(0.0, 0.0, 1e4),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (major, minor) in [(1.3, 2.0), (0.5, 2.0), (1.3, 1.3 + 1e-9)] {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let Ok(s) = SpindlePart::new(&far, mm(major), mm(minor), p) else {
                continue;
            };
            let flaws = crate::health::nurbs_health(&s.to_nurbs().unwrap()).flaws;
            assert!(
                !flaws
                    .iter()
                    .any(|f| matches!(f, crate::health::Flaw::Crease { .. })),
                "{major} {minor} {p:?}: {flaws:?}"
            );
        }
    }
}

/// The revolution of a part, and its spindle view.
fn view_of(s: &SpindlePart) -> (Revolution, SpindleView) {
    let crate::Definition::Revolution(r) = s.surface().definition() else {
        panic!("a spindle part is a revolution");
    };
    let v = r
        .spindle()
        .expect("a spindle part reads as a spindle torus");
    (r.clone(), v)
}

/// `PF1080a`: each part of a spindle torus (`R` either sign, the askew frame) reads back as the
/// spindle torus it was made from: `|R|` and `r`, the axis, the frame's origin on the axis,
/// and the part from the generator's arc between its apexes (the closed form `cos t = -R/r`).
#[test]
fn a_spindle_part_reads_back_its_torus() {
    for (major, minor) in [(1.0, 2.0), (-1.0, 2.0), (0.3, 5.0), (4.9, 5.0)] {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let (r, v) = view_of(&s);
            let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * minor;
            assert!(
                close(v.major().mm(), f64::abs(major)),
                "{major} {minor} {p:?}"
            );
            assert!(close(v.minor().mm(), minor), "{major} {minor} {p:?}");
            let f = frame();
            assert!(v.frame().z().as_vec().dot(f.z().as_vec()) > 1.0 - 1e-15);
            let off = v.frame().origin() - f.origin();
            assert!((off - f.z().as_vec() * off.dot(f.z().as_vec())).length() <= 1e-12);
            // Short arcs of the generator round the circle: the part is the side of the
            // axis every sampled point lies on (signed distance along the view's x).
            let crate::procedural::Generator::Conic { origin, a, b } = r.generator() else {
                panic!("a circle generator");
            };
            let fx = v.frame().x().as_vec();
            for k in 0..24 {
                let mid = f64::from(k) * PI / 12.0;
                let arc = Extent1d::new(mid - 0.2, mid + 0.2).unwrap();
                let side: Vec<f64> = (0..=32)
                    .map(|i| {
                        let t = arc.min() + 0.4 * f64::from(i) / 32.0;
                        let pt = origin + a * fmath::cos(t) + b * fmath::sin(t);
                        (pt - v.frame().origin()).dot(fx)
                    })
                    .collect();
                let want = if side.iter().all(|&d| d > 1e-9) {
                    Some(TorusPart::Apple)
                } else if side.iter().all(|&d| d < -1e-9) {
                    Some(TorusPart::Lemon)
                } else if side.iter().any(|&d| d > 1e-9) && side.iter().any(|&d| d < -1e-9) {
                    None
                } else {
                    continue;
                };
                assert_eq!(v.part(arc), want, "{major} {minor} {p:?} arc at {mid}");
            }
            // The whole circle crosses the axis.
            assert_eq!(
                v.part(Extent1d::new(-PI, PI).unwrap()),
                None,
                "{major} {minor} {p:?}"
            );
            let _ = r;
        }
    }
}

/// Revolutions that are no spindle torus: a ring torus's meridian, a circle centred on the
/// axis (a sphere), an ellipse, and a circle whose plane misses the axis.
#[test]
fn other_revolutions_have_no_spindle_view() {
    let f = frame();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let o = f.origin();
    let range = Extent1d::new(-0.5 * PI, 0.5 * PI).unwrap();
    let rev = |c: Curve| Revolution::new(&c, range, o, z).unwrap();
    let circle = |at: Point3, cx: Vec3, cz: Vec3, r: f64| {
        Curve::Circle(
            Circle::new(Frame::from_axes(at, cx, cz).unwrap(), mm(r), Sense::Forward).unwrap(),
        )
    };
    // ring: centre 3 out, radius 1
    assert!(rev(circle(o + x * 3.0, x, -y, 1.0)).spindle().is_none());
    // sphere: centre on the axis
    assert!(rev(circle(o + z * 0.5, x, -y, 1.0)).spindle().is_none());
    // a plane square to the axis's direction but off it by 0.25
    assert!(
        rev(circle(o + x * 0.5 + y * 0.25, x, -y, 1.0))
            .spindle()
            .is_none()
    );
    // a plane tilted off the axis
    let tilted = (z * 0.3 - y).normalized().unwrap().as_vec();
    assert!(rev(circle(o + x * 0.5, x, tilted, 1.0)).spindle().is_none());
    // the spindle itself, for contrast
    assert!(rev(circle(o + x * 0.5, x, -y, 1.0)).spindle().is_some());
}

/// A circle whose plane passes the axis by 1e-5, or leans off it, is read within a tolerance: no
/// point of its revolution is farther from the torus than [`SpindleView::miss`], which is nothing
/// but roundings for a plane that holds the axis.
#[test]
fn a_spindle_view_says_how_far_the_revolution_may_stand_from_it() {
    let f = frame();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let o = f.origin();
    for (aside, lean, exact) in [(0.0, 0.0, true), (1e-5, 0.0, false), (0.0, 1e-6, false)] {
        let at = o + x * 0.5 + y * aside;
        let cz = (z * lean - y).normalized().unwrap().as_vec();
        let c = Circle::new(
            Frame::from_axes(at, x, cz).unwrap(),
            mm(5.0),
            Sense::Forward,
        )
        .unwrap();
        let range = Extent1d::new(PI - 1.4, PI + 1.4).unwrap();
        let r = Revolution::new(&Curve::Circle(c), range, o, z).unwrap();
        let v = r.spindle_within(2e-5).unwrap();
        let (big, small, miss) = (v.major().mm(), v.minor().mm(), v.miss().mm());
        assert_eq!(miss < 1e-12, exact, "{aside} {lean}: {miss}");
        for i in 0..=64 {
            let t = range.min() + 2.8 * f64::from(i) / 64.0;
            let p = at + x * (5.0 * fmath::cos(t)) + cz.cross(x) * (5.0 * fmath::sin(t));
            let q = p - v.frame().origin();
            let h = q.dot(z);
            let rho = (q - z * h).length();
            let off = [big, -big]
                .map(|to| (fmath::hypot(rho - to, h) - small).abs())
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            assert!(off <= miss, "{aside} {lean} at {t}: {off} past {miss}");
        }
    }
}

/// The pin's `spindle_minor_iso_circle_from_axis_start_keeps_the_tube_centre` and
/// `..._from_folded_start_...` (#17008): on the spindle torus R 1, r 2, the meridian at a
/// turn `u` is centred `R` out along `cos u X + sin u Y`, whatever side of the axis the tube
/// piece lies on (120..240 starts on the axis, 150..210 and 140..200 on the folded part):
/// each of its points at `v0`, the mid angle and `v1` is the torus formula's.
#[test]
fn the_meridian_keeps_the_tube_centre_on_the_folded_part() {
    let s = part(1.0, 2.0, TorusPart::Apple);
    let (_, v) = view_of(&s);
    let f = *v.frame();
    for u in [0.0, 0.125, 0.4] {
        let c = v.meridian(u).unwrap();
        let a = u * core::f64::consts::TAU;
        let d = f.x().as_vec() * fmath::cos(a) + f.y().as_vec() * fmath::sin(a);
        assert!((c.frame().origin() - (f.origin() + d)).length() <= 1e-12);
        for (v0, v1) in [(120.0_f64, 240.0_f64), (150.0, 210.0), (140.0, 200.0)] {
            for deg in [v0, 0.5 * (v0 + v1), v1] {
                let t = deg.to_radians();
                let want = f.origin()
                    + d * (1.0 + 2.0 * fmath::cos(t))
                    + f.z().as_vec() * (2.0 * fmath::sin(t));
                let got = c.point(t);
                assert!(
                    (got - want).length() <= 1e-12,
                    "u {u} v {deg}: {got:?} {want:?}"
                );
            }
        }
    }
}

/// `PF1080a`: the view's formula normal is the made part's own normal (the torus formula's,
/// [`SpindlePart`]) at every grid point off the axis, for either part, and it is `None` at the
/// apexes. The view's torus has `R > 0`; a part made with `R < 0` has the opposite normal (the
/// torus formula's normal turns with the sign of `R`).
#[test]
fn the_formula_normal_is_the_parts_normal() {
    for (major, minor) in [(1.0, 2.0), (-1.0, 2.0), (0.3, 5.0), (4.9, 5.0)] {
        for p in [TorusPart::Apple, TorusPart::Lemon] {
            let s = part(major, minor, p);
            let (_, v) = view_of(&s);
            let mut seen = 0;
            for uv in grid(&s) {
                let at = s.surface().point(uv);
                let Some(m) = s.surface().normal(uv, ABOVE) else {
                    continue;
                };
                let Some(n) = v.formula_normal(p, at) else {
                    continue;
                };
                let n = n * (major.signum() / n.length());
                assert!((*m - n).length() <= 1e-9, "{major} {minor} {p:?} {uv:?}");
                seen += 1;
            }
            assert!(seen > 100, "{major} {minor} {p:?}: {seen}");
            let o = s.over();
            let apex = s.surface().point(Point2::new(0.25, o.y_min()));
            assert!(v.formula_normal(p, apex).is_none(), "{major} {p:?}");
        }
    }
}

/// The rational quadratic arc of the circle `centre + r (cos t x + sin t y)` from `t0` to `t1`
/// in `pieces` equal Bezier pieces (each under half a turn), interior knots doubled, as
/// `scx_make::revolve` writes a spindle's arc; `bend` scales the middle weights.
fn nurbs_arc(
    centre: Point3,
    x: Vec3,
    y: Vec3,
    r: f64,
    (t0, t1): (f64, f64),
    pieces: usize,
    bend: f64,
) -> Curve {
    let step = (t1 - t0) / pieces as f64;
    let w = fmath::cos(0.5 * step);
    let at = |t: f64, s: f64| centre + (x * fmath::cos(t) + y * fmath::sin(t)) * (r * s);
    let mut pts = vec![at(t0, 1.0).to_array()];
    let mut ws = vec![1.0];
    let mut knots = vec![0.0; 3];
    for i in 0..pieces {
        let t = t0 + step * i as f64;
        pts.push(at(t + 0.5 * step, 1.0 / w).to_array());
        pts.push(at(t + step, 1.0).to_array());
        ws.extend([w * bend, 1.0]);
        let k = (i + 1) as f64;
        knots.extend(if i + 1 == pieces {
            vec![k; 3]
        } else {
            vec![k; 2]
        });
    }
    let kv = scx_nurbs::KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(std::sync::Arc::new(
        scx_nurbs::NurbsCurve::new(kv, pts, Some(ws)).unwrap(),
    ))
}

/// `PF1080a`: a revolution of a rational quadratic NURBS arc of a circle through the axis (the
/// generator `scx_make::revolve` writes) reads as its spindle torus, the part from the arc's
/// control points: the apple's arc (centre 4 off the axis, radius 5, between the apexes), the
/// lemon's (centre 1 across, radius 2), and a band of the apple short of the axis. An arc
/// reaching across the axis has a view but no part; a middle weight off the circle's, or a
/// middle point off the tangents, is no view.
#[test]
fn a_nurbs_arc_revolution_reads_as_its_spindle_torus() {
    let f = frame();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let o = f.origin();
    let rev = |c: Curve| {
        let range = match &c {
            Curve::Nurbs(n) => n.domain(),
            _ => unreachable!(),
        };
        Revolution::new(&c, range, o, z).unwrap()
    };
    // In the plane of x and z: the arc's own x is `x`, its y `z`.
    let apex = |c: f64, r: f64| fmath::acos(-c / r);
    let cases = [
        (
            4.0,
            5.0,
            (-apex(4.0, 5.0), apex(4.0, 5.0)),
            Some(TorusPart::Apple),
        ),
        (4.0, 5.0, (-1.0, 1.5), Some(TorusPart::Apple)),
        (
            -1.0,
            2.0,
            (-apex(-1.0, 2.0), apex(-1.0, 2.0)),
            Some(TorusPart::Lemon),
        ),
        (4.0, 5.0, (0.0, 3.0), None),
    ];
    for (c, r, span, want) in cases {
        let centre = o + x * c;
        // The lemon's arc runs on the near side of a centre across the axis: angle from `x`.
        let v = rev(nurbs_arc(centre, x, z, r, span, 4, 1.0))
            .spindle()
            .unwrap_or_else(|| panic!("{c} {r} {span:?}"));
        assert!((v.major().mm() - c.abs()).abs() <= 1e-12, "{c} {r}");
        assert!((v.minor().mm() - r).abs() <= 1e-12, "{c} {r}");
        assert_eq!(v.generator_part(), want, "{c} {r} {span:?}");
        // The view's formula normal is the revolution's normal up to one sign over the arc.
        let p = Procedural::new(rev(nurbs_arc(centre, x, z, r, span, 4, 1.0))).unwrap();
        let d = p.net().domain();
        let s = crate::Surface::Procedural(std::sync::Arc::new(p));
        if let Some(p) = want {
            let signs: Vec<bool> = (1..8)
                .filter_map(|i| {
                    let uv = Point2::new(
                        0.3,
                        d.y_min() + (d.y_max() - d.y_min()) * f64::from(i) / 8.0,
                    );
                    let n = s.normal(uv, ABOVE)?;
                    Some(n.as_vec().dot(v.formula_normal(p, s.point(uv))?) > 0.0)
                })
                .collect();
            assert!(
                signs.len() == 7 && signs.iter().all(|&b| b == signs[0]),
                "{c} {r}: {signs:?}"
            );
        }
    }
    let s = (-1.0, 1.0);
    assert!(
        rev(nurbs_arc(o + x * 4.0, x, z, 5.0, s, 4, 1.0 + 1e-6))
            .spindle()
            .is_none()
    );
    assert!(
        rev(nurbs_arc(o + x * 4.0, x, z, 5.0, s, 4, 1.0))
            .spindle()
            .is_some()
    );
    // A plane that misses the axis: the circle's plane shifted along y.
    assert!(
        rev(nurbs_arc(o + x * 4.0 + y * 0.5, x, z, 5.0, s, 4, 1.0))
            .spindle()
            .is_none()
    );
}

/// PF8463: a rational quadratic of nearly half a turn, its middle weight `c` out by 4e-15, which is
/// within the flat tolerance. The middle pole is `r / c` away, so the arc stands 1.7e-5 off its
/// circle, and the view must say so; with the weight right, and for arcs cut as a revolve cuts
/// them, it says next to nothing. With all three weights scaled by `2^-536`, the same arc, whose
/// products underflow, it proves nothing. Each is held to points of the curve.
#[test]
fn a_nurbs_arcs_own_distance_from_its_circle_is_in_the_miss() {
    // `R`, `r` and the middle weight, each a power of two or a sum of two
    let large = [3072.0, 4096.0, 1.0 / 1_048_576.0];
    let small = [96.0, 128.0, 1.0 / 33_554_432.0];
    let tiny = f64::from_bits((1023 - 536) << 52);
    let half = |[big, r, c]: [f64; 3], out: f64, scale: f64| {
        let end = r * f64::sqrt(1.0 - c * c);
        meridian(
            &[(big + r * c, -end), (big + r / c, 0.0), (big + r * c, end)],
            &[scale, (c + out) * scale, scale],
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        )
    };
    let revolve = |pieces: usize| {
        let arc = nurbs_arc(
            Point3::new(4.0, 0.0, 0.0),
            Vec3::X,
            Vec3::Z,
            5.0,
            (-1.0, 1.4),
            pieces,
            1.0,
        );
        let Curve::Nurbs(n) = &arc else {
            unreachable!()
        };
        Revolution::new(&arc, n.domain(), Point3::ORIGIN, Vec3::Z).unwrap()
    };
    for (rev, least, most) in [
        (half(large, 4e-15, 1.0), 1.7e-5, 2e-4),
        (half(large, 0.0, 1.0), 0.0, 2e-9),
        (half(small, 4e-15, 1.0), 1.7e-5, 2e-4),
        (half(small, 4e-15, tiny), 1.7e-5, f64::INFINITY),
        (revolve(1), 0.0, 1e-12),
        (revolve(4), 0.0, 1e-12),
    ] {
        let v = rev.spindle_within(1e-5).unwrap();
        let (big, small, miss) = (v.major().mm(), v.minor().mm(), v.miss().mm());
        assert!(least <= miss && miss <= most, "{miss} of {least} to {most}");
        assert_eq!(miss.is_finite(), most.is_finite(), "{miss} of {most}");
        let range = rev.range();
        let s = Procedural::new(rev).unwrap();
        let mut worst = 0.0_f64;
        for i in 0..=64 {
            let t = range.min() + range.length() * f64::from(i) / 64.0;
            let p = s.point(Point2::new(0.0, t));
            let off =
                fmath::hypot(fmath::hypot(p.x, p.y) - big, p.z - v.frame().origin().z) - small;
            worst = worst.max(off.abs());
        }
        // the points' own rounding aside
        assert!(
            least <= worst && worst <= miss + 4e-12,
            "{worst} past {miss}"
        );
    }
}

/// A revolution about `z` through the origin of the rational quadratic with these `(radius,
/// height)` control points, middle weights and knots.
fn meridian(poles: &[(f64, f64)], ws: &[f64], knots: &[f64]) -> Revolution {
    let pts = poles.iter().map(|&(r, z)| [r, 0.0, z]).collect();
    let kv = scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap();
    let n = scx_nurbs::NurbsCurve::new(kv, pts, Some(ws.to_vec())).unwrap();
    let range = n.domain();
    let z = Vec3::new(0.0, 0.0, 1.0);
    Revolution::new(
        &Curve::Nurbs(std::sync::Arc::new(n)),
        range,
        Point3::ORIGIN,
        z,
    )
    .unwrap()
}

/// Row `PF7124`: control points are a piece's Bezier polygon only where the knot at the domain's
/// end is doubled. The quarter arc's own points and weights on knots spread out past either end
/// draw another curve, which touches the circle at the other end, position and tangent, and
/// leaves it: no view. The first and the last knot carry nothing, wherever they stand.
#[test]
fn an_arc_whose_end_knots_are_spread_out_is_no_spindle() {
    let quarter = [(7.0, 0.0), (7.0, 5.0), (2.0, 5.0)];
    let ws = [1.0, 0.5_f64.sqrt(), 1.0];
    let back = [(2.0, 5.0), (7.0, 5.0), (7.0, 0.0)];
    for knots in [
        [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        [-1.0, 0.0, 0.0, 1.0, 1.0, 2.0],
    ] {
        for poles in [quarter, back] {
            let v = meridian(&poles, &ws, &knots).spindle().unwrap();
            assert!((v.major().mm() - 2.0).abs() < 1e-13, "{knots:?}: {v:?}");
            assert!((v.minor().mm() - 5.0).abs() < 1e-13, "{knots:?}: {v:?}");
            assert_eq!(v.generator_part(), Some(TorusPart::Apple), "{knots:?}");
        }
    }
    let past = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0];
    let before = [-2.0, -1.0, 0.0, 1.0, 1.0, 1.0];
    // the premise: off the circle by 1.8e-3 near the end where position and tangent agree
    let off = |poles: &[(f64, f64)], knots: &[f64], v: f64| {
        let s = crate::Surface::Procedural(std::sync::Arc::new(
            Procedural::new(meridian(poles, &ws, knots)).unwrap(),
        ));
        let p = s.point(Point2::new(0.0, v));
        (fmath::hypot(fmath::hypot(p.x, p.y) - 2.0, p.z) - 5.0).abs()
    };
    for (poles, knots, end, near) in [
        (quarter, past, 0.0, 0.027),
        (back, before, 1.0, 1.0 - 0.027),
    ] {
        assert!(off(&poles, &knots, end) < 1e-13, "{knots:?}");
        assert!(off(&poles, &knots, near) > 1.8e-3, "{knots:?}");
        assert!(
            meridian(&poles, &ws, &knots).spindle().is_none(),
            "{knots:?}"
        );
    }
}

/// Row `PF7124`: far from the origin a joint of two arcs is read by the size of the legs that meet
/// there, not of the coordinates. Two quarter arcs a million along the axis are a spindle's; with
/// the second one's middle point 0.005 off the tangent the joint is still on the circle and the
/// arc after it is not.
#[test]
fn a_kinked_joint_far_from_the_origin_is_no_spindle() {
    let h = 1e6;
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let at = |x: f64| {
        let poles = [
            (0.2, h - 0.5),
            (0.7, h - 0.5),
            (0.7, h),
            (x, h + 0.5),
            (0.2, h + 0.5),
        ];
        let w = 0.5 / fmath::hypot(x - 0.2, 0.5);
        meridian(&poles, &[1.0, 0.5_f64.sqrt(), 1.0, w, 1.0], &knots).spindle()
    };
    let v = at(0.7).unwrap();
    assert!((v.major().mm() - 0.2).abs() < 1e-9, "{v:?}");
    assert!((v.minor().mm() - 0.5).abs() < 1e-9, "{v:?}");
    assert!(at(0.705).is_none());
}

/// The recorded torus of a part (rows PF7135, PF7136): the numbers it was built from, a proved
/// distance of the size of the roundings, and every point of the part within it.
#[test]
fn the_recorded_torus_holds_the_part_within_its_proved_distance() {
    for (major, minor) in [(91.0 / 6.0, 109.0 / 6.0), (0.5, 40.0), (3.0, 3.1)] {
        for which in [TorusPart::Apple, TorusPart::Lemon] {
            let p = part(major, minor, which);
            let crate::Definition::Revolution(r) = p.surface().definition() else {
                panic!("a revolution");
            };
            let t = r.spindle_torus(&p.over()).unwrap();
            assert_eq!(t.part, which);
            let size = major + minor;
            assert!((t.major - major).abs() <= 1e-14 * size, "{t:?}");
            assert!((t.minor - minor).abs() <= 1e-14 * size, "{t:?}");
            assert!(t.within <= 1e-13 * size, "{t:?}");
            for uv in grid(&p) {
                let w = p.surface().point(uv) - t.origin;
                let h = w.dot(t.axis);
                let rho = (w - t.axis * h).length();
                let side = if which == TorusPart::Apple {
                    -major
                } else {
                    major
                };
                let gap = (fmath::hypot(rho + side, h) - minor).abs();
                assert!(gap <= t.within + 1e-15 * size, "{gap} {t:?}");
            }
        }
    }
}
