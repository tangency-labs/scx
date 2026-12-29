// Written for solidcorex. Apache-2.0.
//! [`recognize`] and [`recognize_written`] (research 74 §5.3, SU7): the pin's near-zero and
//! near-right cones (kernel cases 4005, 4006) rebuilt as truths, the exact rational NURBS
//! form of each kind, non-rational approximations within and beyond the accuracy, near
//! misses, the written sizes the kinds refuse, a generic NURBS rejected, and the deviation
//! bounded below by samples of the true distance.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::f64::consts::FRAC_PI_2;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Cone, Cylinder, NormalSide, Plane, RecognizeKinds, Recognized, Sphere, Surface, SurfaceError,
    Torus, Written, normals_oppose, recognize, recognize_kinds, recognize_written, repaired_side,
};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc(x: f64) -> Accuracy {
    Accuracy::new(mm(x)).unwrap()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn tilted() -> Frame {
    frame([1.5, -2.0, 0.7], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0])
}

fn ext(u: (f64, f64), v: (f64, f64)) -> Extent2d {
    Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
}

fn rec(s: &Surface, over: &Extent2d, a: f64) -> Option<Recognized> {
    recognize(s, over, acc(a), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// [`normals_oppose`], a strip beside a rounded pole left out within the resolution's approximation.
fn side_of(
    exact: &Surface,
    given: &Surface,
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NormalSide>, SurfaceError> {
    normals_oppose(exact, given, over, mm(5e-6), budget, stop)
}

/// Points of `s` over `over`, a `n x n` grid with the edges.
fn grid(s: &Surface, over: &Extent2d, n: usize) -> Vec<(Point2, Point3)> {
    let (u, v) = (over.x_interval(), over.y_interval());
    let mut out = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let uv = Point2::new(
                u.min() + u.length() * i as f64 / (n - 1) as f64,
                v.min() + v.length() * j as f64 / (n - 1) as f64,
            );
            out.push((uv, s.point(uv)));
        }
    }
    out
}

/// The distance of `p` from the analytic surface `s`, in closed form.
fn dist(s: &Surface, p: Point3) -> f64 {
    let local = |f: &Frame| {
        let w = p - f.origin();
        let z = w.dot(*f.z());
        ((w - *f.z() * z).length(), z, w)
    };
    match s {
        Surface::Plane(k) => (p - k.frame().origin()).dot(*k.frame().z()).abs(),
        Surface::Sphere(k) => ((p - k.frame().origin()).length() - k.radius().mm()).abs(),
        Surface::Cylinder(k) => (local(k.frame()).0 - k.radius().mm()).abs(),
        Surface::Cone(k) => {
            // the cone's height runs along its frame's z times its sense
            let (rho, z, _) = local(k.frame());
            let z = z * k.sense().sign();
            let t = fmath::tan(k.half_angle());
            (rho - k.radius().mm() - t * z).abs() * fmath::cos(k.half_angle())
        }
        Surface::Torus(k) => {
            let (rho, z, _) = local(k.frame());
            let big = k.major().mm();
            (((rho - big) * (rho - big) + z * z).sqrt() - k.minor().mm()).abs()
        }
        _ => panic!("not analytic: {s:?}"),
    }
}

/// Asserts `r` is within its deviation of `given` (sampled), that the deviation is at most
/// `a`, and that the normals agree at the middle of `over`.
fn check(given: &Surface, over: &Extent2d, r: &Recognized, a: f64) -> f64 {
    let dev = r.deviation.mm();
    assert!(dev <= a, "deviation {dev} above {a}");
    let mut seen = 0.0_f64;
    for (_, p) in grid(given, over, 33) {
        seen = seen.max(dist(&r.surface, p));
    }
    assert!(
        seen <= dev * (1.0 + 1e-9) + 1e-12,
        "sampled {seen} above {dev}"
    );
    let mid = Point2::new(over.x_interval().mid(), over.y_interval().mid());
    let n0 = given.normal(mid, ABOVE).unwrap();
    let p = given.point(mid);
    let (_, uv) = foot_normal(&r.surface, p);
    assert!(uv.dot(*n0) > 0.0, "normals oppose: {:?}", r.surface);
    seen
}

/// The recognised surface's normal at the foot of `p`, by inversion.
fn foot_normal(s: &Surface, p: Point3) -> (Point2, Vec3) {
    let inv = s
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let uv = inv.foot().at;
    (uv, *s.normal(uv, ABOVE).unwrap())
}

/// A NURBS surface and its domain.
fn nurbs(n: NurbsSurface<3>) -> (Surface, Extent2d) {
    let d = n.domain();
    (Surface::Nurbs(std::sync::Arc::new(n)), d)
}

// ---------------------------------------------------------------- the pin's cases

/// Kernel case 4005: a cone of semi-angle `8e-12`, radius 5, over a height of 10, is the
/// cylinder of radius `5 + 4e-11` within `4e-11`.
#[test]
fn near_zero_cone_is_a_cylinder() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cone = Surface::Cone(Cone::new(f, mm(5.0), 8e-12, Sense::Forward).unwrap());
    let over = ext((0.0, 1.0), (0.0, 10.0));
    let r = rec(&cone, &over, 1e-6).unwrap();
    let Surface::Cylinder(c) = &r.surface else {
        panic!("{:?}", r.surface)
    };
    let k = fmath::tan(8e-12_f64);
    assert!((c.radius().mm() - (5.0 + 5.0 * k)).abs() <= 1e-14);
    assert!(r.deviation.mm() >= 5.0 * k * (1.0 - 1e-6) && r.deviation.mm() <= 4.1e-11);
    check(&cone, &over, &r, 1e-6);
}

/// Kernel case 4006: a cone of semi-angle `pi/2 - 7e-12` at height 3, radius 4 to 10, is the
/// plane at height `3 + 2.1e-11` facing `-z`, its normal's side.
#[test]
fn near_right_cone_is_a_plane() {
    let f = frame([0.0, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let alpha = 1.570_796_326_787_896_6;
    let cone = Cone::new(f, mm(4.0), alpha, Sense::Forward).unwrap();
    let k = fmath::tan(alpha);
    let over = ext((0.0, 1.0), (0.0, 6.0 / k));
    let s = Surface::Cone(cone);
    let r = rec(&s, &over, 1e-6).unwrap();
    let Surface::Plane(p) = &r.surface else {
        panic!("{:?}", r.surface)
    };
    assert!((p.frame().origin().z - 3.0).abs() <= 1e-10);
    assert!((p.frame().z().z + 1.0).abs() <= 1e-15);
    assert!(r.deviation.mm() <= 2.2e-11);
    check(&s, &over, &r, 1e-6);
}

/// The cone's closed forms switch exactly at their bounds: a cylinder just above the radius
/// half-range, the cone itself just below; and a plane needs the height half-range.
#[test]
fn cone_thresholds() {
    let s = Surface::Cone(Cone::new(tilted(), mm(5.0), 1e-4, Sense::Reversed).unwrap());
    let over = ext((0.05, 0.3), (-2.0, 8.0));
    let half = fmath::tan(1e-4_f64) * 5.0;
    let r = rec(&s, &over, half * (1.0 + 1e-6)).unwrap();
    assert!(matches!(r.surface, Surface::Cylinder(_)), "{:?}", r.surface);
    check(&s, &over, &r, half * (1.0 + 1e-6));
    let r = rec(&s, &over, half * (1.0 - 1e-6)).unwrap();
    assert_eq!(r.surface, s);
    assert_eq!(r.deviation, Length::ZERO);
    // A short band of a steep cone is a plane once the accuracy covers half its height.
    let steep = Surface::Cone(Cone::new(tilted(), mm(5.0), 1.5, Sense::Forward).unwrap());
    let band = ext((0.0, 0.2), (0.0, 1e-3));
    let r = rec(&steep, &band, 5.0001e-4).unwrap();
    assert!(matches!(r.surface, Surface::Plane(_)), "{:?}", r.surface);
    check(&steep, &band, &r, 5.0001e-4);
    let r = rec(&steep, &band, 4.9999e-4).unwrap();
    assert!(matches!(r.surface, Surface::Cone(_)), "{:?}", r.surface);
    // Row `PF2065`: reversed, the plane still faces the cone's normal.
    let reversed = Surface::Cone(Cone::new(tilted(), mm(5.0), 1.5, Sense::Reversed).unwrap());
    let r = rec(&reversed, &band, 5.0001e-4).unwrap();
    assert!(matches!(r.surface, Surface::Plane(_)), "{:?}", r.surface);
    check(&reversed, &band, &r, 5.0001e-4);
}

/// The other analytic kinds are themselves.
#[test]
fn analytic_kinds_are_themselves() {
    let s = Surface::Sphere(Sphere::new(tilted(), mm(3.0), Sense::Forward).unwrap());
    let over = ext((0.0, 0.3), (0.3, 0.6));
    let r = rec(&s, &over, 1e-6).unwrap();
    assert_eq!(r.surface, s);
    assert_eq!(r.deviation, Length::ZERO);
}

// ---------------------------------------------------------------- written sizes

#[test]
fn written_sizes() {
    let f = tilted();
    let r = recognize_written(
        &Written::Cone {
            frame: f,
            radius: mm(2.0),
            half_angle: 0.0,
            sense: Sense::Reversed,
        },
        acc(1e-6),
    )
    .unwrap();
    assert_eq!(
        r.surface,
        Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Reversed).unwrap())
    );
    assert_eq!(r.deviation, Length::ZERO);
    let torus = |major: f64, minor: f64| Written::Torus {
        frame: f,
        major: mm(major),
        minor: mm(minor),
        sense: Sense::Forward,
    };
    let sphere = Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap());
    let r = recognize_written(&torus(0.0, 2.0), acc(1e-6)).unwrap();
    assert_eq!((r.surface, r.deviation), (sphere.clone(), Length::ZERO));
    // A spindle torus is the sphere of its minor radius within its major radius.
    let r = recognize_written(&torus(1e-7, 2.0), acc(1e-6)).unwrap();
    assert_eq!(r.surface, sphere);
    assert!(r.deviation.mm() >= 1e-7 && r.deviation.mm() <= 1e-7 * (1.0 + 1e-15));
    assert!(matches!(
        recognize_written(&torus(0.5, 2.0), acc(1e-6)),
        Err(SurfaceError::SelfIntersecting { .. })
    ));
    let r = recognize_written(&torus(5.0, 2.0), acc(1e-6)).unwrap();
    assert!(matches!(r.surface, Surface::Torus(_)));
    // Equal radii are the horn torus itself; a minor radius a little above is still a spindle.
    let horn = Surface::Torus(Torus::horn(f, mm(2.0), Sense::Forward).unwrap());
    let r = recognize_written(&torus(2.0, 2.0), acc(1e-6)).unwrap();
    assert_eq!((r.surface, r.deviation), (horn, Length::ZERO));
    assert!(matches!(
        recognize_written(&torus(2.0, 2.0 + 1e-7), acc(1e-6)),
        Err(SurfaceError::SelfIntersecting { .. })
    ));
    let r = recognize_written(
        &Written::Cone {
            frame: f,
            radius: mm(2.0),
            half_angle: 0.3,
            sense: Sense::Forward,
        },
        acc(1e-6),
    )
    .unwrap();
    assert!(matches!(r.surface, Surface::Cone(_)));
}

// ---------------------------------------------------------------- exact NURBS forms

fn exact_cases() -> Vec<(&'static str, Surface, Extent2d)> {
    let f = tilted();
    vec![
        (
            "plane",
            Surface::Plane(Plane::new(f)),
            ext((-3.0, 4.0), (-1.0, 2.0)),
        ),
        (
            "sphere",
            Surface::Sphere(Sphere::new(f, mm(3.0), Sense::Forward).unwrap()),
            ext((0.05, 0.3), (0.3, 0.7)),
        ),
        (
            "cylinder",
            Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Reversed).unwrap()),
            ext((0.2, 3.5), (-1.0, 4.0)),
        ),
        (
            "cone",
            Surface::Cone(Cone::new(f, mm(2.0), 0.4, Sense::Forward).unwrap()),
            ext((0.0, 0.4), (-1.0, 3.0)),
        ),
        (
            "torus",
            Surface::Torus(Torus::new(f, mm(5.0), mm(1.5), Sense::Forward).unwrap()),
            ext((0.1, 0.3), (-0.1, 0.3)),
        ),
    ]
}

/// A quarter turn of the upper outer quarter of the tube of radius `minor` about a circle of
/// radius `major`, about `(2, 58, 3)` and the z direction: an exact rational biquadratic net,
/// also of the spindle torus (`minor > major`) no `Torus` holds.
fn outer_corner(major: f64, minor: f64) -> (Surface, Extent2d) {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for (rho, z) in [(major, minor), (major + minor, minor), (major + minor, 0.0)] {
        for (x, y) in [(0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)] {
            points.push([2.0 + rho * x, 58.0 + rho * y, 3.0 + z]);
        }
    }
    let weights = vec![1.0, h, 1.0, h, 0.5, h, 1.0, h, 1.0];
    let points = Net::new(3, 3, points).unwrap();
    let weights = Net::new(3, 3, weights).unwrap();
    nurbs(NurbsSurface::new(knots(), knots(), points, Some(weights)).unwrap())
}

/// Row `PF7585`: a net of a torus of equal radii is its horn torus, and one of nearly equal
/// radii is read by what the accuracy tells apart: the horn torus where the difference is
/// within half of it, proved within the accuracy; else the ring torus; and nothing for a
/// spindle torus further than the accuracy from any horn torus.
#[test]
fn a_torus_of_equal_radii_is_its_horn_torus() {
    // (minor - major, accuracy, the radii of the answer; equal for a horn torus)
    let cases = [
        (0.0, 1.25e-6, Some(true)),
        (0.0, 1e-9, Some(true)),
        (-1e-7, 1.25e-6, Some(true)),
        (1e-7, 1.25e-6, Some(true)),
        (-1e-7, 1e-8, Some(false)),
        (-1e-5, 1.25e-6, Some(false)),
        (1e-5, 1.25e-6, None),
        (0.01, 1.25e-6, None),
        (0.5, 1.25e-6, None),
    ];
    for (past, a, horn) in cases {
        let (n, over) = outer_corner(1.0, 1.0 + past);
        let r = rec(&n, &over, a);
        let Some(horn) = horn else {
            assert_eq!(r, None, "{past} at {a}");
            continue;
        };
        let r = r.unwrap_or_else(|| panic!("{past} at {a}: None"));
        check(&n, &over, &r, a);
        let Surface::Torus(t) = r.surface else {
            panic!("{past} at {a}: {:?}", r.surface);
        };
        assert_eq!(t.pole().is_some(), horn, "{past} at {a}: {t:?}");
        // a horn torus of radius 1 + e is `e` or more off somewhere on the corner
        assert!((t.major().mm() - 1.0).abs() <= past.abs() + 1e-9, "{t:?}");
        let centre = t.frame().origin() - Point3::new(2.0, 58.0, 3.0);
        assert!(centre.length() <= past.abs() + 1e-9, "{t:?}");
    }
}

/// The horn torus where the net runs through its pole, tilted: a strip, the whole tube, the
/// whole torus; each is one torus of equal radii, facing as the net does.
/// (The whole tubes start at 0.1, so that [`check`] does not read a normal at the pole.)
#[test]
fn a_horn_torus_is_recognised_through_its_pole() {
    let t = Torus::horn(tilted(), mm(2.5), Sense::Forward).unwrap();
    for over in [
        ext((0.1, 0.3), (0.3, 0.5)),
        ext((0.1, 0.3), (0.1, 1.1)),
        ext((0.0, 1.0), (0.1, 1.1)),
    ] {
        let (n, over_n) = nurbs(t.to_nurbs(&over).unwrap());
        let r = rec(&n, &over_n, 1e-6).unwrap_or_else(|| panic!("{over:?}: None"));
        check(&n, &over_n, &r, 1e-6);
        let Surface::Torus(found) = r.surface else {
            panic!("{over:?}: {:?}", r.surface);
        };
        assert_eq!(found.major(), found.minor());
        assert!((found.major().mm() - 2.5).abs() <= 1e-9, "{found:?}");
    }
}

fn same_kind(a: &Surface, b: &Surface) -> bool {
    std::mem::discriminant(a) == std::mem::discriminant(b)
}

/// Each kind's exact rational form is that kind, its sizes to `1e-9`.
#[test]
fn exact_rational_forms() {
    for (name, s, over) in exact_cases() {
        let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
        let r = rec(&n, &over_n, 1e-6).unwrap_or_else(|| panic!("{name}: None"));
        assert!(same_kind(&r.surface, &s), "{name}: {:?}", r.surface);
        check(&n, &over_n, &r, 1e-6);
        let size = |s: &Surface| match s {
            Surface::Sphere(k) => vec![k.radius().mm()],
            Surface::Cylinder(k) => vec![k.radius().mm()],
            Surface::Cone(k) => vec![k.half_angle()],
            Surface::Torus(k) => vec![k.major().mm(), k.minor().mm()],
            _ => vec![],
        };
        for (a, b) in size(&r.surface).iter().zip(size(&s)) {
            assert!((a - b).abs() <= 1e-9, "{name}: {a} vs {b}");
        }
        // The same twice, to the bit.
        let again = rec(&n, &over_n, 1e-6).unwrap();
        assert_eq!(again, r, "{name}");
        assert_eq!(again.deviation.mm().to_bits(), r.deviation.mm().to_bits());
    }
}

/// Asked only for a plane, a sphere or a cylinder ([`RecognizeKinds::UpToCylinder`], the
/// Boolean's NURBS readings, SD13), each exact form and the generic patch get [`recognize`]'s
/// answer to the bit where that is one of those, and `None` for a cone or a torus; the cone
/// and the torus charge less of the budget, the rest the same.
#[test]
fn up_to_a_cylinder_is_recognize_without_the_cone_and_torus() {
    let mut cases: Vec<(&'static str, Surface, Extent2d)> = exact_cases()
        .into_iter()
        .map(|(name, s, over)| {
            let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
            (name, n, over_n)
        })
        .collect();
    let (g, over_g) = generic();
    cases.push(("generic", g, over_g));
    for (name, n, over) in cases {
        for a in [1e-6, 1e-3] {
            let (mut all_b, mut up_b) = (Budget::unlimited(), Budget::unlimited());
            let all = recognize(&n, &over, acc(a), &mut all_b, &Stop::new()).unwrap();
            let up = recognize_kinds(
                &n,
                &over,
                acc(a),
                RecognizeKinds::UpToCylinder,
                &mut up_b,
                &Stop::new(),
            )
            .unwrap();
            let kept = all.clone().filter(|r| {
                matches!(
                    r.surface,
                    Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
                )
            });
            assert_eq!(up, kept, "{name} at {a}");
            if let (Some(u), Some(k)) = (&up, &kept) {
                assert_eq!(u.deviation.mm().to_bits(), k.deviation.mm().to_bits());
            }
            // A cone or a torus proved costs its certificate; the generic patch's cone and
            // torus are refuted by the first samples, which charge nothing more.
            match name {
                "cone" | "torus" => assert!(up_b.used() < all_b.used(), "{name} at {a}"),
                _ => assert_eq!(up_b.used(), all_b.used(), "{name} at {a}"),
            }
        }
    }
    // A whole torus, closed both ways, as the split's tool writes it.
    let t = Torus::new(tilted(), mm(6.0), mm(2.0), Sense::Forward).unwrap();
    let d = Surface::Torus(t).domain();
    let span = |p: &scx_num::domain::ParamDomain| match *p {
        scx_num::domain::ParamDomain::Periodic { period, base, .. } => (base, base + period),
        _ => panic!("a torus is periodic both ways"),
    };
    let (n, over) = nurbs(t.to_nurbs(&ext(span(&d.u), span(&d.v))).unwrap());
    let all = rec(&n, &over, 1e-6).unwrap();
    assert!(matches!(all.surface, Surface::Torus(_)));
    let up = recognize_kinds(
        &n,
        &over,
        acc(1e-6),
        RecognizeKinds::UpToCylinder,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(up, None);
}

/// Asked only for a plane ([`RecognizeKinds::Plane`], the crossing check's flat faces, row
/// `PF2832`), each exact form and the generic patch get [`recognize`]'s answer to the bit
/// where that is a plane, with its certified deviation, and `None` for every other kind; a
/// plane charges the same budget, the first kind tried.
#[test]
fn a_plane_alone_is_recognize_kept_to_planes() {
    let mut cases: Vec<(&'static str, Surface, Extent2d)> = exact_cases()
        .into_iter()
        .map(|(name, s, over)| {
            let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
            (name, n, over_n)
        })
        .collect();
    let (g, over_g) = generic();
    cases.push(("generic", g, over_g));
    for (name, n, over) in cases {
        for a in [1e-6, 1e-3] {
            let (mut all_b, mut flat_b) = (Budget::unlimited(), Budget::unlimited());
            let all = recognize(&n, &over, acc(a), &mut all_b, &Stop::new()).unwrap();
            let flat = recognize_kinds(
                &n,
                &over,
                acc(a),
                RecognizeKinds::Plane,
                &mut flat_b,
                &Stop::new(),
            )
            .unwrap();
            let kept = all
                .clone()
                .filter(|r| matches!(r.surface, Surface::Plane(_)));
            assert_eq!(flat, kept, "{name} at {a}");
            if let (Some(f), Some(k)) = (&flat, &kept) {
                assert_eq!(f.deviation.mm().to_bits(), k.deviation.mm().to_bits());
                assert_eq!(flat_b.used(), all_b.used(), "{name} at {a}");
            }
            assert_eq!(name == "plane", flat.is_some(), "{name} at {a}");
        }
    }
}

/// `n` (one span of degree 1 along v) with the weights of its first line along v scaled by
/// `sqrt(r)` and of its last by `1 / sqrt(r)`: the same surface, its pace along v crushed
/// toward the start.
fn reweighted(n: &NurbsSurface<3>, r: f64) -> NurbsSurface<3> {
    let cols = n.points().ncols();
    assert_eq!(cols, 2);
    let w = n
        .weights()
        .unwrap()
        .points()
        .iter()
        .enumerate()
        .map(|(k, w)| {
            if k % cols == 0 {
                w * r.sqrt()
            } else {
                w / r.sqrt()
            }
        })
        .collect();
    NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        n.points().clone(),
        Some(Net::new(n.points().nrows(), cols, w).unwrap()),
    )
    .unwrap()
}

/// The exact rational cylinder and cone reweighted along their rulings (a Mobius
/// reparametrisation, row `PF1835`) are the same kinds, sizes to `1e-9`, deviation within
/// rounding, facing the way the unweighted forms' recognitions face. On main the cylinder was
/// missed from a scale of about `1e10` (its certificate's bound grew as the scale squared,
/// and from `1e13` no sample gave a candidate). The scales go past what a file may write
/// (`1e9` a number) to show none is a limit here.
#[test]
fn a_reweighted_cylinder_or_cone_is_still_recognised() {
    for (name, s, over) in exact_cases() {
        if !matches!(s, Surface::Cylinder(_) | Surface::Cone(_)) {
            continue;
        }
        let base = s.to_nurbs(&over).unwrap();
        let (plain, over_n) = nurbs(base.clone());
        let first = rec(&plain, &over_n, 1e-6).unwrap();
        for r in [1e2, 1e4, 1e8, 1e10, 1e13, 1e16, 1e20, 1e30] {
            let (n, over_n) = nurbs(reweighted(&base, r));
            let got = rec(&n, &over_n, 1e-6).unwrap_or_else(|| panic!("{name} {r:e}: None"));
            assert!(
                same_kind(&got.surface, &s),
                "{name} {r:e}: {:?}",
                got.surface
            );
            let size = |s: &Surface| match s {
                Surface::Cylinder(k) => k.radius().mm(),
                Surface::Cone(k) => k.half_angle(),
                _ => f64::NAN,
            };
            assert!(
                (size(&got.surface) - size(&s)).abs() <= 1e-9,
                "{name} {r:e}"
            );
            assert!(
                got.deviation.mm() <= 1e-12,
                "{name} {r:e}: {:?}",
                got.deviation
            );
            if r <= 1e8 {
                check(&n, &over_n, &got, 1e-6);
            }
            // the same side out as the unweighted form's
            let p = plain.point(over_n.mid());
            let (_, a) = foot_normal(&got.surface, p);
            let (_, b) = foot_normal(&first.surface, p);
            assert!(a.dot(b) > 0.0, "{name} {r:e}");
        }
    }
}

/// A cone of a small angle as NURBS: a cylinder where the accuracy covers its radius range,
/// a cone where it does not.
#[test]
fn small_cone_nurbs() {
    let s = Surface::Cone(Cone::new(tilted(), mm(5.0), 1e-5, Sense::Forward).unwrap());
    let (n, over) = nurbs(s.to_nurbs(&ext((0.0, 0.3), (0.0, 10.0))).unwrap());
    let r = rec(&n, &over, 1e-3).unwrap();
    assert!(matches!(r.surface, Surface::Cylinder(_)), "{:?}", r.surface);
    check(&n, &over, &r, 1e-3);
    let r = rec(&n, &over, 1e-7).unwrap();
    assert!(matches!(r.surface, Surface::Cone(_)), "{:?}", r.surface);
    check(&n, &over, &r, 1e-7);
}

/// Row PF1738: an exact rational cone over a narrow turn (12 degrees, a rib's side as a
/// revolve makes it) is recognised about its own axis to rounding: the axis is
/// read in closed form from the rows' arcs, where a fit over so narrow a patch places it only
/// to the accuracy (a cone's axis came back 7e-9 off, so a round beside a coaxial frustum was
/// no torus).
#[test]
fn a_narrow_rational_cone_keeps_its_axis_to_rounding() {
    let on_x = frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let narrow = ext((-6f64.to_radians(), 6f64.to_radians()), (18.0, 26.7));
    {
        let s = Surface::Cone(Cone::new(on_x, mm(28.5), 0.507, Sense::Forward).unwrap());
        let (n, over) = nurbs(s.to_nurbs(&narrow).unwrap());
        let r = rec(&n, &over, 1e-6).unwrap();
        assert!(same_kind(&r.surface, &s), "{:?}", r.surface);
        let Surface::Cone(c) = &r.surface else {
            panic!("{:?}", r.surface);
        };
        let f = *c.frame();
        let o = f.origin();
        assert!((o.y * o.y + o.z * o.z).sqrt() <= 1e-12 * 60.0, "{o:?}");
        assert!(
            f.z().as_vec().cross(Vec3::new(1.0, 0.0, 0.0)).length() <= 1e-14,
            "{f:?}"
        );
        check(&n, &over, &r, 1e-6);
    }
}

/// A rational cylinder with one control point moved: recognised within an accuracy above the
/// move, refuted below it.
#[test]
fn bumped_cylinder() {
    let s = Surface::Cylinder(Cylinder::new(tilted(), mm(2.5), Sense::Forward).unwrap());
    let base = s.to_nurbs(&ext((0.2, 1.5), (-1.0, 4.0))).unwrap();
    for (bump, a, found) in [(1e-9, 1e-6, true), (1e-3, 1e-6, false)] {
        let mut pts = base.points().points().to_vec();
        let mid = pts.len() / 2;
        pts[mid][0] += bump;
        let rows = base.points().nrows();
        let cols = base.points().ncols();
        let n = NurbsSurface::new(
            base.knot_vector(ParamAxis::U).clone(),
            base.knot_vector(ParamAxis::V).clone(),
            Net::new(rows, cols, pts).unwrap(),
            base.weights().cloned(),
        )
        .unwrap();
        let (n, over) = nurbs(n);
        let r = rec(&n, &over, a);
        assert_eq!(r.is_some(), found, "bump {bump}: {r:?}");
        if let Some(r) = r {
            assert!(matches!(r.surface, Surface::Cylinder(_)));
            check(&n, &over, &r, a);
        }
    }
}

// ---------------------------------------------------------------- non-rational forms

/// The cubic Bezier arc of a quarter turn from `a`: control points `(x, y)`.
fn arc(a: f64) -> [(f64, f64); 4] {
    let k = 0.552_284_749_830_793_4;
    let (c, s) = (fmath::cos(a), fmath::sin(a));
    let rot = |x: f64, y: f64| (c * x - s * y, s * x + c * y);
    [rot(1.0, 0.0), rot(1.0, k), rot(k, 1.0), rot(0.0, 1.0)]
}

fn bezier(points: Vec<[f64; 3]>, du: usize, dv: usize) -> (Surface, Extent2d) {
    let kv = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let f = tilted();
    let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
    let world = points
        .into_iter()
        .map(|p| {
            let w = o + x * p[0] + y * p[1] + z * p[2];
            [w.x, w.y, w.z]
        })
        .collect();
    nurbs(
        NurbsSurface::new(
            kv(du),
            kv(dv),
            Net::new(du + 1, dv + 1, world).unwrap(),
            None,
        )
        .unwrap(),
    )
}

/// Non-rational quarter-turn approximations of a cylinder, a sphere zone and a torus (radial
/// error about `2.7e-4` of the radius): the kind within an accuracy above the error, nothing
/// within one below it.
#[test]
fn polynomial_approximations() {
    let d = arc(0.3);
    let (r, big) = (2.0, 6.0);
    let cyl: Vec<[f64; 3]> = d
        .iter()
        .flat_map(|&(x, y)| [[r * x, r * y, -1.0], [r * x, r * y, 3.0]])
        .collect();
    let m = arc(-FRAC_PI_2 / 2.0);
    let sph: Vec<[f64; 3]> = d
        .iter()
        .flat_map(|&(x, y)| m.map(|(c, s)| [r * c * x, r * c * y, r * s]))
        .collect();
    let tor: Vec<[f64; 3]> = d
        .iter()
        .flat_map(|&(x, y)| arc(0.2).map(|(c, s)| [(big + r * c) * x, (big + r * c) * y, r * s]))
        .collect();
    for (name, s, kind) in [
        ("cylinder", bezier(cyl, 3, 1), "Cylinder"),
        ("sphere", bezier(sph, 3, 3), "Sphere"),
        ("torus", bezier(tor, 3, 3), "Torus"),
    ] {
        let (s, over) = s;
        let r = rec(&s, &over, 0.01).unwrap_or_else(|| panic!("{name}: None"));
        assert!(
            format!("{:?}", r.surface).starts_with(kind),
            "{name}: {:?}",
            r.surface
        );
        let seen = check(&s, &over, &r, 0.01);
        assert!(seen > 1e-4, "{name}: {seen}");
        assert!(rec(&s, &over, 1e-5).is_none(), "{name}");
        // Near the error: whatever is proved holds at every sample, and twice the first
        // fit's sampled distance is proved.
        for f in [0.25, 0.4, 0.5, 0.6, 0.75, 1.0, 1.5, 2.0] {
            let a = f * seen;
            let r = rec(&s, &over, a);
            println!(
                "{name}: {f} x {seen:.3e}: {:?}",
                r.as_ref().map(|r| r.deviation.mm())
            );
            match r {
                Some(r) => {
                    check(&s, &over, &r, a);
                }
                None => assert!(f < 2.0, "{name}: 2x None"),
            }
        }
    }
}

/// A low wall swept along a straight line is its cylinder, though it lies within the accuracy of a
/// ball too (row PF11638); a strip as low, cut from a ball of the same radius, is that ball.
#[test]
fn a_low_straight_wall_is_no_ball_and_a_low_strip_of_a_ball_is() {
    let r = 2.0;
    let d = arc(0.3);
    for low in [0.05, 0.1, 0.2, 0.3] {
        let wall = d
            .iter()
            .flat_map(|&(x, y)| [[r * x, r * y, 0.0], [r * x, r * y, low]])
            .collect();
        // the same wall as a cubic both ways: its rulings are straight, their degree is not one
        let raised = d
            .iter()
            .flat_map(|&(x, y)| [0.0, 1.0, 2.0, 3.0].map(|k| [r * x, r * y, low * k / 3.0]))
            .collect();
        // the meridian from one height to the other, as a cubic
        let half = fmath::asin(0.5 * low / r);
        let k = 4.0 / 3.0 * fmath::tan(0.5 * half);
        let (c, s) = (fmath::cos(half), fmath::sin(half));
        let m = [
            (c, -s),
            (c + k * s, k * c - s),
            (c + k * s, s - k * c),
            (c, s),
        ];
        let strip = d
            .iter()
            .flat_map(|&(x, y)| m.map(|(c, s)| [r * c * x, r * c * y, r * s]))
            .collect();
        for (name, (s, over), kind) in [
            ("wall", bezier(wall, 3, 1), "Cylinder"),
            ("raised wall", bezier(raised, 3, 3), "Cylinder"),
            ("strip", bezier(strip, 3, 3), "Sphere"),
        ] {
            let r = rec(&s, &over, 0.01).unwrap_or_else(|| panic!("{name} {low}: None"));
            assert!(
                format!("{:?}", r.surface).starts_with(kind),
                "{name} {low}: {:?}",
                r.surface
            );
            check(&s, &over, &r, 0.01);
        }
    }
}

// ---------------------------------------------------------------- rejects and errors

/// A bicubic patch of no kind.
fn generic() -> (Surface, Extent2d) {
    let mut pts = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (i as f64, j as f64);
            let z = 0.3 * fmath::sin(x * y) + 0.2 * (x - 1.5) * (x - 1.5) - 0.15 * y * y * y / 9.0
                + 0.05 * x * y * y;
            pts.push([x, y, z]);
        }
    }
    bezier(pts, 3, 3)
}

#[test]
fn generic_nurbs_rejected() {
    let (s, over) = generic();
    for a in [1e-6, 1e-3, 1e-2] {
        assert!(rec(&s, &over, a).is_none(), "{a}");
    }
}

#[test]
fn budget_stop_and_extent() {
    let s = exact_cases()[2].1.clone();
    let (n, over) = nurbs(s.to_nurbs(&ext((0.2, 3.5), (-1.0, 4.0))).unwrap());
    assert!(matches!(
        recognize(&n, &over, acc(1e-6), &mut Budget::new(3), &Stop::new()),
        Err(SurfaceError::Exhausted(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        recognize(&n, &over, acc(1e-6), &mut Budget::unlimited(), &stop),
        Err(SurfaceError::Stopped)
    ));
    let outside = ext((-10.0, 100.0), (-1.0, 4.0));
    assert!(
        recognize(
            &n,
            &outside,
            acc(1e-6),
            &mut Budget::unlimited(),
            &Stop::new()
        )
        .is_err()
    );
}

// ------------------------------------------------------- ported from the pin (81 §9)
//
// Pin tests research 81 sorted as real gaps (`surface/cone/p2.rs`, `surface/torus.rs`,
// `tests/far_sphere_recognised.rs`, `tests/recognise_analytic.rs`), each asserted against the
// kind it was made from, not against the pin's numbers.

/// The rational surface with homogeneous rows `(x w, y w, z w, w)`, degree `du` in u over
/// `ku` and `dv` in v over `kv`.
fn homogeneous(
    rows: &[Vec<[f64; 4]>],
    (du, ku): (usize, Vec<f64>),
    (dv, kv): (usize, Vec<f64>),
) -> (Surface, Extent2d) {
    let (r, c) = (rows.len(), rows[0].len());
    let pts: Vec<[f64; 3]> = rows.iter().flatten().map(|h| [h[0], h[1], h[2]]).collect();
    let ws: Vec<f64> = rows.iter().flatten().map(|h| h[3]).collect();
    nurbs(
        NurbsSurface::from_homogeneous(
            KnotVector::new(du, ku).unwrap(),
            KnotVector::new(dv, kv).unwrap(),
            Net::new(r, c, pts).unwrap(),
            Net::new(r, c, ws).unwrap(),
        )
        .unwrap(),
    )
}

/// The cylinder `r` recognises: its axis parallel to `along` within `1e-12`, its radius
/// `radius` within what an arc of half-angle `half` fixes at the accuracy (`2 a / (1 - cos
/// half)`: a larger change moves the arc's middle off its ends by more than `2 a`), and every
/// sampled point within the proved deviation.
fn assert_cylinder(
    name: &str,
    n: &Surface,
    over: &Extent2d,
    a: f64,
    along: Vec3,
    radius: Option<(f64, f64)>,
) {
    let r = rec(n, over, a).unwrap_or_else(|| panic!("{name}: None"));
    let Surface::Cylinder(k) = &r.surface else {
        panic!("{name}: {:?}", r.surface);
    };
    let tilt = k.frame().z().cross(*along.normalized().unwrap()).length();
    assert!(tilt <= 1e-12, "{name}: axis tilt {tilt:e}");
    if let Some((radius, half)) = radius {
        let dr = (k.radius().mm() - radius).abs();
        let fixed = a + 2.0 * a / (1.0 - fmath::cos(half));
        assert!(
            dr <= fixed,
            "{name}: radius {} vs {radius} (to {fixed:e})",
            k.radius().mm()
        );
    }
    check(n, over, &r, a);
}

/// Short rational arcs swept straight, as files and the app carry them (pin #13536, #16488,
/// #17462): each is the cylinder of its arc, with the sweep's axis, at an accuracy well below
/// the arc's sagitta (so a plane cannot answer). The arcs run from 0.005 to 9 degrees.
#[test]
fn short_extruded_arcs_are_their_cylinders() {
    // #17462: 0.005 degrees of radius 88, swept 53 along -y (sagitta 9e-8).
    let w = 0.999_999_998_985_303_8;
    let wall = |y: f64, ym: f64| {
        vec![
            [4.770_516_121_717_348, y, 58.638_980_067_614_24, 1.0],
            [4.774_450_686_714_966, ym, 58.639_563_676_146_95, w],
            [4.778_385_209_010_169, y, 58.640_147_758_206_49, 1.0],
        ]
    };
    let rows = [
        wall(-29.0, -28.999_999_970_573_803),
        wall(-82.0, -81.999_999_916_794_9),
    ];
    // The rows are v here (degree 1), the arc u (degree 2): transpose.
    let t: Vec<Vec<[f64; 4]>> = (0..3).map(|i| vec![rows[0][i], rows[1][i]]).collect();
    let knot = 0.0079;
    let (n, over) = homogeneous(
        &t,
        (2, vec![0.0, 0.0, 0.0, knot, knot, knot]),
        (1, vec![0.0, 0.0, 53.0, 53.0]),
    );
    // A sagitta of 9e-8 does not fix the radius to the accuracy (88.29598 to rounding of
    // the file's numbers): the form's points on the cylinder are the check, as the pin's.
    assert_cylinder(
        "17462",
        &n,
        &over,
        1e-8,
        Vec3::Y,
        Some((88.0, 0.0025_f64.to_radians())),
    );

    // #13536: 0.156 rad of radius 40 about (-133.12..., -163.5), along z from -1 to 93.
    let w = 0.996_964_674_751_439_2;
    let cols = [
        (-133.123_690_735_372_72, -203.5, 1.0),
        (-129.605_407_717_687_06, -202.882_311_311_917_87, w),
        (-126.914_177_375_687_37, -203.015_085_016_179_46, 1.0),
    ];
    let t: Vec<Vec<[f64; 4]>> = cols
        .iter()
        .map(|&(x, y, w)| vec![[x, y, -w, w], [x, y, 93.0 * w, w]])
        .collect();
    let knot = 6.234_728_055_932_869;
    let (n, over) = homogeneous(
        &t,
        (2, vec![0.0, 0.0, 0.0, knot, knot, knot]),
        (1, vec![0.0, 0.0, 94.0, 94.0]),
    );
    assert_cylinder("13536", &n, &over, 1e-8, Vec3::Z, Some((40.0, 0.078)));

    // #16488: radius 201 over 0.046 degrees, along x from -95 to 5; once alone and once
    // followed by a 0.7 rad segment.
    let (radius, start) = (201.0_f64, 1.234_f64);
    let (cy, cz) = (-107.916_728_995_484_4, 248.198_661_548_332_04);
    let on = |a: f64, r: f64| (cy + r * fmath::cos(a), cz + r * fmath::sin(a));
    let short = 0.046_f64.to_radians();
    for sweeps in [vec![short], vec![short, 0.7]] {
        let mut arc = vec![(on(start, radius), 1.0)];
        let mut knots = vec![0.0; 3];
        let mut at = start;
        for sweep in &sweeps {
            let w = fmath::cos(0.5 * sweep);
            arc.push((on(at + 0.5 * sweep, radius / w), w));
            at += sweep;
            arc.push((on(at, radius), 1.0));
            knots.extend([(at - start) * radius; 2]);
        }
        knots.truncate(knots.len() - 2);
        knots.extend([(at - start) * radius; 3]);
        let t: Vec<Vec<[f64; 4]>> = arc
            .into_iter()
            .map(|((y, z), w)| vec![[-95.0 * w, y * w, z * w, w], [5.0 * w, y * w, z * w, w]])
            .collect();
        let (n, over) = homogeneous(&t, (2, knots), (1, vec![0.0, 0.0, 100.0, 100.0]));
        assert_cylinder(
            "16488",
            &n,
            &over,
            1e-8,
            Vec3::X,
            Some((radius, 0.5 * sweeps.iter().sum::<f64>())),
        );
    }

    // Two end arcs of a short cylinder (radius 300, 0.1 degrees) that differ by two ulps at
    // one control point: the same circle within rounding, so the same cylinder.
    let (radius, half, start) = (300.0, 0.0009_f64, -0.4);
    let weight = fmath::cos(half);
    let mut rows = Vec::new();
    for y in [0.0, -80.0] {
        let mut row = Vec::new();
        for (i, (angle, w)) in [
            (start, 1.0),
            (start + half, weight),
            (start + 2.0 * half, 1.0),
        ]
        .into_iter()
        .enumerate()
        {
            let mut x = 10.0 + radius * fmath::cos(angle) / w;
            let z = 30.0 + radius * fmath::sin(angle) / w;
            if y < 0.0 && i == 1 {
                x = x.next_up().next_up();
            }
            row.push([x * w, y * w, z * w, w]);
        }
        rows.push(row);
    }
    let (n, over) = homogeneous(
        &rows,
        (1, vec![0.0, 0.0, 80.0, 80.0]),
        (2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
    );
    assert_cylinder(
        "rounded ends",
        &n,
        &over,
        1e-8,
        Vec3::Y,
        Some((radius, half)),
    );
}

/// The kind's exact rational form over `over` is recognised as that kind with its sizes
/// within `size_tol` and its frame's origin within `at_tol`.
fn assert_found(name: &str, s: &Surface, over: Extent2d, a: f64, size_tol: f64, at_tol: f64) {
    let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
    let r = rec(&n, &over_n, a).unwrap_or_else(|| panic!("{name}: None"));
    assert!(same_kind(&r.surface, s), "{name}: {:?}", r.surface);
    check(&n, &over_n, &r, a);
    let sizes = |s: &Surface| match s {
        Surface::Sphere(k) => (vec![k.radius().mm()], k.frame().origin()),
        Surface::Cylinder(k) => (vec![k.radius().mm()], k.frame().origin()),
        Surface::Torus(k) => (vec![k.major().mm(), k.minor().mm()], k.frame().origin()),
        _ => panic!("{name}: {s:?}"),
    };
    let ((got, o), (want, o0)) = (sizes(&r.surface), sizes(s));
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() <= size_tol, "{name}: size {g} vs {w}");
    }
    let off = o - o0;
    // A cylinder's origin may slide along its axis.
    let off = match &r.surface {
        Surface::Cylinder(k) => off - *k.frame().z() * off.dot(*k.frame().z()),
        _ => off,
    };
    assert!(
        off.length() <= at_tol,
        "{name}: centre off by {:e}",
        off.length()
    );
}

/// Tori the pin once missed (#1470, #1471 and its far, thin and short-sweep cases): each
/// exact form is its torus, the radii to `1e-9`.
#[test]
fn hard_tori_are_found_with_their_radii() {
    let turned = |o: [f64; 3]| frame(o, [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]);
    let torus = |o, big: f64, small: f64| {
        Surface::Torus(Torus::new(turned(o), mm(big), mm(small), Sense::Forward).unwrap())
    };
    // The tube a whole turn from its bottom (v = -1/4): the major radius is 13.1934, not
    // the distance to a tube point.
    assert_found(
        "tube from the bottom",
        &torus([80.0, 0.0, 0.0], 13.1934, 1.25),
        ext((0.0, 0.25), (-0.25, 0.75)),
        1e-6,
        1e-9,
        1e-9,
    );
    // A thin tube far up the z axis, a quarter sweep, the whole tube.
    assert_found(
        "thin and far",
        &torus([0.0, 0.0, 1000.0], 0.3, 0.05),
        ext((0.0, 0.25), (0.0, 1.0)),
        1e-6,
        1e-9,
        1e-9,
    );
    // A small half torus far from the origin.
    assert_found(
        "small, far, half",
        &torus([197.06, 33.35, 56.318], 5.8, 0.1),
        ext((0.0, 0.5), (0.0, 1.0)),
        1e-6,
        1e-9,
        1e-9,
    );
    // A rounding short of a horn: major 0.25 + 9e-10, minor 0.25, in quarter patches.
    for (u0, v0) in [(0.0, 0.0), (0.25, 0.25), (0.5, 0.5), (0.75, 0.75)] {
        assert_found(
            "nearly a horn",
            &torus([-1.2, -1.6, 0.4], 0.25 + 9e-10, 0.25),
            ext((u0, u0 + 0.25), (v0, v0 + 0.25)),
            1e-6,
            1e-9,
            1e-9,
        );
    }
}

/// A torus swept by 1e-4 rad about its axis (near-parallel iso planes) is found, its
/// deviation proved within the accuracy.
#[test]
fn a_short_sweep_torus_is_found() {
    let s = Surface::Torus(Torus::new(tilted(), mm(5.8), mm(0.1), Sense::Forward).unwrap());
    let sweep = 1e-4 / std::f64::consts::TAU;
    let (n, over) = nurbs(s.to_nurbs(&ext((0.1, 0.1 + sweep), (0.0, 0.5))).unwrap());
    let r = rec(&n, &over, 1e-6).expect("found");
    check(&n, &over, &r, 1e-6);
}

/// Spheres of radius 1e-3 to 1e3, centred up to 1e7 from the origin on a turned frame, are
/// found from their exact forms, with the centre and radius within the coordinates'
/// rounding scaled by the condition of a fit over the patch.
#[test]
fn far_spheres_are_found_on_their_own_numbers() {
    for r in [1e-3, 1.0, 1e3] {
        for far in [0.0, 1e4, 1e7] {
            let o = [far, -0.6 * far, 0.3 * far];
            let s = Surface::Sphere(
                Sphere::new(
                    frame(o, [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]),
                    mm(r),
                    Sense::Forward,
                )
                .unwrap(),
            );
            // The coordinates' rounding, relative to the patch's size.
            let ulp = f64::EPSILON * (far + r);
            let a = (1e-6 * r).max(1e3 * ulp);
            let tol = 1e3 * ulp + 1e-9 * r;
            assert_found(
                &format!("r {r} at {far}"),
                &s,
                ext((0.05, 0.3), (0.3, 0.7)),
                a,
                tol,
                tol,
            );
        }
    }
}

/// A sphere whose form runs through both poles, and a cylinder's revolved form far from
/// the origin, are their kinds.
#[test]
fn whole_forms_and_far_cylinders() {
    let s = Surface::Sphere(
        Sphere::new(
            frame([20.0, 30.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(4.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    assert_found(
        "pole to pole",
        &s,
        ext((0.0, 0.5), (0.0, 1.0)),
        1e-6,
        1e-8,
        1e-8,
    );
    let o = [1e3, -2e3, 3e3];
    let c = Surface::Cylinder(
        Cylinder::new(
            frame(o, [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]),
            mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let at = 1e-9 * (1.0 + 3742.0);
    assert_found(
        "far cylinder",
        &c,
        ext((0.0, 1.0), (-2.0, 6.0)),
        1e-6,
        1e-9,
        at,
    );
}

/// A sphere's rational form far from the origin is its sphere, and the same form with one
/// control point moved by 1e-3 is not, at every distance to 1e6 (the pin's
/// `far_sphere_recognised::a_form_or_label_1e3_off_is_refused_to_1e6`: the accuracy asked is
/// the coordinates' rounding at that distance, far below the move).
#[test]
fn a_far_sphere_form_moved_by_a_millimetre_is_refused() {
    for far in [0.0, 1e3, 1e4, 1e5, 1e6] {
        let o = [far, far, far + 10.0];
        let s = Surface::Sphere(
            Sphere::new(
                frame(o, [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]),
                mm(2.5),
                Sense::Forward,
            )
            .unwrap(),
        );
        let base = s.to_nurbs(&ext((0.05, 0.3), (0.3, 0.7))).unwrap();
        let a = (1e-6f64 * 2.5).max(1e3 * f64::EPSILON * (far + 2.5));
        let (exact, over) = nurbs(base.clone());
        assert!(rec(&exact, &over, a).is_some(), "exact form at {far}");
        let mut pts = base.points().points().to_vec();
        let mid = pts.len() / 2;
        pts[mid][0] += 1e-3;
        let moved = NurbsSurface::new(
            base.knot_vector(ParamAxis::U).clone(),
            base.knot_vector(ParamAxis::V).clone(),
            Net::new(base.points().nrows(), base.points().ncols(), pts).unwrap(),
            base.weights().cloned(),
        )
        .unwrap();
        let (moved, over) = nurbs(moved);
        let r = rec(&moved, &over, a);
        assert!(r.is_none(), "moved form at {far}: {r:?}");
    }
}

/// The procedural revolution of `g` over `range` about the line through `o` along `z`.
fn revolution(g: scx_surface::Generator, range: (f64, f64), o: Point3, z: Vec3) -> Surface {
    let r = scx_surface::Revolution::from_generator(
        &g,
        scx_num::extent1d::Extent1d::new(range.0, range.1).unwrap(),
        o,
        z.normalized().unwrap(),
    )
    .unwrap();
    Surface::Procedural(std::sync::Arc::new(
        scx_surface::Procedural::new(r).unwrap(),
    ))
}

/// The distance from `p` to the axis through `o` along the unit `z`, and its height.
fn about(p: Point3, o: Point3, z: Vec3) -> (f64, f64) {
    let w = p - o;
    let h = w.dot(z);
    ((w - z * h).length(), h)
}

/// Row PF1766: a revolved line coplanar with its axis is its cone, read from the definition:
/// the axis is the revolution's to the bit, every point of the revolution is on the cone, and
/// the normals agree. A line parallel to the axis is its cylinder.
#[test]
fn a_revolved_line_is_its_cone_on_the_revolution_s_own_axis() {
    let o = Point3::new(1.5, -2.0, 0.7);
    let z = Vec3::new(0.3, -0.4, 0.86).normalized().unwrap().as_vec();
    let x = z
        .cross(Vec3::new(1.0, 0.0, 0.0))
        .normalized()
        .unwrap()
        .as_vec();
    // radius 3 at height 0, widening 0.25 per unit of height
    let g = scx_surface::Generator::Line {
        origin: o + x * 3.0,
        direction: x * 0.25 + z,
    };
    let s = revolution(g, (-2.0, 5.0), o, z);
    let over = ext((0.0, 0.25), (-2.0, 5.0));
    let found = scx_surface::recognize_revolution(&s, &over, acc(1e-9)).unwrap();
    let Surface::Cone(c) = &found.surface else {
        panic!("{:?}", found.surface)
    };
    assert!(found.deviation.mm() <= 1e-12, "{:?}", found.deviation);
    // the revolution's axis, to rounding
    assert!(c.frame().z().as_vec().cross(z).length() <= 1e-15);
    let (off, _) = about(c.frame().origin(), o, z);
    assert!(off <= 1e-14, "{off}");
    assert!((c.slope().abs() - 0.25).abs() <= 1e-15);
    for (uv, p) in grid(&s, &over, 7) {
        let (rho, h) = about(p, o, z);
        assert!((rho - (3.0 + 0.25 * h)).abs() <= 1e-13, "{rho} {h}");
        let n = s.normal(uv, ABOVE).unwrap().as_vec();
        let foot = found
            .surface
            .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .into_foot()
            .at;
        let m = found.surface.normal(foot, ABOVE).unwrap().as_vec();
        assert!(n.dot(m) > 1.0 - 1e-12, "{n:?} {m:?}");
    }
    // parallel: the cylinder of radius 3
    let g = scx_surface::Generator::Line {
        origin: o + x * 3.0,
        direction: z,
    };
    let s = revolution(g, (-2.0, 5.0), o, z);
    let found = scx_surface::recognize_revolution(&s, &over, acc(1e-9)).unwrap();
    let Surface::Cylinder(k) = &found.surface else {
        panic!("{:?}", found.surface)
    };
    assert!((k.radius().mm() - 3.0).abs() <= 1e-15);
    assert!(k.frame().z().as_vec().cross(z).length() <= 1e-15);
}

/// Row PF1766: a line skew to the axis by more than the accuracy turns to a hyperboloid, a
/// circle to a torus, a line through the axis to a double cone: none is read as a cone.
#[test]
fn a_revolved_skew_line_or_circle_is_no_cone() {
    let (o, z) = (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let skew = scx_surface::Generator::Line {
        origin: Point3::new(3.0, 1e-3, 0.0),
        direction: Vec3::new(0.25, 0.0, 1.0),
    };
    let over = ext((0.0, 0.25), (0.0, 4.0));
    let s = revolution(skew, (0.0, 4.0), o, z);
    assert_eq!(
        scx_surface::recognize_revolution(&s, &over, acc(1e-6)),
        None
    );
    // within the accuracy, the skew is in the bound
    let found = scx_surface::recognize_revolution(&s, &over, acc(2e-3)).unwrap();
    assert!(found.deviation.mm() >= 1e-3, "{:?}", found.deviation);
    let circle = scx_surface::Generator::Conic {
        origin: Point3::new(5.0, 0.0, 0.0),
        a: Vec3::new(1.0, 0.0, 0.0),
        b: Vec3::new(0.0, 0.0, 1.0),
    };
    let s = revolution(circle, (0.0, 0.25), o, z);
    assert_eq!(
        scx_surface::recognize_revolution(&s, &over, acc(1e-6)),
        None
    );
    let through = scx_surface::Generator::Line {
        origin: Point3::new(-1.0, 0.0, -1.0),
        direction: Vec3::new(1.0, 0.0, 1.0),
    };
    let s = revolution(through, (0.0, 2.0), o, z);
    assert_eq!(
        scx_surface::recognize_revolution(&s, &over, acc(1e-6)),
        None
    );
}

/// The pin's `a_label_whose_face_starts_past_its_frames_x_axis_keeps_its_numbers`
/// (solidcore#3512, `surface/face_surface/tests.rs`; `implicit::on_axis_from` and
/// `cone_conventions_on`): a cylinder or cone face whose angles do not start at its frame's x
/// axis (180 to 360 degrees, across 180, 90 to 360) is recognised as its own kind with its own
/// sizes. The pin carried the form's first meridian onto the label's frame unturned (the NIST
/// `ctc_01` file lost 51 of 61 labels so); the fit here reads no meridian. The pin's fourth
/// label is a drill point's cone, whose form has its first row on the axis: the certificate
/// bounds its pieces at the apex by their ball about it, also where the fitted apex lies a
/// rounding past the row (PF1842: over a turn from 0, or from 0.75 exactly, the radial bound
/// never held and the pieces split to the limit), so it is recognised over each range too,
/// and over the first fifth of a turn.
#[test]
fn a_cylinder_or_cone_starting_past_its_frames_x_axis_is_recognised_with_its_sizes() {
    use core::f64::consts::PI;
    let (c, s) = (0.877_582_561_890_370_8, 0.479_425_538_604_206_9);
    let turned = frame([-160.0, 45.0, 0.0], [0.0, 0.0, -1.0], [c, -s, 0.0]);
    let drill = frame(
        [30.0, -73.991_393_809_724_5, -25.0],
        [0.0, -1.0, 0.0],
        [c, 0.0, -s],
    );
    let kinds = [
        Surface::Cylinder(
            Cylinder::new(
                frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        ),
        Surface::Cylinder(Cylinder::new(turned, mm(12.5), Sense::Forward).unwrap()),
        Surface::Cone(Cone::new(turned, mm(10.0), 0.25, Sense::Forward).unwrap()),
        Surface::Cone(Cone::new(drill, mm(0.0), 1.029_744_258_676_658, Sense::Forward).unwrap()),
    ];
    for given in &kinds {
        for angles in [
            (PI, 2.0 * PI),
            (0.75 * PI, 1.25 * PI),
            (0.6 * PI, 1.4 * PI),
            (1.5 * PI, 1.9 * PI),
            (0.5 * PI, 2.0 * PI),
            (0.0, 0.4 * PI),
        ] {
            // `u` is arc length on a cylinder and turns on a cone
            let scale = match given {
                Surface::Cylinder(k) => k.radius().mm(),
                _ => 0.5 / PI,
            };
            let u = (angles.0 * scale, angles.1 * scale);
            let (n, over) = nurbs(given.to_nurbs(&ext(u, (0.0, 5.0))).unwrap());
            let r = rec(&n, &over, 1e-6)
                .unwrap_or_else(|| panic!("{given:?} over {u:?}: not recognised"));
            assert!(same_kind(&r.surface, given), "{angles:?}: {:?}", r.surface);
            check(&n, &over, &r, 1e-6);
            match (&r.surface, given) {
                (Surface::Cylinder(a), Surface::Cylinder(b)) => {
                    assert!(
                        (a.radius().mm() - b.radius().mm()).abs() <= 1e-6,
                        "{angles:?}: {a:?}"
                    );
                }
                (Surface::Cone(a), Surface::Cone(b)) => {
                    let (ha, hb) = (a.half_angle().abs(), b.half_angle().abs());
                    assert!((ha - hb).abs() <= 1e-6, "{angles:?}: {ha} for {hb}");
                }
                (got, want) => panic!("{angles:?}: {got:?} for {want:?}"),
            }
        }
    }
}

// ------------------------------------------------- the pin's wider circle fit (refine_circle)

/// The rational quadratic arc `homogeneous` on `knots` (the pin's test spline) extruded one
/// unit along z: a NURBS surface whose u rows are the arc.
fn extruded_arc(knots: &[f64], homogeneous: &[[f64; 4]]) -> Surface {
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for h in homogeneous {
        for z in [0.0, 1.0] {
            points.push([h[0] / h[3], h[1] / h[3], h[2] / h[3] + z]);
            weights.push(h[3]);
        }
    }
    let n = homogeneous.len();
    Surface::Nurbs(std::sync::Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, knots.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 2, points).unwrap(),
            Some(Net::new(n, 2, weights).unwrap()),
        )
        .unwrap(),
    ))
}

/// The pin's `a_wider_fit_must_hold_on_the_whole_trim` (`eval::sphere::refine_circle`,
/// which ops' `curve_fit::refine_circle` forwards to the app's record import): a unit
/// quarter circle with a simple knot halfway, so neither span alone fits its radius well,
/// continued past a double knot by an arc that leaves the circle's plane. The pin widens a
/// one-span circle fit to the run of simple knots inside the face's trim; scx has no
/// one-span fit to widen: `recognize` restricts the surface to the face's box and proves the
/// whole piece a cylinder there. Over the trim `[0, 1]` it is the unit cylinder about z, to
/// rounding; over `[0, 1.25]`, which holds the other arc, it is no cylinder (the pin's
/// `None`).
#[test]
fn an_extruded_arc_split_by_simple_knots_is_its_cylinder_on_its_trim() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let mid = 0.5 * (1.0 + h);
    let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.25, 1.25, 1.25];
    let points = [
        [1.0, 0.0, 0.0, 1.0],
        [mid, 0.5 * h, 0.0, mid],
        [0.5 * h, mid, 0.0, mid],
        [0.0, 1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0, 1.0],
        [0.0, 2.0, 1.0, 1.0],
    ];
    let s = extruded_arc(&knots, &points);
    let trim = ext((0.0, 1.0), (0.0, 1.0));
    let r = rec(&s, &trim, 1e-6).expect("the trimmed piece is a cylinder");
    let Surface::Cylinder(c) = &r.surface else {
        panic!("{:?}", r.surface)
    };
    assert!((c.radius().mm() - 1.0).abs() < 1e-14, "{:?}", c.radius());
    assert!(r.deviation.mm() < 1e-12, "{:?}", r.deviation);
    check(&s, &trim, &r, 1e-6);
    let wider = rec(&s, &ext((0.0, 1.25), (0.0, 1.0)), 1e-6);
    assert!(
        !matches!(
            wider.as_ref().map(|r| &r.surface),
            Some(Surface::Cylinder(_))
        ),
        "{wider:?}"
    );
}

/// The side band of an extruded rational cubic: the plan's four controls (weights `1, 1/3,
/// 1/3, 1`) at `z0` and `z1`.
fn band(plan: [(f64, f64); 4], z0: f64, z1: f64) -> (Surface, Extent2d) {
    let w = [1.0, 1.0 / 3.0, 1.0 / 3.0, 1.0];
    let rows: Vec<Vec<[f64; 4]>> = plan
        .iter()
        .zip(w)
        .map(|(&(x, y), w)| vec![[x * w, y * w, z0 * w, w], [x * w, y * w, z1 * w, w]])
        .collect();
    homogeneous(
        &rows,
        (3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        (1, vec![0.0, 0.0, 1.0, 1.0]),
    )
}

/// Asserts the normal of `r` at the foot of each of `given`'s points over `over` (a 9 x 9
/// grid) is within a sixth of a turn of `given`'s own there.
fn assert_normals_agree(name: &str, given: &Surface, over: &Extent2d, r: &Recognized) {
    for (uv, p) in grid(given, over, 9) {
        let n0 = *given.normal(uv, ABOVE).unwrap();
        let (_, n) = foot_normal(&r.surface, p);
        assert!(
            n.dot(n0) > 0.5,
            "{name}: normal {n:?} against {n0:?} at {uv:?}: {:?}",
            r.surface
        );
    }
}

/// Row `PF2065` (SolidCraft's #26882, a 0.078 x 0.058 x 0.0104 part in a file stating 0.01):
/// its side bands, vertical extruded rational cubics 0.010368 tall, lie within the stated 0.01
/// of the horizontal plane through their middle, so that plane was proved within the accuracy
/// and replaced faces whose normals are horizontal everywhere: a quarter turn. The bands'
/// normals are square to the plane's, so their sign against it is never proved and the plane
/// is refused; each band is then the sphere through its arc (its normals with the band's,
/// within the band's turn of the sphere's latitude), reversed with it when its plan runs the
/// other way. The band from the file (#27982), and two half-circle bands on its diameter.
#[test]
fn a_band_shorter_than_the_accuracy_is_not_the_plane_across_it() {
    let (x0, x1, y0, y1): (f64, f64, f64, f64) = (
        0.237549337276,
        0.287549337276,
        -0.431793911029,
        -0.489293911029,
    );
    let (z0, z1) = (-0.0025, 0.007868);
    let xc = x0 + (y0 - y1).abs();
    for plan in [
        [(x0, y0), (x1, y0), (x1, y1), (x0, y1)],
        [(x0, y0), (xc, y0), (xc, y1), (x0, y1)],
        [(x0, y1), (xc, y1), (xc, y0), (x0, y0)],
    ] {
        let (s, over) = band(plan, z0, z1);
        let r = rec(&s, &over, 0.01).unwrap();
        assert!(!matches!(r.surface, Surface::Plane(_)), "{:?}", r.surface);
        check(&s, &over, &r, 0.01);
        assert_normals_agree("band", &s, &over, &r);
    }
}

/// The stated exceptions of the side proof are recorded on the result (rows `PF2065`,
/// `Owed::SingularPiece`): a band's plane, whose normal is one vector, owes nothing; a cone
/// recognised at its own apex owes the piece it could not sign.
#[test]
fn the_side_proofs_unread_pieces_are_recorded() {
    let (s, over) = band(
        [(0.0, 0.0), (0.05, 0.0), (0.05, 0.06), (0.0, 0.06)],
        0.0,
        0.02,
    );
    let r = rec(&s, &over, 0.01).unwrap();
    assert_eq!(r.owed, Vec::<Owed>::new(), "{:?}", r.surface);
    let (c, s0) = (0.877_582_561_890_370_8, 0.479_425_538_604_206_9);
    let drill = frame(
        [30.0, -73.991_393_809_724_5, -25.0],
        [0.0, -1.0, 0.0],
        [c, 0.0, -s0],
    );
    let apex =
        Surface::Cone(Cone::new(drill, mm(0.0), 1.029_744_258_676_658, Sense::Forward).unwrap());
    for angles in [(0.0, 0.4), (0.3, 0.7), (0.0, 1.0)] {
        let (n, over) = nurbs(apex.to_nurbs(&ext(angles, (0.0, 5.0))).unwrap());
        let r = rec(&n, &over, 1e-6).unwrap_or_else(|| panic!("{angles:?}: not recognised"));
        // where the form's apex row is one point to rounding only, the strip beside it is owed too
        let mut owes = vec![Owed::SingularPiece];
        owes.extend(r.short.map(|_| Owed::RoundedPole));
        assert_eq!(r.owed, owes, "{angles:?}");
    }
}

/// `s`'s kind on its frame turned over (z reversed, x kept) in the other sense: the same
/// points, the normal the other way (the importer's `natural`, row `PF2537`).
fn other_side(s: &Surface) -> Surface {
    let turn = |f: &Frame| Frame::new(f.origin(), -f.z().as_vec(), f.x().as_vec()).unwrap();
    let other = Sense::reversed;
    match s {
        Surface::Plane(k) => Surface::Plane(Plane::new(turn(k.frame()))),
        Surface::Sphere(k) => {
            Surface::Sphere(Sphere::new(turn(k.frame()), k.radius(), other(k.sense())).unwrap())
        }
        Surface::Cylinder(k) => {
            Surface::Cylinder(Cylinder::new(turn(k.frame()), k.radius(), other(k.sense())).unwrap())
        }
        Surface::Cone(k) => Surface::Cone(
            Cone::new(
                turn(k.frame()),
                k.radius(),
                k.half_angle(),
                other(k.sense()),
            )
            .unwrap(),
        ),
        Surface::Torus(k) => Surface::Torus(
            Torus::new(turn(k.frame()), k.major(), k.minor(), other(k.sense())).unwrap(),
        ),
        other => panic!("{other:?}"),
    }
}

/// Row `PF2537`: each kind's exact rational form takes the kind's own side over its whole
/// extent, and the other side of the same points turned over; the side of the turned kind
/// is read through its sense, a cone's about its axis as the sense turns it.
#[test]
fn a_kinds_own_form_takes_its_side_over_the_extent() {
    for (name, s, over) in exact_cases() {
        let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
        let t = other_side(&s);
        for (_, pt) in grid(&n, &over_n, 5) {
            assert!(
                dist(&t, pt) < 1e-9,
                "{name}: the turned kind is off the points"
            );
        }
        let side = |e: &Surface| {
            side_of(e, &n, &over_n, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .map(|side| side.opposed)
        };
        assert_eq!(side(&s), Some(false), "{name}");
        assert_eq!(side(&t), Some(true), "{name} turned");
    }
}

/// Row `PF2537`: a strip square to a cylinder, narrower than any allowance across it, has
/// normals square to the cylinder's: no side is proved, where one point's sign is rounding.
#[test]
fn a_strip_square_to_a_cylinder_takes_no_side() {
    let cyl = Surface::Cylinder(
        Cylinder::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let d = 2.5e-7;
    let rows = vec![
        vec![[2.0 - d, 0.0, 0.0, 1.0], [2.0 - d, 0.0, 3.0, 1.0]],
        vec![[2.0 + d, 0.0, 0.0, 1.0], [2.0 + d, 0.0, 3.0, 1.0]],
    ];
    let (strip, over) = homogeneous(
        &rows,
        (1, vec![0.0, 0.0, 1.0, 1.0]),
        (1, vec![0.0, 0.0, 1.0, 1.0]),
    );
    let side = side_of(&cyl, &strip, &over, &mut Budget::unlimited(), &Stop::new());
    assert_eq!(side.unwrap(), None);
}

/// Row `PF2562`: a thin tube on a large core (major 500, minor 0.5, the shape of rig
/// booleans/23062's half torus), as its exact rational form over a half turn of the core and
/// the whole tube, takes the torus's side with nothing left unread, in few pieces: each
/// piece's field is read about the axis turned to the piece, so its box is as wide as the
/// sagitta, not the arc (about the world axes even 256 pieces along the core are wider than
/// the tube, and every piece ended singular at the last split).
#[test]
fn a_thin_tube_on_a_large_core_takes_its_side_in_few_pieces() {
    let s = Surface::Torus(Torus::new(tilted(), mm(500.0), mm(0.5), Sense::Forward).unwrap());
    let over = ext((0.0, 0.5), (0.0, 1.0));
    let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
    let t = other_side(&s);
    for (e, opposed) in [(&s, false), (&t, true)] {
        let mut budget = Budget::unlimited();
        let side = side_of(e, &n, &over_n, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(side.opposed, opposed);
        // 22,960 pieces as built; main took 541,460, each ending singular
        assert!(budget.used() < 50_000, "{} pieces", budget.used());
        assert!(side.owed.is_empty(), "{:?}", side.owed);
    }
}

/// PF3709: a sphere found from a form that turns about an axis (an exporter's rational
/// B-spline, its `u` round the axis) is framed on the form's turn, as the pin's
/// `IsNurbSurfaceSphere` frames its sphere on the form's circles: its axis the form's, its
/// seam the form's first meridian. A face a file bounds by the form's seam (an edge it uses
/// twice) then has that edge's two uses a period apart; framed about the world's `z`, they
/// lay on one meridian inside the face, a slit. Over the whole turn and over a part of it.
#[test]
fn a_sphere_found_from_a_turning_form_keeps_the_forms_seam() {
    let f = tilted();
    let s = Surface::Sphere(Sphere::new(f, mm(4.0), Sense::Forward).unwrap());
    for over in [ext((0.0, 1.0), (0.3, 0.7)), ext((0.2, 0.65), (0.55, 0.9))] {
        let (n, over_n) = nurbs(s.to_nurbs(&over).unwrap());
        let r = rec(&n, &over_n, 1e-6).unwrap();
        let Surface::Sphere(k) = &r.surface else {
            panic!("{:?}", r.surface)
        };
        let (z, x) = (k.frame().z().as_vec(), k.frame().x().as_vec());
        assert!(
            z.cross(f.z().as_vec()).length() < 1e-9,
            "{over:?}: axis {z:?}"
        );
        let (u, v) = (over_n.x_interval(), over_n.y_interval());
        let start = n.point(Point2::new(u.min(), v.min()));
        let w = start - k.frame().origin();
        let radial = w - z * w.dot(z);
        let toward = radial * (1.0 / radial.length());
        assert!(
            (toward - x).length() < 1e-9,
            "{over:?}: seam {x:?} vs {toward:?}"
        );
    }
}

/// Row `PF5973`: a net that records its period is read over a box longer than its turn, the box of a
/// face whose loops lie either side of its cut, as over the turn.
#[test]
fn a_box_past_a_nets_turn_is_read_as_the_turn() {
    let s = Surface::Sphere(Sphere::new(tilted(), mm(4.0), Sense::Forward).unwrap());
    let turn = ext((0.0, 1.0), (0.0, 1.0));
    let Surface::Nurbs(n) = nurbs(s.to_nurbs(&turn).unwrap()).0 else {
        panic!("a net")
    };
    let n = n.as_ref().clone().with_period(ParamAxis::U).unwrap();
    let n = Surface::Nurbs(std::sync::Arc::new(n));
    let past = ext((-0.030_840_203, 1.009_279_581), (0.0, 1.0));
    let (one, whole) = (rec(&n, &past, 1e-6), rec(&n, &turn, 1e-6));
    assert_eq!(one, whole);
    assert!(matches!(whole.unwrap().surface, Surface::Sphere(_)));
}

/// PF3728: a sphere cap's form whose row at the pole is collapsed to one point (an
/// exporter's rational B-spline of a cap from a pole) is still framed on the form's turn and
/// seam: the pole row has no arc, so the closed-form axis skips it, as the pin's
/// `sm_TestForIsoCircles` skips a degenerate iso curve, and reads the axis and the seam from
/// the other rows. Refusing the axis on the pole row left the world's `z` frame. Caps from
/// either pole, over the whole turn and over a part of it.
#[test]
fn a_sphere_cap_found_from_a_form_with_a_pole_row_keeps_the_forms_seam() {
    let f = tilted();
    let s = Surface::Sphere(Sphere::new(f, mm(4.0), Sense::Forward).unwrap());
    for over in [
        ext((0.0, 1.0), (0.0, 0.4)),
        ext((0.0, 1.0), (0.65, 1.0)),
        ext((0.2, 0.65), (0.0, 0.3)),
    ] {
        let form = s.to_nurbs(&over).unwrap();
        // the form has a row collapsed to the pole
        let net = form.points();
        let pole_row = (0..net.ncols()).any(|j| {
            (1..net.nrows()).all(|i| {
                let (p, q) = (net.get(i, j).unwrap(), net.get(0, j).unwrap());
                (0..3).all(|k| (p[k] - q[k]).abs() < 1e-12)
            })
        }) || (0..net.nrows()).any(|i| {
            (1..net.ncols()).all(|j| {
                let (p, q) = (net.get(i, j).unwrap(), net.get(i, 0).unwrap());
                (0..3).all(|k| (p[k] - q[k]).abs() < 1e-12)
            })
        });
        assert!(pole_row, "{over:?}: no pole row");
        let (n, over_n) = nurbs(form);
        let r = rec(&n, &over_n, 1e-6).unwrap();
        let Surface::Sphere(k) = &r.surface else {
            panic!("{:?}", r.surface)
        };
        let (z, x) = (k.frame().z().as_vec(), k.frame().x().as_vec());
        assert!(
            z.cross(f.z().as_vec()).length() < 1e-9,
            "{over:?}: axis {z:?}"
        );
        // the seam: the form's first meridian, read off the pole
        let (u, v) = (over_n.x_interval(), over_n.y_interval());
        let start = n.point(Point2::new(u.min(), 0.5 * (v.min() + v.max())));
        let w = start - k.frame().origin();
        let radial = w - z * w.dot(z);
        let toward = radial * (1.0 / radial.length());
        assert!(
            (toward - x).length() < 1e-9,
            "{over:?}: seam {x:?} vs {toward:?}"
        );
    }
}

/// PF3728: a cone net's apex row is skipped as a pole, but its point is still held to the
/// axis: an apex a little off the axis (1e-3 mm at accuracy 1e-6, inside the certified
/// deviation of the fit) must not leave the axis to the one kept circle alone, which would
/// lose the cone that the unskipped net gave.
#[test]
fn an_apex_cone_with_its_apex_off_the_axis_is_still_a_certified_cone() {
    let f = tilted();
    let c = Surface::Cone(Cone::new(f, mm(5.0), 0.5, Sense::Forward).unwrap());
    let apex = -5.0 / fmath::tan(0.5);
    let perp = f.x().as_vec();
    for over in [ext((0.0, 1.0), (apex, 0.0)), ext((0.05, 0.3), (apex, 0.0))] {
        let form = c.to_nurbs(&over).unwrap();
        let net = form.points();
        let (r, cc) = (net.nrows(), net.ncols());
        let (pole_col, l) = {
            let mut found = None;
            for j in 0..cc {
                if (1..r).all(|i| {
                    (0..3).all(|k| {
                        (net.get(i, j).unwrap()[k] - net.get(0, j).unwrap()[k]).abs() < 1e-12
                    })
                }) {
                    found = Some((true, j));
                }
            }
            for i in 0..r {
                if (1..cc).all(|j| {
                    (0..3).all(|k| {
                        (net.get(i, j).unwrap()[k] - net.get(i, 0).unwrap()[k]).abs() < 1e-12
                    })
                }) {
                    found = Some((false, i));
                }
            }
            found.expect("no apex row")
        };
        let m = 1e-3;
        let mut pts = Vec::new();
        for i in 0..r {
            for j in 0..cc {
                let p = *net.get(i, j).unwrap();
                let on = if pole_col { j == l } else { i == l };
                pts.push(if on {
                    [p[0] + perp.x * m, p[1] + perp.y * m, p[2] + perp.z * m]
                } else {
                    p
                });
            }
        }
        let moved = form.with_points(Net::new(r, cc, pts).unwrap()).unwrap();
        let (n, over_n) = nurbs(moved);
        let got = rec(&n, &over_n, 1e-6).unwrap();
        assert!(
            matches!(got.surface, Surface::Cone(_)),
            "{over:?}: {:?}",
            got.surface
        );
        assert!(
            got.deviation.mm() <= 1e-6,
            "{over:?}: deviation {:?}",
            got.deviation
        );
    }
}

/// SolidCraft's `cubic_extruded_arc` (#32365): the homogeneous quadratic quarter circle of
/// radius 7 in the x, z plane elevated to degree three (`Q0 = P0`, `Q1 = (P0 + 2 P1) / 3`,
/// `Q2 = (2 P1 + P2) / 3`, `Q3 = P2`), extruded 3 along y. `non_circular` scales the two inner
/// weights by 1.01: the ends and the symmetry stay, the inner points move off the circle.
fn cubic_extruded_arc(non_circular: bool) -> (Surface, Extent2d) {
    let r = 7.0;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let q = [
        [r, 0.0, 0.0, 1.0],
        [r * w, 0.0, r * w, w],
        [0.0, 0.0, r, 1.0],
    ];
    let mut row = [
        q[0],
        core::array::from_fn(|k| (q[0][k] + 2.0 * q[1][k]) / 3.0),
        core::array::from_fn(|k| (2.0 * q[1][k] + q[2][k]) / 3.0),
        q[2],
    ];
    if non_circular {
        row[1][3] *= 1.01;
        row[2][3] *= 1.01;
    }
    let rows: Vec<Vec<[f64; 4]>> = row
        .iter()
        .map(|&[x, y, z, w]| vec![[x, y, z, w], [x, y + 3.0 * w, z, w]])
        .collect();
    homogeneous(
        &rows,
        (3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        (1, vec![0.0, 0.0, 3.0, 3.0]),
    )
}

/// Ported from SolidCraft (#32365, `a_non_circular_symmetric_rational_cubic_extrusion_stays_a_spline`):
/// a rational cubic whose angles advance as a circle's but whose inner points are off it is no
/// cylinder; scx proves membership over the whole form, not at stations.
#[test]
fn a_non_circular_symmetric_rational_cubic_extrusion_stays_a_spline() {
    let (s, over) = cubic_extruded_arc(true);
    let r = rec(&s, &over, 1e-6);
    assert!(
        !matches!(r.as_ref().map(|r| &r.surface), Some(Surface::Cylinder(_))),
        "{r:?}"
    );
}

/// Ported from SolidCraft (#32365, `a_degree_elevated_circular_cubic_extrusion_is_its_cylinder`):
/// the degree-elevated quarter circle extruded is the cylinder of radius 7 about y.
#[test]
fn a_degree_elevated_circular_cubic_extrusion_is_its_cylinder() {
    let (s, over) = cubic_extruded_arc(false);
    assert_cylinder(
        "cubic quarter",
        &s,
        &over,
        1e-8,
        Vec3::Y,
        Some((7.0, core::f64::consts::FRAC_PI_4)),
    );
}

/// A flat net read over a box that ends a few roundings past one of its knots is the plane it
/// is, with nothing left unread (row `PF6007`): the box is a round's end cap on a block's wall
/// run on past the wall's old edge, at the knot `v = 11`. Cut there, the net has a span 5e-14
/// wide whose tangent is rounding over rounding, and no plane was recognised at any accuracy.
#[test]
fn a_flat_net_over_a_box_ending_just_past_a_knot_is_its_plane() {
    let knot = 11.000_000_000_000_01;
    let lines = |knots: [f64; 4]| {
        let [a, b, c, d] = knots;
        KnotVector::new(1, vec![a, a, b, c, d, d]).unwrap()
    };
    let (us, vs) = ([-5.5, 1.0, 11.0, 17.5], [-5.5, 1.0, knot, 17.5]);
    let points = us
        .iter()
        .flat_map(|u| vs.iter().map(move |v| [5.0, 21.0 - u, v - 1.0]))
        .collect();
    let s = Surface::Nurbs(std::sync::Arc::new(
        NurbsSurface::new(lines(us), lines(vs), Net::new(4, 4, points).unwrap(), None).unwrap(),
    ));
    for start in [
        10.999_999_999_999_957,
        10.999_999_999_999_9,
        10.999_999_999_999_998,
        10.99,
    ] {
        let r = rec(&s, &ext((7.937, 8.584), (start, 11.227)), 1e-12)
            .unwrap_or_else(|| panic!("{start}: no plane"));
        assert!(matches!(r.surface, Surface::Plane(_)), "{start}: {r:?}");
        assert!(r.owed.is_empty(), "{start}: {r:?}");
    }
}

/// A net of straight lines from `(x0, 0, 0)` to `(x0, w, 0)`, 10 mm apart up `z`, of degree 5 and two
/// spans along `z`: the first line runs `first` in `y`, the others `rest`. The first five weigh
/// `2^-28`, so the first is one point to rounding where it is some ten thousandths of a millimetre long.
fn light_rows(x0: f64, first: f64, rest: f64) -> (Surface, Extent2d) {
    let light = 1.0 / (1_u64 << 28) as f64;
    let row = |end: f64| -> Vec<[f64; 4]> {
        (0..7)
            .map(|j| {
                let w = if j < 5 { light } else { 1.0 };
                let run = if j == 0 { first } else { rest };
                [x0 * w, end * run * w, 10.0 * f64::from(j) * w, w]
            })
            .collect()
    };
    homogeneous(
        &[row(0.0), row(1.0)],
        (1, vec![0.0, 0.0, 1.0, 1.0]),
        (
            5,
            vec![
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0,
            ],
        ),
    )
}

/// Row `PF6775`: a flat net that crosses over itself. Its first line runs `2^-12` mm backwards, 49
/// times the accuracy, and the next `2^-6` forwards, so it is turned over beside the first; the first
/// line is one point to rounding. It was recognised as a plane with one side over all of it, and a
/// plane given was said to have that side. At the origin and at `x` 2000.
#[test]
fn a_net_crossing_over_itself_at_a_light_line_is_no_plane() {
    for x0 in [0.0, 2000.0] {
        let (first, rest) = (-1.0 / 4096.0, 1.0 / 64.0);
        let (s, over) = light_rows(x0, first, rest);
        let Surface::Nurbs(n) = &s else { panic!() };
        assert_eq!(n.boundary_collapsed(Boundary::VMin, 0.0), Ok(true));
        // how far it runs in `y` at `v`: its normal's side, `z` growing with `v`
        let run = |v: f64| s.point(Point2::new(1.0, v)).y - s.point(Point2::new(0.0, v)).y;
        assert!(run(0.0) == first && run(1.0 / 4096.0) < -2e-4);
        assert!(run(1.0 / 64.0) > 0.0 && run(1.0) > 0.015);
        let found = rec(&s, &over, 5e-6);
        assert_eq!(found, None, "{x0}");
        let f = frame([x0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let side = side_of(
            &Surface::Plane(Plane::new(f)),
            &s,
            &over,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(side, Ok(None), "{x0}");
        // with its first line drawn to a point it is one, with nothing left out
        let (tip, over) = light_rows(x0, 0.0, rest);
        let r = rec(&tip, &over, 5e-6).unwrap();
        assert!(matches!(r.surface, Surface::Plane(_)) && r.short.is_none());
    }
}

/// Row `PF6775`: the balls and caps whose poles are points to rounding keep their recognition, at
/// the origin and at `x` 2000, on their own side, proved but for a strip shorter than the accuracy.
#[test]
fn a_ball_with_rounded_poles_is_still_recognised() {
    let mut rounded = 0;
    for x0 in [0.0, 2000.0] {
        for r in [0.7, 4.1, 33.3] {
            for a in [1e-3, 5e-6, 1e-7] {
                for sense in [Sense::Forward, Sense::Reversed] {
                    let f = frame([x0, 0.3, -1.7], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]);
                    let ball = Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap());
                    let over = ext((0.0, 1.0), (0.0, 1.0));
                    let (n, over_n) = nurbs(ball.to_nurbs(&over).unwrap());
                    let found = rec(&n, &over_n, a);
                    let Some(found) = found else {
                        panic!("x {x0} r {r} within {a}: lost")
                    };
                    let Surface::Sphere(k) = &found.surface else {
                        panic!("{found:?}")
                    };
                    assert_eq!(k.sense(), sense, "x {x0} r {r} within {a}");
                    let owes: &[Owed] = match found.short {
                        Some(_) => &[Owed::RoundedPole],
                        None => &[],
                    };
                    assert_eq!(found.owed, owes, "x {x0} r {r} within {a}");
                    rounded += usize::from(found.short.is_some());
                }
            }
        }
    }
    assert!(rounded > 0, "no ball has a pole by rounding alone");
}

/// The patch `(u (v - e), v, 1)` over the unit square, `v` read between the `knots` across it, its rows'
/// weights `w`. Unweighted its normal is `v - e` along `z`: down below `v = e`, up above. With `flip`
/// the row that is as long as `e` is the last, `(u (1 - v - e), v, 1)`.
fn tapered(e: f64, knots: [f64; 2], w: [f64; 2], flip: bool) -> (Surface, Extent2d) {
    let row = |end: f64| -> Vec<[f64; 4]> {
        let ends = if flip { [1.0 - e, -e] } else { [-e, 1.0 - e] };
        (0..2)
            .map(|j| [end * ends[j] * w[j], j as f64 * w[j], w[j], w[j]])
            .collect()
    };
    let [a, b] = knots;
    homogeneous(
        &[row(0.0), row(1.0)],
        (1, vec![0.0, 0.0, 1.0, 1.0]),
        (1, vec![a, a, b, b]),
    )
}

/// The sign of the `z` of a [`tapered`] patch's normal at `v`: it is `(u run(v), y(v), 1)` with `y`
/// growing, so its normal is `run y'` along `z`, and `run` is where its side `u = 1` is.
fn up_at(s: &Surface, v: f64) -> f64 {
    let run = s.point(Point2::new(1.0, v)).x;
    assert!(run != 0.0, "no sign at {v}");
    run
}

/// Row `PF6664`: a side is claimed where it is proved. The patch whose row is one point only to
/// rounding is its plane, upwards, over a box that starts above the strip its normal turns over
/// in, and the sign on the strip is owed; before, it was claimed over the whole square. Where the row
/// is one point as numbers the whole square is claimed.
#[test]
fn a_side_is_claimed_short_of_a_row_that_is_one_point_to_rounding() {
    let e = f64::EPSILON;
    for flip in [false, true] {
        let (exact, whole) = tapered(0.0, [0.0, 1.0], [1.0; 2], flip);
        let r = rec(&exact, &whole, 1e-6).unwrap();
        assert!(matches!(r.surface, Surface::Plane(_)), "{:?}", r.surface);
        assert!(r.short.is_none() && r.owed.is_empty(), "{r:?}");

        let (spread, whole) = tapered(e, [0.0, 1.0], [1.0; 2], flip);
        let r = rec(&spread, &whole, 1e-6).unwrap();
        let Surface::Plane(k) = &r.surface else {
            panic!("{:?}", r.surface)
        };
        let mid = Point2::new(0.5, 0.5);
        assert_eq!(k.normal(mid).z > 0.0, up_at(&spread, 0.5) > 0.0, "{k:?}");
        assert_eq!(r.owed, [Owed::RoundedPole]);
        assert!(r.deviation.mm() < 1e-9, "{r:?}");
        let short = r.short.unwrap();
        // off the row, by a strip shorter than the accuracy; the other end is not cut
        let (near, far) = if flip {
            (1.0 - short.max().y, short.min().y)
        } else {
            (short.min().y, 1.0 - short.max().y)
        };
        assert!(near > e && near < 1e-6 && far == 0.0, "{short:?}");
        assert_eq!(short.x_interval(), whole.x_interval());
        // the proof stands on that box by itself, and does not on one that reaches the row
        let side = |over: &Extent2d| {
            let budget = &mut Budget::unlimited();
            side_of(&r.surface, &spread, over, budget, &Stop::new())
                .unwrap()
                .unwrap()
        };
        let on = side(&short);
        assert!(
            !on.opposed && on.short.is_none() && on.owed.is_empty(),
            "{on:?}"
        );
        assert!(side(&whole).short.is_some());
        // a caller that allows no strip is given no side
        let budget = &mut Budget::unlimited();
        let strict = normals_oppose(&r.surface, &spread, &whole, mm(0.0), budget, &Stop::new());
        assert_eq!(strict, Ok(None));
    }
}

/// Row `PF6664`: the box is in the caller's own parameters. The same patch with weights `2^40` and `1`
/// is read with them levelled, where the strip ends at `1/65536` at most; on the surface asked about
/// the normal turns over near `v = 2^-12`, past that, and the strip runs on to within `1e-7` of the far row.
#[test]
fn the_box_of_a_weighted_net_is_in_its_own_parameters() {
    let heavy = (1_u64 << 40) as f64;
    for flip in [false, true] {
        let w = if flip { [1.0, heavy] } else { [heavy, 1.0] };
        let (s, whole) = tapered(f64::EPSILON, [0.0, 1.0], w, flip);
        let at = |from_row: f64| if flip { 1.0 - from_row } else { from_row };
        let mostly = up_at(&s, at(0.5)) > 0.0;
        assert_ne!(up_at(&s, at(1.0 / 65536.0)) > 0.0, mostly);
        let r = rec(&s, &whole, 1e-6).unwrap();
        let Surface::Plane(k) = &r.surface else {
            panic!("{:?}", r.surface)
        };
        assert_eq!(r.owed, [Owed::RoundedPole]);
        let short = r.short.unwrap();
        let near = if flip { short.max().y } else { short.min().y };
        assert!(at(near) > 0.999 && at(near) < 1.0, "{short:?}");
        // one side from there on, the plane's, and a strip whose image is as short as was asked
        let up = k.normal(Point2::new(0.0, 0.0)).z > 0.0;
        for i in 0..=16 {
            let v = near + (at(1.0) - near) * f64::from(i) / 16.0;
            assert_eq!(up_at(&s, v) > 0.0, up, "{v}");
        }
        let (a, b) = (
            s.point(Point2::new(1.0, at(0.0))),
            s.point(Point2::new(1.0, near)),
        );
        assert!(a.distance(b) < 1e-6);
    }
}

/// Row `PF6664`: a cut the parameter cannot hold is no cut. With its knots at `2^40` the patch's
/// strip, `1/65536` wide, is lost to rounding (a step there is `2^-12`), at either end: nothing is
/// claimed, where the row was read as if the strip had been left out. At `2^20` it can be held.
#[test]
fn a_strip_lost_to_the_knots_rounding_claims_nothing() {
    for flip in [false, true] {
        let far = (1_u64 << 40) as f64;
        let (s, whole) = tapered(f64::EPSILON, [far, far + 1.0], [1.0; 2], flip);
        assert_eq!(rec(&s, &whole, 1e-6), None, "{flip}");
        let (s, whole) = tapered(0.0, [far, far + 1.0], [1.0; 2], flip);
        assert!(rec(&s, &whole, 1e-6).unwrap().short.is_none(), "{flip}");
        let near = (1_u64 << 20) as f64;
        let (s, whole) = tapered(f64::EPSILON, [near, near + 1.0], [1.0; 2], flip);
        let short = rec(&s, &whole, 1e-6).unwrap().short.unwrap();
        assert!(short != whole && short.y_length() > 0.999, "{short:?}");
    }
}

/// Row `PF6664`: a knot span that lies wholly in the strip is left out with it, not refused for having
/// no sign of its own.
#[test]
fn a_span_inside_the_strip_is_left_out_with_it() {
    let (e, k) = (f64::EPSILON, 1.0 / (1_u64 << 24) as f64);
    let row = |end: f64| -> Vec<[f64; 4]> {
        [0.0, k, 1.0].map(|v| [end * (v - e), v, 1.0, 1.0]).to_vec()
    };
    let (s, whole) = homogeneous(
        &[row(0.0), row(1.0)],
        (1, vec![0.0, 0.0, 1.0, 1.0]),
        (1, vec![0.0, 0.0, k, 1.0, 1.0]),
    );
    let r = rec(&s, &whole, 1e-6).unwrap();
    assert!(matches!(r.surface, Surface::Plane(_)), "{r:?}");
    let short = r.short.unwrap();
    assert!(short.min().y >= k && short.min().y < 1e-6, "{short:?}");
}

/// Rows `PF6664` and `PF6775`: the sign missing on a strip stays owed however near one point the row's
/// control points are. The unit patch's first line is `2^-52` mm long, and it faces down on the strip
/// that is left out, which lies in the plane as the rest does. So does a line `2^-30` mm long backwards,
/// a point to rounding for its small weight: wherever the net stands along `x`, square to its plane, its
/// side is not claimed over the whole of it.
#[test]
fn a_missing_side_is_owed_however_near_a_point_its_row_is() {
    let e = f64::EPSILON;
    let (s, whole) = tapered(e, [0.0, 1.0], [1.0; 2], false);
    let r = rec(&s, &whole, 1e-6).unwrap();
    assert!(up_at(&s, 0.5 * e) < 0.0 && up_at(&s, 0.5) > 0.0);
    assert_eq!(r.owed, [Owed::RoundedPole]);
    assert!(!r.side_reaches_ends() && r.short.unwrap().min().y > e);
    let far = (1_u64 << 20) as f64;
    for x0 in [0.0, 2000.0, far] {
        let first = -1.0 / (1_u64 << 30) as f64;
        let (s, over) = light_rows(x0, first, 1.0 / 64.0);
        let r = rec(&s, &over, 5e-6).unwrap_or_else(|| panic!("{x0}: no plane"));
        assert!(matches!(r.surface, Surface::Plane(_)), "{r:?}");
        assert_eq!(r.owed, [Owed::RoundedPole], "{x0}");
        assert!(!r.side_reaches_ends());
        let short = r.short.unwrap();
        assert!(
            short.min().y > 0.0 && short.max() == over.max(),
            "{short:?}"
        );
    }
}

/// Row `PF6664` (t2's control): a row that is one control point, its stored products each rounded once,
/// is no proof of a side. `0.1` times the weight `2.5` rounds to `0.25`, `2^-56` past the product, so the
/// flat patch's row runs that far backwards and it faces the other way beside it. The side stays
/// owed; a face that reaches the row is not on the proved side, one clear of it is. With `0.125` for
/// `0.1` the product is exact, the row is one point as numbers and the side is proved to it.
#[test]
fn a_row_of_one_point_with_rounded_products_still_owes_its_side() {
    for (p, exact) in [(0.1, false), (0.125, true)] {
        let w = 2.5;
        let (s, whole) = homogeneous(
            &[
                vec![[p, 0.0, 0.0, 1.0], [p, 1.0, 0.0, 1.0]],
                vec![[p * w, 0.0, 0.0, w], [w, w, 0.0, w]],
            ],
            (1, vec![0.0, 0.0, 1.0, 1.0]),
            (1, vec![0.0, 0.0, 1.0, 1.0]),
        );
        let Surface::Nurbs(n) = &s else {
            panic!("{s:?}")
        };
        assert_eq!(n.points().get(0, 0), n.points().get(1, 0));
        assert_eq!(n.one_point_exactly(ParamAxis::U, 0.0), exact, "{p}");
        let r = rec(&s, &whole, 1e-6).unwrap();
        assert!(matches!(r.surface, Surface::Plane(_)), "{r:?}");
        assert_eq!(r.owed.is_empty(), exact, "{r:?}");
        assert_eq!(r.side_reaches_ends(), exact);
        let trim = |from: f64| Extent2d::from_bounds(0.25, from, 0.75, 1.0);
        assert_eq!(r.side_holds(whole, || trim(0.0)), exact);
        assert_eq!(r.side_holds(whole, || None), exact);
        // a trim run past the net's other end by its rounding is read inside the net
        assert!(r.side_holds(whole, || Extent2d::from_bounds(
            0.25,
            1e-3,
            0.75,
            1.0 + 1e-12
        )));
    }
}

/// Row `PF6664`: a cone's form to its apex is still found, its sides short of no more than the apex.
#[test]
fn a_cone_with_a_rounded_apex_is_still_found() {
    let cone = Surface::Cone(Cone::new(tilted(), mm(5.0), -0.4, Sense::Forward).unwrap());
    let apex = cone.pole_lines()[0].unwrap().v;
    let (n, over) = nurbs(cone.to_nurbs(&ext((0.0, 0.9), (0.0, apex))).unwrap());
    let r = rec(&n, &over, 1e-6).expect("the cone is lost");
    assert!(same_kind(&r.surface, &cone), "{:?}", r.surface);
    check(&n, &over, &r, 1e-6);
    // each debt by itself: the strip beside the apex, and what is left beside it of the cone's own
    for owed in [Owed::SingularPiece, Owed::RoundedPole] {
        assert!(r.owed.contains(&owed), "{r:?}");
    }
}

/// Row `PF7505`: balls whose poles are points by rounding alone. The net's own side stays owed; the net with
/// those rows made points is proved to take the sphere's side over the whole box, both poles in one proof,
/// and lies within a rounding of the net.
#[test]
fn a_ball_with_its_rounded_poles_made_points_takes_one_side() {
    let mut repaired = 0;
    for x0 in [0.0, 2000.0] {
        for sense in [Sense::Forward, Sense::Reversed] {
            let f = frame([x0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let ball = Surface::Sphere(Sphere::new(f, mm(5.0), sense).unwrap());
            let (n, whole) = nurbs(ball.to_nurbs(&ext((0.0, 1.0), (0.0, 1.0))).unwrap());
            let (u, v) = (whole.x_interval(), whole.y_interval());
            let upper = if n.point(Point2::new(u.mid(), v.max())).z > 0.0 {
                ext((u.min(), u.max()), (v.mid(), v.max()))
            } else {
                ext((u.min(), u.max()), (v.min(), v.mid()))
            };
            for (over, poles) in [(whole, 2), (upper, 1)] {
                let case = format!("x {x0} {sense:?} {poles} poles");
                let r = rec(&n, &over, 5e-6).unwrap();
                assert_eq!(r.owed, [Owed::RoundedPole], "{case}");
                assert!(!r.side_reaches_ends(), "{case}");
                let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
                let side = repaired_side(&r.surface, &n, &over, budget, &stop)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{case}: not proved"));
                assert!(!side.opposed, "{case}");
                let mut z: Vec<f64> = side.poles.iter().map(|p| p.point.z).collect();
                z.sort_by(f64::total_cmp);
                let want: &[f64] = if poles == 2 { &[-5.0, 5.0] } else { &[5.0] };
                assert_eq!(z, want, "{case}");
                for p in &side.poles {
                    // the row's own point, not the stored row divided back
                    assert!(
                        p.made && p.point.x == x0 && p.point.y == 0.0,
                        "{case}: {p:?}"
                    );
                }
                let most = f64::EPSILON * (x0 + 5.0);
                assert!(
                    side.by.mm() > 0.0 && side.by.mm() <= most,
                    "{case}: {side:?}"
                );
                repaired += 1;
            }
        }
    }
    assert_eq!(repaired, 8);
}

/// Row `PF7505`'s controls: no repair for the flat patch whose rounded row really turns it over (its surface is no
/// sphere), for a ball run past its pole, for one whose poles need none, or for one that folds
/// beside a rounded pole.
#[test]
fn a_net_that_is_not_a_ball_but_for_rounding_is_not_repaired() {
    let mid = 0.5_f64.sqrt();
    // an eighth of a ball of `r`, its meridian's middle and last points at these distances
    let ball = |r: f64, middle: f64, last: f64| {
        let meridian = [(r, 0.0, 1.0), (middle, r, mid), (last, r, 1.0)];
        let turn = [(1.0, 0.0, 1.0), (1.0, 1.0, mid), (0.0, 1.0, 1.0)];
        let rows = turn.map(|(x, y, w)| {
            meridian
                .map(|(d, z, m)| {
                    let k = w * m;
                    [d * x * k, d * y * k, z * k, k]
                })
                .to_vec()
        });
        let k = || (2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        homogeneous(&rows, k(), k())
    };
    let at = |r: f64| {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap())
    };
    let side = |exact: &Surface, (s, over): (Surface, Extent2d)| {
        repaired_side(exact, &s, &over, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    assert!(side(&at(10.0), ball(10.0, 10.0, 0.0)).is_some());
    assert!(side(&at(8.0), ball(8.0, 8.0, 0.0)).is_none(), "exact");
    for e in [1e-17, 1e-15] {
        assert!(side(&at(8.0), ball(8.0, 8.0, -e)).is_none(), "{e}");
        assert!(side(&at(10.0), ball(10.0, 10.0, -e)).is_none(), "{e}");
    }
    assert!(side(&at(10.0), ball(10.0, -1.0, 0.0)).is_none(), "folded");

    let w = 2.5;
    let flat = homogeneous(
        &[
            vec![[0.1, 0.0, 0.0, 1.0], [0.1, 1.0, 0.0, 1.0]],
            vec![[0.1 * w, 0.0, 0.0, w], [w, w, 0.0, w]],
        ],
        (1, vec![0.0, 0.0, 1.0, 1.0]),
        (1, vec![0.0, 0.0, 1.0, 1.0]),
    );
    let plane = rec(&flat.0, &flat.1, 1e-6).unwrap();
    assert_eq!(plane.owed, [Owed::RoundedPole]);
    assert!(side(&plane.surface, flat).is_none());
}

/// Row `PF7505` (t2 1260X): a ball's net that repeats round its axis is read on its own copy: over a turn
/// that runs across the cut the repair is the whole net's, both poles once. Past an end of the
/// direction that does not repeat there is none.
#[test]
fn a_repair_is_read_across_a_periodic_cut() {
    let f = frame([2000.0, 0.3, -1.7], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]);
    let ball = Surface::Sphere(Sphere::new(f, mm(5.0), Sense::Forward).unwrap());
    let net = ball.to_nurbs(&ext((0.0, 1.0), (0.0, 1.0))).unwrap();
    let (s, d) = nurbs(net.with_stated_period(ParamAxis::U).unwrap());
    let (u, v) = (d.x_interval(), d.y_interval());
    let turn = u.length();
    let side = |over: Extent2d| {
        repaired_side(&ball, &s, &over, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let whole = side(d).unwrap();
    assert_eq!(whole.poles.len(), 2);
    let across = |k: f64, l: f64| ext((u.min() + k * turn, u.min() + l * turn), (v.min(), v.max()));
    for over in [across(0.4, 1.4), across(-0.3, 0.2), across(0.9, 1.1)] {
        let r = side(over).unwrap_or_else(|| panic!("{over:?}"));
        assert_eq!(
            (&r.poles, r.opposed, r.by),
            (&whole.poles, whole.opposed, whole.by)
        );
    }
    let past = ext((u.min(), u.max()), (v.min(), v.max() + 0.1 * v.length()));
    assert!(side(past).is_none());
}
