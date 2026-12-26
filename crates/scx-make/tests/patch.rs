// Written for solidcorex. Apache-2.0.
//! Coons and n-sided patches (research 75 MK11) judged against truth:
//!
//! - four lines give the bilinear patch exactly; a planar one has the quadrilateral's area;
//! - two arcs and two lines give the exact cylinder (proved on it), also from an arc in a
//!   non-standard rational form;
//! - each side's certificate holds against the sampled distance, a gap under the zone
//!   included; a gap past it is refused with the join;
//! - a flat regular pentagon has its closed-form area, five faces round shared inner sides
//!   proved tangent, and passes the check as a sheet;
//! - a sphere octant from three arcs has its sides on the sphere (certified) and its
//!   interior measured against the radius; each join is proved tangent, past sampling;
//! - non-planar boundaries of four to seven sides have every inner join proved tangent; a
//!   side with a corner at its middle leaves its join unproven; middles on one line are
//!   unsupported.
//! - a chamfer's patch (`coons_chamfer`) whose two far sides lie in a wall `W` has its
//!   distance from `W` the product of its near sides' (the pin's blend, in closed form), and
//!   is the plain patch where they do not.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::G1_ANGLE;
use scx_make::{
    MAX_SIDES, NSidedFaces, PatchError, PatchRefusal, PatchSide, PatchUnsupported, Tangency, coons,
    coons_chamfer, n_sided,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::certificate::{Analytic, Proof, SpanBound, on_analytic};
use scx_surface::{Cylinder, Sphere, Surface};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The arc of radius `r` about `origin` in the plane of `normal`, from `x` at angle `a0`
/// to `a1`.
fn arc(origin: Point3, normal: Vec3, x: Vec3, r: f64, a0: f64, a1: f64) -> PatchSide {
    let frame = Frame::new(origin, normal, x).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(a0, a1).unwrap(),
    )
}

/// A cubic from `a` to `b` bulging by `h` along `up`.
fn bulge(a: Point3, b: Point3, up: Vec3, h: f64) -> PatchSide {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let at = |t: f64, s: f64| (a.lerp(b, t) + up * s).to_array();
    let c = NurbsCurve::new(
        k,
        vec![
            at(0.0, 0.0),
            at(1.0 / 3.0, h),
            at(2.0 / 3.0, h),
            at(1.0, 0.0),
        ],
        None,
    )
    .unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

fn area_of(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .area
}

#[track_caller]
fn is_sheet(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Sheet);
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Point3 {
    Point3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
}

fn make_coons(sides: &[PatchSide; 4]) -> Result<scx_make::Made<scx_make::CoonsFaces>, PatchError> {
    coons(sides, &mut PlainCx::new().cx(&doc()))
}

fn make_n(sides: &[PatchSide]) -> Result<scx_make::Made<NSidedFaces>, PatchError> {
    n_sided(sides, &mut PlainCx::new().cx(&doc()))
}

fn bounded(b: SpanBound) -> f64 {
    match b {
        SpanBound::Bounded(l) => l.mm(),
        SpanBound::Unbounded => panic!("unbounded"),
    }
}

/// The largest distance, sampled, between a point of `side` and the nearest point of the
/// curve `uv(t)` of `s` (a coarse search refined by ternary search, so close to the true
/// nearest distance).
fn sampled_side(side: &PatchSide, s: &NurbsSurface<3>, uv: impl Fn(f64) -> [f64; 2]) -> f64 {
    let (a, b) = (side.interval.min(), side.interval.max());
    let mut worst: f64 = 0.0;
    for i in 0..=64 {
        let t = f64::from(i) / 64.0;
        let q = side.curve.point(a + (b - a) * t);
        // The nearest of a fine sampling of the patch's side.
        let d = |x: f64| {
            let [u, v] = uv(x.clamp(0.0, 1.0));
            at(s, u, v).distance(q)
        };
        let best = (0..=512)
            .min_by(|&i, &j| d(f64::from(i) / 512.0).total_cmp(&d(f64::from(j) / 512.0)))
            .unwrap();
        let (mut lo, mut hi) = (
            f64::from(best) / 512.0 - 1.0 / 512.0,
            f64::from(best) / 512.0 + 1.0 / 512.0,
        );
        for _ in 0..100 {
            let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if d(m1) < d(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        worst = worst.max(d(0.5 * (lo + hi)));
    }
    worst
}

/// Four lines round a skew quadrilateral: the bilinear patch, exactly.
#[test]
fn four_lines_are_the_bilinear_patch() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(4.0, 0.5, 1.0),
        p(5.0, 4.0, -1.0),
        p(0.5, 3.0, 2.0),
    ];
    let m = make_coons(&[
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ])
    .unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let want = c[0].lerp(c[1], u).lerp(c[3].lerp(c[2], u), v);
            assert!(at(&s, u, v).distance(want) < 1e-12, "{u} {v}");
        }
    }
    for b in m.faces.sides {
        assert!(bounded(b) < 1e-12, "{b:?}");
    }
    is_sheet(&m.body);
}

/// The chamfer's patch over `X, A, P, V` with `A–P` and `P–V` in the wall `z = 0` and `X`
/// off it: at `(u, v)` its height is `X–A`'s at `u` (a cubic bulging up) times `phi(v)`, `X–V`'s height over
/// `X`'s (all polynomial, so the homogeneous distance is the height). Its sides are the
/// curves. With `X` in the wall it is [`coons`]'s patch.
#[test]
fn a_chamfer_patch_is_blended_by_its_height_over_the_wall() {
    let (x, a, pp, v) = (
        p(0.0, 0.0, 1.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
    );
    let up = Vec3::new(-1.0, 0.0, 1.0);
    let sides = [
        bulge(x, a, Vec3::new(0.0, 0.0, 1.0), 0.2),
        line(a, pp),
        line(pp, v),
        bulge(v, x, up, 0.3),
    ];
    let doc = doc();
    let m = coons_chamfer(&sides, Length::from_mm(1e-9), &mut PlainCx::new().cx(&doc)).unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    // X–V at v: the cubic from V to X at 1 - v, its height the Bernstein sum
    let height = |v: f64| {
        let t = 1.0 - v;
        let s = 1.0 - t;
        let b = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t];
        let z = [0.0, 1.0 / 3.0 + 0.3, 2.0 / 3.0 + 0.3, 1.0];
        b.iter().zip(z).map(|(b, z)| b * z).sum::<f64>()
    };
    let plain = nurbs_of(&make_coons(&sides).unwrap().body, m.faces.face);
    let mut apart = 0.0_f64;
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, w) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let q = at(&s, u, w);
            assert!(
                (q.z - (1.0 - u + 0.6 * u * (1.0 - u)) * height(w)).abs() < 1e-12,
                "{u} {w}: {q:?}"
            );
            apart = apart.max(q.distance(at(&plain, u, w)));
        }
    }
    assert!(apart > 1e-3, "the blend is not the plain patch's");
    for b in m.faces.sides {
        assert!(bounded(b) < 1e-12, "{b:?}");
    }
    // X in the wall: the plain patch
    let flat = [
        line(p(0.0, 0.0, 0.0), a),
        line(a, pp),
        line(pp, v),
        bulge(v, p(0.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0), 0.3),
    ];
    let c = coons_chamfer(&flat, Length::from_mm(1e-9), &mut PlainCx::new().cx(&doc)).unwrap();
    let d = make_coons(&flat).unwrap();
    assert_eq!(
        nurbs_of(&c.body, c.faces.face),
        nurbs_of(&d.body, d.faces.face)
    );
}

/// The sides may be given in any direction; a planar quadrilateral's area is the closed
/// form (half the cross product of its diagonals).
#[test]
fn reversed_sides_are_turned_and_a_planar_patch_has_its_area() {
    let at = |x: f64, y: f64| p(x, y, 0.5 * x - 0.25 * y + 1.0);
    let c = [at(0.0, 0.0), at(4.0, 0.5), at(5.5, 4.5), at(0.5, 3.0)];
    let m = make_coons(&[
        line(c[1], c[0]),
        line(c[1], c[2]),
        line(c[3], c[2]),
        line(c[0], c[3]),
    ])
    .unwrap();
    let d1 = c[2] - c[0];
    let d2 = c[3] - c[1];
    let want = 0.5 * d1.cross(d2).length();
    let got = area_of(&m.body);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
    is_sheet(&m.body);
}

/// Two quarter arcs and two lines: the exact quarter cylinder, proved on it.
#[test]
fn two_arcs_and_two_lines_are_the_exact_cylinder() {
    let (r, h) = (3.0, 5.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let m = make_coons(&[
        arc(p(0.0, 0.0, 0.0), z, x, r, 0.0, FRAC_PI_2),
        line(p(0.0, r, 0.0), p(0.0, r, h)),
        arc(p(0.0, 0.0, h), z, x, r, 0.0, FRAC_PI_2),
        line(p(r, 0.0, h), p(r, 0.0, 0.0)),
    ])
    .unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    for i in 0..=16 {
        for j in 0..=16 {
            let q = at(&s, f64::from(i) / 16.0, f64::from(j) / 16.0);
            assert!(((q.x * q.x + q.y * q.y).sqrt() - r).abs() < 1e-12);
        }
    }
    let frame = Frame::new(p(0.0, 0.0, 0.0), z, x).unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
    let proof = on_analytic(
        &s,
        &Analytic::of(&cyl).unwrap(),
        Accuracy::new(Length::from_mm(1e-9)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(matches!(proof, Proof::Proved { .. }), "{proof:?}");
    for b in m.faces.sides {
        assert!(bounded(b) < 1e-9, "{b:?}");
    }
    let want = 0.5 * PI * r * h;
    assert!((area_of(&m.body) - want).abs() < 1e-9 * want);
}

/// Row PF7472: the two arcs of a cylinder's piece, each on a circle of its own turn and running
/// its own way, cross a quarter of their circles at the same share of the arc, read from angles
/// that round differently. The patch has that joint once: no span of rounding's width. It is
/// the exact cylinder, and each side's proved distance stays at rounding.
#[test]
fn opposite_arcs_divided_alike_have_one_joint() {
    let (r, h) = (40.0, 28.0);
    let mut apart = 0;
    for (below, above) in [(0.35, 0.35), (0.2, 0.5), (0.61, 0.13)] {
        for turns in 1..4 {
            let q = FRAC_PI_2 * f64::from(turns);
            // the same arc, about the quarter `turns` of the upper circle, whose x is turned back
            let x = Vec3::new(scx_num::fmath::cos(q), -scx_num::fmath::sin(q), 0.0);
            let low = arc(
                Point3::ORIGIN,
                Vec3::Z,
                Vec3::X,
                r,
                FRAC_PI_2 - below,
                FRAC_PI_2 + above,
            );
            let q = q + FRAC_PI_2;
            let high = arc(p(0.0, 0.0, h), Vec3::Z, x, r, q - below, q + above);
            let ends =
                |s: &PatchSide| [s.interval.min(), s.interval.max()].map(|t| s.curve.point(t));
            let ([a, b], [d, c]) = (ends(&low), ends(&high));
            // each arc's joint as a share of it, from its own angles
            let share = |s: &PatchSide, joint: f64| {
                (joint - s.interval.min()) / (s.interval.max() - s.interval.min())
            };
            apart += i32::from(share(&low, FRAC_PI_2) != share(&high, q));
            let sides = [low, line(b, c), high, line(d, a)];
            let m = make_coons(&sides).unwrap();
            let s = nurbs_of(&m.body, m.faces.face);
            let mut knots = s.knots(scx_nurbs_surface::ParamAxis::U).to_vec();
            knots.dedup();
            assert_eq!(knots.len(), 3, "{below} {above} {turns}: {knots:?}");
            // The proved distance of the arc made on the other's division is that of the other,
            // which is written as it was: rounding where the arc's halves are alike, loose
            // elsewhere (the certificate's straight correspondence crosses the joint off it).
            let [low, _, high, _] = m.faces.sides.map(bounded);
            assert!(
                (low - high).abs() < 1e-9,
                "{below} {above} {turns}: {low} {high}"
            );
            assert!(below != above || low < 1e-12 * r, "{low}");
            for i in 0..=16 {
                for j in 0..=4 {
                    let q = at(&s, f64::from(i) / 16.0, f64::from(j) / 4.0);
                    assert!((scx_num::fmath::hypot(q.x, q.y) - r).abs() < 1e-12 * r);
                }
            }
        }
    }
    assert!(apart > 0, "no case whose shares round differently");
}

/// A quarter arc as a NURBS curve whose end weights are not 1 (weights `1, c, d`): put in
/// standard form, the patch is still the exact cylinder.
#[test]
fn a_rational_side_in_any_form_gives_the_exact_cylinder() {
    let (r, h) = (2.0, 1.0);
    for d in [0.2, 4.0] {
        let c = (d / 2.0_f64).sqrt();
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let quarter = |z: f64| {
            let n = NurbsCurve::new(
                k.clone(),
                vec![[r, 0.0, z], [r, r, z], [0.0, r, z]],
                Some(vec![1.0, c, d]),
            )
            .unwrap();
            PatchSide::new(Curve::Nurbs(Arc::new(n)), Extent1d::new(0.0, 1.0).unwrap())
        };
        let m = make_coons(&[
            quarter(0.0),
            line(p(0.0, r, 0.0), p(0.0, r, h)),
            quarter(h),
            line(p(r, 0.0, h), p(r, 0.0, 0.0)),
        ])
        .unwrap();
        let s = nurbs_of(&m.body, m.faces.face);
        for i in 0..=16 {
            for j in 0..=16 {
                let q = at(&s, f64::from(i) / 16.0, f64::from(j) / 16.0);
                assert!(((q.x * q.x + q.y * q.y).sqrt() - r).abs() < 1e-12, "{d}");
            }
        }
        // The certificate starts from a linear correspondence and halves only until it is
        // within the zone; the standard form's parameter map is a Moebius map, so the bound
        // proved is the zone's, though the sides are exact.
        for b in m.faces.sides {
            assert!(bounded(b) <= 1e-5, "{d} {b:?}");
        }
    }
}

/// Curved sides with a gap under the zone at one corner: each certificate holds against
/// the sampled distance between the given curve and the patch's side.
#[test]
fn side_certificates_hold_against_sampling() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let c = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 8.0, 0.0),
        p(0.0, 8.0, 0.0),
    ];
    // A gap of 0.6 zone at corner 2.
    let nudge = p(10.0, 8.0, 0.6e-5);
    let sides = [
        bulge(c[0], c[1], up, 2.0),
        bulge(c[1], c[2], up, -1.0),
        bulge(nudge, c[3], up, 1.5),
        bulge(c[3], c[0], up, 0.5),
    ];
    let m = make_coons(&sides).unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    let uvs: [&dyn Fn(f64) -> [f64; 2]; 4] =
        [&|t| [t, 0.0], &|t| [1.0, t], &|t| [1.0 - t, 1.0], &|t| {
            [0.0, 1.0 - t]
        }];
    for (k, (side, uv)) in sides.iter().zip(uvs).enumerate() {
        let bound = bounded(m.faces.sides[k]);
        let seen = sampled_side(side, &s, uv);
        assert!(seen <= bound + 1e-12, "{k}: seen {seen} bound {bound}");
        assert!(bound < 1e-5, "{k}: {bound}");
    }
    // The gapped corner: moved half the gap.
    assert_ne!(m.faces.sides[1], SpanBound::Unbounded);
    assert!(bounded(m.faces.sides[2]) >= 0.25e-5);
}

#[test]
fn a_gap_past_the_zone_is_refused_with_its_join() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(4.0, 0.0, 0.0),
        p(4.0, 3.0, 0.0),
        p(0.0, 3.0, 0.0),
    ];
    let e = make_coons(&[
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(p(4.0, 3.0, 0.01), c[3]),
        line(c[3], c[0]),
    ])
    .err()
    .unwrap();
    match e {
        PatchError::Refused(PatchRefusal::Gap { join, gap }) => {
            assert_eq!(join, 1);
            assert!((gap.mm() - 0.01).abs() < 1e-12);
        }
        other => panic!("{other:?}"),
    }
    assert_eq!(e.name(), "patch_gap");
    // The closing join.
    let e = make_coons(&[
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], p(0.0, 0.0, 0.5)),
    ])
    .err()
    .unwrap();
    assert!(
        matches!(e, PatchError::Refused(PatchRefusal::Gap { join: 3, .. })),
        "{e:?}"
    );
}

#[test]
fn side_counts_outside_the_limits_are_refused() {
    let a = line(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = line(p(1.0, 0.0, 0.0), p(0.0, 0.0, 0.0));
    for n in [0, 1, 2, MAX_SIDES + 1] {
        let sides: Vec<PatchSide> = (0..n)
            .map(|i| if i % 2 == 0 { a.clone() } else { b.clone() })
            .collect();
        let e = make_n(&sides).err().unwrap();
        assert_eq!(e, PatchError::Refused(PatchRefusal::Count { given: n }));
    }
}

/// The regular pentagon of circumradius `r` in the plane z = 0.
fn pentagon(r: f64) -> Vec<PatchSide> {
    let corner = |k: usize| {
        let a = 2.0 * PI * k as f64 / 5.0;
        p(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a), 0.0)
    };
    (0..5).map(|k| line(corner(k), corner(k + 1))).collect()
}

#[test]
fn a_flat_pentagon_has_its_area_and_tangent_joins() {
    let r = 10.0;
    let m = make_n(&pentagon(r)).unwrap();
    assert_eq!(m.faces.faces.len(), 5);
    assert_eq!(m.faces.joins.len(), 5);
    assert_eq!(m.body.faces().count(), 5);
    let want = 2.5 * r * r * scx_num::fmath::sin(2.0 * PI / 5.0);
    let got = area_of(&m.body);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
    for j in &m.faces.joins {
        match j.tangency {
            Tangency::Within { angle } => assert!(angle < 1e-9, "{angle}"),
            Tangency::Unproven { sampled } => panic!("unproven {sampled}"),
        }
    }
    for b in &m.faces.sides {
        assert!(bounded(*b) < 1e-12, "{b:?}");
    }
    is_sheet(&m.body);
}

/// The normals' angle across a join at `t` (`faces[0]` at `(0, t)`, `faces[1]` at
/// `(1 - t, 1)`).
fn join_angle(body: &Brep, faces: [FaceId; 2], t: f64) -> f64 {
    let n = |s: &NurbsSurface<3>, u: f64, v: f64| {
        let side = |x: f64| {
            if x >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let j = s.jet::<1>([u, v], [side(u), side(v)]).unwrap();
        Vec3::from_array(j.get(1, 0).unwrap()).cross(Vec3::from_array(j.get(0, 1).unwrap()))
    };
    let (a, b) = (nurbs_of(body, faces[0]), nurbs_of(body, faces[1]));
    let (p, q) = (n(&a, 0.0, t), n(&b, 1.0 - t, 1.0));
    scx_num::fmath::atan2(p.cross(q).length(), p.dot(q))
}

/// Three quarter arcs of a sphere of radius 10: the octant's sides are on the sphere,
/// certified; its interior is measured against the radius, and the proof on the sphere
/// agrees with the measurement; each join is proved tangent, past sampled normals.
#[test]
fn a_sphere_octant_from_three_arcs() {
    let r = 10.0;
    let o = p(0.0, 0.0, 0.0);
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let sides = [
        arc(o, z, x, r, 0.0, FRAC_PI_2),
        arc(o, x, y, r, 0.0, FRAC_PI_2),
        arc(o, y, z, r, 0.0, FRAC_PI_2),
    ];
    let m = make_n(&sides).unwrap();
    assert_eq!(m.faces.faces.len(), 3);
    for b in &m.faces.sides {
        assert!(bounded(*b) < 1e-9, "{b:?}");
    }
    let frame = Frame::new(o, z, x).unwrap();
    let sphere = Surface::Sphere(Sphere::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
    let analytic = Analytic::of(&sphere).unwrap();
    let centre = r * (1.0 - (2.0_f64 / 3.0).sqrt());
    let mut worst: f64 = 0.0;
    for &f in &m.faces.faces {
        let s = nurbs_of(&m.body, f);
        let mut seen: f64 = 0.0;
        for i in 0..=32 {
            for j in 0..=32 {
                let q = at(&s, f64::from(i) / 32.0, f64::from(j) / 32.0);
                seen = seen.max((q.distance(o) - r).abs());
            }
        }
        // On the sphere along its sides (u = 1, v = 0: halves of the arcs).
        for k in 0..=32 {
            let t = f64::from(k) / 32.0;
            assert!((at(&s, t, 0.0).distance(o) - r).abs() < 1e-9);
            assert!((at(&s, 1.0, t).distance(o) - r).abs() < 1e-9);
        }
        // The patch meets the centre (the mean of the arcs' midpoints) at a corner, a
        // closed-form distance from the sphere.
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(u, v)| at(&s, u, v));
        assert!(
            corners
                .iter()
                .any(|q| (q.distance(o) - r * (2.0_f64 / 3.0).sqrt()).abs() < 1e-12),
            "{corners:?}"
        );
        assert!(seen >= centre - 1e-12, "{seen} {centre}");
        // The proof on the sphere agrees: within half the centre's distance, refuted.
        let proof = on_analytic(
            &s,
            &analytic,
            Accuracy::new(Length::from_mm(0.5 * centre)).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        match proof {
            Proof::Refuted { by, .. } => assert!(by.mm() > 0.5 * centre, "{}", by.mm()),
            other => panic!("{other:?}"),
        }
        worst = worst.max(seen);
    }
    // The Coons octant is not the sphere: measured, and recorded in 75 §13.51.
    assert!(worst < 0.25 * r, "{worst}");
    eprintln!("sphere octant: worst radial deviation {worst:.6e} of r = {r}");
    // G1 inside by construction (75 §13.83), and proved so.
    joins_proved(&m, "sphere octant");
    is_sheet(&m.body);
}

/// Every join of `m` proved within [`G1_ANGLE`], the proof at least the normals' angle
/// sampled along it.
#[track_caller]
fn joins_proved(m: &scx_make::Made<NSidedFaces>, what: &str) {
    for j in &m.faces.joins {
        let mut seen: f64 = 0.0;
        for k in 0..=64 {
            seen = seen.max(join_angle(&m.body, j.faces, f64::from(k) / 64.0));
        }
        match j.tangency {
            Tangency::Within { angle } => {
                assert!(angle >= seen && angle <= G1_ANGLE, "{what}: {angle} {seen}");
            }
            Tangency::Unproven { sampled } => panic!("{what}: unproven {sampled}, seen {seen}"),
        }
    }
}

/// `n` cubics round a polygon of circumradius `r`, its corners at heights
/// `0.15 r (1 + cos 2a)` and each side bulging by `h` in z: no two in one plane.
fn wavy(n: usize, r: f64, h: f64) -> Vec<PatchSide> {
    let c = |k: usize| {
        let a = 2.0 * PI * k as f64 / n as f64;
        let z = 0.15 * r * (1.0 + scx_num::fmath::cos(2.0 * a));
        p(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a), z)
    };
    (0..n)
        .map(|k| bulge(c(k), c(k + 1), Vec3::new(0.0, 0.0, 1.0), h))
        .collect()
}

/// Non-planar boundaries of four to seven sides, odd and even: every inner join is G1 by
/// construction and proved so, the sides still certified.
#[test]
fn non_planar_boundaries_have_proved_tangent_joins() {
    for n in [4, 5, 6, 7] {
        let m = make_n(&wavy(n, 10.0, 2.0)).unwrap();
        assert_eq!(m.faces.faces.len(), n);
        for b in &m.faces.sides {
            assert!(bounded(*b) < 1e-9, "{n}: {b:?}");
        }
        joins_proved(&m, &format!("{n} sides"));
        is_sheet(&m.body);
    }
}

/// A side with a corner at its middle: the two halves leave it in different directions, so
/// the faces either side of its inner curve cannot meet tangent there, and the join says so.
#[test]
fn a_side_kinked_at_its_middle_leaves_its_join_unproven() {
    let corner = |k: usize| {
        let a = 2.0 * PI * k as f64 / 4.0;
        p(
            10.0 * scx_num::fmath::cos(a),
            10.0 * scx_num::fmath::sin(a),
            0.0,
        )
    };
    let (a, b) = (corner(0), corner(1));
    let kink = a.lerp(b, 0.5) + Vec3::new(0.0, 0.0, 4.0);
    let k = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let v = NurbsCurve::new(k, vec![a.to_array(), kink.to_array(), b.to_array()], None).unwrap();
    let mut sides = vec![PatchSide::new(
        Curve::Nurbs(Arc::new(v)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )];
    sides.extend((1..4).map(|k| line(corner(k), corner(k + 1))));
    let m = make_n(&sides).unwrap();
    let unproven = m
        .faces
        .joins
        .iter()
        .filter(|j| matches!(j.tangency, Tangency::Unproven { .. }))
        .count();
    assert_eq!(unproven, 1, "{:?}", m.faces.joins);
    is_sheet(&m.body);
}

/// Middles on one line: their first harmonic spans no plane for the centre's tangent plane.
#[test]
fn middles_on_one_line_are_unsupported() {
    let x = |t: f64| p(t, 0.0, 0.0);
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    // From (30, 0, 0) back to the origin through (12.75, 0, 0) at its middle, off the line
    // elsewhere.
    let s = NurbsCurve::new(
        k,
        vec![
            [30.0, 0.0, 0.0],
            [20.0, 0.0, 5.0],
            [4.0, 0.0, -5.0],
            [0.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let sides = [
        line(x(0.0), x(10.0)),
        line(x(10.0), x(20.0)),
        line(x(20.0), x(30.0)),
        PatchSide::new(Curve::Nurbs(Arc::new(s)), Extent1d::new(0.0, 1.0).unwrap()),
    ];
    let e = make_n(&sides).err().unwrap();
    assert_eq!(
        e,
        PatchError::Unsupported(PatchUnsupported::CentrePlane),
        "{e:?}"
    );
}

/// A stop already set and an empty budget are their own errors.
#[test]
fn stop_and_budget_are_honoured() {
    let stop = Stop::new();
    stop.set();
    let e = n_sided(
        &pentagon(5.0),
        &mut PlainCx::new().cx_stopping(&doc(), &stop),
    )
    .err()
    .unwrap();
    assert_eq!(e, PatchError::Stopped);
    let e = n_sided(&pentagon(5.0), &mut PlainCx::with_budget(0).cx(&doc()))
        .err()
        .unwrap();
    assert!(matches!(e, PatchError::Exhausted(_)), "{e:?}");
}

/// A stadium sketched on the plane z = 3: two half circles of radius 5 bulging out of a
/// 10 x 8 rectangle, joined by its two sides. The patch lies in that plane at every point.
/// Each arc meets its lines at a straight angle, so the patch is singular at its corners,
/// yet its area is still the stadium's, 80 + 25π.
#[test]
fn coplanar_arcs_and_lines_give_a_patch_in_their_plane() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let m = make_coons(&[
        arc(p(5.0, 0.0, 3.0), z, x, 5.0, PI, 2.0 * PI),
        line(p(10.0, 0.0, 3.0), p(10.0, 8.0, 3.0)),
        arc(p(5.0, 8.0, 3.0), z, x, 5.0, 0.0, PI),
        line(p(0.0, 8.0, 3.0), p(0.0, 0.0, 3.0)),
    ])
    .unwrap();
    let s = nurbs_of(&m.body, m.faces.face);
    for i in 0..=16 {
        for j in 0..=16 {
            let q = at(&s, f64::from(i) / 16.0, f64::from(j) / 16.0);
            assert!((q.z - 3.0).abs() < 1e-12, "{q:?}");
        }
    }
    for b in m.faces.sides {
        assert!(bounded(b) < 1e-9, "{b:?}");
    }
    let want = 80.0 + 25.0 * PI;
    let got = area_of(&m.body);
    assert!((got - want).abs() < 1e-9 * want, "{got} {want}");
    is_sheet(&m.body);
}

/// A parabola side takes its exact quadratic Bezier (the pin's `Parabola::make_nurb`, row
/// PF2962): the Coons patch of the parabola `(2u, 0, u^2)` and three lines round
/// `(2,0,1) (2,5,1) (0,5,0) (0,0,0)` has the parabola as its side (sampled), and its area is the
/// bilinearly blended Coons map's, by quadrature, and the pin's 11.285589371911552
/// (umbrella-scan-1). (It replaces the old `Form` refusal of a parabola.)
#[test]
fn a_parabola_side_patches_exactly() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let par = scx_curve::Parabola::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
    let side = PatchSide::new(Curve::Parabola(par), Extent1d::new(0.0, 1.0).unwrap());
    let m = make_coons(&[
        side.clone(),
        line(p(2.0, 0.0, 1.0), p(2.0, 5.0, 1.0)),
        line(p(2.0, 5.0, 1.0), p(0.0, 5.0, 0.0)),
        line(p(0.0, 5.0, 0.0), p(0.0, 0.0, 0.0)),
    ])
    .unwrap();
    is_sheet(&m.body);
    let s = nurbs_of(&m.body, m.faces.face);
    let off = [
        |t: f64| [t, 0.0],
        |t: f64| [t, 1.0],
        |t: f64| [0.0, t],
        |t: f64| [1.0, t],
    ]
    .into_iter()
    .map(|uv| sampled_side(&side, &s, uv))
    .fold(f64::INFINITY, f64::min);
    assert!(off < 1e-12, "the parabola is no side: {off}");
    // Coons, the sides C0(u) = (2u, 0, u^2), C1(u) = (2u, 5, u), D0(v) = (0, 5v, 0),
    // D1(v) = (2, 5v, 1): S = (1 - v) C0 + v C1 + (1 - u) D0 + u D1 - the bilinear corners,
    // which is (2u, 5v, (1 - v) u^2 + v u).
    let su = |u: f64, v: f64| Vec3::new(2.0, 0.0, (1.0 - v) * 2.0 * u + v);
    let sv = |u: f64, _: f64| Vec3::new(0.0, 5.0, u - u * u);
    let n = 400_u32;
    let h = 1.0 / f64::from(n);
    let wt = |i: u32| match i {
        0 => 1.0,
        _ if i == n => 1.0,
        _ if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut truth = 0.0;
    for i in 0..=n {
        for j in 0..=n {
            let (u, v) = (f64::from(i) * h, f64::from(j) * h);
            truth += wt(i) * wt(j) * su(u, v).cross(sv(u, v)).length();
        }
    }
    truth *= h * h / 9.0;
    let got = area_of(&m.body);
    assert!((got - truth).abs() < 1e-9 * truth, "{got} vs {truth}");
    let pin = 11.285_589_371_911_552;
    assert!((got - pin).abs() < 1e-9 * pin, "{got} vs the pin's {pin}");
}

/// Review of row `PF5992`: a three-sided patch whose first side is a circle's arc six radians
/// wide at a parameter about 1.4e16 (either sign), where the quarter index stops advancing,
/// is answered: the circle side's sliver reading ends and keeps its form.
#[test]
fn a_circle_side_at_a_parameter_past_the_quarter_index_is_answered() {
    let c = Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    for (t0, t1) in [
        (14_148_475_504_056_876.0, 14_148_475_504_056_882.0),
        (-14_148_475_504_056_882.0, -14_148_475_504_056_876.0),
    ] {
        let (a, b) = (c.point(t0), c.point(t1));
        let apex = Point3::new(0.0, 0.0, 1.0);
        let sides = [
            PatchSide::new(Curve::Circle(c), Extent1d::new(t0, t1).unwrap()),
            line(b, apex),
            line(apex, a),
        ];
        let _ = make_n(&sides);
    }
}
