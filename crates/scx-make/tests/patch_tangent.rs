// Written for solidcorex. Apache-2.0.
//! The n-sided patch made tangent to its neighbours (research 80 `BL14b`) judged against truth:
//!
//! - the hole at a corner where three rounds of one radius meet (three section arcs on
//!   their cylinders, three springs on the faces' planes) is proved G1 along every side, the
//!   proof at least the angle sampled against each neighbour's closed-form normal, and at
//!   every inner side; [`n_sided`] on the same sides is not tangent to the neighbours;
//! - a flat square with its own plane as every neighbour is [`n_sided`]'s patch bit for bit,
//!   proved flat;
//! - neighbours that do not meet tangent at the corners are left unproven, not passed;
//! - a wrong count, a zero normal and a lead with nothing along the neighbour are refused;
//! - sides lying on a sphere, a cone or a cylinder, each with that surface as its neighbour
//!   ([`Neighbour::Sphere`], [`Neighbour::Cone`]; #2343's springs beside curved faces), give
//!   a patch proved G1 to it along every side, the proof at least the angle sampled against
//!   the closed-form normal; no G2 patch is made against them.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_2;
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::PatchUnsupported::CurvedSide;
use scx_make::{
    G1_ANGLE, Neighbour, PatchError, PatchRefusal, PatchSide, PatchUnsupported, Tangency,
    TangentFaces, n_sided, n_sided_curvature, n_sided_tangent,
};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The quarter circle of radius `r` about `origin` in the plane of `normal`, from `x`.
fn quarter(origin: Point3, normal: Vec3, x: Vec3, r: f64) -> PatchSide {
    let frame = Frame::new(origin, normal, x).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(0.0, FRAC_PI_2).unwrap(),
    )
}

/// The quadratic Bezier `a, b, c`.
fn quadratic(a: Point3, b: Point3, c: Point3) -> PatchSide {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(k, vec![a.to_array(), b.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(
        Curve::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The hole where three rounds of radius `r` meet at the corner of the solid `x, y, z <= 0`,
/// each set back `s` from the vertex: round `x` along the x axis (between faces `y = 0` and
/// `z = 0`) has its section at `x = -s` about `(-s, -r, -r)`, and so on round; each spring
/// is the quadratic from one section's end along its rail to the rails' crossing and on
/// along the next rail to the next section. Sections and springs alternate, each with its
/// neighbour.
fn corner(r: f64, s: f64) -> (Vec<PatchSide>, Vec<Neighbour>) {
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let sides = vec![
        quarter(p(-s, -r, -r), x, y, r),
        quadratic(p(-s, -r, 0.0), p(-r, -r, 0.0), p(-r, -s, 0.0)),
        quarter(p(-r, -s, -r), y, z, r),
        quadratic(p(0.0, -s, -r), p(0.0, -r, -r), p(0.0, -r, -s)),
        quarter(p(-r, -r, -s), z, x, r),
        quadratic(p(-r, 0.0, -s), p(-r, 0.0, -r), p(-s, 0.0, -r)),
    ];
    let neighbours = vec![
        Neighbour::Cylinder {
            origin: p(-s, -r, -r),
            axis: x,
        },
        Neighbour::Plane { normal: z },
        Neighbour::Cylinder {
            origin: p(-r, -s, -r),
            axis: y,
        },
        Neighbour::Plane { normal: x },
        Neighbour::Cylinder {
            origin: p(-r, -r, -s),
            axis: z,
        },
        Neighbour::Plane { normal: y },
    ];
    (sides, neighbours)
}

fn tangent(
    sides: &[PatchSide],
    neighbours: &[Neighbour],
) -> Result<scx_make::Made<TangentFaces>, PatchError> {
    n_sided_tangent(sides, neighbours, &mut PlainCx::new().cx(&doc()))
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn side(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The point and normal of `s` at `(u, v)`.
fn point_normal(s: &NurbsSurface<3>, u: f64, v: f64) -> (Point3, Vec3) {
    let j = s.jet::<1>([u, v], [side(u), side(v)]).unwrap();
    let n = Vec3::from_array(j.get(1, 0).unwrap()).cross(Vec3::from_array(j.get(0, 1).unwrap()));
    (Point3::from_array(j.get(0, 0).unwrap()), n)
}

/// The neighbour's outward normal at `q`, in closed form.
fn theirs(nb: &Neighbour, q: Point3) -> Vec3 {
    match *nb {
        Neighbour::Plane { normal } => normal,
        Neighbour::Cylinder { origin, axis } => {
            let y = q - origin;
            let a = axis * (1.0 / axis.length());
            y - a * y.dot(a)
        }
        Neighbour::Cone {
            origin,
            axis,
            radius: _,
            slope,
        } => {
            // the closed form: radial unit less the slope along the axis
            let y = q - origin;
            let h = y.dot(axis);
            let radial = y - axis * h;
            let radial = radial * (1.0 / radial.length());
            radial - axis * slope
        }
        Neighbour::Sphere { centre } => q - centre,
        _ => panic!("a neighbour this test does not know"),
    }
}

/// The largest angle sampled between the patch and side `k`'s neighbour along both halves
/// (half A on face `k - 1` at `(1, t)`, half B on face `k` at `(t, 0)`), the neighbour's
/// normal negated where `flipped`.
fn sampled_outer(
    m: &scx_make::Made<TangentFaces>,
    neighbours: &[Neighbour],
    k: usize,
    flipped: bool,
) -> f64 {
    let n = neighbours.len();
    let faces = &m.faces.fill.faces;
    let (before, this) = (
        nurbs_of(&m.body, faces[(k + n - 1) % n]),
        nurbs_of(&m.body, faces[k]),
    );
    let mut seen: f64 = 0.0;
    for i in 0..=64 {
        let t = f64::from(i) / 64.0;
        for (q, ours) in [point_normal(&before, 1.0, t), point_normal(&this, t, 0.0)] {
            let mut want = theirs(&neighbours[k], q);
            if flipped {
                want = -want;
            }
            let angle = scx_num::fmath::atan2(ours.cross(want).length(), ours.dot(want));
            seen = seen.max(angle);
        }
    }
    seen
}

fn bounded(b: SpanBound) -> f64 {
    match b {
        SpanBound::Bounded(l) => l.mm(),
        SpanBound::Unbounded => f64::INFINITY,
    }
}

/// Three rounds of radius 1 set back 2: G1 along every outer side, proved, the proof at
/// least the angle sampled against the closed-form normals, the faces facing one way round
/// (all flipped or none), every inner side proved too, and the curves on the patch. The plain
/// n-sided patch of the same sides is not tangent to them.
#[test]
fn a_rounded_corner_hole_is_g1_to_its_cylinders_and_planes() {
    let (sides, neighbours) = corner(1.0, 2.0);
    let m = tangent(&sides, &neighbours).unwrap();
    assert!(m.faces.is_g1());
    assert_eq!(m.faces.outer.len(), 6);
    let flipped = m.faces.outer[0].flipped;
    for (k, o) in m.faces.outer.iter().enumerate() {
        assert_eq!(o.flipped, flipped, "side {k}");
        let seen = sampled_outer(&m, &neighbours, k, o.flipped);
        match o.tangency {
            Tangency::Within { angle } => {
                assert!(
                    angle >= seen && angle <= G1_ANGLE,
                    "side {k}: {angle} {seen}"
                );
            }
            Tangency::Unproven { sampled } => panic!("side {k}: unproven {sampled}"),
        }
        eprintln!("corner side {k}: sampled {seen:.3e}, {:?}", o.tangency);
    }
    for j in &m.faces.fill.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{:?}",
            j.tangency
        );
    }
    for b in &m.faces.fill.sides {
        assert!(bounded(*b) < 1e-9, "{b:?}");
    }
    // Deterministic: the same sides give the same patch.
    let again = tangent(&sides, &neighbours).unwrap();
    for (a, b) in m.faces.fill.faces.iter().zip(&again.faces.fill.faces) {
        assert_eq!(nurbs_of(&m.body, *a), nurbs_of(&again.body, *b));
    }
    assert_eq!(m.faces.outer, again.faces.outer);
    // The plain patch leaves the neighbours at an angle.
    let plain = n_sided(&sides, &mut PlainCx::new().cx(&doc())).unwrap();
    let faces = &plain.faces.faces;
    let mut worst: f64 = 0.0;
    for (k, nb) in neighbours.iter().enumerate() {
        let s = nurbs_of(&plain.body, faces[k]);
        let (q, ours) = point_normal(&s, 0.25, 0.0);
        let mut want = theirs(nb, q);
        if flipped {
            want = -want;
        }
        worst = worst.max(scx_num::fmath::atan2(
            ours.cross(want).length(),
            ours.dot(want),
        ));
    }
    eprintln!("plain n-sided at the corner: worst sampled angle {worst:.3e}");
    assert!(worst > 10.0 * G1_ANGLE, "{worst}");
}

/// A flat square whose every neighbour is its own plane: the projections change nothing,
/// so the patch is [`n_sided`]'s bit for bit, and every side is proved flat.
#[test]
fn a_flat_square_on_its_plane_is_the_plain_patch_proved_flat() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let up = Neighbour::Plane {
        normal: v(0.0, 0.0, 2.0),
    };
    let m = tangent(&sides, &[up; 4]).unwrap();
    let plain = n_sided(&sides, &mut PlainCx::new().cx(&doc())).unwrap();
    for (a, b) in m.faces.fill.faces.iter().zip(&plain.faces.faces) {
        assert_eq!(nurbs_of(&m.body, *a), nurbs_of(&plain.body, *b));
    }
    assert!(m.faces.is_g1());
    for o in &m.faces.outer {
        match o.tangency {
            Tangency::Within { angle } => assert!(angle < 1e-9, "{angle}"),
            Tangency::Unproven { sampled } => panic!("unproven {sampled}"),
        }
    }
}

/// The same square with each side's neighbour a plane through it tilted 30 degrees: the
/// next side's derivative at each corner is not in the tilted plane, so no side is tangent
/// at its corners, and the certificate says so.
#[test]
fn neighbours_that_disagree_at_the_corners_are_unproven() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let (sin, cos) = (0.5, 0.75_f64.sqrt());
    let neighbours = [
        v(0.0, -sin, cos),
        v(sin, 0.0, cos),
        v(0.0, sin, cos),
        v(-sin, 0.0, cos),
    ]
    .map(|normal| Neighbour::Plane { normal });
    let m = tangent(&sides, &neighbours).unwrap();
    assert!(!m.faces.is_g1());
    for o in &m.faces.outer {
        assert!(
            matches!(o.tangency, Tangency::Unproven { sampled } if sampled > G1_ANGLE),
            "{:?}",
            o.tangency
        );
    }
}

#[test]
fn bad_neighbours_are_refused() {
    let (sides, neighbours) = corner(1.0, 2.0);
    let e = tangent(&sides, &neighbours[..5]).err().unwrap();
    assert_eq!(
        e,
        PatchError::Refused(PatchRefusal::Neighbours { sides: 6, given: 5 })
    );
    assert_eq!(e.name(), "patch_neighbour_count");
    let mut zero = neighbours.clone();
    zero[3] = Neighbour::Plane {
        normal: v(0.0, 0.0, 0.0),
    };
    let e = tangent(&sides, &zero).err().unwrap();
    assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(3)));
    let mut nan = neighbours;
    nan[0] = Neighbour::Cylinder {
        origin: p(f64::NAN, 0.0, 0.0),
        axis: v(1.0, 0.0, 0.0),
    };
    let e = tangent(&sides, &nan).err().unwrap();
    assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(0)));
    // A flat square on cylinders square to it: the line from each middle to the centre has
    // nothing along the axis.
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let square: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let upright = Neighbour::Cylinder {
        origin: p(3.0, 3.0, 0.0),
        axis: v(0.0, 0.0, 1.0),
    };
    let e = tangent(&square, &[upright; 4]).err().unwrap();
    assert_eq!(e, PatchError::Unsupported(PatchUnsupported::Lead(0)));
    assert_eq!(e.name(), "patch_lead");
}

/// Every outer side proved G1 to its neighbour, the proof at least the angle sampled against
/// its closed-form normal, the faces facing one way round, and every inner side proved.
fn proved_g1(sides: &[PatchSide], neighbours: &[Neighbour], name: &str) {
    let m = tangent(sides, neighbours).unwrap();
    assert!(m.faces.is_g1(), "{name}");
    let flipped = m.faces.outer[0].flipped;
    for (k, o) in m.faces.outer.iter().enumerate() {
        assert_eq!(o.flipped, flipped, "{name} side {k}");
        let seen = sampled_outer(&m, neighbours, k, o.flipped);
        assert!(
            seen <= 1e-9,
            "{name} side {k}: {seen} from the exact normal"
        );
        match o.tangency {
            Tangency::Within { angle } => {
                assert!(
                    angle >= seen && angle <= G1_ANGLE,
                    "{name} side {k}: {angle} {seen}"
                );
            }
            Tangency::Unproven { sampled } => panic!("{name} side {k}: unproven {sampled}"),
        }
    }
    for j in &m.faces.fill.joins {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{name}: {:?}",
            j.tangency
        );
    }
}

/// The octant of the sphere of radius 5 about `(1, 2, 3)` between its three great quarter
/// circles, each with the sphere as its neighbour: proved G1 to the sphere along all three.
#[test]
fn an_octant_of_a_sphere_is_g1_to_the_sphere() {
    let c = p(1.0, 2.0, 3.0);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let sides = vec![
        quarter(c, z, x, 5.0),
        quarter(c, x, y, 5.0),
        quarter(c, y, z, 5.0),
    ];
    proved_g1(&sides, &[Neighbour::Sphere { centre: c }; 3], "octant");
}

/// The great arc of the sphere about `c` from `c + a` to `c + b`, of one length.
fn great_arc(c: Point3, a: Vec3, b: Vec3) -> PatchSide {
    let r = a.length();
    let angle = scx_num::fmath::atan2(a.cross(b).length(), a.dot(b));
    let frame = Frame::new(c, a.cross(b), a).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(0.0, angle).unwrap(),
    )
}

/// A spherical triangle whose corners are not square (60 and 90 degrees between great arcs
/// of radius 4): the twist at each outer corner turns along the normal, and every side is
/// still G1 to the sphere.
#[test]
fn a_spherical_triangle_with_oblique_corners_is_g1_to_the_sphere() {
    let c = p(-2.0, 1.0, 0.5);
    let s = 4.0 / 3.0_f64.sqrt();
    let (a, b, d) = (v(4.0, 0.0, 0.0), v(0.0, 4.0, 0.0), v(s, s, s));
    let sides = vec![great_arc(c, a, b), great_arc(c, b, d), great_arc(c, d, a)];
    proved_g1(&sides, &[Neighbour::Sphere { centre: c }; 3], "triangle");
}

/// A quarter of a cone (radius 3 at its base, slope `k`, 4 high) between its base arc, a
/// generator, its top arc and the other generator, each with the cone as its neighbour:
/// proved G1 to it along all four. `k = 0` is a cylinder face, its sides running round it
/// and along it.
#[test]
fn a_quarter_of_a_cone_or_a_cylinder_is_g1_to_it() {
    let o = p(-1.0, 0.5, 2.0);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    for k in [0.0, 0.5, -0.25] {
        let (r0, h) = (3.0, 4.0);
        let r1 = r0 + k * h;
        let top = o + z * h;
        let sides = vec![
            quarter(o, z, x, r0),
            line(o + y * r0, top + y * r1),
            quarter(top, z * -1.0, y, r1),
            line(top + x * r1, o + x * r0),
        ];
        let cone = Neighbour::Cone {
            origin: o,
            axis: z,
            radius: r0,
            slope: k,
        };
        proved_g1(&sides, &[cone; 4], &format!("slope {k}"));
    }
}

/// The quarter of a cylinder of radius 3 about `z` through `(-1, 0.5, 2)` whose base side climbs
/// the axis by the cubic of Bernstein coefficients `h` as it turns, from `x` to `y` or, `turned`,
/// back. The sides, that one first; the ball rolling along it; and the cylinder.
fn climbing(turned: bool, h: [f64; 4]) -> (Vec<PatchSide>, Neighbour, Neighbour) {
    let o = p(-1.0, 0.5, 2.0);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let r = 3.0;
    let half = 0.5_f64.sqrt();
    let (a, b) = if turned { (y, x) } else { (x, y) };
    // the arc's homogeneous points times the cubic, raised to degree 5
    let arc = [(a * r, 1.0), ((a + b) * r, half), (b * r, 1.0)];
    let mut sum = [(v(0.0, 0.0, 0.0), 0.0); 6];
    for (i, ((q, w), ci)) in arc.iter().zip([1.0, 2.0, 1.0]).enumerate() {
        for (j, (hj, cj)) in h.iter().zip([1.0, 3.0, 3.0, 1.0]).enumerate() {
            let f = ci * cj / [1.0, 5.0, 10.0, 10.0, 5.0, 1.0][i + j] * w;
            sum[i + j].0 += (o.to_vec() + *q + z * *hj) * f;
            sum[i + j].1 += f;
        }
    }
    let (points, weights): (Vec<[f64; 3]>, Vec<f64>) = sum
        .iter()
        .map(|&(q, w)| ([q.x / w, q.y / w, q.z / w], w))
        .unzip();
    let climb = bezier(points, weights);
    let (top, end) = (o + z * 4.0, z * h[3]);
    let axis = b.cross(a);
    let sides = vec![
        climb,
        line(o + b * r + end, top + b * r),
        quarter(top, axis, b, r),
        line(top + a * r, o + a * r + z * h[0]),
    ];
    let ball = Neighbour::Ball {
        centre: h.map(|h| o + z * h),
    };
    let cone = Neighbour::Cone {
        origin: o,
        axis: z,
        radius: r,
        slope: 0.0,
    };
    (sides, ball, cone)
}

/// One rational Bezier piece over `[0, 1]`.
fn bezier(points: Vec<[f64; 3]>, weights: Vec<f64>) -> PatchSide {
    let n = points.len();
    let mut knots = vec![0.0; n];
    knots.extend(vec![1.0; n]);
    let kv = KnotVector::new(n - 1, knots).unwrap();
    PatchSide::new(
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(kv, points, Some(weights)).unwrap(),
        )),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The Bezier side `s` run the other way.
fn run_back(s: &PatchSide) -> PatchSide {
    let Curve::Nurbs(n) = &s.curve else {
        panic!("not a spline: {:?}", s.curve);
    };
    let mut points = n.points().to_vec();
    let mut weights = n.weights().unwrap().to_vec();
    points.reverse();
    weights.reverse();
    bezier(points, weights)
}

/// Row `PF6552`: a quarter of a cylinder whose base side climbs along the axis as it turns, by
/// an uneven cubic `h`. Beside it the cylinder is a ball of its radius rolling with its centre
/// at `h` up the axis: the patch is proved G1 to that field, and its normals are the
/// cylinder's own along both halves of the side, whichever way the side runs. A centre path
/// read at another parameter leans the normals along the axis (by up to 0.3 at these heights).
#[test]
fn a_side_that_climbs_a_cylinder_is_g1_to_the_ball_rolling_with_it() {
    let h = [0.0, 0.5, 1.2, 0.8];
    for turned in [false, true] {
        let (sides, ball, cone) = climbing(turned, h);
        assert_eq!(ball.cross_curvature(), None);
        let m = tangent(&sides, &[ball, cone, cone, cone]).unwrap();
        assert!(m.faces.is_g1(), "{turned}: {:?}", m.faces.outer);
        for k in 0..4 {
            let seen = sampled_outer(&m, &[cone; 4], k, m.faces.outer[k].flipped);
            assert!(seen <= 1e-9, "{turned} side {k}: {seen}");
        }
        let bad = Neighbour::Ball {
            centre: [
                p(0.0, 0.0, 0.0),
                p(f64::NAN, 0.0, 0.0),
                p(0.0, 0.0, 0.0),
                p(0.0, 0.0, 0.0),
            ],
        };
        let e = tangent(&sides, &[bad, cone, cone, cone]).err().unwrap();
        assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(0)));
    }
}

/// Row `PF6552`: a side given the other way round, its ball's centre with it, is the same side: the
/// same patch and the same join, wherever in the loop it stands. The centre left as it was is
/// another field, by up to 0.4 up the axis on a radius of 3, and is not proved.
#[test]
fn a_side_beside_a_ball_turned_with_its_centre_is_the_same_side() {
    let (sides, ball, cone) = climbing(false, [0.0, 0.5, 1.2, 0.8]);
    let Neighbour::Ball { centre } = ball else {
        panic!("{ball:?}");
    };
    let [a, b, c, d] = centre;
    let back = Neighbour::Ball {
        centre: [d, c, b, a],
    };
    for at in 0..4 {
        let build = |side: PatchSide, nb: Neighbour| {
            let mut sides = sides.clone();
            sides[0] = side;
            let mut nbs = vec![nb, cone, cone, cone];
            sides.rotate_right(at);
            nbs.rotate_right(at);
            tangent(&sides, &nbs).unwrap()
        };
        let given = build(sides[0].clone(), ball);
        let turned = build(run_back(&sides[0]), back);
        assert!(given.faces.is_g1(), "{at}: {:?}", given.faces.outer);
        assert_eq!(given.faces.outer[at], turned.faces.outer[at], "{at}");
        for (f, g) in given.faces.fill.faces.iter().zip(&turned.faces.fill.faces) {
            let (f, g) = (nurbs_of(&given.body, *f), nurbs_of(&turned.body, *g));
            assert_eq!(f, g, "{at}");
        }
        let wrong = build(run_back(&sides[0]), ball);
        assert!(
            matches!(wrong.faces.outer[at].tangency, Tangency::Unproven { .. }),
            "{at}: {:?}",
            wrong.faces.outer[at]
        );
    }
}

/// Row `PF6552`: an octant of a small ball whose first side ends `gap` short of where the next
/// begins, within the zone. The patch's corner is halfway, so its normal there is off the given
/// side's own field by the angle `gap / 2` subtends at the ball's radius: the angle proved is no
/// less, and where it is past the angle allowed the side is not proved, though the patch is
/// tangent to the field its own boundary makes.
#[test]
fn a_moved_end_on_a_small_ball_is_in_the_angle_proved() {
    let gap = 8e-6;
    assert!(gap < doc().resolution().zone().mm());
    let c = p(0.3, -0.2, 0.1);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    for (r, allowed) in [(4e-3, true), (4e-4, false)] {
        let turn = 0.5 * gap / r;
        assert_eq!(turn < G1_ANGLE, allowed);
        // the ball's great arc from `a` to `b`, its own field all along
        let arc = |a: Vec3, b: Vec3| {
            let cos = a.dot(b);
            let q = [a, (a + b) / (1.0 + cos), b].map(|q| (c + q * r).to_array());
            bezier(q.to_vec(), vec![1.0, (0.5 * (1.0 + cos)).sqrt(), 1.0])
        };
        // the next side starts `gap` past the first one's end
        let late = y * scx_num::fmath::cos(gap / r) + z * scx_num::fmath::sin(gap / r);
        let sides = [arc(x, y), arc(late, z), arc(z, x)];
        let ball = Neighbour::Ball { centre: [c; 4] };
        let m = tangent(&sides, &[ball; 3]).unwrap();
        match m.faces.outer[0].tangency {
            Tangency::Within { angle } => {
                assert!(allowed && angle >= 0.99 * turn, "{r}: {angle} {turn}");
            }
            Tangency::Unproven { sampled } => assert!(!allowed, "{r}: {sampled}"),
        }
    }
}

/// Row `PF6552`: a ball's centre goes by its side's own parameter. A side whose end weights differ
/// is taken by another, and one of two pieces is not one cubic's: both are refused before the
/// patch is made, also where the ball stands still.
#[test]
fn a_side_not_run_by_its_balls_parameter_is_refused() {
    let (sides, ball, cone) = climbing(false, [0.0, 0.5, 1.2, 0.8]);
    let Curve::Nurbs(n) = &sides[0].curve else {
        panic!("{:?}", sides[0].curve);
    };
    // the same curve by another parameter: each weight twice the one before
    let uneven = n
        .weights()
        .unwrap()
        .iter()
        .zip([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
        .map(|(w, k)| w * k)
        .collect();
    let uneven = bezier(n.points().to_vec(), uneven);
    let still = Neighbour::Ball {
        centre: [p(-1.0, 0.5, 2.0); 4],
    };
    for nb in [ball, still] {
        let mut sides = sides.clone();
        sides[0] = uneven.clone();
        let e = tangent(&sides, &[nb, cone, cone, cone]).err().unwrap();
        assert_eq!(e, PatchError::Unsupported(PatchUnsupported::BallSide(0)));
    }
    let pts = along_arc(6);
    let (sides, _) = octant_with(spline(3, &pts, &[0.4, 0.6]));
    let centre = Neighbour::Ball {
        centre: [p(0.0, 0.0, 0.0); 4],
    };
    let e = tangent(&sides, &[centre; 3]).err().unwrap();
    assert_eq!(e, PatchError::Unsupported(PatchUnsupported::BallSide(0)));
}

/// A cone's axis that is not a unit vector, or a size that is not finite, is refused; a G2
/// patch against a sphere or a cone is not made, before any work.
#[test]
fn curved_neighbours_out_of_their_terms_are_refused() {
    let c = p(0.0, 0.0, 0.0);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let sides = vec![
        quarter(c, z, x, 5.0),
        quarter(c, x, y, 5.0),
        quarter(c, y, z, 5.0),
    ];
    let sphere = Neighbour::Sphere { centre: c };
    let mut long = [sphere; 3];
    long[1] = Neighbour::Cone {
        origin: c,
        axis: v(0.0, 0.0, 2.0),
        radius: 1.0,
        slope: 0.0,
    };
    let e = tangent(&sides, &long).err().unwrap();
    assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(1)));
    long[1] = Neighbour::Cone {
        origin: c,
        axis: z,
        radius: f64::INFINITY,
        slope: 0.0,
    };
    let e = tangent(&sides, &long).err().unwrap();
    assert_eq!(e, PatchError::Refused(PatchRefusal::Neighbour(1)));
    let e = n_sided_curvature(&sides, &[sphere; 3], &mut PlainCx::new().cx(&doc()))
        .err()
        .unwrap();
    assert_eq!(
        e,
        PatchError::Unsupported(PatchUnsupported::CurvedNeighbour(0))
    );
    assert_eq!(e.name(), "patch_curved_neighbour");
}

/// A side beside a cone that runs to its apex, where the cone has no normal, is refused before
/// any patch is made; the same triangle stopped short of the apex is built G1.
#[test]
fn a_side_at_a_cones_apex_is_refused() {
    let o = p(-1.0, 0.5, 2.0);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let (r0, h, k) = (3.0, 4.0, -0.75);
    let cone = Neighbour::Cone {
        origin: o,
        axis: z,
        radius: r0,
        slope: k,
    };
    // the apex, where `r0 + k h` is zero
    let apex = o + z * h;
    let sides = vec![
        quarter(o, z, x, r0),
        line(o + y * r0, apex),
        line(apex, o + x * r0),
    ];
    let e = tangent(&sides, &[cone; 3]).err().unwrap();
    assert_eq!(e, PatchError::Unsupported(PatchUnsupported::ConeApex(1)));
    assert_eq!(e.name(), "patch_cone_apex");
    // stopped at half the height, a quarter of the cone is built
    let (top, r1) = (o + z * (0.5 * h), r0 + k * 0.5 * h);
    let sides = vec![
        quarter(o, z, x, r0),
        line(o + y * r0, top + y * r1),
        quarter(top, z * -1.0, y, r1),
        line(top + x * r1, o + x * r0),
    ];
    proved_g1(&sides, &[cone; 4], "short of the apex");
}

/// A B-spline side of `degree` through `pts` with the interior knots `inner` (clamped, over
/// `[0, 1]`).
fn spline(degree: usize, pts: &[Point3], inner: &[f64]) -> PatchSide {
    let mut knots = vec![0.0; degree + 1];
    knots.extend_from_slice(inner);
    knots.extend(vec![1.0; degree + 1]);
    let k = KnotVector::new(degree, knots).unwrap();
    let curve = NurbsCurve::new(k, pts.iter().map(|q| q.to_array()).collect(), None).unwrap();
    PatchSide::new(
        Curve::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The sphere of radius 5 about `(1, 2, 3)` with its octant's sides, the first replaced by
/// `first`.
fn octant_with(first: PatchSide) -> (Vec<PatchSide>, [Neighbour; 3]) {
    let c = p(1.0, 2.0, 3.0);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    (
        vec![first, quarter(c, x, y, 5.0), quarter(c, y, z, 5.0)],
        [Neighbour::Sphere { centre: c }; 3],
    )
}

/// Points along the great arc from `c + 5 x` to `c + 5 y`, `n` of them evenly in angle.
fn along_arc(n: usize) -> Vec<Point3> {
    let c = p(1.0, 2.0, 3.0);
    (0..n)
        .map(|i| {
            let a = FRAC_PI_2 * i as f64 / (n - 1) as f64;
            c + v(
                5.0 * scx_num::fmath::cos(a),
                5.0 * scx_num::fmath::sin(a),
                0.0,
            )
        })
        .collect()
}

/// A side beside a sphere that the exact tangent field cannot be built on is refused, naming
/// the side, before any patch is made: a B-spline of several pieces (a quadratic with a
/// knot) and one of degree past 9 (the field is of degree `3 d + 2`, at most a curve's 31).
/// Splines of degree 2 to 9 in one piece are built, their inner sides proved G1 (PF2586: from
/// degree 7 the inner sides' normals, of degree up to `3 (3 d + 2) - 1`, multiply past the
/// common Bernstein bound and are taken wide). A polynomial side through points of the arc is
/// not on the sphere, so its outer tangency is what it is, not asserted.
#[test]
fn a_side_beside_a_sphere_that_is_not_one_low_piece_is_refused() {
    let refused = CurvedSide(0);
    let (sides, nbs) = octant_with(spline(2, &along_arc(4), &[0.3]));
    let e = tangent(&sides, &nbs).err().unwrap();
    assert_eq!(e, PatchError::Unsupported(refused), "two pieces");
    assert_eq!(e.name(), "patch_curved_side");
    let (sides, nbs) = octant_with(spline(10, &along_arc(11), &[]));
    let e = tangent(&sides, &nbs).err().unwrap();
    assert_eq!(e, PatchError::Unsupported(refused), "degree 10");
    for d in 2..=9 {
        let (sides, nbs) = octant_with(spline(d, &along_arc(d + 1), &[]));
        let m = tangent(&sides, &nbs).unwrap_or_else(|e| panic!("degree {d}: {e:?}"));
        for j in &m.faces.fill.joins {
            assert!(
                matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
                "degree {d}: {:?}",
                j.tangency
            );
        }
    }
}

/// The same loop taken the other way round, each side run backward, makes the same patch (row
/// `PF6893`): face `i`, between sides `i` and `i + 1`, is the reversed loop's face `n - 2 - i`
/// with its parameters `(1 - v, 1 - u)`. Three rounds set back by unequal lengths, so no
/// symmetry of the hole hides a difference; tangent to the neighbours and plain.
#[test]
fn a_loop_taken_the_other_way_round_makes_the_same_patch() {
    let (r, [sx, sy, sz]) = (1.0, [1.5, 2.0, 3.0]);
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let arc = |o: Point3, a: Vec3, b: Vec3| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = [o + a * r, o + (a + b) * r, o + b * r].map(Point3::to_array);
        let w = vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0];
        (k, pts.to_vec(), Some(w))
    };
    let parabola = |a: Point3, b: Point3, c: Point3| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        (k, [a, b, c].map(Point3::to_array).to_vec(), None)
    };
    let raw = [
        arc(p(-sx, -r, -r), y, z),
        parabola(p(-sx, -r, 0.0), p(-r, -r, 0.0), p(-r, -sy, 0.0)),
        arc(p(-r, -sy, -r), z, x),
        parabola(p(0.0, -sy, -r), p(0.0, -r, -r), p(0.0, -r, -sz)),
        arc(p(-r, -r, -sz), x, y),
        parabola(p(-r, 0.0, -sz), p(-r, 0.0, -r), p(-sx, 0.0, -r)),
    ];
    let side_of = |back: bool| {
        let raw = &raw;
        move |i: usize| {
            let (k, mut pts, w) = raw[i].clone();
            if back {
                pts.reverse();
            }
            PatchSide::new(
                Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, w).unwrap())),
                Extent1d::new(0.0, 1.0).unwrap(),
            )
        }
    };
    let (_, on) = corner(r, 2.0);
    let ahead: Vec<_> = (0..6).map(side_of(false)).collect();
    let back: Vec<_> = (0..6).rev().map(side_of(true)).collect();
    let on_back: Vec<_> = on.iter().rev().copied().collect();
    let faces_of = |body: &Brep, faces: &[FaceId]| -> Vec<_> {
        faces.iter().map(|&f| nurbs_of(body, f)).collect()
    };
    let same = |one: &[NurbsSurface<3>], two: &[NurbsSurface<3>], what: &str| {
        for i in 0..6 {
            let (a, b) = (&one[i], &two[(6 + 4 - i) % 6]);
            for j in 0..=8 {
                for k in 0..=8 {
                    let (s, t) = (f64::from(j) / 8.0, f64::from(k) / 8.0);
                    let gap = point_normal(a, s, t)
                        .0
                        .distance(point_normal(b, 1.0 - t, 1.0 - s).0);
                    assert!(gap <= 1e-13, "{what}: face {i} at {s} {t}: {gap:e}");
                }
            }
        }
    };
    let (a, b) = (
        tangent(&ahead, &on).unwrap(),
        tangent(&back, &on_back).unwrap(),
    );
    same(
        &faces_of(&a.body, &a.faces.fill.faces),
        &faces_of(&b.body, &b.faces.fill.faces),
        "tangent",
    );
    let plain = |s: &[PatchSide]| n_sided(s, &mut PlainCx::new().cx(&doc())).unwrap();
    let (a, b) = (plain(&ahead), plain(&back));
    same(
        &faces_of(&a.body, &a.faces.faces),
        &faces_of(&b.body, &b.faces.faces),
        "plain",
    );
}
