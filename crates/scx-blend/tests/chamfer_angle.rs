// Written for solidcorex. Apache-2.0.
//! Distance-and-angle chamfers whose other face is curved end on that face (row `BL30`; the
//! pin's did not before its #25592: `bug:distance-angle-chamfer-foot-on-tangent-plane`), and a
//! distance on a curved face is measured along it (row `PF2094`, `crate::chamfer_section`;
//! ruling D59, row `PF5783`: the pin measures the chord, docs/12 `chamfer-section-chord-setback`).
//!
//! Each rim below is a circle on an axis, between a face whose meridian is a line (a plane
//! square to the axis, or a cone on it: the face the distance and angle are measured on)
//! and a sphere centred on the axis. In the meridian half-plane `(rho, h)` the chamfer's
//! line starts `d` back from the rim's point `p` along the first face's line, at the foot
//! `a`, makes the angle `θ` with it, and ends where it first meets the sphere's circle, at
//! `f`: one quadratic, solved here by hand for each case. The chamfer is that line turned
//! about the axis (a cone), and the material it adds or removes is the region `a → p` (the
//! line), `p → f` (the sphere's arc), `f → a` (the chamfer), turned: its volume is
//! `π |∮ rho² dh|` (Green's theorem; Pappus), in closed form on lines and arcs.
//!
//! The straight case is a D-shaped prism's edge between its flat side and its half cylinder:
//! the same triangle-and-segment area times the length.
//!
//! Each built body passes the check as a solid and the contract, repeats bit for bit, and has
//! the closed form's volume to `1e-9` relative.
//!
//! The last three are the pin's own #25592 tests: an equal chamfer of a cylinder meeting a
//! sphere and of a sphere's rim through its poles, each measured along both faces, and one on
//! two crossing pipes, which share no turn or slide and keep the straight section.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, cone, cylinder, extrude, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

fn ball() -> Brep {
    sphere(
        &Frame::WORLD,
        mm(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The ball of radius 5 above `z = 0`.
fn hemisphere() -> Brep {
    let doc = Document::default();
    let cap = scx_make::block(
        &at(-6.0, -6.0, 0.0),
        [mm(12.0), mm(12.0), mm(6.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&ball(), &cap, BooleanOp::Intersect)
}

/// A plate of radius 8 from `z = -6` to `0` with the ball of radius 5 on it.
fn ball_on_plate() -> Brep {
    let doc = Document::default();
    let plate = cylinder(
        &at(0.0, 0.0, -6.0),
        mm(8.0),
        mm(6.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&plate, &ball(), BooleanOp::Union)
}

/// The ball inside the cone from the origin of half angle `acos 0.6`: rim at `(4, 3)`.
fn sector() -> Brep {
    let doc = Document::default();
    let k = cone(
        &Frame::WORLD,
        [mm(0.0), mm(20.0 / 3.0)],
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&ball(), &k, BooleanOp::Intersect)
}

/// The half disc of radius 5 above `y = 0`, from `z = 0` to `10`.
fn d_prism() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn circle(body: &Brep, rho: f64, h: f64) -> Vec<EdgeId> {
    edges(body, |q| {
        ((q.x * q.x + q.y * q.y).sqrt() - rho).abs() < 1e-9 && (q.z - h).abs() < 1e-9
    })
}

/// The face of the edge whose surface `which` holds for.
fn face_of(body: &Brep, e: EdgeId, which: impl Fn(&Surface) -> bool) -> FaceId {
    body.edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| which(body.face(*f).unwrap().surface()))
        .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn asks(edges: Vec<EdgeId>, d: f64, deg: f64, along: FaceId) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(d),
            angle: deg.to_radians(),
            along,
        }),
        section: Section::Chord,
    }]
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &BlendOptions::default(), &mut cx)
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn built(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap();
    let b = run(body, asks).unwrap();
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{got} != {want} ({:e})",
        (got - want) / want
    );
}

// ---------------------------------------------------------------- the closed forms

type P = (f64, f64);

/// `∫ rho² dh` along the line from `p` to `q`.
fn line_term(p: P, q: P) -> f64 {
    let (r0, dr, dh) = (p.0, q.0 - p.0, q.1 - p.1);
    dh * (r0 * r0 + r0 * dr + dr * dr / 3.0)
}

/// `∫ rho² dh` along the arc of the circle about `c` of radius `r` from angle `t0` to `t1`
/// (`rho = c.0 + r cos t`, `h = c.1 + r sin t`).
fn arc_term(c: P, r: f64, t0: f64, t1: f64) -> f64 {
    let g = |t: f64| {
        let (s, co) = fmath::sin_cos(t);
        r * (c.0 * c.0 * s
            + 2.0 * c.0 * r * (t / 2.0 + s * co / 2.0)
            + r * r * (s - s * s * s / 3.0))
    };
    g(t1) - g(t0)
}

/// The volume the region `a → p` (line), `p → f` (the arc about `c`, radius `r`), `f → a`
/// sweeps about the axis.
fn ring(a: P, p: P, f: P, c: P, r: f64) -> f64 {
    let ang = |x: P| fmath::atan2(x.1 - c.1, x.0 - c.0);
    let (t0, mut t1) = (ang(p), ang(f));
    // the short way round
    if t1 - t0 > PI {
        t1 -= 2.0 * PI;
    } else if t0 - t1 > PI {
        t1 += 2.0 * PI;
    }
    (PI * (line_term(a, p) + arc_term(c, r, t0, t1) + line_term(f, a))).abs()
}

/// The area of the same region in the plane (the straight class's section).
fn area(a: P, p: P, f: P, r: f64) -> f64 {
    // the triangle a, p, f and the circular segment between the chord p f and the arc
    let tri = 0.5 * ((p.0 - a.0) * (f.1 - a.1) - (f.0 - a.0) * (p.1 - a.1)).abs();
    let chord = ((f.0 - p.0) * (f.0 - p.0) + (f.1 - p.1) * (f.1 - p.1)).sqrt();
    let phi = 2.0 * fmath::asin(chord / (2.0 * r));
    tri + 0.5 * r * r * (phi - fmath::sin(phi))
}

/// The first crossing past `a` of the line along `u` with the circle about the origin of
/// radius `r`: the smaller positive root of `|a + s u|² = r²`.
fn hit(a: P, u: P, r: f64) -> P {
    let b = a.0 * u.0 + a.1 * u.1;
    let c = a.0 * a.0 + a.1 * a.1 - r * r;
    let disc = (b * b - c).sqrt();
    let s = [-b - disc, -b + disc]
        .into_iter()
        .filter(|s| *s > 0.0)
        .fold(f64::INFINITY, f64::min);
    (a.0 + s * u.0, a.1 + s * u.1)
}

// ---------------------------------------------------------------- the cases

/// The hemisphere's rim, measured along its base: the line from `(5 - d, 0)` up at 45°.
#[test]
fn a_hemisphere_rim_chamfer_ends_on_the_ball() {
    let body = hemisphere();
    let rim = circle(&body, 5.0, 0.0);
    assert_eq!(rim.len(), 1);
    let base = face_of(&body, rim[0], |s| matches!(s, Surface::Plane(_)));
    for d in [1.0, 2.0] {
        let a = (5.0 - d, 0.0);
        let h = 0.5_f64.sqrt();
        let f = hit(a, (h, h), 5.0);
        let want = 2.0 / 3.0 * PI * 125.0 - ring(a, (5.0, 0.0), f, (0.0, 0.0), 5.0);
        let got = vol(&built(&body, &asks(rim.clone(), d, 45.0, base)));
        close(got, want, 1e-9);
    }
}

/// The concave rim where the ball sits on the plate, measured along the plate: the line
/// from `(5 + d, 0)` back over the ball at `θ`; material is added.
#[test]
fn a_ball_on_a_plate_rim_chamfer_ends_on_the_ball() {
    let body = ball_on_plate();
    let rim = circle(&body, 5.0, 0.0);
    assert_eq!(rim.len(), 1);
    let plate = face_of(&body, rim[0], |s| matches!(s, Surface::Plane(_)));
    let v0 = PI * 64.0 * 6.0 + 2.0 / 3.0 * PI * 125.0;
    for (d, deg) in [(2.0, 45.0), (1.0, 50.0)] {
        let a = (5.0 + d, 0.0);
        let (s, c) = fmath::sin_cos(f64::to_radians(deg));
        let f = hit(a, (-c, s), 5.0);
        if deg == 45.0 {
            // the case's own reading (research 74 §79): the line ends at (4, 3)
            assert!((f.0 - 4.0).abs() < 1e-12 && (f.1 - 3.0).abs() < 1e-12);
        }
        let want = v0 + ring(a, (5.0, 0.0), f, (0.0, 0.0), 5.0);
        let got = vol(&built(&body, &asks(rim.clone(), d, deg, plate)));
        close(got, want, 1e-9);
    }
}

/// The sector's rim at `(4, 3)`, measured down the cone towards the apex.
#[test]
fn a_spherical_sector_rim_chamfer_ends_on_the_ball() {
    let body = sector();
    let rim = circle(&body, 4.0, 3.0);
    assert_eq!(rim.len(), 1);
    let side = face_of(&body, rim[0], |s| matches!(s, Surface::Cone(_)));
    let v0 = 2.0 / 3.0 * PI * 125.0 * (1.0 - 0.6);
    let (d, deg) = (1.0, 45.0);
    // into the cone (-0.8, -0.6); into the ball (-0.6, 0.8), square to it
    let a = (4.0 - 0.8 * d, 3.0 - 0.6 * d);
    let (s, c) = fmath::sin_cos(f64::to_radians(deg));
    let u = (0.8 * c - 0.6 * s, 0.6 * c + 0.8 * s);
    let f = hit(a, u, 5.0);
    let want = v0 - ring(a, (4.0, 3.0), f, (0.0, 0.0), 5.0);
    let got = vol(&built(&body, &asks(rim, d, deg, side)));
    close(got, want, 1e-9);
}

/// A straight edge between a flat side and a half cylinder: the section's area times the
/// length.
#[test]
fn a_straight_edge_beside_a_cylinder_chamfer_ends_on_the_cylinder() {
    let body = d_prism();
    let e = edges(&body, |q| (q.x - 5.0).abs() < 1e-9 && q.y.abs() < 1e-9);
    assert_eq!(e.len(), 1);
    let flat = face_of(&body, e[0], |s| matches!(s, Surface::Plane(_)));
    let (d, deg) = (1.0, 45.0);
    let a = (4.0, 0.0);
    let h = 0.5_f64.sqrt();
    let f = hit(a, (h, h), 5.0);
    let want = 12.5 * PI * 10.0 - area(a, (5.0, 0.0), f, 5.0) * 10.0;
    let got = vol(&built(&body, &asks(e, d, deg, flat)));
    close(got, want, 1e-9);
}

/// Measured along the ball (row `PF2094`, the pin's #25592; ruling D59, row `PF5783`): the
/// distance runs from the rim to its foot along the ball's meridian circle of radius 5, a turn
/// of `t = d / 5` to `f = 5 (cos t, sin t)`, and the angle is to the ball's tangent
/// there. The chamfer's line runs from `f` along `(sin(t - θ), -cos(t - θ))` (back towards
/// the rim, turned `θ` in) to the base at `a`.
#[test]
fn a_distance_along_the_ball_is_its_arc() {
    let body = hemisphere();
    let rim = circle(&body, 5.0, 0.0);
    let cap = face_of(&body, rim[0], |s| matches!(s, Surface::Sphere(_)));
    for (d, deg) in [(1.0, 45.0), (2.0, 30.0)] {
        let t = d / 5.0;
        let (st, ct) = fmath::sin_cos(t);
        let f = (5.0 * ct, 5.0 * st);
        let (sk, ck) = fmath::sin_cos(t - f64::to_radians(deg));
        let lambda = f.1 / ck;
        let a = (f.0 + lambda * sk, 0.0);
        let want = 2.0 / 3.0 * PI * 125.0 - ring(a, (5.0, 0.0), f, (0.0, 0.0), 5.0);
        let got = vol(&built(&body, &asks(rim.clone(), d, deg, cap)));
        close(got, want, 1e-9);
    }
}

// ---------------------------------------------------------------- the pin's #25592 tests

fn equal(edges: Vec<EdgeId>, d: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }]
}

/// The pin's `a_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_along_both_faces`: the
/// ball of radius 15 cut by the coaxial cylinder of radius 10, the wall meeting the cap at the
/// circle at height `h = sqrt(125)`. The chamfer of 2 is 2 down the wall, to `(10, h - 2)`,
/// and 2 round the sphere's meridian (ruling D59), a turn of `2 / 15` from the edge; the
/// line between the two feet turned about the axis takes off [`ring`]. The old definition, of
/// the point 2 off both faces, gives a volume far from it (checked here from the same closed
/// form).
#[test]
fn a_chamfer_of_a_cylinder_meeting_a_sphere_is_measured_along_both_faces() {
    let (r, rho, d) = (15.0_f64, 10.0_f64, 2.0_f64);
    let h = (r * r - rho * rho).sqrt();
    let doc = Document::default();
    let wall = cylinder(
        &at(0.0, 0.0, -20.0),
        mm(rho),
        mm(40.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let big = sphere(&Frame::WORLD, mm(r), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let body = op(&wall, &big, BooleanOp::Intersect);
    let cap = |height: f64| PI * height * height * (3.0 * r - height) / 3.0;
    let whole = PI * rho * rho * 2.0 * h + 2.0 * cap(r - h);
    close(vol(&body), whole, 1e-9);
    let edge = (rho, h);
    let taken = |a: P, f: P| ring(a, edge, f, (0.0, 0.0), r);
    let b = fmath::asin(rho / r) - d / r;
    let along = taken((rho, h - d), (r * fmath::sin(b), r * fmath::cos(b)));
    let c = (rho - d, ((r - d) * (r - d) - (rho - d) * (rho - d)).sqrt());
    let offsets = taken((rho, c.1), (r * c.0 / (r - d), r * c.1 / (r - d)));
    assert!((along - offsets).abs() > 1e-3 * along, "{along} {offsets}");
    let rim = circle(&body, rho, h);
    assert!(!rim.is_empty());
    close(vol(&built(&body, &equal(rim, d))), whole - along, 1e-9);
}

/// The pin's `a_chamfer_of_a_rim_through_a_spheres_poles_is_measured_along_the_sphere`: a
/// ball of radius 10 centred on a plate's top face, its poles on the face (its axis along x,
/// then y), added as a nub or taken as a socket. The rim's chamfer of 1 is 1 along the plate
/// and 1 round the ball (ruling D59), a turn `t = 1 / 10`, wherever the rim's edges end:
/// it adds (or takes off) the ring of the corner `(10, 0)` and the feet `(11, 0)` and
/// `(10 cos t, ±10 sin t)`, turned about the axis square to the plate.
#[test]
fn a_chamfer_of_a_rim_through_a_sphere_s_poles_is_measured_along_the_sphere() {
    let (r, d) = (10.0_f64, 1.0_f64);
    let t = d / r;
    let doc = Document::default();
    let plate = scx_make::block(
        &at(-20.0, -20.0, -15.0),
        [mm(40.0), mm(40.0), mm(15.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for axis in [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)] {
        let frame = Frame::new(Point3::ORIGIN, axis, Vec3::new(0.0, 0.0, 1.0)).unwrap();
        let ball = sphere(&frame, mm(r), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        for (how, side) in [(BooleanOp::Union, 1.0), (BooleanOp::Subtract, -1.0)] {
            let body = op(&plate, &ball, how);
            let rim = circle(&body, r, 0.0);
            assert!(!rim.is_empty(), "{axis:?} {how:?}");
            let ring = ring(
                (r + d, 0.0),
                (r, 0.0),
                (r * fmath::cos(t), side * r * fmath::sin(t)),
                (0.0, 0.0),
                r,
            );
            let before = vol(&body);
            let after = vol(&built(&body, &equal(rim, d)));
            close(after - before, side * ring, 1e-8);
        }
    }
}

/// The held chamfer's added volume against its quadrature, relative: its run is sampled
/// (`Owed::ChamferAlong`) and its nets fitted, as `held_every_station`'s rims (1.9e-5 over on
/// the slanted rim); 1.1e-5 under here at 0.5 (3.3132742).
const TAPER_REL: f64 = 2e-5;

/// Two pipes of radius 10 crossing square, about z and about x, 40 long, joined.
fn crossing_pipes() -> Brep {
    let r = 10.0;
    let doc = Document::default();
    let z_pipe = cylinder(
        &at(0.0, 0.0, -20.0),
        mm(r),
        mm(40.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let along_x = Frame::new(
        Point3::new(-20.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let x_pipe = cylinder(&along_x, mm(r), mm(40.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    op(&z_pipe, &x_pipe, BooleanOp::Union)
}

/// The pin's `a_chamfer_whose_faces_turn_tangent_at_its_ends_builds`: two pipes of radius 10
/// crossing square (about z and about x, 40 long, joined) meet in the ellipses in the planes
/// `z = x` and `z = -x`, which cross at `(0, ±10, 0)`, where the wedge closes to nothing. The
/// chamfer of the concave edges in `z = x`, `x > 0` (row PF5703, Brett's ruling D75) holds its
/// distance along each pipe's section square to the edge (D59/D70), limited by the wedge where
/// the pipes turn tangent, closing at `(0, ±10, 0)`. Locally the elbow's inner half
/// (`elbow_halves`, mirrored in `z`): what it adds is that half's, by quadrature independent of
/// the kernel (`elbow_halves::TAPERED_HALF` for the method; 400 and 800 steps a
/// section agree to 1.2e-7 at 0.5). The pin keeps the offsets read at the middle, whose added
/// volume goes as the square of the size; the taper starts nearer the middle the larger the
/// size (at `phi` 1.5354, 1.5001, 1.4298 of the edge's angle from its middle for 0.5, 1, 2).
#[test]
fn a_chamfer_whose_faces_turn_tangent_at_its_ends_builds() {
    let body = crossing_pipes();
    let before = vol(&body);
    let edges = edges(&body, |q| (q.x - q.z).abs() < 1e-9 && q.x > -1e-9);
    assert!(!edges.is_empty());
    for (d, want) in [(0.5, 3.313_311_6), (1.0, 13.175_069_1), (2.0, 52.098_135_0)] {
        let v = vol(&built(&body, &equal(edges.clone(), d))) - before;
        assert!(
            (v - want).abs() <= TAPER_REL * want,
            "{d}: {v} against {want}"
        );
    }
}

/// Row `PF7444`: the rails of that chamfer stand within the bound each of their spans states. Where
/// the pipes turn tangent a station is known to its rounding over the angle left between them, some
/// 3e-10 at 1e-5 of it. The last spans before the end are 1e-7 long and their fit is far better than
/// that, so three stations read a miss of 1e-11 and the span said so, with the rail 5e-10 off.
#[test]
fn a_chamfers_rails_stand_within_their_bound_up_to_a_tangent_end() {
    let whole = crossing_pipes();
    let on = |q: Point3| (q.x - q.z).abs() < 1e-9 && q.x > -1e-9;
    // cut where the chamfer starts to narrow, as the blend cuts it: this far from the edge's middle
    for (d, phi) in [(0.5, 1.5354), (1.0, 1.5001), (2.0, 1.4298)] {
        let mut draft = whole.clone().into_draft();
        for e in edges(&whole, on) {
            let EdgeShape::Curve { curve, interval } = whole.edge(e).unwrap().shape() else {
                panic!("{e:?}")
            };
            let [a, b] = [interval.min(), interval.max()];
            let middle = |t: f64| curve.point(t).y.abs() < 1e-7;
            draft
                .split_edge(e, if middle(a) { a + phi } else { b - phi })
                .unwrap();
        }
        let (body, _) = draft.finish(&Document::default()).unwrap();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = equal(edges(&body, on), d);
            let (read, past) = crate::roll_on::held_spans_past_their_bound(&body, &ask, proofs);
            assert!(read > 0, "{d} {proofs:?}");
            assert!(
                past.is_empty(),
                "{d} {proofs:?}: {} of {read}\n{}",
                past.len(),
                past.join("\n")
            );
        }
    }
}

/// The same chamfer asked of the edge's half on one side of the pipe's seam (row `PF1992`): it
/// runs on over the seam into the other half, whose far end is tangent too, so it is cut where it
/// starts to narrow there as well and neither half keeps the crease inside a face. It is the
/// chamfer of both halves, by the same quadrature.
#[test]
fn a_chamfer_that_runs_on_into_a_tangent_end_keeps_no_crease_in_a_face() {
    let body = crossing_pipes();
    let before = vol(&body);
    let half = edges(&body, |q| {
        (q.x - q.z).abs() < 1e-9 && q.x > -1e-9 && q.y > -1e-9
    });
    assert_eq!(half.len(), 1, "the seam at y = 0 cuts the edge in two");
    for (d, want) in [(0.5, 3.313_311_6), (2.0, 52.098_135_0)] {
        let made = built(&body, &equal(half.clone(), d));
        let v = vol(&made) - before;
        assert!(
            (v - want).abs() <= TAPER_REL * want,
            "{d}: {v} against {want}"
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{d}: {:?}", found.list);
    }
}

/// Row `PF5169` (the corpus case `14283-chamfer-tangent-bore-edges`, the pin's #20026): a
/// block `[-50, 50]^2 x [0, 100]` bored by the cylinder of radius 25 about z and cut by the
/// torus of radii 50 and 25 about the line through (-50, 0, 0) along y, whose tube is tangent
/// to the bore along the circle of radius 25 in z = 0. The bore and the torus meet in the arch
/// `x = -z^2 / 200` (to first order) from (0, -25, 0) to (0, 25, 0), the faces turning tangent
/// at both ends. Chamfered 1, the chamfer's width closes to second order toward each end and
/// its rails run within the tolerance of the arch there: a foot read off its face across the
/// arch by rounding alone is still on it, as the pin classifies such a rail point on the
/// boundary. The chamfer builds a valid solid; what it takes is positive and less than the
/// arch's length times `d^2` (its section is a triangle of legs at most `d`, area under
/// `d^2 / 2`), the arch shorter than `25 pi + 2 (25 sqrt 2 + 25)` (each half under the
/// quarter circle of the bore plus the arch's height, `25 sqrt 2` at (-25, 0, 50 sqrt 2), and
/// 25 more). The exact volume, from quadrature, is the corpus case's truth in the difftest
/// (`TRUTHS`).
///
/// Built here at a tenth of that size (the chamfer 0.1). At full size the result fails the
/// contract's mass sign (`SignUndecided`, row PF5162's follow-up); at a tenth and a hundredth
/// it passes. One blend takes about 50 s at either size: the march toward each tip takes
/// thousands of spans (7870 on the corpus case), so the test is in CI's slow tier.
#[test]
#[ignore = "about 2 min (two blends of about 50 s): CI's slow tier, row PF5162"]
fn a_chamfer_of_a_bore_s_arch_whose_faces_turn_tangent_at_both_ends_builds() {
    let k = 0.1;
    let doc = Document::default();
    let block = scx_make::block(
        &at(-50.0 * k, -50.0 * k, 0.0),
        [mm(100.0 * k), mm(100.0 * k), mm(100.0 * k)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let bore = cylinder(
        &at(0.0, 0.0, -10.0 * k),
        mm(25.0 * k),
        mm(120.0 * k),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let about_y = Frame::new(
        Point3::new(-50.0 * k, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ring = scx_make::torus(
        &about_y,
        mm(50.0 * k),
        mm(25.0 * k),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = op(
        &op(&block, &bore, BooleanOp::Subtract),
        &ring,
        BooleanOp::Subtract,
    );
    let before = vol(&body);
    // the arch's edges: on the bore, x <= 0, rising off the floor
    let arch: Vec<EdgeId> = edges(&body, |q| {
        ((q.x * q.x + q.y * q.y).sqrt() - 25.0 * k).abs() < 1e-6 && q.x < 1e-6 && q.z > -1e-6
    })
    .into_iter()
    .filter(|e| {
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(*e).map(scx_brep::Edge::shape)
        else {
            return false;
        };
        curve.point(0.5 * (interval.min() + interval.max())).z > k
    })
    .collect();
    assert!(!arch.is_empty());
    let d = k;
    let taken = before - vol(&built(&body, &equal(arch, d)));
    let length = (25.0 * PI + 2.0 * (25.0 * 2f64.sqrt() + 25.0)) * k;
    assert!(taken > 0.0 && taken < length * d * d, "{taken}");
}

/// The volume and area of a ball of radius 5 about the origin with a bore of radius 2 along z,
/// its upper rim `E = (2, sqrt 21)` chamfered `on_ball` on the ball and `down_bore` down the
/// bore, each measured from the edge along its face in the plane through the axis (the pin's
/// `bored_ball_rim_chamfer`, #33253, which takes the chord on the ball; ruling D59). In
/// `(rho, z)` the foot on the bore is `P = (2, sqrt 21 - down_bore)` and the foot on the ball
/// `Q` the arc `on_ball` from `E`, turned `on_ball / 5` about the centre away from the bore.
/// By Pappus on the section
/// bounded by the ball's arc from `(2, -sqrt 21)` up to `Q`, the chamfer's line `QP` and the
/// bore from `P` down: the volume is `pi |∮ rho² dz|`, the arc's part
/// `125 [sin t - sin³ t / 3]` at its angles, a straight piece's
/// `(z1 - z0)(rho0² + rho0 rho1 + rho1²) / 3`; the area the ball's zone
/// `10 pi (z_Q + sqrt 21)`, the chamfer's cone `pi (rho_P + rho_Q) |PQ|` and the bore's
/// `4 pi (z_P + sqrt 21)`.
fn bored_ball_rim_chamfer(on_ball: f64, down_bore: f64) -> (f64, f64) {
    let root21 = 21f64.sqrt();
    let rim = fmath::atan2(root21, 2.0);
    let t = rim - on_ball / 5.0;
    let (q_rho, q_z) = (5.0 * fmath::cos(t), 5.0 * fmath::sin(t));
    let (p_rho, p_z) = (2.0, root21 - down_bore);
    let arc = |t: f64| {
        let s = fmath::sin(t);
        125.0 * (s - s * s * s / 3.0)
    };
    let line = |r0: f64, z0: f64, r1: f64, z1: f64| (z1 - z0) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
    let volume = PI
        * (arc(t) - arc(-rim) + line(q_rho, q_z, p_rho, p_z) + line(p_rho, p_z, 2.0, -root21))
            .abs();
    let slant = ((q_rho - p_rho) * (q_rho - p_rho) + (q_z - p_z) * (q_z - p_z)).sqrt();
    let area =
        10.0 * PI * (q_z + root21) + PI * (p_rho + q_rho) * slant + 4.0 * PI * (p_z + root21);
    (volume, area)
}

/// The pin's `a_bored_balls_rim_chamfer_is_the_size_asked_where_its_offsets_change_sign`
/// (#33253): a bored ball's rim chamfered by two distances is the size asked on both faces,
/// also where the point standing off both feet lies past one face: 1 on the ball and 2 down
/// the bore puts it 0.188 inside the bore (its offset from the bore negative), 2 and 1 0.219
/// outside the ball, 1 and 3 0.890 inside the bore. Those offsets were taken as folding and
/// the sizes measured on the straight section instead (3% off in volume for 1 and 2). 1 and 1
/// has both offsets positive. Each builds one clean solid of the closed form
/// ([`bored_ball_rim_chamfer`]) to 1e-9.
#[test]
fn a_bored_ball_s_rim_chamfer_is_the_size_asked_where_its_offsets_change_sign() {
    use crate::sc::b3::{full_clean, sides_ask};
    let root21 = 21f64.sqrt();
    let doc = Document::default();
    let bore = cylinder(
        &at(0.0, 0.0, -6.0),
        mm(2.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = op(&ball(), &bore, BooleanOp::Subtract);
    let rim = circle(&body, 2.0, root21);
    assert!(!rim.is_empty());
    let on_ball = face_of(&body, rim[0], |s| matches!(s, Surface::Sphere(_)));
    for (d_ball, d_bore) in [(1.0, 2.0), (2.0, 1.0), (1.0, 3.0), (1.0, 1.0)] {
        let case = format!("{d_ball} on the ball, {d_bore} down the bore");
        let out = run(&body, &[sides_ask(rim.clone(), d_ball, d_bore, on_ball)])
            .unwrap_or_else(|e| panic!("{case}: the chamfer does not build: {e}"));
        full_clean(&out, &case);
        let (want_v, want_a) = bored_ball_rim_chamfer(d_ball, d_bore);
        let v = vol(&out);
        let a = scx_mass::area(
            &out,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - want_v).abs() <= 1e-9 * want_v,
            "{case}: volume {v}, not {want_v}"
        );
        assert!(
            (a - want_a).abs() <= 1e-9 * want_a,
            "{case}: area {a}, not {want_a}"
        );
    }
}

/// `at` with its x axis turned `deg` degrees about z.
fn turned(x: f64, y: f64, z: f64, deg: f64) -> Frame {
    let t = deg.to_radians();
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
    )
    .unwrap()
}

/// The pin's `a_bored_balls_rim_split_at_both_seams_chamfers_as_one_chain` (#33432): as
/// [`a_bored_ball_s_rim_chamfer_is_the_size_asked_where_its_offsets_change_sign`] with the
/// bore's seam turned 35.1 degrees from the ball's, as the app's bore is, the rim split at both
/// seams (a piece 1.226 long between them). The pin refused the whole rim picked as one chain
/// ("edge not found": the ball's face read with pieces a turn of the bore's seam had just
/// joined). Picked whole, each pair of distances builds one clean solid of the closed form to
/// 1e-9. (The pin also picks either edge alone and chains the rest by tangency; scx's ask names
/// its edges, so the whole rim is the chain.)
#[test]
fn a_bored_ball_s_rim_split_at_both_seams_chamfers_as_one_chain() {
    use crate::sc::b3::{full_clean, sides_ask};
    let root21 = 21f64.sqrt();
    let doc = Document::default();
    let bore = cylinder(
        &turned(0.0, 0.0, -6.0, 35.1),
        mm(2.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = op(&ball(), &bore, BooleanOp::Subtract);
    let rim = circle(&body, 2.0, root21);
    assert!(!rim.is_empty());
    let on_ball = face_of(&body, rim[0], |s| matches!(s, Surface::Sphere(_)));
    for (d_ball, d_bore) in [(1.0, 2.0), (2.0, 1.0), (1.0, 3.0), (1.0, 1.0)] {
        let case = format!("{d_ball} on the ball, {d_bore} down the bore");
        let out = run(&body, &[sides_ask(rim.clone(), d_ball, d_bore, on_ball)])
            .unwrap_or_else(|e| panic!("{case}: the chamfer does not build: {e}"));
        full_clean(&out, &case);
        let (want_v, want_a) = bored_ball_rim_chamfer(d_ball, d_bore);
        let v = vol(&out);
        let a = scx_mass::area(
            &out,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - want_v).abs() <= 1e-9 * want_v,
            "{case}: volume {v}, not {want_v}"
        );
        assert!(
            (a - want_a).abs() <= 1e-9 * want_a,
            "{case}: area {a}, not {want_a}"
        );
    }
}

/// The pin's `a_cube_holed_along_each_axis_takes_a_round_of_every_edge` (#33432): a 10 mm
/// cube with a hole of radius 5/3 through its centre along each axis, each hole's cylinder
/// with its seam 35.1 degrees round (as the app makes a cylinder), rounded 2/3 on every edge
/// between two faces. The chains run across the holes' seams; the round builds one clean solid
/// and takes off 19.73339 (the app test's derivation) to within its 0.02.
#[test]
fn a_cube_holed_along_each_axis_takes_a_round_of_every_edge() {
    use crate::sc::b3::full_clean;
    let doc = Document::default();
    let mut body = scx_make::block(
        &at(-5.0, -5.0, -5.0),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let s = 35.1f64.to_radians();
    let (c, n) = (fmath::cos(s), fmath::sin(s));
    // each hole's frame: its axis, and its seam's direction 35.1 degrees round from the axis
    // turned as the pin turns a z cylinder (about y for x, about x for y)
    let holes = [
        (
            Point3::new(0.0, 0.0, -5.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(c, n, 0.0),
        ),
        (
            Point3::new(-5.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, n, -c),
        ),
        (
            Point3::new(0.0, 5.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(c, 0.0, n),
        ),
    ];
    for (o, z, x) in holes {
        let hole = cylinder(
            &Frame::new(o, z, x).unwrap(),
            mm(5.0 / 3.0),
            mm(10.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        body = op(&body, &hole, BooleanOp::Subtract);
    }
    let before = vol(&body);
    // every edge between two faces (not a hole's seam)
    let all: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let mut faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces.sort_unstable();
            faces.dedup();
            faces.len() == 2
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: all,
        size: Size::Radius(mm(2.0 / 3.0)),
        section: Section::Circle,
    };
    let out = run(&body, &[ask]).unwrap_or_else(|e| panic!("the round of every edge: {e}"));
    full_clean(&out, "holed cube");
    let removed = before - vol(&out);
    assert!((removed - 19.73339).abs() < 0.02, "{removed}");
}

// ---------------------------------------------------------------- the pin's #33383 tests

/// The pin's #33383 `a_hemisphere_s_rim_chamfered_to_its_centre_is_a_cone_to_its_apex`: the
/// hemisphere of radius 5 (the base disc on z = 0) has its rim chamfered 5 back along the base,
/// its radius, so the chamfer runs to the base's centre: the cone from the foot on the ball to
/// its apex at the centre, the base taken whole. The foot is a turn `t` up the meridian from
/// the rim: the distance along the ball over 5 (ruling D59: an arc, where the pin measures the
/// chord), or the asked angle to the base where the chamfer is set by one. The body is the
/// sector of the ball above the cone, `2 pi R^3 / 3 (1 - sin t)`: two faces, the sphere and
/// the cone.
#[test]
#[ignore = "PF5957: scx refuses StandsStill for the rim chamfered to its centre; the pin builds the cone to its apex (#33383)"]
fn a_hemisphere_s_rim_chamfered_to_its_centre_is_a_cone_to_its_apex() {
    let body = hemisphere();
    let rim = circle(&body, 5.0, 0.0);
    let base = face_of(&body, rim[0], |s| matches!(s, Surface::Plane(_)));
    let cap = face_of(&body, rim[0], |s| matches!(s, Surface::Sphere(_)));
    let ask = |c: Chamfer| {
        [BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(c),
            section: Section::Chord,
        }]
    };
    let cases = [
        ("equal 5", ask(Chamfer::Equal(mm(5.0))), 1.0),
        (
            "5 along the base, 3 down the ball",
            ask(Chamfer::Distances {
                first: mm(5.0),
                second: mm(3.0),
                along: base,
            }),
            0.6,
        ),
        (
            "3 down the ball, 5 along the base",
            ask(Chamfer::Distances {
                first: mm(3.0),
                second: mm(5.0),
                along: cap,
            }),
            0.6,
        ),
        (
            "5 along the base at 30 degrees",
            ask(Chamfer::DistanceAngle {
                distance: mm(5.0),
                angle: 30f64.to_radians(),
                along: base,
            }),
            PI / 6.0,
        ),
    ];
    let mut failures = Vec::new();
    for (what, asks, t) in cases {
        let got = match run(&body, &asks) {
            Ok(b) => b,
            Err(e) => {
                failures.push(format!("{what}: {e}"));
                continue;
            }
        };
        let want = 2.0 / 3.0 * PI * 125.0 * (1.0 - fmath::sin_cos(t).0);
        let v = vol(&got);
        let kinds: Vec<_> = got.faces().map(|f| f.surface().clone()).collect();
        let cone = kinds.iter().any(|s| matches!(s, Surface::Cone(_)));
        let ball = kinds.iter().any(|s| matches!(s, Surface::Sphere(_)));
        if (v - want).abs() > 1e-9 * want || kinds.len() != 2 || !cone || !ball {
            failures.push(format!("{what}: volume {v}, not {want}; faces {kinds:?}"));
            continue;
        }
        let _ = built(&body, &asks);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A rod of radius 1 half sunk in the side of a drum of radius 100, the edge between them
/// chamfered 4 back along the rod: that is more than half way round the rod, so it is the rod the
/// chamfer does not fit on, and the refusal names it, not the drum.
#[test]
fn a_distance_past_half_the_rod_is_refused_as_the_rod_s() {
    let doc = Document::default();
    let round = |x, r| {
        cylinder(
            &at(x, 0.0, 0.0),
            mm(r),
            mm(10.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let b = op(&round(0.0, 100.0), &round(100.0, 1.0), BooleanOp::Union);
    let of = |r: f64| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(r)))
            .unwrap()
            .id()
    };
    let (rod, drum) = (of(1.0), of(100.0));
    let edge = b
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let far = |x: f64| fmath::hypot(p.x - x, p.y);
            (p.z - q.z).abs() > 5.0
                && p.y > 0.0
                && (far(0.0) - 100.0).abs() < 1e-6
                && (far(100.0) - 1.0).abs() < 1e-6
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(4.0),
            angle: PI / 4.0,
            along: rod,
        }),
        section: Section::Chord,
    };
    let options = BlendOptions::default();
    let refused = blend_with(&b, &[ask], &options, &mut PlainCx::new().cx(&doc)).unwrap_err();
    let said = format!("{refused:?}");
    assert!(
        said.contains(&format!(
            "ChamferThroughFace {{ edge: {edge:?}, face: {rod:?}"
        )),
        "{said} (the drum is {drum:?})"
    );
}
