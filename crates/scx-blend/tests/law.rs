// Written for solidcorex. Apache-2.0.
//! Size laws and the Smooth and Conic sections against closed forms (the 80 `BL17b` truth).
//!
//! On the block's top front edge (a right angle between the planes `z = 10` and `y = 0`, 10
//! long) every section lies in the plane square to the edge, so the blend takes from each
//! cross-section the region between the section and the corner, and from the block that
//! area swept along the edge:
//!
//! - a ball of radius `r` takes `r^2 (1 - π/4)` from each cross-section, so a linear radius
//!   law `r0 → r1` over the length `L` takes `(1 - π/4) L (r0^2 + r0 r1 + r1^2) / 3`;
//! - a chord-width law `w` is the radius law `w / √2` at the right angle;
//! - a Smooth section of `EqualArea` fullness takes the circle's area (its definition);
//! - the parabola (`rho = 1/2`) takes a third of its control triangle `r^2 / 2`, and
//!   `rho = √2 - 1` is the circle;
//! - near its feet a Gⁿ section meets its plane with contact of order `n + 1`: its distance
//!   to the plane falls as the `n + 1`th power of the distance along the plane.
//!
//! The areas are read off the made face itself: its sections (the net's rows across the
//! edge) sampled and closed at the corner, each held to its closed form within the net's
//! certified bound times the section's length; the volume is their three-point Gauss sum
//! along the edge (exact for the quadratic area of a linear law). Each blended body checks
//! as a solid and under the contract, and its volume is read through `scx_mass`: the
//! estimate, and the certified enclosure, both held to the block's volume less the closed
//! form (the net's gap to the definition is inside the enclosure's allowance).
//!
//! A rolling ball whose radius grows linearly is the cone through the balls' characteristic
//! circles (row `BL56c`), its volume the conic sections' area swept along the edge; a curved
//! rolling-ball law is refused by name.
//!
//! A law of several pieces (a B-spline, row `PT200`) is blended on its edge cut at its
//! breaks: each piece's face reads its own piece back, section by section, against the
//! B-spline evaluated by de Boor's algorithm (not the pieces it was extracted to), and the
//! body's volume is the closed form summed piece by piece: a linear piece as above, a
//! quadratic piece's `r^2` (a quartic) by three-point Gauss, exact for it. A rolling-ball
//! law with a corner is refused by name; one whose pieces run on one line is its cone.
//!
//! A law that is zero at an end of its edge is a round that closes to the vertex there (row
//! `PF535`), held to the same closed forms. A law with a zero inside, one zero beside a
//! round of some width, and a law whose vertex is off the edge, are refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, EdgeLaw, EdgeOverflow, InsertError, PlanError, SetbackWhy,
    Size, SizeError, TraceError, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, enclose_net_volume, enclose_volume, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{BlendError, Fullness, LawRound, Measure, Rho, Section, SmoothOrder};
use scx_surface::{NetProof, Surface};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::mesh as oracle;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The block's top front edge, from `(0, 0, 10)` to `(10, 0, 10)`, and its vertex at
/// `x = 0`.
fn top_front(body: &Brep) -> (EdgeId, VertexId) {
    let q = Point3::new(5.0, 0.0, 10.0);
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let v = e
        .ends()
        .into_iter()
        .find(|v| {
            body.vertex(*v)
                .is_some_and(|x| (x.point() - Point3::new(0.0, 0.0, 10.0)).length() < 1e-9)
        })
        .unwrap();
    (e.id(), v)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

/// The made face of an ask on the block's top front edge: its surface, its uv box, and
/// the net's certified bound.
#[derive(Clone)]
struct Made {
    body: Brep,
    surface: Surface,
    u: [f64; 2],
    v: [f64; 2],
    bound: f64,
}

/// The block blended by `ask`, checked as a solid, and its one made face.
fn made_face(ask: BlendAsk) -> Made {
    let body = block();
    let got = run(&body, &[ask]).unwrap();
    let out = got.done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.made.len(), 1);
    made_of(&out, got.made[0].face())
}

/// Face `face` of `out`, the block blended.
fn made_of(out: &Brep, face: FaceId) -> Made {
    let face = out.face(face).unwrap();
    let uv = face.uv_box().unwrap();
    let surface = face.surface().clone();
    let bound = match &surface {
        Surface::Procedural(p) => match p.proof() {
            NetProof::Certified { bound } => bound,
            other @ (NetProof::Unproven { .. } | NetProof::Deferred { .. }) => {
                panic!("the net is certified: {other:?}")
            }
        },
        _ => 0.0,
    };
    Made {
        body: out.clone(),
        surface,
        u: [uv.x_interval().min(), uv.x_interval().max()],
        v: [uv.y_interval().min(), uv.y_interval().max()],
        bound,
    }
}

const SAMPLES: usize = 4000;

/// The samples' chord error on the area: well under `r^2 (π / SAMPLES)^2`.
const CHORD: f64 = 1e-6;

impl Made {
    /// The parameter `u` whose section lies in the plane `x`, by bisection (the net's rows
    /// across the edge run with `x`).
    fn u_at(&self, x: f64) -> f64 {
        let vm = 0.5 * (self.v[0] + self.v[1]);
        let at = |u: f64| self.surface.point(Point2::new(u, vm)).x;
        let [mut a, mut b] = self.u;
        let rising = at(b) > at(a);
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if (at(m) < x) == rising {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    }

    /// The area between the section in the plane `x` and the corner `(y, z) = (0, 10)`, and
    /// the section's length; every sample in that plane.
    fn area_at(&self, x: f64) -> (f64, f64) {
        let u = self.u_at(x);
        let pts: Vec<Point3> = (0..=SAMPLES)
            .map(|k| {
                let t = k as f64 / SAMPLES as f64;
                let v = self.v[0] + (self.v[1] - self.v[0]) * t;
                self.surface.point(Point2::new(u, v))
            })
            .collect();
        let mut ring = vec![(0.0, 10.0)];
        let mut length = 0.0;
        for (k, q) in pts.iter().enumerate() {
            assert!(
                (q.x - x).abs() < 1e-6,
                "a section off its plane: {q:?} at {x}"
            );
            ring.push((q.y, q.z));
            if k > 0 {
                length += (*q - pts[k - 1]).length();
            }
        }
        let mut twice = 0.0;
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            twice += a.0 * b.1 - b.0 * a.1;
        }
        (0.5 * twice.abs(), length)
    }

    /// Each section's area at `x = 0.5 .. 9.5` against `want(x)`, within the net's bound
    /// times the section's length and the samples' chord error; the three-point Gauss
    /// volume over the edge against `volume`.
    fn holds(&self, want: impl Fn(f64) -> f64, volume: f64) {
        for k in 0..10 {
            let x = 0.5 + f64::from(k);
            let (a, len) = self.area_at(x);
            let room = self.bound * len + CHORD;
            assert!(
                (a - want(x)).abs() <= room,
                "area {a} at x = {x}, want {} within {room}",
                want(x)
            );
        }
        let g = 0.6_f64.sqrt();
        let (mut got, mut room) = (0.0, 0.0);
        for (s, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
            let (a, len) = self.area_at(5.0 + 5.0 * s);
            got += 5.0 * w * a;
            room += 5.0 * w * (self.bound * len + CHORD);
        }
        assert!(
            (got - volume).abs() <= room,
            "volume {got}, want {volume} within {room}"
        );
        self.mass(volume);
    }

    /// The enclosure of the body with the face as its net, at `width`, holds the block less
    /// the `removed` closed form; so does the enclosure of the definition, which reads the
    /// certified net padded by its bound times its area (`scx_mass` `net_pad`, io4 slice 3)
    /// and so holds the net's enclosure's truth too.
    fn enclosure(&self, removed: f64, width: f64) {
        let truth = 1000.0 - removed;
        let enc =
            enclose_net_volume(&self.body, width, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(
            enc.holds(truth),
            "enclosure [{}, {}] misses {truth}",
            enc.lo,
            enc.hi
        );
        let defined =
            enclose_volume(&self.body, width, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(
            defined.holds(truth),
            "definition's enclosure [{}, {}] misses {truth}",
            defined.lo,
            defined.hi
        );
    }

    /// The body's volume through `scx_mass`, against the block less the `removed` closed
    /// form: the estimate within its stated error.
    fn mass(&self, removed: f64) {
        let truth = 1000.0 - removed;
        let est = volume(
            &self.body,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (est.value - truth).abs() <= est.error + 1e-6,
            "volume {} +- {}, want {truth}",
            est.value,
            est.error
        );
    }
}

const CIRCLE: f64 = 1.0 - FRAC_PI_4;

fn law(measure: Measure, values: &[f64], from: VertexId) -> Size {
    let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
    Size::law(EdgeLaw::new(measure, LawRound::CrossSection, &v, from).unwrap())
}

fn ask(size: &Size, section: Section) -> BlendAsk {
    let (e, _) = top_front(&block());
    BlendAsk {
        edges: vec![e],
        size: size.clone(),
        section,
    }
}

#[test]
fn a_linear_radius_law_removes_its_closed_form() {
    let v0 = top_front(&block()).1;
    for (r0, r1) in [(1.0, 2.0), (2.0, 1.0)] {
        let m = made_face(ask(&law(Measure::Radius, &[r0, r1], v0), Section::Circle));
        let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
        m.holds(
            |x| CIRCLE * r(x) * r(x),
            CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
        );
    }
    // a law from 1.5 to 1.5 does not vary: it is the radius (`Size::law`, row PF1244), whose
    // face is the cylinder of radius 1.5, removing the same closed form `10 r^2 (1 - pi/4)`
    let r = 1.5;
    let size = law(Measure::Radius, &[r, r], v0);
    assert_eq!(size, Size::Radius(Length::from_mm(r)));
    let m = made_face(ask(&size, Section::Circle));
    let Surface::Cylinder(c) = &m.surface else {
        panic!("not a cylinder: {:?}", m.surface);
    };
    assert!((c.radius().mm() - r).abs() < 1e-12, "{c:?}");
    m.mass(CIRCLE * 10.0 * r * r);
}

#[test]
fn a_cubic_law_runs_its_bernstein_values() {
    // each section's area reads the law back: r(x)^2 (1 - π/4)
    let v0 = top_front(&block()).1;
    let b = [1.0, 2.0, 0.8, 1.5];
    let m = made_face(ask(&law(Measure::Radius, &b, v0), Section::Circle));
    let r = |x: f64| {
        let s = x / 10.0;
        let t = 1.0 - s;
        b[0] * t * t * t + 3.0 * b[1] * s * t * t + 3.0 * b[2] * s * s * t + b[3] * s * s * s
    };
    for k in 0..10 {
        let x = 0.5 + f64::from(k);
        let (a, len) = m.area_at(x);
        let want = CIRCLE * r(x) * r(x);
        assert!(
            (a - want).abs() <= m.bound * len + CHORD,
            "{a} at {x}, want {want}"
        );
    }
}

#[test]
fn a_chord_width_law_is_the_radius_law_over_root_two() {
    let v0 = top_front(&block()).1;
    let (w0, w1) = (2.0, 3.0);
    let m = made_face(ask(
        &law(Measure::ChordWidth, &[w0, w1], v0),
        Section::Circle,
    ));
    let (r0, r1) = (w0 / SQRT_2, w1 / SQRT_2);
    let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
    m.holds(
        |x| CIRCLE * r(x) * r(x),
        CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
    );
}

fn size_cause(err: InsertError) -> SizeError {
    match err {
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::Size { cause, .. },
            ..
        }) => cause,
        other => panic!("not a size refusal: {other:?}"),
    }
}

#[test]
fn a_law_that_falls_to_zero_past_the_edge_is_marched_only_where_it_holds() {
    // positive along the edge, but the line runs below zero within the reach past x = 0: the
    // march stops short of that, and the sections still read the law back
    let v0 = top_front(&block()).1;
    let (r0, r1) = (0.2, 3.0);
    let m = made_face(ask(&law(Measure::Radius, &[r0, r1], v0), Section::Circle));
    let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
    m.holds(
        |x| CIRCLE * r(x) * r(x),
        CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
    );
}

/// The area a rolling ball's envelope takes from the plane square to a right-angled edge
/// where its radius is `1` and grows at `k` per unit along the edge (row `BL56c`).
///
/// The envelope is the cone about the centres' line with its apex on the edge where the
/// radius reaches zero; with `w = 1 / k` the apex's distance, `s` and `t` the depths into
/// the two planes and `u = (s + t) / √2`, `v = (t - s) / √2`, it cuts the plane in the
/// conic `(1 + k^2) v^2 = (k^2 - 1) u^2 + 2 √2 k w u - k^2 w^2`. The area between the corner
/// (`u = |v|`) and the conic's branch nearer it, out to the rails at `v = ±1/√2`, by
/// Simpson's rule on its smooth half. At `k = 0` it is the circle's `1 - π/4`; it is
/// homogeneous of degree two in the radius.
fn envelope_area(k: f64) -> f64 {
    let w = 1.0 / k;
    let a = k * k - 1.0;
    let b = 2.0 * SQRT_2 * k * w;
    let u = |v: f64| {
        let c = -k * k * w * w - (1.0 + k * k) * v * v;
        let d = (b * b - 4.0 * a * c).sqrt();
        let (p, q) = ((-b + d) / (2.0 * a), (-b - d) / (2.0 * a));
        [p, q]
            .into_iter()
            .filter(|x| *x > 0.0)
            .fold(f64::INFINITY, f64::min)
    };
    let n = 4000;
    let h = 1.0 / SQRT_2 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let v = h * f64::from(i);
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * (u(v) - v);
    }
    2.0 * sum * h / 3.0
}

#[test]
fn a_linear_rolling_ball_law_is_its_cone_and_a_curved_conic_one_is_refused_by_name() {
    // the envelope of the balls is built where it is a cone, a linear radius law between
    // two planes (row BL56c), and refused elsewhere; with equal values it is the same body as
    // the cross-section round
    let v0 = top_front(&block()).1;
    let ball = |values: &[f64]| {
        let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
        Size::law(EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &v, v0).unwrap())
    };
    assert!((envelope_area(1e-6) - CIRCLE).abs() < 1e-9);
    for (r0, r1) in [(1.0, 2.0), (2.0, 1.0)] {
        let k = (r1 - r0) / 10.0;
        let m = made_face(ask(&ball(&[r0, r1]), Section::Circle));
        let Surface::Cone(cone) = &m.surface else {
            panic!("not a cone: {:?}", m.surface);
        };
        // sin φ = r' / |c'|, the centres running at (1, k, -k) per unit along the edge
        let sin = k.abs() / (1.0 + 2.0 * k * k).sqrt();
        assert!(
            (cone.half_angle().abs() - fmath::asin(sin)).abs() < 1e-12,
            "{cone:?}"
        );
        let removed =
            envelope_area(k.abs()) * (r1 * r1 * r1 - r0 * r0 * r0).abs() / (3.0 * k.abs());
        m.mass(removed);
    }
    // a curved law's envelope takes a circle (its touch circles, row PF1092) or a chord;
    // a conic section of it is refused by name
    let conic = Section::Conic(Rho::new(0.5).unwrap());
    let err = run(&block(), &[ask(&ball(&[1.0, 3.0, 2.0]), conic)]).unwrap_err();
    assert!(format!("{err:?}").contains("RollingBallLaw"), "{err:?}");
    // a constant one is the cylinder of its radius (row PT200: a constant piece of a law
    // with a corner)
    let r = 1.5;
    let m = made_face(ask(&ball(&[r, r]), Section::Circle));
    let Surface::Cylinder(c) = &m.surface else {
        panic!("not a cylinder: {:?}", m.surface);
    };
    assert!((c.radius().mm() - r).abs() < 1e-12, "{c:?}");
    // its axis runs along the edge (x) through the ball's centre (y, z) = (r, 10 - r), and
    // its face's edges are its feet on the top (z = 10, y = r) and on the front (y = 0,
    // z = 10 - r), each on the cylinder, and its two ends in the block's sides x = 0, 10
    let (o, z) = (c.frame().origin(), *c.frame().z());
    assert!(z.x.abs() > 1.0 - 1e-12, "{z:?}");
    assert!(
        (o.y - r).abs() < 1e-9 && (o.z - (10.0 - r)).abs() < 1e-9,
        "{o:?}"
    );
    let face = m
        .body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let mut feet = [0; 2];
    for e in m.body.edges().filter(|e| e.fins().any(|f| f.face == face)) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a collapsed edge");
        };
        let ps: Vec<Point3> = (0..=8)
            .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 8.0))
            .collect();
        for q in &ps {
            let off = Vec3::new(0.0, q.y - r, q.z - (10.0 - r)).length();
            assert!(
                (off - r).abs() < 1e-9,
                "{q:?} off the cylinder by {}",
                off - r
            );
        }
        let all = |f: &dyn Fn(&Point3) -> bool| ps.iter().all(f);
        if all(&|q| (q.z - 10.0).abs() < 1e-9 && (q.y - r).abs() < 1e-9) {
            feet[0] += 1;
        } else if all(&|q| q.y.abs() < 1e-9 && (q.z - (10.0 - r)).abs() < 1e-9) {
            feet[1] += 1;
        } else {
            assert!(
                all(&|q| q.x.abs() < 1e-9) || all(&|q| (q.x - 10.0).abs() < 1e-9),
                "{ps:?}"
            );
        }
    }
    assert_eq!(feet, [1, 1]);
    m.mass(CIRCLE * 10.0 * r * r);
}

#[test]
fn a_law_off_the_edge_is_refused_by_name() {
    let body = block();
    let far = body
        .vertices()
        .find(|v| (v.point() - Point3::new(10.0, 10.0, 0.0)).length() < 1e-9)
        .unwrap()
        .id();
    let err = run(
        &body,
        &[ask(
            &law(Measure::Radius, &[1.0, 2.0], far),
            Section::Circle,
        )],
    )
    .unwrap_err();
    assert_eq!(size_cause(err).name(), "size_law_not_on_edge");
}

/// The pin's `law_pinches`: a zero strictly inside the edge is a pinch, refused when the law
/// is made (a zero at an end is a law, and is built).
#[test]
fn a_zero_inside_a_law_is_refused_by_name() {
    let (_, v0) = top_front(&block());
    let v = |a: &[f64]| a.iter().map(|&x| mm(x)).collect::<Vec<_>>();
    let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
    let pinched = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::CrossSection,
        1,
        &knots,
        &v(&[1.0, 0.0, 2.0]),
        v0,
    );
    assert_eq!(pinched.unwrap_err().name(), "size_law_pinched");
    // the pin's `laws_are_checked_as_their_data` cases of `law_pinches`: a zero control that
    // is not a zero of the law builds, a zero at a doubled interior knot is a pinch
    let quad = |knots: &[f64], radii: &[f64]| {
        EdgeLaw::bspline(
            Measure::Radius,
            LawRound::CrossSection,
            2,
            knots,
            &v(radii),
            v0,
        )
    };
    assert!(quad(&[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], &[1.0, 0.0, 1.0, 1.0]).is_ok());
    assert_eq!(
        quad(
            &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
            &[1.0, 1.0, 0.0, 1.0, 1.0]
        )
        .unwrap_err()
        .name(),
        "size_law_pinched"
    );
    let flat = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &v(&[0.0, 0.0]), v0);
    assert_eq!(flat.unwrap_err().name(), "size_law");
    let below = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &v(&[1.0, -0.5]),
        v0,
    );
    assert_eq!(below.unwrap_err().name(), "size_law");
}

/// SolidCraft's `laws_are_checked_as_the_capi_checks_them` (smlib `law_ok`, `law_pinches`,
/// the capi's `smlib_fillet_variable` checks) on [`EdgeLaw::bspline`]: a clamped law of
/// degree one to three builds; a knot vector of the wrong length, one not clamped, a
/// negative radius, a degree past three, a non-finite knot or radius are each refused by
/// name; a zero inside is a pinch, a zero at an end is not.
#[test]
fn laws_are_checked_as_the_capi_checks_them() {
    let (_, v0) = top_front(&block());
    let law = |p: usize, knots: &[f64], radii: &[f64]| {
        let v: Vec<Length> = radii.iter().map(|&x| mm(x)).collect();
        EdgeLaw::bspline(Measure::Radius, LawRound::CrossSection, p, knots, &v, v0)
            .map_err(|e| e.name())
    };
    assert!(law(1, &[0.0, 0.0, 1.0, 1.0], &[1.0, 2.0]).is_ok());
    assert_eq!(law(1, &[0.0, 0.0, 1.0], &[1.0, 2.0]), Err("size_law_knots"));
    assert_eq!(
        law(1, &[0.0, 0.5, 1.0, 1.0], &[1.0, 2.0]),
        Err("size_law_knots")
    );
    assert_eq!(law(1, &[0.0, 0.0, 1.0, 1.0], &[-1.0, 2.0]), Err("size_law"));
    assert_eq!(law(4, &[0.0; 7], &[1.0, 2.0]), Err("size_law_knots"));
    assert_eq!(
        law(1, &[0.0, 0.0, f64::NAN, 1.0, 1.0], &[1.0, 2.0, 1.0]),
        Err("size_law_knots")
    );
    assert_eq!(
        law(1, &[0.0, 0.0, 1.0, 1.0], &[f64::INFINITY, 2.0]),
        Err("size_law")
    );
    assert_eq!(
        law(1, &[0.0, 0.0, 0.5, 1.0, 1.0], &[1.0, 0.0, 1.0]),
        Err("size_law_pinched")
    );
    assert!(law(1, &[0.0, 0.0, 1.0, 1.0], &[0.0, 1.0]).is_ok());
}

/// A law that runs to zero at an end is a round whose rails meet on the vertex there: each
/// section, and the volume, to the closed forms of a law that does not. A conic, a chord's
/// width and a law zero at both its ends with it.
#[test]
fn a_law_zero_at_an_end_removes_its_closed_form() {
    let v0 = top_front(&block()).1;
    for (r0, r1) in [(0.0, 2.0), (2.0, 0.0)] {
        let r = |x: f64| r0 + (r1 - r0) * x / 10.0;
        let rounded = CIRCLE * 10.0 * 4.0 / 3.0;
        let m = made_face(ask(&law(Measure::Radius, &[r0, r1], v0), Section::Circle));
        m.holds(|x| CIRCLE * r(x) * r(x), rounded);
        m.enclosure(rounded, 1e-4);
        // a chord of width w is the circle of radius w / sqrt 2
        let width = law(Measure::ChordWidth, &[r0, r1], v0);
        let m = made_face(ask(&width, Section::Circle));
        m.holds(|x| CIRCLE * 0.5 * r(x) * r(x), 0.5 * rounded);
        // a parabola cuts a third of its triangle
        let conic = Section::Conic(Rho::new(0.5).unwrap());
        let m = made_face(ask(&law(Measure::Radius, &[r0, r1], v0), conic));
        m.holds(|x| r(x) * r(x) / 6.0, 10.0 * 4.0 / 18.0);
    }
    // r = 2 s (1 - s) over [0, 1], so r^2 integrates to 4 / 30
    let m = made_face(ask(
        &law(Measure::Radius, &[0.0, 1.0, 0.0], v0),
        Section::Circle,
    ));
    m.mass(CIRCLE * 10.0 * 4.0 / 30.0);
    // r = 2 s^3: flat to the third order at the vertex, r^2 integrates to 4 / 7
    let m = made_face(ask(
        &law(Measure::Radius, &[0.0, 0.0, 0.0, 2.0], v0),
        Section::Circle,
    ));
    m.mass(CIRCLE * 10.0 * 4.0 / 7.0);
}

/// A cubic radius with a flat zero end (#700) closes only at the vertex. In either
/// direction the integral of the squared unit law (3t² - 2t³)² on [0, 1] is 13/35.
#[test]
fn a_cubic_radius_with_a_flat_zero_end_passes_full_check() {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [mm(100.0); 3], &doc)
        .unwrap()
        .body;
    let (edge, from) = edge_through(&body, Point3::new(50.0, 0.0, 0.0), Point3::ORIGIN);
    let want = 1_000_000.0 - CIRCLE * 100.0 * 20.0 * 20.0 * 13.0 / 35.0;
    for (p, q) in [(20.0, 0.0), (0.0, 20.0)] {
        let size = law(Measure::Radius, &[p, p, q, q], from);
        let out = run(&body, &[edge_ask(edge, size)]).unwrap().done.body;
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{p} to {q}: {report:?}");
        assert!(report.is_proved(), "{p} to {q}: {report:?}");
        scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
        let (v, error) = body_volume(&out);
        assert!(
            (v - want).abs() <= error,
            "{p} to {q}: {v} ± {error}, want {want}"
        );
    }
}

/// Row `PF9975`: the same round on a turned cube, where every coordinate is rounded and a width of a
/// last place across the edge would pinch the round again beside its tip; and one of radius
/// `20 (1 - t)³`, whose three rows at the tip are points, with no flaw either (whether its rails,
/// closing as a cube, cross is left undecided).
#[test]
fn a_flat_zero_end_is_no_flaw_on_a_turned_cube() {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(2.0, -1.0, 0.3),
    )
    .unwrap();
    let body = made::block(&frame, [mm(100.0); 3], &doc).unwrap().body;
    let at = |z: f64| frame.origin() + frame.z().as_vec() * z;
    let (edge, from) = edge_through(&body, at(50.0), at(0.0));
    let laws = [
        ([20.0, 20.0, 0.0, 0.0], 13.0 / 35.0, true),
        ([0.0, 0.0, 20.0, 20.0], 13.0 / 35.0, true),
        ([20.0, 0.0, 0.0, 0.0], 1.0 / 7.0, false),
        ([0.0, 0.0, 0.0, 20.0], 1.0 / 7.0, false),
    ];
    for (radii, square, proved) in laws {
        let size = law(Measure::Radius, &radii, from);
        let out = run(&body, &[edge_ask(edge, size)]).unwrap().done.body;
        let mut plain = scx_brep::op::PlainCx::new();
        let mut cx = plain.cx(&doc);
        let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
        assert!(report.list.is_empty(), "{radii:?}: {report:?}");
        assert!(report.is_proved() || !proved, "{radii:?}: {report:?}");
        let (v, _) = body_volume(&out);
        let want = 1_000_000.0 - CIRCLE * 100.0 * 400.0 * square;
        assert!((v - want).abs() <= 1e-4, "{radii:?}: {v}, want {want}");
    }
}

/// The pin's `a_variable_round_pinched_to_zero_keeps_its_skin_on_its_balls`: the cubic law
/// whose values `[4, 3, 2, 1, 0]` lie on a line, here one B-spline of two spans; and its
/// reverse.
#[test]
fn a_bspline_law_zero_at_an_end_rounds_each_span() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    // the Greville abscissae of the knots, times 4
    let up = [0.0, 2.0 / 3.0, 2.0, 10.0 / 3.0, 4.0];
    let mut down = up;
    down.reverse();
    for values in [up, down] {
        let faces = bspline_faces(LawRound::CrossSection, 3, &knots, &values);
        pieces_hold(&faces, |x| de_boor(3, &knots, &values, x / 10.0));
        faces[0].mass(CIRCLE * 10.0 * 16.0 / 3.0);
    }
    let (knots, values) = ([0.0, 0.0, 0.5, 1.0, 1.0], [0.0, 0.5, 2.0]);
    let faces = bspline_faces(LawRound::CrossSection, 1, &knots, &values);
    pieces_hold(&faces, |x| de_boor(1, &knots, &values, x / 10.0));
    let lin = |a: f64, b: f64| CIRCLE * 5.0 * (a * a + a * b + b * b) / 3.0;
    faces[0].mass(lin(0.0, 0.5) + lin(0.5, 2.0));
}

/// The pin's `linear_radius_to_zero_closes_a_box_round_to_the_corner`: a rolling ball's law
/// from 4 to 0 (and 0 to 4) along the 20 mm edge of a box, the cone with its apex at the
/// box's corner. The pin's reference is a numerical integral of the balls' union,
/// 22.594877; the closed form is the cone's.
#[test]
fn a_rolling_ball_law_zero_at_an_end_is_its_cone_to_the_corner() {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [mm(10.0), mm(20.0), mm(30.0)], &doc)
        .unwrap()
        .body;
    let removed = envelope_area(0.2) * 64.0 / 0.6;
    assert!((removed - 22.594_877).abs() < 1e-6, "{removed}");
    let e = edge_at(&body, Point3::new(10.0, 10.0, 30.0));
    let from = vertex_at(&body, Point3::new(10.0, 0.0, 30.0));
    for (values, tip) in [([4.0, 0.0], 20.0), ([0.0, 4.0], 0.0)] {
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &values.map(mm),
            from,
        );
        let got = run(&body, &[edge_ask(e, Size::law(law.unwrap()))]).unwrap();
        let out = solid(got.done.body);
        assert_eq!(out.faces().count(), 7);
        let face = out.face(got.made[0].face()).unwrap();
        assert!(matches!(face.surface(), Surface::Cone(_)));
        vertex_at(&out, Point3::new(10.0, tip, 30.0));
        removes(&body, &out, removed);
    }
    // the 10 mm block: the pin removes 2.82436 and 10.88665. The second law is the pin's
    // cubic whose values lie on a line, so it is the cone of [0, 4]
    let body = block();
    let (e, from) = top_front(&body);
    let cubic = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let greville = [0.0, 2.0 / 3.0, 2.0, 10.0 / 3.0, 4.0];
    for (p, knots, values, end) in [
        (1, &[0.0, 0.0, 1.0, 1.0][..], &[0.0, 2.0][..], 2.0_f64),
        (3, &cubic[..], &greville[..], 4.0),
    ] {
        let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
        let law = EdgeLaw::bspline(Measure::Radius, LawRound::RollingBall, p, knots, &v, from);
        let got = run(&body, &[edge_ask(e, Size::law(law.unwrap()))]).unwrap();
        let k = end / 10.0;
        let removed = envelope_area(k) * end * end * end / (3.0 * k);
        removes(&body, &solid(got.done.body), removed);
    }
}

/// A zero end on a curved edge: the top rim of a half disc, its supports a plane and a
/// cylinder. A section of radius `r` lies in the radial plane, its area `r^2 (1 - π/4)` and
/// its first moment from the rim `r^3 (5/6 - π/4)`, so a half turn removes
/// `∫ (r^2 (1 - π/4) R - r^3 (5/6 - π/4)) dθ`.
#[test]
fn a_law_zero_at_an_end_of_a_rim_removes_its_pappus_sum() {
    use std::f64::consts::{FRAC_PI_4, PI};
    let doc = Document::default();
    let (p, q) = (Point2::new(10.0, 0.0), Point2::new(-10.0, 0.0));
    let sides = vec![
        Segment::arc(Point2::new(0.0, 0.0), p, q, scx_num::frame::Sense::Forward),
        Segment::line(q, p),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(0.0, 10.0, 10.0));
    let from = vertex_at(&body, Point3::new(10.0, 0.0, 10.0));
    let removed = PI * (CIRCLE * 10.0 * 4.0 / 3.0 - (5.0 / 6.0 - FRAC_PI_4) * 8.0 / 4.0);
    for values in [[0.0, 2.0], [2.0, 0.0]] {
        let out = run(&body, &[edge_ask(e, law(Measure::Radius, &values, from))]).unwrap();
        removes(&body, &solid(out.done.body), removed);
    }
}

/// Rounds that all run to zero at one vertex end there together: each removes its own closed
/// form (the sections of one stay clear of the others'). A round of some width there beside
/// one of none is refused by name, and so is a law under a smooth section.
#[test]
fn rounds_that_all_run_to_zero_at_a_vertex_meet_there() {
    let body = block();
    let v0 = vertex_at(&body, Point3::new(0.0, 0.0, 10.0));
    let edges = [(5.0, 0.0, 10.0), (0.0, 5.0, 10.0), (0.0, 0.0, 5.0)]
        .map(|(x, y, z)| edge_at(&body, Point3::new(x, y, z)));
    let cross = law(Measure::Radius, &[0.0, 2.0], v0);
    let ball = Size::law(
        EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[0.0, 2.0].map(mm),
            v0,
        )
        .unwrap(),
    );
    for (size, each) in [
        (&cross, CIRCLE * 10.0 * 4.0 / 3.0),
        (&ball, envelope_area(0.2) * 8.0 / 0.6),
    ] {
        for n in [2, 3] {
            let asks: Vec<BlendAsk> = edges[..n]
                .iter()
                .map(|&e| edge_ask(e, size.clone()))
                .collect();
            let out = solid(run(&body, &asks).unwrap().done.body);
            removes(&body, &out, n as f64 * each);
            meshes(&out, &[0.002]);
        }
    }
    // laws steep enough at the vertex for the rails to cross on the shared top there: 1.2 and
    // 1.2 to one, or 3 and 0.5
    for [m, n] in [[6.0, 6.0], [5.05, 5.05], [15.0, 2.5]] {
        let asks = [(edges[0], m), (edges[1], n)]
            .map(|(e, m)| edge_ask(e, law(Measure::Radius, &[0.0, m, 3.0], v0)));
        let err = run(&body, &asks).unwrap_err();
        assert!(
            matches!(
                err,
                InsertError::ViaSetback { vertex, why: SetbackWhy::RailsNotApart, .. }
                    if vertex == v0
            ),
            "{err:?}"
        );
    }
    // rails that leave the vertex apart and bend across each other later, read off the rails
    let bend = law(Measure::Radius, &[0.0, 3.2, 9.0, 0.5], v0);
    let err = run(
        &body,
        &[edges[0], edges[1]].map(|e| edge_ask(e, bend.clone())),
    )
    .unwrap_err();
    assert_eq!(err.name(), "blend_via_setback", "{err:?}");
    let curved = EdgeLaw::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[0.0, 1.0, 0.0].map(mm),
        v0,
    );
    // a curved rolling-ball law zero at both ends is the net of its touch circles (row
    // PF1092), from the vertex's corner to the far one's
    let out = run(&body, &[edge_ask(edges[0], Size::law(curved.unwrap()))]).unwrap();
    let got = 1000.0
        - volume(
            &solid(out.done.body),
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
    // ARGUED: the corner each section takes off is the integral over the ray angle of half
    // the squared distance to the nearest ball along the ray; at 8x16 and 16x32 Gauss panels
    // it removes 0.2855803 and 0.2855916, rising toward 0.285598 at the panels' rate (on
    // wr685's spline, 2.8 per halving)
    assert!(
        (got - 0.285_598).abs() < 2e-6,
        "{got} vs the envelope's 0.285598"
    );
    for beside in [law(Measure::Radius, &[1.0, 2.0], v0), Size::Radius(mm(1.0))] {
        let asks = [
            edge_ask(edges[0], cross.clone()),
            edge_ask(edges[1], beside),
        ];
        let err = run(&body, &asks).unwrap_err();
        assert_eq!(size_cause(err).name(), "size_law_not_positive");
    }
    let smooth = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let err = run(&body, &[ask(&cross, smooth)]).unwrap_err();
    assert_eq!(size_cause(err).name(), "size_law_not_positive");
}

/// A closed rim has one vertex, so a law zero there would close the round on itself at a
/// point of its own seam: refused by name.
#[test]
fn a_law_zero_at_the_vertex_of_a_closed_rim_is_refused() {
    let doc = Document::default();
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &doc)
        .unwrap()
        .body;
    let rim = body.edges().find(|e| e.ends()[0] == e.ends()[1]).unwrap();
    let size = law(Measure::Radius, &[0.0, 1.0], rim.ends()[0]);
    let err = run(&body, &[edge_ask(rim.id(), size)]).unwrap_err();
    assert_eq!(size_cause(err).name(), "size_law_not_positive");
}

/// The pin's `taper_closing_to_a_point_rounds_the_wedge` (`SolidCraft`'s taper law): a wedge
/// `(0, 0), (40, 0), (0, 20)`, 15 high, against a wall, its top front edge rounded by a
/// cubic law of 8 spans from 13.5 at `x = 0` down to 0 at the wedge's tip, a corner of mixed
/// convexity. The sections are circles between the perpendicular front and top, so the
/// volume is the Gauss sum of `r^2 (1 - π/4)`, 776.925. The pin rolls a ball by the same
/// law, which removes about 754.28: another surface, built as `RollingBall`
/// ([`a_rolling_ball_taper_closing_to_a_point_is_the_balls_union`]).
#[test]
fn a_taper_closing_to_a_point_rounds_the_wedge() {
    let wedge = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 0.0, 15.0);
    let wall = prism(
        &[[40.0, 0.0], [40.0, 30.0], [0.0, 30.0], [0.0, 20.0]],
        -15.0,
        30.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&wedge, &wall, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let mut knots = vec![0.0; 4];
    knots.extend((1..8).map(|i| f64::from(i) / 8.0));
    knots.extend([1.0; 4]);
    // 0.9 of the room there: the front's height 15, the top's 20 closing to the tip
    let mut radii: Vec<f64> = (0..11)
        .map(|j| (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0)
        .map(|u| 0.9 * 15.0_f64.min(20.0 * (1.0 - u)))
        .collect();
    radii[10] = 0.0;
    let e = edge_at(&body, Point3::new(20.0, 0.0, 15.0));
    let from = vertex_at(&body, Point3::new(0.0, 0.0, 15.0));
    let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::CrossSection,
        3,
        &knots,
        &values,
        from,
    );
    let got = run(&body, &[edge_ask(e, Size::law(law.unwrap()))]).unwrap();
    let out = solid(got.done.body);
    vertex_at(&out, Point3::new(40.0, 0.0, 15.0));
    // r^2 is a sextic on each span: four-point Gauss is exact for it
    let (a, b) = (
        (3.0 / 7.0 - 2.0 / 7.0 * 1.2_f64.sqrt()).sqrt(),
        (3.0 / 7.0 + 2.0 / 7.0 * 1.2_f64.sqrt()).sqrt(),
    );
    let w = |s: f64| (18.0 + s * 30.0_f64.sqrt()) / 36.0;
    let mut removed = 0.0;
    for k in 0..8 {
        for (s, w) in [(-b, w(-1.0)), (-a, w(1.0)), (a, w(1.0)), (b, w(-1.0))] {
            let r = de_boor(3, &knots, &radii, (f64::from(k) + 0.5 + 0.5 * s) / 8.0);
            removed += 2.5 * w * CIRCLE * r * r;
        }
    }
    removes(&body, &out, removed);
    meshes(&out, &[0.002, 0.001, 0.0005, 0.0002]);
    // a law that meets the tip as steeply as the top face closes keeps its rail on it; one
    // steeper has its rail off the face near the tip (by 0.9 um here, and by 1 mm), which is
    // a corner it does not build
    let quad = |m: f64| {
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[9.0, m, 0.0].map(mm),
            from,
        );
        run(&body, &[edge_ask(e, Size::law(law.unwrap()))])
    };
    solid(quad(10.0).unwrap().done.body);
    for steep in [10.1, 13.0] {
        assert_eq!(quad(steep).unwrap_err().name(), "blend_end_faces");
    }
}

/// The same taper rolled as a ball (`LawRound::RollingBall`, the pin's round; row `PF2319`):
/// the law is curved on its first three spans and linear from the fourth (its control values
/// from the fourth on lie on `18 (1 - u)`), so the round is three nets of touch circles and
/// five cones on one line, the last closing to its apex at the wedge's tip. Each piece is
/// its own edge's face ([`scx_blend`]'s law split), and the pieces meet at each split vertex
/// on their shared touch circle. The free wedge and the one against the wall both build, the
/// tip kept as the round's apex, and remove the balls' union.
#[test]
fn a_rolling_ball_taper_closing_to_a_point_is_the_balls_union() {
    let wedge = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 0.0, 15.0);
    let wall = prism(
        &[[40.0, 0.0], [40.0, 30.0], [0.0, 30.0], [0.0, 20.0]],
        -15.0,
        30.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let walled = boolean(&wedge, &wall, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let mut knots = vec![0.0; 4];
    knots.extend((1..8).map(|i| f64::from(i) / 8.0));
    knots.extend([1.0; 4]);
    let mut radii: Vec<f64> = (0..11)
        .map(|j| (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0)
        .map(|u| 0.9 * 15.0_f64.min(20.0 * (1.0 - u)))
        .collect();
    radii[10] = 0.0;
    let values: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
    // ARGUED: the section each plane across the edge takes off is the integral over the ray
    // angle (from the edge, between the faces) of half the squared distance to the balls'
    // union along the ray (sphere-traced, the distance to the union the step), by Gauss
    // panels along the edge and across the angle. Along the edge it has converged (16, 32
    // and 64 panels of 8 points agree to 1e-8); across the angle, whose distance goes as the
    // root of the angle at each face, 32, 64 and 96 points give 754.213685, 754.268641 and
    // 754.274301, at the rate n^-2.96, which extrapolates to 754.276738, 0.0024 above the
    // last. The pin's union of balls is 754.2765
    let truth = 754.276_74;
    for body in [&wedge, &walled] {
        let e = edge_at(body, Point3::new(20.0, 0.0, 15.0));
        let from = vertex_at(body, Point3::new(0.0, 0.0, 15.0));
        let law = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::RollingBall,
            3,
            &knots,
            &values,
            from,
        );
        let got = run(body, &[edge_ask(e, Size::law(law.unwrap()))]).unwrap();
        let out = solid(got.done.body);
        // the apex: the round closes on the tip, a vertex of the body as it was
        let tip = vertex_at(&out, Point3::new(40.0, 0.0, 15.0));
        let last = got
            .made
            .iter()
            .filter_map(|m| out.face(m.face()))
            .find(|f| f.uses().any(|u| u.start().id() == tip))
            .unwrap();
        assert!(matches!(last.surface(), Surface::Cone(_)));
        let [a, b] = [body, &out].map(|x| {
            volume(
                x,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        });
        assert!(
            (a - b - truth).abs() < 1e-3,
            "removed {} against the balls' {truth}",
            a - b
        );
    }
}

/// `pts` in turn as a prism from `z0` to `z1`.
fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let q = |i: usize| {
        let [x, y] = pts[i % pts.len()];
        Point2::new(x, y)
    };
    let sides = (0..pts.len())
        .map(|i| Segment::line(q(i), q(i + 1)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn edge_ask(e: EdgeId, size: Size) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size,
        section: Section::Circle,
    }
}

/// The edge whose middle is `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The vertex at `p`.
fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - p).length() < 1e-9)
        .unwrap()
        .id()
}

/// `body`, once it has checked as a solid and under the contract.
fn solid(body: Brep) -> Brep {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    body
}

/// The pin's `collapsed_taper_mesh_stays_accurate_as_tolerance_decreases`: a body with a
/// round that closes to a point meshes closed and manifold, its volume within the chord
/// times its area of the body's own, at each chord.
fn meshes(body: &Brep, chords: &[f64]) {
    let exact = volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    for &chord in chords {
        let spec = TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap();
        let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles.clone(),
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "chord {chord}: {:?}", bad.first());
        let gap = oracle::volume_gap(&m, exact.value, oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "chord {chord}: {gap:?}");
    }
}

/// `after` is `before` less `removed`, within the volumes' stated errors.
fn removes(before: &Brep, after: &Brep, removed: f64) {
    let [a, b] = [before, after].map(|x| {
        volume(
            x,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    });
    let got = a.value - b.value;
    assert!(
        (got - removed).abs() <= a.error + b.error + 1e-6,
        "removed {got}, want {removed}"
    );
}

#[test]
fn an_equal_area_smooth_section_removes_the_circles_area() {
    let r = 1.5;
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let section = Section::Smooth {
            order,
            fullness: Fullness::EqualArea,
        };
        let m = made_face(ask(&Size::Radius(mm(r)), section));
        m.holds(|_| CIRCLE * r * r, CIRCLE * r * r * 10.0);
    }
}

#[test]
fn a_parabola_removes_a_third_of_its_triangle_and_rho_root_two_less_one_the_circle() {
    let r = 1.5;
    for (rho, area) in [(0.5, r * r / 6.0), (SQRT_2 - 1.0, CIRCLE * r * r)] {
        let m = made_face(ask(
            &Size::Radius(mm(r)),
            Section::Conic(Rho::new(rho).unwrap()),
        ));
        m.holds(|_| area, area * 10.0);
    }
}

/// A Gⁿ section meets each support with contact of order n + 1 at least; between two planes
/// the section's own curvature terms vanish at the foot too, and the contact is n + 2 (as the
/// section's own test in scx-surface measures on the bare section).
#[test]
fn a_smooth_section_meets_its_planes_with_contact_of_order_n_plus_two() {
    let r = 2.0;
    for (order, n) in [
        (SmoothOrder::G2, 2),
        (SmoothOrder::G3, 3),
        (SmoothOrder::G4, 4),
    ] {
        let section = Section::Smooth {
            order,
            fullness: Fullness::EqualArea,
        };
        let m = made_face(ask(&Size::Radius(mm(r)), section));
        let u = m.u_at(5.0);
        let at = |v: f64| m.surface.point(Point2::new(u, v));
        for (end, other) in [(m.v[0], m.v[1]), (m.v[1], m.v[0])] {
            let foot = at(end);
            // (along the plane, off the plane) from the foot
            let split = |q: Point3| {
                if (foot.z - 10.0).abs() < 1e-7 {
                    ((q.y - foot.y).abs(), (q.z - 10.0).abs())
                } else {
                    assert!(foot.y.abs() < 1e-7, "a foot off both planes: {foot:?}");
                    ((q.z - foot.z).abs(), q.y.abs())
                }
            };
            // the slope of log(off) against log(along) between two points near the foot
            let pt = |tau: f64| split(at(end + (other - end) * tau));
            let (s1, d1) = pt(0.01);
            let (s2, d2) = pt(0.02);
            let slope = fmath::ln(d2 / d1) / fmath::ln(s2 / s1);
            let want = f64::from(n + 2);
            assert!(
                (slope - want).abs() < 0.15,
                "{order:?}: off ~ along^{slope}, want {want} ({s1}, {d1}; {s2}, {d2})"
            );
        }
    }
}

/// The net body's enclosure on the smallest case (a constant radius, a wide target).
#[test]
fn the_net_bodys_enclosure_and_the_definitions_hold_the_closed_form() {
    let v0 = top_front(&block()).1;
    let m = made_face(ask(&law(Measure::Radius, &[1.0, 1.0], v0), Section::Circle));
    m.enclosure(CIRCLE * 10.0, 50.0);
}

/// The same body to a width of one: about 2 800 cells over the net's 32 spans, about 2 s
/// in debug, since the patches and trims are each span's power form about the cell's middle.
#[test]
fn the_net_bodys_enclosure_is_tight_on_a_many_span_net() {
    let v0 = top_front(&block()).1;
    let (r0, r1) = (1.0, 2.0);
    let m = made_face(ask(&law(Measure::Radius, &[r0, r1], v0), Section::Circle));
    m.enclosure(CIRCLE * 10.0 * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0, 1.0);
}

/// The B-spline of degree `p`, knots `knots` and control values `values` at `u`, by de
/// Boor's algorithm.
fn de_boor(p: usize, knots: &[f64], values: &[f64], u: f64) -> f64 {
    let n = values.len();
    let k = (p..n).rev().find(|&k| knots[k] <= u).unwrap_or(p);
    let mut d: Vec<f64> = (0..=p).map(|j| values[j + k - p]).collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let a = (u - knots[i]) / (knots[i + 1 + p - r] - knots[i]);
            d[j] = (1.0 - a) * d[j - 1] + a * d[j];
        }
    }
    d[p]
}

/// The block blended by the B-spline radius law (`round`, from `x = 0`, knots over
/// `[0, 1]`) on its top front edge, checked as a solid and under the contract: the made
/// faces, one per piece, in the blended body.
fn bspline_faces(round: LawRound, p: usize, knots: &[f64], values: &[f64]) -> Vec<Made> {
    let body = block();
    let (e, v0) = top_front(&body);
    let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
    let law = EdgeLaw::bspline(Measure::Radius, round, p, knots, &v, v0).unwrap();
    let pieces = law.pieces();
    let got = run(
        &body,
        &[BlendAsk {
            edges: vec![e],
            size: Size::law(law),
            section: Section::Circle,
        }],
    )
    .unwrap();
    let out = got.done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.made.len(), pieces);
    // every made face names the asked edge, not its pieces
    assert!(got.made.iter().all(|m| m.edge() == e));
    got.made.iter().map(|m| made_of(&out, m.face())).collect()
}

impl Made {
    /// The run of `x` the face's sections cover.
    fn x_run(&self) -> [f64; 2] {
        let vm = 0.5 * (self.v[0] + self.v[1]);
        let [a, b] = self.u.map(|u| self.surface.point(Point2::new(u, vm)).x);
        [a.min(b), a.max(b)]
    }
}

/// Each section at `x = 0.25, 0.75, ..` read on the face covering it, against the circle of
/// radius `r(x)`.
fn pieces_hold(faces: &[Made], r: impl Fn(f64) -> f64) {
    for k in 0..20 {
        let x = 0.25 + 0.5 * f64::from(k);
        let m = faces
            .iter()
            .find(|m| {
                let [a, b] = m.x_run();
                a < x && x < b
            })
            .unwrap_or_else(|| panic!("no face covers x = {x}"));
        let (a, len) = m.area_at(x);
        let want = CIRCLE * r(x) * r(x);
        assert!(
            (a - want).abs() <= m.bound * len + CHORD,
            "area {a} at x = {x}, want {want}"
        );
    }
}

#[test]
fn a_cornered_law_rounds_each_piece_and_removes_the_pieces_closed_forms() {
    // degree 1, a corner at x = 4: r runs 1 -> 2 over [0, 4], then 2 -> 1.2 over [4, 10]
    let (knots, values) = ([0.0, 0.0, 0.4, 1.0, 1.0], [1.0, 2.0, 1.2]);
    let faces = bspline_faces(LawRound::CrossSection, 1, &knots, &values);
    assert_eq!(faces.len(), 2);
    pieces_hold(&faces, |x| de_boor(1, &knots, &values, x / 10.0));
    let lin = |l: f64, a: f64, b: f64| CIRCLE * l * (a * a + a * b + b * b) / 3.0;
    faces[0].mass(lin(4.0, 1.0, 2.0) + lin(6.0, 2.0, 1.2));
}

#[test]
fn a_quadratic_bspline_law_rounds_each_span_and_removes_its_gauss_sum() {
    // degree 2, a smooth knot at x = 5 and a double knot (a corner) at x = 8
    let knots = [0.0, 0.0, 0.0, 0.5, 0.8, 0.8, 1.0, 1.0, 1.0];
    let values = [1.0, 2.0, 1.5, 1.2, 1.8, 1.4];
    let faces = bspline_faces(LawRound::CrossSection, 2, &knots, &values);
    assert_eq!(faces.len(), 3);
    let r = |x: f64| de_boor(2, &knots, &values, x / 10.0);
    pieces_hold(&faces, r);
    // r^2 is a quartic on each span: three-point Gauss is exact for it
    let g = 0.6_f64.sqrt();
    let mut removed = 0.0;
    for [a, b] in [[0.0, 5.0], [5.0, 8.0], [8.0, 10.0]] {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        for (s, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
            let x = m + h * s;
            removed += h * w * CIRCLE * r(x) * r(x);
        }
    }
    faces[0].mass(removed);
}

#[test]
fn a_rolling_ball_law_with_a_corner_is_its_two_cones_and_one_on_a_line_is_its_cone() {
    let body = block();
    let (e, v0) = top_front(&body);
    let ball = |knots: &[f64], values: &[f64]| {
        let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
        Size::law(
            EdgeLaw::bspline(Measure::Radius, LawRound::RollingBall, 1, knots, &v, v0).unwrap(),
        )
    };
    let ask = |size| BlendAsk {
        edges: vec![e],
        size,
        section: Section::Circle,
    };
    // a corner at x = 5 (row PT200): where the law peaks, two pieces ending on their
    // crossing; where it dips, on the corner ball's zone between their touch circles. A
    // constant piece is a cylinder, its end the join the cone's corner takes. Every edge of
    // them lies on the balls' union.
    let along = (
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, -1.0),
    );
    for (values, zones) in [
        ([1.0, 2.0, 1.0], 0),
        ([2.0, 1.0, 2.0], 1),
        ([1.0, 2.0, 2.0], 0),
        ([2.0, 2.0, 1.0], 0),
        ([1.0, 1.0, 2.0], 1),
        ([2.0, 1.0, 1.0], 1),
    ] {
        let got = run(&body, &[ask(ball(&[0.0, 0.0, 0.5, 1.0, 1.0], &values))])
            .unwrap_or_else(|err| panic!("{values:?}: {err}"));
        let out = &got.done.body;
        let pieces = [
            [0.0, 5.0, values[0], values[1]],
            [5.0, 10.0, values[1], values[2]],
        ];
        let mut kinds = (0, 0);
        for f in out.faces() {
            match f.surface() {
                Surface::Sphere(_) => kinds.0 += 1,
                Surface::Cone(_) | Surface::Cylinder(_) => kinds.1 += 1,
                _ => continue,
            }
            for u in f.loops().flat_map(scx_brep::Loop::uses) {
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    continue;
                };
                for i in 0..=16 {
                    let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                    let off = off_balls(curve.point(t), along, &pieces);
                    assert!(off.abs() <= 1e-9, "{values:?}: an edge {off} off the balls");
                }
            }
        }
        assert_eq!(kinds, (zones, 2), "{values:?}");
    }
    // pieces on one line are the one line, r = 1 + x / 10: one piece, its one cone
    let (knots, values) = ([0.0, 0.0, 0.3, 1.0, 1.0], [1.0, 1.3, 2.0]);
    let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
    let line = EdgeLaw::bspline(Measure::Radius, LawRound::RollingBall, 1, &knots, &v, v0).unwrap();
    let one = EdgeLaw::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[mm(1.0), mm(2.0)],
        v0,
    )
    .unwrap();
    assert_eq!(line, one);
    let faces = bspline_faces(LawRound::RollingBall, 1, &knots, &values);
    assert_eq!(faces.len(), 1);
    assert!(
        matches!(faces[0].surface, Surface::Cone(_)),
        "{:?}",
        faces[0].surface
    );
    let k = 0.1;
    faces[0].mass(envelope_area(k) * (8.0 - 1.0) / (3.0 * k));
}

/// The block with its top front edge cut at `x` (two edges, one line, the pin's tangent
/// chain at its simplest): the body, the edges from `x = 0` and the vertex there.
fn cut_block(x: f64) -> (Brep, [EdgeId; 2], VertexId) {
    let body = block();
    let (e, v0) = top_front(&body);
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape().clone() else {
        panic!("no curve");
    };
    // the edge's parameter at `x`, on a line from either end
    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t).x);
    let t = interval.min() + (x - a) / (b - a) * interval.length();
    let mut draft = body.into_draft();
    let (_, new) = draft.split_edge(e, t).unwrap();
    let (body, _) = draft.finish(&Document::default()).unwrap();
    let near = |id: EdgeId| body.edge(id).unwrap().ends().contains(&v0);
    let edges = if near(e) { [e, new] } else { [new, e] };
    (body, edges, v0)
}

/// `body` blended by `law` along `edges`, checked as a solid and under the contract: each
/// made face, with the asked edge it names.
fn chain_faces(body: &Brep, edges: &[EdgeId], law: &EdgeLaw) -> Vec<(EdgeId, Made)> {
    let got = run(
        body,
        &[BlendAsk {
            edges: edges.to_vec(),
            size: Size::law(law.clone()),
            section: Section::Circle,
        }],
    )
    .unwrap();
    let out = got.done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    got.made
        .iter()
        .map(|m| (m.edge(), made_of(&out, m.face())))
        .collect()
}

#[test]
fn a_law_along_a_tangent_chain_runs_on_through_its_edges_as_on_one_edge() {
    // the pin's `chain_of_radii` (#19147): one law along a chain of edges, each its share
    // (on a line, its length), asked in either order; the round is the one-edge round's
    let lin = |l: f64, a: f64, b: f64| CIRCLE * l * (a * a + a * b + b * b) / 3.0;
    let v = |xs: &[f64]| xs.iter().map(|&x| mm(x)).collect::<Vec<_>>();
    let cs = LawRound::CrossSection;
    // one linear piece, the chain cut at x = 3
    let (body, [e0, e1], v0) = cut_block(3.0);
    let line = EdgeLaw::new(Measure::Radius, cs, &v(&[1.0, 2.0]), v0).unwrap();
    let faces = chain_faces(&body, &[e1, e0], &line);
    assert_eq!(faces.len(), 2);
    pieces_hold(
        &faces.iter().map(|f| f.1.clone()).collect::<Vec<_>>(),
        |x| 1.0 + x / 10.0,
    );
    faces[0].1.mass(lin(10.0, 1.0, 2.0));
    // a corner at x = 4 inside the second edge: three faces, the second edge's two
    // naming it
    let (knots, values) = ([0.0, 0.0, 0.4, 1.0, 1.0], [1.0, 2.0, 1.2]);
    let corner = EdgeLaw::bspline(Measure::Radius, cs, 1, &knots, &v(&values), v0).unwrap();
    let faces = chain_faces(&body, &[e0, e1], &corner);
    assert_eq!(faces.len(), 3);
    assert_eq!(faces.iter().filter(|f| f.0 == e1).count(), 2);
    let made: Vec<Made> = faces.iter().map(|f| f.1.clone()).collect();
    pieces_hold(&made, |x| de_boor(1, &knots, &values, x / 10.0));
    made[0].mass(lin(4.0, 1.0, 2.0) + lin(6.0, 2.0, 1.2));
    // the corner on the chain's vertex: no cut, two faces
    let (body, [e0, e1], v0) = cut_block(4.0);
    let corner = EdgeLaw::bspline(Measure::Radius, cs, 1, &knots, &v(&values), v0).unwrap();
    let faces = chain_faces(&body, &[e0, e1], &corner);
    assert_eq!(faces.len(), 2);
    faces[0].1.mass(lin(4.0, 1.0, 2.0) + lin(6.0, 2.0, 1.2));
    // zero at the chain's start, and at its end: the round runs out at the chain's vertex there
    for (a, b) in [(0.0, 2.0), (2.0, 0.0)] {
        let law = EdgeLaw::new(Measure::Radius, cs, &v(&[a, b]), v0).unwrap();
        let faces = chain_faces(&body, &[e0, e1], &law);
        assert_eq!(faces.len(), 2);
        faces[0].1.mass(lin(10.0, a, b));
    }
}

#[test]
fn a_law_on_edges_that_are_not_one_chain_from_its_start_is_refused_by_name() {
    let (body, [e0, e1], v0) = cut_block(3.0);
    let law = |from| {
        Size::law(
            EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(1.0), mm(2.0)],
                from,
            )
            .unwrap(),
        )
    };
    let ask = |edges: Vec<EdgeId>, size| BlendAsk {
        edges,
        size,
        section: Section::Circle,
    };
    // an edge off the chain: the top back edge, from (0, 10, 10)
    let back = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - Point3::new(5.0, 10.0, 10.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let err = run(&body, &[ask(vec![e0, e1, back], law(v0))]).unwrap_err();
    assert_eq!(size_cause(err), SizeError::LawChain { edge: back });
    // the law's start inside the chain, at the cut
    let mid = body
        .edge(e0)
        .unwrap()
        .ends()
        .into_iter()
        .find(|&v| v != v0)
        .unwrap();
    let err = run(&body, &[ask(vec![e0, e1], law(mid))]).unwrap_err();
    assert_eq!(size_cause(err).name(), "size_law_chain");
}

#[test]
fn a_bspline_laws_knots_and_pieces_are_checked_by_name() {
    let v0 = top_front(&block()).1;
    let v = |xs: &[f64]| xs.iter().map(|&x| mm(x)).collect::<Vec<_>>();
    let b = |p, knots: &[f64], values: &[f64]| {
        EdgeLaw::bspline(
            Measure::Radius,
            LawRound::CrossSection,
            p,
            knots,
            &v(values),
            v0,
        )
    };
    // not clamped, the wrong count, a knot repeated past the degree, falling knots, degree 4
    for (p, knots, values) in [
        (1, &[0.0, 0.1, 0.5, 1.0, 1.0][..], &[1.0, 2.0, 1.0][..]),
        (1, &[0.0, 0.0, 1.0, 1.0][..], &[1.0, 2.0, 1.0][..]),
        (
            1,
            &[0.0, 0.0, 0.5, 0.5, 1.0, 1.0][..],
            &[1.0, 2.0, 1.0, 1.0][..],
        ),
        (
            1,
            &[0.0, 0.0, 0.7, 0.5, 1.0, 1.0][..],
            &[1.0, 2.0, 1.0, 1.0][..],
        ),
        (4, &[0.0; 10][..], &[1.0; 5][..]),
    ] {
        assert_eq!(b(p, knots, values).unwrap_err().name(), "size_law_knots");
    }
    // the pin's count (`law_ok`, `2..=MAX_LAW_RADII`): 2 and 100 values taken, 1 and 101
    // refused, at each degree (row PF1526)
    for p in 1..=3 {
        let taken = |n: usize| {
            let knots = clamped_knots(p, n);
            let values: Vec<f64> = (0..n).map(|i| 1.0 + 0.5 * (i % 2) as f64).collect();
            b(p, &knots, &values)
        };
        let two = taken(2.max(p + 1));
        assert!(two.is_ok(), "degree {p}: {two:?}");
        let hundred = taken(100).unwrap();
        assert_eq!(hundred.pieces(), 100 - p, "degree {p}");
        assert_eq!(hundred.breaks().len(), 101 - p);
        assert_eq!(taken(101).unwrap_err().name(), "size_law_values");
    }
    assert_eq!(
        b(1, &[0.0, 0.0, 1.0], &[1.0]).unwrap_err().name(),
        "size_law_knots"
    );
    // a control value not above zero
    assert_eq!(
        b(1, &[0.0, 0.0, 0.5, 1.0, 1.0], &[1.0, -1.0, 1.0])
            .unwrap_err()
            .name(),
        "size_law"
    );
    // one span is the one-piece law
    let one = b(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &[1.0, 2.0, 1.5]).unwrap();
    let two = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &v(&[1.0, 2.0, 1.5]),
        v0,
    )
    .unwrap();
    assert_eq!(one, two);
    // corners: a degree-1 turn is one, a degree-2 single knot is not, a double knot is
    let q = b(
        2,
        &[0.0, 0.0, 0.0, 0.5, 0.8, 0.8, 1.0, 1.0, 1.0],
        &[1.0, 2.0, 1.5, 1.2, 1.8, 1.4],
    )
    .unwrap();
    assert_eq!(q.pieces(), 3);
    assert_eq!(q.breaks(), &[0.0, 0.5, 0.8, 1.0]);
    assert!(!q.corner(1));
    assert!(q.corner(2));
}

/// The clamped knots of a degree-`p` B-spline of `n` values over `[0, 1]`, interior knots
/// evenly spaced.
fn clamped_knots(p: usize, n: usize) -> Vec<f64> {
    let spans = n - p;
    let mut k = vec![0.0; p + 1];
    k.extend((1..spans).map(|i| i as f64 / spans as f64));
    k.extend(std::iter::repeat_n(1.0, p + 1));
    k
}

#[test]
fn a_hundred_radius_law_rounds_each_of_its_ninety_nine_spans() {
    // the pin's largest law (MAX_LAW_RADII = 100), degree 1: 99 spans of 0.1 mm-ish each on
    // the 10 mm edge, a corner at every interior knot (row PF1526)
    let values: Vec<f64> = (0..100)
        .map(|i: i32| 1.0 + 0.4 * fmath::sin(f64::from(i) * 0.37))
        .collect();
    let knots = clamped_knots(1, 100);
    let faces = bspline_faces(LawRound::CrossSection, 1, &knots, &values);
    assert_eq!(faces.len(), 99);
    pieces_hold(&faces, |x| de_boor(1, &knots, &values, x / 10.0));
    let lin = |l: f64, a: f64, b: f64| CIRCLE * l * (a * a + a * b + b * b) / 3.0;
    let removed: f64 = (0..99)
        .map(|j| {
            lin(
                10.0 * (knots[j + 2] - knots[j + 1]),
                values[j],
                values[j + 1],
            )
        })
        .sum();
    faces[0].mass(removed);
}

/// A block `x ∈ [-30, 0], y ∈ [-9.5, 9.5], z ∈ [0, 30]` with a slot `x > -5, z ∈ [12, 18]`
/// and a step `x > -5, z > 20` cut from it, as the pin's #22016 test cuts them (its
/// `make_box([-30, -9.5, 0], [30, 19, 30])` less the boxes at `[-5, -10, 12]` and
/// `[-5, -10, 20]`, sizes `[12, 20, 6]` and `[12, 20, 20]`): the profile in the `x, z` plane
/// extruded along `y`.
fn slot_and_step() -> Brep {
    let doc = Document::default();
    let p = [
        (-30.0, 0.0),
        (0.0, 0.0),
        (0.0, 12.0),
        (-5.0, 12.0),
        (-5.0, 18.0),
        (0.0, 18.0),
        (0.0, 20.0),
        (-5.0, 20.0),
        (-5.0, 30.0),
        (-30.0, 30.0),
    ];
    let segs = (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // x along x, the profile's y along z, extruded along -y
    let frame = Frame::from_axes(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    made::extrude(&region, &frame, Span::new(mm(-9.5), mm(9.5)), &doc)
        .unwrap()
        .body
}

/// The edge of `body` through `on` and its vertex at `start`.
fn edge_through(body: &Brep, on: Point3, start: Point3) -> (EdgeId, VertexId) {
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
                ((on - a).length() + (b - on).length() - (b - a).length()).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let v = e
        .ends()
        .into_iter()
        .find(|v| {
            body.vertex(*v)
                .is_some_and(|x| (x.point() - start).length() < 1e-9)
        })
        .unwrap();
    (e.id(), v)
}

fn body_volume(body: &Brep) -> (f64, f64) {
    let est = volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (est.value, est.error)
}

/// The least of `|x - c(s)| - r(s)` over each linear piece `[a, b]` of `pieces`, the balls of
/// radius `r(s)` about `c(s) = start + d s + toward r(s)`: how far `x` stands outside their
/// union. On a piece both terms are convex in `s`, so a golden-section search finds its least.
/// The first and last pieces run on past the edge's ends, a fifth of its length or until
/// their radius falls to a tenth, as the cones do to the end faces that cut them.
fn off_balls(x: Point3, (start, d, toward): (Point3, Vec3, Vec3), pieces: &[[f64; 4]]) -> f64 {
    let mut least = f64::INFINITY;
    let length = pieces.last().map_or(0.0, |p| p[1]);
    for (i, &[a, b, ra, rb]) in pieces.iter().enumerate() {
        let slope = (rb - ra) / (b - a);
        let r = |s: f64| ra + slope * (s - a);
        let run = |r0: f64, down: bool| {
            let fall = if down {
                (r0 - 0.1) / slope.abs()
            } else {
                f64::INFINITY
            };
            (0.2 * length).min(fall)
        };
        let a = if i == 0 { a - run(ra, slope > 0.0) } else { a };
        let b = if i + 1 == pieces.len() {
            b + run(rb, slope < 0.0)
        } else {
            b
        };
        let g = |s: f64| (x - (start + d * s + toward * r(s))).length() - r(s);
        let k = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut lo, mut hi) = (a, b);
        while hi - lo > 1e-13 * (1.0 + b) {
            let (p, q) = (hi - k * (hi - lo), lo + k * (hi - lo));
            if g(p) < g(q) {
                hi = q;
            } else {
                lo = p;
            }
        }
        least = least.min(g(a)).min(g(b)).min(g(0.5 * (lo + hi)));
    }
    least
}

#[test]
fn cornered_laws_on_a_slots_and_a_steps_edges_land_on_their_corners() {
    // pin #22016 (on #21179): a law with a middle value, one corner, on the edges a slot and a
    // step leave. Each piece is linear on a right-angled edge whose ends lie on faces square
    // to it, so the cross-section round changes the volume by `(1 - π/4)` times the pieces'
    // `L (r0^2 + r0 r1 + r1^2) / 3`, less on a convex edge and more on a concave one.
    //
    // The rolling ball (row PT200) is the union of the balls: each piece its cone, the corner
    // ball's zone between their touch circles where the radius dips there ([1, 0.5, 1]),
    // their crossing where it peaks ([1, 2, 1]). Every edge of its cones and its zone lies on the
    // balls' union (`off_balls`, from the law alone), and the volumes it removes or adds are
    // the pin's for its rolling ball: edge of length 6, 2.900200, 0.744330, 2.883669; 19,
    // 9.479435, 2.376334, 9.472978; 10, 4.942629, 1.247737, 4.931130.
    let body = slot_and_step();
    let (whole, _) = body_volume(&body);
    assert!(
        (whole - 19.0 * (900.0 - 30.0 - 50.0)).abs() < 1e-6,
        "{whole}"
    );
    // (a point on the edge, its start, its length, removed (+1) or added (-1), the way from
    // the edge to the balls' centres per unit of radius, the pin's three rolling volumes)
    let edges = [
        (
            Point3::new(-5.0, -9.5, 15.0),
            Point3::new(-5.0, -9.5, 12.0),
            6.0,
            1.0,
            Vec3::new(-1.0, 1.0, 0.0),
            [2.900200, 0.744330, 2.883669],
        ),
        (
            Point3::new(-5.0, 0.0, 12.0),
            Point3::new(-5.0, -9.5, 12.0),
            19.0,
            -1.0,
            Vec3::new(1.0, 0.0, 1.0),
            [9.479435, 2.376334, 9.472978],
        ),
        (
            Point3::new(-5.0, 0.0, 20.0),
            Point3::new(-5.0, -9.5, 20.0),
            19.0,
            -1.0,
            Vec3::new(1.0, 0.0, 1.0),
            [9.479435, 2.376334, 9.472978],
        ),
        (
            Point3::new(-5.0, -9.5, 25.0),
            Point3::new(-5.0, -9.5, 20.0),
            10.0,
            1.0,
            Vec3::new(-1.0, 1.0, 0.0),
            [4.942629, 1.247737, 4.931130],
        ),
    ];
    // the pin's laws: degree 1, knots [0, 0, c, 1, 1]
    let laws = [
        (0.5, [1.0, 2.0, 1.0]),
        (0.5, [1.0, 0.5, 1.0]),
        (0.3, [1.0, 2.0, 1.0]),
    ];
    let lin = |l: f64, a: f64, b: f64| CIRCLE * l * (a * a + a * b + b * b) / 3.0;
    for (on, start, length, sign, toward, pin) in edges {
        let (e, from) = edge_through(&body, on, start);
        let d = (on - start) * (1.0 / (on - start).length());
        for ((c, values), pin) in laws.into_iter().zip(pin) {
            let knots = [0.0, 0.0, c, 1.0, 1.0];
            let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
            let at = |round| {
                let law = EdgeLaw::bspline(Measure::Radius, round, 1, &knots, &v, from).unwrap();
                BlendAsk {
                    edges: vec![e],
                    size: Size::law(law),
                    section: Section::Circle,
                }
            };
            let got = run(&body, &[at(LawRound::CrossSection)])
                .unwrap_or_else(|err| panic!("{on:?} law {c} {values:?}: {err}"));
            assert_eq!(got.made.len(), 2);
            let removed = lin(c * length, values[0], values[1])
                + lin((1.0 - c) * length, values[1], values[2]);
            let (after, error) = body_volume(&got.done.body);
            let want = whole - sign * removed;
            assert!(
                (after - want).abs() <= error + 1e-6,
                "{on:?} law {c} {values:?}: volume {after} +- {error}, want {want}"
            );
            let got = run(&body, &[at(LawRound::RollingBall)])
                .unwrap_or_else(|err| panic!("rolling {on:?} law {c} {values:?}: {err}"));
            let out = &got.done.body;
            let (after, error) = body_volume(out);
            let changed = sign * (whole - after);
            assert!(
                (changed - pin).abs() <= error + 1e-6,
                "rolling {on:?} law {c} {values:?}: changed {changed} +- {error}, pin {pin}"
            );
            let pieces = [
                [0.0, c * length, values[0], values[1]],
                [c * length, length, values[1], values[2]],
            ];
            let mut zones = 0;
            for f in out.faces() {
                match f.surface() {
                    Surface::Sphere(_) => zones += 1,
                    Surface::Cone(_) => {}
                    _ => continue,
                }
                for u in f.loops().flat_map(scx_brep::Loop::uses) {
                    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                        continue;
                    };
                    for i in 0..=16 {
                        let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                        let off = off_balls(curve.point(t), (start, d, toward), &pieces);
                        assert!(
                            off.abs() <= 1e-9,
                            "rolling {on:?} law {c} {values:?}: an edge {off} off the balls"
                        );
                    }
                }
            }
            // a radius dip's touch circles lie apart (the zone between them), a peak's cross
            let dip = values[1] < values[0];
            assert_eq!(zones, usize::from(dip), "{on:?} law {c} {values:?}");
        }
    }
}

/// The block of `dims` with the linear radius law `l` (from its value at `a`) on its edge
/// from `a` to `b`, checked as a solid: its volume to 1e-12, and its one face off the
/// block's planes, the round, which is the balls' cone (a cylinder for a constant law).
fn law_past_a_cliff(dims: [f64; 3], a: Point3, b: Point3, l: [f64; 2]) -> f64 {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, dims.map(mm), &doc).unwrap().body;
    let q = Point3::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y), 0.5 * (a.z + b.z));
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let v = e
        .ends()
        .into_iter()
        .find(|v| {
            body.vertex(*v)
                .is_some_and(|x| (x.point() - a).length() < 1e-9)
        })
        .unwrap();
    let vals: Vec<Length> = l.iter().map(|&x| mm(x)).collect();
    let size = Size::law(EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &vals, v).unwrap());
    let got = run(
        &body,
        &[BlendAsk {
            edges: vec![e.id()],
            size,
            section: Section::Circle,
        }],
    )
    .unwrap_or_else(|err| panic!("{dims:?} {l:?}: {err:?}"));
    let out = got.done.body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{dims:?} {l:?}: {report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    let rounds: Vec<&Surface> = out
        .faces()
        .map(scx_brep::Face::surface)
        .filter(|s| !matches!(s, Surface::Plane(_)))
        .collect();
    // a law that does not vary is its constant round, a cylinder
    let cone = match rounds.as_slice() {
        [Surface::Cone(_)] => true,
        [Surface::Cylinder(_)] => false,
        _ => panic!("{dims:?} {l:?}: {rounds:?}"),
    };
    assert_eq!(cone, l[0] != l[1], "{dims:?} {l:?}: {rounds:?}");
    volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_linear_law_past_a_cliff_is_the_balls_cone_cut_by_the_block() {
    // row `PF1092`, the pin's `a_cliff_overflows_variable_round_holds_its_law_on_its_touch_
    // circles` (wr685): the 10 x 20 x 30 block's top edge along y, its law from 2 to 11, 20,
    // 30 and 50 (and 11 to 2), so that the top rail runs off the block's side (and from 30 on
    // the side rail off its bottom). The pin's round is a B-spline skin through the balls'
    // circles, off their cone by up to 2.9e-6 in volume (2 -> 50); this one is the cone, so
    // the volume is the pin's closed form (`cliff_closed_form`, the corner the cone takes
    // off, to its print's half ulp; ARGUED to 1.3e-10 by its quadrature's panel agreement)
    for (l, closed) in [
        ([2.0, 11.0], 5_802.443_145_423),
        ([11.0, 2.0], 5_802.443_145_423),
        ([2.0, 20.0], 5_503.887_121_531),
        ([2.0, 30.0], 5_184.057_273_581),
        ([2.0, 50.0], 4_693.608_889_860),
    ] {
        let v = law_past_a_cliff(
            [10.0, 20.0, 30.0],
            Point3::new(0.0, 0.0, 30.0),
            Point3::new(0.0, 20.0, 30.0),
            l,
        );
        assert!(
            (v - closed).abs() < 2e-9,
            "{l:?}: {v} vs the closed form {closed}"
        );
    }
}

/// The 10 x 20 x 30 block with the curved radius law `l` (Bernstein values, from its value at
/// (0, 0, 30)) on its top edge along y, checked as a solid: its faces, the volume it removes,
/// and how far that volume may be from the true envelope's: the round face's recorded bound
/// (the certified net's) times a bound of its area (a quarter turn of the largest radius
/// along the region's whole run, at most the edge and one more largest radius past each end).
fn curved_law_past_a_cliff(l: &[f64]) -> (usize, f64, f64) {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [mm(10.0), mm(20.0), mm(30.0)], &doc)
        .unwrap()
        .body;
    curved_law_on(&body, 6000.0, l)
}

/// [`curved_law_past_a_cliff`] on `body`, of volume `whole`, whose top edge along y at x = 0
/// runs from (0, 0, 30) to (0, 20, 30).
fn curved_law_on(body: &Brep, whole: f64, l: &[f64]) -> (usize, f64, f64) {
    let doc = Document::default();
    let e = edge_at(body, Point3::new(0.0, 10.0, 30.0));
    let from = vertex_at(body, Point3::new(0.0, 0.0, 30.0));
    let vals: Vec<Length> = l.iter().map(|&x| mm(x)).collect();
    let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &vals, from).unwrap();
    let got =
        run(body, &[edge_ask(e, Size::law(law))]).unwrap_or_else(|err| panic!("{l:?}: {err:?}"));
    let out = got.done.body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{l:?}: {report:?}");
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let round = out
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap_or_else(|| panic!("{l:?}: no round face"));
    // The net's certified record rides on its rim edges (`crease_net`), not on the face's
    // pcurve bounds, so the face's rim record is the net's bound (research 98).
    let bound = round.rim_accuracy().map_or(0.0, |a| a.length().mm());
    let most = l.iter().copied().fold(0.0, f64::max);
    let area = core::f64::consts::FRAC_PI_2 * most * (20.0 + 2.0 * most);
    (out.faces().count(), whole - v, bound * area)
}

#[test]
fn a_curved_law_past_a_cliff_is_its_net_cut_by_the_block() {
    // row `PF1092` (ruled 12-05): the 10 x 20 x 30 block's top edge along y, a cubic law 2, 4,
    // 9, 11 and a quadratic 2, 6, 11, so that the top rail runs off the block's side. The
    // round is the certified net of its balls (the trace route's surface), cut by the block.
    // The pin's volumes (its round a skin through the balls' circles): 201.015333969 and
    // 188.066519243 removed, both 7 faces; each within the net's volume bound of the pin's
    for (l, pin) in [
        (&[2.0, 4.0, 9.0, 11.0][..], 201.015_333_969),
        (&[2.0, 6.0, 11.0][..], 188.066_519_243),
    ] {
        let (faces, removed, within) = curved_law_past_a_cliff(l);
        assert_eq!(faces, 7, "{l:?}");
        assert!(
            (removed - pin).abs() <= within,
            "{l:?}: removed {removed} ({faces} faces) vs the pin's {pin}, bound {within}"
        );
    }
}

#[test]
fn a_curved_law_past_a_cliff_is_cut_by_an_end_face_not_square_to_the_edge() {
    // row `PF1437`: the block of the test above with its y = 0 end face turned about z
    // (through y = x / 5), the cubic law 2, 4, 9, 11. The region is cut by the end face's
    // plane, off square to the edge. The pin builds it valid, 200.938469836 removed, 7 faces
    // (201.015586600 with the square end); within the net's volume bound of the pin's
    let doc = Document::default();
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 2.0, 0.0),
        Point3::new(10.0, 20.0, 0.0),
        Point3::new(0.0, 20.0, 0.0),
        Point3::new(0.0, 0.0, 30.0),
        Point3::new(10.0, 2.0, 30.0),
        Point3::new(10.0, 20.0, 30.0),
        Point3::new(0.0, 20.0, 30.0),
    ];
    let rings: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 4, 7, 3],
        &[1, 2, 6, 5],
        &[3, 7, 6, 2],
        &[0, 1, 5, 4],
    ];
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = scx_make::polyhedron(&points, &rings, &mut cx).unwrap().body;
    // the base (0, 0), (10, 2), (10, 20), (0, 20) is 190 square, 30 high
    let l = [2.0, 4.0, 9.0, 11.0];
    let (faces, removed, within) = curved_law_on(&body, 5700.0, &l);
    assert_eq!(faces, 7);
    let pin = 200.938_469_836;
    assert!(
        (removed - pin).abs() <= within,
        "removed {removed} vs the pin's {pin}, bound {within}"
    );
}

#[test]
fn a_linear_law_on_a_plates_edge_past_its_top_is_trimmed() {
    // row `PF1092`, the pin's `a_variable_round_past_a_box_top_is_trimmed` (wr631): the
    // 30 x 10 x 3 plate's top edge along x, its law from 2, 3.5 and 4 up to 4, so that the
    // side rail runs off the plate's bottom, 3 below. The pin's volumes (its round on the
    // balls' cone there); the law from 4 down to 2 is the first mirrored about x = 15. A law
    // from 4 to 4 is the constant round r4 here, which keeps the plate's bottom front edge as
    // the pin's constant round does since #30567 (row PF3892): 809.684605844898 (the pin's
    // law session still rolls past, 798.253107003565)
    for (l, pin) in [
        ([2.0, 4.0], 840.164_667_476_5),
        ([4.0, 2.0], 840.164_667_476_5),
        ([3.5, 4.0], 809.956_442_346_5),
        ([4.0, 4.0], 809.684_605_844_898),
    ] {
        let v = law_past_a_cliff(
            [30.0, 10.0, 3.0],
            Point3::new(0.0, 0.0, 3.0),
            Point3::new(30.0, 0.0, 3.0),
            l,
        );
        assert!((v - pin).abs() < 1e-9, "{l:?}: {v} vs the pin's {pin}");
    }
}

/// A rolling ball's cone that ends in an ellipse (row PF713): the round of a linear law along
/// the 20 mm top edge of the 10 x 20 x 30 block, from 4 to 0 (the cone to the corner), to 0.5
/// and to 2, meshes closed and manifold within the chord at each chord. The end ellipse was
/// sampled within the chord by its own bound and past it by the cone's, which no point inside
/// a triangle on it could mend: the mesher refused it (`Refinement`, `Duplicate`).
#[test]
fn a_rolling_ball_cone_ending_in_an_ellipse_meshes_at_each_chord() {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [mm(10.0), mm(20.0), mm(30.0)], &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(10.0, 10.0, 30.0));
    let from = vertex_at(&body, Point3::new(10.0, 0.0, 30.0));
    for values in [[4.0, 0.0], [4.0, 0.5], [4.0, 2.0]] {
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &values.map(mm),
            from,
        );
        let got = run(&body, &[edge_ask(e, Size::law(law.unwrap()))]).unwrap();
        meshes(&solid(got.done.body), &[0.002, 0.001, 0.0005, 0.0002]);
    }
}

/// The 10 x 20 x 30 block after the cubic rolling-ball law `r` (a clamped B-spline, knots
/// `0, 0, 0, 0, 1/2, 1, 1, 1, 1`, from `y = 0`) rounds its top edge `x = 10, z = 30` (the
/// pin's `spline_round`, wr685; the fork's capi test `section_variable_round_spline_folds`):
/// the body checked as a solid, and its volume; or the refusal.
fn spline_round(r: [f64; 5]) -> Result<f64, InsertError> {
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, [mm(10.0), mm(20.0), mm(30.0)], &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(10.0, 10.0, 30.0));
    let v = vertex_at(&body, Point3::new(10.0, 0.0, 30.0));
    let vals: Vec<Length> = r.iter().map(|&x| mm(x)).collect();
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let law =
        EdgeLaw::bspline(Measure::Radius, LawRound::RollingBall, 3, &knots, &vals, v).unwrap();
    let got = run(&body, &[edge_ask(e, Size::law(law))])?;
    let out = got.done.body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{r:?}: {report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    Ok(volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value)
}

#[test]
fn a_progressive_spline_rolling_ball_law_is_its_balls_envelope() {
    // row `PF1092`, the pin's `a_progressive_spline_round_builds` (wr685): the law 2, 2, 6,
    // 3, 0 rolls its balls along the edge, each section the circle the ball touches their
    // envelope along (its centre moved along the centres' tangent by `-r r' / |c'|^2`, the
    // pin's touch circle), to the vertex at y = 20 where the law is zero. The envelope's
    // volume is 5957.718502 (the fork's quadrature, `HOLDS_VOLUME`; the pin builds within
    // 3.1e-8 of it). ARGUED independently: the corner each section y takes off is the
    // integral over the ray angle phi of half the squared distance from the corner to the
    // nearest ball along the ray, quadrature at 4x8, 8x16, 16x32 Gauss panels: 5957.72622,
    // 5957.72123, 5957.71945, converging on it.
    let v = spline_round([2.0, 2.0, 6.0, 3.0, 0.0]).unwrap();
    let truth = 5_957.718_502;
    assert!(
        (v - truth).abs() < 3.1e-8 * truth,
        "{v} vs the envelope's {truth}"
    );
}

#[test]
fn folding_balls_are_refused_naming_the_radius() {
    // row `PF1092`, the pin's `folding_balls_are_refused_naming_the_radius` (wr685, its
    // `BallsFold`): the law peaking at 40 (and at 13.2) between 2s rolls balls whose touch
    // circles cross before the peak, so the envelope folds; refused from the law and the
    // block's planes before any net, naming the radius where the arc's progress first falls
    // to zero (the pin's 19.63563, the fork's capi 19.6356317; 7.838673, capi 7.8386732)
    for (law, radius) in [
        ([2.0, 2.0, 40.0, 3.0, 2.0], 19.635_631_7),
        ([2.0, 2.0, 13.2, 3.0, 2.0], 7.838_673_2),
    ] {
        let err = spline_round(law).unwrap_err();
        let InsertError::Plan(PlanError::Trace {
            cause:
                TraceError::Blend {
                    cause: BlendError::BallsFold { radius: got },
                },
            ..
        }) = err
        else {
            panic!("{law:?}: {err:?}");
        };
        assert!(
            (got - radius).abs() < 1e-6 * radius,
            "{law:?}: {got} vs the pin's {radius}"
        );
    }
}

/// The 10 cube's top front edge after the quadratic rolling-ball law `r` (knots `0, 0, 0,
/// 1/2, 1/2, 1, 1, 1`, a corner at `x = 5`) from its end at `x = 0`, or at `x = 10` where
/// `reverse`: the body.
fn quadratic_corner(r: [f64; 5], reverse: bool) -> Result<Brep, InsertError> {
    let body = block();
    let (e, v0) = top_front(&body);
    let from = if reverse {
        body.edge(e)
            .unwrap()
            .ends()
            .into_iter()
            .find(|v| *v != v0)
            .unwrap()
    } else {
        v0
    };
    let v: Vec<Length> = r.iter().map(|&x| mm(x)).collect();
    let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let law =
        EdgeLaw::bspline(Measure::Radius, LawRound::RollingBall, 2, &knots, &v, from).unwrap();
    Ok(run(&body, &[edge_ask(e, Size::law(law))])?.done.body)
}

#[test]
fn a_curved_rolling_ball_law_that_dips_is_its_nets_and_the_corner_balls_zone() {
    // a law corner on nets (row `PF1092`, the pin's `build_law_corners` on its skins): each
    // quadratic piece is the net of its touch circles and ends on its circle at the corner,
    // and where the law dips the corner ball's sphere fills the zone between them (the
    // block's six faces, two nets and the zone: the pin's nine). The pin probe removes
    // 4.728142745 and 8.080223132 (either way along the edge). ARGUED independently: the
    // union of the balls, each section's corner integrated as half the squared distance to
    // the nearest ball along each ray (Gauss 8x16, 16x32, 24x48 panels): 4.72807594,
    // 4.72814238, 4.72814222; and 8.07992235, 8.08021559, 8.08022299.
    for (r, removed) in [
        ([2.0, 1.4, 1.0, 1.4, 2.0], 4.728_142_7),
        ([2.5, 1.6, 1.2, 2.0, 3.0], 8.080_223_1),
    ] {
        for reverse in [false, true] {
            let out = quadratic_corner(r, reverse).unwrap_or_else(|e| panic!("{r:?}: {e}"));
            let out = solid(out);
            assert_eq!(out.faces().count(), 9, "{r:?}");
            let spheres = out
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                .count();
            assert_eq!(spheres, 1, "{r:?}");
            let (v, err) = body_volume(&out);
            let got = 1000.0 - v;
            assert!(
                (got - removed).abs() <= 1e-6 + err,
                "{r:?} reverse {reverse}: removed {got}, want {removed}"
            );
        }
    }
}

#[test]
fn a_curved_rolling_ball_law_that_peaks_is_its_nets_ended_on_their_crossing() {
    // row `PF1177`: the pin builds a curved law's peak (its two skins intersected); each net
    // is read past the vertex and both end on their crossing, marched (sampled, as the pin's
    // `curve_between`). The pin's volumes and faces (8: the cube's 6, the two nets); its
    // round is a skin through the balls' circles, within 2e-8 of the nets
    for (r, removed) in [
        ([1.0, 1.5, 2.2, 1.5, 1.0], 5.415_362_854),
        ([1.0, 1.0, 2.0, 1.6, 1.6], 5.185_586_396),
    ] {
        for reverse in [false, true] {
            let out = quadratic_corner(r, reverse).unwrap_or_else(|e| panic!("{r:?}: {e}"));
            let out = solid(out);
            let (v, err) = body_volume(&out);
            let got = 1000.0 - v;
            assert_eq!(out.faces().count(), 8, "{r:?} reverse {reverse}");
            assert!(
                (got - removed).abs() <= 1e-6 + err,
                "{r:?} reverse {reverse}: removed {got}, want {removed}"
            );
        }
    }
}

/// The SolidCraft case 22816's frustum (radii 2 and 1, height 3) and the frustum with its top
/// rim rounded by a variable rolling ball, 0.14 at the rim's one vertex (on +x) rising to 0.28
/// halfway round and back.
fn frustum_with_a_variable_rim_round() -> (Brep, Brep) {
    let doc = Document::default();
    let body = made::cone(&Frame::WORLD, [mm(2.0), mm(1.0)], mm(3.0), &doc)
        .unwrap()
        .body;
    let rim = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.25, 0.5].iter().all(|&f| {
                (curve.point(interval.min() + f * interval.length()).z - 3.0).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let [a, b] = rim.ends();
    assert_eq!(a, b, "the rim is closed on itself");
    let v: Vec<Length> = [0.14, 0.28, 0.14].iter().map(|&x| mm(x)).collect();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &v,
        a,
    )
    .unwrap();
    let out = run(&body, &[edge_ask(rim.id(), Size::law(law))]).unwrap();
    (body, solid(out.done.body))
}

/// The SolidCraft case 22816's round: a variable rolling ball on the top rim of a frustum
/// (radii 2 and 1, height 3), a rim closed on itself at its one vertex. The law runs from
/// that vertex, 0.14 to 0.28 halfway round and back (the pin's tie of the edge's two ends
/// runs it from the interval's start), its pieces meeting at a dip at the vertex and a peak
/// halfway round. The round takes off between what the rim's constant rounds of 0.14 and
/// 0.28 take: the corner's area `r^2 (cot(a/2) - (pi - a)/2)`, `cos a = -1/sqrt(10)`,
/// turned about the axis at its centroid (Pappus), 0.01167637 and 0.04600476.
#[test]
fn a_law_on_a_rim_closed_on_itself_runs_from_its_vertex() {
    let (body, out) = frustum_with_a_variable_rim_round();
    let [before, after] = [&body, &out].map(|x| {
        volume(
            x,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    });
    let removed = before - after;
    assert!(
        (0.01167637..0.04600476).contains(&removed),
        "removed {removed}"
    );
}

/// The pin's #23099 (`a_hole_through_a_variable_round_on_a_frustums_rim_cuts_on_either_side`,
/// solidcraft#22816): a 0.2 hole 0.8 deep from the frustum's top (z 2.2..3), its rim running
/// across [`frustum_with_a_variable_rim_round`]'s round, cuts on either side of the rim's
/// vertex. The pin refused the holes at (0, -0.85) and (-0.8, 0.3) (a dropped tangent edge's
/// UV polygon past the round's domain); their mirrors built. Each cut is one valid solid; by
/// the law's mirror symmetry in y (the same radius at angles t and -t from the vertex) each
/// hole's volume is its mirror's within the pin's 1e-7; and each lies between the closed forms
/// that bound it: the frustum less the rim's constant round of 0.28 (0.04600476) and the
/// hole's column through z 2.2..3, and less the round of 0.14 (0.01167637) and the column
/// through z 2.2..2.72, below every round.
#[test]
fn a_hole_through_a_variable_round_on_a_frustums_rim_cuts_on_either_side() {
    let (_, rounded) = frustum_with_a_variable_rim_round();
    let column = |h: f64| core::f64::consts::PI * 0.1 * 0.1 * h;
    let frustum = 7.0 * core::f64::consts::PI;
    let (low, high) = (
        frustum - 0.04600476 - column(0.8),
        frustum - 0.01167637 - column(0.52),
    );
    let doc = Document::default();
    for [x, y] in [[0.0, 0.85], [-0.8, 0.3]] {
        let mut volumes = Vec::new();
        for side in [-1.0, 1.0] {
            let at = [x, side * y];
            let hole = made::cylinder(
                &Frame::new(
                    Point3::new(at[0], at[1], 2.2),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                mm(0.1),
                mm(0.8),
                &doc,
            )
            .unwrap()
            .body;
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let cut = boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{at:?}: {e:?}"))
                .body;
            let cut = solid(cut);
            assert_eq!(cut.regions().filter(|r| r.is_solid()).count(), 1, "{at:?}");
            let (v, _) = body_volume(&cut);
            assert!(low < v && v < high, "{at:?}: {v} not in {low}..{high}");
            volumes.push(v);
        }
        assert!(
            (volumes[0] - volumes[1]).abs() <= 1e-7 * volumes[1].abs().max(1.0),
            "({x}, +-{y}): {volumes:?} differ by more than the mirror allows"
        );
    }
}

/// SolidCraft's `taper_follows_the_room_along_the_edge` (`crates/kernel-solidcore/src/
/// blend_variable.rs`, PF3018 batch B1), its kernel calls. The taper law itself is
/// SolidCraft's own (`blend_variable::taper`, the room's radius at Greville points), so its
/// wedge round is [`a_rolling_ball_taper_closing_to_a_point_is_the_balls_union`] here; the
/// constant rounds the app test asks first are these:
///
/// - the plate against its wall (top narrowing from 20 to 2 along 40, both ends square):
///   r 1 fits and takes off `40 (1 - pi / 4)` (the faces go on past both ends); r 3 does not
///   fit at the narrow end, where it runs under the wall's foot `y = 20 - 0.45 x`: it is cut
///   off by the wall carried on down (the into-wall rule, rows `PF5313`, `PF5377` and `PF5378`; SolidCraft's test
///   expected it refused as too large). The section `{0 <= y <= 3, 12 <= z <= 15}` outside
///   the circle about `(3, 12)` is whole up to `x0 = 17 / 0.45`, then clipped to `y < w(x)`:
///   `x0 9 (1 - pi / 4) + (1 / 0.45) int_2^3 A(s) ds`, `A(s)` the section's area below `y = s`,
///   integrated by parts with `u = 3 - y`: `int_0^2 h + int_0^1 (3 - sqrt(9 - u^2)) u du`,
///   `h = 3 - sqrt(9 - u^2)`;
/// - the free-standing wedge's r 16 is wider than the front, whose far edge, its foot 15 down, the
///   ball through it keeps (row `PF9311`). The top narrows along the slanted wall, which closes
///   the picked edge: the round ends on that wall, so by default the foot is kept as on the
///   walled wedge below, with nothing to say. Asked to roll past, the foot is passed (the app
///   test's closed form, and solidcore's body in both settings). At `x` the section is the `w x
///   15` rectangle, `w = 20 (1 - x / 40)`, less what lies outside the circle, integrated along
///   `x`, 1e-6.
#[test]
fn taper_follows_the_room_along_the_edge() {
    let plate = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 2.0], [0.0, 20.0]],
        0.0,
        15.0,
    );
    let wall = prism(
        &[[40.0, 2.0], [0.0, 20.0], [0.0, 30.0], [40.0, 30.0]],
        -15.0,
        30.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ledge = boolean(&plate, &wall, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let at = Point3::new(20.0, 0.0, 15.0);
    let e = edge_at(&ledge, at);
    let big = |u: f64| 0.5 * (u * (9.0 - u * u).sqrt() + 9.0 * fmath::asin(u / 3.0));
    let lower = 6.0 - (big(3.0) - big(1.0)) + 1.5 - (27.0 - 8.0 * 8.0_f64.sqrt()) / 3.0;
    let cut_off = 17.0 / 0.45 * 9.0 * CIRCLE + lower / 0.45;
    let got = run(&ledge, &[edge_ask(e, Size::Radius(mm(3.0)))]).unwrap();
    let out = solid(got.done.body);
    removes(&ledge, &out, cut_off);
    let got = run(&ledge, &[edge_ask(e, Size::Radius(mm(1.0)))]).unwrap();
    let out = solid(got.done.body);
    removes(&ledge, &out, 40.0 * CIRCLE);

    let wedge = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 0.0, 15.0);
    // the section taken at width `w`: the circle's centre `c` in from the front, the bottom
    // crossed `y0` in
    let cut = |w: f64, c: f64, y0: f64| {
        let r = 16.0f64;
        let f = |v: f64| {
            0.5 * (v * (r * r - v * v).max(0.0).sqrt()
                + r * r * fmath::asin((v / r).clamp(-1.0, 1.0)))
        };
        let (s, s1) = (c.min(w), y0.min(w));
        15.0 * s1 + r * (s - s1) - (f(c - s1) - f(c - s))
    };
    let foot = (16.0f64 * 16.0 - 1.0).sqrt();
    let n = 20000;
    let e = edge_at(&wedge, at);
    for (edge_overflow, c, y0) in [
        (EdgeOverflow::KeepEdges, foot, 0.0),
        (EdgeOverflow::RollPast, 16.0, 16.0 - foot),
    ] {
        let removed: f64 = (0..n)
            .map(|i| {
                let w = 20.0 * (1.0 - (f64::from(i) + 0.5) / f64::from(n));
                cut(w, c, y0)
            })
            .sum::<f64>()
            * 40.0
            / f64::from(n);
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        let got = blend_with(
            &wedge,
            &[edge_ask(e, Size::Radius(mm(16.0)))],
            &opts,
            &mut cx,
        )
        .unwrap();
        let said = got.done.report.warnings.iter().any(|w| {
            matches!(
                w.kind,
                WarningKind::PickNotHonoured {
                    why: NotHonoured::EdgeRolledPast
                }
            )
        });
        let out = solid(got.done.body);
        let v = volume(
            &out,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = 6000.0 - removed;
        println!("{edge_overflow:?}: {v} vs {want}, said {said}");
        assert!(
            (v - want).abs() < 1e-6 * want,
            "{edge_overflow:?}: {v} vs {want}"
        );
        assert!(
            !said,
            "{edge_overflow:?}: no edge asked to be kept is passed"
        );
    }
}

/// SolidCraft's `fillet_fit_taper_closes_to_a_point` (row PF5420), its constant rounds: the
/// wedge (top narrowing from 20 to a point along 40, 15 high) against its wall (the slant
/// side carried from 15 below to 30 above), its top front edge rounded. The top's rail runs
/// into the wall and the top closes to a point where the wall's foot meets the edge, so the
/// round is built by the into-wall rule: the round on the part without the wall above the
/// top, cut off by the wall carried on down through it. At `x` the section takes off the
/// corner region outside the ball's circle, as far as `s = min(c, w)` from the front, `w = 20
/// (1 - x / 40)` the top's width, `c` the circle's centre from the front, and never below
/// the bottom (`z = 0`, 15 down): `15 min(s, y0) + r (s - y0) - (F(c - y0) - F(c - s))`
/// past `y0`, `F(v) = (v sqrt(r^2 - v^2) + r^2 asin(v / r)) / 2`, `y0` where the circle
/// crosses the bottom. Up to 15 (the front's height) the ball keeps both faces, `c = r`,
/// `y0 = 0`, and the result is the free wedge's round plus the wall: the pin's
/// 40929.5573684677 (r 12) and 40392.1458676443 (r 15). Past 15 the pin refuses
/// (`unsupported`, a blend past its faces on the body's boundary) in both overflow modes;
/// scx rounds the part without the wall as both kernels round a 15 high slab past its front
/// (row PF5425; `keeps_far_edge.rs` for the law): keeping the front's bottom edge (the
/// default, [`EdgeOverflow::KeepEdges`]) the circle passes through the front's foot, `c =
/// sqrt(r^2 - (r - 15)^2)`, `y0 = 0`; rolling past ([`EdgeOverflow::RollPast`], SolidCraft's
/// taper fit) the circle is the round's own, `c = r`, cut by the bottom, `y0 = r - sqrt(r^2 -
/// (r - 15)^2)`, which is the free wedge's round plus the wall (the pin's free wedge r 16,
/// 4195.578820867683 in both modes). The slab (0,0,0)-(40,30,15) r 16 is the same section
/// along 40: the pin's 15821.662450735623 keeping the edge and 15802.894104338413 rolling
/// past.
#[test]
fn a_wedge_against_its_wall_is_rounded_into_the_wall() {
    let wedge = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 0.0, 15.0);
    let wall = prism(
        &[[40.0, 0.0], [0.0, 20.0], [0.0, 30.0], [40.0, 30.0]],
        -15.0,
        30.0,
    );
    let slab = prism(
        &[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        0.0,
        15.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let walled = boolean(&wedge, &wall, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    // the section's area taken at width `w`
    let section = |r: f64, keep: bool, w: f64| {
        let foot = if r <= 15.0 {
            r
        } else {
            (r * r - (r - 15.0) * (r - 15.0)).sqrt()
        };
        let (c, y0) = if keep { (foot, 0.0) } else { (r, r - foot) };
        let f = |v: f64| {
            0.5 * (v * (r * r - v * v).max(0.0).sqrt()
                + r * r * fmath::asin((v / r).clamp(-1.0, 1.0)))
        };
        let s = c.min(w);
        if s <= y0 {
            15.0 * s
        } else {
            15.0 * y0 + r * (s - y0) - (f(c - y0) - f(c - s))
        }
    };
    let n = 200_000;
    let wedge_removed = |r: f64, keep: bool| {
        (0..n)
            .map(|i| section(r, keep, 20.0 * (1.0 - (f64::from(i) + 0.5) / f64::from(n))))
            .sum::<f64>()
            * 40.0
            / f64::from(n)
    };
    let cases = [
        (&walled, 12.0, true, 42000.0 - wedge_removed(12.0, true)),
        (&walled, 15.0, true, 42000.0 - wedge_removed(15.0, true)),
        (&walled, 16.0, true, 42000.0 - wedge_removed(16.0, true)),
        (&walled, 16.0, false, 42000.0 - wedge_removed(16.0, false)),
        (
            &slab,
            16.0,
            true,
            18000.0 - 40.0 * section(16.0, true, 30.0),
        ),
        (
            &slab,
            16.0,
            false,
            18000.0 - 40.0 * section(16.0, false, 30.0),
        ),
    ];
    for (body, r, keep, want) in cases {
        let e = edge_at(body, Point3::new(20.0, 0.0, 15.0));
        let opts = BlendOptions {
            edge_overflow: if keep {
                EdgeOverflow::KeepEdges
            } else {
                EdgeOverflow::RollPast
            },
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = blend_with(body, &[edge_ask(e, Size::Radius(mm(r)))], &opts, &mut cx)
            .unwrap_or_else(|e| panic!("r {r} keep {keep}: {e}"));
        let out = solid(got.done.body);
        let v = volume(
            &out,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - want).abs() < 1e-6 * want,
            "r {r} keep {keep}: {v} vs {want}"
        );
    }
}

/// The wedge of [`a_wedge_against_its_wall_is_rounded_into_the_wall`] on a floor (row PF5452,
/// the box from (-10, -20, -5) 60 x 60 x 5 joined under it), its top front edge rounded past
/// the front's height: the round's rail on the front runs below the front's foot, into the
/// floor. The round meets the floor as the into-wall rule meets a wall (D-WT1): the round of
/// the wedge, the floor kept whole. At `x` the round takes, from the `w x 15` section (`w = 20
/// (1 - x / 40)`), the corner outside the round's own circle about `(r, 15 - r)` as far as `s =
/// min(r, w)` from the front, never below the floor's top: `15 s1 + r (s - s1) - (F(r - s1) -
/// F(r - s))`, `s1 = min(r - sqrt(r^2 - (r - 15)^2), s)` where the circle crosses the floor's
/// top, `F(v) = (v sqrt(r^2 - v^2) + r^2 asin(v / r)) / 2`; the body is `24000` less its
/// integral along 40 (the pin's free wedge round plus the floor: 4195.578820867683 at r 16,
/// 2395.8037890974297 rolling past at r 25, pin 8bab5bcad1, which refuses the floor wedge
/// itself as too large past 14.99). Rolling past and keeping the edges agree at 16; at 25 the
/// round past the floor's top in Prove was refused (a cap its rail misses) where Sample built
/// it, now both build it. Keeping the edges at 25 is [`a_wedge_on_a_floor_kept_past_the_top_is_its_own_circle`].
#[test]
fn a_wedge_on_a_floor_is_rounded_into_the_floor() {
    for (r, keep) in [(16.0, true), (16.0, false), (21.0, false), (25.0, false)] {
        for sample in [false, true] {
            let (v, want) = floor_wedge(r, keep, sample, 5.0);
            assert!(
                (v - want).abs() < 1e-6 * want,
                "r {r} keep {keep} sample {sample}: {v} vs {want}"
            );
        }
    }
}

/// The floor wedge's round keeping the edges past the floor's top: the round's own circle
/// cut by the floor's top, as rolling past (coordinator 12-18, PF5452 option c, row PF5459:
/// the answer does not depend on the floor's thickness). The into-wall part keeps the floor
/// under the wedge, so its front face ended at the floor's underside, and kept there the
/// round followed a circle through that edge (20574.830332853 at r 25 for 20395.803789097).
/// The column is filled past the underside where the round's contact line on the front runs
/// below it (r 25: at z -10), and the floor given back. Both proofs, both overflows, at 20.01
/// and 25; a floor 6 thick adds its 3600 exactly at 25, the wedge's round unchanged.
#[test]
fn a_wedge_on_a_floor_kept_past_the_top_is_its_own_circle() {
    for r in [20.01, 25.0] {
        for keep in [true, false] {
            for sample in [false, true] {
                let (v, want) = floor_wedge(r, keep, sample, 5.0);
                assert!(
                    (v - want).abs() < 1e-6 * want,
                    "r {r} keep {keep} sample {sample}: {v} vs {want}"
                );
                if r == 25.0 && keep {
                    let (thick, _) = floor_wedge(r, keep, sample, 6.0);
                    assert!(
                        (thick - v - 3600.0).abs() < 1e-6 * want,
                        "r {r} sample {sample}: 6 thick {thick}, 5 thick {v}"
                    );
                }
            }
        }
    }
}

/// The free wedge of [`a_wedge_on_a_floor_is_rounded_into_the_floor`], no floor, rounded at
/// r 25: a cap its rail misses with no wall (row PF5459, t2 12-18). The front's foot is the
/// body's own bottom edge, so the into-wall rule finds no wall and is not taken: keeping the
/// edges the circle passes through the foot, `c = sqrt(r^2 - (r - 15)^2)` from the front;
/// rolling past it is the round's own circle, `c = r`, cut by the bottom (the law of
/// [`a_wedge_against_its_wall_is_rounded_into_the_wall`]; the pin's free wedge r 25:
/// 3183.931836 keeping, 2395.803789 rolling past, pin 8bab5bcad1). Both proofs.
#[test]
fn a_free_wedge_past_its_front_keeps_its_own_foot() {
    let r: f64 = 25.0;
    let foot = (r * r - (r - 15.0) * (r - 15.0)).sqrt();
    let f = |v: f64| {
        0.5 * (v * (r * r - v * v).max(0.0).sqrt() + r * r * fmath::asin((v / r).clamp(-1.0, 1.0)))
    };
    let section = |keep: bool, w: f64| {
        let (c, y0) = if keep { (foot, 0.0) } else { (r, r - foot) };
        let s = c.min(w);
        if s <= y0 {
            15.0 * s
        } else {
            15.0 * y0 + r * (s - y0) - (f(c - y0) - f(c - s))
        }
    };
    let n = 200_000;
    for keep in [true, false] {
        let removed = (0..n)
            .map(|i| section(keep, 20.0 * (1.0 - (f64::from(i) + 0.5) / f64::from(n))))
            .sum::<f64>()
            * 40.0
            / f64::from(n);
        let want = 6000.0 - removed;
        for sample in [false, true] {
            let wedge = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 0.0, 15.0);
            let doc = Document::default();
            let settings = if sample {
                Settings::new().with_proofs(scx_brep::op::Proofs::Sample)
            } else {
                Settings::new()
            };
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let e = edge_at(&wedge, Point3::new(20.0, 0.0, 15.0));
            let opts = BlendOptions {
                edge_overflow: if keep {
                    EdgeOverflow::KeepEdges
                } else {
                    EdgeOverflow::RollPast
                },
                ..BlendOptions::default()
            };
            let got = blend_with(&wedge, &[edge_ask(e, Size::Radius(mm(r)))], &opts, &mut cx)
                .unwrap_or_else(|e| panic!("keep {keep} sample {sample}: {e}"));
            let out = solid(got.done.body);
            let v = volume(
                &out,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(
                (v - want).abs() < 1e-6 * want,
                "keep {keep} sample {sample}: {v} vs {want}"
            );
        }
    }
}

/// The floor wedge rounded at the top's full width (row PF5469): at `r = 20` the round's
/// contact line on the top meets the top's far corner at `x = 0` and runs off the top past
/// it, and its contact line on the front lies at the floor's underside, `z = -5`. Prove built
/// it directly, its round dug through the floor down to `z = -5` (`125 / 3` too little,
/// 21333.333 for 21375, the check clean), where 19.99 and 20.01 were the closed form. Both
/// proofs, both overflows, at 19.99 and 20, the closed form; a floor 6 thick adds its 3600.
#[test]
fn a_wedge_on_a_floor_rounded_at_the_top_s_full_width() {
    for r in [19.99, 20.0] {
        for keep in [true, false] {
            for sample in [false, true] {
                let (v, want) = floor_wedge(r, keep, sample, 5.0);
                assert!(
                    (v - want).abs() < 1e-6 * want,
                    "r {r} keep {keep} sample {sample}: {v} vs {want}"
                );
            }
        }
    }
    for sample in [false, true] {
        let (v, want) = floor_wedge(20.0, true, sample, 6.0);
        assert!(
            (v - want).abs() < 1e-6 * want,
            "6 thick sample {sample}: {v} vs {want}"
        );
    }
}

/// The floor wedge of [`a_wedge_on_a_floor_is_rounded_into_the_floor`] rounded at `r`,
/// keeping the edges or rolling past, in Sample or Prove, checked as a solid: its volume and
/// the closed form; the floor `thick` deep.
fn floor_wedge(r: f64, keep: bool, sample: bool, thick: f64) -> (f64, f64) {
    let wedge = prism(&[[0.0, 0.0], [40.0, 0.0], [0.0, 20.0]], 0.0, 15.0);
    let floor = prism(
        &[[-10.0, -20.0], [50.0, -20.0], [50.0, 40.0], [-10.0, 40.0]],
        -thick,
        0.0,
    );
    let doc = Document::default();
    let settings = if sample {
        Settings::new().with_proofs(scx_brep::op::Proofs::Sample)
    } else {
        Settings::new()
    };
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&wedge, &floor, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let section = |w: f64| {
        let (s, t) = (r.min(w), 15.0);
        let f = |v: f64| {
            0.5 * (v * (r * r - v * v).max(0.0).sqrt()
                + r * r * fmath::asin((v / r).clamp(-1.0, 1.0)))
        };
        let s1 = (r - (r * r - (r - t) * (r - t)).sqrt()).min(s);
        t * s1 + r * (s - s1) - (f(r - s1) - f(r - s))
    };
    let n = 200_000;
    let removed = (0..n)
        .map(|i| section(20.0 * (1.0 - (f64::from(i) + 0.5) / f64::from(n))))
        .sum::<f64>()
        * 40.0
        / f64::from(n);
    let e = edge_at(&body, Point3::new(20.0, 0.0, 15.0));
    let opts = BlendOptions {
        edge_overflow: if keep {
            EdgeOverflow::KeepEdges
        } else {
            EdgeOverflow::RollPast
        },
        ..BlendOptions::default()
    };
    let got = blend_with(&body, &[edge_ask(e, Size::Radius(mm(r)))], &opts, &mut cx)
        .unwrap_or_else(|e| panic!("r {r} keep {keep} sample {sample}: {e}"));
    let out = solid(got.done.body);
    let v = volume(
        &out,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, 3600.0 * thick + 6000.0 - removed)
}
