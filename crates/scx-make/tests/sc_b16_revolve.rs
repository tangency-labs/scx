// Written for solidcorex. Apache-2.0.
//! SolidCraft's revolve tests (PF3018 batch B16): `crates/kernel-solidcore/src/tests.rs`
//! (washers, spheres, profiles on and beside the axis, the spline dome, cuts of revolved
//! bodies), `crates/kernel-solidcore/tests/revolve_on_axis.rs` (profiles ending on the axis
//! along a curve) and the revolved sheets of `crates/kernel-solidcore/src/surfaces.rs`,
//! restated over scx's `revolve`, `revolve_open`, `extrude` and `boolean`, each judged against
//! its closed form and the full check.
//!
//! SolidCraft's `revolve(plane, regions, axis point, axis direction, angle)` takes the axis as
//! a line in the sketch; scx turns about a frame's y axis. [`about`] makes that frame (origin on
//! the axis, y along it, z the sketch's normal) and maps the sketch's points into it, a
//! rotation of the sketch, so the profile is the same. A signed angle is a right-handed turn
//! about the axis direction, `Turn::Partial` from 0 to it (or from it to 0).
//!
//! Removed on purpose: the STEP round trip of `revolve_puts_a_corner_next_to_the_axis_on_it`
//! (exchange, not this crate's; the shape it checks is held here by the face count), the
//! application's `sphere` maker in `revolve_washer_and_sphere` (a sphere here is the half
//! disc's revolve), and `revolve_sheet_refuses_bad_input`'s axis of no direction (scx's axis is
//! a frame's y axis, which always has one).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // closed forms in std's libm
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{MakeError, Refusal, Span, Turn, extrude, revolve, revolve_open};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn volume(b: &Brep) -> f64 {
    measure(b).volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want} (relative {rel:e})"
    );
}

/// The body checks clean in full and is of `class`.
fn checked(what: &str, b: &Brep, class: Class) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == class, "{what}: {r:?}");
}

/// A sketch's plane: its origin and its x and y axes in space.
#[derive(Clone, Copy)]
struct Sketch {
    o: Point3,
    x: Vec3,
    y: Vec3,
}

/// SolidCraft's `Plane::XY`.
const XY: Sketch = Sketch {
    o: Point3::ORIGIN,
    x: Vec3::X,
    y: Vec3::Y,
};

/// SolidCraft's `Plane::XZ`: x along x, y along -z, its normal +y.
const XZ: Sketch = Sketch {
    o: Point3::ORIGIN,
    x: Vec3::X,
    y: Vec3::new(0.0, 0.0, -1.0),
};

/// A profile's pieces in sketch coordinates.
#[derive(Clone, Copy)]
enum S {
    /// A line.
    L((f64, f64), (f64, f64)),
    /// An arc: centre, radius, start angle, signed sweep.
    A((f64, f64), f64, f64, f64),
    /// A cubic Bezier.
    C([(f64, f64); 4]),
}

fn polygon(pts: &[(f64, f64)]) -> Vec<S> {
    (0..pts.len())
        .map(|i| S::L(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The frame of the axis through `o` along `d` in `sketch` (y along the axis, z the sketch's
/// normal), and the map of the sketch's points into it.
struct About {
    frame: Frame,
    o: (f64, f64),
    d: (f64, f64),
}

fn about(sketch: Sketch, o: (f64, f64), d: (f64, f64)) -> About {
    let n = (d.0 * d.0 + d.1 * d.1).sqrt();
    let d = (d.0 / n, d.1 / n);
    let at = sketch.o + sketch.x * o.0 + sketch.y * o.1;
    let up = sketch.x * d.0 + sketch.y * d.1;
    let normal = sketch.x.cross(sketch.y);
    About {
        frame: Frame::new(at, normal, up.cross(normal)).unwrap(),
        o,
        d,
    }
}

impl About {
    fn map(&self, p: (f64, f64)) -> Point2 {
        let (u, v) = (p.0 - self.o.0, p.1 - self.o.1);
        Point2::new(u * self.d.1 - v * self.d.0, u * self.d.0 + v * self.d.1)
    }

    fn segment(&self, s: S) -> Segment {
        match s {
            S::L(a, b) => Segment::line(self.map(a), self.map(b)),
            S::A(c, r, start, sweep) => {
                let at = |t: f64| (c.0 + r * t.cos(), c.1 + r * t.sin());
                let sense = if sweep > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(
                    self.map(c),
                    self.map(at(start)),
                    self.map(at(start + sweep)),
                    sense,
                )
            }
            S::C(p) => Segment::cubic(
                self.map(p[0]),
                self.map(p[1]),
                self.map(p[2]),
                self.map(p[3]),
            ),
        }
    }

    fn region(&self, outer: &[S]) -> Region {
        let doc = Document::default();
        Region::new(
            outer.iter().map(|&s| self.segment(s)).collect(),
            vec![],
            doc.resolution(),
        )
        .unwrap()
    }
}

/// SolidCraft's signed angle as scx's turn.
fn turn(angle: f64) -> Turn {
    if (angle.abs() - TAU).abs() < 1e-12 {
        Turn::Full
    } else if angle > 0.0 {
        Turn::Partial {
            from: 0.0,
            to: angle,
        }
    } else {
        Turn::Partial {
            from: angle,
            to: 0.0,
        }
    }
}

/// SolidCraft's `revolve(plane, [profile], o, d, angle)`.
fn revolved(
    sketch: Sketch,
    profile: &[S],
    o: (f64, f64),
    d: (f64, f64),
    angle: f64,
) -> Result<Brep, MakeError> {
    let a = about(sketch, o, d);
    let region = a.region(profile);
    run(|cx| revolve(&region, &a.frame, turn(angle), cx)).map(|m| m.body)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A cylinder of radius `r` from `base` along `axis` for `h`.
fn cylinder(base: Point3, axis: Vec3, r: f64, h: f64) -> Brep {
    let hint = if axis.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(base, axis, hint).unwrap();
    let doc = Document::default();
    let disc = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    run(|cx| extrude(&disc, &f, Span::new(Length::ZERO, Length::from_mm(h)), cx))
        .unwrap()
        .body
}

fn box_solid(lo: Point3, hi: Point3) -> Brep {
    let f = Frame::new(lo, Vec3::Z, Vec3::X).unwrap();
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    run(|cx| scx_make::block(&f, size, cx)).unwrap().body
}

/// The box of `b`'s vertices and of points along its edges.
fn outline_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p3(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut add = |q: Point3| {
        lo = p3(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p3(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    };
    for v in b.vertices() {
        add(v.point());
    }
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=400 {
                add(curve.point(interval.min() + interval.length() * f64::from(i) / 400.0));
            }
        }
    }
    (lo, hi)
}

/// SolidCraft's `revolve_washer_and_sphere`: a 5 x 5 square from 10 to 15 out on the XZ plane,
/// turned about the sketch's y axis, is a washer `pi (15^2 - 10^2) 5`, half that for a half
/// turn; a half disc of radius 10 turned whole is the ball `4/3 pi 10^3`.
#[test]
fn revolve_washer_and_sphere() {
    let square = polygon(&[(10.0, 0.0), (15.0, 0.0), (15.0, 5.0), (10.0, 5.0)]);
    let v = PI * (225.0 - 100.0) * 5.0;
    let whole = revolved(XZ, &square, (0.0, 0.0), (0.0, 1.0), TAU).unwrap();
    checked("washer", &whole, Class::Solid);
    near(volume(&whole), v, 1e-9, "washer");
    let half = revolved(XZ, &square, (0.0, 0.0), (0.0, 1.0), PI).unwrap();
    checked("half washer", &half, Class::Solid);
    near(volume(&half), v / 2.0, 1e-9, "half washer");
    let at = Sketch {
        o: p3(1.0, 2.0, 3.0),
        ..XZ
    };
    let half_disc = [
        S::A((0.0, 0.0), 10.0, -FRAC_PI_2, PI),
        S::L((0.0, 10.0), (0.0, -10.0)),
    ];
    let ball = revolved(at, &half_disc, (0.0, 0.0), (0.0, 1.0), TAU).unwrap();
    checked("ball", &ball, Class::Solid);
    near(volume(&ball), 4.0 / 3.0 * PI * 1000.0, 1e-9, "ball");
}

/// SolidCraft's `revolve_adjacent_profiles_on_the_axis`: two 30 x 20 rectangles side by side on
/// the sketch's x axis, their merged outline keeping a vertex where the shared edge met the
/// axis, turned about that axis: the cylinder `pi 20^2 60`, with no face from the axis pieces.
/// A disc of radius 40, 3 thick, from x = -1, less it is `pi 40^2 3 - pi 20^2 2`.
#[test]
fn revolve_adjacent_profiles_on_the_axis() {
    let outline = polygon(&[
        (0.0, 0.0),
        (30.0, 0.0),
        (60.0, 0.0),
        (60.0, 20.0),
        (30.0, 20.0),
        (0.0, 20.0),
    ]);
    let b = revolved(XZ, &outline, (0.0, 0.0), (1.0, 0.0), TAU).unwrap();
    checked("cylinder", &b, Class::Solid);
    near(volume(&b), PI * 400.0 * 60.0, 1e-9, "cylinder");
    assert!(
        b.faces().count() <= 4,
        "{} faces: the axis pieces sweep none",
        b.faces().count()
    );
    let disc = cylinder(p3(-1.0, 0.0, 0.0), Vec3::X, 40.0, 3.0);
    let c = cut(&disc, &b);
    checked("disc less cylinder", &c, Class::Solid);
    near(
        volume(&c),
        PI * 1600.0 * 3.0 - PI * 400.0 * 2.0,
        1e-9,
        "disc less cylinder",
    );
}

/// SolidCraft's `revolve_a_spline_dome_ending_a_hair_past_the_axis` (#17516): a plate with a
/// spline dome drawn against the axis, as the sketch solver leaves it, the spline's end and
/// the short line's top 3.8e-9 mm past the axis: that is on the axis, so the whole turn builds,
/// its volume `pi int x^2 dy` round the profile, `6000 pi` from the rim's side and the cubic's
/// polynomial integral, together `8986273 pi / 840` (exact; SolidCraft's recorded
/// 33608.582428514645 agrees to 1e-15). With the spline's end 1 mm past the axis the profile
/// crosses it and is refused.
#[test]
fn revolve_a_spline_dome_ending_a_hair_past_the_axis() {
    let profile = |x: f64| {
        vec![
            S::L((0.0, 0.0), (50.0, 0.0)),
            S::L((50.0, 0.0), (50.0, 2.4)),
            S::C([(50.0, 2.4), (35.0, 2.4), (16.0, 8.5), (x, 8.5)]),
            S::L((x, 8.5), (0.0, 2.4)),
            S::L((0.0, 2.4), (0.0, 0.0)),
        ]
    };
    let b = revolved(XZ, &profile(-3.8e-9), (0.0, 0.0), (0.0, 1.0), TAU).unwrap();
    checked("dome", &b, Class::Solid);
    near(volume(&b), PI * 8_986_273.0 / 840.0, 1e-9, "dome");
    let e = revolved(XZ, &profile(-1.0), (0.0, 0.0), (0.0, 1.0), TAU).unwrap_err();
    assert!(
        matches!(e, MakeError::Refused(Refusal::CrossesAxis { .. })),
        "{e:?}"
    );
}

const OFF: f64 = 1.19e-5;

/// SolidCraft's `revolve_puts_a_corner_next_to_the_axis_on_it` (#17528): a profile corner
/// 1.19e-5 mm from the axis, as a sketch leaves it when nothing holds the corner on the axis
/// line, goes onto the axis: the top and bottom discs, the cylinder and the cone, no hair-thin
/// cone face beside the axis.
#[test]
#[ignore = "PF3092: a corner 1.19e-5 from the axis is not put on it"]
fn revolve_puts_a_corner_next_to_the_axis_on_it() {
    let peg = polygon(&[
        (0.0, -9.0),
        (2.1, -9.0),
        (4.25, -6.85),
        (4.25, 6.5),
        (OFF, 6.5),
    ]);
    let body = revolved(XZ, &peg, (0.0, 0.0), (0.0, 1.0), TAU).unwrap();
    checked("peg", &body, Class::Solid);
    assert_eq!(
        body.faces().count(),
        4,
        "two discs, the cylinder and the cone"
    );
}

/// The rest of `revolve_puts_a_corner_next_to_the_axis_on_it`: a corner as near on the far side
/// of the axis does not count as crossing it: the rectangle turns into a cylinder `pi 5^2 5`,
/// two discs and its side.
#[test]
#[ignore = "PF3092: a corner 1.19e-5 past the axis is refused CrossesAxis, not put on it"]
fn a_corner_a_hair_past_the_axis_does_not_cross_it() {
    let across = polygon(&[(0.0, 0.0), (5.0, 0.0), (5.0, 5.0), (-OFF, 5.0)]);
    let c = revolved(XZ, &across, (0.0, 0.0), (0.0, 1.0), TAU).unwrap();
    checked("cylinder", &c, Class::Solid);
    near(volume(&c), PI * 25.0 * 5.0, 1e-6, "cylinder");
    assert_eq!(c.faces().count(), 3);
}

/// The rest of `revolve_puts_a_corner_next_to_the_axis_on_it`: a partial turn of a sliver whose
/// corners go onto the axis goes where the profile is once they are on it, not where its
/// centroid was before (the other side): the quarter turns of the sliver and of the same
/// triangle drawn on the axis have the same box.
#[test]
#[ignore = "PF3092: corners 9e-5 past the axis are refused CrossesAxis, not put on it"]
fn a_sliver_put_on_the_axis_turns_where_it_lies_then() {
    let sliver = polygon(&[(-9e-5, 0.0), (1.1e-4, 1.0), (-9e-5, 2.0)]);
    let on_axis = polygon(&[(0.0, 0.0), (1.1e-4, 1.0), (0.0, 2.0)]);
    let quarter =
        |r: &[S]| outline_box(&revolved(XY, r, (0.0, 0.0), (0.0, 1.0), FRAC_PI_2).unwrap());
    let (a, b) = (quarter(&sliver), quarter(&on_axis));
    assert!(
        a.0.distance(b.0) < 1e-9 && a.1.distance(b.1) < 1e-9,
        "{a:?} vs {b:?}"
    );
}

/// SolidCraft's `partial_revolve_on_the_axis`: a quarter turn of a 20 x 7.5 rectangle with an
/// edge on the axis (the z axis) is `pi 20^2 / 4 7.5` with five faces, none along the axis, so a
/// cylinder of radius 3.75 up from (2.5, 0, 5) cuts through the corner: it takes more than 1
/// and less than the cylinder's part above z = 5 inside the slab, `pi 3.75^2 2.5`.
#[test]
fn partial_revolve_on_the_axis() {
    let rect = polygon(&[(0.0, 0.0), (20.0, 0.0), (20.0, 7.5), (0.0, 7.5)]);
    let up = Sketch { y: Vec3::Z, ..XZ };
    let pie = revolved(up, &rect, (0.0, 0.0), (0.0, 1.0), FRAC_PI_2).unwrap();
    checked("pie", &pie, Class::Solid);
    let v = volume(&pie);
    near(v, PI * 400.0 / 4.0 * 7.5, 1e-9, "pie");
    assert_eq!(pie.faces().count(), 5);
    let c = cut(&pie, &cylinder(p3(2.5, 0.0, 5.0), Vec3::Z, 3.75, 22.5));
    checked("cut pie", &c, Class::Solid);
    let vc = volume(&c);
    assert!(vc < v - 1.0 && vc > v - PI * 3.75 * 3.75 * 2.5, "{vc}");
}

/// SolidCraft's `trimmed_revolved_faces_measure_exactly`: a slot with concave ends (z from 45
/// to 75, 8 wide, ends hollowed by circles of radius 4 about z = 45 and 75) sketched on the
/// plane x = 12.5 and cut 4 deep into a shaft of radius 12.5 (10 at its ends). Removed:
/// `int_-4^4 (sqrt(12.5^2 - y^2) - 8.5) (30 - 2 sqrt(16 - y^2)) dy`, by Simpson's rule in
/// `y = 4 sin t` (smooth), far finer than the application's midpoint rule.
#[test]
fn trimmed_revolved_faces_measure_exactly() {
    let slot = [
        S::A((-45.0, 0.0), 4.0, FRAC_PI_2, PI),
        S::L((-45.0, -4.0), (-75.0, -4.0)),
        S::A((-75.0, 0.0), 4.0, -FRAC_PI_2, PI),
        S::L((-75.0, 4.0), (-45.0, 4.0)),
    ];
    // the sketch at x = 12.5, its x along -z and y along y: its normal +x
    let face = Sketch {
        o: p3(12.5, 0.0, 0.0),
        x: Vec3::new(0.0, 0.0, -1.0),
        y: Vec3::Y,
    };
    // along the sketch's own y axis, `about` is the sketch's frame and leaves points as drawn
    let a = about(face, (0.0, 0.0), (0.0, 1.0));
    let region = a.region(&slot);
    let tool = run(|cx| {
        extrude(
            &region,
            &a.frame,
            Span::new(Length::from_mm(-4.0), Length::from_mm(1.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let pts = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, -30.0),
        (12.5, -30.0),
        (12.5, -90.0),
        (10.0, -90.0),
        (10.0, -120.0),
        (0.0, -120.0),
    ];
    let shaft = revolved(XZ, &polygon(&pts), (0.0, 0.0), (0.0, -1.0), TAU).unwrap();
    let c = cut(&shaft, &tool);
    checked("slotted shaft", &c, Class::Solid);
    let n = 20_000;
    let h = PI / f64::from(n);
    let f = |t: f64| {
        let y = 4.0 * t.sin();
        ((156.25 - y * y).sqrt() - 8.5) * (30.0 - 8.0 * t.cos()) * 4.0 * t.cos()
    };
    let mut want = f(-FRAC_PI_2) + f(FRAC_PI_2);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        want += w * f(-FRAC_PI_2 + h * f64::from(i));
    }
    want *= h / 3.0;
    near(volume(&shaft) - volume(&c), want, 1e-7, "removed");
}

/// `revolve_on_axis.rs`'s radius.
const R: f64 = 3.0;

/// A quarter of a circle of radius `R` about `c`, counter-clockwise from `start`.
fn quarter(c: (f64, f64), start: f64) -> S {
    S::A(c, R, start, FRAC_PI_2)
}

/// Half a slot (radius `R`, centres 14 apart) cut along its centreline on the x axis.
fn half_slot() -> Vec<S> {
    vec![
        S::L((0.0, 0.0), (20.0, 0.0)),
        quarter((17.0, 0.0), 0.0),
        S::L((17.0, R), (3.0, R)),
        quarter((3.0, 0.0), FRAC_PI_2),
    ]
}

/// SolidCraft's `revolves_that_end_on_the_axis_along_a_curve_have_their_volume`
/// (`tests/revolve_on_axis.rs`): profiles meeting the axis (the sketch's x axis) at the end of
/// an arc or a slanted line, a half slot (a capsule `pi R^2 14 + 4/3 pi R^3`), a quarter disc
/// (half a ball), a bullet and a drill point, on the XY plane and on one moved and turned away
/// from it, turned a quarter, a half either way and a whole turn: each the turn's share of the
/// whole turn's closed form.
#[test]
fn revolves_that_end_on_the_axis_along_a_curve_have_their_volume() {
    let sphere = 4.0 / 3.0 * PI * R.powi(3);
    let cylinder = PI * R * R * 14.0;
    let shapes = [
        ("half slot", half_slot(), cylinder + sphere),
        (
            "quarter disc",
            vec![
                S::L((-R, 0.0), (0.0, 0.0)),
                S::L((0.0, 0.0), (0.0, R)),
                quarter((0.0, 0.0), FRAC_PI_2),
            ],
            sphere / 2.0,
        ),
        (
            "bullet",
            vec![
                S::L((0.0, 0.0), (17.0, 0.0)),
                S::L((17.0, 0.0), (17.0, R)),
                S::L((17.0, R), (3.0, R)),
                quarter((3.0, 0.0), FRAC_PI_2),
            ],
            cylinder + sphere / 2.0,
        ),
        (
            "drill point",
            polygon(&[(0.0, 0.0), (20.0, 0.0), (20.0, R), (3.0, R)]),
            PI * R * R * 17.0 + PI * R * R * 3.0 / 3.0,
        ),
    ];
    let planes = [
        XY,
        Sketch {
            o: p3(5.0, 7.0, 10.0),
            x: Vec3::Y,
            y: Vec3::Z,
        },
    ];
    for (name, r, full) in &shapes {
        for plane in planes {
            for angle in [FRAC_PI_2, PI, -PI, TAU] {
                let what = format!("{name} turned {angle} at {:?}", plane.o);
                let body = revolved(plane, r, (0.0, 0.0), (1.0, 0.0), angle)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                checked(&what, &body, Class::Solid);
                near(volume(&body), full * angle.abs() / TAU, 1e-9, &what);
            }
        }
    }
}

/// SolidCraft's `a_half_slot_revolved_about_a_centreline_in_a_face_cuts_it`
/// (`tests/revolve_on_axis.rs`): the half slot from x = 10 to 30 drawn with its centreline on
/// y = 10 of a 40 x 20 x 10 plate's top face, on a sketch facing out of the plate and on one
/// facing into it, turned half a turn either way or whole about the centreline: a half turn
/// into the plate, or a whole one, cuts away the half of the capsule below the face; a half
/// turn out of it misses.
#[test]
fn a_half_slot_revolved_about_a_centreline_in_a_face_cuts_it() {
    let plate = box_solid(Point3::ORIGIN, p3(40.0, 20.0, 10.0));
    let whole = volume(&plate);
    let inside = (PI * R * R * 14.0 + 4.0 / 3.0 * PI * R.powi(3)) / 2.0;
    for flip in [1.0, -1.0] {
        let plane = Sketch {
            o: p3(10.0, 10.0, 10.0),
            x: Vec3::X,
            y: Vec3::Y * flip,
        };
        for angle in [PI, -PI, TAU] {
            let what = format!("flip {flip}, turned {angle}");
            let tool = revolved(plane, &half_slot(), (0.0, 0.0), (1.0, 0.0), angle).unwrap();
            let into = angle.abs() > PI || outline_box(&tool).0.z < 9.0;
            let c = cut(&plate, &tool);
            checked(&what, &c, Class::Solid);
            let removed = whole - volume(&c);
            let want = if into { inside } else { 0.0 };
            assert!(
                (removed - want).abs() < 1e-9 * inside,
                "{what}: removed {removed} instead of {want}"
            );
        }
    }
}

/// The open revolve of `chain` (drawn on the XY plane) about the sketch's y axis from `start`
/// for `sweep`.
fn sheet(chain: &[S], joins: &[bool], start: f64, sweep: f64) -> Result<Brep, String> {
    let a = about(XY, (0.0, 0.0), (0.0, 1.0));
    sheet_about(&a, chain, joins, start, sweep)
}

fn sheet_about(
    a: &About,
    chain: &[S],
    joins: &[bool],
    start: f64,
    sweep: f64,
) -> Result<Brep, String> {
    let doc = Document::default();
    let profile = Polycurve::new(
        chain.iter().map(|&s| a.segment(s)).collect(),
        doc.resolution(),
    )
    .map_err(|e| format!("{e:?}"))?;
    let t = if start == 0.0 && sweep == TAU {
        Turn::Full
    } else {
        Turn::Partial {
            from: start,
            to: start + sweep,
        }
    };
    run(|cx| revolve_open(&profile, joins, &a.frame, t, cx))
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's `revolve_sheet_areas` (`surfaces.rs`): sheets turned about the sketch's y axis
/// against their closed-form areas: a cylinder `2 pi 3 4` (and a quarter of one started a
/// quarter turn round), cones `pi 3 5` with the apex at either end, a sphere `4 pi 2^2` from a
/// half circle, and a 1 x 1 square's ring by Pappus `2 pi (2 + 3 + 2.5 + 2.5)`. A partial turn
/// is a sheet. (The application measured meshes to 2e-3; scx's walls are exact.)
#[test]
fn revolve_sheet_areas() {
    let wall = [S::L((3.0, 0.0), (3.0, 4.0))];
    let area_of =
        |chain: &[S], start: f64, sweep: f64| area(&sheet(chain, &[], start, sweep).unwrap());
    near(area_of(&wall, 0.0, TAU), TAU * 3.0 * 4.0, 1e-9, "cylinder");
    near(
        area_of(&wall, FRAC_PI_2, FRAC_PI_2),
        FRAC_PI_2 * 3.0 * 4.0,
        1e-9,
        "quarter cylinder",
    );
    near(
        area_of(&[S::L((0.0, 0.0), (3.0, 4.0))], 0.0, TAU),
        PI * 15.0,
        1e-9,
        "cone",
    );
    near(
        area_of(&[S::L((3.0, 4.0), (0.0, 0.0))], 0.0, TAU),
        PI * 15.0,
        1e-9,
        "cone reversed",
    );
    checked(
        "partial",
        &sheet(&wall, &[], 0.0, 1.0).unwrap(),
        Class::Sheet,
    );
    let half = [S::A((0.0, 0.0), 2.0, -FRAC_PI_2, PI)];
    near(area_of(&half, 0.0, TAU), 16.0 * PI, 1e-9, "sphere");
    checked(
        "half sphere",
        &sheet(&half, &[], 0.0, PI).unwrap(),
        Class::Sheet,
    );
    let ring = polygon(&[(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)]);
    near(area_of(&ring, 0.0, TAU), TAU * 10.0, 1e-9, "ring");
}

/// SolidCraft's `revolve_sheet_refuses_bad_input` (`surfaces.rs`): a chain crossing the axis,
/// one lying on it, no turn, more than a turn, a turn not a number and no chain are refused.
#[test]
fn revolve_sheet_refuses_bad_input() {
    let wall = [S::L((1.0, 0.0), (1.0, 1.0))];
    for (what, r) in [
        (
            "crosses the axis",
            sheet(&[S::L((-1.0, 0.0), (1.0, 1.0))], &[], 0.0, 1.0),
        ),
        (
            "on the axis",
            sheet(&[S::L((0.0, 0.0), (0.0, 1.0))], &[], 0.0, 1.0),
        ),
        ("no turn", sheet(&wall, &[], 0.0, 0.0)),
        ("more than a turn", sheet(&wall, &[], 0.0, 7.0)),
        ("not a number", sheet(&wall, &[], 0.0, f64::NAN)),
        ("no chain", sheet(&[], &[], 0.0, 1.0)),
    ] {
        assert!(r.is_err(), "{what}: {r:?}");
    }
    // SolidCraft refuses a closed chain touching the axis too. scx builds it: the unit square
    // with a side on the axis turned 1 radian is the open wedge, its side on the axis sweeping
    // nothing, two sectors of area 1/2 and the cylinder's strip of area 1, a valid sheet.
    let wedge = sheet(
        &polygon(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]),
        &[],
        0.0,
        1.0,
    )
    .unwrap();
    checked("wedge", &wedge, Class::Sheet);
    near(area(&wedge), 2.0, 1e-9, "wedge");
}

/// De Casteljau: the cubic `p` split at `t`.
/// The control points of a planar cubic.
type Cubic = [(f64, f64); 4];

fn split(p: Cubic, t: f64) -> (Cubic, Cubic) {
    let lerp = |a: (f64, f64), b: (f64, f64)| (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
    let (a, b, c) = (lerp(p[0], p[1]), lerp(p[1], p[2]), lerp(p[2], p[3]));
    let (d, e) = (lerp(a, b), lerp(b, c));
    let m = lerp(d, e);
    ([p[0], a, d, m], [m, e, c, p[3]])
}

/// SolidCraft's `revolve_sheet_whole_curves_turns_one_face_over_the_spans_of_one_curve`
/// (`surfaces.rs`): a cubic's three spans (split at 1/3 and 2/3) turned a quarter about the
/// line y = -5 are one face when the spans are joined as one curve and a face per span when
/// they are not, the same surface either way (equal areas).
#[test]
fn revolve_sheet_whole_curves_turns_one_face_over_the_spans_of_one_curve() {
    let cubic = [(0.0, 0.0), (8.0, 12.0), (22.0, 12.0), (30.0, 0.0)];
    let (first, rest) = split(cubic, 1.0 / 3.0);
    let (second, third) = split(rest, 0.5);
    let spans = [S::C(first), S::C(second), S::C(third)];
    let a = about(XY, (0.0, -5.0), (1.0, 0.0));
    let apart = sheet_about(&a, &spans, &[false, false, false], 0.0, FRAC_PI_2).unwrap();
    assert_eq!(apart.faces().count(), 3);
    let whole = sheet_about(&a, &spans, &[false, true, true], 0.0, FRAC_PI_2).unwrap();
    assert_eq!(whole.faces().count(), 1);
    checked("joined", &whole, Class::Sheet);
    near(area(&whole), area(&apart), 1e-9, "the same surface");
}
