// Written for solidcorex. Apache-2.0.
//! `loft` and `loft_guided` (research 75 MK10), judged against closed forms: the cylinder
//! through stacked circles, translated and scaled squares with square ends of given weights
//! (the corner paths are Hermite curves, so volumes and centroids are integrals of
//! polynomials, taken exactly by Gauss-Legendre), the frustum on a straight rail, and the
//! certificate's bound above an exact lower bound of the rail's distance on every span.
//!
//! Ported from the pin's ops `tests/sweep.rs:1334, :1359, :1398` and `tests/loft_rails.rs:147`;
//! each pin number is checked here against the closed form, not against the pin.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::MakeError;
use scx_make::loft::{
    Guides, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, MAX_WIRES, RailNode,
    Section, Wire, WireAt, loft, loft_guided, loft_piecewise,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;
use scx_testkit::bodies::check::{Tolerance, violations};

fn at(origin: Point3) -> Frame {
    Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn level(z: f64) -> Frame {
    at(Point3::new(0.0, 0.0, z))
}

/// The square of half-side `h` about `(cx, cy)`, counter-clockwise from its lowest corner.
fn square(h: f64, cx: f64, cy: f64) -> Vec<Segment> {
    let p = [
        Point2::new(cx - h, cy - h),
        Point2::new(cx + h, cy - h),
        Point2::new(cx + h, cy + h),
        Point2::new(cx - h, cy + h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

fn made(sections: &[Section], how: &Loft) -> scx_make::Made<LoftFaces> {
    loft(sections, how, &mut PlainCx::new().cx(&Document::default())).unwrap()
}

fn refused(sections: &[Section], how: &Loft) -> LoftError {
    match loft(sections, how, &mut PlainCx::new().cx(&Document::default())) {
        Err(MakeError::Loft(e)) => e,
        other => panic!("not a loft error: {other:?}"),
    }
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

fn centroid(m: &Mass) -> Point3 {
    m.about + m.first / m.volume
}

fn square_end(weight: f64) -> LoftEnd {
    LoftEnd::Square { weight, order: 1 }
}

/// The 5-point Gauss-Legendre rule on `[0, 1]`: exact for polynomials of degree 9.
fn gauss(f: impl Fn(f64) -> f64) -> f64 {
    let x = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    x.iter()
        .zip(w)
        .map(|(&x, w)| w * f(f64::midpoint(x, 1.0)))
        .sum::<f64>()
        / 2.0
}

/// A coordinate of a corner's path on `s` in `[0, 1]` and its derivative: from `a` to `b`
/// with the end derivatives held where given (a cubic Hermite with both, the quadratic
/// with one, the line with none), as the skin through two sections makes it.
fn path(a: f64, b: f64, d: [Option<f64>; 2], s: f64) -> (f64, f64) {
    match d {
        [Some(d0), Some(d1)] => {
            let h00 = 2.0 * s * s * s - 3.0 * s * s + 1.0;
            let h10 = s * s * s - 2.0 * s * s + s;
            let h01 = -2.0 * s * s * s + 3.0 * s * s;
            let h11 = s * s * s - s * s;
            let g00 = 6.0 * s * s - 6.0 * s;
            let g10 = 3.0 * s * s - 4.0 * s + 1.0;
            let g01 = -6.0 * s * s + 6.0 * s;
            let g11 = 3.0 * s * s - 2.0 * s;
            (
                a * h00 + d0 * h10 + b * h01 + d1 * h11,
                a * g00 + d0 * g10 + b * g01 + d1 * g11,
            )
        }
        [Some(d0), None] => {
            let c = b - a - d0;
            (a + d0 * s + c * s * s, d0 + 2.0 * c * s)
        }
        [None, Some(d1)] => {
            let c = a - b + d1;
            let t = s - 1.0;
            (b + d1 * t + c * t * t, d1 + 2.0 * c * t)
        }
        [None, None] => (a + (b - a) * s, b - a),
    }
}

fn weights(ends: [LoftEnd; 2]) -> [Option<f64>; 2] {
    ends.map(|e| match e {
        LoftEnd::Square { weight, .. } | LoftEnd::Drafted { weight, .. } => Some(weight),
        LoftEnd::Free | LoftEnd::Leave(_) => None,
    })
}

// ops `tests/sweep.rs:1359`: three circles of radius 5 at z = 0, 5, 12 loft to the cylinder,
// whichever ends are square: every section is the first moved along z, so every control
// column is the same curve moved, and the skin is the cylinder over z in [0, 12].
#[test]
fn stacked_circles_loft_to_the_cylinder() {
    let sections: Vec<Section> = [0.0, 5.0, 12.0]
        .iter()
        .map(|&z| Section::new(level(z), circle(5.0)))
        .collect();
    for ends in [
        [square_end(1.0), LoftEnd::Free],
        [square_end(1.0), square_end(1.0)],
        [LoftEnd::Free, LoftEnd::Free],
    ] {
        let m = made(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
        );
        assert_valid(&m.body);
        // One wall: the circle's section is one edge, its arcs spans of one curve.
        assert_eq!(m.faces.walls.len(), 1, "{ends:?}");
        assert_eq!(m.body.faces().len(), 3, "{ends:?}");
        let mass = measure(&m.body);
        assert_near(mass.volume, 25.0 * PI * 12.0, 1e-9, "cylinder volume");
        assert!(mass.error.volume <= 1e-9 * mass.volume);
        assert_near(
            mass.area,
            2.0 * PI * 5.0 * 12.0 + 2.0 * 25.0 * PI,
            1e-9,
            "area",
        );
        assert!(m.faces.certificate.through <= 1e-9);
        assert_eq!(m.faces.certificate.wires, 3);
    }
}

/// The volume and centroid of the loft of the square of side 10 at `z = 0` to the same
/// square moved by `(dx, 0, dz)`, with `ends`: the cross-section at `s` is the square moved by
/// the corner path `(x(s), z(s))`, so `V = 100 (z(1) - z(0))` and
/// `V x̄ = int 100 (5 + x) z' ds`.
fn shifted_closed_form(dx: f64, dz: f64, ends: [LoftEnd; 2]) -> (f64, Point3) {
    // A square end's derivative is `weight |Q - P|` per unit `s`, along z.
    let c = (dx * dx + dz * dz).sqrt();
    let w = weights(ends);
    let dz_end = w.map(|w| w.map(|w| w * c));
    let dx_end = w.map(|w| w.map(|_| 0.0));
    let x = |s| path(0.0, dx, dx_end, s);
    let z = |s| path(0.0, dz, dz_end, s);
    let v = gauss(|s| 100.0 * z(s).1);
    let mx = gauss(|s| 100.0 * (5.0 + x(s).0) * z(s).1);
    let mz = gauss(|s| 100.0 * z(s).0 * z(s).1);
    (v, Point3::new(mx / v, 5.0, mz / v))
}

// ops `tests/sweep.rs:1334`: the square of side 10 at z = 0 and the same square moved 6 in
// x at z = 8, square ends of weights 1.2 and 0.6: volume 800, centroid (7.55, 5, 4), six
// faces; a square start of 0.8 and a free end put the centroid at x = 7, the reverse at 9.
#[test]
fn shifted_squares_have_their_closed_form_centroids() {
    let sections = [
        Section::new(level(0.0), square(5.0, 5.0, 5.0)),
        Section::new(level(8.0), square(5.0, 11.0, 5.0)),
    ];
    let cases = [
        ([square_end(1.2), square_end(0.6)], 7.55),
        ([square_end(0.8), LoftEnd::Free], 7.0),
        ([LoftEnd::Free, square_end(0.8)], 9.0),
    ];
    for (ends, pin_x) in cases {
        let m = made(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
        );
        assert_valid(&m.body);
        assert_eq!(m.body.faces().len(), 6);
        assert_eq!(m.faces.walls.len(), 4);
        let (v, c) = shifted_closed_form(6.0, 8.0, ends);
        // The pin's numbers are the closed form's.
        assert_near(v, 800.0, 1e-12, "closed-form volume");
        assert_near(c.x, pin_x, 1e-12, "closed-form centroid x");
        let mass = measure(&m.body);
        let got = centroid(&mass);
        assert_near(mass.volume, v, 1e-9, "volume");
        for (g, w, what) in [(got.x, c.x, "x"), (got.y, c.y, "y"), (got.z, c.z, "z")] {
            assert!(
                (g - w).abs() <= 1e-7,
                "{ends:?} centroid {what}: {g} vs {w}"
            );
        }
        assert!((c.z - 4.0).abs() <= 1e-12);
    }
}

/// The volume of the loft of the square of half-side 5 at `z = 0` to that of half-side 10
/// at `z = 12`, with `ends`: the cross-section at `s` is the square of half-side `h(s)` at
/// `z(s)`, so `V = int 4 h^2 z' ds`.
fn scaled_volume(ends: [LoftEnd; 2]) -> f64 {
    let c = 194.0_f64.sqrt();
    let w = weights(ends);
    let h = |s| path(5.0, 10.0, w.map(|w| w.map(|_| 0.0)), s);
    let z = |s| path(0.0, 12.0, w.map(|w| w.map(|w| w * c)), s);
    gauss(|s| 4.0 * h(s).0 * h(s).0 * z(s).1)
}

// ops `tests/sweep.rs:1398`: centred squares of half-sides 5 at z = 0 and 10 at z = 12 with
// square ends of weights (1, 1), (0.4, 1), (1.8, 1), (1, 0.4), (1, 1.8): each volume is its
// closed form to 1e-8, and the volume moves the same way as the closed form's in each
// weight.
#[test]
fn centred_squares_follow_their_end_weights() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(12.0), square(10.0, 0.0, 0.0)),
    ];
    let pairs = [(1.0, 1.0), (0.4, 1.0), (1.8, 1.0), (1.0, 0.4), (1.0, 1.8)];
    let mut got = Vec::new();
    for (a, b) in pairs {
        let ends = [square_end(a), square_end(b)];
        let m = made(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
        );
        assert_valid(&m.body);
        let want = scaled_volume(ends);
        let v = measure(&m.body).volume;
        assert_near(v, want, 1e-8, &format!("volume at ({a}, {b})"));
        got.push((v, want));
    }
    // The start weight: (0.4, 1), (1, 1), (1.8, 1); the end weight: (1, 0.4), (1, 1), (1, 1.8).
    for [lo, mid, hi] in [[1, 0, 2], [3, 0, 4]] {
        let sign = (got[hi].1 - got[mid].1).signum();
        assert_ne!(sign, 0.0);
        assert_eq!((got[mid].1 - got[lo].1).signum(), sign);
        assert_eq!((got[hi].0 - got[mid].0).signum(), sign);
        assert_eq!((got[mid].0 - got[lo].0).signum(), sign);
    }
}

// The loft does not depend on where it is: the shifted squares of :1334 turned and moved
// far from the origin keep their volume.
#[test]
fn a_loft_moved_keeps_its_volume() {
    let z = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap();
    let x = Vec3::new(-3.0, 0.5, 1.0);
    let o = Point3::new(1250.0, -2125.0, 600.0);
    let f = |h: f64| Frame::new(o + *z * h, *z, x).unwrap();
    let sections = [
        Section::new(f(0.0), square(5.0, 5.0, 5.0)),
        Section::new(f(8.0), square(5.0, 11.0, 5.0)),
    ];
    let ends = [square_end(1.2), square_end(0.6)];
    let m = made(
        &sections,
        &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
    );
    assert_valid(&m.body);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(o);
    let mass = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_near(mass.volume, 800.0, 1e-9, "volume");
}

// A square to a circle, and a triangle to a square (a lone vertex cuts the other section):
// valid closed solids, every wall between one segment of each, and the square-to-circle
// volume between the circle's prism and the square's.
#[test]
fn unlike_sections_loft_to_valid_solids() {
    let m = made(
        &[
            Section::new(level(0.0), square(5.0, 0.0, 0.0)),
            Section::new(level(10.0), circle(5.0)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    let v = measure(&m.body).volume;
    assert!(25.0 * PI * 10.0 < v && v < 100.0 * 10.0, "{v}");

    let tri = vec![
        Segment::line(Point2::new(-6.0, -4.0), Point2::new(6.0, -4.0)),
        Segment::line(Point2::new(6.0, -4.0), Point2::new(0.0, 7.0)),
        Segment::line(Point2::new(0.0, 7.0), Point2::new(-6.0, -4.0)),
    ];
    let m = made(
        &[
            Section::new(level(0.0), tri),
            Section::new(level(9.0), square(5.0, 0.0, 0.0)),
        ],
        &Loft::new(LoftRules::as_saved()).with_ends(square_end(1.0), LoftEnd::Free),
    );
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    assert_eq!(m.body.faces().len(), 6);
    assert!(measure(&m.body).volume > 0.0);
}

// A loft wound the other way, or with its second plane facing back, is the same solid.
#[test]
fn winding_and_facing_do_not_matter() {
    let reversed: Vec<Segment> = square(5.0, 0.0, 0.0)
        .iter()
        .rev()
        .map(|s| Segment::line(s.end(), s.start()))
        .collect();
    let back = Frame::new(
        Point3::new(0.0, 0.0, 12.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ends = [square_end(1.0), square_end(1.0)];
    let m = made(
        &[
            Section::new(level(0.0), reversed),
            Section::new(back, square(10.0, 0.0, 0.0)),
        ],
        &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
    );
    assert_valid(&m.body);
    assert_near(measure(&m.body).volume, scaled_volume(ends), 1e-8, "volume");
}

#[test]
fn bad_input_is_refused_with_its_cause() {
    let one = [Section::new(level(0.0), square(5.0, 0.0, 0.0))];
    assert!(matches!(
        refused(&one, &Loft::new(LoftRules::as_saved())),
        LoftError::Refused(LoftRefusal::TooFewSections { count: 1 })
    ));
    let mut open = square(5.0, 0.0, 0.0);
    open.pop();
    let e = refused(
        &[
            Section::new(level(0.0), open),
            Section::new(level(5.0), square(5.0, 0.0, 0.0)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert!(
        matches!(e, LoftError::Refused(LoftRefusal::Open { section: 0, .. })),
        "{e:?}"
    );
    let flat = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(0.0), square(5.0, 20.0, 0.0)),
    ];
    assert!(matches!(
        refused(&flat, &Loft::new(LoftRules::as_saved())),
        LoftError::Refused(LoftRefusal::StepInPlane)
    ));
    let two = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(5.0), square(5.0, 0.0, 0.0)),
    ];
    for w in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = refused(
            &two,
            &Loft::new(LoftRules::as_saved()).with_ends(square_end(w), LoftEnd::Free),
        );
        assert!(
            matches!(e, LoftError::Refused(LoftRefusal::Weight { .. })),
            "{e:?}"
        );
        assert_eq!(e.name(), "loft_end_weight");
    }
}

/// Rails through the first corners of the sections, the stations the skin's own rows (no
/// map: the skin is what it is between the sections).
struct Corners {
    rails: Vec<NurbsCurve<3>>,
}

impl Guides for Corners {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &self.rails
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let t = match wire.at {
            WireAt::Section(k) => k as f64,
            WireAt::Station { span, f } => span as f64 + f,
        };
        Ok(vec![RailNode { t, u: 0.0 }])
    }

    fn station(
        &self,
        _span: usize,
        _f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

/// [`Corners`], never with wires enough between two sections.
struct Winding(Corners);

impl Guides for Winding {
    fn rails(&self) -> &[NurbsCurve<3>] {
        self.0.rails()
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        self.0.nodes(wire)
    }

    fn station(
        &self,
        span: usize,
        f: f64,
        skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        self.0.station(span, f, skin)
    }

    fn wide(&self, _span: usize, _f: f64) -> bool {
        true
    }
}

/// A loft that wants more wires than there may be is refused as what it is: by its rail where that is
/// not held, and by its bend where every rail is.
#[test]
fn a_bend_past_the_most_wires_is_not_blamed_on_a_held_rail() {
    let ask = |tol: f64, to: [f64; 3]| {
        let rails = vec![rail(vec![[-5.0, -5.0, 0.0], to])];
        let got = loft_guided(
            &similar(),
            &Loft::new(LoftRules::as_saved()),
            &Winding(Corners { rails }),
            Accuracy::new(Length::from_mm(tol)).unwrap(),
            &mut PlainCx::new().cx(&Document::default()),
        );
        match got {
            Err(MakeError::Loft(e)) => e,
            other => panic!("not a loft error: {other:?}"),
        }
    };
    let held = ask(1e-4, [-10.0, -10.0, 10.0]);
    let LoftError::Refused(LoftRefusal::BendPastStationCap { span, asked, wires }) = held else {
        panic!("{held:?}")
    };
    assert_eq!((span, asked, wires), (0, 1e-4, 257));
    // the rail ends a hundredth beside the corner
    let off = ask(1e-4, [-10.01, -10.0, 10.0]);
    let LoftError::Refused(LoftRefusal::RailPastStationCap { asked, reached, .. }) = off else {
        panic!("{off:?}")
    };
    assert!(reached > asked, "{reached}");
}

fn rail(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    NurbsCurve::new(KnotVector::new(d, knots).unwrap(), points, None).unwrap()
}

fn similar() -> [Section; 2] {
    [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(10.0), square(10.0, 0.0, 0.0)),
    ]
}

fn guided(rails: Vec<NurbsCurve<3>>, tol: f64) -> scx_make::Made<LoftFaces> {
    loft_guided(
        &similar(),
        &Loft::new(LoftRules::as_saved()),
        &Corners { rails },
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

/// The search for a place where the skin passes through itself is part of a loft's work, with rails
/// or without: a loft with less than it takes says that its budget ran out.
#[test]
fn a_loft_short_of_the_work_for_its_skin_says_so() {
    let doc = Document::default();
    let plain = |limit: u64| {
        let mut cx = PlainCx::with_budget(limit);
        loft(
            &similar(),
            &Loft::new(LoftRules::as_saved()),
            &mut cx.cx(&doc),
        )
        .map(|_| ())
    };
    let line = rail(vec![[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    let zone = doc.resolution().zone().mm();
    let railed = |limit: u64| {
        loft_guided(
            &similar(),
            &Loft::new(LoftRules::as_saved()),
            &Corners {
                rails: vec![line.clone()],
            },
            Accuracy::new(Length::from_mm(zone)).unwrap(),
            &mut PlainCx::with_budget(limit).cx(&doc),
        )
        .map(|_| ())
    };
    let ways: [&dyn Fn(u64) -> Result<(), MakeError>; 2] = [&plain, &railed];
    for (k, way) in ways.into_iter().enumerate() {
        let (mut short, mut enough) = (0, 1_u64 << 40);
        assert_eq!(way(enough), Ok(()));
        while enough - short > 1 {
            let mid = u64::midpoint(short, enough);
            match way(mid) {
                Ok(()) => enough = mid,
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{k}, {mid}: {e:?}");
                    short = mid;
                }
            }
        }
        // The search is the last of it: 17 lines of 3 points, their 63 blocks and the pairs of them.
        assert!(
            matches!(way(short), Err(MakeError::Loft(LoftError::Exhausted(_)))),
            "{k}"
        );
        assert!(enough > 20, "{k}: {enough}");
    }
}

// `tests/loft_rails.rs:147`: similar sections (the second the first scaled 2 and lifted 10)
// on the straight rail through their first corners give the frustum: the bound on the one
// span is at most 1e-6, no station is added, and the rail is on the skin to 1e-9.
#[test]
fn similar_sections_on_a_straight_rail_are_the_frustum() {
    let line = rail(vec![[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    // Held to the resolution (the finest a guided loft takes); the bound is far below it.
    let res = Document::default().resolution().zone().mm();
    let m = guided(vec![line.clone()], res);
    assert_valid(&m.body);
    let cert = &m.faces.certificate;
    assert_eq!(cert.wires, 2);
    assert_eq!(cert.spans.len(), 1);
    let SpanBound::Bounded(b) = cert.spans[0].bound else {
        panic!("unbounded");
    };
    assert!(b.mm() <= 1e-6, "{b:?}");
    // The frustum: the walls through the corners' lines, the volume h (A1 + A2 + sqrt(A1 A2)) / 3.
    let v = measure(&m.body).volume;
    assert_near(
        v,
        10.0 * (100.0 + 400.0 + 200.0) / 3.0,
        1e-9,
        "frustum volume",
    );
    // The wall is flat, so it is written as its plane (the pin's railed skin runs
    // `flat_walls_as_planes`, WR-782; changed on purpose with PF3014): the rail lies in it.
    let wall = m.body.face(m.faces.walls[0]).unwrap();
    let Surface::Plane(pl) = wall.surface() else {
        panic!("the flat wall is not its plane");
    };
    let (n, o): (Vec3, _) = (*pl.frame().z(), pl.frame().origin());
    for i in 0..=20 {
        let t = f64::from(i) / 20.0;
        let r = line.point(t, Approach::Above).unwrap();
        let d = n.dot(Point3::from_array(r) - o).abs();
        assert!(d <= 1e-9, "rail off the skin by {d} at {t}");
    }
}

/// The outward distance of `p` from the frustum of [`similar`]: the largest signed distance
/// to its four wall planes. A lower bound of its distance to the frustum's boundary when it
/// is outside.
fn outside(p: [f64; 3]) -> f64 {
    // The wall through x = -5 at z = 0 and x = -10 at z = 10 has the outward normal
    // (-2, 0, -1) / sqrt(5) and passes through (-5, 0, 0); the others by symmetry.
    let k = 5.0_f64.sqrt();
    [(-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0)]
        .iter()
        .map(|&(a, b)| (2.0 * (a * p[0] + b * p[1]) - p[2] - 10.0) / k)
        .fold(f64::NEG_INFINITY, f64::max)
}

// The certificate's bound is above an exact sample: a rail bowed out from the frustum's
// corner line, with stations that are the skin's own rows, is never met, so the loop runs to
// the wire cap and refuses the loft (the pin's `RailPastStationCap`, PF1775; changed on
// purpose from a raise of the walls it runs by), the bound it reached at least the rail's
// distance from the frustum at every sampled parameter (a convex body's distance is at least
// that to each face's plane), and above the tolerance.
#[test]
fn the_bound_is_above_the_rails_distance_on_every_span() {
    let bowed = rail(vec![
        [-5.0, -5.0, 0.0],
        [-9.0, -9.0, 4.0],
        [-10.0, -10.0, 10.0],
    ]);
    let tol = 1e-3;
    let e = loft_guided(
        &similar(),
        &Loft::new(LoftRules::as_saved()),
        &Corners {
            rails: vec![bowed.clone()],
        },
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    );
    let Err(MakeError::Loft(LoftError::Refused(LoftRefusal::RailPastStationCap {
        asked,
        reached,
        wires,
        ..
    }))) = e
    else {
        panic!("not refused at the cap: {e:?}");
    };
    assert_eq!(asked, tol);
    assert_eq!(wires, MAX_WIRES);
    let worst = (0..=256)
        .map(|i| outside(bowed.point(f64::from(i) / 256.0, Approach::Above).unwrap()))
        .fold(0.0_f64, f64::max);
    assert!(worst > tol, "the bowed rail is off the frustum");
    assert!(
        reached >= worst,
        "bound {reached} below the rail's distance {worst}"
    );
}

#[test]
fn a_guided_tolerance_below_the_resolution_is_refused() {
    let line = rail(vec![[-5.0, -5.0, 0.0], [-10.0, -10.0, 10.0]]);
    let res = Document::default().resolution().zone().mm();
    let e = loft_guided(
        &similar(),
        &Loft::new(LoftRules::as_saved()),
        &Corners { rails: vec![line] },
        Accuracy::new(Length::from_mm(res / 2.0)).unwrap(),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(
            e,
            Err(MakeError::Loft(LoftError::Refused(
                LoftRefusal::Tolerance { .. }
            )))
        ),
        "{e:?}"
    );
}

/// Circles of radii 5 at z = 0 and 2 at z = 10, free ends: the frustum, of volume
/// `π h (R² + R r + r²) / 3` and area `π (R + r) √(h² + (R - r)²) + π (R² + r²)`.
#[test]
fn two_circles_loft_to_the_frustum() {
    let (big, small, h) = (5.0, 2.0, 10.0);
    let m = made(
        &[
            Section::new(level(0.0), circle(big)),
            Section::new(level(h), circle(small)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 1);
    assert_eq!(m.body.faces().len(), 3);
    let mass = measure(&m.body);
    let volume = PI * h * (big * big + big * small + small * small) / 3.0;
    assert_near(mass.volume, volume, 1e-9, "frustum volume");
    let slant = (h * h + (big - small) * (big - small)).sqrt();
    let area = PI * (big + small) * slant + PI * (big * big + small * small);
    assert_near(mass.area, area, 1e-9, "frustum area");
}

/// Two 40 x 20 rectangles 30 apart, each with a fifth vertex on a side the other does not
/// split (the first on its bottom side, the second on its top): the prism, of volume
/// 40 x 20 x 30, with every vertex of the first section joined straight up.
#[test]
fn a_point_only_one_section_has_splits_the_other_straight_across() {
    let pts = |extra: Point2, after: usize| {
        let mut q = vec![
            Point2::new(0.0, 0.0),
            Point2::new(40.0, 0.0),
            Point2::new(40.0, 20.0),
            Point2::new(0.0, 20.0),
        ];
        q.insert(after + 1, extra);
        (0..5)
            .map(|i| Segment::line(q[i], q[(i + 1) % 5]))
            .collect::<Vec<_>>()
    };
    let m = made(
        &[
            Section::new(level(0.0), pts(Point2::new(15.0, 0.0), 0)),
            Section::new(level(30.0), pts(Point2::new(25.0, 20.0), 2)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&m.body);
    let mass = measure(&m.body);
    assert_near(mass.volume, 40.0 * 20.0 * 30.0, 1e-9, "prism volume");
    assert_near(
        mass.area,
        2.0 * 40.0 * 20.0 + 2.0 * (40.0 + 20.0) * 30.0,
        1e-9,
        "prism area",
    );
}

/// Pin #23853 (`a_loft_whose_net_turns_back_across_uneven_sections_is_valid`): flanged
/// sections on the planes `x = X`, `2 W` wide and 4.8 high, a line along the bottom and up the
/// right, the parabola through `(0, 2.9)` over the top (the pin's quadratic Bézier of control
/// points `(W, 2.4), (0, 3.4), (-W, 2.4)`, here raised to a cubic, PF19-a3) and a line down the
/// left. The chord-length parameters follow the jump in width, so the net's control lines
/// along x turn back inside a face; SMLib's check refused that and the pin refines the net
/// across the sections. The net is not checked for turning back: the body is valid, and its
/// volume lies between the smallest and largest section's area (`9.6 W + 2 W / 3`, the
/// parabola's segment two thirds of its box) times the length.
#[test]
fn a_loft_whose_net_turns_back_across_uneven_sections_is_valid() {
    const X: [f64; 4] = [0.0, 6.182971801232, 9.715335, 12.617678882943];
    const W: [f64; 4] = [12.354, 16.0, 25.4, 25.4];
    let section = |x: f64, w: f64| {
        let frame = Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let p = Point2::new;
        let (a, b) = (p(w, 2.4), p(-w, 2.4));
        let segments = vec![
            Segment::line(p(-w, -2.4), p(w, -2.4)),
            Segment::line(p(w, -2.4), a),
            Segment::cubic(
                a,
                p(w / 3.0, 2.4 + 2.0 / 3.0),
                p(-w / 3.0, 2.4 + 2.0 / 3.0),
                b,
            ),
            Segment::line(b, p(-w, -2.4)),
        ];
        Section::new(frame, segments)
    };
    let sections: Vec<Section> = X.iter().zip(W).map(|(&x, w)| section(x, w)).collect();
    let m = made(&sections, &Loft::new(LoftRules::as_saved()));
    assert_valid(&m.body);
    let area = |w: f64| 9.6 * w + 2.0 * w / 3.0;
    let v = measure(&m.body).volume;
    let len = X[3];
    assert!(area(W[0]) * len < v && v < area(W[3]) * len, "{v}");
}

/// A box of half-width 2 and depth 1 under the parabola `y = 1 - x² / 4` (the cubic raised
/// from the quadratic Bézier `(2, 0), (0, 2), (-2, 0)`), scaled by `k` about the origin:
/// area `(4 + 8 / 3) k²`.
fn arched(k: f64) -> Vec<Segment> {
    let p = |x: f64, y: f64| Point2::new(k * x, k * y);
    vec![
        Segment::line(p(-2.0, -1.0), p(2.0, -1.0)),
        Segment::line(p(2.0, -1.0), p(2.0, 0.0)),
        Segment::cubic(
            p(2.0, 0.0),
            p(2.0 / 3.0, 4.0 / 3.0),
            p(-2.0 / 3.0, 4.0 / 3.0),
            p(-2.0, 0.0),
        ),
        Segment::line(p(-2.0, 0.0), p(-2.0, -1.0)),
    ]
}

const ARCHED: f64 = 4.0 + 8.0 / 3.0;

/// The arched box of [`arched`] with its arch replaced by `top(k)` (from `(2k, 0)` to
/// `(-2k, 0)`).
fn arched_by(k: f64, top: impl Fn(f64) -> Segment) -> Vec<Segment> {
    let mut s = arched(k);
    s[2] = top(k);
    s
}

/// The arch as the hyperbola arc of the rational quadratic `(2, 0), (0, 2), (-2, 0)` of
/// weight 2, scaled by `k`.
fn hyperbolic_arch(k: f64) -> Segment {
    let p = |x: f64, y: f64| Point2::new(k * x, k * y);
    Segment::rational(p(2.0, 0.0), p(0.0, 2.0), p(-2.0, 0.0), 2.0)
        .unwrap_or_else(|| panic!("a hyperbola"))
}

/// The arch as a polynomial Bézier of degree `n` (5 or 9), scaled by `k`: controls at even
/// steps across, heights a bump.
fn bezier_arch(n: usize) -> impl Fn(f64) -> Segment {
    move |k: f64| {
        let pts: Vec<Point2> = (0..=n)
            .map(|i| {
                let t = i as f64 / n as f64;
                let y = if i == 0 || i == n {
                    0.0
                } else {
                    1.0 + 0.5 * ((i % 3) as f64)
                };
                Point2::new(k * (2.0 - 4.0 * t), k * y)
            })
            .collect();
        Segment::bezier(&pts).unwrap_or_else(|| panic!("a Bezier of degree {n}"))
    }
}

/// The area a closed section bounds, by its points alone: the shoelace sum over `n` and `2n`
/// points a segment, extrapolated (Richardson, the error falls as `n⁻²`). Independent of the
/// loft's own forms.
fn bounded_area(segments: &[Segment]) -> f64 {
    let shoelace = |n: u32| {
        let mut sum = 0.0;
        for seg in segments {
            for i in 0..n {
                let (a, b) = (
                    seg.point_at(f64::from(i) / f64::from(n)),
                    seg.point_at(f64::from(i + 1) / f64::from(n)),
                );
                sum += a.x * b.y - a.y * b.x;
            }
        }
        0.5 * sum
    };
    let (coarse, fine) = (shoelace(4000), shoelace(8000));
    (4.0 * fine - coarse) / 3.0
}

/// The prism of a section 5 high, and the frustum to the section scaled by 2 at height 3
/// (`7 h A / 3`), of the arched boxes made by `top`; `A` is [`bounded_area`]'s.
fn prism_and_frustum(top: impl Fn(f64) -> Segment + Copy, what: &str) {
    let area = bounded_area(&arched_by(1.0, top));
    let prism = made(
        &[
            Section::new(level(0.0), arched_by(1.0, top)),
            Section::new(level(5.0), arched_by(1.0, top)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&prism.body);
    assert_near(measure(&prism.body).volume, 5.0 * area, 1e-9, what);
    let frustum = made(
        &[
            Section::new(level(0.0), arched_by(1.0, top)),
            Section::new(level(3.0), arched_by(2.0, top)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&frustum.body);
    assert_near(
        measure(&frustum.body).volume,
        7.0 * 3.0 * area / 3.0,
        1e-9,
        what,
    );
}

/// PF1263 (swap seg2): a section with a hyperbola's arc is lofted (it was refused by kind):
/// the arc is one conic span of weight `cosh h`, exact. The prism and the frustum have their
/// closed-form volumes.
#[test]
fn sections_with_a_hyperbola_loft_to_their_closed_form_volumes() {
    prism_and_frustum(hyperbolic_arch, "hyperbola");
}

/// Swap seg2: sections with Béziers of degree 5 and 9 are lofted, the whole loft of their
/// degree (lines and the other pieces raised): prisms and frustums of closed-form volume.
#[test]
fn sections_with_high_degree_beziers_loft_to_their_closed_form_volumes() {
    let five = bezier_arch(5);
    prism_and_frustum(&five, "degree 5");
    let nine = bezier_arch(9);
    prism_and_frustum(&nine, "degree 9");
}

/// Swap seg2: unlike sections pair across kinds: a degree-5 arch over a hyperbola's, and a
/// hyperbola's over the parabola's cubic, loft to valid solids between the prisms of their
/// smaller and larger sections.
#[test]
fn unlike_free_form_sections_loft_to_valid_solids() {
    let five = bezier_arch(5);
    let pairs: [(Vec<Segment>, Vec<Segment>); 2] = [
        (arched_by(1.0, &five), arched_by(1.0, hyperbolic_arch)),
        (arched_by(1.0, hyperbolic_arch), arched(1.0)),
    ];
    for (i, (a, b)) in pairs.into_iter().enumerate() {
        let (lo, hi) = {
            let (x, y) = (bounded_area(&a), bounded_area(&b));
            (x.min(y), x.max(y))
        };
        let m = made(
            &[Section::new(level(0.0), a), Section::new(level(4.0), b)],
            &Loft::new(LoftRules::as_saved()),
        );
        assert_valid(&m.body);
        let v = measure(&m.body).volume;
        assert!(4.0 * lo * 0.99 < v && v < 4.0 * hi * 1.01, "{i}: {v}");
    }
}

/// The arch as the held conic of the rational quadratic `(2, 0), (0, 2), (-2, 0)` of weight
/// `w` (any but 1, [`Segment::rational`]: an ellipse arc held as its rational form, or a
/// hyperbola arc), scaled by `k`.
fn held_arch(w: f64) -> impl Fn(f64) -> Segment + Copy {
    move |k: f64| {
        let p = |x: f64, y: f64| Point2::new(k * x, k * y);
        Segment::rational(p(2.0, 0.0), p(0.0, 2.0), p(-2.0, 0.0), w)
            .unwrap_or_else(|| panic!("a held conic of weight {w}"))
    }
}

/// PF1627: sections with a held conic are lofted on its rational form (they were refused by
/// kind below weight 1 and within 1e-6 above it): an ellipse arc held below 1, one 1e-7 below
/// (where `Segment::conic` keeps it held, uncertified), a hyperbola arc 1e-7 above (where
/// its centre would be about 1e7 chords away). Each prism and frustum has its closed-form
/// volume, and each pairs with the parabolas cubic and with a hyperbolas arc into a valid
/// solid between the prisms of its sections.
#[test]
fn sections_with_a_held_conic_loft_to_their_closed_form_volumes() {
    for w in [0.6, 1.0 - 1e-7, 1.0 + 1e-7] {
        let what = format!("held conic of weight {w}");
        prism_and_frustum(held_arch(w), &what);
        for (i, other) in [arched(1.0), arched_by(1.0, hyperbolic_arch)]
            .into_iter()
            .enumerate()
        {
            let a = arched_by(1.0, held_arch(w));
            let (x, y) = (bounded_area(&a), bounded_area(&other));
            let m = made(
                &[Section::new(level(0.0), a), Section::new(level(4.0), other)],
                &Loft::new(LoftRules::as_saved()),
            );
            assert_valid(&m.body);
            let v = measure(&m.body).volume;
            assert!(
                4.0 * x.min(y) * 0.99 < v && v < 4.0 * x.max(y) * 1.01,
                "{what} {i}: {v}"
            );
        }
    }
}

/// PF19-a3: sections with a cubic are lofted. Two equal arched sections 5 apart make the
/// prism of volume `area × 5`; the section scaled by 2 at the top makes the frustum of
/// `7 h A / 3` (the area grows as `(1 + t)²` up the height). With the top's arch cut into two
/// cubics at its middle (de Casteljau), the base's arch is cut where the top's is, by its
/// share of the length, so the volume is the same.
#[test]
fn sections_with_a_cubic_loft_to_their_closed_form_volumes() {
    let prism = made(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(5.0), arched(1.0)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&prism.body);
    assert_near(measure(&prism.body).volume, 5.0 * ARCHED, 1e-9, "prism");

    let frustum = made(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(3.0), arched(2.0)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&frustum.body);
    let want = 7.0 * 3.0 * ARCHED / 3.0;
    assert_near(measure(&frustum.body).volume, want, 1e-9, "frustum");

    // The top's arch in two halves: (4, 0), (4/3, 8/3), (-4/3, 8/3), (-4, 0) cut at 1/2.
    let p = Point2::new;
    let mut top = arched(2.0);
    top.splice(
        2..3,
        [
            Segment::cubic(
                p(4.0, 0.0),
                p(8.0 / 3.0, 4.0 / 3.0),
                p(4.0 / 3.0, 2.0),
                p(0.0, 2.0),
            ),
            Segment::cubic(
                p(0.0, 2.0),
                p(-4.0 / 3.0, 2.0),
                p(-8.0 / 3.0, 4.0 / 3.0),
                p(-4.0, 0.0),
            ),
        ],
    );
    let cut = made(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(3.0), top),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&cut.body);
    assert_near(measure(&cut.body).volume, want, 1e-9, "cut frustum");
}

/// The ellipse of half axes `3 k` and `2 k` about the origin, its major axis turned by 0.3,
/// as two elliptical halves: area `6π k²`.
fn ellipse(k: f64) -> Vec<Segment> {
    let (s, c) = scx_num::fmath::sin_cos(0.3);
    let major = scx_num::vector2d::Vec2::new(3.0 * k * c, 3.0 * k * s);
    let o = Point2::new(0.0, 0.0);
    let (a, b) = (o + major, o - major);
    vec![
        Segment::ellipse(o, major, 2.0 / 3.0, [a, b], Sense::Forward),
        Segment::ellipse(o, major, 2.0 / 3.0, [b, a], Sense::Forward),
    ]
}

/// PF19-a3: elliptical sections are lofted. The ellipse to itself scaled by 2, 4 above: the
/// elliptic frustum of `7 h A / 3`.
#[test]
fn elliptical_sections_loft_to_their_closed_form_volumes() {
    let frustum = made(
        &[
            Section::new(level(0.0), ellipse(1.0)),
            Section::new(level(4.0), ellipse(2.0)),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert_valid(&frustum.body);
    assert_near(
        measure(&frustum.body).volume,
        7.0 * 4.0 * 6.0 * PI / 3.0,
        1e-9,
        "elliptic frustum",
    );
}

/// A hull loft takes lines and circular arcs only: a section with a cubic or an elliptical
/// arc is refused by name, naming the segment.
#[test]
fn a_hull_loft_refuses_a_free_form_segment() {
    let e = scx_make::loft::loft_hull(
        &[
            Section::new(level(0.0), arched(1.0)),
            Section::new(level(3.0), arched(1.0)),
        ],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::FreeForm {
            section: 0,
            segment: 2
        }))
    );
    assert_eq!(e.name(), "loft_hull_free_form");
}

// A plane through a loft's NURBS wall cuts it along its section (the pin's
// `create_planar_section_curves`, which takes NURBS faces too). A ruled loft of two circles
// is the stack of circles between them, so each cut is a circle: centre x 0.1 z, radius
// 5 - 0.2 z.
#[test]
fn a_plane_through_a_lofts_nurbs_wall_cuts_its_circle() {
    let shifted = vec![Segment::circle(Point2::new(1.0, 0.0), 3.0, Sense::Forward)];
    let m = made(
        &[
            Section::new(level(0.0), circle(5.0)),
            Section::new(level(10.0), shifted),
        ],
        &Loft::new(LoftRules::as_saved()),
    );
    assert!(matches!(
        m.body.faces().next().unwrap().surface(),
        Surface::Nurbs(_)
    ));
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    for z in [2.5, 5.0, 7.5] {
        let plane = Surface::Plane(scx_surface::Plane::new(level(z)));
        let cut = scx_boolean::section(&m.body, &plane, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_valid(&cut.body);
        assert_eq!(cut.body.faces().len(), 1);
        let (c, r) = (0.1 * z, 5.0 - 0.2 * z);
        for e in cut.body.edges() {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed edge");
            };
            for k in 0..=16 {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 16.0);
                let off = ((q.x - c) * (q.x - c) + q.y * q.y).sqrt() - r;
                assert!(off.abs() <= zone && (q.z - z).abs() <= zone, "{z}: {q:?}");
            }
        }
    }
}

/// The pin's `a_loft_from_a_circle_through_upright_ellipses_and_a_flat_slot_is_valid`
/// (#24630, solidcore#3457): sections on the planes x = 0, 100, 200 and 300, each in the
/// sketch frame (y, z): a circle of radius 40, an upright ellipse (half axes 25 across, 80
/// up), a flat slot (arc centres at y = -50 and 50, width 70) and a small upright ellipse (10
/// across, 30 up), each ellipse as four conic quarters. The pin's net turned back on itself
/// along the sections and SMLib refused it (`Bad NonMonotonic CPts`); here, as in the pin, the
/// net is refined across the sections. The sections' segments are each drawn on their own (no
/// joins given, so all `false`, PF5353): the slot's arcs and lines meet tangent and the
/// ellipses' quarters too, so the joints are made tangent across the sections and the skin does
/// not crease there: a valid closed solid of 6 faces, 12 edges and 8 vertices, as the pin's app
/// builds it (`loft_with_rails_joined`, joins all `false`, 8bab5bcad1), its volume between the
/// frusta of the sections' areas' bounds (2,122,842.24; the pin's app's 2,114,158.19 differs by
/// 0.4%, a gap of the runs' route of its own). The pin's piece-by-piece loft (no joins) creases
/// there and cuts the walls over the slot's half circles at their middles: 8 faces, 18 edges,
/// 12 vertices, 2,119,419.21.
/// #24630's sections: a circle, upright ellipses, a flat slot and a small ellipse.
fn circle_ellipses_slot() -> [Section; 4] {
    let v = Point2::new;
    let plane = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let ellipse = |up: f64, across: f64| {
        let q = [v(0.0, up), v(-across, 0.0), v(0.0, -up), v(across, 0.0)];
        (0..4)
            .map(|i| {
                let (a, b) = (q[i], q[(i + 1) % 4]);
                Segment::conic(
                    a,
                    v(a.x + b.x, a.y + b.y),
                    b,
                    core::f64::consts::FRAC_1_SQRT_2,
                )
                .unwrap()
            })
            .collect::<Vec<_>>()
    };
    let slot = vec![
        Segment::line(v(-50.0, -35.0), v(50.0, -35.0)),
        Segment::arc(v(50.0, 0.0), v(50.0, -35.0), v(50.0, 35.0), Sense::Forward),
        Segment::line(v(50.0, 35.0), v(-50.0, 35.0)),
        Segment::arc(
            v(-50.0, 0.0),
            v(-50.0, 35.0),
            v(-50.0, -35.0),
            Sense::Forward,
        ),
    ];
    [
        Section::new(plane(0.0), circle(40.0)),
        Section::new(plane(100.0), ellipse(80.0, 25.0)),
        Section::new(plane(200.0), slot),
        Section::new(plane(300.0), ellipse(30.0, 10.0)),
    ]
}

/// A valid closed solid whose volume lies between the frusta of
/// [`circle_ellipses_slot`]'s areas' bounds.
fn assert_circle_ellipses_slot_body(body: &Brep) {
    assert_valid(body);
    let d = Document::default();
    let report =
        scx_check::check(body, &mut PlainCx::new().cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
    let got = measure(body).volume;
    // each section's area: pi 40^2, pi 25 80, 100 70 + pi 35^2, pi 10 30; the skin lies
    // between the least and the greatest over the 300 long span
    let areas = [PI * 1600.0, PI * 2000.0, 7000.0 + PI * 1225.0, PI * 300.0];
    let (lo, hi) = areas
        .iter()
        .fold((f64::MAX, 0.0_f64), |(l, h), &a| (l.min(a), h.max(a)));
    assert!(got > 300.0 * lo && got < 300.0 * hi, "volume {got}");
}

#[test]
fn a_loft_from_a_circle_through_upright_ellipses_and_a_flat_slot_is_valid() {
    let m = made(&circle_ellipses_slot(), &Loft::new(LoftRules::as_saved()));
    assert_circle_ellipses_slot_body(&m.body);
    assert_eq!(
        [
            m.body.faces().len(),
            m.body.edges().len(),
            m.body.vertices().len()
        ],
        [6, 12, 8]
    );
    assert_eq!(m.faces.walls.len(), 4);
    assert!(m.faces.sources.iter().all(|s| s.len() == 4));
}

/// #24630 by solidcore's piece-by-piece skin ([`loft_piecewise`], the pin's
/// `smlib_sweeps::loft`): each piece skinned at its own parameter, so the skin creases where
/// the slot's conic joints meet the ellipses' smooth quarters and the walls over the slot's
/// half circles are cut at their middles: the pin's 8 faces, 18 edges and 12 vertices.
#[test]
fn a_piecewise_loft_from_a_circle_through_upright_ellipses_and_a_flat_slot_creases() {
    let m = loft_piecewise(
        &circle_ellipses_slot(),
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_circle_ellipses_slot_body(&m.body);
    assert_eq!(
        [
            m.body.faces().len(),
            m.body.edges().len(),
            m.body.vertices().len()
        ],
        [8, 18, 12]
    );
    assert_eq!(m.faces.walls.len(), 6);
    assert!(m.faces.sources.iter().all(|s| s.len() == 6));
}

// ops `tests/sweep.rs::a_loft_square_end_of_order_two_or_three_keeps_the_straight_loft`
// (#27501): where the straight way from each point to the next section is square to the planes,
// it leaves at that way's speed with no bend and no change of bend, so it meets every
// condition, and each column's interpolant is unique in its spline space, which holds the
// straight line. Two stacked squares make the box and three stacked circles the cylinder at
// every order.
#[test]
fn a_square_end_of_order_two_or_three_keeps_the_straight_loft() {
    let order = |weight: f64, order: usize| LoftEnd::Square { weight, order };
    let squares = [
        Section::new(level(0.0), square(5.0, 5.0, 5.0)),
        Section::new(level(7.0), square(5.0, 5.0, 5.0)),
    ];
    let rings: Vec<Section> = [0.0, 5.0, 12.0]
        .iter()
        .map(|&z| Section::new(level(z), circle(5.0)))
        .collect();
    for ends in [
        [order(1.0, 2), order(1.0, 2)],
        [order(1.0, 3), order(1.0, 3)],
        [order(1.0, 2), LoftEnd::Free],
        [order(1.0, 1), order(1.0, 3)],
        [LoftEnd::Free, order(1.0, 3)],
    ] {
        let how = Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]);
        let m = made(&squares, &how);
        assert_valid(&m.body);
        assert_eq!(m.body.faces().len(), 6, "{ends:?}");
        assert_near(measure(&m.body).volume, 700.0, 1e-9, "box");
        let m = made(&rings, &how);
        assert_valid(&m.body);
        assert_near(measure(&m.body).volume, 25.0 * PI * 12.0, 1e-9, "cylinder");
    }
}

/// A coordinate of a corner's path from `a` to `b` through two sections with both ends square
/// of order 2 and end derivatives `d0`, `d1`: the clamped cubic on the knots `0 0 0 0 1/3 2/3 1 1 1
/// 1` (the parameters `0 0 0 1 1 1` averaged three at a time), its control points from the end
/// conditions by hand. At the start `C'(0) = 9 (c1 - c0) = d0` and `C''(0) = 18 (3 (c2 - c1) / 2 -
/// 3 (c1 - c0)) = 0`, so `c1 = a + d0 / 9`, `c2 = a + d0 / 3`; the end alike.
fn order_two_path(a: f64, b: f64, d0: f64, d1: f64) -> NurbsCurve<1> {
    let t = 1.0 / 3.0;
    let knots =
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, t, 2.0 * t, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [a],
        [a + d0 / 9.0],
        [a + d0 / 3.0],
        [b - d1 / 3.0],
        [b - d1 / 9.0],
        [b],
    ];
    NurbsCurve::new(knots, points, None).unwrap()
}

// ops `tests/sweep.rs::a_loft_square_end_of_order_two_or_three_keeps_the_straight_loft`, its
// flare (#27501): between a small and a large square the walls leave and arrive square at every
// order, each order a valid solid of its own volume. Order 2 at both ends is checked against its
// closed form: the cross-section at `s` is the square of half-side `h(s)` at `z(s)`, each a
// coordinate of the corner's path ([`order_two_path`]), so `V = int 4 h^2 z' ds`, a polynomial
// of degree 8 on each third, taken exactly by Gauss-Legendre.
#[test]
fn a_flare_with_square_ends_of_each_order_has_its_own_volume() {
    let sections = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(12.0), square(10.0, 0.0, 0.0)),
    ];
    let order = |o: usize| LoftEnd::Square {
        weight: 1.0,
        order: o,
    };
    let volumes: Vec<f64> = (1..=3)
        .map(|o| {
            let m = made(
                &sections,
                &Loft::new(LoftRules::as_saved()).with_ends(order(o), order(o)),
            );
            assert_valid(&m.body);
            measure(&m.body).volume
        })
        .collect();
    assert!(
        volumes.windows(2).all(|w| (w[0] - w[1]).abs() > 1e-6),
        "{volumes:?}"
    );
    assert_near(
        volumes[0],
        scaled_volume([square_end(1.0); 2]),
        1e-8,
        "order 1",
    );
    let c = 194.0_f64.sqrt();
    let h = order_two_path(5.0, 10.0, 0.0, 0.0);
    let z = order_two_path(0.0, 12.0, c, c);
    let third = 1.0 / 3.0;
    let want: f64 = (0..3)
        .map(|k| {
            let lo = f64::from(k) * third;
            third
                * gauss(|s| {
                    let x = lo + s * third;
                    let hv = h.point(x, Approach::Above).unwrap()[0];
                    let [_, dz] = z.derivs::<2>(x, Approach::Above).unwrap();
                    4.0 * hv * hv * dz[0]
                })
        })
        .sum();
    assert_near(volumes[1], want, 1e-8, "order 2");
    // Order 3 against the pin's answer (ba1011fe0d, `loft_with_ends` with these ends, its
    // volume at 1e-12): 2917.989047520021. The pin's order 2 is 2900.041201514698, the closed
    // form above.
    assert_near(volumes[2], 2_917.989_047_520_021, 1e-9, "order 3");
}

// Drafted ends (#27691) on two lofts: the flare above drafted 5 degrees out at the start and 3
// in at the end, each order a valid solid, against the pin's volumes (ba1011fe0d,
// `loft_with_ends` with these ends, volume at 1e-12; its squares' corners all lie one chord
// apart, so the section's one length is the pin's); and a circle of radius 10 to one of radius 5
// two aside and 20 up, drafted 5 in at the start and 8 out at the end. The pin counts a closed
// section's seam point twice in the section's one length, so its cone volumes move with the seam
// (3785.1457, 3785.4062, 3785.6603 for order 1 with the seams a quarter turn apart); with each
// point once, the volume is the same whichever quarter the seams start at, and is pinned here
// (scx's, measured at 1e-12).
#[test]
fn drafted_ends_have_the_pin_s_volumes() {
    let drafted = |a: f64, o: usize| LoftEnd::Drafted {
        angle: a.to_radians(),
        weight: 1.0,
        order: o,
    };
    let flare = [
        Section::new(level(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level(12.0), square(10.0, 0.0, 0.0)),
    ];
    for (o, pin) in [
        (1, 2_872.230_738_474_745),
        (2, 2_914.363_905_331_809),
        (3, 2_930.138_841_793_579),
    ] {
        let m = made(
            &flare,
            &Loft::new(LoftRules::as_saved()).with_ends(drafted(5.0, o), drafted(-3.0, o)),
        );
        assert_valid(&m.body);
        assert_near(
            measure(&m.body).volume,
            pin,
            1e-9,
            &format!("flare order {o}"),
        );
    }
    let off = Frame::new(
        Point3::new(2.0, 0.0, 20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // each circle seamed `k` quarter turns round from its frame's x axis
    let seamed = |r: f64, k: u32| {
        let (s, c) = scx_num::fmath::sin_cos(f64::from(k) * PI / 2.0);
        vec![
            Segment::circle_seamed_at(
                Point2::new(0.0, 0.0),
                r,
                Point2::new(r * c, r * s),
                Sense::Forward,
            )
            .unwrap(),
        ]
    };
    for (o0, o1, want) in [
        (1, 1, 3_785.562_477_311_293),
        (2, 3, 3_698.188_909_638_528),
        (3, 2, 3_971.884_307_749_394),
    ] {
        for k in 0..4 {
            let cone = [
                Section::new(level(0.0), seamed(10.0, k)),
                Section::new(off, seamed(5.0, k)),
            ];
            let m = made(
                &cone,
                &Loft::new(LoftRules::as_saved()).with_ends(drafted(-5.0, o0), drafted(8.0, o1)),
            );
            assert_valid(&m.body);
            assert_near(
                measure(&m.body).volume,
                want,
                1e-9,
                &format!("cone {o0}{o1}, seams {k} quarters round"),
            );
        }
    }
}
