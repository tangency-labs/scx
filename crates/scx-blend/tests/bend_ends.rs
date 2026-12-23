// Written for solidcorex. Apache-2.0.
//! A rim asked alone where it runs on tangentially into an edge that turns into its top (row
//! `PF936`): the blend runs on past the vertex, its top rail until the turning edge meets it and
//! its wall rail onto the round side, which ends it.
//!
//! A bar 10 high and 20 wide whose left end is the half round of radius `R = 10` about
//! `(-25, 0)`, alone or joined with a post of the same radius at `(25, 0)`: the slot of the
//! pin's #24691. Past `x = -25` the rim's blend is cut off by the cylinder: at `y` the part
//! reaches `sqrt(R² - y²)` further, so what comes off is the section along the rim and
//! `∫ depth(y) sqrt(R² - y²) dy` over the section's width past it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, Imprint, boolean_with, imprint};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Owed, Recorded};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Map};

const R: f64 = 10.0;

const KINDS: [Section; 2] = [Section::Chord, Section::Circle];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` in a context of its own.
fn within<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn extrude(segs: Vec<Segment>, height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(height));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    within(|cx| boolean_with(a, b, op, scx_brep::op::MergeFaces::AcrossOperandEdges, cx))
        .unwrap()
        .body
}

/// The bar from `x = -25` to `x = -25 + length`, its left end the half round.
fn bar(length: f64) -> Brep {
    let q = Point2::new;
    let x = length - 25.0;
    extrude(
        vec![
            Segment::line(q(-25.0, -R), q(x, -R)),
            Segment::line(q(x, -R), q(x, R)),
            Segment::line(q(x, R), q(-25.0, R)),
            Segment::arc(q(-25.0, 0.0), q(-25.0, R), q(-25.0, -R), Sense::Forward),
        ],
        R,
    )
}

/// The slot: the bar joined with a post whose own seam is at `seam` from its axis.
fn slot(seam: Point2) -> Brep {
    let c = Point2::new(25.0, 0.0);
    let (a, b) = (c + seam.to_vec(), c - seam.to_vec());
    let post = extrude(
        vec![
            Segment::arc(c, a, b, Sense::Forward),
            Segment::arc(c, b, a, Sense::Forward),
        ],
        2.0 * R,
    );
    joined(&bar(50.0), &post, BooleanOp::Union)
}

/// The slot with the post's wall in two faces, cut where the bar's sides meet it.
fn halves() -> Brep {
    let q = Point2::new;
    let c = [q(25.0, -15.0), q(60.0, -15.0), q(60.0, 15.0), q(25.0, 15.0)];
    let outline = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let half = extrude(outline.collect(), 25.0);
    within(|cx| imprint(&slot(q(0.0, R)), &half, Imprint::Edges, cx))
        .unwrap()
        .body
}

fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let off = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let e = body.edges().find(|e| off(*e) < 1e-6);
    e.unwrap_or_else(|| panic!("no edge at {at:?}")).id()
}

fn blend(body: &Brep, at: Point3, section: Section, d: f64) -> Result<Blended, InsertError> {
    blend_all(body, &[at], section, d)
}

/// The edges at `at` blended in one ask, in that order.
fn blend_all(body: &Brep, at: &[Point3], section: Section, d: f64) -> Result<Blended, InsertError> {
    let size = match section {
        Section::Circle => Size::Radius(mm(d)),
        _ => Size::Chamfer(Chamfer::Equal(mm(d))),
    };
    let ask = BlendAsk {
        edges: at.iter().map(|&p| edge_at(body, p)).collect(),
        size,
        section,
    };
    within(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
}

fn mass(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    volume(b, rel, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// `f` integrated over `[a, b]` by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + h * f64::from(i)))
        .sum();
    h / 3.0 * (f(a) + inner + f(b))
}

/// The area of the section off a square rim.
fn area(section: Section, d: f64) -> f64 {
    match section {
        Section::Circle => (1.0 - FRAC_PI_4) * d * d,
        _ => 0.5 * d * d,
    }
}

/// What comes off past the vertex where the end's arc through it is centred `c` inside it: at
/// `y` the part reaches `sqrt(R² + c² - y²) - c` further, and `y = R sin t`.
fn past(section: Section, d: f64, c: f64) -> f64 {
    let depth = |y: f64| {
        let into = y - (R - d);
        match section {
            Section::Circle => d - (d * d - into * into).max(0.0).sqrt(),
            _ => into,
        }
    };
    simpson(
        |t| {
            let (y, dy) = (R * fmath::sin(t), R * fmath::cos(t));
            depth(y) * ((dy * dy + c * c).sqrt() - c) * dy
        },
        fmath::asin((R - d) / R),
        FRAC_PI_2,
    )
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// The edges recorded as lying on both their faces' surfaces, with nothing claimed of where the
/// surfaces cross (`Claim::CurveOnSurfaces`): the ribs marched from a tangent end.
fn on_surfaces(b: &Brep) -> usize {
    b.edges()
        .filter(|e| {
            matches!(
                e.accuracy(),
                Some(Recorded {
                    basis: Basis::Certified(Cert {
                        claim: Claim::CurveOnSurfaces,
                        ..
                    }),
                    ..
                })
            )
        })
        .count()
}

/// The blend of the edge at `at` takes off `off` of `body`: a solid under the contract, of the
/// expected counts, nothing Sampled, its end ribs from a tangent end marched only where `marched`
/// says so (a round of 0.1's), each certified on both its surfaces.
fn judge(
    name: &str,
    body: &Brep,
    at: (Point3, Section, f64),
    expected: (usize, usize, usize),
    off: f64,
    marched: usize,
) {
    judge_with(name, (body, mass(body)), at, expected, off, marched);
}

/// [`judge`] of a body whose volume `v` the caller has read once for many blends of it.
fn judge_with(
    name: &str,
    (body, v): (&Brep, f64),
    (at, section, d): (Point3, Section, f64),
    expected: (usize, usize, usize),
    off: f64,
    marched: usize,
) {
    let out = blend(body, at, section, d).unwrap().done.body;
    let name = format!("{name} {section:?} {d}");
    judge_out_with(&name, v, &out, expected, off, marched);
}

/// [`judge`] of a body already blended.
fn judge_out(
    name: &str,
    body: &Brep,
    out: &Brep,
    expected: (usize, usize, usize),
    off: f64,
    marched: usize,
) {
    judge_out_with(name, mass(body), out, expected, off, marched);
}

/// [`judge_out`] with the body's volume `v` read by the caller.
fn judge_out_with(
    name: &str,
    v: f64,
    out: &Brep,
    expected: (usize, usize, usize),
    off: f64,
    marched: usize,
) {
    within(|cx| {
        let report = scx_check::check(out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        scx_check::contract(out, cx, Contacts::Refused).unwrap();
    });
    // Nothing Sampled but the boolean's splice chain, which owes ScxRetry where a merged
    // face is written after its first walk (PF1251, RD49).
    let owed: Vec<_> = sampled_warnings(out)
        .into_iter()
        .filter(|w| {
            !matches!(
                w.kind,
                WarningKind::Sampled {
                    owed: Owed::ScxRetry
                }
            )
        })
        .collect();
    assert!(owed.is_empty(), "{name}: {owed:?}");
    assert_eq!(on_surfaces(out), marched, "{name}");
    assert_eq!(counts(out), expected, "{name}");
    let got = mass(out);
    assert!(
        (v - got - off).abs() < 1e-10 * v,
        "{name}: {got}, {v} - {off}"
    );
}

const RIMS: [Point3; 2] = [Point3::new(0.0, R, R), Point3::new(0.0, -R, R)];

/// The sizes, and how many of a round's end ribs on a tangent side are marched there, their
/// edges certified on both surfaces: only those of 0.1.
const SIZES: [(f64, usize); 4] = [(0.1, 1), (0.5, 0), (1.0, 0), (3.0, 0)];

fn ribs(section: Section, marched: usize) -> usize {
    if section == Section::Circle {
        marched
    } else {
        0
    }
}

/// The bar's rims, each alone. The pin builds them with these counts and volumes.
#[test]
fn a_rim_runs_on_past_a_tangent_side_and_out_at_the_round_end() {
    let body = bar(50.0);
    for at in RIMS {
        for (d, marched) in SIZES {
            for k in KINDS {
                let off = 50.0 * area(k, d) + past(k, d, 0.0);
                judge("bar", &body, (at, k, d), (7, 15, 10), off, ribs(k, marched));
            }
        }
    }
}

/// The slot's rims, each alone: the post cuts off as much at the one end as runs on at the
/// other, so the section over 50 comes off. The post's seam away from the rim's cusp stays;
/// at the cusp it is turned away (`seam_pieces`) to where nothing else ends, so it has a
/// vertex of its own on the foot that the pin, leaving it at the cusp, does not. The pin refuses
/// the rim at `y = -R` with the seam there (`bug:rim-refused-where-seam-is-at-its-cusp`).
#[test]
fn a_slots_rim_runs_out_wherever_the_posts_seam_is() {
    let q = Point2::new;
    for (name, body, seam) in [
        ("far", slot(q(R, 0.0)), None),
        ("-y", slot(q(0.0, -R)), Some(-R)),
        ("+y", slot(q(0.0, R)), Some(R)),
    ] {
        for at in RIMS {
            let expected = match seam {
                Some(y) if y * at.y < 0.0 => (8, 17, 11),
                _ => (8, 18, 12),
            };
            for (d, marched) in SIZES {
                for k in KINDS {
                    let (off, marched) = (50.0 * area(k, d), 2 * ribs(k, marched));
                    judge(name, &body, (at, k, d), expected, off, marched);
                }
            }
        }
    }
}

/// The same with the post's wall in two faces that meet at the cusps.
#[test]
fn a_slots_rim_runs_out_with_the_post_in_two_halves() {
    let body = halves();
    assert_eq!(counts(&body), (9, 17, 10));
    for at in RIMS {
        for (d, marched) in SIZES {
            for k in KINDS {
                let (off, marched) = (50.0 * area(k, d), 2 * ribs(k, marched));
                judge("halves", &body, (at, k, d), (10, 20, 12), off, marched);
            }
        }
    }
}

/// A blend runs on past the vertex as far as its rail needs to reach the round end's rim, on an
/// edge of any length: a size of 1 meets the rim `sqrt(19) = 4.3589` past the vertex, longer
/// than the edges of 4.35 down to 1, and each round and chamfer builds the closed form. The pin
/// builds down to 4.5 and refuses 4.3: it runs a rail on at most its spine curve's own length
/// (an extension by the curve's domain), here the edge's; scx by its support face's length
/// along it as well (row PF1957, `runout::support_reach`), the top face's, which the half round
/// makes 10 longer than the edge.
#[test]
fn a_rim_runs_on_past_its_own_length_to_the_rim() {
    for k in KINDS {
        for length in [20.0, 8.6, 5.0, 4.37, 4.35, 3.0, 1.0] {
            let at = Point3::new(0.5 * length - 25.0, R, R);
            let off = length * area(k, 1.0) + past(k, 1.0, 0.0);
            let body = bar(length);
            judge("short", &body, (at, k, 1.0), (7, 15, 10), off, 0);
        }
    }
}

/// Not tangent: the end's arc is of a larger circle about `(2, 0)`, so the rim turns a little
/// at `x = 0`. The rails cross onto the round side plainly and the blend ends there, as it did.
#[test]
fn a_rim_that_turns_at_the_vertex_ends_as_it_did() {
    let q = Point2::new;
    let body = extrude(
        vec![
            Segment::line(q(0.0, -R), q(25.0, -R)),
            Segment::line(q(25.0, -R), q(25.0, R)),
            Segment::line(q(25.0, R), q(0.0, R)),
            Segment::arc(q(2.0, 0.0), q(0.0, R), q(0.0, -R), Sense::Forward),
        ],
        R,
    );
    for k in KINDS {
        let off = 25.0 * area(k, 1.0) + past(k, 1.0, 2.0);
        let at = Point3::new(12.5, R, R);
        judge("turned", &body, (at, k, 1.0), (7, 15, 10), off, 0);
    }
}

/// Not of the rim's convexity: a square bar's rim runs on into the foot of a post, which is
/// concave. The post covers the end of the blend, as it did.
#[test]
fn a_rim_that_runs_on_into_a_concave_edge_ends_as_it_did() {
    let q = Point2::new;
    let c = q(25.0, 0.0);
    let square = [q(-25.0, -R), q(25.0, -R), q(25.0, R), q(-25.0, R)];
    let outline = (0..4).map(|i| Segment::line(square[i], square[(i + 1) % 4]));
    let post = vec![
        Segment::arc(c, q(35.0, 0.0), q(15.0, 0.0), Sense::Forward),
        Segment::arc(c, q(15.0, 0.0), q(35.0, 0.0), Sense::Forward),
    ];
    let body = joined(
        &extrude(outline.collect(), R),
        &extrude(post, 2.0 * R),
        BooleanOp::Union,
    );
    for k in KINDS {
        let off = 50.0 * area(k, 1.0) - past(k, 1.0, 0.0);
        judge("post", &body, (RIMS[0], k, 1.0), (8, 18, 12), off, 0);
    }
}

/// No face shared: past the vertex the bar's top bends down, tangent there, by an arc of 30 (a
/// fitted edge past the vertex) or 10 (an ellipse), so the rim and the edge that continues it
/// have neither top nor side in common. Both side edges at the vertex are smooth, so the blend
/// is not capped there: it runs on and is cut by the round end and the bent top, as the pin's
/// End on both end faces (row `PF982`; main capped it, taking off only its section over the
/// edge). What comes off is that section over the rim's 50 and the piece run on past the vertex
/// ([`run_on`]); the pin's volumes agree.
#[test]
fn a_rim_that_runs_on_between_other_faces_is_cut_past_the_vertex() {
    for (bend, body_counts, expected, pins) in [
        (
            30.0,
            (7, 13, 8),
            (8, 17, 11),
            [6.432_000_183, 26.026_261_426, 240.786_172_704],
        ),
        (
            R,
            (8, 15, 9),
            (9, 19, 12),
            [6.398_671_205, 25.838_740_691, 237.931_822_005],
        ),
    ] {
        let part = bent(&bar(50.0), bend);
        assert_eq!(counts(&part), body_counts);
        for k in KINDS {
            let pins = match k {
                Section::Circle if bend == R => [2.729_083_882, 10.993_086_385, 100.645_826_761],
                Section::Circle => [2.740_461_062, 11.057_280_865, 101.635_669_553],
                _ => pins,
            };
            for (d, pin) in [0.5, 1.0, 3.0].into_iter().zip(pins) {
                let off = 50.0 * area(k, d) + run_on(k, d, bend);
                assert!(
                    (off - pin).abs() < 1e-5 * pin,
                    "{bend} {k:?} {d}: {off}, {pin}"
                );
                for m in places() {
                    let body = rel::moved(&part, &m).unwrap();
                    let name = format!("bar {bend} {}", m.name);
                    let at = m.point(RIMS[0]);
                    judge_pin(&name, &body, (at, k, d), expected, pin);
                }
            }
        }
    }
}

/// `plan` (10 high) with its top bent down past `x = -25` by an arc of radius `bend`, tangent
/// there.
fn bent(plan: &Brep, bend: f64) -> Brep {
    let q = Point2::new;
    let m = q(-25.0, R);
    let low = R - bend;
    let foot = q(-25.0 - (bend * bend - low * low).sqrt(), 0.0);
    let front = vec![
        Segment::line(foot, q(25.0, 0.0)),
        Segment::line(q(25.0, 0.0), q(25.0, R)),
        Segment::line(q(25.0, R), m),
        Segment::arc(q(-25.0, low), m, foot, Sense::Forward),
    ];
    let doc = Document::default();
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let frame = Frame::new(Point3::new(0.0, 50.0, 0.0), -y, x).unwrap();
    let region = Region::new(front, vec![], doc.resolution()).unwrap();
    let front = made::extrude(&region, &frame, Span::new(mm(0.0), mm(100.0)), &doc).unwrap();
    joined(plan, &front.body, BooleanOp::Intersect)
}

/// What a blend of `section` and size `d` on the rim `y = z = R` takes off past `x = -25`, where
/// the side turns into the round of radius `R` about `(-25, 0)` and the top bends down by an arc
/// of `bend`: the blend run on, cut by both. In columns: over the plan point `(x, y)` inside the
/// part, `s = R - y` into it from the side's plane, the blend stands `depth(s)` under the top's
/// plane and the part reaches `top(x)`, so the column is the part above the blend. Simpson's
/// rule in `x` and in `y = side(x) - w t^2` (which smooths the column's root at the side). The
/// rule's error is under 1e-7 here; a column's kink where the blend leaves the bent top keeps it
/// from doing better.
fn run_on(section: Section, d: f64, bend: f64) -> f64 {
    let depth = |s: f64| match section {
        Section::Circle => d - (d * d - (d - s) * (d - s)).max(0.0).sqrt(),
        _ => d - s,
    };
    let top = |x: f64| R - bend + (bend * bend - (x + 25.0) * (x + 25.0)).max(0.0).sqrt();
    let side = |x: f64| (R * R - (x + 25.0) * (x + 25.0)).max(0.0).sqrt();
    let column = |x: f64| {
        let w = side(x) - (R - d);
        if w <= 0.0 {
            return 0.0;
        }
        simpson(
            |t| {
                let y = side(x) - w * t * t;
                (top(x) - R + depth(R - y)).max(0.0) * 2.0 * w * t
            },
            0.0,
            1.0,
        )
    };
    let reach = (R * R - (R - d) * (R - d)).sqrt();
    simpson(column, -25.0 - reach, -25.0)
}

/// [`judge_out`]'s checks of the blend of `at`, against the pin's `pin` taken off, to 1e-9 of
/// the part's volume: where the round's two tangent end ribs are sampled (the part moved off the
/// axes) it is off by up to 6e-10 of it.
fn judge_pin(
    name: &str,
    body: &Brep,
    (at, section, d): (Point3, Section, f64),
    expected: (usize, usize, usize),
    pin: f64,
) {
    let out = blend(body, at, section, d).unwrap().done.body;
    let name = format!("{name} {section:?} {d}");
    within(|cx| {
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
    });
    // moved, a round's two end ribs at the run-on's tangent ends are sampled (the pin's)
    let tangent = WarningKind::Sampled {
        owed: Owed::RibTangentEnd,
    };
    let owed: Vec<_> = sampled_warnings(&out).into_iter().map(|w| w.kind).collect();
    assert!(
        owed.len() <= 2 && owed.iter().all(|w| *w == tangent),
        "{name}: {owed:?}"
    );
    assert_eq!(counts(&out), expected, "{name}");
    let (v, got) = (mass(body), mass(&out));
    assert!(
        (v - got - pin).abs() < 1e-9 * v,
        "{name}: {}, {pin}",
        v - got
    );
}

/// What comes off a square rim that is an arc of `radius` (its centre inside the part: `outer`)
/// over `angle`, by Pappus.
fn swept(section: Section, d: f64, (radius, outer): (f64, bool), angle: f64) -> f64 {
    // the section's area, and its moment about the rim
    let (a, m) = match section {
        Section::Circle => (area(section, d), (5.0 / 6.0 - FRAC_PI_4) * (d * d * d)),
        _ => (0.5 * d * d, d * d * d / 6.0),
    };
    angle
        * if outer {
            radius * a - m
        } else {
            radius * a + m
        }
}

/// The places a part is put: as it is, mirrored and turned.
fn places() -> [Map; 3] {
    [Map::IDENTITY, rel::mirrored(), rel::turned()]
}

/// The arc at the bar's round end asked alone: at each end it runs on into a straight rim along
/// the top, which follows it, so it is capped in the plane square to it (row `PF939`). The
/// supports are the top and the round side, both cut by the caps along lines. The arc of the
/// slots is the same, wherever the post's seam is. The pin builds the bar's with these counts
/// and volumes.
#[test]
fn an_end_arc_alone_is_capped_where_it_runs_on_into_the_rims() {
    let q = Point2::new;
    let at = Point3::new(-35.0, 0.0, R);
    for (name, part, expected) in [
        ("bar", bar(50.0), (9, 19, 12)),
        ("far", slot(q(R, 0.0)), (10, 22, 14)),
        ("-y", slot(q(0.0, -R)), (10, 21, 13)),
        ("+y", slot(q(0.0, R)), (10, 21, 13)),
        ("halves", halves(), (12, 24, 14)),
    ] {
        for m in places() {
            let body = rel::moved(&part, &m).unwrap();
            let name = format!("{name} {}", m.name);
            let v = mass(&body);
            for k in KINDS {
                for d in [0.1, 1.0, 3.0, 9.0] {
                    let off = swept(k, d, (R, true), PI);
                    judge_with(&name, (&body, v), (m.point(at), k, d), expected, off, 0);
                }
            }
        }
    }
}

/// Both arcs of a bar round at both ends, in either order: four caps.
#[test]
fn two_end_arcs_are_capped_in_either_order() {
    let q = Point2::new;
    let part = extrude(
        vec![
            Segment::line(q(-25.0, -R), q(25.0, -R)),
            Segment::arc(q(25.0, 0.0), q(25.0, -R), q(25.0, R), Sense::Forward),
            Segment::line(q(25.0, R), q(-25.0, R)),
            Segment::arc(q(-25.0, 0.0), q(-25.0, R), q(-25.0, -R), Sense::Forward),
        ],
        R,
    );
    let (a, b) = (Point3::new(-35.0, 0.0, R), Point3::new(35.0, 0.0, R));
    for m in places() {
        let body = rel::moved(&part, &m).unwrap();
        for k in KINDS {
            for order in [[a, b], [b, a]] {
                let at = order.map(|p| m.point(p));
                let out = blend_all(&body, &at, k, 2.0).unwrap().done.body;
                let off = 2.0 * swept(k, 2.0, (R, true), PI);
                judge_out(m.name, &body, &out, (12, 26, 16), off, 0);
            }
        }
    }
}

/// Turning away: the side widens past the vertex, so the arc that continues the rim turns away
/// from the top and the part goes on under the blend, which is capped at the vertex (row
/// `PF939`; a round was already, row `BL10`). The rim is a line, or an arc of 100 whose centre
/// is in the part or outside it. The pin builds the line's with these counts and volumes.
#[test]
fn a_rim_whose_part_widens_past_the_vertex_is_capped_there() {
    let q = Point2::new;
    for rim in [None, Some(true), Some(false)] {
        // the rim from its far end to (0, R), where it runs along x: 25 long, or 0.2 of a turn
        // whose end is cut square to it
        let on = |a: f64, r: f64| match rim {
            Some(true) => q(r * fmath::sin(a), R - 100.0 + r * fmath::cos(a)),
            _ => q(r * fmath::sin(a), R + 100.0 - r * fmath::cos(a)),
        };
        let m = q(0.0, R);
        let (far, mid, low, side) = match rim {
            None => {
                let far = q(25.0, R);
                (far, q(12.5, R), q(25.0, 0.0), Segment::line(far, m))
            }
            Some(true) => {
                let far = on(0.2, 100.0);
                let side = Segment::arc(q(0.0, R - 100.0), far, m, Sense::Forward);
                (far, on(0.1, 100.0), on(0.2, 92.0), side)
            }
            Some(false) => {
                let far = on(0.2, 100.0);
                let side = Segment::arc(q(0.0, R + 100.0), far, m, Sense::Reversed);
                (far, on(0.1, 100.0), on(0.2, 108.0), side)
            }
        };
        let part = extrude(
            vec![
                Segment::line(q(-10.0, 0.0), low),
                Segment::line(low, far),
                side,
                Segment::arc(q(0.0, 20.0), m, q(-10.0, 20.0), Sense::Reversed),
                Segment::line(q(-10.0, 20.0), q(-10.0, 0.0)),
            ],
            R,
        );
        let at = Point3::new(mid.x, mid.y, R);
        for m in places() {
            let body = rel::moved(&part, &m).unwrap();
            let name = format!("{rim:?} {}", m.name);
            for k in KINDS {
                for d in [0.5, 1.0, 3.0] {
                    let off = match rim {
                        None => 25.0 * area(k, d),
                        Some(outer) => swept(k, d, (100.0, outer), 0.2),
                    };
                    judge(&name, &body, (m.point(at), k, d), (9, 20, 13), off, 0);
                }
            }
        }
    }
}

/// The edge at the foot of a wall split in three, its middle part filled alone: a concave blend
/// capped at both ends, its caps facing the other way.
#[test]
fn a_foot_s_middle_part_is_capped_at_both_ends() {
    let q = Point2::new;
    let block = |[x0, x1]: [f64; 2], [y0, y1]: [f64; 2], [z0, z1]: [f64; 2]| {
        let c = [q(x0, y0), q(x1, y0), q(x1, y1), q(x0, y1)];
        let sides = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
        let region = Region::new(sides.collect(), vec![], Document::default().resolution());
        let span = Span::new(mm(z0), mm(z1));
        made::extrude(&region.unwrap(), &Frame::WORLD, span, &Document::default())
            .unwrap()
            .body
    };
    let step = joined(
        &block([-10.0, 20.0], [-10.0, 15.0], [0.0, 2.0]),
        &block([0.0, 10.0], [0.0, 5.0], [0.0, 12.0]),
        BooleanOp::Union,
    );
    // a patch of the wall from the foot up, over the part blended
    let patch = block([3.0, 7.0], [0.0, 2.0], [2.0, 8.0]);
    let part = within(|cx| imprint(&step, &patch, Imprint::Edges, cx))
        .unwrap()
        .body;
    let (f, e, v) = counts(&part);
    for m in places() {
        let body = rel::moved(&part, &m).unwrap();
        let at = m.point(Point3::new(5.0, 0.0, 2.0));
        for k in KINDS {
            for d in [0.5, 2.0] {
                let name = format!("foot {}", m.name);
                // the blend and its caps, its two rails, four spokes and two ribs
                let expected = (f + 3, e + 7, v + 4);
                judge(&name, &body, (at, k, d), expected, -4.0 * area(k, d), 0);
            }
        }
    }
}

/// The lower part of a post's upright edge, between its flat side and its round one, where the
/// post goes on above with the round side cut back along a slope: the edge runs on straight and
/// the round side does not. The cap cuts the round side square to its axis, along an arc, which
/// is the new edge there. The section is the same all the way up.
#[test]
fn a_cap_cuts_a_round_side_square_along_an_arc() {
    let q = Point2::new;
    let o = q(0.0, 0.0);
    let half = extrude(
        vec![
            Segment::line(q(-R, 0.0), q(R, 0.0)),
            Segment::arc(o, q(R, 0.0), q(-R, 0.0), Sense::Forward),
        ],
        20.0,
    );
    // over the slope z = 5 + y / 2 the post is this much narrower behind its corner
    let cut = {
        let c = [q(R, 0.0), q(30.0, 0.0), q(30.0, 30.0), q(-5.0, 30.0)];
        let wedge = extrude(
            (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect(),
            40.0,
        );
        let side = [q(0.0, 5.0), q(40.0, 25.0), q(40.0, 60.0), q(0.0, 60.0)];
        let region = Region::new(
            (0..4)
                .map(|i| Segment::line(side[i], side[(i + 1) % 4]))
                .collect(),
            vec![],
            Document::default().resolution(),
        )
        .unwrap();
        let (y, x) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(Point3::new(-20.0, 0.0, 0.0), x, y).unwrap();
        let over = made::extrude(
            &region,
            &frame,
            Span::new(mm(0.0), mm(60.0)),
            &Document::default(),
        )
        .unwrap();
        joined(&wedge, &over.body, BooleanOp::Intersect)
    };
    let part = joined(&half, &cut, BooleanOp::Subtract);
    // the ball of radius r touches the flat side at x = a and the round one at the angle t
    let section = |r: f64| {
        let a = (R * R - 2.0 * R * r).sqrt();
        let t = fmath::atan2(r, a);
        0.5 * (R * R * t - a * r - r * r * (t + FRAC_PI_2))
    };
    let (f, e, v) = counts(&part);
    for m in places() {
        let body = rel::moved(&part, &m).unwrap();
        let at = m.point(Point3::new(R, 0.0, 2.5));
        for r in [0.2, 1.0, 2.0] {
            let expected = (f + 2, e + 5, v + 3);
            let name = format!("post {}", m.name);
            let off = 5.0 * section(r);
            judge(&name, &body, (at, Section::Circle, r), expected, off, 0);
        }
    }
}

/// `curved(rim, next, bend)`: a prism 10 high whose side is an arc of radius 100 up to
/// `x = -25`, its centre in the part or outside it, then an arc of `next` turning in (0: a
/// line), its top bent down by an arc of radius `bend` past `x = -25`.
fn curved(outer: bool, next: f64, bend: f64) -> (Brep, Point3) {
    let q = Point2::new;
    let s = if outer { 1.0 } else { -1.0 };
    let c = q(-25.0, R - s * 100.0);
    let on = |x: f64| {
        let dx = x + 25.0;
        q(x, c.y + s * (1e4 - dx * dx).sqrt())
    };
    let turn = if outer {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let m = q(-25.0, R);
    let end = if next == 0.0 {
        q(-33.0, R)
    } else {
        q(-33.0, R - next + (next * next - 64.0).sqrt())
    };
    let past = if next == 0.0 {
        Segment::line(m, end)
    } else {
        Segment::arc(q(-25.0, R - next), m, end, Sense::Forward)
    };
    let plan = extrude(
        vec![
            Segment::line(q(-33.0, -30.0), q(15.0, -30.0)),
            Segment::line(q(15.0, -30.0), on(15.0)),
            Segment::arc(c, on(15.0), m, turn),
            past,
            Segment::line(end, q(-33.0, -30.0)),
        ],
        R,
    );
    let body = bent(&plan, bend);
    // the rim's middle by its angle
    let half = 0.5 * fmath::asin(0.4);
    let mid = q(
        c.x + 100.0 * fmath::sin(half),
        c.y + s * 100.0 * fmath::cos(half),
    );
    (body, Point3::new(mid.x, mid.y, R))
}

/// An arc rim that runs on between two other faces: the side turns into another round and the
/// top bends down at one vertex. No cap: the blend runs on past the vertex and is cut by those
/// two faces (row `PF939` leaves it so). The volumes are read off the pin, and a quadrature in
/// columns written apart from both kernels agrees with them to 3e-6.
#[test]
fn an_arc_rim_between_other_faces_is_cut_past_the_vertex() {
    for (outer, offs) in [
        (true, [21.646_212, 88.323_931, 9.171_583, 37.245_697]),
        (false, [21.562_583, 87.845_169, 9.146_580, 37.100_899]),
    ] {
        let (body, at) = curved(outer, R, 30.0);
        let cases = KINDS.iter().flat_map(|&k| [(k, 1.0), (k, 2.0)]);
        for ((k, d), off) in cases.zip(offs) {
            let out = blend(&body, at, k, d).unwrap().done.body;
            let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
            assert_eq!(report.class, Class::Solid, "{outer} {k:?} {d}: {report:?}");
            assert_eq!(counts(&out), (9, 21, 14), "{outer} {k:?} {d}");
            let got = mass(&body) - mass(&out);
            assert!((got - off).abs() < 2e-5, "{outer} {k:?} {d}: {got}, {off}");
        }
    }
}

/// The same where the edge past the vertex is an ellipse, read as running on smoothly: still
/// between two other faces, so it is no smooth vertex's end and takes no cap (the pin's
/// `continuing_edges`, row `PF982`). With the rim's centre outside the part the blend run on is
/// cut past the vertex, the pin's volumes to 6e-6 (`PF840`'s quadrature in columns gives 22.380
/// for the chamfer). With it inside, the chamfer's cut on the side past the vertex reaches the
/// end `x = -33` from a size of about 0.75 (row `PF1003`): what comes off is a quadrature in
/// columns written apart from both kernels (over a plan point `s` into the part from the arc's
/// circle, the part above the chamfer's cone run on), to 2e-5. The pin refuses every size
/// (`TrimLeaks`; research 88, "PF1003 as built"). The round is refused, as the
/// pin refuses it: its torus has no continuation outside the arc's circle, where the side runs
/// on.
#[test]
fn a_smooth_end_between_other_faces_takes_no_cap() {
    let (body, at) = curved(true, 0.0, 30.0);
    for (d, truth) in [
        (0.5, 5.579_422_824),
        (1.0, 23.021_671_061),
        (2.0, 94.764_732_974),
        (3.0, 215.719_903_556),
    ] {
        let out = blend(&body, at, Section::Chord, d).unwrap().done.body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{d}: {report:?}");
        assert_eq!(counts(&out), (9, 21, 14), "{d}");
        let got = mass(&body) - mass(&out);
        assert!((got - truth).abs() < 2e-5, "{d}: {got}, {truth}");
    }
    let err = blend(&body, at, Section::Circle, 1.0).unwrap_err();
    assert!(matches!(err, InsertError::EndFaces { .. }), "{err:?}");
    let (body, at) = curved(false, 0.0, 30.0);
    for (k, d, pin) in [
        (Section::Chord, 1.0, 22.380_211_179),
        (Section::Circle, 1.0, 9.407_009_377),
        (Section::Circle, 2.0, 38.576_333_461),
    ] {
        let out = blend(&body, at, k, d).unwrap().done.body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{k:?} {d}: {report:?}");
        assert_eq!(counts(&out), (9, 21, 14), "{k:?} {d}");
        let got = mass(&body) - mass(&out);
        assert!((got - pin).abs() < 2e-5, "{k:?} {d}: {got}, {pin}");
    }
}

/// The arc rim inside the part above, past a chamfer of 1.406 or a round of about 2.24: the
/// cuts by the line side and by the bent top meet past `x = -33`, the far end of the edge
/// between them. That edge lies inside the blend and goes with its far vertex, and the cut
/// crosses the end `x = -33` between the two (row `PF1003`; the pin's insertion cuts the blend
/// by every face it crosses). Main refused these sizes: the end's overflow was refused as
/// crowded, and without it the cut ran past the side. The volumes are the pin's, and a
/// quadrature in columns written apart from both kernels gives them to 1e-9 (over a plan point
/// `s` into the part from the arc's circle, the part above the blend). The cut on the bent top
/// is a fitted curve, so what comes off is within 3e-7 of them, as at the smaller sizes.
#[test]
fn an_arc_rim_s_cut_crosses_the_end_past_the_edge_it_meets_beyond() {
    let (part, at) = curved(false, 0.0, 30.0);
    for (k, d, pin) in [
        (Section::Chord, 1.6, 58.503_970_978),
        (Section::Chord, 2.0, 92.389_288_311),
        (Section::Chord, 2.5, 145.795_914_764),
        (Section::Chord, 3.0, 211.477_579_800),
        (Section::Circle, 2.5, 60.869_019_085),
        (Section::Circle, 3.0, 88.386_100_850),
    ] {
        for m in places() {
            let body = rel::moved(&part, &m).unwrap();
            let name = format!("{k:?} {d} {}", m.name);
            let out = blend(&body, m.point(at), k, d).unwrap().done.body;
            within(|cx| {
                let report = scx_check::check(&out, cx, Scope::Import).unwrap();
                assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
                scx_check::contract(&out, cx, Contacts::Refused).unwrap();
            });
            // a round's two end ribs at the run-on's tangent ends are sampled, as the pin's
            let tangent = WarningKind::Sampled {
                owed: Owed::RibTangentEnd,
            };
            let owed: Vec<_> = sampled_warnings(&out).into_iter().map(|w| w.kind).collect();
            assert!(
                owed.len() <= 2 && owed.iter().all(|w| *w == tangent),
                "{name}: {owed:?}"
            );
            // the edge between the side and the bent top is gone; the blend meets the end
            assert_eq!(counts(&out), (9, 21, 14), "{name}");
            let got = mass(&body) - mass(&out);
            assert!((got - pin).abs() < 3e-7 * pin, "{name}: {got}, {pin}");
        }
    }
}

/// `straight(bend)`: [`curved`]'s part with a straight side, `y = R`, up to `x = -25`, then the
/// round of radius `R` about `(-25, 0)` turning in, its top bent down by `bend`; and a point on
/// the rim.
fn straight(bend: f64) -> (Brep, Point3) {
    let q = Point2::new;
    let (m, end) = (q(-25.0, R), q(-33.0, 6.0));
    let plan = extrude(
        vec![
            Segment::line(q(-33.0, -30.0), q(15.0, -30.0)),
            Segment::line(q(15.0, -30.0), q(15.0, R)),
            Segment::line(q(15.0, R), m),
            Segment::arc(q(-25.0, 0.0), m, end, Sense::Forward),
            Segment::line(end, q(-33.0, -30.0)),
        ],
        R,
    );
    (bent(&plan, bend), Point3::new(-5.0, R, R))
}

/// A line rim between two other faces (row `PF982`): the line analogue of the arc rims above.
/// The side turns into a round of `R` and the top bends down by 30 (a fitted edge past the
/// vertex) or 10 (an ellipse). Both side edges at the vertex are smooth, so the blend runs on
/// past it and is cut by the round and the bent top: the rim's 40 of section and [`run_on`]
/// come off, the pin's volumes. Main capped it (20 and 8.584 at size 1), and refused the
/// chamfer under the ellipse.
#[test]
fn a_line_rim_between_other_faces_is_cut_past_the_vertex() {
    for (bend, pins) in [
        (
            30.0,
            [
                [
                    5.182_000_183,
                    21.026_261_426,
                    85.767_510_575,
                    195.786_172_704,
                ],
                [2.203_956_470, 8.911_262_499, 36.180_761_000, 82.321_504_259],
            ],
        ),
        (
            R,
            [
                [
                    5.148_671_205,
                    20.838_740_691,
                    84.718_807_523,
                    192.931_822_005,
                ],
                [2.192_579_291, 8.847_068_019, 35.819_546_889, 81.331_661_467],
            ],
        ),
    ] {
        let (part, at) = straight(bend);
        assert_eq!(counts(&part), (8, 17, 11));
        for (k, pins) in KINDS.into_iter().zip(pins) {
            for (d, pin) in [0.5, 1.0, 2.0, 3.0].into_iter().zip(pins) {
                let off = 40.0 * area(k, d) + run_on(k, d, bend);
                assert!(
                    (off - pin).abs() < 1e-5 * pin,
                    "{bend} {k:?} {d}: {off}, {pin}"
                );
                for m in places() {
                    let body = rel::moved(&part, &m).unwrap();
                    let name = format!("line {bend} {}", m.name);
                    judge_pin(&name, &body, (m.point(at), k, d), (9, 21, 14), pin);
                }
            }
        }
    }
}

/// Row `PF7176`, an End nothing caps: [`straight`]'s part with its top bent down along a line
/// turned by `SLANT` from square to the rim. The rim still runs on, tangent, into a sharp edge of
/// its own bend at `x = -25`, but between the round side and the bent top, neither of them the
/// blend's: the End is on those faces, not at a smooth vertex, so nothing caps it. The rail on
/// the top crosses the smooth line up to `3 tan(SLANT)` past the plane square to the rim there,
/// short of where the bent top cuts the blend, so that crossing is the rail's own. The solid is
/// the same whether that crossing is kept or dropped, so this holds the solid, not the rule. What comes
/// off is the rim's 40 of section and the piece past it, in columns as [`run_on`] takes them,
/// under the turned top.
#[test]
fn a_rail_crosses_onto_its_end_face_past_the_plane_square_to_the_rim() {
    const SLANT: f64 = 0.3;
    let bend = 30.0;
    let q = Point2::new;
    let (m, end) = (q(-25.0, R), q(-33.0, 6.0));
    let plan = extrude(
        vec![
            Segment::line(q(-33.0, -30.0), q(15.0, -30.0)),
            Segment::line(q(15.0, -30.0), q(15.0, R)),
            Segment::line(q(15.0, R), m),
            Segment::arc(q(-25.0, 0.0), m, end, Sense::Forward),
            Segment::line(end, q(-33.0, -30.0)),
        ],
        R,
    );
    let (sin, cos) = (fmath::sin(SLANT), fmath::cos(SLANT));
    // across the line the top bends along, and along it into the part
    let (across, along) = (Vec3::new(cos, -sin, 0.0), Vec3::new(-sin, -cos, 0.0));
    let low = R - bend;
    let foot = q(-(bend * bend - low * low).sqrt(), 0.0);
    let front = vec![
        Segment::line(foot, q(90.0, 0.0)),
        Segment::line(q(90.0, 0.0), q(90.0, R)),
        Segment::line(q(90.0, R), q(0.0, R)),
        Segment::arc(q(0.0, low), q(0.0, R), foot, Sense::Forward),
    ];
    let doc = Document::default();
    let at = Point3::new(-25.0, R, 0.0) - along * 40.0;
    let frame = Frame::new(at, along, across).unwrap();
    let region = Region::new(front, vec![], doc.resolution()).unwrap();
    let front = made::extrude(&region, &frame, Span::new(mm(0.0), mm(100.0)), &doc).unwrap();
    let part = joined(&plan, &front.body, BooleanOp::Intersect);
    assert_eq!(counts(&part), (8, 17, 11));
    let taken = |section: Section, d: f64| {
        let depth = |s: f64| match section {
            Section::Circle => d - (d * d - (d - s) * (d - s)).max(0.0).sqrt(),
            _ => d - s,
        };
        let drop = |x: f64, y: f64| {
            let past = ((y - R) * sin - (x + 25.0) * cos).max(0.0);
            bend - (bend * bend - past * past).max(0.0).sqrt()
        };
        let side = |x: f64| (R * R - (x + 25.0) * (x + 25.0)).max(0.0).sqrt();
        let column = |x: f64| {
            let w = side(x) - (R - d);
            if w <= 0.0 {
                return 0.0;
            }
            let at = |t: f64| {
                let y = side(x) - w * t * t;
                (depth(R - y) - drop(x, y)).max(0.0) * 2.0 * w * t
            };
            simpson(at, 0.0, 1.0)
        };
        let reach = (R * R - (R - d) * (R - d)).sqrt();
        simpson(column, -25.0 - reach, -25.0) + 40.0 * area(section, d)
    };
    for k in KINDS {
        for d in [1.0, 3.0] {
            let out = blend(&part, Point3::new(-5.0, R, R), k, d)
                .unwrap()
                .done
                .body;
            let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
            assert_eq!(report.class, Class::Solid, "{k:?} {d}: {report:?}");
            assert_eq!(counts(&out), (9, 21, 14), "{k:?} {d}");
            let (got, truth) = (mass(&part) - mass(&out), taken(k, d));
            assert!(
                (got - truth).abs() < 2e-5 * truth,
                "{k:?} {d}: {got}, {truth}"
            );
        }
    }
}

/// The upright of a box whose two top edges are rounded by 5 and 3, rounded itself: the top
/// edge it runs on into is an arc, tangent there. Past 5 - sqrt(21) = 0.417424 the round ends
/// on both top rounds, where the crease between them crosses it. Just past it the crease's old
/// end stands on the round to within the zone, and the two crossings beside it are one contact
/// at that resolution (row `PF947`).
///
/// What comes off is the corner outside the round's circle under the lower of the two top
/// rounds, integrated over the plan and again over the height; the two agree to 1e-9. A rib
/// is a cubic through 16 or 32 spans, and with 16 the volume is 2.7e-7 over. solidcore refuses
/// 0.4175 (`bug:round-refused-just-past-a-crease`) and makes an invalid body at 0.426 and 0.427
/// (`bug:round-over-a-crease-gets-a-sliver-face`).
#[test]
fn an_upright_round_runs_on_into_the_top_round() {
    let q = Point2::new;
    let c = [q(0.0, 0.0), q(60.0, 0.0), q(60.0, 40.0), q(0.0, 40.0)];
    let outline = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let mut body = extrude(outline.collect(), 20.0);
    for (at, r) in [
        (Point3::new(30.0, 40.0, 20.0), 5.0),
        (Point3::new(60.0, 17.5, 20.0), 3.0),
    ] {
        body = blend(&body, at, Section::Circle, r).unwrap().done.body;
    }
    let at = Point3::new(60.0, 40.0, 7.5);
    for (r, off, marched) in [
        (0.4175, 0.593_474_906, 2),
        (0.418, 0.594_916_426, 2),
        (0.4185, 0.596_359_730, 2),
        (0.419, 0.597_804_815, 2),
        (0.42, 0.600_700_334, 2),
        (0.426, 0.618_223_212, 2),
        (0.427, 0.621_168_661, 2),
        (0.45, 0.690_885_078, 2),
        (0.5, 0.855_509_157, 0),
    ] {
        let out = blend(&body, at, Section::Circle, r).unwrap().done.body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{r}: {report:?}");
        assert_eq!(counts(&out), (9, 21, 14), "{r}");
        // the two ribs from the tangent ends are marched, certified on both surfaces
        assert!(sampled_warnings(&out).is_empty(), "{r}");
        assert_eq!(on_surfaces(&out), marched, "{r}");
        let got = mass(&body) - mass(&out);
        assert!((got - off).abs() < 5e-7, "{r}: {got} {off}");
    }
    // the crease's end edge passes within reach of the rail's end, so the cut runs from the
    // rail's end (row `PF4403`) and the 7e-6 rib on the second top round is not made: it
    // builds Full-clean at the closed form, as the pin does (pin 22ba5d37ce: 9 faces, 20
    // edges, 13 vertices, 8e-11 off the closed form)
    {
        let r = 0.41743;
        let out = blend(&body, at, Section::Circle, r)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"))
            .done
            .body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        let clean = report.list.is_empty() && report.undecided.is_empty();
        assert!(clean, "{r}: {report:?}");
        assert_eq!(report.class, Class::Solid, "{r}: {report:?}");
        assert_eq!(counts(&out), (9, 20, 13), "{r}");
        let (got, want) = (mass(&body) - mass(&out), upright_taken(r));
        assert!(((got - want) / want).abs() < 1e-8, "{r}: {got} {want}");
    }
    // the crease's old end is 8e-10 off the round: its cut now meets the three faces' common
    // point (#3062, row PF1598) and the round builds
    {
        let r = 0.41745;
        let out = blend(&body, at, Section::Circle, r)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"))
            .done
            .body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{r}: {report:?}");
        let (got, want) = (mass(&body) - mass(&out), upright_taken(r));
        assert!(((got - want) / want).abs() < 1e-8, "{r}: {got} {want}");
    }
}

/// What the upright's round of radius `r` takes from the section at height `z` of the box of
/// [`an_upright_round_runs_on_into_the_top_round`] (the pin's
/// `round_runs_out_past_its_side_edge.rs`): the corner outside the round's circle under the
/// lower of the two top rounds.
fn upright_layer(z: f64, r: f64) -> f64 {
    let s = |h: f64, c: f64| (h * h - c * c).max(0.0).sqrt();
    let x = if z <= 17.0 {
        60.0
    } else {
        57.0 + s(3.0, z - 17.0)
    };
    let y = if z <= 15.0 {
        40.0
    } else {
        35.0 + s(5.0, z - 15.0)
    };
    let (a, b) = (x - (60.0 - r), y - (40.0 - r));
    if a <= 0.0 || b <= 0.0 || a * a + b * b <= r * r {
        return 0.0;
    }
    let under = |t: f64| 0.5 * (t * s(r, t) + r * r * fmath::asin((t / r).min(1.0)));
    let x0 = s(r, b);
    a * b - (b * x0.min(a) + (under(a) - under(x0)).max(0.0))
}

/// What the upright's round takes in all: constant to z = 15, Simpson's rule above (the
/// pin's `taken`).
fn upright_taken(r: f64) -> f64 {
    let n = 100_000;
    let mut sum = 15.0 * upright_layer(7.5, r);
    for (lo, hi) in [(15.0, 17.0), (17.0, 20.0)] {
        let h = (hi - lo) / f64::from(n);
        let mut s = upright_layer(lo, r) + upright_layer(hi, r);
        for i in 1..n {
            s +=
                f64::from(if i % 2 == 1 { 4 } else { 2 }) * upright_layer(lo + f64::from(i) * h, r);
        }
        sum += s * h / 3.0;
    }
    sum
}

/// The pin's `the_upright_round_runs_on_until_it_leaves_the_material` (#3062, row PF1598):
/// the upright of the box of [`an_upright_round_runs_on_into_the_top_round`] rounded at the
/// pin's radii, each a valid solid of 9 faces whose volume is the closed form's to 1e-8. From
/// r 0.48 to 0.65 the round crosses the seam of the r 5 and r 3 rounds at a grazing angle,
/// so the cuts meet at the three faces' common point.
#[test]
fn the_upright_round_runs_on_until_it_leaves_the_material() {
    let q = Point2::new;
    let c = [q(0.0, 0.0), q(60.0, 0.0), q(60.0, 40.0), q(0.0, 40.0)];
    let outline = (0..4).map(|i| Segment::line(c[i], c[(i + 1) % 4]));
    let mut body = extrude(outline.collect(), 20.0);
    for (at, r) in [
        (Point3::new(30.0, 40.0, 20.0), 5.0),
        (Point3::new(60.0, 17.5, 20.0), 3.0),
    ] {
        body = blend(&body, at, Section::Circle, r).unwrap().done.body;
    }
    let at = Point3::new(60.0, 40.0, 7.5);
    let v0 = mass(&body);
    for r in [2.0, 1.0, 0.7, 0.65, 0.6, 0.55, 0.5, 0.48, 0.45, 0.42] {
        let out = blend(&body, at, Section::Circle, r)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"))
            .done
            .body;
        let report = within(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{r}: {report:?}");
        assert_eq!(out.faces().count(), 9, "{r}");
        let want = v0 - upright_taken(r);
        let got = mass(&out);
        assert!(((got - want) / want).abs() < 1e-8, "{r}: {got} {want}");
    }
}

/// The pin's `round_ending_at_a_slight_bend.rs` (#16908, row PF936): a disc with a handle,
/// extruded, its handle's straight top running tangentially into a concave arc that meets the
/// disc's rim at the vertex V a few degrees off tangent. The disc's circle and the arc's then
/// cross twice, at V and a few millimetres on; between them the disc stands across the arc
/// continued.
mod slight {
    use super::*;

    /// The disc's radius, the arc's, the round's, the part's height, the handle's length and
    /// width.
    pub const DISC: f64 = 55.0;
    pub const ARC: f64 = 49.0;
    pub const ROUND: f64 = 2.0;
    pub const HEIGHT: f64 = 16.0;
    pub const HANDLE: f64 = 84.0;
    pub const WIDTH: f64 = 16.0;
    /// Where V lies on the disc's rim, and the angle the arc sweeps to it.
    pub const AT: f64 = 50.0 * PI / 180.0;
    pub const SWEEP: f64 = 48.0 * PI / 180.0;

    type V2 = [f64; 2];

    /// V, on the rim (before mirroring).
    pub fn vertex() -> V2 {
        [DISC * fmath::cos(AT), DISC * fmath::sin(AT)]
    }

    /// What the round takes along exactly its two edges: its section, `(1 - pi/4) r^2`,
    /// straight along the handle and, by Pappus, round the arc's centre at the section's
    /// centroid (outside the arc: the arc is concave).
    pub fn along_its_edges() -> f64 {
        let area = (1.0 - FRAC_PI_4) * ROUND * ROUND;
        let centroid = ROUND * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        area * (HANDLE + SWEEP * (ARC + centroid))
    }

    /// The part whose arc meets the disc's rim `bend` (radians) off tangent: positive, the rim
    /// leaves V away from the round (the circles cross again past V); negative, towards it.
    /// `mirrored` in the x axis.
    pub struct Part {
        pub bend: f64,
        pub mirrored: bool,
    }

    impl Part {
        pub fn point(&self, p: V2, z: f64) -> Point3 {
            Point3::new(p[0], if self.mirrored { -p[1] } else { p[1] }, z)
        }

        /// The arc's centre: from V, the rim's outward normal turned by the bend.
        fn centre(&self) -> V2 {
            let v = vertex();
            let a = AT + self.bend;
            [v[0] + ARC * fmath::cos(a), v[1] + ARC * fmath::sin(a)]
        }

        /// The point at `radius` from the arc's centre, at `angle` about it.
        pub fn about_centre(&self, radius: f64, angle: f64) -> V2 {
            let c = self.centre();
            [
                c[0] + radius * fmath::cos(angle),
                c[1] + radius * fmath::sin(angle),
            ]
        }

        /// The angles about the arc's centre of the arc's start (where the handle's top runs
        /// into it) and of V.
        pub fn arc_angles(&self) -> (f64, f64) {
            let at_v = AT + self.bend + PI;
            (at_v + SWEEP, at_v)
        }

        /// The handle's top edge, from its far end to the arc's start, and its unit
        /// direction.
        pub fn top(&self) -> (V2, V2, V2) {
            let (start, _) = self.arc_angles();
            let end = self.about_centre(ARC, start);
            // the arc runs clockwise about its centre from its start
            let dir = [fmath::sin(start), -fmath::cos(start)];
            (
                [end[0] - HANDLE * dir[0], end[1] - HANDLE * dir[1]],
                end,
                dir,
            )
        }

        pub fn body(&self) -> Brep {
            let (far, end, dir) = self.top();
            // the handle's end, square to its top, and its bottom back to the rim
            let corner = [far[0] - WIDTH * dir[1], far[1] + WIDTH * dir[0]];
            // corner + t dir on the rim: t^2 + 2 t (corner . dir) + |corner|^2 - DISC^2 = 0
            let along = corner[0] * dir[0] + corner[1] * dir[1];
            let near = corner[0] * corner[0] + corner[1] * corner[1];
            let t = -along - (along * along - near + DISC * DISC).sqrt();
            let foot = [corner[0] + t * dir[0], corner[1] + t * dir[1]];
            let at = |p: V2| {
                let q = self.point(p, 0.0);
                Point2::new(q.x, q.y)
            };
            // The part mirrored runs the other way about each centre.
            let (ccw, cw) = if self.mirrored {
                (Sense::Reversed, Sense::Forward)
            } else {
                (Sense::Forward, Sense::Reversed)
            };
            let line = |a: V2, b: V2| Segment::line(at(a), at(b));
            let centre = self.centre();
            // counter-clockwise: the rim from V round to the handle's foot, the handle, the
            // arc back to V
            let profile = vec![
                Segment::arc(at([0.0, 0.0]), at(vertex()), at(foot), ccw),
                line(foot, corner),
                line(corner, far),
                line(far, end),
                Segment::arc(at(centre), at(end), at(vertex()), cw),
            ];
            extrude(profile, HEIGHT)
        }

        /// The edges of the handle's top and the arc, where they are asked.
        pub fn asked(&self) -> [Point3; 2] {
            let (start, at_v) = self.arc_angles();
            let (far, end, _) = self.top();
            let on_arc = self.about_centre(ARC, 0.5 * (start + at_v));
            let on_top = [0.5 * (far[0] + end[0]), 0.5 * (far[1] + end[1])];
            [self.point(on_arc, HEIGHT), self.point(on_top, HEIGHT)]
        }

        /// Where the round's rail on the top (the circle of radius `ARC + ROUND` about the
        /// arc's centre) meets the rim past V (before mirroring): the two circles' crossing
        /// counter-clockwise from the line through their centres.
        pub fn rail_meets_rim(&self) -> V2 {
            let c = self.centre();
            let apart = (c[0] * c[0] + c[1] * c[1]).sqrt();
            let rail = ARC + ROUND;
            let along = (apart * apart + DISC * DISC - rail * rail) / (2.0 * apart);
            let across = (DISC * DISC - along * along).sqrt();
            let (ux, uy) = (c[0] / apart, c[1] / apart);
            [along * ux - across * uy, along * uy + across * ux]
        }
    }

    pub fn has_vertex(b: &Brep, p: Point3) -> bool {
        b.vertices().any(|v| v.point().distance(p) < 1e-6)
    }
}

/// The part rounded: the handle's top and the arc in one ask, a solid under the contract with
/// nothing sampled but the boolean's splice chain, and the volume it took.
fn rounded(part: &slight::Part) -> (Brep, Blended, f64) {
    let body = part.body();
    let out = blend_all(&body, &part.asked(), Section::Circle, slight::ROUND).unwrap();
    let name = format!("bend {} mirrored {}", part.bend.to_degrees(), part.mirrored);
    within(|cx| {
        let report = scx_check::check(&out.done.body, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        scx_check::contract(&out.done.body, cx, Contacts::Refused).unwrap();
    });
    let owed: Vec<_> = sampled_warnings(&out.done.body)
        .into_iter()
        .filter(|w| {
            !matches!(
                w.kind,
                WarningKind::Sampled {
                    owed: Owed::ScxRetry
                }
            )
        })
        .collect();
    assert!(owed.is_empty(), "{name}: {owed:?}");
    let removed = mass(&body) - mass(&out.done.body);
    (body, out, removed)
}

/// The rim leaves V away from the round, by a bend within the tangency tolerance (10 degrees)
/// that takes it deeper under the arc continued than the top face's zone tolerance (from about
/// 0.05 degrees here): the round ends at V on a cap square to the arc. It takes exactly its
/// section along its two edges, its rails end in V's section (on the wall under V, and on the
/// top where the arc's radius through V meets the rail), and the rim is whole: V is still its
/// vertex and nothing ends where the rail on the top would meet it.
#[track_caller]
fn widens(degrees: f64, mirrored: bool) {
    use slight::*;
    let part = Part {
        bend: f64::to_radians(degrees),
        mirrored,
    };
    let what = format!("bend {degrees} mirrored {mirrored}");
    let (body, out, removed) = rounded(&part);
    let want = along_its_edges();
    assert!(
        (removed - want).abs() < 1e-6,
        "{what}: removed {removed}, the section along the two edges {want}"
    );
    // two rounds and the cap: the cap is no made face, but one more in the body
    assert_eq!(out.made.len(), 2, "{what}");
    assert_eq!(
        out.done.body.faces().count(),
        body.faces().count() + 3,
        "{what}: two rounds and the cap"
    );
    let (_, at_v) = part.arc_angles();
    let on_top = part.about_centre(ARC + ROUND, at_v);
    let blended = &out.done.body;
    assert!(
        has_vertex(blended, part.point(vertex(), HEIGHT - ROUND)),
        "{what}: the wall rail's end"
    );
    assert!(
        has_vertex(blended, part.point(on_top, HEIGHT)),
        "{what}: the top rail's end"
    );
    assert!(
        has_vertex(blended, part.point(vertex(), HEIGHT)),
        "{what}: V"
    );
    assert!(
        !has_vertex(blended, part.point(part.rail_meets_rim(), HEIGHT)),
        "{what}: the round ran on to the rim"
    );
}

/// Controls, which the rule for the bend must leave as they were: the arc tangent to the rim,
/// the rim leaving V away from the round by a bend that takes it no deeper than the tolerance
/// (1e-4 degrees: 4e-11), and the rim leaving V towards the round (6 degrees the other way).
/// The rim turns towards the round, so the round runs on past V and out through the disc's
/// wall: it ends on the rim where its rail on the top meets it, takes more than its section
/// along its two edges, and has no cap.
#[track_caller]
fn runs_out_through_the_wall(degrees: f64, mirrored: bool) {
    use slight::*;
    let part = Part {
        bend: f64::to_radians(degrees),
        mirrored,
    };
    let what = format!("bend {degrees} mirrored {mirrored}");
    let (body, out, removed) = rounded(&part);
    assert_eq!(out.made.len(), 2, "{what}");
    assert_eq!(
        out.done.body.faces().count(),
        body.faces().count() + 2,
        "{what}: two rounds, no cap"
    );
    assert!(
        has_vertex(&out.done.body, part.point(part.rail_meets_rim(), HEIGHT)),
        "{what}: the round ends where its rail meets the rim"
    );
    assert!(
        removed > along_its_edges() + 1.0,
        "{what}: removed {removed}, more than the section along the two edges"
    );
}

/// PF1843: the boolean's rim x round crossing of the round run out through the wall where
/// the rim turns towards it is proved whichever way the part is drawn. On the rim cylinder
/// the crossing's pcurve turns on the torus's knot line `v = 0.5`; drawn unmirrored, the
/// span the certificate cut at that line was first limited whole, which cut one end's
/// velocity on the cylinder to none for good and left a span at `5.2e-6`, over the bar, so
/// the field path wrote its dense cubic and the body owed `ScxRetry` (a 2.5 MB edge, about
/// ten times the mirrored body's cost to check). Nothing is owed either way now.
#[test]
fn the_rim_crossing_of_a_round_run_out_through_the_wall_is_proved_either_way() {
    use slight::*;
    for mirrored in [false, true] {
        let part = Part {
            bend: f64::to_radians(-6.0),
            mirrored,
        };
        let out = blend_all(&part.body(), &part.asked(), Section::Circle, ROUND).unwrap();
        let owed = sampled_warnings(&out.done.body);
        assert!(owed.is_empty(), "mirrored {mirrored}: {owed:?}");
    }
}

/// One test for each bend and side, so that they run side by side: a case takes tens of
/// seconds.
macro_rules! bends {
    ($($(#[$meta:meta])* $name:ident: $check:ident($degrees:expr, $mirrored:expr);)*) => {
        $(
            #[test]
            $(#[$meta])*
            fn $name() {
                $check($degrees, $mirrored);
            }
        )*
    };
}

bends! {
    a_round_ends_at_a_bend_of_a_tenth_of_a_degree_where_the_part_widens: widens(0.1, false);
    a_round_ends_at_a_bend_of_a_tenth_of_a_degree_where_the_part_widens_mirrored: widens(0.1, true);
    a_round_ends_at_a_bend_of_one_degree_where_the_part_widens: widens(1.0, false);
    a_round_ends_at_a_bend_of_one_degree_where_the_part_widens_mirrored: widens(1.0, true);
    a_round_ends_at_a_bend_of_six_degrees_where_the_part_widens: widens(6.0, false);
    a_round_ends_at_a_bend_of_six_degrees_where_the_part_widens_mirrored: widens(6.0, true);
    a_round_ends_at_a_bend_of_nine_degrees_where_the_part_widens: widens(9.0, false);
    a_round_ends_at_a_bend_of_nine_degrees_where_the_part_widens_mirrored: widens(9.0, true);
    a_round_runs_out_through_the_wall_where_the_arc_is_tangent: runs_out_through_the_wall(0.0, false);
    a_round_runs_out_through_the_wall_where_the_arc_is_tangent_mirrored: runs_out_through_the_wall(0.0, true);
    a_round_runs_out_through_the_wall_at_a_bend_within_the_zone: runs_out_through_the_wall(1e-4, false);
    a_round_runs_out_through_the_wall_at_a_bend_within_the_zone_mirrored: runs_out_through_the_wall(1e-4, true);
    a_round_runs_out_through_the_wall_where_the_rim_turns_towards_it: runs_out_through_the_wall(-6.0, false);
    a_round_runs_out_through_the_wall_where_the_rim_turns_towards_it_mirrored: runs_out_through_the_wall(-6.0, true);
}

/// Row PF1081, the bound site `RibOnSurfaces`: the bar's rim rounded at 0.1, whose end ribs are
/// marched from a tangent end. Under `Proofs::Prove` each is certified on both surfaces
/// (`on_surfaces`). Under `Proofs::Defer` and `Proofs::Sample` the proof is skipped and the
/// march's gap recorded `Deferred { RibOnSurfaces }`, as the pin checks the marched points
/// only. Under Defer the body is Prove's, edge for edge and bit for bit, and no record that
/// differs from Prove's reads as certified. Under Sample the decision sites take the pin's
/// samples too, which moves the volume by a rounding here (as on main): the counts and the
/// ribs' records are checked there. What F4 runs on the body as built (`pcurve_edge_gap` of each such rib against
/// each use's pcurve, to the tolerance) proves every rib Prove proved.
#[test]
fn a_tangent_end_rib_is_stated_under_defer_and_sample() {
    use scx_brep::op::Proofs;
    use scx_brep::record::UseGeom;
    use scx_surface::{Aim, pcurve_edge_gap};
    let body = bar(50.0);
    let built = |proofs: Proofs| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let size = Size::Radius(mm(0.1));
        let ask = BlendAsk {
            edges: vec![edge_at(&body, RIMS[0])],
            size,
            section: Section::Circle,
        };
        blend_with(&body, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let proved = built(Proofs::Prove);
    let certified = on_surfaces(&proved);
    assert_eq!(certified, 1);
    let approx = Document::default().resolution().approx().mm();
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let fast = built(proofs);
        assert_eq!(counts(&fast), counts(&proved), "{proofs:?}");
        let (v, w) = (mass(&proved), mass(&fast));
        if proofs == Proofs::Defer {
            assert_eq!(v.to_bits(), w.to_bits(), "{proofs:?}");
        } else {
            assert!((v - w).abs() <= 1e-12 * v, "{proofs:?}: {v} {w}");
        }
        assert_eq!(on_surfaces(&fast), 0, "{proofs:?}");
        let mut stated = 0;
        for (a, b) in proved.edges().zip(fast.edges()) {
            assert_eq!(a.id(), b.id(), "{proofs:?}");
            if proofs == Proofs::Defer {
                assert_eq!(a.shape(), b.shape(), "{proofs:?}");
                let uses =
                    |e: scx_brep::Edge<'_>| e.uses().map(|u| u.geom().clone()).collect::<Vec<_>>();
                assert_eq!(uses(a), uses(b), "{proofs:?}");
            }
            let (ra, rb) = (a.accuracy(), b.accuracy());
            if ra == rb {
                continue;
            }
            // a record that differs is never certified
            let Some(rb) = rb else {
                continue;
            };
            assert!(
                !matches!(rb.basis, Basis::Certified(_)),
                "{proofs:?}: {rb:?}"
            );
            if rb.basis.deferred() != Some(Owed::RibOnSurfaces) {
                continue;
            }
            stated += 1;
            assert!(
                matches!(
                    ra,
                    Some(Recorded {
                        basis: Basis::Certified(Cert {
                            claim: Claim::CurveOnSurfaces,
                            ..
                        }),
                        ..
                    })
                ),
                "{proofs:?}: {ra:?}"
            );
            // F4: the proof skipped, run on the body as built
            let EdgeShape::Curve { curve, interval } = b.shape() else {
                panic!("a rib is a curve");
            };
            for u in b.uses() {
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    panic!("a rib's use has a pcurve");
                };
                let s = u.face().surface();
                let gap = pcurve_edge_gap(
                    s,
                    pc,
                    curve,
                    interval,
                    Aim::near(approx),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(gap.exceeds(approx), Some(false), "{proofs:?}: {gap:?}");
            }
        }
        assert_eq!(stated, certified, "{proofs:?}");
    }
}
