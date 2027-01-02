// Written for solidcorex. Apache-2.0.
//! Weld beads meeting at a corner (the pin's `corner_beads`, #17916),
//! ported from the pin's `blend_bead_section.rs` `mod corners`: walls `HIGH` high on a floor,
//! a bead on each wall's foot. At an inside corner the beads are joined as they are; below
//! 90 degrees each is first cut at the other's wall. At an outside corner the first bead's
//! end section is turned about the floor's normal through the corner onto the second's (a
//! wrap). Volumes are closed forms (inclusion and exclusion, Pappus); every weld passes
//! `scx_check` at import scope; the part is never changed.
//!
//! Not ported here (in `coord` test gaps): the section faces' foot blend records after the
//! joins (scx's records of a bead's faces are a separate row). Leaning walls are a sheared
//! prism ([`leaning_walls`]), as `extrude` sweeps along the frame's normal only.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_weld::{
    BeadEnd, BeadJoint, BeadRun, BeadsError, CornerWhy, Crown, Joint, Legs, OutsideCorner,
    OutsideCorners, Weld, Welds, beads_at, beads_with,
};

/// The legs of every bead (mm).
const L: f64 = 5.0;
/// The walls' length along the floor (mm).
const WALL: f64 = 18.0;
/// The walls' height (mm).
const HIGH: f64 = 12.0;
/// The walls' thickness (mm).
const THICK: f64 = 4.0;
/// A flat bead's section, the triangle of its legs.
const FLAT: f64 = L * L / 2.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn dir(deg: f64) -> (f64, f64) {
    let a = deg.to_radians();
    let (s, c) = fmath::sin_cos(a);
    (c, s)
}

/// `segments` in the plane of `frame`, swept `height` along its normal.
fn prism(segments: Vec<Segment>, frame: &Frame, height: f64) -> Brep {
    let d = doc();
    let region = Region::new(segments, Vec::new(), d.resolution()).unwrap();
    extrude(
        &region,
        frame,
        Span::new(Length::ZERO, mm(height)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::Line {
        start: Point2::new(a.0, a.1),
        end: Point2::new(b.0, b.1),
    }
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn up() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

/// The 50 x 50 x 4 floor, its top the plane z = 0.
fn floor() -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, -4.0), Vec3::Z, Vec3::X).unwrap();
    let r = [(-25.0, -25.0), (25.0, -25.0), (25.0, 25.0), (-25.0, 25.0)];
    prism(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        &f,
        4.0,
    )
}

/// Upright walls `HIGH` high on the floor, their plan the closed `segments`.
fn curved_walls(segments: Vec<Segment>) -> Brep {
    union(&floor(), &prism(segments, &up(), HIGH))
}

/// Upright walls on the floor, their plan the polygon `pts`.
fn walls(pts: &[(f64, f64)]) -> Brep {
    curved_walls(
        (0..pts.len())
            .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
            .collect(),
    )
}

/// Two walls whose inner faces leave the origin along 0 and `theta` degrees: the inside
/// corner between them, where the beads go.
fn inside(theta: f64) -> Brep {
    walls(&inside_plan(theta))
}

/// The plan of [`inside`]'s walls.
fn inside_plan(theta: f64) -> [(f64, f64); 6] {
    let (c, s) = dir(theta);
    let x = -(THICK + THICK * c) / s;
    [
        (0.0, 0.0),
        (WALL * c, WALL * s),
        (WALL * c - THICK * s, WALL * s + THICK * c),
        (x, -THICK),
        (WALL, -THICK),
        (WALL, 0.0),
    ]
}

/// Two walls whose outer faces leave the origin along 0 and `theta` degrees, the material
/// between them: the outside corner, where the beads go.
fn outside(theta: f64) -> Brep {
    let (c, s) = dir(theta);
    let x = (THICK + THICK * c) / s;
    walls(&[
        (0.0, 0.0),
        (WALL, 0.0),
        (WALL, THICK),
        (x, THICK),
        (WALL * c + THICK * s, WALL * s - THICK * c),
        (WALL * c, WALL * s),
    ])
}

/// Walls `HIGH` high on the floor leaning: the plan `pts` (counter-clockwise) at the floor and
/// again at the top moved `-HIGH * lean` along x and y, the wall faces then sheared planes
/// (the pin sweeps along `(-lean, 0, 1)`; here the top is level at `HIGH`, the same lean). A
/// wall whose plan line runs along `lean` stays upright; one across it leans `atan(lean)`.
fn leaning_walls(pts: &[(f64, f64)], lean: (f64, f64)) -> Brep {
    let n = pts.len();
    // the plan counter-clockwise, as the rings below take it
    let area: f64 = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            a.0 * b.1 - b.0 * a.1
        })
        .sum();
    let pts: Vec<(f64, f64)> = if area >= 0.0 {
        pts.to_vec()
    } else {
        pts.iter().rev().copied().collect()
    };
    let top = |q: (f64, f64)| Point3::new(q.0 - HIGH * lean.0, q.1 - HIGH * lean.1, HIGH);
    let mut corners: Vec<Point3> = pts.iter().map(|q| Point3::new(q.0, q.1, 0.0)).collect();
    corners.extend(pts.iter().map(|&q| top(q)));
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let d = doc();
    let wall = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    union(&floor(), &wall)
}

/// [`outside`] at 90 degrees, its walls leaning `lean` (see [`leaning_walls`]): both walls
/// run on to 30, past the floor's edges (25), so each bead ends at the floor's edge with its
/// toe on its wall's face, not at the wall's own leaning end face.
fn outside_leaning(lean: (f64, f64)) -> Brep {
    leaning_walls(
        &[
            (0.0, 0.0),
            (30.0, 0.0),
            (30.0, THICK),
            (THICK, THICK),
            (THICK, 30.0),
            (0.0, 30.0),
        ],
        lean,
    )
}

/// The edge of `body` nearest `q` (sampled along each edge).
fn pick(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=256 {
            let t = interval.min() + interval.length() * f64::from(i) / 256.0;
            let d = (curve.point(t) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    best.1.unwrap()
}

/// The floor edges at the walls' feet, and with `up` the walls' edge at the origin.
fn joints(part: &Brep, theta: f64, up: bool) -> Vec<EdgeId> {
    let (c, s) = dir(theta);
    let mut e = vec![
        pick(part, [WALL / 2.0, 0.0, 0.0]),
        pick(part, [c * WALL / 2.0, s * WALL / 2.0, 0.0]),
    ];
    if up {
        e.push(pick(part, [0.0, 0.0, HIGH / 2.0]));
    }
    e
}

fn crown(h: f64) -> Crown {
    if h > 0.0 {
        Crown::Convex(mm(h))
    } else if h < 0.0 {
        Crown::Concave(mm(-h))
    } else {
        Crown::Flat
    }
}

/// The welds of `edges` of `part`, each with its equal legs, the part's bytes unchanged.
fn try_welds(part: &Brep, edges: &[(EdgeId, f64)], h: f64) -> Result<Vec<Weld>, BeadsError> {
    try_welds_on(part, edges, h, &BeadRun::whole())
}

/// [`try_welds`] with spans and ends.
fn try_welds_on(
    part: &Brep,
    edges: &[(EdgeId, f64)],
    h: f64,
    along: &BeadRun,
) -> Result<Vec<Weld>, BeadsError> {
    try_welds_as(part, edges, h, along, OutsideCorner::default())
}

/// [`try_welds_on`] with an outside pair met as `outside` asks.
fn try_welds_as(
    part: &Brep,
    edges: &[(EdgeId, f64)],
    h: f64,
    along: &BeadRun,
    outside: OutsideCorner,
) -> Result<Vec<Weld>, BeadsError> {
    try_welds_in(part, edges, h, along, outside, &Settings::new())
}

/// [`try_welds_as`] under `settings`.
fn try_welds_in(
    part: &Brep,
    edges: &[(EdgeId, f64)],
    h: f64,
    along: &BeadRun,
    outside: OutsideCorner,
    settings: &Settings,
) -> Result<Vec<Weld>, BeadsError> {
    let before = scx_record::encode(part).unwrap();
    let d = doc();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, settings, &mut scratch, &stop, &NoTrace);
    let joints: Vec<BeadJoint> = edges
        .iter()
        .map(|&(edge, l)| BeadJoint::Edge {
            part: 0,
            joint: Joint {
                edge,
                legs: Legs::Distances([mm(l), mm(l)]),
                along: None,
                across: None,
            },
        })
        .collect();
    let r = beads_with(&[part], &joints, crown(h), along, outside, &mut cx);
    assert_eq!(
        scx_record::encode(part).unwrap(),
        before,
        "the part changed"
    );
    r
}

fn class(b: &Brep) -> Class {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The one weld of `edges` (legs `L`) at sagitta `h`: sound, every joint in it; its volume.
fn one_weld(part: &Brep, edges: &[EdgeId], h: f64) -> f64 {
    let js: Vec<_> = edges.iter().map(|&e| (e, L)).collect();
    let ws = try_welds(part, &js, h).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(w.joints(), (0..edges.len()).collect::<Vec<_>>());
    assert_eq!(class(w.body()), Class::Solid);
    volume(w.body())
}

fn near(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-6 * want, "got {got}, want {want}");
}

/// The corner refusal of `r`: its point the origin, why.
fn refused_at_origin(r: Result<Vec<Weld>, BeadsError>) -> CornerWhy {
    match r {
        Err(BeadsError::Corner { at, why, .. }) => {
            assert!((at - Point3::new(0.0, 0.0, 0.0)).length() < 1e-6, "{at:?}");
            why
        }
        other => panic!("{other:?}"),
    }
}

/// Two flat beads in a square inside corner: their sections along the walls, the overlap at
/// the corner (a square pyramid, L^3 / 3) counted once.
#[test]
fn flat_beads_in_a_square_inside_corner_join() {
    let part = inside(90.0);
    let got = one_weld(&part, &joints(&part, 90.0, false), 0.0);
    near(got, 2.0 * FLAT * WALL - fmath::powi(L, 3) / 3.0);
}

/// Three flat beads at a square inside corner, one up the walls' edge: inclusion and
/// exclusion over the beads, each pair's overlap L^3 / 3, all three's L^3 / 4.
#[test]
fn three_flat_beads_at_a_square_inside_corner_join() {
    let part = inside(90.0);
    let got = one_weld(&part, &joints(&part, 90.0, true), 0.0);
    let l3 = fmath::powi(L, 3);
    near(got, FLAT * (2.0 * WALL + HIGH) - l3 + l3 / 4.0);
}

/// Two flat beads in a 60 degree inside corner: each is cut at the other's wall, keeping
/// its section along the wall less the wedge behind the other wall, `cot(theta) L^3 / 6`;
/// they overlap in `L^3 / (3 sin(theta))`.
#[test]
fn flat_beads_in_a_sixty_degree_inside_corner_are_cut_at_the_walls() {
    let theta: f64 = 60.0;
    let part = inside(theta);
    let got = one_weld(&part, &joints(&part, theta, false), 0.0);
    let t = theta.to_radians();
    let each = FLAT * WALL - fmath::powi(L, 3) / (6.0 * fmath::tan(t));
    near(got, 2.0 * each - fmath::powi(L, 3) / (3.0 * fmath::sin(t)));
}

/// Two flat beads round a square outside corner: their sections along the walls and the
/// wrap, the end section turned a quarter turn about the corner's upright (Pappus, the
/// triangle's centroid L / 3 from the axis).
#[test]
fn flat_beads_round_a_square_outside_corner_wrap() {
    let part = outside(90.0);
    let got = one_weld(&part, &joints(&part, 90.0, false), 0.0);
    near(got, 2.0 * FLAT * WALL + FLAT * (L / 3.0) * (PI / 2.0));
}

/// Round a 60 and a 120 degree outside corner the wrap turns 180 degrees less the walls'
/// angle, and every weld is sound. Convex and concave beads wrap too, as in the pin: the
/// wrap's crown is the bead's crown arc turned about the corner.
#[test]
fn beads_wrap_round_outside_corners_at_any_angle() {
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = outside(theta);
        let edges = joints(&part, theta, false);
        let turn = (180.0 - theta).to_radians();
        near(
            one_weld(&part, &edges, 0.0),
            2.0 * FLAT * WALL + FLAT * (L / 3.0) * turn,
        );
        for h in [1.0, -0.5] {
            let r = try_welds(&part, &[(edges[0], L), (edges[1], L)], h);
            assert!(r.is_ok(), "{theta} {h}: {r:?}");
        }
    }
}

/// The crowned wrap's volume by Pappus (#17916, the pin's crowned outside wraps): the wrap is
/// the bead's section, its crown arc included, turned about the corner's upright through
/// `180 - theta` degrees, so round a corner of two beads of legs `L` and sagitta `h` (convex
/// above 0, concave below) it is `2 A WALL + A y turn`, where `A` is the section's area, the
/// right triangle `L^2 / 2` and the crown's segment added or taken away, and `A y` its first
/// moment about the upright (`y` the distance from the wall): the triangle's `L / 3`, and
/// the segment's centroid on the chord's perpendicular bisector, `d = 4 R sin^3(phi / 2) /
/// (3 (phi - sin phi))` from the circle's centre `R - |h|` behind the chord's middle, the
/// middle `L / 2` from the wall, the segment on the root's side where concave.
#[test]
fn crowned_beads_round_an_outside_corner_wrap_by_pappus() {
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = outside(theta);
        let edges = joints(&part, theta, false);
        let turn = (180.0 - theta).to_radians();
        for h in [1.0_f64, 0.4, -0.5, -1.0] {
            let chord = L * 2.0_f64.sqrt();
            let a = h.abs();
            let r = (chord * chord / 4.0 + a * a) / (2.0 * a);
            let phi = 4.0 * fmath::atan(2.0 * a / chord);
            let segment = 0.5 * r * r * (phi - fmath::sin(phi));
            let d =
                4.0 * r * fmath::powi(fmath::sin(phi / 2.0), 3) / (3.0 * (phi - fmath::sin(phi)));
            let offset = (d - (r - a)) / 2.0_f64.sqrt();
            let sign = h.signum();
            let area = FLAT + sign * segment;
            let moment = FLAT * L / 3.0 + sign * segment * (L / 2.0 + sign * offset);
            let want = 2.0 * area * WALL + moment * turn;
            let got = one_weld(&part, &edges, h);
            assert!(
                (got - want).abs() < 1e-6 * want,
                "theta {theta}, h {h}: got {got}, want {want}"
            );
        }
    }
}

/// Convex and concave beads join in inside corners of 60, 90 and 120 degrees, two on the
/// floor or three with one up the walls' edge, and every weld is sound.
#[test]
fn convex_and_concave_beads_join_in_inside_corners() {
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = inside(theta);
        for up in [false, true] {
            let edges = joints(&part, theta, up);
            for h in [1.0, -0.5] {
                assert!(one_weld(&part, &edges, h) > 0.0);
            }
        }
    }
}

/// Beads of different legs round an outside corner wrap (the pin's Q06, its blended
/// revolve): the section blends from one bead's into the other's, the wrap between the two
/// sections' own quarter revolves (`(pi / 2) l^3 / 6` for legs `l`). The Boolean joins the
/// wrap to the beads since its crown's corner on the cap plane, where the section's rim and
/// the axis's meet, is read as both rims (row PF1858).
#[test]
fn different_beads_round_an_outside_corner_blend_their_sections() {
    let part = outside(90.0);
    let e = joints(&part, 90.0, false);
    let r = try_welds(&part, &[(e[0], L), (e[1], 4.0)], 0.0);
    let ws = r.unwrap_or_else(|e| panic!("{e:?}"));
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    let q = PI / 2.0;
    let (lo, hi) = (q * 64.0 / 6.0, q * L * L * L / 6.0);
    let beads = 0.5 * (L * L + 16.0) * WALL;
    let wrap = volume(w.body()) - beads;
    assert!(wrap > lo.min(hi) && wrap < lo.max(hi), "{lo} {wrap} {hi}");
}

/// Unlike beads weld round a corner wherever the part stands, in either order of the beads,
/// for no more than a set work: two edges of its corner piece are two fits of one curve, and the search for
/// their distance had no end from 1,500 mm on (#4074).
#[test]
fn different_beads_round_a_corner_weld_far_from_the_origin() {
    let part = outside(90.0);
    let e = joints(&part, 90.0, false);
    let settings = Settings::new().with_budget(2_000_000);
    for off in [0.0, 1e3, 1e4, 1e6] {
        let mut edit = part.edit();
        let by = Vec3::new(off, -0.7 * off, 0.4 * off);
        let by = Affine::translation(by);
        edit.transform(&by, &doc()).unwrap();
        let put = edit.finish(&doc()).unwrap().0;
        for beads in [[(e[0], L), (e[1], 4.0)], [(e[1], 4.0), (e[0], L)]] {
            let whole = BeadRun::whole();
            let r = try_welds_in(&put, &beads, 0.0, &whole, OutsideCorner::Wrap, &settings);
            let ws = r.unwrap_or_else(|e| panic!("{off}: {e:?}"));
            let [w] = &ws[..] else {
                panic!("{off}: {} welds", ws.len())
            };
            assert_eq!(class(w.body()), Class::Solid, "{off}");
            // the beads and, between them, a corner piece that is more than the smaller bead's
            // quarter turn and less than the larger one's
            let q = PI / 2.0;
            let wrap = volume(w.body()) - 0.5 * (L * L + 16.0) * WALL;
            assert!(
                wrap > q * 64.0 / 6.0 && wrap < q * L * L * L / 6.0,
                "{off}: {wrap}"
            );
        }
    }
}

/// The flat welds of `edges` (legs `L`) of `part` over `spans` with `ends`: one weld, every
/// joint in it, sound; its volume.
fn spanned(part: &Brep, edges: &[EdgeId], spans: &[(f64, f64)], ends: [BeadEnd; 2]) -> f64 {
    let run = BeadRun::new(spans, ends).unwrap();
    let js: Vec<_> = edges.iter().map(|&e| (e, L)).collect();
    let ws = try_welds_on(part, &js, 0.0, &run).unwrap_or_else(|e| panic!("{ends:?}: {e:?}"));
    let [w] = &ws[..] else {
        panic!("{ends:?}: {} welds", ws.len())
    };
    assert_eq!(w.joints(), (0..edges.len()).collect::<Vec<_>>());
    assert_eq!(class(w.body()), Class::Solid, "{ends:?}");
    volume(w.body())
}

/// What one shaped end takes from a flat bead (the pin's `end_loss`): a lone bead along the
/// first wall of a square inside corner, its one span a quarter of the wall from each end
/// (no corner), has two free ends. A taper's is two thirds of the section over the bead's
/// height `L / sqrt 2` (closed form).
fn end_loss(end: BeadEnd) -> f64 {
    let part = inside(90.0);
    let edge = joints(&part, 90.0, false)[0];
    let spans = [(0.25, 0.75)];
    let square = spanned(&part, &[edge], &spans, [BeadEnd::Square; 2]);
    let shaped = spanned(&part, &[edge], &spans, [end; 2]);
    let loss = (square - shaped) / 2.0;
    if end == BeadEnd::Taper {
        let want = FLAT * (2.0 / 3.0) * L / f64::sqrt(2.0);
        assert!((loss - want).abs() < 1e-5 * want, "{loss} {want}");
    }
    loss
}

/// The pin's `spans_that_reach_a_corner_join_it_square_and_shape_the_free_ends` (Q286),
/// square: spans 0..0.4 and 0.6..1 of each wall (the same from either end of the edge) both
/// reach the vertex, and the corner is joined as without spans. In a square inside corner
/// the beads overlap by `L^3 / 3` at the vertex; round a square outside corner the wrap adds
/// its quarter turn to the beads.
#[test]
fn spans_that_reach_a_corner_join_it_square() {
    let spans = [(0.0, 0.4), (0.6, 1.0)];
    for outer in [true, false] {
        let part = if outer { outside(90.0) } else { inside(90.0) };
        let edges = joints(&part, 90.0, false);
        near(
            spanned(&part, &edges, &spans, [BeadEnd::Square; 2]),
            reach_square(outer),
        );
    }
}

/// The square weld of [`spans_that_reach_a_corner_join_it_square`], inside or outside.
fn reach_square(outer: bool) -> f64 {
    let along = 0.8 * WALL;
    if outer {
        2.0 * FLAT * along + FLAT * (L / 3.0) * (PI / 2.0)
    } else {
        2.0 * FLAT * along - fmath::powi(L, 3) / 3.0
    }
}

/// The same spans tapered (the pin's Q286): the shaped ends go on the chain's free ends
/// only, three of each bead's four span ends, each bead square at the corner. Round a square
/// outside corner every tapered end's zone lies clear of the other bead, so the tapered weld
/// is the square one less six ends' loss ([`end_loss`]), not eight; in a square inside
/// corner it is sound and smaller (a free end's zone there reaches into the other bead).
/// The tapered zones' bottom faces lie in the floor beside the beads' own bottoms, so each
/// bead's seam between them crosses the other's in the floor with no wall across it (PF1876:
/// the stage-2 span end on the boundary names the crossing).
#[test]
fn spans_that_reach_a_corner_shape_only_the_free_ends() {
    let spans = [(0.0, 0.4), (0.6, 1.0)];
    for outer in [true, false] {
        let part = if outer { outside(90.0) } else { inside(90.0) };
        let edges = joints(&part, 90.0, false);
        let square = reach_square(outer);
        let got = spanned(&part, &edges, &spans, [BeadEnd::Taper; 2]);
        if outer {
            near(got, square - 6.0 * end_loss(BeadEnd::Taper));
        } else {
            assert!(got > 0.0 && got < square, "{got} {square}");
        }
    }
}

/// The taper's loss at a free end ([`end_loss`]) is two thirds of the section over the
/// bead's height, a closed form: the lone bead needs no Boolean.
#[test]
fn a_free_tapered_end_takes_two_thirds_of_its_zone() {
    end_loss(BeadEnd::Taper);
}

/// The pin's `spans_short_of_a_corner_leave_free_ends_and_unite_the_beads` (Q286): spans
/// that reach no vertex make no corner, each bead's ends free with the run's shape, the
/// beads united as they are (one weld); before, refused at the vertex. The one span a quarter
/// of the wall from each end: in a square inside corner the two square beads still overlap
/// where both lie within `L` of both walls, `x, y` in `[4.5, 5]`, under `min(5 - x, 5 - y)`:
/// `0.5^3 / 3`. Tapered, the beads are built sound and smaller (the pin's test).
#[test]
fn spans_short_of_a_corner_leave_free_ends_and_unite_the_beads() {
    let part = inside(90.0);
    let edges = joints(&part, 90.0, false);
    let spans = [(0.25, 0.75)];
    let square = spanned(&part, &edges, &spans, [BeadEnd::Square; 2]);
    near(
        square,
        2.0 * FLAT * 0.5 * WALL - fmath::powi(0.25 * WALL - L, 3).abs() / 3.0,
    );
    let tapered = spanned(&part, &edges, &spans, [BeadEnd::Taper; 2]);
    assert!(tapered > 0.0 && tapered < square, "{tapered} {square}");
}

/// Below 90 degrees each bead is cut at the other's wall over spans that reach the corner:
/// over 0..0.49 and 0.51..1 of each wall (the same from either end of the edge) the 60
/// degree corner's closed form holds on the spans' lengths (each bead less the wedge behind
/// the other wall, `cot(theta) L^3 / 6`, the two overlapping in `L^3 / (3 sin(theta))`; the
/// overlap reaches `1.5 L / sin(theta)` = 8.66 along each wall, inside the spans' 8.82). A
/// span there no longer than its part behind the other's wall (0..0.05 and 0.95..1, each 0.9
/// long) stops short of its other end, past which nothing of the bead runs, so the cut is
/// refused at the corner as the pin's `corner_beads` refuses it ([`CornerWhy::Spans`]).
#[test]
fn spans_at_a_corner_below_ninety_degrees_are_cut_or_refused_when_too_short() {
    let theta: f64 = 60.0;
    let part = inside(theta);
    let edges = joints(&part, theta, false);
    let t = theta.to_radians();
    let each = FLAT * 0.98 * WALL - fmath::powi(L, 3) / (6.0 * fmath::tan(t));
    near(
        spanned(
            &part,
            &edges,
            &[(0.0, 0.49), (0.51, 1.0)],
            [BeadEnd::Square; 2],
        ),
        2.0 * each - fmath::powi(L, 3) / (3.0 * fmath::sin(t)),
    );
    let short = BeadRun::new(&[(0.0, 0.05), (0.95, 1.0)], [BeadEnd::Square; 2]).unwrap();
    let r = try_welds_on(&part, &[(edges[0], L), (edges[1], L)], 0.0, &short);
    assert_eq!(refused_at_origin(r), CornerWhy::Spans);
}

/// A D-shaped boss: a straight edge and an arc sharing both end vertices, each vertex its
/// own corner.
#[test]
fn two_edges_sharing_both_vertices_take_each_corner_from_its_vertex() {
    let part = curved_walls(vec![
        line((-8.0, 0.0), (8.0, 0.0)),
        Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(8.0, 0.0),
            end: Point2::new(-8.0, 0.0),
            sense: Sense::Forward,
        },
    ]);
    let edges = [pick(&part, [0.0, 0.0, 0.0]), pick(&part, [0.0, 8.0, 0.0])];
    assert!(one_weld(&part, &edges, 0.0) > 0.0);
}

/// At a tangent line-to-arc vertex the two beads' ends already coincide: a smooth run-on,
/// not an outside corner with a wrap of no turn. The two beads share their square end face
/// and are joined by a union, flat, convex and concave alike (row PF1035: the union of two
/// beads sharing a square end face; the tube tee's joint that first showed it is one bead).
#[test]
fn a_tangent_line_and_arc_join_without_a_corner_piece() {
    let part = curved_walls(vec![
        Segment::Arc {
            centre: Point2::new(10.0, 0.0),
            start: Point2::new(15.0, 0.0),
            end: Point2::new(10.0, 5.0),
            sense: Sense::Forward,
        },
        line((10.0, 5.0), (-10.0, 5.0)),
        line((-10.0, 5.0), (-10.0, -5.0)),
        line((-10.0, -5.0), (15.0, -5.0)),
        line((15.0, -5.0), (15.0, 0.0)),
    ]);
    let edges = [pick(&part, [0.0, 5.0, 0.0]), pick(&part, [13.5, 3.5, 0.0])];
    assert_ne!(edges[0], edges[1], "the two tangent joint edges");
    for h in [0.0, 1.0, -0.5] {
        assert!(one_weld(&part, &edges, h) > 0.0, "{h}");
    }
}

/// A rectangular boss with a bead all round its foot: each corner a quarter-turn wrap, so
/// the ring is the section along the perimeter plus one whole turn of it (Pappus).
#[test]
fn a_rectangular_boss_takes_a_bead_all_round() {
    let (a, b) = (8.0, 5.0);
    let part = walls(&[(-a, -b), (a, -b), (a, b), (-a, b)]);
    let edges = [
        pick(&part, [0.0, -b, 0.0]),
        pick(&part, [a, 0.0, 0.0]),
        pick(&part, [0.0, b, 0.0]),
        pick(&part, [-a, 0.0, 0.0]),
    ];
    let got = one_weld(&part, &edges, 0.0);
    near(got, FLAT * 4.0 * (a + b) + FLAT * (L / 3.0) * 2.0 * PI);
}

/// Inside a U of three walls the middle bead has a square inside corner at each end: three
/// beads along the U's inner walls, two corner overlaps of `L^3 / 3`.
#[test]
fn a_bead_with_an_inside_corner_at_each_end_joins_both() {
    let part = walls(&[
        (-10.0, -8.0),
        (10.0, -8.0),
        (10.0, 8.0),
        (6.0, 8.0),
        (6.0, -4.0),
        (-6.0, -4.0),
        (-6.0, 8.0),
        (-10.0, 8.0),
    ]);
    let edges = [
        pick(&part, [6.0, 2.0, 0.0]),
        pick(&part, [0.0, -4.0, 0.0]),
        pick(&part, [-6.0, 2.0, 0.0]),
    ];
    let got = one_weld(&part, &edges, 0.0);
    near(got, FLAT * 3.0 * 12.0 - 2.0 * fmath::powi(L, 3) / 3.0);
}

/// Beads round a pocket's floor along its four walls (SolidCraft's
/// `a_weld_that_runs_closed_round_its_joint_gets_the_all_around_mark`): one weld closed on itself,
/// each corner an inside one, so four sections along the walls less the four overlaps of
/// `L^3 / 3`.
#[test]
fn beads_round_a_pocket_s_floor_close_in_one_weld() {
    let square = |a: f64, at: f64, height: f64| {
        let r = [(-a, -a), (a, -a), (a, a), (-a, a)];
        let f = Frame::new(Point3::new(0.0, 0.0, at), Vec3::Z, Vec3::X).unwrap();
        prism(
            (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
            &f,
            height,
        )
    };
    let (half, d) = (15.0, doc());
    let part = boolean(
        &square(30.0, -8.0, 20.0),
        &square(half, 0.0, 13.0),
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let edges = [[half, 0.0], [0.0, half], [-half, 0.0], [0.0, -half]]
        .map(|[x, y]| pick(&part, [x, y, 0.0]));
    let got = one_weld(&part, &edges, 0.0);
    near(got, 4.0 * FLAT * 2.0 * half - 4.0 * fmath::powi(L, 3) / 3.0);
}

/// A bead that meets no other is its own weld beside the corner's: here the one along the
/// first wall's outer face, `WALL + THICK` long.
#[test]
fn a_bead_away_from_the_corner_is_built_with_the_others() {
    let part = inside(90.0);
    let mut edges = joints(&part, 90.0, false);
    edges.push(pick(&part, [WALL / 2.0, -THICK, 0.0]));
    let js: Vec<_> = edges.iter().map(|&e| (e, L)).collect();
    let ws = try_welds(&part, &js, 0.0).unwrap();
    let [corner, away] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(*corner.joints(), [0, 1]);
    assert_eq!(*away.joints(), [2]);
    for w in &ws {
        assert_eq!(class(w.body()), Class::Solid);
    }
    near(
        volume(corner.body()),
        2.0 * FLAT * WALL - fmath::powi(L, 3) / 3.0,
    );
    near(volume(away.body()), FLAT * (WALL + THICK));
}

/// Flat beads of different legs in a 60 degree inside corner, picked in both orders: each
/// is cut at the other's wall by a block sized from its own legs. Bead `i` keeps `l_i^2 / 2`
/// along the wall less `cot(theta) l_i^3 / 6`; they overlap in
/// `(lb la^2 / 2 - la^3 / 6) / sin(theta)` for `la <= lb`.
#[test]
fn beads_of_different_legs_below_ninety_degrees_are_cut_by_their_own_size() {
    let theta: f64 = 60.0;
    let t = theta.to_radians();
    let (la, lb) = (2.0_f64, 5.0_f64);
    let each = |l: f64| l * l / 2.0 * WALL - fmath::powi(l, 3) / (6.0 * fmath::tan(t));
    let want =
        each(la) + each(lb) - (lb * la * la / 2.0 - fmath::powi(la, 3) / 6.0) / fmath::sin(t);
    let part = inside(theta);
    let e = joints(&part, theta, false);
    for js in [[(e[0], la), (e[1], lb)], [(e[1], lb), (e[0], la)]] {
        let ws = try_welds(&part, &js, 0.0).unwrap();
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        near(volume(w.body()), want);
    }
}

/// Round an outside corner a wall curved in its section is refused at the corner, though
/// it stands upright at its bead's foot: the foot is not over the root, so the wall leans
/// out over its bead there, and the part's corner, cut from the wrap behind both walls'
/// planes (the pin's `corner_wedge`), needs plane walls. The part lies on its side: the floor is the
/// plane y = 0, the first joint runs along z, the second along x. The first wall is a
/// cylinder of radius 10 along its joint, its bead's foot `L^2 / 20` off the floor's normal
/// through the root; the second wall is the block's flat end, square to the floor.
#[test]
fn a_wall_curved_in_its_section_at_an_outside_corner_is_refused() {
    let radius = 10.0_f64;
    let across = radius - L * L / (2.0 * radius);
    let rise = (radius * radius - across * across).sqrt();
    let top = 2.0 * rise;
    let block = prism(
        vec![
            line((0.0, 0.0), (WALL, 0.0)),
            line((WALL, 0.0), (WALL, top)),
            line((WALL, top), (0.0, top)),
            Segment::Arc {
                centre: Point2::new(across, rise),
                start: Point2::new(0.0, top),
                end: Point2::new(0.0, 0.0),
                sense: Sense::Forward,
            },
        ],
        &up(),
        WALL,
    );
    let f = Frame::new(Point3::new(0.0, -4.0, 0.0), Vec3::Y, Vec3::Z).unwrap();
    let r = [(-25.0, -25.0), (25.0, -25.0), (25.0, 25.0), (-25.0, 25.0)];
    let floor = prism(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        &f,
        4.0,
    );
    let part = union(&floor, &block);
    let edges = [
        pick(&part, [0.0, 0.0, WALL / 2.0]),
        pick(&part, [WALL / 2.0, 0.0, 0.0]),
    ];
    assert_ne!(edges[0], edges[1], "the two joints at the corner");
    let why = refused_at_origin(try_welds(&part, &[(edges[0], L), (edges[1], L)], 0.0));
    assert_eq!(why, CornerWhy::WallNotPlane);
}

/// A third bead at an outside corner can only be on the walls' outer edge there: refused,
/// the part unchanged.
#[test]
fn a_third_bead_at_an_outside_corner_is_refused() {
    let part = outside(90.0);
    let js: Vec<_> = joints(&part, 90.0, true)
        .into_iter()
        .map(|e| (e, L))
        .collect();
    let r = try_welds(&part, &js, 0.0);
    assert!(r.is_err(), "{r:?}");
}

/// An edge listed twice at a corner is refused as listed twice, not as a corner: one bead,
/// not two in one place.
#[test]
fn an_edge_listed_twice_at_a_corner_is_refused_as_listed_twice() {
    let part = inside(90.0);
    let e = joints(&part, 90.0, false);
    let r = try_welds(&part, &[(e[0], L), (e[1], L), (e[0], L)], 0.0);
    assert!(
        matches!(r, Err(BeadsError::TwiceListed { part: 0, edge }) if edge == e[0]),
        "{r:?}"
    );
}

/// The flat beads round the outside corner of walls leaning by `lean` (see
/// [`outside_leaning`]): the corner's refusal, or the one weld's volume.
fn leaning(lean: (f64, f64)) -> Result<f64, CornerWhy> {
    let part = outside_leaning(lean);
    let e = joints(&part, 90.0, false);
    match try_welds(&part, &[(e[0], L), (e[1], L)], 0.0) {
        Ok(ws) => {
            let [w] = &ws[..] else {
                panic!("{} welds", ws.len())
            };
            assert_eq!(class(w.body()), Class::Solid);
            Ok(volume(w.body()))
        }
        Err(BeadsError::Corner { at, why, .. }) => {
            assert!((at - Point3::new(0.0, 0.0, 0.0)).length() < 1e-6, "{at:?}");
            Err(why)
        }
        Err(other) => panic!("{lean:?}: {other:?}"),
    }
}

/// Round an outside corner a wall leaning within the fit tolerance (the pin's
/// `a_wall_leaning_within_the_fit_tolerance_builds_flat_round_an_outside_corner`): the wall
/// along y leans 0.0012 rad out over its bead, so its bead's foot is `L sin` of that, 0.006
/// mm, off the floor's normal through the root, within the fit tolerance (0.01 mm). The
/// corner is built, the part unchanged ([`try_welds`] checks it). Both walls run to 30, past
/// the floor's edge at 25, so each bead is 25 long. The beads and the wrap are the square
/// corner's to the lean: a section's change is at most `lean * L` of its legs, so the volume
/// is the square corner's closed form within `1e-3`. The same holds up to the tolerance, at
/// 0.002 (a foot 0.01 off).
#[test]
fn a_wall_leaning_within_the_fit_tolerance_builds_flat_round_an_outside_corner() {
    let square = 2.0 * FLAT * 25.0 + FLAT * (L / 3.0) * (PI / 2.0);
    for lean in [(0.0, 0.0), (0.0012, 0.0), (0.0, 0.0012), (0.002, 0.0)] {
        let got = leaning(lean).unwrap_or_else(|why| panic!("{lean:?}: {why:?}"));
        assert!(
            (got - square).abs() <= 1e-3 * square,
            "{lean:?}: {got} {square}"
        );
    }
}

/// Round an outside corner a wall leaning away from its bead past the fit tolerance, at 0.05
/// (its foot `L sin`, 0.25 mm, back), is refused at the corner as `LeansAway`, the part
/// unchanged: the wrap's section would reach behind its axis (the pin's `wrap_piece`).
#[test]
fn a_wall_leaning_away_at_an_outside_corner_is_refused() {
    for lean in [(-0.05, 0.0), (0.0, -0.05)] {
        assert_eq!(leaning(lean), Err(CornerWhy::LeansAway), "{lean:?}");
    }
}

/// Two walls each leaning 0.0012 out over their beads, within the fit tolerance alone
/// (0.006) and together past it (0.012), wrap round the outside corner (the pin checks
/// each wall's lean, not their sum): each section turned meets the other within the fit,
/// so the wrap is the plain revolve, and the volume is the square corner's to the lean
/// (`1e-3`, as `a_wall_leaning_within_the_fit_tolerance_builds_flat_round_an_outside_corner`).
#[test]
fn two_walls_leaning_alike_within_the_fit_wrap_round_an_outside_corner() {
    let square = 2.0 * FLAT * 25.0 + FLAT * (L / 3.0) * (PI / 2.0);
    let got = leaning((0.0012, 0.0012)).unwrap_or_else(|why| panic!("{why:?}"));
    assert!((got - square).abs() <= 1e-3 * square, "{got} {square}");
}

/// A wall leaning out over its bead past the fit tolerance, at 0.003 (its foot 0.015 mm
/// out), wraps round the outside corner with the part's corner cut from the wrap behind
/// both walls' planes (the pin's `corner_wedge`) and the lean told (`Leaning`): the volume
/// is the square corner's to the lean. The Boolean joins the blended wrap to the beads
/// since PF1856 and PF1859 (row PF1858).
#[test]
fn a_wall_leaning_out_past_the_fit_wraps_with_the_corner_cut() {
    let square = 2.0 * FLAT * 25.0 + FLAT * (L / 3.0) * (PI / 2.0);
    let got = leaning((0.003, 0.0)).unwrap_or_else(|why| panic!("{why:?}"));
    assert!((got - square).abs() <= 1e-3 * square, "{got} {square}");
}

/// `part` with its face on the plane `x = 0` through the origin's corner (the wall across
/// the lean of [`outside_leaning`], leaning along `-x`) written as the NURBS image of its
/// plane over the face's box, as some exporters write planes, raised to degree 2 both ways
/// and the net's middle point moved `off` along the plane's normal (0: exactly flat). The
/// face's edges are the net's border, so they stay; the middle of the face moves `off / 4`
/// (the middle basis functions are `1/2` there), the most anywhere.
fn nurbs_wall(part: &Brep, off: f64) -> Brep {
    use std::sync::Arc;
    let doc = doc();
    let mut draft = part.clone().into_draft();
    let mut written = 0;
    for f in part.faces() {
        let Surface::Plane(pl) = f.surface() else {
            continue;
        };
        let n = pl.frame().z().as_vec();
        let o = pl.frame().origin();
        if n.x.abs() < 0.9 || (Point3::new(0.0, 0.0, 0.0) - o).dot(n).abs() > 1e-9 {
            continue;
        }
        let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let image = image
            .elevate(ParamAxis::U, 1)
            .unwrap()
            .elevate(ParamAxis::V, 1)
            .unwrap();
        let mut net = image.points().clone();
        let middle = &mut net.row_mut(1).unwrap()[1];
        *middle = [
            middle[0] + n.x * off,
            middle[1] + n.y * off,
            middle[2] + n.z * off,
        ];
        draft.face_mut(f.id()).unwrap().surface =
            Surface::Nurbs(Arc::new(image.with_points(net).unwrap()));
        written += 1;
    }
    assert_eq!(written, 1, "the leaning wall's one face");
    draft.finish(&doc).unwrap().0
}

/// The pin's `CornerEnd::flat` in `wrap_piece`: round an outside corner a wall leaning out
/// past the fit (0.003, as `a_wall_leaning_out_past_the_fit_wraps_with_the_corner_cut`) is
/// cut behind both walls' planes, so each wall must be flat. The leaning wall written as a
/// NURBS surface bent 0.025 mm off its plane in its middle (2.5 times the weld's fit; see
/// [`nurbs_wall`]) is not flat and is refused as `WallNotPlane`; bent 0.0025 (a quarter of
/// the fit) or written as its plane's exact image it is proved flat within the fit and is
/// not refused for it.
#[test]
fn a_leaning_wall_written_as_nurbs_is_flat_only_within_the_fit() {
    let part = outside_leaning((0.003, 0.0));
    let e = joints(&part, 90.0, false);
    let bent = nurbs_wall(&part, 0.1);
    let why = refused_at_origin(try_welds(&bent, &[(e[0], L), (e[1], L)], 0.0));
    assert_eq!(why, CornerWhy::WallNotPlane);
    for off in [0.0, 0.01] {
        let flat = nurbs_wall(&part, off);
        let r = try_welds(&flat, &[(e[0], L), (e[1], L)], 0.0);
        assert!(
            !matches!(
                r,
                Err(BeadsError::Corner {
                    why: CornerWhy::WallNotPlane,
                    ..
                })
            ),
            "{off}: {r:?}"
        );
    }
}

/// The leaning wall of `a_wall_leaning_out_past_the_fit_wraps_with_the_corner_cut` written
/// as its plane's exact NURBS image wraps as the plane does: the square corner's volume to
/// the lean.
#[test]
fn a_leaning_wall_written_as_nurbs_wraps_as_its_plane() {
    let square = 2.0 * FLAT * 25.0 + FLAT * (L / 3.0) * (PI / 2.0);
    let part = nurbs_wall(&outside_leaning((0.003, 0.0)), 0.0);
    let e = joints(&part, 90.0, false);
    let ws = try_welds(&part, &[(e[0], L), (e[1], L)], 0.0).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    let got = volume(w.body());
    assert!((got - square).abs() <= 1e-3 * square, "{got} {square}");
}

/// In an inside corner below 90 degrees a wall leaning off square to the floor is refused at
/// the vertex as `WallNotSquare`: the block that cuts each bead at the other's wall is sized
/// for a square wall. The walls lean along -x: the wall along x stays upright, the wall along
/// 60 degrees leans, 0.05 (its bead's foot 0.25 mm off the normal through the root). Upright
/// walls, the same part, are built (`flat_beads_in_a_sixty_degree_inside_corner_are_cut_at_the_walls`).
#[test]
fn a_wall_off_square_at_an_inside_corner_below_ninety_degrees_is_refused() {
    let part = leaning_walls(&inside_plan(60.0), (0.05, 0.0));
    let e = joints(&part, 60.0, false);
    let why = refused_at_origin(try_welds(&part, &[(e[0], L), (e[1], L)], 0.0));
    assert_eq!(why, CornerWhy::WallNotSquare);
    let part = leaning_walls(&inside_plan(60.0), (0.0, 0.0));
    let e = joints(&part, 60.0, false);
    try_welds(&part, &[(e[0], L), (e[1], L)], 0.0).unwrap();
}

/// Pin T31 `beads_round_an_outside_corner_mitre_when_asked` (Q03): two beads round an
/// outside corner mitred to a sharp point when asked, at 60, 90 and 120 degrees, flat,
/// convex and concave: one sound weld, the part unchanged. Flat, each bead is carried past
/// the vertex and kept where its run past it is at most `s cot(θ / 2)` (`s` the distance from
/// its wall): `cot(θ / 2) L³ / 6` over its section, so `2 FLAT WALL + cot(θ / 2) L³ / 3`.
#[test]
fn beads_round_an_outside_corner_mitre_when_asked() {
    assert_eq!(OutsideCorner::default(), OutsideCorner::Wrap);
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = outside(theta);
        let edges = joints(&part, theta, false);
        for h in [0.0, 1.0, -0.5] {
            let js: Vec<_> = edges.iter().map(|&e| (e, L)).collect();
            let ws = try_welds_as(&part, &js, h, &BeadRun::whole(), OutsideCorner::Mitre)
                .unwrap_or_else(|e| panic!("{theta} h {h}: {e:?}"));
            let [w] = &ws[..] else {
                panic!("{theta} h {h}: {} welds", ws.len())
            };
            assert_eq!(w.joints(), vec![0, 1], "{theta} h {h}");
            assert_eq!(class(w.body()), Class::Solid, "{theta} h {h}");
            let got = volume(w.body());
            if h == 0.0 {
                let want =
                    2.0 * FLAT * WALL + L * L * L / (3.0 * fmath::tan((theta / 2.0).to_radians()));
                near(got, want);
            } else {
                assert!(got > 0.0, "{theta} h {h}");
            }
        }
    }
}

/// Two beads of different legs round an outside corner can't be mitred, whichever is the larger one; the
/// same two wrap.
#[test]
fn beads_of_different_legs_round_an_outside_corner_are_not_mitred() {
    for theta in [60.0_f64, 90.0, 120.0] {
        let part = outside(theta);
        let edges = joints(&part, theta, false);
        for legs in [[L, 1.5 * L], [1.5 * L, L]] {
            let js: Vec<_> = edges.iter().copied().zip(legs).collect();
            let welds = |met| try_welds_as(&part, &js, 0.0, &BeadRun::whole(), met);
            let why = refused_at_origin(welds(OutsideCorner::Mitre));
            assert_eq!(why, CornerWhy::LegsDiffer, "{theta} {legs:?}");
            assert_eq!(
                welds(OutsideCorner::Wrap).unwrap().len(),
                1,
                "{theta} {legs:?}"
            );
        }
    }
}

/// Mitred, two walls may lean by less than the fit together. A crowned bead's section widens the gap
/// between the two past the fit where a flat one's stays within it.
#[test]
fn a_crowned_mitre_at_a_wall_that_just_leans_misses_the_other_section() {
    let part = outside_leaning((0.00197, 0.0));
    let e = joints(&part, 90.0, false);
    let js = [(e[0], L), (e[1], L)];
    let mitred = |h| try_welds_as(&part, &js, h, &BeadRun::whole(), OutsideCorner::Mitre);
    assert_eq!(mitred(0.0).unwrap().len(), 1);
    assert_eq!(refused_at_origin(mitred(1.0)), CornerWhy::TurnedGap);
}

/// A block's corner on top of a rod: the floor is the rod, no plane to turn about, wrapped or mitred.
#[test]
fn an_outside_corner_on_a_round_floor_is_refused() {
    let radius = 40.0;
    let d = doc();
    let at = Frame::new(Point3::new(-25.0, 0.0, -radius), Vec3::X, Vec3::Z).unwrap();
    let rod = scx_make::cylinder(&at, mm(radius), mm(50.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let foot = Frame::new(Point3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let ring = [(0.0, 0.0), (15.0, 0.0), (15.0, 12.0), (0.0, 12.0)];
    let block = prism(
        (0..4).map(|i| line(ring[i], ring[(i + 1) % 4])).collect(),
        &foot,
        22.0,
    );
    let part = union(&rod, &block);
    let along = |y: f64| [0.0, y, (radius * radius - y * y).sqrt() - radius];
    let edges = [pick(&part, [7.0, 0.0, 0.0]), pick(&part, along(6.0))];
    assert_ne!(edges[0], edges[1], "the two joints at the corner");
    for met in [OutsideCorner::Wrap, OutsideCorner::Mitre] {
        let js = edges.map(|e| (e, 2.0));
        let why = refused_at_origin(try_welds_as(&part, &js, 0.0, &BeadRun::whole(), met));
        assert_eq!(why, CornerWhy::FloorNotPlane, "{met:?}");
    }
}

/// Pin T27 `beads_round_lapped_bars_cross_at_the_corners_and_run_through`: one flat bar
/// lapped across another (one body). The four beads round the lap, two above the joint (the
/// top bar's sides on the lower bar's face) and two below (the lower bar's sides on the top
/// bar's face), meet two at each corner of the lap sharing no face: they cross there, each
/// running through whole, joined as they are, so the weld is the four prisms,
/// `4 L² / 2 · 20` (they touch only at the corners).
#[test]
fn beads_round_lapped_bars_cross_at_the_corners_and_run_through() {
    let rect = |x0: f64, y0: f64, dx: f64, dy: f64| {
        let r = [(x0, y0), (x0 + dx, y0), (x0 + dx, y0 + dy), (x0, y0 + dy)];
        (0..4)
            .map(|i| line(r[i], r[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let low = prism(rect(-50.0, -10.0, 100.0, 20.0), &at(0.0), 10.0);
    let top = prism(rect(-10.0, -50.0, 20.0, 100.0), &at(10.0), 10.0);
    let bars = union(&low, &top);
    let leg = 4.0;
    let js: Vec<_> = [
        [10.0, 0.0, 10.0],
        [-10.0, 0.0, 10.0],
        [0.0, 10.0, 10.0],
        [0.0, -10.0, 10.0],
    ]
    .iter()
    .map(|&q| (pick(&bars, q), leg))
    .collect();
    let ws = try_welds(&bars, &js, 0.0).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(w.joints(), vec![0, 1, 2, 3]);
    assert_eq!(class(w.body()), Class::Solid);
    assert_eq!(w.body().faces().count(), 20, "four beads of five faces");
    near(volume(w.body()), 4.0 * leg * leg / 2.0 * 20.0);
}

// Corners on curved walls (the pin's T29): a rod (a tube's outside) standing on the floor,
// and a gusset `GAP` off its axis (its faces y = GAP and y = GAP + THICK, from inside the
// rod out to x = 30). On the gusset's near side the two beads meet at `acos(GAP / ROD)`,
// 60 degrees: below 90 degrees each runs into the other's wall, the gusset's bead into the
// rod and the rod's bead into the gusset, and each is cut there: at the gusset's plane, and
// at the rod's own cylinder.

/// The rod's radius (mm).
const ROD: f64 = 10.0;
/// How far the gusset's near face lies off the rod's axis (mm).
const GAP: f64 = 5.0;

/// A rod of radius `ROD`, 30 high, standing on the floor at `(x, 0)`, its seam toward +x.
fn rod_at(x: f64) -> Brep {
    let d = doc();
    let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    scx_make::cylinder(&f, mm(ROD), mm(30.0), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

/// An 80 x 80 x 4 floor (its top z = 0), the rod on the origin and the gusset, as one part.
fn rod_and_gusset() -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, -4.0), Vec3::Z, Vec3::X).unwrap();
    let r = [(-40.0, -40.0), (40.0, -40.0), (40.0, 40.0), (-40.0, 40.0)];
    let plate = prism(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        &f,
        4.0,
    );
    let g = [
        (0.0, GAP),
        (30.0, GAP),
        (30.0, GAP + THICK),
        (0.0, GAP + THICK),
    ];
    let gusset = prism(
        (0..4).map(|i| line(g[i], g[(i + 1) % 4])).collect(),
        &up(),
        HIGH,
    );
    union(&union(&plate, &rod_at(0.0)), &gusset)
}

/// The point of the rod's foot at `angle` radians from x.
fn on_rod(angle: f64) -> [f64; 3] {
    let (s, c) = fmath::sin_cos(angle);
    [ROD * c, ROD * s, 0.0]
}

/// Whether `p` lies inside a rod about the vertical through `(x, 0)`, deeper than `e`.
fn in_rod(p: Point3, x: f64, e: f64) -> bool {
    fmath::hypot(p.x - x, p.y) < ROD - e && p.z > e
}

/// The weld's vertices lie in no wall deeper than `1e-6` (a bead not cut at a wall it runs
/// into has its end section's toe there), nor below the floor.
fn clear_of(weld: &Brep, inside: &dyn Fn(Point3, f64) -> bool) {
    for v in weld.vertices() {
        let p = v.point();
        assert!(
            !inside(p, 1e-6) && p.z > -1e-6,
            "a vertex of the weld in a wall: {p:?}"
        );
    }
}

/// A bead in a corner below 90 degrees against a rod is cut at the rod's own cylinder, and
/// the rod's bead at the gusset's plane (the pin's T29). The rod's foot is split by its seam
/// (at x) 5.2 mm from the corner, less than the rod's bead's part behind the gusset: that
/// part runs on into the next piece of the foot, cut as well. Flat, convex and concave:
/// sound, the part unchanged, the weld clear of the part.
#[test]
fn beads_in_a_corner_below_ninety_degrees_against_a_rod_are_cut_at_its_cylinder() {
    let part = rod_and_gusset();
    let cx = (ROD * ROD - GAP * GAP).sqrt();
    let edges = [
        pick(&part, [cx + 8.0, GAP, 0.0]),
        pick(&part, on_rod(fmath::atan2(GAP, cx) - 0.4)),
        pick(&part, on_rod(-0.4)),
    ];
    let inside = |p: Point3, e: f64| {
        let gusset = p.x > e
            && p.x < 30.0 - e
            && p.y > GAP + e
            && p.y < GAP + THICK - e
            && p.z > e
            && p.z < HIGH - e;
        in_rod(p, 0.0, e) || gusset
    };
    for h in [0.0, 1.0, -0.5] {
        let ws = try_welds(&part, &edges.map(|e| (e, L)), h).unwrap();
        for w in &ws {
            assert_eq!(class(w.body()), Class::Solid, "h {h}");
            clear_of(w.body(), &inside);
        }
    }
}

/// Two rods standing on the floor, overlapping (centres 16 apart, radius 10): the air
/// between them at their crossing is a corner of 74 degrees, both walls curved. Each bead is
/// cut at the other's cylinder (the pin's T29): sound, the part unchanged, the weld clear.
#[test]
fn beads_in_a_corner_between_two_rods_are_cut_at_each_other() {
    let f = Frame::new(Point3::new(0.0, 0.0, -4.0), Vec3::Z, Vec3::X).unwrap();
    let r = [(-40.0, -40.0), (40.0, -40.0), (40.0, 40.0), (-40.0, 40.0)];
    let plate = prism(
        (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
        &f,
        4.0,
    );
    let part = union(&union(&plate, &rod_at(-8.0)), &rod_at(8.0));
    let edges = [
        pick(&part, [-8.0, -ROD, 0.0]),
        pick(&part, [8.0, -ROD, 0.0]),
    ];
    let ws = try_welds(&part, &edges.map(|e| (e, L)), 0.0).unwrap();
    for w in &ws {
        assert_eq!(class(w.body()), Class::Solid);
        clear_of(w.body(), &|p, e| in_rod(p, -8.0, e) || in_rod(p, 8.0, e));
    }
}

/// A rod's bead no longer than the bound on its part behind the gusset's wall (only the
/// piece of the foot up to the seam named, 5.2 mm, against `lead / sin` = 6.9 mm at legs 6)
/// is refused at the corner, the part unchanged (the pin's T29). The bound is a plane's, so
/// the refusal is conservative, as the pin's.
#[test]
fn a_rod_s_bead_no_longer_than_its_part_behind_the_gusset_is_refused_at_the_corner() {
    let part = rod_and_gusset();
    let cx = (ROD * ROD - GAP * GAP).sqrt();
    let edges = [
        (pick(&part, [cx + 8.0, GAP, 0.0]), 6.0),
        (pick(&part, on_rod(fmath::atan2(GAP, cx) - 0.4)), 6.0),
    ];
    match try_welds(&part, &edges, 0.0) {
        Err(BeadsError::Corner { at, why, .. }) => {
            assert!((at - Point3::new(cx, GAP, 0.0)).length() < 1e-6, "{at:?}");
            assert_eq!(why, CornerWhy::TooShort);
        }
        other => panic!("{other:?}"),
    }
}

/// The pin's `a_tube_coped_to_a_saddle_is_read_beside_a_plate_on_the_same_base` (#35311): a
/// tube coped by an off-axis ball (its end a saddle curve, as a frame member's) standing on a
/// 60 x 60 x 5 base beside an 8 mm plate: its curved edges are read, not refused, and are no
/// contact; the plate's four foot edges still are. The pin's fix reads the edge's own curve
/// with its tolerance; scx's edges own their curves, so this holds as it stood.
#[test]
fn a_tube_coped_to_a_saddle_is_read_beside_a_plate_on_the_same_base() {
    use scx_bodyq::{edges_on_faces, side_edges};
    let at = |o: [f64; 3]| Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    let d = doc();
    let mut cx = PlainCx::new();
    let block = |o: [f64; 3], s: [f64; 3]| {
        let r = [(0.0, 0.0), (s[0], 0.0), (s[0], s[1]), (0.0, s[1])];
        prism(
            (0..4).map(|i| line(r[i], r[(i + 1) % 4])).collect(),
            &at(o),
            s[2],
        )
    };
    let base = block([-30.0, -30.0, -5.0], [60.0, 60.0, 5.0]);
    let plate = block([-4.0, -20.0, 0.0], [8.0, 40.0, 40.0]);
    let tube = scx_make::cylinder(&at([18.0, 0.0, 0.0]), mm(8.0), mm(30.0), &mut cx.cx(&d))
        .unwrap()
        .body;
    let ball = scx_make::sphere(&at([18.0, 9.0, 34.0]), mm(10.0), &mut cx.cx(&d))
        .unwrap()
        .body;
    let tube = boolean(&tube, &ball, BooleanOp::Subtract, &mut cx.cx(&d))
        .unwrap()
        .body;
    let mut on = |edges: &Brep| {
        let sides = side_edges(edges, mm(1e-6), &mut cx.cx(&d)).unwrap();
        edges_on_faces(&base, &sides, mm(5.0), mm(1e-6), &mut cx.cx(&d)).unwrap()
    };
    assert!(on(&tube).is_empty(), "a round tube has no straight foot");
    assert_eq!(on(&plate).len(), 4);
}

/// Row PF9329: a D post (half a disc of radius 15 on its chord) welded all round at its foot.
/// The wrap at each end of the chord is a cone whose last ruling is the arc's bead's own end,
/// from the floor to the cone's apex. The weld is its section along the arc and the chord, and
/// the two wraps, a quarter turn each: the section's centroid is `l / 3` out from the walls
/// (Pappus). The arc's bead is a net, so the volume is held to 1e-5 (2.4e-6 off as built).
#[test]
fn flat_beads_all_round_a_d_post_wrap_at_every_size() {
    const R: f64 = 15.0;
    let chord = line((-R, 0.0), (R, 0.0));
    let arc = Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: Point2::new(R, 0.0),
        end: Point2::new(-R, 0.0),
        sense: Sense::Forward,
    };
    let part = curved_walls(vec![chord, arc]);
    let feet = [pick(&part, [0.0, 0.0, 0.0]), pick(&part, [0.0, R, 0.0])];
    for throat in [2.0, 2.5, 2.8, 3.0, 3.5] {
        let l = throat * core::f64::consts::SQRT_2;
        let ws = try_welds(&part, &feet.map(|e| (e, l)), 0.0)
            .unwrap_or_else(|e| panic!("throat {throat}: {e}"));
        let [w] = &ws[..] else {
            panic!("throat {throat}: {} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid, "throat {throat}");
        let want = l * l / 2.0 * (PI * R + 2.0 * R + 2.0 * PI * l / 3.0);
        let got = volume(w.body());
        assert!(
            (got - want).abs() < 1e-5 * want,
            "throat {throat}: {got} against {want}"
        );
    }
}

/// The flat welds of `edges` of `part`, each with its equal legs, over `along`, every outside
/// corner met as `outside` says for it, the part's bytes unchanged.
fn try_welds_at(
    part: &Brep,
    edges: &[(EdgeId, f64)],
    along: &BeadRun,
    outside: &OutsideCorners,
) -> Result<Welds, BeadsError> {
    let before = scx_record::encode(part).unwrap();
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let joints: Vec<BeadJoint> = edges
        .iter()
        .map(|&(edge, l)| BeadJoint::Edge {
            part: 0,
            joint: Joint {
                edge,
                legs: Legs::Distances([mm(l), mm(l)]),
                along: None,
                across: None,
            },
        })
        .collect();
    let r = beads_at(&[part], &joints, Crown::Flat, along, outside, &mut cx);
    assert_eq!(
        scx_record::encode(part).unwrap(),
        before,
        "the part changed"
    );
    r
}

/// The plate of issue 3417, 40 x 25 standing on the floor, with its four joints of legs 3.
fn plate() -> (Brep, Vec<(EdgeId, f64)>) {
    let part = walls(&[(-20.0, -12.5), (20.0, -12.5), (20.0, 12.5), (-20.0, 12.5)]);
    let edges = [
        [0.0, -12.5, 0.0],
        [20.0, 0.0, 0.0],
        [0.0, 12.5, 0.0],
        [-20.0, 0.0, 0.0],
    ]
    .map(|q| (pick(&part, q), 3.0));
    (part, edges.to_vec())
}

/// The plate's corners by x, then y.
const PLATE: [(f64, f64); 4] = [(-20.0, -12.5), (-20.0, 12.5), (20.0, -12.5), (20.0, 12.5)];

/// A place on the floor.
fn at(p: (f64, f64)) -> Point3 {
    Point3::new(p.0, p.1, 0.0)
}

/// `picked` corners met as `how`, the others as `all`.
fn choices(all: OutsideCorner, picked: &[(f64, f64)], how: OutsideCorner) -> OutsideCorners {
    OutsideCorners {
        all,
        at: picked.iter().map(|&p| (at(p), how)).collect(),
    }
}

/// A plate welded all round with legs of 3, its corners picked one by one (issue 3417).
/// Wrapped, the weld is the section `3^2 / 2` along the perimeter of 130 and four quarter turns
/// of it, one cone of `pi 3^3 / 3`. A mitred corner has `3^3 / 3` (two beads carried on by 3 and
/// cut on the diagonal, `3^3 / 6` each) in place of its quarter `pi 3^3 / 12`. None, one, two
/// opposite and all four mitred, picked out of wrapped ones and left over from mitred ones: one
/// sound weld, every corner read back in its place.
#[test]
fn a_plate_s_corners_are_met_as_each_is_asked() {
    let (part, edges) = plate();
    let wrapped = 4.5 * 130.0 + 9.0 * PI;
    let more = 9.0 - 27.0 * PI / 12.0;
    for mitred in [
        &[][..],
        &[PLATE[3]][..],
        &[PLATE[0], PLATE[3]][..],
        &PLATE[..],
    ] {
        let rest: Vec<(f64, f64)> = PLATE.into_iter().filter(|p| !mitred.contains(p)).collect();
        for outside in [
            choices(OutsideCorner::Wrap, mitred, OutsideCorner::Mitre),
            choices(OutsideCorner::Mitre, &rest, OutsideCorner::Wrap),
        ] {
            let got = try_welds_at(&part, &edges, &BeadRun::whole(), &outside).unwrap();
            let [w] = &got.welds[..] else {
                panic!("{outside:?}: {} welds", got.welds.len())
            };
            assert_eq!(w.joints(), vec![0, 1, 2, 3], "{outside:?}");
            assert_eq!(class(w.body()), Class::Solid, "{outside:?}");
            let count = f64::from(u32::try_from(mitred.len()).unwrap());
            near(volume(w.body()), wrapped + count * more);
            assert_eq!(got.corners.len(), 4, "{outside:?}");
            for (read, p) in got.corners.iter().zip(PLATE) {
                assert!(read.at.distance(at(p)) < 1e-9, "{:?} {p:?}", read.at);
                let how = if mitred.contains(&p) {
                    OutsideCorner::Mitre
                } else {
                    OutsideCorner::Wrap
                };
                assert_eq!(read.how, how, "{p:?}");
                assert!(read.mitre_builds, "{p:?}");
            }
        }
    }
}

/// One choice for all through `beads_at` gives `beads_with`'s welds, in their bytes.
#[test]
fn one_choice_for_all_gives_the_same_bytes() {
    let (part, edges) = plate();
    for how in [OutsideCorner::Wrap, OutsideCorner::Mitre] {
        let all = try_welds_as(&part, &edges, 0.0, &BeadRun::whole(), how).unwrap();
        let got = try_welds_at(&part, &edges, &BeadRun::whole(), &how.into()).unwrap();
        let bytes = |ws: &[Weld]| -> Vec<_> {
            ws.iter()
                .map(|w| scx_record::encode(w.body()).unwrap())
                .collect()
        };
        assert_eq!(bytes(&all), bytes(&got.welds), "{how:?}");
    }
}

/// A place is a corner's within 0.01 mm. One further off is refused, and so is a corner named
/// twice, by one choice or two, and a place of no outside corner: the middle of a joint, an
/// inside corner, an outside corner the beads' spans stop short of.
#[test]
fn a_choice_that_names_no_corner_of_its_own_is_refused() {
    let (part, edges) = plate();
    let whole = BeadRun::whole();
    let mitre = |picked: &[(f64, f64)]| choices(OutsideCorner::Wrap, picked, OutsideCorner::Mitre);
    let near_by = mitre(&[(20.0, 12.509)]);
    let got = try_welds_at(&part, &edges, &whole, &near_by).unwrap();
    assert_eq!(got.corners[3].how, OutsideCorner::Mitre);

    let none =
        |part: &Brep, edges: &[(EdgeId, f64)], along: &BeadRun, p: (f64, f64)| match try_welds_at(
            part,
            edges,
            along,
            &mitre(&[p]),
        ) {
            Err(BeadsError::NoOutsideCorner { at: got }) => assert_eq!(got, at(p)),
            other => panic!("{p:?}: {other:?}"),
        };
    none(&part, &edges, &whole, (20.0, 12.511));
    none(&part, &edges, &whole, (0.0, 12.5));
    let short = BeadRun::new(&[(0.2, 0.8)], [BeadEnd::Square; 2]).unwrap();
    none(&part, &edges, &short, (20.0, 12.5));
    let within = inside(90.0);
    let js: Vec<_> = joints(&within, 90.0, false)
        .iter()
        .map(|&e| (e, L))
        .collect();
    none(&within, &js, &whole, (0.0, 0.0));

    for second in [OutsideCorner::Mitre, OutsideCorner::Wrap] {
        let mut twice = mitre(&[PLATE[3]]);
        twice.at.push((at(PLATE[3]), second));
        match try_welds_at(&part, &edges, &whole, &twice) {
            Err(BeadsError::ChosenTwice { at: got }) => {
                assert!(got.distance(at(PLATE[3])) < 1e-9);
            }
            other => panic!("{second:?}: {other:?}"),
        }
    }
}

/// A corner cut off by 0.015 mm has two outside corners that far apart. A place within 0.01 mm of
/// both names neither, whichever is nearer; at the outer end of one it names that one.
#[test]
fn a_choice_between_two_corners_is_refused() {
    let c = 0.015 / 2.0_f64.sqrt();
    let part = walls(&[
        (-20.0, -12.5),
        (0.0, -12.5),
        (0.0, -c),
        (-c, 0.0),
        (-20.0, 0.0),
    ]);
    let edges = [
        [0.0, -6.0, 0.0],
        [-0.5 * c, -0.5 * c, 0.0],
        [-10.0, 0.0, 0.0],
    ]
    .map(|q| (pick(&part, q), 3.0));
    let whole = BeadRun::whole();
    let ask = |p| {
        let one = choices(OutsideCorner::Wrap, &[p], OutsideCorner::Wrap);
        try_welds_at(&part, &edges, &whole, &one)
    };
    for t in [0.4, 0.5, 0.6] {
        let p = (-t * c, (t - 1.0) * c);
        match ask(p) {
            Err(BeadsError::BetweenCorners { at: got }) => assert_eq!(got, at(p)),
            other => panic!("{t}: {other:?}"),
        }
    }
    // also where the mitre asked would be refused at both, their legs differing
    let uneven = [(edges[0].0, 3.0), (edges[1].0, 2.0), (edges[2].0, 3.0)];
    let p = (-0.5 * c, -0.5 * c);
    let one = choices(OutsideCorner::Wrap, &[p], OutsideCorner::Mitre);
    match try_welds_at(&part, &uneven, &whole, &one) {
        Err(BeadsError::BetweenCorners { at: got }) => assert_eq!(got, at(p)),
        other => panic!("{other:?}"),
    }
    // no longer a question of the place: 0.007 past the first corner is 0.0206 from the other
    assert!(!matches!(
        ask((0.0, -c - 0.007)),
        Err(BeadsError::BetweenCorners { .. } | BeadsError::NoOutsideCorner { .. })
    ));
}

/// Where a mitre does not build the corner says so and is wrapped: beads of legs 5 and 4, and
/// beads on a wall that leans. A mitre asked there is refused as it is for the whole weld.
#[test]
fn a_corner_where_no_mitre_builds_says_so() {
    let square = outside(90.0);
    let e = joints(&square, 90.0, false);
    let leaning = outside_leaning((0.05, 0.0));
    let f = joints(&leaning, 90.0, false);
    for (part, js, why) in [
        (&square, [(e[0], L), (e[1], 4.0)], CornerWhy::LegsDiffer),
        (&leaning, [(f[0], L), (f[1], L)], CornerWhy::WallNotSquare),
    ] {
        let whole = BeadRun::whole();
        let got = try_welds_at(part, &js, &whole, &OutsideCorners::default()).unwrap();
        let [read] = got.corners[..] else {
            panic!("{why:?}: {} corners", got.corners.len())
        };
        assert_eq!(read.how, OutsideCorner::Wrap, "{why:?}");
        assert!(!read.mitre_builds, "{why:?}");
        let mitre = choices(OutsideCorner::Wrap, &[(0.0, 0.0)], OutsideCorner::Mitre);
        match try_welds_at(part, &js, &whole, &mitre) {
            Err(BeadsError::Corner { why: got, .. }) => assert_eq!(got, why),
            other => panic!("{why:?}: {other:?}"),
        }
    }
}

/// What is refused does not depend on the order the choices are given in, nor on whether the
/// mitre asked could be built: a corner of legs 5 and 4 named twice, by either choice first; of
/// two corners named twice, and of two places without a corner, the least by x, then y.
#[test]
fn the_order_of_the_choices_changes_no_refusal() {
    let (wrap, mitre) = (OutsideCorner::Wrap, OutsideCorner::Mitre);
    let whole = BeadRun::whole();
    let square = outside(90.0);
    let e = joints(&square, 90.0, false);
    let uneven = [(e[0], L), (e[1], 4.0)];
    let (part, even) = plate();
    let both = |part: &Brep, js: &[(EdgeId, f64)], list: &[((f64, f64), OutsideCorner)]| {
        let mut at: Vec<_> = list.iter().map(|&(p, how)| (at(p), how)).collect();
        let mut ask = || {
            let outside = OutsideCorners {
                all: wrap,
                at: at.clone(),
            };
            at.reverse();
            try_welds_at(part, js, &whole, &outside).unwrap_err()
        };
        let (one, other) = (ask(), ask());
        assert_eq!(format!("{one:?}"), format!("{other:?}"));
        one
    };
    let o = (0.0, 0.0);
    for second in [wrap, mitre] {
        let got = both(&square, &uneven, &[(o, mitre), (o, second)]);
        assert!(
            matches!(got, BeadsError::ChosenTwice { at: p } if p == at(o)),
            "{got:?}"
        );
    }
    let [low, _, _, high] = PLATE;
    let twice = [(high, wrap), (low, wrap), (high, mitre), (low, mitre)];
    let got = both(&part, &even, &twice);
    assert!(
        matches!(got, BeadsError::ChosenTwice { at: p } if p == at(low)),
        "{got:?}"
    );
    let got = both(&part, &even, &[((3.0, 1.0), wrap), ((-3.0, 1.0), mitre)]);
    assert!(
        matches!(got, BeadsError::NoOutsideCorner { at: p } if p == at((-3.0, 1.0))),
        "{got:?}"
    );
}

/// A place that is not finite is refused by name before any other, in either order: beside a
/// place of no corner, a corner named twice, and other such places, of which the least by x,
/// then y, then z is named (what is not a number after infinity). A place given with either sign
/// of zero is one place, named alike.
#[test]
fn a_place_that_is_not_finite_is_refused_in_any_order() {
    let (part, edges) = plate();
    let whole = BeadRun::whole();
    let named = |places: &[Point3]| {
        let ask = |list: Vec<Point3>| {
            let at = list.into_iter().map(|p| (p, OutsideCorner::Mitre));
            let outside = OutsideCorners {
                all: OutsideCorner::Wrap,
                at: at.collect(),
            };
            match try_welds_at(&part, &edges, &whole, &outside).unwrap_err() {
                BeadsError::NoOutsideCorner { at } => format!("{at:?}"),
                other => panic!("{places:?}: {other:?}"),
            }
        };
        let one = ask(places.to_vec());
        assert_eq!(one, ask(places.iter().rev().copied().collect()));
        one
    };
    let p = Point3::new;
    let is = |q: Point3| format!("{q:?}");
    let (nan, inf) = (f64::NAN, f64::INFINITY);
    let (off, corner) = (p(-110.0, 3.0, 0.0), at(PLATE[3]));
    for odd in [
        p(nan, 3.0, 0.0),
        p(inf, 3.0, 0.0),
        p(-inf, 3.0, 0.0),
        p(20.0, nan, 0.0),
        p(20.0, 12.5, inf),
    ] {
        assert_eq!(named(&[odd]), is(odd));
        assert_eq!(named(&[odd, off]), is(odd));
        assert_eq!(named(&[corner, odd, corner]), is(odd));
    }
    let (first, second) = (p(inf, 3.0, 0.0), p(nan, 1.0, 0.0));
    assert_eq!(named(&[second, off, first]), is(first));
    assert_eq!(named(&[p(nan, 3.0, 0.0), second]), is(second));
    let zeros = [p(-0.0, 3.0, 0.0), p(0.0, 3.0, -0.0)];
    assert_eq!(named(&zeros), is(p(0.0, 3.0, 0.0)));
}

/// Matching the places is paid for: one for each corner, each choice and each corner near a
/// choice. The plate's four corners and `n` places far from them take `4 + n`, the same four and
/// one at a corner 6; one less is refused as run out, and a stop as the stop.
#[test]
fn matching_the_places_is_paid_for_and_stops() {
    let (part, edges) = plate();
    let joints: Vec<BeadJoint> = edges
        .iter()
        .map(|&(edge, l)| BeadJoint::Edge {
            part: 0,
            joint: Joint {
                edge,
                legs: Legs::Distances([mm(l), mm(l)]),
                along: None,
                across: None,
            },
        })
        .collect();
    let ask = |grant: u64, stop: &Stop, picked: &[(f64, f64)]| {
        let d = doc();
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, stop, &NoTrace);
        let outside = choices(OutsideCorner::Wrap, picked, OutsideCorner::Mitre);
        let whole = BeadRun::whole();
        beads_at(&[&part], &joints, Crown::Flat, &whole, &outside, &mut cx).unwrap_err()
    };
    let far = |n: u32| -> Vec<(f64, f64)> { (0..n).map(|i| (f64::from(i), 3.0)).collect() };
    for (picked, takes) in [(far(10), 14), (far(40), 44), (vec![PLATE[3]], 6)] {
        let short = ask(takes - 1, &Stop::new(), &picked);
        assert!(
            matches!(short, BeadsError::Exhausted(_)),
            "{takes}: {short:?}"
        );
        // the matching is through, and the beads run out in their turn
        let through = ask(takes, &Stop::new(), &picked);
        assert!(
            !matches!(through, BeadsError::Exhausted(_)),
            "{takes}: {through:?}"
        );
        let stop = Stop::new();
        stop.set();
        let stopped = ask(takes, &stop, &picked);
        assert!(
            matches!(stopped, BeadsError::Stopped),
            "{takes}: {stopped:?}"
        );
    }
}

/// Beads of legs 5 and 4 round a square outside corner, on the part as it lies and turned to 24
/// other places: always the same weld. Read off a turned part the corner is 90 degrees or a
/// rounding past it, and the blend between the two beads does not take another shape for that.
#[test]
fn beads_of_different_legs_wrap_alike_however_the_part_lies() {
    let part = outside(90.0);
    let e = joints(&part, 90.0, false);
    let js = [(e[0], L), (e[1], 4.0)];
    let size = |part: &Brep| {
        let ws = try_welds(part, &js, 0.0).unwrap();
        let [w] = &ws[..] else {
            panic!("{} welds", ws.len())
        };
        assert_eq!(class(w.body()), Class::Solid);
        volume(w.body())
    };
    let want = size(&part);
    for n in 1..=24 {
        let turn = Affine::rotation(
            Point3::new(1.0, 2.0, -3.0),
            Vec3::new(0.3, -1.0, 0.8),
            0.12 * f64::from(n),
        )
        .unwrap();
        let mut edit = part.edit();
        edit.transform(&turn, &doc()).unwrap();
        // the turned part keeps its edges' ids
        near(size(&edit.finish(&doc()).unwrap().0), want);
    }
}

/// The blend of a flat bead's triangle of legs `a` into that of legs `b` over a quarter turn about
/// the corner's line: its toe on the floor is the rational quadratic of `(a, 0)`, `(m, m)`,
/// `(0, b)` with `m` the mean and the middle weight `cos 45`, its height on the line that of `a`,
/// `m`, `b`, and the volume `1/6` of the integral of `height (x dy - y dx)`.
fn blended_corner(a: f64, b: f64) -> f64 {
    let m = 0.5 * (a + b);
    let at = |t: f64| {
        let k = [
            (1.0 - t) * (1.0 - t),
            2.0 * t * (1.0 - t) * core::f64::consts::FRAC_1_SQRT_2,
            t * t,
        ];
        let w = k[0] + k[1] + k[2];
        [
            (a * k[0] + m * k[1]) / w,
            (m * k[1] + b * k[2]) / w,
            (a * k[0] + m * k[1] + b * k[2]) / w,
        ]
    };
    let n = 100_000;
    (0..n)
        .map(|i| {
            let [p, q] = [0.0, 1.0].map(|k| at((f64::from(i) + k) / f64::from(n)));
            (p[0] * q[1] - p[1] * q[0]) * 0.5 * (p[2] + q[2]) / 6.0
        })
        .sum()
}

/// Two beads whose legs differ by just more than the fit of 0.01 mm blend into one another round a
/// square corner, in either order, as the part lies and turned. The corner piece's face then ends
/// on a side as short as that difference, and the join of the pieces was refused there.
#[test]
fn beads_of_nearly_the_same_legs_blend_round_a_square_corner() {
    let part = outside(90.0);
    let e = joints(&part, 90.0, false);
    let turned = |axis: Vec3, by: f64| {
        let turn = Affine::rotation(Point3::new(1.0, 2.0, -3.0), axis, by).unwrap();
        let mut edit = part.edit();
        edit.transform(&turn, &doc()).unwrap();
        // the turned part keeps its edges' ids
        edit.finish(&doc()).unwrap().0
    };
    let places = [
        part.clone(),
        turned(Vec3::Z, 0.6131),
        turned(Vec3::new(0.3, -1.0, 0.8), 1.32),
    ];
    for gap in [0.01, 0.010_001, 0.0101, 0.011, 0.015] {
        let (a, b) = (L, L - gap);
        let want = WALL * (a * a + b * b) / 2.0 + blended_corner(a, b);
        for (i, part) in places.iter().enumerate() {
            for js in [[(e[0], a), (e[1], b)], [(e[1], b), (e[0], a)]] {
                let what = format!("{gap} at place {i}, {js:?}");
                let ws = try_welds(part, &js, 0.0).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                let [w] = &ws[..] else {
                    panic!("{what}: {} welds", ws.len())
                };
                assert_eq!(class(w.body()), Class::Solid, "{what}");
                let got = volume(w.body());
                assert!((got - want).abs() < 1e-9 * want, "{what}: {got} {want}");
            }
        }
    }
}
