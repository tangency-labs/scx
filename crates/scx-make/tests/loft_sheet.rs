// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09: `solidcore-ops/tests/sweep.rs`, the
// `a_loft_sheet_*` tests.
// Changes: ported to scx's calls; areas, the refusals' names, open sections that need matching
// and the cases past the pin's are new.
//! Lofted sheets (`PF123`): the columns, seams and traces the pin's tests hold, and the areas.
//! Flat and developable sheets are held to closed forms, the others to the area of the exact
//! parametrisation, integrated here.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Finding, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    DraftMiss, End, Loft, LoftEnd, LoftError, LoftRefusal, LoftSheet, MAX_SECTION_CURVES, Section,
    SectionCurve, loft, loft_open, loft_sheet, loft_sheet_with_ends,
};
use scx_make::{Made, MakeError, PatchSide, Span};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;

type P = [f64; 3];

fn p(a: P) -> Point3 {
    Point3::from_array(a)
}

fn line(a: P, b: P) -> PatchSide {
    let c = Line::new(p(a), p(b) - p(a)).unwrap();
    PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

/// The line through the points, one curve from each to the next.
fn open(at: &[P]) -> Vec<PatchSide> {
    at.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn ring(at: &[P]) -> Vec<PatchSide> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// The square of side `s` from `(x, y)` at `z`.
fn square(x: f64, y: f64, s: f64, z: f64) -> Vec<PatchSide> {
    ring(&[[x, y, z], [x + s, y, z], [x + s, y + s, z], [x, y + s, z]])
}

/// Two lines over x from 0 to 5 to 10.
fn two(y: P, z: f64) -> Vec<PatchSide> {
    open(&[[0.0, y[0], z], [5.0, y[1], z], [10.0, y[2], z]])
}

/// The arc about the z axis at `z`.
fn arc(r: f64, z: f64, a: f64, b: f64) -> PatchSide {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let c = Circle::new(frame.unwrap(), Length::from_mm(r), Sense::Forward).unwrap();
    PatchSide::new(Curve::Circle(c), Extent1d::new(a, b).unwrap())
}

fn spline(degree: usize, knots: &[f64], at: &[P]) -> PatchSide {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    let c = NurbsCurve::new(knots, at.to_vec(), None).unwrap();
    let on = Extent1d::new(c.knots()[0], c.knots()[c.knots().len() - 1]).unwrap();
    PatchSide::new(Curve::Nurbs(c.into()), on)
}

#[track_caller]
fn made(sections: &[Vec<PatchSide>], degree: usize, scope: Scope) -> Made<LoftSheet> {
    let m = loft_sheet(
        sections,
        degree,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body, scope);
    m
}

#[track_caller]
fn clean(b: &Brep, scope: Scope) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), scope).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
}

fn refusal(r: Result<Made<LoftSheet>, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

fn refused(sections: &[Vec<PatchSide>], degree: usize) -> LoftRefusal {
    refusal(loft_sheet(
        sections,
        degree,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    ))
}

/// Faces, edges that bound something and vertices, and the free edges.
fn counts(b: &Brep) -> ([usize; 3], usize) {
    let edges = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed));
    let free = edges.clone().filter(|e| e.uses().len() == 1).count();
    ([b.faces().len(), edges.count(), b.vertices().len()], free)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want, "{got} vs {want}");
}

/// Each face's sources as the pin numbers them: curve `k` of section `s` is `s n + k`.
fn traced(m: &Made<LoftSheet>, n: usize) -> Vec<Vec<usize>> {
    let faces = m.faces.faces.iter();
    faces
        .map(|f| f.sources.iter().map(|s| s.section * n + s.curve).collect())
        .collect()
}

fn planes(b: &Brep) -> usize {
    let faces = b.faces();
    faces
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// The sheet through `sections`, its counts and its area; a solid's caps are not in it.
#[track_caller]
fn held(
    sections: &[Vec<PatchSide>],
    degree: usize,
    want: ([usize; 3], usize),
    flat: usize,
    a: f64,
) -> Made<LoftSheet> {
    let m = made(sections, degree, Scope::Full);
    assert_eq!(counts(&m.body), want);
    assert_eq!(planes(&m.body), flat);
    near(area_of(&m.body), a, 1e-9);
    m
}

/// Three sections of two lines each, kinked between them and bent across.
fn columns() -> [Vec<PatchSide>; 3] {
    [
        two([0.0, 0.0, 0.0], 0.0),
        two([1.0, 6.0, 3.0], 5.0),
        two([0.0, 2.0, 0.0], 10.0),
    ]
}

/// The pin's `a_loft_sheet_s_columns_share_their_seams`.
#[test]
fn a_sheet_s_columns_share_their_seams() {
    let m = held(&columns(), 2, ([2, 7, 6], 6), 0, 144.9825342005579);
    assert_eq!(traced(&m, 2), [[0, 2, 4], [1, 3, 5]]);
    for (k, f) in m.faces.faces.iter().enumerate() {
        let face = m.body.face(f.face).unwrap();
        let (low, high) = face.loops().flat_map(scx_brep::Loop::uses).fold(
            (f64::INFINITY, f64::NEG_INFINITY),
            |(low, high), u| {
                let x = u.start().point().x;
                (low.min(x), high.max(x))
            },
        );
        let from = 5.0 * k as f64;
        assert!((low - from).abs() < 1e-9 && (high - from - 5.0).abs() < 1e-9);
    }
    // Degree 3 is degree 2 through three sections, and degree 1 creases at the middle one.
    held(&columns(), 3, ([2, 7, 6], 6), 0, 144.9825342005579);
    let m = held(&columns(), 1, ([4, 12, 9], 8), 0, 135.54146527144073);
    assert_eq!(traced(&m, 2), [[0, 2, 4], [0, 2, 4], [1, 3, 5], [1, 3, 5]]);
}

/// The pin's `a_loft_sheet_face_across_columns_is_traced_to_each`, and the same over curves
/// whose lengths differ.
#[test]
fn a_face_across_columns_is_traced_to_each() {
    let uneven = |z: f64| open(&[[0.0, 0.0, z], [3.0, 0.0, z], [10.0, 0.0, z]]);
    for sections in [
        [two([0.0; 3], 0.0), two([0.0; 3], 5.0)],
        [uneven(0.0), uneven(5.0)],
        [uneven(0.0), two([0.0; 3], 5.0)],
    ] {
        let m = held(&sections, 1, ([1, 4, 4], 4), 1, 50.0);
        assert_eq!(traced(&m, 2), [[0, 1, 2, 3]]);
    }
}

fn waisted() -> [Vec<PatchSide>; 3] {
    [
        square(0.0, 0.0, 10.0, 0.0),
        square(1.0, 1.0, 8.0, 5.0),
        square(0.0, 0.0, 10.0, 10.0),
    ]
}

/// The pin's `a_loft_sheet_through_closed_sections_is_a_band`. At degree 1 the walls are eight
/// trapezia.
#[test]
fn a_sheet_through_closed_sections_is_a_band() {
    let m = held(&waisted(), 2, ([4, 12, 8], 8), 0, 356.25160234013526);
    assert_eq!(
        traced(&m, 4),
        [[0, 4, 8], [1, 5, 9], [2, 6, 10], [3, 7, 11]]
    );
    let walls = 8.0 * 9.0 * 26f64.sqrt();
    held(&waisted(), 1, ([8, 20, 12], 8), 8, walls);
}

/// The pin's `a_loft_sheet_to_a_turned_square_is_a_band`: each face has one side of each
/// section, every side once.
#[test]
fn a_sheet_to_a_turned_square_is_a_band() {
    let diamond = ring(&[
        [5.0, 0.0, 5.0],
        [10.0, 5.0, 5.0],
        [5.0, 10.0, 5.0],
        [0.0, 5.0, 5.0],
    ]);
    let sections = [square(0.0, 0.0, 10.0, 0.0), diamond];
    let m = held(&sections, 1, ([4, 12, 8], 8), 0, 180.1424437593631);
    assert_eq!(traced(&m, 4), [[0, 4], [1, 5], [2, 6], [3, 7]]);
}

/// The pin's `a_loft_sheet_refuses_bad_sections`, and every other refusal.
#[test]
fn bad_sections_are_refused() {
    let [a, b, c] = columns();
    let one = vec![line([0.0, 0.0, 5.0], [10.0, 0.0, 5.0])];
    let dot = |q: P| spline(1, &[0.0, 0.0, 1.0, 1.0], &[q, q]);
    assert_eq!(
        refused(std::slice::from_ref(&a), 1),
        LoftRefusal::TooFewSections { count: 1 }
    );
    assert_eq!(
        refused(&[a.clone(), one.clone()], 1),
        LoftRefusal::Count {
            section: 1,
            count: 1
        }
    );
    assert_eq!(
        refused(&[vec![], vec![]], 1),
        LoftRefusal::Count {
            section: 0,
            count: 0
        }
    );
    for degree in [0, 4] {
        assert_eq!(
            refused(&[a.clone(), b.clone()], degree),
            LoftRefusal::Degree { degree }
        );
    }
    let many = vec![one[0].clone(); MAX_SECTION_CURVES / 2 + 1];
    assert_eq!(
        refused(&[many.clone(), many], 1),
        LoftRefusal::TooManyCurves {
            count: MAX_SECTION_CURVES + 2
        }
    );
    let gap = vec![
        line([0.0, 0.0, 5.0], [5.0, 0.0, 5.0]),
        line([6.0, 0.0, 5.0], [10.0, 0.0, 5.0]),
    ];
    assert_eq!(
        refused(&[a.clone(), gap], 1),
        LoftRefusal::Gap {
            section: 1,
            curve: 0
        }
    );
    let short = vec![b[0].clone(), dot([5.0, 6.0, 5.0])];
    assert_eq!(
        refused(&[a.clone(), short], 1),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 1
        }
    );
    assert_eq!(
        refused(&[a.clone(), a.clone()], 1),
        LoftRefusal::SectionsTogether { section: 1 }
    );
    let circle = vec![arc(5.0, 0.0, 0.0, TAU)];
    assert_eq!(
        refused(&[circle.clone(), one.clone()], 1),
        LoftRefusal::Mixed { section: 1 }
    );
    // A closed parabola arc whose weight doubles round it, and one whose weights are equal.
    let drop = |w: [f64; 4], z: f64| {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let at = vec![[0.0, 0.0, z], [9.0, 0.0, z], [0.0, 9.0, z], [0.0, 0.0, z]];
        let c = NurbsCurve::new(knots, at, Some(w.to_vec())).unwrap();
        let on = Extent1d::new(0.0, 1.0).unwrap();
        vec![PatchSide::new(Curve::Nurbs(c.into()), on)]
    };
    assert_eq!(
        refused(&[drop([1.0; 4], 0.0), drop([1.0, 1.0, 1.0, 2.0], 5.0)], 1),
        LoftRefusal::Seam { section: 1 }
    );
    // A section that runs against the other: the pin builds it (bug:loft-sheet-crosses-itself).
    let back = vec![line([10.0, 0.0, 5.0], [0.0, 0.0, 5.0])];
    let forward = vec![line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])];
    assert!(matches!(
        refused(&[forward, back], 1),
        LoftRefusal::Folded { .. }
    ));
    // A point between two sections.
    assert_eq!(
        refused(&[a, vec![dot([5.0, 5.0, 5.0]); 2], c], 2),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 0
        }
    );
}

/// Straight prisms: a wall the sections run straight across is one plane, even at degree 1.
#[test]
fn flat_walls_are_planes() {
    for heights in [vec![0.0, 10.0], vec![0.0, 5.0, 10.0], vec![0.0, 2.0, 10.0]] {
        let s: Vec<_> = heights.iter().map(|&z| square(0.0, 0.0, 10.0, z)).collect();
        held(&s, 1, ([4, 12, 8], 8), 4, 400.0);
    }
    // A flat wall with curved sides is a plane with those sides.
    let wave = |y: f64| {
        let at = [
            [0.0, y, 0.0],
            [3.0, y + 1.0, 0.0],
            [7.0, y - 1.0, 0.0],
            [10.0, y, 0.0],
        ];
        vec![spline(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &at)]
    };
    held(&[wave(0.0), wave(8.0)], 1, ([1, 4, 4], 4), 1, 80.0);
}

/// A closed section that runs backwards is turned round, and one that is turned round or not
/// parallel to the one before is started where it lies nearest; a parallel one that starts
/// elsewhere is kept, so its walls twist (the pin's rule).
#[test]
fn closed_sections_are_turned_and_restarted() {
    let a = square(0.0, 0.0, 10.0, 0.0);
    let against = |at: [P; 4]| [a.clone(), ring(&at)];
    let back = against([
        [0.0, 0.0, 10.0],
        [0.0, 10.0, 10.0],
        [10.0, 10.0, 10.0],
        [10.0, 0.0, 10.0],
    ]);
    let m = held(&back, 1, ([4, 12, 8], 8), 4, 400.0);
    assert_eq!(traced(&m, 4), [[0, 7], [1, 6], [2, 5], [3, 4]]);
    let later = against([
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
        [0.0, 0.0, 10.0],
    ]);
    let m = held(&later, 1, ([4, 12, 8], 8), 0, 360.2848875187262);
    assert_eq!(traced(&m, 4), [[0, 4], [1, 5], [2, 6], [3, 7]]);
    // The square turned upright beside it, however it starts and runs.
    let [p, q, r, s] = [
        [20.0, 0.0, 10.0],
        [20.0, 10.0, 10.0],
        [20.0, 10.0, 20.0],
        [20.0, 0.0, 20.0],
    ];
    for (at, trace) in [
        ([p, q, r, s], [[0, 7], [1, 4], [2, 5], [3, 6]]),
        ([r, s, p, q], [[0, 5], [1, 6], [2, 7], [3, 4]]),
        ([p, s, r, q], [[0, 4], [1, 7], [2, 6], [3, 5]]),
    ] {
        let m = held(&against(at), 1, ([4, 12, 8], 8), 4, 724.2640687119288);
        assert_eq!(traced(&m, 4), trace);
    }
}

/// Sections that start at one point, and a last section that is a point.
#[test]
fn a_sheet_closes_on_a_point() {
    let fan = |z: f64, y: f64| open(&[[0.0; 3], [10.0, y, z]]);
    held(&[fan(0.0, 0.0), fan(5.0, 0.0)], 1, ([1, 3, 3], 3), 1, 25.0);
    let bent = [fan(0.0, 0.0), fan(5.0, 1.0), fan(10.0, 3.0)];
    held(&bent, 2, ([1, 3, 3], 3), 0, 52.68261115374171);
    let dot = |q: P| spline(1, &[0.0, 0.0, 1.0, 1.0], &[q, q]);
    let tent = [two([0.0, 2.0, 0.0], 0.0), vec![dot([5.0, 0.0, 9.0]); 2]];
    let m = held(&tent, 1, ([2, 5, 4], 4), 2, 49.48737212663448);
    assert_eq!(traced(&m, 2), [[0, 2], [1, 3]]);
    // The cone of radius 5 and height 12 (the pin refuses a circle to a point).
    let circle = vec![arc(5.0, 0.0, 0.0, TAU)];
    let apex = vec![dot([0.0, 0.0, 12.0])];
    held(
        &[circle.clone(), apex.clone()],
        1,
        ([1, 2, 2], 1),
        0,
        65.0 * PI,
    );
    held(&[apex, circle], 1, ([1, 2, 2], 1), 0, 65.0 * PI);
}

/// Sections that all pass through one point where their curves join: the sheet is split there
/// into faces that meet at that vertex only, as the pin builds it (PF946; the pin's probe gives
/// two faces, six edges and five vertices, and four faces, ten edges, seven vertices through
/// three sections at degree 1). A body touching itself at a vertex with no shared edge is
/// what the contract admits under `Contacts::Refused` (CF1); the check reports it as one
/// `VertexNotManifold` finding of two pieces at the point. (The contract itself proves solids
/// only, so a sheet is checked, as every sheet here is.)
#[test]
fn sections_meeting_at_a_joint_split_the_sheet() {
    #[track_caller]
    fn pinched(
        sections: &[Vec<PatchSide>],
        degree: usize,
        want: ([usize; 3], usize),
    ) -> Made<LoftSheet> {
        let m = loft_sheet(
            sections,
            degree,
            [scx_make::loft::Leave::default(); 2],
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        let d = Document::default();
        // `Scope::Import`, as `offset_round` checks its point contact: under `Scope::Full` the
        // face pairs meeting at the point are intersected too, and two curved faces touching
        // at one point is not resolved there (`SsiRefused`, `Unresolved` at the point; the
        // degree 2 case, test-gaps)
        let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&d), Scope::Import).unwrap();
        assert_eq!(found.class, Class::Sheet);
        let [Finding::VertexNotManifold { vertex, pieces: 2 }] = found.list[..] else {
            panic!("{:?}", found.list);
        };
        let at = m.body.vertex(vertex).unwrap().point();
        assert!(at.distance(p([5.0, 0.0, 0.0])) < 1e-9, "{at:?}");
        assert!(found.undecided.is_empty(), "{:?}", found.undecided);
        assert_eq!(counts(&m.body), want);
        m
    }
    let flat = two([0.0; 3], 0.0);
    let vee = open(&[[0.0, 0.0, 5.0], [5.0, 0.0, 0.0], [10.0, 0.0, 5.0]]);
    let vee2 = open(&[[0.0, 3.0, 8.0], [5.0, 0.0, 0.0], [10.0, 3.0, 8.0]]);
    let m = pinched(&[flat.clone(), vee.clone()], 1, ([2, 6, 5], 6));
    assert_eq!(planes(&m.body), 2);
    near(area_of(&m.body), 25.0, 1e-9);
    assert_eq!(traced(&m, 2), [[0, 2], [1, 3]]);
    // Each wall from vee to vee2 is the triangle with sides (-5, 0, 5) and (-5, 3, 8).
    let tri = 0.5 * (3.0f64 * 15.0 * 15.0).sqrt();
    let three = [flat, vee, vee2];
    let m = pinched(&three, 1, ([4, 10, 7], 8));
    assert_eq!(planes(&m.body), 4);
    near(area_of(&m.body), 25.0 + 2.0 * tri, 1e-9);
    let m = pinched(&three, 2, ([2, 6, 5], 6));
    assert_eq!(traced(&m, 2), [[0, 2, 4], [1, 3, 5]]);
}

/// Sections of arcs: cones and cylinders, whatever the arcs they are drawn in.
#[test]
fn sheets_through_circles_are_cones() {
    let ring = |r: f64, z: f64| vec![arc(r, z, 0.0, TAU)];
    let m = held(
        &[ring(5.0, 0.0), ring(5.0, 10.0)],
        1,
        ([1, 3, 2], 2),
        0,
        100.0 * PI,
    );
    assert_eq!(traced(&m, 1), [[0, 1]]);
    let cones = PI * (8.0 * 104f64.sqrt() + 9.0 * 109f64.sqrt());
    let three = [ring(5.0, 0.0), ring(3.0, 10.0), ring(6.0, 20.0)];
    held(&three, 1, ([2, 5, 3], 2), 0, cones);
    for split in [FRAC_PI_2, PI / 3.0] {
        let half = |r: f64, z: f64| vec![arc(r, z, 0.0, split), arc(r, z, split, PI)];
        let m = held(
            &[half(5.0, 0.0), half(3.0, 10.0)],
            1,
            ([1, 4, 4], 4),
            0,
            4.0 * PI * 104f64.sqrt(),
        );
        assert_eq!(traced(&m, 2), [[0, 1, 2, 3]]);
    }
    let arcs = [(5.0, 0.0), (3.0, 10.0), (6.0, 20.0)].map(|(r, z)| vec![arc(r, z, 0.0, PI)]);
    held(&arcs, 2, ([1, 4, 4], 4), 0, 252.71866258403637);
}

/// Where a line runs on into an arc the sheet is cut though its direction does not jump: the
/// two sides are two shapes (the pin's cut where the surface is G1 only).
#[test]
fn a_line_and_its_tangent_arc_are_two_faces() {
    let slot = |x: f64, z: f64| {
        vec![
            line([x, -5.0, z], [0.0, -5.0, z]),
            arc(5.0, z, 1.5 * PI, 2.5 * PI),
        ]
    };
    let m = held(
        &[slot(-5.0, 0.0), slot(-7.0, 10.0)],
        1,
        ([2, 7, 6], 6),
        1,
        60.0 + 50.0 * PI,
    );
    assert_eq!(traced(&m, 2), [[0, 2], [1, 3]]);
}

/// The walls through closed sections are the solid loft's: its area less its ends'. Squares
/// that would cross their own ends at the chord lengths, and swing past their box at the planes'
/// heights, are refused as the solid is.
#[test]
fn a_closed_sheet_is_the_solid_loft_s_walls() {
    let at = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let solid = |sections: &[Section]| {
        let cx = &mut PlainCx::new();
        let b = loft(sections, &Loft::new(), &mut cx.cx(&Document::default()));
        area_of(&b.unwrap().body)
    };
    let flat = |x: f64, y: f64, s: f64, z: f64| {
        let p = [(x, y), (x + s, y), (x + s, y + s), (x, y + s)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        Section::new(at(z), sides.collect::<Vec<_>>())
    };
    let squares = [
        (0.0, 0.0, 10.0, 0.0),
        (8.0, 1.0, 8.0, 2.0),
        (8.0, 0.0, 10.0, 10.0),
        (20.0, 0.0, 10.0, 11.0),
    ];
    for count in [3, 4] {
        let sheet = squares
            .iter()
            .take(count)
            .map(|&(x, y, s, z)| square(x, y, s, z));
        let body = squares
            .iter()
            .take(count)
            .map(|&(x, y, s, z)| flat(x, y, s, z));
        let sheet: Vec<_> = sheet.collect();
        let body: Vec<_> = body.collect();
        let (mut plain, document) = (PlainCx::new(), Document::default());
        let cx = &mut plain.cx(&document);
        let back = MakeError::Loft(LoftError::Refused(LoftRefusal::BackThroughEnd));
        let sheet = loft_sheet(&sheet, 3, [scx_make::loft::Leave::default(); 2], cx);
        assert_eq!(sheet.unwrap_err(), back);
        assert_eq!(loft(&body, &Loft::new(), cx).unwrap_err(), back);
    }
    let rings = [(5.0, 0.0), (3.0, 10.0), (6.0, 20.0)];
    let body = rings.map(|(r, z)| {
        let c = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        Section::new(at(z), vec![c])
    });
    let walls = solid(&body) - 61.0 * PI;
    let whole = rings.map(|(r, z)| vec![arc(r, z, 0.0, TAU)]);
    held(&whole, 2, ([1, 3, 2], 2), 0, walls);
    let halves = rings.map(|(r, z)| vec![arc(r, z, 0.0, PI), arc(r, z, PI, TAU)]);
    let m = held(&halves, 2, ([1, 3, 2], 2), 0, walls);
    assert_eq!(traced(&m, 2), [[0, 1, 2, 3, 4, 5]]);
}

/// A curve with a kink inside it is cut there, where the skin keeps the kink.
#[test]
fn a_kink_inside_a_curve_is_an_edge() {
    let kink = |h: f64, z: f64| {
        let at = [
            [0.0, 0.0, z],
            [2.0, h, z],
            [5.0, 3.0, z],
            [8.0, h, z],
            [10.0, 0.0, z],
        ];
        vec![spline(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], &at)]
    };
    for (low, high, count, a) in [
        (0.0, 1.0, ([2, 7, 6], 6), 117.70546242565261),
        (3.0, 1.0, ([2, 7, 6], 6), 118.44931899874709),
        (3.0, 3.0, ([1, 4, 4], 4), 121.89263360057413),
    ] {
        let m = held(&[kink(low, 0.0), kink(high, 10.0)], 1, count, 0, a);
        assert!(traced(&m, 1).iter().all(|t| t == &[0, 1]));
    }
}

/// Free-form sections at each degree across. At degree 1 the sheet creases at both inner
/// sections; the pin leaves it one face, since it reads the creases at three parameters where
/// these sections have none (`bug:crease-read-at-three-parameters`). The areas are the pin's.
#[test]
fn free_form_sections_hold_the_pin_s_areas() {
    let wave = |a: f64, z: f64| {
        let at = [[0.0, 0.0, z], [3.0, a, z], [7.0, -a, z], [10.0, 0.0, z]];
        vec![spline(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &at)]
    };
    let w = [
        wave(1.0, 0.0),
        wave(4.0, 3.0),
        wave(2.0, 10.0),
        wave(0.0, 12.0),
    ];
    held(&w, 3, ([1, 4, 4], 4), 0, 131.99391477751755);
    held(&w, 2, ([1, 4, 4], 4), 0, 131.9587593608924);
    let m = held(&w, 1, ([3, 10, 8], 8), 0, 128.7141716583673);
    assert_eq!(traced(&m, 1), [[0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3]]);
    held(&w[..2], 3, ([1, 4, 4], 4), 0, 32.40732378954387);
}

/// A last section that is the first again: the sheet closes across them.
#[test]
fn a_sheet_whose_last_section_is_its_first_closes() {
    let bar = |x: f64, z: f64| open(&[[x, 0.0, z], [x, 10.0, z]]);
    let prism = [bar(0.0, 0.0), bar(10.0, 0.0), bar(5.0, 8.0), bar(0.0, 0.0)];
    let walls = 10.0 * (10.0 + 2.0 * 89f64.sqrt());
    let m = held(&prism, 1, ([3, 9, 6], 6), 3, walls);
    assert!(traced(&m, 1).iter().all(|t| t == &[0, 1, 2, 3]));
    let tube = [bar(0.0, 0.0), bar(10.0, 0.0), bar(10.0, 8.0), bar(0.0, 0.0)];
    held(&tube, 3, ([1, 3, 2], 2), 0, 367.5469837315121);
    // A square ring carried round an axis: closed along the sections too, so no edge is free.
    let bead = |(c, s): (f64, f64)| {
        ring(&[(10.0, 0.0), (14.0, 0.0), (14.0, 4.0), (10.0, 4.0)].map(|(r, y)| [r * c, y, r * s]))
    };
    let round = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)].map(bead);
    held(&round, 1, ([16, 32, 16], 0), 16, 927.0580079512688);
    held(&round, 3, ([4, 8, 4], 0), 0, 1227.5920736758562);
}

/// The control points of #23056's two ellipses (the spline the pin's thickening tests loft).
const WIDE: [[f64; 2]; 16] = [
    [0.0, 40.0],
    [22.961, 36.9552],
    [42.4264, 28.2843],
    [55.4328, 15.3073],
    [60.0, 0.0],
    [55.4328, -15.3073],
    [42.4264, -28.2843],
    [22.961, -36.9552],
    [0.0, -40.0],
    [-22.961, -36.9552],
    [-42.4264, -28.2843],
    [-55.4328, -15.3073],
    [-60.0, 0.0],
    [-55.4328, 15.3073],
    [-42.4264, 28.2843],
    [-22.961, 36.9552],
];
const NARROW: [[f64; 2]; 16] = [
    [0.0, 32.0],
    [19.1342, 29.5641],
    [35.3553, 22.6274],
    [46.194, 12.2459],
    [50.0, 0.0],
    [46.194, -12.2459],
    [35.3553, -22.6274],
    [19.1342, -29.5641],
    [0.0, -32.0],
    [-19.1342, -29.5641],
    [-35.3553, -22.6274],
    [-46.194, -12.2459],
    [-50.0, 0.0],
    [-46.194, 12.2459],
    [-35.3553, 22.6274],
    [-19.1342, 29.5641],
];

/// The closed uniform cubic of `cvs`, put in space by `put`, as one curve of its sixteen Bezier
/// pieces from the point at its third control point on towards its second.
fn closed_cubic(cvs: &[[f64; 2]; 16], put: impl Fn(f64, f64) -> P) -> Vec<PatchSide> {
    let q = |j: usize| cvs[(18 - j % 16) % 16];
    let mut at = Vec::new();
    for j in 0..=16 {
        let (b, h, a) = (q(j + 15), q(j), q(j + 1));
        let mix = |w: [f64; 3]| {
            let on = |i: usize| (w[0] * b[i] + w[1] * h[i] + w[2] * a[i]) / (w[0] + w[1] + w[2]);
            put(on(0), on(1))
        };
        at.extend([
            mix([1.0, 4.0, 1.0]),
            mix([0.0, 2.0, 1.0]),
            mix([0.0, 1.0, 2.0]),
        ]);
    }
    at.truncate(49);
    let mut knots = vec![0.0];
    knots.extend((0..51).map(|i| f64::from(i / 3) / 16.0));
    knots.push(1.0);
    vec![spline(3, &knots, &at)]
}

/// A section of one closed curve is restarted at one of the curve's own joints.
#[test]
fn a_closed_curve_is_restarted_at_its_own_knots() {
    let wide = closed_cubic(&WIDE, |x, z| [x, 0.0, z]);
    let level = closed_cubic(&NARROW, |x, z| [x, 60.0, z]);
    let turned = closed_cubic(&NARROW, |x, z| [z + 100.0, x * 0.6 + 60.0, x * 0.8]);
    let want = ([1, 3, 2], 2);
    held(&[wide.clone(), level], 1, want, 0, 17068.8593935445);
    held(&[wide, turned], 1, want, 0, 24639.140734939265);
}

fn level(z: f64, points: &[[f64; 2]]) -> Section {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let sides = points.windows(2).map(|w| Segment::line(at(w[0]), at(w[1])));
    Section::new(frame.unwrap(), sides.collect::<Vec<_>>())
}

#[track_caller]
fn opened(sections: &[Section]) -> Made<LoftSheet> {
    let m = loft_open(sections, &[], &mut PlainCx::new().cx(&Document::default())).unwrap();
    clean(&m.body, Scope::Full);
    m
}

fn open_refused(sections: &[Section]) -> LoftRefusal {
    refusal(loft_open(
        sections,
        &[],
        &mut PlainCx::new().cx(&Document::default()),
    ))
}

/// Open sections with as many segments as each other are the sheet through their curves.
#[test]
fn matched_open_sections_are_the_sheet_through_them() {
    let m = opened(&[
        level(0.0, &[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]]),
        level(5.0, &[[0.0, 1.0], [5.0, 6.0], [10.0, 3.0]]),
        level(10.0, &[[0.0, 0.0], [5.0, 2.0], [10.0, 0.0]]),
    ]);
    assert_eq!(counts(&m.body), ([2, 7, 6], 6));
    assert_eq!(traced(&m, 2), [[0, 2, 4], [1, 3, 5]]);
    near(area_of(&m.body), 144.9825342005579, 1e-9);
}

/// A section with fewer segments has its longest cut in half until the counts are equal, the
/// last of equal ones first. The wall from the line to the peak's two sides is then two
/// trapezia.
#[test]
fn open_sections_with_fewer_segments_are_halved() {
    let line = level(0.0, &[[0.0, 0.0], [10.0, 0.0]]);
    let peak = level(12.0, &[[0.0, 0.0], [5.0, 5.0], [10.0, 0.0]]);
    let m = opened(&[line.clone(), peak.clone()]);
    assert_eq!(counts(&m.body), ([2, 7, 6], 6));
    let same = made(
        &[
            two([0.0, 0.0, 0.0], 0.0),
            open(&[[0.0, 0.0, 12.0], [5.0, 5.0, 12.0], [10.0, 0.0, 12.0]]),
        ],
        1,
        Scope::Full,
    );
    near(area_of(&m.body), area_of(&same.body), 1e-12);
    let at = |section, curve| SectionCurve { section, curve };
    let sources: Vec<_> = m.faces.faces.iter().map(|f| f.sources.clone()).collect();
    assert_eq!(
        sources,
        [vec![at(0, 0), at(1, 0)], vec![at(0, 0), at(1, 1)]]
    );
    // Three against two unequal ones: the longer is halved. Against two equal: the second.
    let zigzag = level(12.0, &[[0.0, 0.0], [4.0, 3.0], [6.0, -3.0], [10.0, 0.0]]);
    for (bend, halved) in [([7.0, 2.0], 0), ([5.0, 2.0], 1)] {
        let low = level(0.0, &[[0.0, 0.0], bend, [10.0, 0.0]]);
        let m = opened(&[low, zigzag.clone()]);
        let first: Vec<_> = m.faces.faces.iter().map(|f| f.sources[0].curve).collect();
        assert_eq!(first, if halved == 0 { [0, 0, 1] } else { [0, 1, 1] });
    }
}

/// An open section that runs against the one before it is turned, its curves with it.
#[test]
fn an_open_section_that_runs_backwards_is_turned() {
    let low = level(0.0, &[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0]]);
    let up = level(5.0, &[[0.0, 1.0], [5.0, 6.0], [10.0, 3.0]]);
    let down = level(5.0, &[[10.0, 3.0], [5.0, 6.0], [0.0, 1.0]]);
    let (a, b) = (opened(&[low.clone(), up]), opened(&[low, down]));
    near(area_of(&b.body), area_of(&a.body), 1e-13);
    assert_eq!(traced(&a, 2), [[0, 2], [1, 3]]);
    assert_eq!(traced(&b, 2), [[0, 3], [1, 2]]);
}

#[test]
fn bad_open_sections_are_refused() {
    let line = |z: f64| level(z, &[[0.0, 0.0], [10.0, 0.0]]);
    assert_eq!(
        open_refused(&[line(0.0)]),
        LoftRefusal::TooFewSections { count: 1 }
    );
    assert_eq!(
        open_refused(&[line(0.0), level(5.0, &[])]),
        LoftRefusal::Count {
            section: 1,
            count: 0
        }
    );
    let closed = level(5.0, &[[0.0, 0.0], [9.0, 0.0], [0.0, 9.0], [0.0, 0.0]]);
    assert_eq!(
        open_refused(&[line(0.0), closed]),
        LoftRefusal::SectionClosed { section: 1 }
    );
    let mut gap = level(5.0, &[[0.0, 0.0], [4.0, 0.0], [6.0, 0.0], [10.0, 0.0]]);
    gap.segments.remove(1);
    assert_eq!(
        open_refused(&[line(0.0), gap]),
        LoftRefusal::Gap {
            section: 1,
            curve: 0
        }
    );
    let stop = level(5.0, &[[0.0, 0.0], [4.0, 0.0], [4.0, 0.0], [10.0, 0.0]]);
    assert_eq!(
        open_refused(&[line(0.0), stop]),
        LoftRefusal::Degenerate {
            section: 1,
            segment: 1
        }
    );
    assert_eq!(
        open_refused(&[line(0.0), line(0.0)]),
        LoftRefusal::SectionsTogether { section: 1 }
    );
}

/// The `n`-point Gauss-Legendre rule on `[-1, 1]` by Newton's method on the Legendre
/// polynomial: the nodes and weights the closed forms below are summed with.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-15 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// `f` summed over `[a, b]` in `panels` equal panels of 16-point Gauss-Legendre.
fn integral(a: f64, b: f64, panels: usize, mut f: impl FnMut(f64) -> f64) -> f64 {
    let rule = gauss(16);
    let h = (b - a) / panels as f64;
    let mut sum = 0.0;
    for k in 0..panels {
        let mid = a + (k as f64 + 0.5) * h;
        sum += rule
            .iter()
            .map(|&(x, w)| w * f(mid + 0.5 * h * x))
            .sum::<f64>()
            * 0.5
            * h;
    }
    sum
}

/// A curve over `u` in `[0, 1]`: the point and the derivative.
type Curve3<'a> = &'a dyn Fn(f64) -> ([f64; 3], [f64; 3]);

/// The area of the ruled sheet `(1 - v) c0(u) + v c1(u)` over `u, v` in `[0, 1]`.
fn ruled(c0: Curve3, c1: Curve3) -> f64 {
    integral(0.0, 1.0, 8, |u| {
        let ((p0, d0), (p1, d1)) = (c0(u), c1(u));
        let w = [0, 1, 2].map(|i| p1[i] - p0[i]);
        integral(0.0, 1.0, 1, |v| {
            let su = [0, 1, 2].map(|i| (1.0 - v) * d0[i] + v * d1[i]);
            let n = [
                su[1] * w[2] - su[2] * w[1],
                su[2] * w[0] - su[0] * w[2],
                su[0] * w[1] - su[1] * w[0],
            ];
            (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
        })
    })
}

/// The straight piece from `a` to `b`, by its length's share.
fn straight(a: P, b: P) -> impl Fn(f64) -> ([f64; 3], [f64; 3]) {
    move |u| {
        (
            [0, 1, 2].map(|i| a[i] + u * (b[i] - a[i])),
            [0, 1, 2].map(|i| b[i] - a[i]),
        )
    }
}

/// The arc of the ellipse `(a cos t, b sin t)` at height `z` from `t0` to `t1` as its rational
/// quadratic Bezier (middle weight `cos((t1 - t0) / 2)`, the apex where the end tangents
/// meet), by that form's parameter.
fn ellipse_piece(
    a: f64,
    b: f64,
    z: f64,
    [t0, t1]: [f64; 2],
) -> impl Fn(f64) -> ([f64; 3], [f64; 3]) {
    let (h, m) = ((t1 - t0) / 2.0, (t0 + t1) / 2.0);
    let w = fmath::cos(h);
    let at = |t: f64| [a * fmath::cos(t), b * fmath::sin(t)];
    let (p0, p2) = (at(t0), at(t1));
    let p1 = [a * fmath::cos(m) / w, b * fmath::sin(m) / w];
    move |u| {
        let bern = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u) * w, u * u];
        let dbern = [-2.0 * (1.0 - u), 2.0 * w * (1.0 - 2.0 * u), 2.0 * u];
        let (d, dd) = (bern.iter().sum::<f64>(), dbern.iter().sum::<f64>());
        let xy = |i: usize| {
            let n = bern[0] * p0[i] + bern[1] * p1[i] + bern[2] * p2[i];
            let dn = dbern[0] * p0[i] + dbern[1] * p1[i] + dbern[2] * p2[i];
            (n / d, (dn * d - n * dd) / (d * d))
        };
        ([xy(0).0, xy(1).0, z], [xy(0).1, xy(1).1, 0.0])
    }
}

/// The parameter of the ellipse `(a cos t, b sin t)` at which half of its arc from `0` to
/// `end` is behind it, by bisection on the length summed by Gauss-Legendre.
fn half_length(a: f64, b: f64, end: f64) -> f64 {
    let speed = |t: f64| {
        (a * a * fmath::sin(t) * fmath::sin(t) + b * b * fmath::cos(t) * fmath::cos(t)).sqrt()
    };
    let long = |to: f64| integral(0.0, to, 4, speed);
    let want = long(end) / 2.0;
    let [mut lo, mut hi] = [0.0, end];
    for _ in 0..80 {
        let mid = (lo + hi) / 2.0;
        if long(mid) < want {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

/// An ellipse arc against a polyline of two lines is halved to match. The arc's halves are
/// cut at half its length, not at half its angle as the pin cuts them, so the sheet's area is
/// not the pin's: it is the area of the two ruled pieces whose ends are the two cuts. Both
/// areas are summed here from the pieces' own rational forms (the arc's two halves each one
/// rational quadratic Bezier, the lines linear), and the sheet is held to the by-length one.
#[test]
fn an_ellipse_arc_against_two_lines_is_halved_by_length() {
    let (a, b, z) = (6.0, 3.0, 8.0);
    let at = |t: f64| Point2::new(a * fmath::cos(t), b * fmath::sin(t));
    let arc = Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(a, 0.0),
        ratio: b / a,
        start: at(0.0),
        end: at(FRAC_PI_2),
        sense: Sense::Forward,
    };
    let frame = |z: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let bottom = Section::new(frame(0.0), vec![arc]);
    let knee = [3.0, 4.5];
    let top = level(z, &[[a, 0.0], knee, [0.0, b]]);
    let m = opened(&[bottom, top]);
    assert_eq!(m.faces.faces.len(), 2);
    let sources: Vec<_> = m.faces.faces.iter().map(|f| f.sources.clone()).collect();
    let src = |section, curve| SectionCurve { section, curve };
    assert_eq!(
        sources,
        [vec![src(0, 0), src(1, 0)], vec![src(0, 0), src(1, 1)]]
    );
    let sheet = |cut: f64| {
        let first = ruled(
            &ellipse_piece(a, b, 0.0, [0.0, cut]),
            &straight([a, 0.0, z], [knee[0], knee[1], z]),
        );
        let second = ruled(
            &ellipse_piece(a, b, 0.0, [cut, FRAC_PI_2]),
            &straight([knee[0], knee[1], z], [0.0, b, z]),
        );
        first + second
    };
    let by_length = sheet(half_length(a, b, FRAC_PI_2));
    let by_angle = sheet(FRAC_PI_2 / 2.0);
    assert!(
        (by_length - by_angle).abs() > 1e-4 * by_angle,
        "the two matchings are one: {by_length} {by_angle}"
    );
    near(area_of(&m.body), by_length, 1e-8);
}

/// [`loft_sheet_with_ends`] of `sections` with `ends`, checked clean.
#[track_caller]
fn with_ends(sections: &[Vec<PatchSide>], ends: [LoftEnd; 2]) -> Made<LoftSheet> {
    let m =
        loft_sheet_with_ends(sections, ends, &mut PlainCx::new().cx(&Document::default())).unwrap();
    clean(&m.body, Scope::Full);
    m
}

/// The centred square of half-side `h` at `z`, as a solid loft's section.
fn centred(h: f64, z: f64) -> Section {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = [
        Point2::new(-h, -h),
        Point2::new(h, -h),
        Point2::new(h, h),
        Point2::new(-h, h),
    ];
    let segments = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    Section::new(frame, segments)
}

// ops `tests/sweep.rs::a_loft_sheet_with_square_ends_is_the_loft_s_skin` (#27665): the sheet with
// square ends is the solid loft's skin without its caps. Between two squares of side 10 stacked 7
// apart, square ends of any order keep the four straight walls (area 4 x 10 x 7 = 280: each
// column's spline space holds the straight row), each traced to its side in both sections;
// between a small and a large square each order gives a sheet of its own, the walls of the solid
// `loft` makes with those ends (the sheet's area plus the caps' is the solid's), and the pin's
// own sheet areas.
#[test]
fn a_loft_sheet_with_square_ends_is_the_loft_s_skin() {
    let order = |weight: f64, order: usize| LoftEnd::Square { weight, order };
    let stacked = [square(0.0, 0.0, 10.0, 0.0), square(0.0, 0.0, 10.0, 7.0)];
    for ends in [
        [order(1.0, 1), LoftEnd::Free],
        [order(1.0, 2), order(1.0, 2)],
        [LoftEnd::Free, order(0.5, 3)],
    ] {
        let m = with_ends(&stacked, ends);
        near(area_of(&m.body), 280.0, 1e-9);
        let mut sides = traced(&m, 4);
        sides.sort();
        assert_eq!(
            sides,
            [vec![0, 4], vec![1, 5], vec![2, 6], vec![3, 7]],
            "{ends:?}"
        );
    }
    let flare = [
        square(-5.0, -5.0, 10.0, 0.0),
        square(-10.0, -10.0, 20.0, 12.0),
    ];
    let solids = [centred(5.0, 0.0), centred(10.0, 12.0)];
    let mut areas = Vec::new();
    for o in 1..=3 {
        let e = order(1.0, o);
        let sheet = area_of(&with_ends(&flare, [e, e]).body);
        let solid = loft(
            &solids,
            &Loft::new().with_ends(e, e),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        let caps = 10.0 * 10.0 + 20.0 * 20.0;
        near(sheet + caps, area_of(&solid.body), 1e-9);
        areas.push(sheet);
    }
    // the pin's sheet areas for orders 1, 2 and 3 (ba1011fe0d, loft_sheet_with_ends, area at 1e-12)
    for (got, pin) in areas.iter().zip([
        793.053_985_729_185,
        821.308_722_370_843,
        837.085_944_431_239,
    ]) {
        near(*got, pin, 1e-9);
    }
    assert!(
        areas.windows(2).all(|w| (w[0] - w[1]).abs() > 1e-6),
        "{areas:?}"
    );
}

// What `loft_sheet_with_ends` refuses (#27665): a square end's weight that is not a number
// above 0 and an order outside 1 to 3, as `loft` refuses them, and a square end on a straight
// section, which spans no plane (the pin's `section_spans_plane`). Both ends free is the free
// cubic sheet of the sections as given (the pin refuses that call: built here, as it is
// `loft_sheet`'s).
#[test]
fn a_loft_sheet_with_ends_refuses_what_the_loft_refuses() {
    let stacked = [square(0.0, 0.0, 10.0, 0.0), square(0.0, 0.0, 10.0, 7.0)];
    let run = |sections: &[Vec<PatchSide>], ends: [LoftEnd; 2]| {
        refusal(loft_sheet_with_ends(
            sections,
            ends,
            &mut PlainCx::new().cx(&Document::default()),
        ))
    };
    let order = |weight: f64, order: usize| LoftEnd::Square { weight, order };
    for (bad, want) in [
        (
            order(0.0, 1),
            LoftRefusal::Weight {
                end: End::Start,
                value: 0.0,
            },
        ),
        (
            order(1.0, 0),
            LoftRefusal::Order {
                end: End::Start,
                order: 0,
            },
        ),
        (
            order(1.0, 4),
            LoftRefusal::Order {
                end: End::Start,
                order: 4,
            },
        ),
    ] {
        assert_eq!(run(&stacked, [bad, LoftEnd::Free]), want);
    }
    assert!(matches!(
        run(&stacked, [order(f64::NAN, 2), LoftEnd::Free]),
        LoftRefusal::Weight {
            end: End::Start,
            ..
        }
    ));
    let straight = [two([0.0; 3], 0.0), two([0.0; 3], 4.0)];
    assert_eq!(
        run(&straight, [LoftEnd::Free, order(1.0, 1)]),
        LoftRefusal::SquareOffPlane { end: End::End }
    );
    let free = with_ends(&stacked, [LoftEnd::Free; 2]);
    near(area_of(&free.body), 280.0, 1e-9);
}

/// A drafted end of `angle` degrees fixing `order` derivatives, weight 1.
fn drafted(angle: f64, order: usize) -> LoftEnd {
    LoftEnd::Drafted {
        angle: angle.to_radians(),
        weight: 1.0,
        order,
    }
}

/// The whole circle of radius `r` about `(x, 0, z)`, square to z: as a circle, or as its exact
/// rational NURBS form.
fn whole_circle(x: f64, z: f64, r: f64, nurbs: bool) -> Vec<PatchSide> {
    let frame = Frame::new(
        Point3::new(x, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let c = Curve::Circle(Circle::new(frame.unwrap(), Length::from_mm(r), Sense::Forward).unwrap());
    let turn = Extent1d::new(0.0, TAU).unwrap();
    if !nurbs {
        return vec![PatchSide::new(c, turn)];
    }
    let form = c.nurbs_form(turn).unwrap().curve;
    let on = form.domain();
    vec![PatchSide::new(Curve::Nurbs(form), on)]
}

// The pin's `loft_sheet_with_ends` takes drafted ends as `loft_with_ends` does (#27691; the pin
// has no sheet test of them): the sheet is the drafted solid's skin without its caps. Between
// the flaring squares drafted 5 degrees out at the start and 3 in at the end, each order's sheet
// area plus the caps is the solid's area, and is the pin's sheet area; between circles of radius
// 10 and 5 (off by 2, 20 up) drafted -5 and 8 degrees, the pin's sheet areas, the circles given
// as circles or as their rational NURBS forms (read as the arcs they are, proved, not fitted).
#[test]
fn a_loft_sheet_with_drafted_ends_is_the_drafted_loft_s_skin() {
    let flare = [
        square(-5.0, -5.0, 10.0, 0.0),
        square(-10.0, -10.0, 20.0, 12.0),
    ];
    let solids = [centred(5.0, 0.0), centred(10.0, 12.0)];
    // the pin's sheet areas (ba1011fe0d, loft_sheet_with_ends, area at 1e-12)
    for (o, pin) in [
        (1, 792.868_114_133_497_6),
        (2, 813.921_842_140_264_5),
        (3, 825.878_875_402_229_1),
    ] {
        let ends = [drafted(5.0, o), drafted(-3.0, o)];
        let sheet = area_of(&with_ends(&flare, ends).body);
        let solid = loft(
            &solids,
            &Loft::new().with_ends(ends[0], ends[1]),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap();
        near(
            sheet + 10.0 * 10.0 + 20.0 * 20.0,
            area_of(&solid.body),
            1e-9,
        );
        near(sheet, pin, 1e-9);
    }
    for nurbs in [false, true] {
        let cone = [
            whole_circle(0.0, 0.0, 10.0, nurbs),
            whole_circle(2.0, 20.0, 5.0, nurbs),
        ];
        for ((o0, o1), pin) in [
            ((1, 1), 987.363_246_038_976_9),
            ((2, 3), 977.670_758_600_985_9),
            ((3, 2), 1_013.545_603_283_037_4),
        ] {
            let m = with_ends(&cone, [drafted(-5.0, o0), drafted(8.0, o1)]);
            near(area_of(&m.body), pin, 1e-9);
        }
    }
}

// What a drafted sheet end refuses, as the solid loft's (#27691): open sections (a draft leans
// out of a loop's inside; the pin refuses them too, as not planar), and a spline piece that is
// no line or circle arc.
#[test]
fn a_drafted_sheet_end_is_refused_where_it_is_not_exact() {
    let run = |sections: &[Vec<PatchSide>], ends: [LoftEnd; 2]| {
        refusal(loft_sheet_with_ends(
            sections,
            ends,
            &mut PlainCx::new().cx(&Document::default()),
        ))
    };
    let ell = |z: f64| open(&[[0.0, 0.0, z], [5.0, 0.0, z], [5.0, 5.0, z]]);
    assert_eq!(
        run(&[ell(0.0), ell(4.0)], [drafted(5.0, 1), LoftEnd::Free]),
        LoftRefusal::DraftNotExact {
            end: End::Start,
            why: DraftMiss::Open,
        }
    );
    let bowed = |z: f64| {
        vec![
            line([-5.0, -5.0, z], [5.0, -5.0, z]),
            line([5.0, -5.0, z], [5.0, 5.0, z]),
            spline(
                3,
                &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                &[[5.0, 5.0, z], [3.0, 8.0, z], [-2.0, 6.0, z], [-5.0, 5.0, z]],
            ),
            line([-5.0, 5.0, z], [-5.0, -5.0, z]),
        ]
    };
    assert_eq!(
        run(&[bowed(0.0), bowed(5.0)], [LoftEnd::Free, drafted(5.0, 1)]),
        LoftRefusal::DraftNotExact {
            end: End::End,
            why: DraftMiss::NotLineOrArc,
        }
    );
    // square to its plane (draft 0) the same sheet is built
    with_ends(&[bowed(0.0), bowed(5.0)], [LoftEnd::Free, drafted(0.0, 1)]);
}

/// PF2718 (SolidCraft's surface loft meeting the extrusion of its section): a sheet from a
/// circle of radius 10 at height 10, leaving it square, to a circle of radius 5 at 30, as one
/// face around (the loft's four walls joined into one net, as the app's sheet came), stitches to
/// the circle's extrusion from 0 to 10 along their common circle. The net closes across its seam
/// but records no period (the rows beside the cut are not shown smooth there), so its seam edge
/// has a use at either end of the domain in `u`. The stitch writes the face's pcurves again for
/// the kept circle, and each seam use takes the copy where the loop stands, as it would by a
/// whole period. It was refused, `Defect(Pcurve { face 1, LoopOpen { lp 0, at 1, gap 1.0 } })`:
/// the seam was left to the fit, which put both of its uses on one copy.
#[test]
fn a_loft_sheet_round_its_seam_stitches_to_the_extrusion_of_its_section() {
    let doc = Document::default();
    let sections = [
        vec![arc(10.0, 10.0, 0.0, TAU)],
        vec![arc(5.0, 30.0, 0.0, TAU)],
    ];
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    let walls = with_ends(&sections, [square, LoftEnd::Free]);
    let nets: Vec<_> = walls
        .faces
        .faces
        .iter()
        .map(|f| match walls.body.face(f.face).unwrap().surface() {
            Surface::Nurbs(n) => (**n).clone(),
            s => panic!("not a NURBS wall: {s:?}"),
        })
        .collect();
    let u = scx_nurbs_surface::ParamAxis::U;
    let mut net = nets[0].clone();
    for next in &nets[1..] {
        net = net.joined(next, u, 0.0).unwrap().surface;
    }
    assert!(net.closes(u), "{net:?}");
    let loft = scx_make::nurbs_sheet(net, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    clean(&loft, Scope::Full);
    let Some(Surface::Nurbs(net)) = loft.faces().next().map(|f| f.surface().clone()) else {
        panic!("the sheet is not one NURBS face");
    };
    assert!(net.period(u).is_none(), "{net:?}");
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let circle = vec![Segment::circle(Point2::new(0.0, 0.0), 10.0, Sense::Forward)];
    let wall = scx_make::extrude_sheet(
        &Polycurve::new(circle, doc.resolution()).unwrap(),
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let out = scx_stitch::stitch(
        &[&wall, &loft],
        scx_stitch::Want::Closed,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(out.report.joined.len(), 1, "{:?}", out.report);
    assert!(out.report.left.is_empty(), "{:?}", out.report);
    let body = &out.done.body;
    clean(body, Scope::Full);
    // two faces, each with its seam; the joined circle and the two open ends
    assert_eq!(counts(body), ([2, 5, 3], 2));
    near(area_of(body), area_of(&wall) + area_of(&loft), 1e-10);
}
