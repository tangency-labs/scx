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

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Finding, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    DraftMiss, End, Leave, LeaveRule, Leaves, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal,
    LoftRules, LoftSheet, MAX_SECTION_CURVES, Section, SectionCurve, SectionPoint, loft,
    loft_capped, loft_capped_loops, loft_open, loft_sheet, loft_sheet_round,
    loft_sheet_with_corners, loft_sheet_with_ends, loft_strip_without_area, loft_uncapped,
};
use scx_make::{Made, MakeError, PatchSide, Span};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;

use crate::loft_owing::sampled_on;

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
        [Leave::default(); 2],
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
        [Leave::default(); 2],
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

/// #2995. The ruling at y = 12 is tangent to the second quarter circle at x = 0.
/// At 80 degrees the second arc stops short of that tangent.
fn arc_sheet(end: f64, cx: &mut Cx<'_>) -> Brep {
    let frame = Frame::new(Point3::new(-14.0, 0.0, 0.0), -Vec3::X, Vec3::Z).unwrap();
    let circle = Circle::new(frame, Length::from_mm(12.0), Sense::Forward).unwrap();
    let first = PatchSide::new(
        Curve::Circle(circle),
        Extent1d::new(0.0, FRAC_PI_2).unwrap(),
    );
    loft_sheet(
        &[vec![first], vec![arc(12.0, 0.0, 0.0, end)]],
        1,
        [Leave::default(); 2],
        cx,
    )
    .unwrap()
    .body
}

/// Independently integrate the part at x >= cut. With c = 12 cos t, s = 12 sin t
/// the sheet is (-14 + (14+c)v, s, (1-v)c). The cut fixes the lower limit on v.
fn arc_sheet_area(cut: f64) -> f64 {
    let end = if cut > 0.0 {
        fmath::acos(cut / 12.0)
    } else {
        FRAC_PI_2
    };
    integral(0.0, end, 16, |t| {
        let c = 12.0 * fmath::cos(t);
        let s = 12.0 * fmath::sin(t);
        let span = 14.0 + c;
        integral((cut + 14.0) / span, 1.0, 16, |v| {
            Vec3::new(c * c, s * (span - 14.0 * v), c * span).length()
        })
    })
}

/// Check both trims in the same scratch as the original surface. Cutting on either
/// side of the corner changes which half keeps it, without changing the net.
#[test]
fn a_lofted_sheet_only_reports_the_flat_corner_on_the_piece_that_keeps_it() {
    use scx_num::extent2d::Extent2d;
    use scx_surface::{Flaw, Plane};

    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let check = |b: &Brep, cx: &mut Cx<'_>| {
        let found = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(found.class, Class::Sheet);
        assert!(found.undecided.is_empty(), "{found:?}");
        match found.list.as_slice() {
            [] => false,
            [
                Finding::SurfaceFlaw {
                    flaw: Flaw::FlatCorner { .. },
                    ..
                },
            ] => true,
            _ => panic!("{found:?}"),
        }
    };
    let whole = arc_sheet_area(-14.0);
    for (end, flat) in [(FRAC_PI_2, true), (80.0_f64.to_radians(), false)] {
        let sheet = arc_sheet(end, &mut cx);
        assert_eq!(check(&sheet, &mut cx), flat);
        let area = area_of(&sheet);
        if flat {
            near(area, whole, 1e-8);
        }
        for cut in [3.0, -5.0] {
            let frame = Frame::new(Point3::new(cut, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            let over = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
            let plane = scx_make::face(
                &Surface::Plane(Plane::new(frame)),
                &scx_make::Bound::Box(over),
                &mut cx,
            )
            .unwrap();
            let parts = scx_boolean::split_sheet(&sheet, &plane.body, &mut cx).unwrap();
            assert_eq!(parts.len(), 2);
            let mut total = 0.0;
            let mut sides = Vec::new();
            for part in &parts {
                let b = &part.body;
                let right = b.vertices().any(|v| v.point().x > cut + 1.0);
                let a = area_of(b);
                total += a;
                if flat {
                    let high = arc_sheet_area(cut);
                    near(a, if right { high } else { whole - high }, 1e-7);
                }
                sides.push((right, check(b, &mut cx)));
            }
            near(total, area, 1e-7);
            sides.sort_unstable();
            assert_eq!(
                sides,
                [(false, flat && cut > 0.0), (true, flat && cut < 0.0)],
                "cut {cut}, end {end}"
            );
        }
    }
}

/// The same net cut short of its flat corner by a box in its parameters. The sides run the same way
/// there, so a cut of 0.001 along one of them still passes the corner by 0.00002 mm: as far as the
/// body states it the face ends in the corner, though its trim runs clear of it.
#[test]
fn a_sheet_that_ends_within_the_resolution_of_a_flat_corner_reports_it() {
    use scx_num::extent2d::Extent2d;
    use scx_surface::Flaw;

    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let sheet = arc_sheet(FRAC_PI_2, &mut cx);
    let surface = sheet.faces().next().unwrap().surface().clone();
    let [corner] = scx_surface::flat_corner_params(&surface)[..] else {
        panic!("one flat corner");
    };
    let Surface::Nurbs(net) = &surface else {
        panic!("a net");
    };
    let (low, high) = (net.domain().min(), net.domain().max());
    assert_eq!(corner, high);
    for (short, kept) in [
        ([0.0, 0.0], true),
        ([0.0, 1e-9], true),
        ([1e-7, 1e-7], true),
        ([1e-4, 1e-4], true),
        ([0.0, 1e-3], true),
        ([3e-3, 0.0], false),
        ([0.0, 1e-2], false),
        ([1e-2, 1e-2], false),
    ] {
        let over =
            Extent2d::from_bounds(low.x, low.y, high.x - short[0], high.y - short[1]).unwrap();
        let cut = scx_make::face(&surface, &scx_make::Bound::Box(over), &mut cx).unwrap();
        for scope in [Scope::Import, Scope::Full] {
            let found = scx_check::check(&cut.body, &mut cx, scope).unwrap();
            let flat = found.list.iter().any(|f| {
                matches!(
                    f,
                    Finding::SurfaceFlaw {
                        flaw: Flaw::FlatCorner { .. },
                        ..
                    }
                )
            });
            assert_eq!(flat, kept, "{short:?} short, {scope:?}: {found:?}");
        }
    }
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
    // A section that runs against the other, so that the flat wall's width goes through 0: the pin
    // builds it (bug:loft-sheet-crosses-itself).
    let back = vec![line([10.0, 0.0, 5.0], [0.0, 0.0, 5.0])];
    let forward = vec![line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])];
    assert!(matches!(
        refused(&[forward, back], 1),
        LoftRefusal::WallsCross { .. }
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
            [Leave::default(); 2],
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

/// The seam follows the first circle, including when the sheet runs down
/// the axis. Reversing the travel reverses the normal and keeps the first circle's winding.
#[test]
fn circular_sheet_keeps_its_seam_side_and_sources() {
    for (start, radial) in [(0.0, Vec3::X), (FRAC_PI_2, Vec3::Y), (PI, -Vec3::X)] {
        for h in [16.0, -16.0] {
            let sections = [
                vec![arc(20.0, 0.0, start, start + TAU)],
                vec![arc(8.0, h, 0.0, TAU)],
            ];
            let m = held(&sections, 1, ([1, 3, 2], 2), 0, 560.0 * PI);
            assert_eq!(traced(&m, 1), [[0, 1]]);
            assert_eq!(m.faces.certificate.wires, 2);
            let through = m.faces.certificate.through;
            assert!(through > 0.0 && through <= m.body.resolution().zone().mm());
            let face = m.body.face(m.faces.faces[0].face).unwrap();
            let Surface::Cone(cone) = face.surface() else {
                panic!("expected a cone");
            };
            for (v, r, z) in [(0.0, 20.0, 0.0), (16.0, 8.0, h)] {
                let at = Point2::new(0.0, v);
                let want = Point3::new(0.0, 0.0, z) + radial * r;
                assert!(cone.point(at).distance(want) <= through);
                assert!(cone.normal(at).unwrap().dot(radial) * h > 0.0);
            }
        }
    }
}

/// A whole turn drawn from another angle: `from + TAU` less `from` is often a last place off `TAU`.
/// The second circle turns with the first wherever each was begun, so the wall has the frustum's
/// area, and its seam runs from the first circle's own start within what the loft states, at the
/// size of a part and a million times that.
#[test]
fn a_whole_turn_begun_elsewhere_makes_the_cone() {
    let mut rounded = [0, 0];
    let starts = (0..63).map(|k| f64::from(k) * 0.1);
    for from in starts.chain([-5.0, 101.3, 201.7, 250.9]) {
        let length = Extent1d::new(from, from + TAU).unwrap().length();
        rounded[0] += usize::from(length < TAU);
        rounded[1] += usize::from(length > TAU);
        for (a, b) in [(from, from), (from, 0.0), (0.0, from)] {
            for size in [1.0, 1e6] {
                let sections = [
                    vec![arc(20.0 * size, 0.0, a, a + TAU)],
                    vec![arc(8.0 * size, 16.0 * size, b, b + TAU)],
                ];
                let m = made(&sections, 1, Scope::Full);
                assert_eq!(counts(&m.body), ([1, 3, 2], 2));
                near(area_of(&m.body), 560.0 * PI * size * size, 1e-9);
                let Surface::Cone(cone) = m.body.faces().next().unwrap().surface() else {
                    panic!("not a cone: {a} {b} {size}");
                };
                let through = m.faces.certificate.through;
                assert!(through <= m.body.resolution().zone().mm());
                let radial = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
                for (v, r) in [(0.0, 20.0 * size), (16.0 * size, 8.0 * size)] {
                    let start = Point3::new(0.0, 0.0, v) + radial * r;
                    let miss = cone.point(Point2::new(0.0, v)).distance(start);
                    assert!(miss <= through, "{a} {b} {size}: {miss} past {through}");
                    let end = m.body.vertices().map(|p| p.point().distance(start));
                    assert!(end.fold(f64::INFINITY, f64::min) <= through);
                }
            }
        }
    }
    assert!(rounded[0] > 0 && rounded[1] > 0, "{rounded:?}");
}

/// A start of 1e6 or 1e8 rounds the turn's length by more than a turn's own last places, but leaves
/// under 1e-6 mm of the rim open, which the certificate counts: the cone.
#[test]
fn a_whole_turn_begun_far_off_makes_the_cone_while_its_rim_closes() {
    for (from, other) in [(1e6, 1e6), (1e8, 1e8), (1e8, 0.0)] {
        let short = (from + TAU - from - TAU).abs();
        assert!(short > 1e-11);
        let sections = [
            vec![arc(20.0, 0.0, from, from + TAU)],
            vec![arc(8.0, 16.0, other, other + TAU)],
        ];
        let m = made(&sections, 1, Scope::Full);
        assert_eq!(counts(&m.body), ([1, 3, 2], 2));
        assert!(matches!(
            m.body.faces().next().unwrap().surface(),
            Surface::Cone(_)
        ));
        let through = m.faces.certificate.through;
        assert!(through >= 20.0 * short * 0.999, "the gap is counted");
        assert!(through <= m.body.resolution().zone().mm());
    }
}

/// Beside a start of 1e14 a double's last place is a hundredth of a radian: the arc stored for
/// `[start, start + TAU]` is 6.28125 long and leaves 0.0387 mm of the 20 mm circle open. It is the
/// open arc it says it is, on either ring and drawn either way, as the same length from 0 is.
#[test]
fn an_arc_short_of_a_turn_is_no_circle() {
    let ring = |r: f64, z: f64, [a, b]: [f64; 2], sense: Sense| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(r), sense).unwrap();
        vec![PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(a, b).unwrap(),
        )]
    };
    let far = 1e14 + TAU - 1e14;
    assert_eq!(far, 6.28125);
    for sense in [Sense::Forward, Sense::Reversed] {
        for h in [16.0, -16.0] {
            for open in [[1e14, 1e14 + TAU], [0.0, far], [1e15, 1e15 + TAU]] {
                let first = [
                    ring(20.0, 0.0, open, sense),
                    ring(8.0, h, [0.0, TAU], sense),
                ];
                let last = [
                    ring(20.0, 0.0, [0.0, TAU], sense),
                    ring(8.0, h, open, sense),
                ];
                for sections in [first, last] {
                    assert_eq!(refused(&sections, 1), LoftRefusal::Mixed { section: 1 });
                }
                let both = [ring(20.0, 0.0, open, sense), ring(8.0, h, open, sense)];
                let m = made(&both, 1, Scope::Full);
                assert!(matches!(
                    m.body.faces().next().unwrap().surface(),
                    Surface::Nurbs(_)
                ));
                assert_eq!(counts(&m.body), ([1, 4, 4], 4), "an open strip");
            }
        }
    }
}

/// An arc that runs on past its own start is no strip of what it has over, and no circle: it is
/// refused, on either ring, where its ends lie further apart than a quarter of the resolution.
#[test]
fn an_arc_past_its_own_start_is_refused() {
    let hair = 1e11 + 0.9;
    let over = [
        [0.0, 6.296875],
        [0.0, 360.0099_f64.to_radians()],
        [0.0, 360.0101_f64.to_radians()],
        [0.0, 720.0099_f64.to_radians()],
        // 5e-5 mm apart on 20 mm: the last places of the start.
        [hair, hair + TAU],
        // 36 and 39 mm apart, which no last place of the length tells.
        [0.0, 1e16],
        [0.0, 1e17],
        [-f64::MAX, f64::MAX],
    ];
    for [a, b] in over {
        let (whole, long) = (
            |r, z| vec![arc(r, z, 0.0, TAU)],
            |r, z| vec![arc(r, z, a, b)],
        );
        for (section, sections) in [
            (0, [long(20.0, 0.0), whole(8.0, 16.0)]),
            (1, [whole(20.0, 0.0), long(8.0, 16.0)]),
        ] {
            // On 8 mm the ends of the far start are 2.1e-5 mm apart: still past the limit.
            let named = LoftRefusal::Form { section, curve: 0 };
            assert_eq!(refused(&sections, 1), named, "{a} {b}");
        }
    }
}

/// A ring drawn a hair past a turn closes while its ends lie within a quarter of the resolution, and
/// the sheet states the distance; past that it is refused. No angle says which: the radius does.
#[test]
fn a_hair_past_a_turn_closes_by_the_distance_of_its_ends() {
    let most = 2.5e-6;
    for size in [0.05, 1.0, 1e4] {
        for section in [0, 1] {
            let r = size * [20.0, 8.0][section];
            for over in [1e-12, 1e-10, 1e-8, 0.99 * most / r, 1.01 * most / r] {
                let mut to = [TAU; 2];
                to[section] += over;
                let sections = [
                    vec![arc(20.0 * size, 0.0, 0.0, to[0])],
                    vec![arc(8.0 * size, 16.0 * size, 0.0, to[1])],
                ];
                if over * r > most {
                    let named = LoftRefusal::Form { section, curve: 0 };
                    assert_eq!(refused(&sections, 1), named, "{size} {over}");
                    continue;
                }
                let m = made(&sections, 1, Scope::Full);
                assert_eq!(counts(&m.body), ([1, 3, 2], 2));
                near(area_of(&m.body), 560.0 * PI * size * size, 1e-9);
                let through = m.faces.certificate.through;
                // (the length itself is stored to a last place of a turn)
                let stated = (over - 1e-15) * r * 0.999..=m.body.resolution().zone().mm();
                assert!(stated.contains(&through), "{size} {over}: {through}");
            }
        }
    }
}

/// What closing a ring drawn past a turn moved is stated once, whichever skin the sheet ends up
/// with: turned or stretched at one end or at both, by either rule, `over` mm past on either ring.
#[test]
fn a_leave_keeps_what_closing_a_ring_moved() {
    let leave = |angle, strength| Leave { angle, strength };
    let free = Leave::default();
    let most = 2.5e-6;
    // (a cone states what a ring leaves open for its rims too)
    let nets = Settings::new().with_geometry_promotion_disabled(true);
    let (doc, stop) = (Document::default(), Stop::new());
    for ends in [
        [free, free],
        [leave(0.0, 0.9), free],
        [leave(0.0, 1.1), free],
        [free, leave(0.0, 0.9)],
        [leave(0.0, 1.1), leave(0.0, 0.9)],
        [leave(0.1, 1.0), free],
        [leave(0.1, 1.0), leave(0.1, 1.1)],
    ] {
        for rule in [LeaveRule::AlongEnd, LeaveRule::ControlPoints] {
            let sheet = |over: [f64; 2]| {
                loft_sheet(
                    &[
                        vec![arc(20.0, 0.0, 0.0, TAU + over[0] / 20.0)],
                        vec![arc(8.0, 16.0, 0.0, TAU + over[1] / 8.0)],
                    ],
                    3,
                    Leaves::from(ends).with_rule(rule),
                    &mut Cx::new(&doc, &nets, &mut Scratch::new(), &stop, &NoTrace),
                )
            };
            let whole = sheet([0.0; 2]).unwrap();
            let own = whole.faces.certificate.through;
            assert!(own < 1e-11, "{ends:?} {rule:?}: {own}");
            let area = area_of(&whole.body);
            if ends.iter().all(|e| e.angle == 0.0) {
                near(area, 560.0 * PI, 1e-9);
            }
            for over in [2e-7, 2e-6, 0.99 * most] {
                for on in [[over, 0.0], [0.0, over], [over, over / 2.0]] {
                    let m = sheet(on).unwrap();
                    clean(&m.body, Scope::Full);
                    near(area_of(&m.body), area, 1e-9);
                    once(m.faces.certificate.through, over, own);
                }
            }
            for (section, on) in [[1.01 * most, 0.0], [0.0, 1.01 * most]]
                .into_iter()
                .enumerate()
            {
                let named = LoftRefusal::Form { section, curve: 0 };
                assert_eq!(refusal(sheet(on)), named, "{ends:?} {rule:?}");
            }
        }
    }
}

/// `through` states the `over` mm a ring was closed by, once, beside the `own` bound of the sheet
/// through whole rings.
#[track_caller]
fn once(through: f64, over: f64, own: f64) {
    // (the length is stored to a last place of a turn, 2e-14 mm on these rings)
    let stated = over - 1e-12..=over + 2.0 * own + 1e-12;
    assert!(stated.contains(&through), "{over} {own}: {through}");
}

/// The other makers of sheets and solids through given curves state it too.
#[test]
fn every_loft_of_given_rings_states_what_closing_one_moved() {
    let over = 2e-6;
    let doc = Document::default();
    // Rings of a cone, one of them drawn `over` past.
    let rings = |count: usize, long: usize, over: f64| -> Vec<Vec<PatchSide>> {
        (0..count)
            .map(|k| {
                let r = 20.0 - k as f64;
                let past = if k == long { over / r } else { 0.0 };
                vec![arc(r, 2.0 * k as f64, 0.0, TAU + past)]
            })
            .collect()
    };
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    let ended = |s: &[Vec<PatchSide>], ends| {
        let m = loft_sheet_with_ends(s, ends, &mut PlainCx::new().cx(&doc)).unwrap();
        m.faces.certificate.through
    };
    let cornered = |s: &[Vec<PatchSide>]| {
        let m = loft_sheet_with_corners(s, &[3], &mut PlainCx::new().cx(&doc)).unwrap();
        m.faces.certificate.through
    };
    let capped = |s: &[Vec<PatchSide>]| {
        let m = loft_capped(s, 3, LoftRules::as_saved(), &mut PlainCx::new().cx(&doc)).unwrap();
        m.faces.certificate.through
    };
    for long in [0, 1] {
        let two = |over| rings(2, long, over);
        for ends in [[square; 2], [square, LoftEnd::Free], [LoftEnd::Free; 2]] {
            once(ended(&two(over), ends), over, ended(&two(0.0), ends));
        }
        once(capped(&two(over)), over, capped(&two(0.0)));
    }
    for long in [0, 3, 6] {
        let seven = |over| rings(7, long, over);
        once(cornered(&seven(over)), over, cornered(&seven(0.0)));
    }

    // A hole's ring: its own walls state it, not the outer loop's.
    let holed = |over: f64| {
        let at = |r, z, over: f64| vec![arc(r, z, 0.0, TAU + over / r)];
        let sections = [0.0, 10.0].map(|z| [at(20.0, z, 0.0), at(5.0, z, over)]);
        let m = loft_capped_loops(
            &sections,
            3,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let hole = m.faces.holes[0].certificate.through;
        [m.faces.certificate.through, hole]
    };
    let ([outer, hole], [own_outer, own_hole]) = (holed(over), holed(0.0));
    assert_eq!(outer, own_outer);
    once(hole, over, own_hole);

    // Round a ring of stations and back to the first.
    let round = |long: usize, over: f64| {
        let stations: Vec<Vec<PatchSide>> = (0..=8_usize)
            .map(|k| {
                let (sin, cos) = fmath::sin_cos(TAU * (k % 8) as f64 / 8.0);
                let out = Vec3::new(cos, sin, 0.0);
                let way = Vec3::new(-sin, cos, 0.0);
                let frame = Frame::new(Point3::ORIGIN + out * 40.0, way, out).unwrap();
                let c = Circle::new(frame, Length::from_mm(3.0), Sense::Forward).unwrap();
                let past = if k == long { over / 3.0 } else { 0.0 };
                let on = Extent1d::new(0.0, TAU + past).unwrap();
                vec![PatchSide::new(Curve::Circle(c), on)]
            })
            .collect();
        let m = loft_sheet_round(&stations, 3, &mut PlainCx::new().cx(&doc)).unwrap();
        clean(&m.body, Scope::Full);
        m.faces.certificate.through
    };
    for long in [0, 2] {
        once(round(long, over), over, round(long, 0.0));
    }
}

/// A turn begun at 1e9 is stored 5.6e-8 rad long. It closes, and what that moves is stated: on
/// circles of one radius, which stay a spline.
#[test]
fn a_turn_stored_long_closes_and_states_it() {
    let from = 1e9;
    let long = from + TAU - from - TAU;
    assert!(long > 5e-8);
    let sections = [
        vec![arc(20.0, 0.0, from, from + TAU)],
        vec![arc(20.0, 16.0, from, from + TAU)],
    ];
    let m = made(&sections, 1, Scope::Full);
    assert!(matches!(
        m.body.faces().next().unwrap().surface(),
        Surface::Nurbs(_)
    ));
    near(area_of(&m.body), 640.0 * PI, 1e-9);
    let through = m.faces.certificate.through;
    assert!(
        (20.0 * long * 0.999..=2.5e-6).contains(&through),
        "{through}"
    );
}

#[test]
fn a_sheet_needs_two_whole_coaxial_circles_for_a_cone() {
    let rings = [
        whole_circle(0.0, 0.0, 20.0, false),
        whole_circle(0.0, 16.0, 8.0, false),
    ];
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 16.0),
        Vec3::new(0.0, 0.01, 1.0),
        Vec3::X,
    )
    .unwrap();
    let circle = Circle::new(tilted, Length::from_mm(8.0), Sense::Forward).unwrap();
    let spline = |b: &Brep| {
        assert_eq!(b.faces().len(), 1);
        assert!(matches!(
            b.faces().next().unwrap().surface(),
            Surface::Nurbs(_)
        ));
    };
    for sections in [
        [vec![arc(20.0, 0.0, 0.0, PI)], vec![arc(8.0, 16.0, 0.0, PI)]],
        // The arc form closes these within its angle tolerance. Neither input
        // interval is one whole turn.
        [
            vec![arc(20.0, 0.0, 0.0, TAU - 1e-10)],
            vec![arc(8.0, 16.0, 0.0, TAU - 1e-10)],
        ],
        [
            vec![arc(20.0, 0.0, 0.0, 2.0 * TAU)],
            vec![arc(8.0, 16.0, 0.0, 2.0 * TAU)],
        ],
        [rings[0].clone(), whole_circle(0.001, 16.0, 8.0, false)],
        [rings[0].clone(), whole_circle(1e-7, 16.0, 8.0, false)],
        [
            rings[0].clone(),
            whole_circle(0.0, 16.0, 20.0 - 1e-6, false),
        ],
        [
            rings[0].clone(),
            vec![PatchSide::new(
                Curve::Circle(circle),
                Extent1d::new(0.0, TAU).unwrap(),
            )],
        ],
        [rings[0].clone(), whole_circle(0.0, 16.0, 8.0, true)],
    ] {
        spline(&made(&sections, 1, Scope::Full).body);
    }
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    spline(
        &loft_sheet(&rings, 1, [Leave::default(); 2], &mut cx)
            .unwrap()
            .body,
    );
}

/// The pre-#2453 spline frustum from sc-calls, combine_sheet_rule-55061613cafd
/// (operand b, SCXB v18). The reader must keep the original net and trims.
#[test]
fn a_saved_spline_frustum_still_opens() {
    use scx_record::{Limits, decode, encode};

    let saved = include_bytes!(concat!(
        "../../scx-difftest/tests/data/sc-calls/bodies/",
        "73dd2085d5119a52724a24bf0760c6f839c56f17731b41069ac1cc77aa2c84b2.scxb"
    ));
    let open = |bytes: &[u8]| decode(bytes, &Document::default(), Limits::default()).unwrap();
    let old = open(saved);
    let bytes = encode(&old).unwrap();
    let again = open(&bytes);
    assert_eq!(encode(&again).unwrap(), bytes);
    for b in [&old, &again] {
        clean(b, Scope::Full);
        assert_eq!(counts(b), ([1, 3, 2], 2));
        assert!(matches!(
            b.faces().next().unwrap().surface(),
            Surface::Nurbs(_)
        ));
        near(
            area_of(b),
            PI * (6.0 + 10.0) * fmath::hypot(100.0, 4.0),
            1e-9,
        );
    }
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
/// heights, are refused. The solid of the first three takes the pin's #29644 chord ends instead
/// (its free first end leaves toward its neighbour), which the pin gives solids only, so there
/// the sheet is refused and the solid built; all four cross with chord ends too, and the solid's walls
/// are made again.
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
        let b = loft(
            sections,
            &Loft::new(LoftRules::as_saved()),
            &mut cx.cx(&Document::default()),
        );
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
        let back = MakeError::Loft(LoftError::Refused(LoftRefusal::BackThroughEnd {
            end: End::Start,
        }));
        let sheet = loft_sheet(&sheet, 3, [Leave::default(); 2], cx);
        assert_eq!(sheet.unwrap_err(), back);
        assert!(loft(&body, &Loft::new(LoftRules::as_saved()), cx).is_ok());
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

/// The walls alone of the loft through `sections`: counts, plane walls and area, Full clean, and
/// no caps.
#[track_caller]
fn walls_alone(sections: &[Section], want: ([usize; 3], usize), flat: usize, a: f64) {
    let cx = &mut PlainCx::new();
    let m = loft_uncapped(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut cx.cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body, Scope::Full);
    assert_eq!((m.faces.start, m.faces.end), (None, None));
    assert_eq!(m.faces.walls.len(), want.0[0]);
    assert_eq!(counts(&m.body), want);
    assert_eq!(planes(&m.body), flat);
    near(area_of(&m.body), a, 1e-9);
}

/// `points` joined round, on the plane through `origin` with normal `z` and x axis `x`.
fn outline(origin: P, z: P, x: P, points: [[f64; 2]; 4]) -> Section {
    let v = |a: P| Vec3::new(a[0], a[1], a[2]);
    let at = points.map(|[x, y]| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4]));
    Section::new(
        Frame::new(p(origin), v(z), v(x)).unwrap(),
        sides.collect::<Vec<_>>(),
    )
}

/// The area swept by a profile in the plane of an axis, given by its distance `r` from the axis
/// and height as `[r, dr, dh]` at `m` even steps round it, carried round by the cubic through
/// (1, 0), (0, 1), (-1, 0), (0, -1) and (1, 0) at even parameters (its one inner knot at the
/// middle). About the middle that cubic is `(-1 + 24t^2 - 32|t|^3, -16t/3 + 64t^3/3)`. Read by
/// Simpson's rule along it and the periodic rule round the profile, apart from the kernel.
fn carried_round(m: u32, profile: impl Fn(f64) -> [f64; 3]) -> f64 {
    let half = 400_u32;
    let step = 0.5 / f64::from(half);
    let mut sum = 0.0;
    for i in 0..m {
        let [r, dr, dh] = profile(TAU * f64::from(i) / f64::from(m));
        for j in 0..=half {
            let t = step * f64::from(j);
            let (x, y) = (
                -1.0 + 24.0 * t * t - 32.0 * t * t * t,
                -16.0 / 3.0 * t + 64.0 / 3.0 * t * t * t,
            );
            let (dx, dy) = (48.0 * t - 96.0 * t * t, -16.0 / 3.0 + 64.0 * t * t);
            let weight = match j {
                0 => 1.0,
                j if j == half => 1.0,
                j if j % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let along = dx * dx + dy * dy;
            let across = x * dy - y * dx;
            sum += weight * r * (dh * dh * along + dr * dr * across * across).sqrt();
        }
    }
    // both halves of the cubic, and the profile's step
    2.0 * sum * step / 3.0 * TAU / f64::from(m)
}

/// PF5099: a surface loft round a ring of closed sections and back to the first (SolidCraft's
/// `copies_of_a_closed_surface_loft_stay_surface_bodies`) has no free edge. A circle of radius 3
/// carried round Z at radius 20 is one wall with its two seams, its area read apart from the
/// kernel ([`carried_round`]); the square of [`a_sheet_whose_last_section_is_its_first_closes`]
/// has the area found there curve by curve.
#[test]
fn walls_alone_round_a_ring_of_sections_close_on_the_first() {
    let turns = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
    let circles = turns.map(|(c, s)| {
        let frame = Frame::new(
            Point3::new(20.0 * c, 20.0 * s, 0.0),
            Vec3::new(s, -c, 0.0),
            Vec3::new(c, s, 0.0),
        );
        let ring = Segment::circle(Point2::new(0.0, 0.0), 3.0, Sense::Forward);
        Section::new(frame.unwrap(), vec![ring])
    });
    let cx = &mut PlainCx::new();
    let m = loft_uncapped(
        &circles,
        &Loft::new(LoftRules::as_saved()),
        &mut cx.cx(&Document::default()),
    )
    .unwrap();
    clean(&m.body, Scope::Full);
    assert_eq!((m.faces.start, m.faces.end), (None, None));
    assert_eq!(counts(&m.body), ([1, 2, 1], 0));
    let bead = |u: f64| {
        let (s, c) = (fmath::sin(u), fmath::cos(u));
        [20.0 + 3.0 * c, -3.0 * s, 3.0 * c]
    };
    near(area_of(&m.body), carried_round(64, bead), 1e-9);

    let squares = turns.map(|(c, s)| {
        let corners = [[10.0, 0.0], [14.0, 0.0], [14.0, 4.0], [10.0, 4.0]];
        outline([0.0; 3], [-s, 0.0, c], [c, 0.0, s], corners)
    });
    walls_alone(&squares, ([4, 8, 4], 0), 0, 1227.5920736758562);
}

/// PF5099: walls alone between two sections stay open at both: a frustum's four plane walls,
/// and between two 20 x 10 rectangles that share a long side, the second turned 45 degrees
/// about it, the three walls left (the shared side's has no area and leaves no edge there).
#[test]
fn walls_alone_of_two_sections_are_open_at_both() {
    let square = |s: f64| [[-s, -s], [s, -s], [s, s], [-s, s]];
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let frustum = [
        outline([0.0; 3], up, x, square(5.0)),
        outline([0.0, 0.0, 4.0], up, x, square(3.0)),
    ];
    walls_alone(&frustum, ([4, 12, 8], 8), 4, 4.0 * 8.0 * 20f64.sqrt());

    let page = [[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]];
    let (s, c) = (fmath::sin(PI / 4.0), fmath::cos(PI / 4.0));
    let turned = [0.0, -s, c];
    let walls = 100.0 * s + 400.0 * fmath::sin(PI / 8.0);
    // Drawn from each corner in turn, so the wall left out is the first, the last or between.
    for from in 0..4 {
        let page: [[f64; 2]; 4] = core::array::from_fn(|i| page[(i + from) % 4]);
        let book = [
            outline([0.0; 3], up, x, page),
            outline([0.0; 3], turned, x, page),
        ];
        walls_alone(&book, ([3, 8, 6], 6), 3, walls);
        let shared = (4 - from) % 4;
        let at = [[0.0, 1.0, 0.0], [0.0, c, s]]
            .map(|y| page.map(|[a, b]| Point3::new(a + b * y[0], b * y[1], b * y[2])));
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let sheet =
            loft_uncapped(&book, &Loft::new(LoftRules::as_saved()), &mut cx.cx(&doc)).unwrap();
        assert!(sheet.faces.collapsed.is_empty());
        sources_are_under_their_faces(&sheet, &at, shared);
        // The solid leaves the same wall out, and keeps the edge its caps share.
        let solid = loft(&book, &Loft::new(LoftRules::as_saved()), &mut cx.cx(&doc)).unwrap();
        assert_eq!(solid.faces.collapsed.len(), 1);
        sources_are_under_their_faces(&solid, &at, shared);
    }
}

/// PF5099: a flat wall is left out or refused for its area, not its shape. Two rectangles 10 x 0.01,
/// 200 apart: two of the four walls are 200 long and 0.01 wide, and each keeps its plane.
#[test]
fn walls_alone_keep_a_long_thin_flat_wall() {
    let thin = [[0.0, 0.0], [10.0, 0.0], [10.0, 0.01], [0.0, 0.01]];
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let sections = [
        outline([0.0; 3], up, x, thin),
        outline([0.0, 0.0, 200.0], up, x, thin),
    ];
    walls_alone(&sections, ([4, 12, 8], 8), 4, 2.0 * (10.0 + 0.01) * 200.0);
}

/// Each wall of `m` names one segment of each section, the one it has both ends of (`at`: each
/// section's corners, segment `i` from corner `i` to the next), and no wall names `shared`.
#[track_caller]
fn sources_are_under_their_faces(m: &Made<LoftFaces>, at: &[[Point3; 4]; 2], shared: usize) {
    assert_eq!(m.faces.sources.len(), 2);
    for (sources, at) in m.faces.sources.iter().zip(at) {
        assert_eq!(sources.len(), m.faces.walls.len());
        let mut named = vec![shared];
        for (&f, source) in m.faces.walls.iter().zip(sources) {
            let &[i] = &source[..] else {
                panic!("{source:?}");
            };
            let corners: Vec<Point3> = m
                .body
                .face(f)
                .unwrap()
                .uses()
                .map(|u| u.start().point())
                .collect();
            for q in [at[i], at[(i + 1) % 4]] {
                assert!(
                    corners.iter().any(|c| c.distance(q) < 1e-9),
                    "face {f:?}, segment {i}: {corners:?}"
                );
            }
            named.push(i);
        }
        named.sort_unstable();
        assert_eq!(named, [0, 1, 2, 3]);
    }
}

/// PF5099: walls alone that cross themselves are refused, not written. Two squares, the second
/// tilted 0.2 about x (parallel planes are refused before, `WallsFold`), the first's first corner
/// held to the second's third: the wall between the sides along x is flat, and its two sides
/// across run through each other. With the squares alike the bow tie's two halves cancel, so it
/// has no area either.
#[test]
fn walls_alone_that_cross_are_refused() {
    let square = |s: f64| [[-s, -s], [s, -s], [s, s], [-s, s]];
    let tilt = [0.0, -fmath::sin(0.2), fmath::cos(0.2)];
    let x = [1.0, 0.0, 0.0];
    let corner = |segment: usize| SectionPoint {
        segment,
        fraction: 0.0,
    };
    let how = Loft::new(LoftRules::as_saved()).with_connectors(vec![vec![corner(0), corner(2)]]);
    for second in [3.0, 5.0] {
        let sections = [
            outline([0.0; 3], [0.0, 0.0, 1.0], x, square(5.0)),
            outline([0.0, 0.0, 10.0], tilt, x, square(second)),
        ];
        let cx = &mut PlainCx::new();
        let doc = Document::default();
        // Paired by their nearest corners the same squares build.
        clean(
            &loft_uncapped(
                &sections,
                &Loft::new(LoftRules::as_saved()),
                &mut cx.cx(&doc),
            )
            .unwrap()
            .body,
            Scope::Full,
        );
        let e = loft_uncapped(&sections, &how, &mut cx.cx(&doc)).map(|m| counts(&m.body));
        assert!(
            matches!(
                e,
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::WallsCross { .. }
                )))
            ),
            "{second}: {e:?}"
        );
    }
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
    assert_eq!(
        open_refused(&[line(0.0), line(0.0)]),
        LoftRefusal::SectionsTogether { section: 1 }
    );
}

/// A corner drawn twice, a segment from a point to itself, is left out as in a closed section and
/// one in space (issue 1477; it was refused): the rectangle of 10 by 5, one face of the line below
/// and the first and third of the lines above.
#[test]
fn an_open_section_leaves_out_a_corner_drawn_twice() {
    let line = level(0.0, &[[0.0, 0.0], [10.0, 0.0]]);
    let twice = level(5.0, &[[0.0, 0.0], [4.0, 0.0], [4.0, 0.0], [10.0, 0.0]]);
    let m = opened(&[line, twice]);
    near(area_of(&m.body), 50.0, 1e-13);
    assert_eq!(traced(&m, 2), [[0, 2, 4]]);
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
            &Loft::new(LoftRules::as_saved()).with_ends(e, e),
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
// 10 and 5 (off by 2, 20 up) drafted -5 and 8 degrees, the circles given as circles or as their
// rational NURBS forms (read as the arcs they are, proved, not fitted), each order's sheet area
// plus the two discs is the drafted solid's area (the pin's sheet areas counted the seam's point
// twice in the section's one length, so moved with the seam; the solid's volumes are pinned in
// `loft::drafted_ends_have_the_pin_s_volumes`).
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
            &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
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
    // the drafted solid between the same circles (sections in their planes' frames)
    let disc = |x: f64, z: f64, r: f64| {
        let frame = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Section::new(
            frame,
            vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        )
    };
    let solid = [disc(0.0, 0.0, 10.0), disc(2.0, 20.0, 5.0)];
    for nurbs in [false, true] {
        let cone = [
            whole_circle(0.0, 0.0, 10.0, nurbs),
            whole_circle(2.0, 20.0, 5.0, nurbs),
        ];
        for (o0, o1) in [(1, 1), (2, 3), (3, 2)] {
            let ends = [drafted(-5.0, o0), drafted(8.0, o1)];
            let sheet = area_of(&with_ends(&cone, ends).body);
            let body = loft(
                &solid,
                &Loft::new(LoftRules::as_saved()).with_ends(ends[0], ends[1]),
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            // the solid's caps are the two discs
            near(
                sheet + PI * (10.0 * 10.0 + 5.0 * 5.0),
                area_of(&body.body),
                1e-9,
            );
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
/// and is smooth there (the square start leaves every point at the section's one length), so it
/// records its period, and its seam edge has a use at either end of the domain in `u`. The
/// stitch writes the face's pcurves again for the kept circle, and each seam use takes the copy
/// where the loop stands, by a whole period. Leaving the seam to the fit put both of its uses
/// on one copy (`Defect(Pcurve { face 1, LoopOpen { lp 0, at 1, gap 1.0 } })`).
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
    assert!(net.period(u).is_some(), "{net:?}");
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

/// Ported from the pin (#32997, `loft_strip_without_area_finds_curves_on_one_line`): a sheet
/// loft's strip has no area where a curve and the matched curve of the next section lie on one
/// straight line: an L moved along its first leg (that leg's copies both on the x axis), found
/// as section 0, curve 0, also as a degree-1 spline and with the copies overlapping or apart
/// along the line, and within the tolerance of it. Moved along z, just past the tolerance, or
/// an arc (never on a line, even twice the same), every strip has area. Skinned at a higher
/// degree, only a whole column on the line has none. The loft itself refuses the first.
#[test]
fn loft_strip_without_area_finds_curves_on_one_line() {
    let ell = |dx: f64| {
        open(&[
            [dx, 0.0, 0.0],
            [dx + 10.0, 0.0, 0.0],
            [dx + 10.0, 10.0, 0.0],
        ])
    };
    let up = |z: f64| open(&[[0.0, 0.0, z], [10.0, 0.0, z], [10.0, 10.0, z]]);
    for dx in [10.0, 3.0, 30.0] {
        assert_eq!(
            loft_strip_without_area(&[ell(0.0), ell(dx)], 1, 1e-6),
            Some((0, 0)),
            "{dx}"
        );
    }
    let ruled = loft_sheet(
        &[ell(0.0), ell(10.0)],
        1,
        [Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(ruled.is_err(), "{ruled:?}");
    assert_eq!(loft_strip_without_area(&[up(0.0), up(30.0)], 1, 1e-6), None);
    // Ruled, the second strip of three sections: sections 1 and 2. Skinned at degree 2 across
    // all three, the first section's leg 30 above the others bends that strip off the line: it
    // has area. Three copies of the leg on the x axis: the whole column, section 0.
    assert_eq!(
        loft_strip_without_area(&[up(30.0), ell(0.0), ell(10.0)], 1, 1e-6),
        Some((1, 0))
    );
    assert_eq!(
        loft_strip_without_area(&[up(30.0), ell(0.0), ell(10.0)], 2, 1e-6),
        None
    );
    assert_eq!(
        loft_strip_without_area(&[ell(0.0), ell(10.0), ell(20.0)], 2, 1e-6),
        Some((0, 0))
    );
    let nurbs = |dx: f64| {
        spline(
            1,
            &[0.0, 0.0, 1.0, 1.0],
            &[[dx, 0.0, 0.0], [dx + 10.0, 0.0, 0.0]],
        )
    };
    assert_eq!(
        loft_strip_without_area(&[vec![nurbs(0.0)], vec![nurbs(10.0)]], 1, 1e-6),
        Some((0, 0))
    );
    // Within the tolerance of the line, and just past it.
    for (y, want) in [(5e-7, Some((0, 0))), (4e-6, None)] {
        assert_eq!(
            loft_strip_without_area(
                &[
                    vec![line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])],
                    vec![line([10.0, y, 0.0], [20.0, y, 0.0])]
                ],
                1,
                1e-6
            ),
            want,
            "{y}"
        );
    }
    let half = || vec![arc(1.0, 0.0, 0.0, PI)];
    assert_eq!(loft_strip_without_area(&[half(), half()], 1, 1e-6), None);
}

/// The cubic from `(0, 0)` to `(1, 0)` with the inner control points `(0.05, bulge)` and
/// `(0.95, 0)` of weight `w`, and the line `y = 1` over it, the plane turned about x so that
/// `y` runs along `(0, 0.6, 0.8)`.
fn bulge(p: f64, w: f64) -> [Vec<PatchSide>; 2] {
    let at = |x: f64, y: f64| [x, 0.6 * y, 0.8 * y];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![at(0.0, 0.0), at(0.05, p), at(0.95, 0.0), at(1.0, 0.0)];
    let weights = (w != 1.0).then(|| vec![1.0, w, w, 1.0]);
    let c = NurbsCurve::new(knots, points, weights).unwrap();
    let on = Extent1d::new(0.0, 1.0).unwrap();
    [
        vec![PatchSide::new(Curve::Nurbs(c.into()), on)],
        vec![line(at(0.0, 1.0), at(1.0, 1.0))],
    ]
}

/// PF6572: a flat wall's area and side are its curves', not their control polygons'. The ring
/// of [`bulge`]'s control points has the area `1 - 0.475 p`, none at `p = 2 / 0.95` and the
/// other sign past it, while the sheet's is `1 - 0.2925 p` (`∫ 3 t (1 - t)² p dx`) and its
/// curve stays under the line up to `p = 9 / 4` (at `t = 1 / 3`, `y = 4 p / 9`). The pin builds
/// all of them, one face of that area.
#[test]
fn a_flat_wall_under_a_bulge_is_read_from_its_curve() {
    for bulged in [1.0, 2.0, 2.1, 2.0 / 0.95, 2.11, 2.2] {
        let [low, high] = bulge(bulged, 1.0);
        for sections in [[low.clone(), high.clone()], [high, low]] {
            for degree in [1, 3] {
                let m = made(&sections, degree, Scope::Full);
                assert_eq!(counts(&m.body), ([1, 4, 4], 4), "{bulged}");
                let face = m.body.faces().next().unwrap();
                assert!(matches!(face.surface(), Surface::Plane(_)), "{bulged}");
                near(area_of(&m.body), 1.0 - 0.2925 * bulged, 1e-10);
                assert_eq!(sampled_on(&m), [], "{bulged}");
            }
        }
    }
}

/// [`a_flat_wall_under_a_bulge_is_read_from_its_curve`] with weights: at 0.5 the curve stays
/// under the line past the same cancellation of its control polygon. The area under it is
/// integrated here.
#[test]
fn a_flat_wall_under_a_weighted_bulge_is_read_from_its_curve() {
    let w = 0.5;
    let under = |p: f64| {
        let f = |t: f64| {
            let s = 1.0 - t;
            let (b1, b2) = (3.0 * t * s * s, 3.0 * t * t * s);
            let (d1, d2) = (3.0 * s * (s - 2.0 * t), 3.0 * t * (2.0 * s - t));
            let den = s * s * s + w * (b1 + b2) + t * t * t;
            let dden = -3.0 * s * s + w * (d1 + d2) + 3.0 * t * t;
            let x = w * (0.05 * b1 + 0.95 * b2) + t * t * t;
            let dx = w * (0.05 * d1 + 0.95 * d2) + 3.0 * t * t;
            w * p * b1 / den * (dx * den - x * dden) / (den * den)
        };
        // Simpson's rule, whose error is far under the bound asked at 2000 steps.
        let h = 1.0 / 2000.0;
        let sum: f64 = (0..1000)
            .map(|i| 2.0 * f64::from(i) * h)
            .map(|t| f(t) + 4.0 * f(t + h) + f(t + 2.0 * h))
            .sum();
        sum * h / 3.0
    };
    for bulged in [1.0, 2.1, 2.0 / 0.95, 2.11, 2.6] {
        let m = made(&bulge(bulged, w), 1, Scope::Full);
        assert_eq!(counts(&m.body), ([1, 4, 4], 4), "{bulged}");
        near(area_of(&m.body), 1.0 - under(bulged), 1e-10);
    }
}

/// A bulge that passes the line opposite folds the wall over itself, whatever area its two
/// parts leave: past `p = 9 / 4` where the areas differ, at `p = 1 / 0.2925` where they cancel,
/// and past it. A weighted bulge passes it where its own top does, `6 p t (1 - t)² / (1 + 3 t
/// (1 - t)) = 1` at weights of 2. Just under, the wall is built, and where the two only touch it
/// is not called folded. The pin builds them all (bug:loft-sheet-crosses-itself).
#[test]
fn a_bulge_past_the_line_opposite_is_folded() {
    // The bulge whose curve reaches the line with weights `w`, its top found by thirds.
    let reach = |w: f64| {
        let y = |t: f64| {
            let (s, b) = (1.0 - t, 3.0 * t * (1.0 - t));
            w * b * s / (s * s * s + w * b + t * t * t)
        };
        let (mut a, mut b) = (0.0, 1.0);
        for _ in 0..200 {
            let (c, d) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
            if y(c) < y(d) { a = c } else { b = d }
        }
        1.0 / y(0.5 * (a + b))
    };
    near(reach(1.0), 2.25, 1e-12);
    for w in [1.0, 2.0, 0.5] {
        let top = reach(w);
        for degree in [1, 3] {
            for over in [1.0 + 1e-3, 1.02, 1.3, 1.8] {
                let r = refused(&bulge(top * over, w), degree);
                assert!(matches!(r, LoftRefusal::Folded { .. }), "{w} {over}: {r:?}");
            }
            let under = made(&bulge(top * (1.0 - 1e-3), w), degree, Scope::Full);
            assert_eq!(counts(&under.body), ([1, 4, 4], 4), "{w}");
            let touch = loft_sheet(
                &bulge(top, w),
                degree,
                [Leave::default(); 2],
                &mut PlainCx::new().cx(&Document::default()),
            );
            let touch = touch.unwrap();
            assert_eq!(counts(&touch.body), ([1, 4, 4], 4), "{w}");
            // built with its touch not settled, and said so
            assert_eq!(sampled_on(&touch), [Owed::FlatWallFold], "{w}");
        }
    }
    // The two parts of the area cancel.
    let r = refused(&bulge(1.0 / 0.2925, 1.0), 1);
    assert!(matches!(r, LoftRefusal::Folded { .. }), "{r:?}");
}

/// The sheet between two curves asked without a check: what it is built as is asserted, or its
/// refusal.
fn asked(sections: &[Vec<PatchSide>]) -> Result<Made<LoftSheet>, MakeError> {
    loft_sheet(
        sections,
        1,
        [Leave::default(); 2],
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// The curve of the control points `points` with the inner knots `inner`, and the line `y = 1`
/// over it from `x = 0` to 1, in either order.
fn under_a_line(degree: usize, inner: &[f64], points: &[[f64; 2]]) -> [[Vec<PatchSide>; 2]; 2] {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(inner);
    knots.extend(vec![1.0; degree + 1]);
    let knots = KnotVector::new(degree, knots).unwrap();
    let points = points.iter().map(|&[x, y]| [x, y, 0.0]).collect();
    let c = NurbsCurve::new(knots, points, None).unwrap();
    let on = Extent1d::new(0.0, 1.0).unwrap();
    let low = vec![PatchSide::new(Curve::Nurbs(c.into()), on)];
    let high = vec![line([0.0, 1.0, 0.0], [1.0, 1.0, 0.0])];
    [[low.clone(), high.clone()], [high, low]]
}

/// PF6572: a pass over the line opposite is a fold from a few zones on, and one of less than the
/// zone is neither called a fold nor passed over in silence. Three zones under it owes nothing.
#[test]
fn a_shallow_pass_over_the_line_opposite_is_folded() {
    let zone = Document::default().resolution().zone().mm();
    let over = |zones: f64| {
        let [low, high] = bulge(2.25 * (1.0 + zones * zone), 1.0);
        [[low.clone(), high.clone()], [high, low]]
    };
    for zones in [3.0, 10.0, 100.0] {
        for sections in over(zones) {
            let r = refusal(asked(&sections));
            assert!(matches!(r, LoftRefusal::Folded { .. }), "{zones}: {r:?}");
        }
    }
    for (zones, owed) in [(-3.0, vec![]), (0.3, vec![Owed::FlatWallFold])] {
        for sections in over(zones) {
            let m = asked(&sections).unwrap();
            assert_eq!(counts(&m.body), ([1, 4, 4], 4), "{zones}");
            assert_eq!(sampled_on(&m), owed, "{zones}");
        }
    }
}

/// A pass over the line whose top is far from the middle of its stretch: `y - 1` is
/// `(t - 0.3) (r - t)^5 / (0.3 r^5)` at `x = t`, over the line from 0.3 to `r` and highest a sixth
/// of the way. At `r` = 0.4 its top is 2.2e-5 over the line and its middle 5e-6, within the
/// zone; at 0.36 the top is within the zone too.
#[test]
fn a_pass_with_its_top_away_from_the_middle_is_folded() {
    let sections = |r: f64| {
        // Bernstein coefficients, a linear factor (its values at 0 and 1) at a time
        let mut y = vec![1.0 / (0.3 * fmath::powi(r, 5))];
        for [at_0, at_1] in [[-0.3, 0.7]].into_iter().chain([[r, r - 1.0]; 5]) {
            let n = y.len();
            y = (0..=n)
                .map(|i| {
                    let low = if i < n {
                        y[i] * (n - i) as f64 * at_0
                    } else {
                        0.0
                    };
                    let high = if i > 0 {
                        y[i - 1] * i as f64 * at_1
                    } else {
                        0.0
                    };
                    (low + high) / n as f64
                })
                .collect();
        }
        let points: Vec<[f64; 2]> = y
            .iter()
            .enumerate()
            .map(|(i, y)| [i as f64 / 6.0, 1.0 + y])
            .collect();
        under_a_line(6, &[], &points)
    };
    for r in [0.45, 0.4] {
        for s in sections(r) {
            let got = refusal(asked(&s));
            assert!(matches!(got, LoftRefusal::Folded { .. }), "{r}: {got:?}");
        }
    }
    for s in sections(0.36) {
        let m = asked(&s).unwrap();
        assert_eq!(counts(&m.body), ([1, 4, 4], 4));
        assert!(sampled_on(&m).contains(&Owed::FlatWallFold));
    }
}

/// A side that runs along the line opposite for a while: where it comes back the wall is pinched
/// to nothing there, built and owed for; where it goes on to the other side, the wall is folded.
#[test]
fn a_side_that_runs_along_the_line_opposite_is_owed_or_folded() {
    let along = |last: f64| {
        let at = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0];
        let points = at.map(|x| {
            let y = if x <= 0.0 {
                0.0
            } else if x >= 1.0 {
                last
            } else {
                1.0
            };
            [x, y]
        });
        under_a_line(3, &[0.25, 0.5, 0.75], &points)
    };
    for s in along(0.0) {
        let m = asked(&s).unwrap();
        assert_eq!(counts(&m.body), ([1, 4, 4], 4));
        assert!(sampled_on(&m).contains(&Owed::FlatWallFold));
    }
    for s in along(3.0) {
        let got = refusal(asked(&s));
        assert!(matches!(got, LoftRefusal::Folded { .. }), "{got:?}");
    }
}

/// Weights far apart leave the area's bound wide: the wall is never called folded for it.
#[test]
fn a_wall_beside_weights_far_apart_is_not_called_folded() {
    for w in [1e-6, 1e-3, 1e3, 1e6] {
        // the curve stays within its control polygon, under the line
        let [low, high] = bulge(0.9, w);
        for sections in [[low.clone(), high.clone()], [high, low]] {
            let m = asked(&sections).unwrap_or_else(|e| panic!("{w}: {e:?}"));
            assert_eq!(counts(&m.body), ([1, 4, 4], 4), "{w}");
            let plane = matches!(m.body.faces().next().unwrap().surface(), Surface::Plane(_));
            assert!(plane || sampled_on(&m) == [Owed::FlatWallFold], "{w}");
        }
    }
}
