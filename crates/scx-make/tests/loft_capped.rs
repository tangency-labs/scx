// Written for solidcorex. Apache-2.0.
//! Capped lofts through sections given curve by curve (`loft_capped`, research 88,
//! make-primitives slice 4): the pin's skin primitive with `cap`, whose inside sections may be
//! closed wires in space. Volumes are held to closed forms of the construction: the skin of
//! degree `n` through `n + 1` sections is the Lagrange interpolation of their control points at
//! the sections' parameters, the chord lengths of each column of control points averaged over the
//! columns (the pin's `param_values`), so its volume is a polynomial integral, done here by
//! Gauss-Legendre rules exact for its degree.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    End, LoftCapped, LoftError, LoftRefusal, LoftRules, LoftSheet, SectionCurve, loft_capped,
    loft_capped_loops,
};
use scx_make::{Made, MakeError, PatchSide};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;

type P = [f64; 3];

fn p(a: P) -> Point3 {
    Point3::from_array(a)
}

fn line(a: P, b: P) -> PatchSide {
    let c = Line::new(p(a), p(b) - p(a)).unwrap();
    PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

fn ring(at: &[P]) -> Vec<PatchSide> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// The circle of radius `r` about the z axis at `z`, counter-clockwise about +z or not.
fn circle(r: f64, z: f64, ccw: bool) -> Vec<PatchSide> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
    let c = Circle::new(frame.unwrap(), Length::from_mm(r), sense).unwrap();
    vec![PatchSide::new(
        Curve::Circle(c),
        Extent1d::new(0.0, TAU).unwrap(),
    )]
}

fn dot(q: P) -> Vec<PatchSide> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, vec![q, q], None).unwrap();
    vec![PatchSide::new(
        Curve::Nurbs(c.into()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )]
}

fn cx_doc() -> Document {
    Document::default()
}

#[track_caller]
fn built(sections: &[Vec<PatchSide>], degree: usize) -> Made<LoftCapped> {
    let m = loft_capped(
        sections,
        degree,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&cx_doc()),
    )
    .unwrap();
    let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&cx_doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    m
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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

#[track_caller]
fn near(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want.abs(), "{got} vs {want}");
}

#[track_caller]
fn refused(sections: &[Vec<PatchSide>], degree: usize) -> LoftRefusal {
    match loft_capped(
        sections,
        degree,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&cx_doc()),
    ) {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// Gauss-Legendre nodes and weights on `[0, 1]`, exact to degree 7.
const GAUSS: [(f64, f64); 4] = [
    (0.069_431_844_202_973_71, 0.173_927_422_568_726_93),
    (0.330_009_478_207_571_9, 0.326_072_577_431_273_07),
    (0.669_990_521_792_428_1, 0.326_072_577_431_273_07),
    (0.930_568_155_797_026_3, 0.173_927_422_568_726_93),
];

/// The quadratic through `(0, a)`, `(m, b)` and `(1, c)`, and its derivative, at `v`.
fn lagrange(m: f64, [a, b, c]: [Vec3; 3], v: f64) -> (Vec3, Vec3) {
    let l0 = (v - m) * (v - 1.0) / m;
    let l1 = v * (v - 1.0) / (m * (m - 1.0));
    let l2 = v * (v - m) / (1.0 - m);
    let d0 = (2.0 * v - m - 1.0) / m;
    let d1 = (2.0 * v - 1.0) / (m * (m - 1.0));
    let d2 = (2.0 * v - m) / (1.0 - m);
    (a * l0 + b * l1 + c * l2, a * d0 + b * d1 + c * d2)
}

/// A capped loft of degree 2 through three squares: the first at z 0, the last at z 2, and
/// between them one bent along its diagonals, its corners at z `1 + a` and `1 - a/3` by turns, so
/// it lies in no plane. Each wall is ruled between two corner columns; its volume by the
/// divergence theorem, `V = 1/3 ∮ x · n dA`, is the integral of a polynomial of degree 5 along
/// the loft and 2 across, plus the last cap's `1/3 · 2 · 4`.
#[test]
fn a_capped_loft_through_a_bent_square() {
    let a = 0.3;
    let corners = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
    let lift = [a, -a / 3.0, a, -a / 3.0];
    let sq = |z: [f64; 4]| -> Vec<[f64; 3]> {
        corners
            .iter()
            .zip(z)
            .map(|(c, z)| [c[0], c[1], z])
            .collect()
    };
    let rows = [sq([0.0; 4]), sq(lift.map(|l| 1.0 + l)), sq([2.0; 4])];
    let sections: Vec<Vec<PatchSide>> = rows.iter().map(|r| ring(r)).collect();
    let m = built(&sections, 2);
    assert!(m.faces.caps[0].is_some() && m.faces.caps[1].is_some());
    // The middle parameter: each column's chord share, averaged over the five columns (the
    // closed ring's first corner again last).
    let share = |k: usize| {
        let (q0, q1, q2) = (p(rows[0][k]), p(rows[1][k]), p(rows[2][k]));
        let d1 = q0.distance(q1);
        d1 / (d1 + q1.distance(q2))
    };
    let m_v = ([0, 1, 2, 3, 0].map(share).iter().sum::<f64>()) / 5.0;
    let mut v3 = 0.0;
    for k in 0..4 {
        let j = (k + 1) % 4;
        let col = |k: usize| [0, 1, 2].map(|r| Vec3::from_array(rows[r][k]));
        let (ck, cj) = (col(k), col(j));
        for &(u, wu) in &GAUSS {
            for &(v, wv) in &GAUSS {
                let (pk, dk) = lagrange(m_v, ck, v);
                let (pj, dj) = lagrange(m_v, cj, v);
                let s = pk * (1.0 - u) + pj * u;
                let su = pj - pk;
                let sv = dk * (1.0 - u) + dj * u;
                v3 += wu * wv * s.dot(su.cross(sv));
            }
        }
    }
    near(volume(&m.body), (v3 + 2.0 * 4.0) / 3.0);
}

/// Circles of radius 1, 1.5 and 1 at z 0, 1 and 2, quadratic across: each column's middle
/// parameter is 1/2 by symmetry, so the section at `v` is the circle of radius
/// `1 + 2v - 2v^2` at `z = 2v`, and the volume is `2 pi ∫ r^2 dv`. Sections wound clockwise
/// are turned round together and give the same solid.
#[test]
fn a_capped_loft_through_circles_is_its_solid_of_revolution() {
    let want = 2.0
        * PI
        * GAUSS
            .iter()
            .map(|&(v, w)| {
                let r = 1.0 + 2.0 * v - 2.0 * v * v;
                w * r * r
            })
            .sum::<f64>();
    for ccw in [true, false] {
        let s = [
            circle(1.0, 0.0, ccw),
            circle(1.5, 1.0, ccw),
            circle(1.0, 2.0, ccw),
        ];
        let m = built(&s, 2);
        near(volume(&m.body), want);
        for cap in m.faces.caps {
            let f = m.body.face(cap.unwrap()).unwrap();
            assert!(matches!(f.surface(), Surface::Plane(_)));
        }
    }
}

/// The rig's `ladder/04-spline-profiles/007-loft-three-circles` (PF2123): circles of radii
/// 20, 10, 20 at z = 0, 20, 40 skin to the surface whose section at `v` is the circle of
/// radius `20 - 40 v + 40 v^2` (at least 10) at `z = 40 v`, volume `22400 pi / 3`. Its middle
/// control row is the point `(0, 0, 20)` (`2 * 10 - (20 + 20) / 2 = 0`), off the surface:
/// the Full check proves the surface regular and passes it clean.
#[test]
fn a_waisted_loft_whose_middle_row_is_a_point_checks_clean() {
    let s = [
        circle(20.0, 0.0, true),
        circle(10.0, 20.0, true),
        circle(20.0, 40.0, true),
    ];
    let m = built(&s, 2);
    near(volume(&m.body), 22400.0 * PI / 3.0);
}

/// A circle to a point is a cone, capped at the circle only.
#[test]
fn a_capped_loft_to_a_point_is_a_cone() {
    let m = built(&[circle(2.0, 0.0, true), dot([0.0, 0.0, 3.0])], 1);
    assert!(m.faces.caps[0].is_some() && m.faces.caps[1].is_none());
    near(volume(&m.body), PI * 4.0 * 3.0 / 3.0);
}

/// What has no cap is refused before any skin, by name.
#[test]
fn capped_lofts_without_caps_are_refused() {
    let open = vec![line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])];
    let open2 = vec![line([0.0, 0.0, 1.0], [1.0, 0.0, 1.0])];
    assert_eq!(refused(&[open, open2], 1), LoftRefusal::CapOpen);
    // the last section the first again
    let s = [
        circle(1.0, 0.0, true),
        circle(2.0, 1.0, true),
        circle(1.0, 0.0, true),
    ];
    assert_eq!(refused(&s, 2), LoftRefusal::CapOpen);
    // a bent last section
    let bent = ring(&[
        [1.0, 1.0, 1.3],
        [-1.0, 1.0, 0.7],
        [-1.0, -1.0, 1.3],
        [1.0, -1.0, 0.7],
    ]);
    let flat = ring(&[
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
    ]);
    assert_eq!(
        refused(&[flat.clone(), bent], 1),
        LoftRefusal::CapOffPlane { end: End::End }
    );
    // sections in one plane
    assert_eq!(
        refused(&[circle(1.0, 0.0, true), circle(2.0, 0.0, true)], 1),
        LoftRefusal::CapFlat
    );
}

/// The circle of radius `r` about `(x, 0, z)`, counter-clockwise about +z or not.
fn circle_at(x: f64, r: f64, z: f64, ccw: bool) -> Vec<PatchSide> {
    let frame = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
    let c = Circle::new(frame, Length::from_mm(r), sense).unwrap();
    vec![PatchSide::new(
        Curve::Circle(c),
        Extent1d::new(0.0, TAU).unwrap(),
    )]
}

/// The square of half-width `h` about the z axis at `z`, counter-clockwise about +z.
fn square_at(h: f64, z: f64) -> Vec<PatchSide> {
    ring(&[[-h, -h, z], [h, -h, z], [h, h, z], [-h, h, z]])
}

#[track_caller]
fn built_loops(sections: &[Vec<Vec<PatchSide>>], degree: usize) -> Made<LoftCapped> {
    let m = loft_capped_loops(
        sections,
        degree,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&cx_doc()),
    )
    .unwrap();
    let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&cx_doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    m
}

#[track_caller]
fn refused_loops(sections: &[Vec<Vec<PatchSide>>]) -> LoftRefusal {
    match loft_capped_loops(
        sections,
        1,
        LoftRules::as_saved(),
        &mut PlainCx::new().cx(&cx_doc()),
    ) {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// The app's tapered round passage (#2435): a ring of radii 20 and 12 at z = 0 lofted to one of
/// 14 and 8 at z = 30, the walls the cones between, so the solid is the outer frustum less the
/// inner, `pi h / 3 (R^2 + R r + r^2)` each. Either winding of either loop, either way along.
#[test]
fn a_loft_through_rings_keeps_its_passage() {
    let want = PI * 30.0 / 3.0 * ((400.0 + 280.0 + 196.0) - (144.0 + 96.0 + 64.0));
    for (outer_ccw, hole_ccw) in [(true, true), (true, false), (false, true)] {
        let a = vec![circle(20.0, 0.0, outer_ccw), circle(12.0, 0.0, hole_ccw)];
        let b = vec![circle(14.0, 30.0, outer_ccw), circle(8.0, 30.0, hole_ccw)];
        for sections in [vec![a.clone(), b.clone()], vec![b, a]] {
            let m = built_loops(&sections, 1);
            near(volume(&m.body), want);
            assert_eq!(m.faces.holes.len(), 1);
            assert!(!m.faces.holes[0].faces.is_empty());
            for cap in m.faces.caps {
                let cap = cap.unwrap();
                assert_eq!(m.body.face(cap).unwrap().loops().count(), 2);
            }
        }
    }
}

/// A square passage through three sections, as the app's (#2435) but half-widths 20, 12, 20 at
/// z = 0, 20, 40 about a hole half as wide (the app's 20, 10, 20 puts the skin's middle control
/// row on the axis, a row `scx_check` flags as degenerate: coord test gaps). The sections are
/// evenly apart in every column, so the quadratic skin's half-width at `z = 40 t` is
/// `12 + 8 (2t - 1)^2` and its section `3 h^2`: `40 * 3 * (144 + 64 + 64 / 5)` = 26496.
#[test]
fn a_loft_through_square_rings_narrows_both_walls_together() {
    let sections: Vec<Vec<Vec<PatchSide>>> = [(20.0, 0.0), (12.0, 20.0), (20.0, 40.0)]
        .iter()
        .map(|&(h, z)| vec![square_at(h, z), square_at(h / 2.0, z)])
        .collect();
    let m = built_loops(&sections, 2);
    near(volume(&m.body), 26_496.0);
    assert_eq!(m.faces.walls.len(), 4);
    assert_eq!(m.faces.holes[0].faces.len(), 4);
}

/// Two holes, paired by order: a square of half-width 20 with circles of radius 3 at x = -8 and
/// 5 at x = 8, lofted straight up 20, is the prism `(1600 - 34 pi) 20`.
#[test]
fn holes_pair_by_order() {
    let at = |z| {
        vec![
            square_at(20.0, z),
            circle_at(-8.0, 3.0, z, true),
            circle_at(8.0, 5.0, z, false),
        ]
    };
    let m = built_loops(&[at(0.0), at(20.0)], 1);
    near(volume(&m.body), (1600.0 - 34.0 * PI) * 20.0);
    assert_eq!(m.faces.holes.len(), 2);
}

/// The sources of a hole's walls, wall by wall.
fn hole_sources(hole: &LoftSheet) -> Vec<Vec<SectionCurve>> {
    hole.faces.iter().map(|f| f.sources.clone()).collect()
}

/// Curve `curve` of each of `sections` sections.
fn on_each(sections: usize, curve: usize) -> Vec<SectionCurve> {
    (0..sections)
        .map(|section| SectionCurve { section, curve })
        .collect()
}

/// PF1787 (SolidCraft's `a_loft_through_holed_sections_keeps_the_hole_and_names_its_walls`):
/// a hole's walls name the hole's curves on every section, as the outer walls name theirs. A
/// hole loop is turned, so it runs on its negated domain; its walls were named by the pieces'
/// places on the unturned one, and so named nothing. A ring (circles of radius 20 about 12 at
/// z 0 and 20, the app's case), the two holes of `holes_pair_by_order`, and a square hole of
/// four lines, each wall one line.
#[test]
fn a_hole_s_walls_name_the_hole_s_curves() {
    // the app's ring: its bore one wall, from the hole's one circle on both sections
    let ring = |z| vec![circle(20.0, z, true), circle(12.0, z, true)];
    let m = built_loops(&[ring(0.0), ring(20.0)], 1);
    near(volume(&m.body), PI * (400.0 - 144.0) * 20.0);
    assert!(!m.faces.walls.is_empty());
    assert!(m.faces.walls.iter().all(|w| w.sources == on_each(2, 0)));
    let [hole] = m.faces.holes.as_slice() else {
        panic!("{} holes", m.faces.holes.len())
    };
    assert!(!hole.faces.is_empty());
    for s in hole_sources(hole) {
        assert_eq!(s, on_each(2, 0));
    }
    // two holes, each its own circle
    let at = |z| {
        vec![
            square_at(20.0, z),
            circle_at(-8.0, 3.0, z, true),
            circle_at(8.0, 5.0, z, false),
        ]
    };
    let m = built_loops(&[at(0.0), at(20.0)], 1);
    assert_eq!(m.faces.holes.len(), 2);
    for hole in &m.faces.holes {
        assert!(!hole.faces.is_empty());
        for s in hole_sources(hole) {
            assert_eq!(s, on_each(2, 0));
        }
    }
    // a square hole of four lines through three sections: each wall one line, all four named
    let sections: Vec<Vec<Vec<PatchSide>>> = [(20.0, 0.0), (12.0, 20.0), (20.0, 40.0)]
        .iter()
        .map(|&(h, z)| vec![square_at(h, z), square_at(h / 2.0, z)])
        .collect();
    let m = built_loops(&sections, 2);
    let [hole] = m.faces.holes.as_slice() else {
        panic!("{} holes", m.faces.holes.len())
    };
    let mut named: Vec<usize> = Vec::new();
    for s in hole_sources(hole) {
        let curve = s.first().map(|c| c.curve).unwrap();
        assert_eq!(s, on_each(3, curve));
        named.push(curve);
    }
    named.sort_unstable();
    assert_eq!(named, [0, 1, 2, 3]);
}

/// What a loft with holes refuses, before any skin: sections without as many loops, a hole off
/// its end's cap plane, and a hole that closes to a point.
#[test]
fn lofts_with_holes_are_refused_up_front() {
    let ring_at = |z| vec![circle(20.0, z, true), circle(12.0, z, true)];
    assert_eq!(
        refused_loops(&[ring_at(0.0), vec![circle(14.0, 30.0, true)]]),
        LoftRefusal::Loops {
            section: 1,
            count: 1
        }
    );
    assert_eq!(
        refused_loops(&[Vec::new(), ring_at(30.0)]),
        LoftRefusal::Loops {
            section: 0,
            count: 0
        }
    );
    let tilted = vec![circle(20.0, 0.0, true), circle_at(0.0, 12.0, 1.0, true)];
    assert_eq!(
        refused_loops(&[tilted, ring_at(30.0)]),
        LoftRefusal::CapOffPlane { end: End::Start }
    );
    let pinched = vec![circle(20.0, 30.0, true), dot([0.0, 0.0, 30.0])];
    assert_eq!(
        refused_loops(&[ring_at(0.0), pinched]),
        LoftRefusal::CapOpen
    );
}

/// The circle of radius `r` about the z axis at `z` in four arcs, the frame's x turned `turn`
/// radians about z, the arcs starting at `from` radians from the global x (counter-clockwise).
fn arcs_at(r: f64, z: f64, turn: f64, from: f64) -> Vec<PatchSide> {
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, x).unwrap();
    let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    (0..4)
        .map(|k| {
            let a = from - turn + f64::from(k) * PI / 2.0;
            PatchSide::new(Curve::Circle(c), Extent1d::new(a, a + PI / 2.0).unwrap())
        })
        .collect()
}

/// SolidCraft #3111 and #2570: the skin pairs each side of a square with the arc of the same
/// index, point by point along the arc's own NURBS form, the pin's circle twin (equal rational
/// quadratic spans of at most a quarter turn over the arc). The wall is then one span per arc
/// and the solid does not depend on where the circle's frame starts its angle: a frame whose x
/// lies inside every arc (the quarter grid from x would split each arc in two, pairing the
/// points differently) gives the same walls and volume as one whose x starts an arc.
#[test]
fn a_square_to_a_circle_of_quarter_arcs_skins_each_arc_as_one_span() {
    let square = square_at(10.0, 0.0);
    let from = 1.25 * PI; // the square's first side runs from (-h, -h), at 225 degrees
    let mut volumes = Vec::new();
    for turn in [0.0, PI / 4.0, 0.3] {
        let m = built(&[square.clone(), arcs_at(10.0, 20.0, turn, from)], 1);
        assert_eq!(m.faces.walls.len(), 4, "turn {turn}");
        volumes.push(volume(&m.body));
    }
    for v in &volumes[1..] {
        assert!((v - volumes[0]).abs() <= 1e-12 * volumes[0], "{volumes:?}");
    }
    // between the circle's cylinder and the square's prism
    assert!(volumes[0] > PI * 100.0 * 20.0 && volumes[0] < 400.0 * 20.0);
}

/// A hole circle given on a plane facing the other way (PF1705, SolidCraft 12-07): a square of
/// half-width 20 with a bore of radius 5, lofted straight up 20, the top's circle the bottom's
/// curve set on a frame whose normal is -z (either x axis, either sense). The bore stays
/// straight, so the solid is the prism `(1600 - 25 pi) 20`; a quarter-turned pairing twists the
/// bore into a ruled hyperboloid and grows the solid.
#[test]
fn a_hole_on_an_opposite_frame_stays_straight() {
    let want = (1600.0 - 25.0 * PI) * 20.0;
    let on = |z: f64, normal: Vec3, x: Vec3, sense| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), normal, x).unwrap();
        let c = Circle::new(frame, Length::from_mm(5.0), sense).unwrap();
        vec![PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(0.0, TAU).unwrap(),
        )]
    };
    let bottom = on(0.0, Vec3::Z, Vec3::X, Sense::Reversed);
    for (normal, x, sense) in [
        (Vec3::Z, Vec3::X, Sense::Reversed),
        (-Vec3::Z, Vec3::X, Sense::Forward),
        (-Vec3::Z, Vec3::Y, Sense::Forward),
        (-Vec3::Z, Vec3::X, Sense::Reversed),
        (Vec3::Z, Vec3::Y, Sense::Forward),
    ] {
        let sections = [
            vec![square_at(20.0, 0.0), bottom.clone()],
            vec![square_at(20.0, 20.0), on(20.0, normal, x, sense)],
        ];
        let m = built_loops(&sections, 1);
        let got = volume(&m.body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{normal:?} {x:?} {sense:?}: {got} vs {want}"
        );
    }
}

/// The bore of [`a_hole_on_an_opposite_frame_stays_straight`] with the top circle's frame
/// turned by other than a quarter turn (PF1720): no knot of its form lies where the bottom's
/// start pairs, so it is begun again at its point nearest that start, and the bore stays
/// straight for any turn, either normal and either sense. The pin turns a circle after a circle
/// the same way since #34340 (`a_loft_between_holed_squares_keeps_a_straight_bore_wherever_its_circles_start`,
/// whose references are among these).
#[test]
fn a_hole_on_a_frame_turned_any_way_stays_straight() {
    let want = (1600.0 - 25.0 * PI) * 20.0;
    let on = |z: f64, normal: Vec3, x: Vec3, sense| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), normal, x).unwrap();
        let c = Circle::new(frame, Length::from_mm(5.0), sense).unwrap();
        vec![PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(0.0, TAU).unwrap(),
        )]
    };
    let bottom = on(0.0, Vec3::Z, Vec3::X, Sense::Reversed);
    // with the pin's #34340 references: +y, and (-0.6, 0.8) (126.87 degrees)
    let pin = fmath::atan2(0.8, -0.6).to_degrees();
    for degrees in [30.0_f64, 45.0, 90.0, pin, 137.0, 200.0, 311.5] {
        let a = degrees.to_radians();
        let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        for (normal, sense) in [
            (Vec3::Z, Sense::Reversed),
            (-Vec3::Z, Sense::Forward),
            (-Vec3::Z, Sense::Reversed),
            (Vec3::Z, Sense::Forward),
        ] {
            let sections = [
                vec![square_at(20.0, 0.0), bottom.clone()],
                vec![square_at(20.0, 20.0), on(20.0, normal, x, sense)],
            ];
            let m = built_loops(&sections, 1);
            let got = volume(&m.body);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{degrees} {normal:?} {sense:?}: {got} vs {want}"
            );
        }
    }
}

/// The full circle of radius `r` about `at`, on a plane tilted `tilt` radians about x, begun
/// `turn` radians from x.
fn tilted_circle(at: P, tilt: f64, turn: f64, r: f64, sense: Sense) -> Vec<PatchSide> {
    let (sin, cos) = (fmath::sin(tilt), fmath::cos(tilt));
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let normal = Vec3::new(0.0, -sin, cos);
    let frame = Frame::new(p(at), normal, Vec3::new(c, s * cos, s * sin)).unwrap();
    let circle = Circle::new(frame, Length::from_mm(r), sense).unwrap();
    vec![PatchSide::new(
        Curve::Circle(circle),
        Extent1d::new(0.0, TAU).unwrap(),
    )]
}

/// A ring lofted to a tilted ring (PF7234): the outer circle and the hole start at one angle, the
/// one the first ring's is turned to with its plane, wherever each circle was begun, so neither wall
/// is twisted. Straight between circles of radius `r` tilted by `a` about x, the slice at `v` is
/// an ellipse of area vector `pi r^2 (0, -v sin a, 1 - v + v cos a)`, whose middle goes the way
/// `(0, y, z)` from the first to the second: `pi r^2 (z (1 + cos a) - y sin a) / 2` in all.
#[test]
fn a_ring_to_a_tilted_ring_is_not_twisted() {
    for (y, z, tilt) in [
        (-20.0, 14.0, 60.0_f64),
        (-22.0, 22.0, 90.0),
        (-6.0, 20.0, 30.0),
    ] {
        let a = tilt.to_radians();
        let want = PI * (100.0 - 16.0) * (z * (1.0 + fmath::cos(a)) - y * fmath::sin(a)) / 2.0;
        for turns in [[0.0; 4], [0.0, 0.0, 1.0, 4.0], [0.7, 2.0, 0.0, -1.0]] {
            let [o0, i0, o1, i1] = turns;
            let sections = [
                vec![
                    tilted_circle([0.0; 3], 0.0, o0, 10.0, Sense::Forward),
                    tilted_circle([0.0; 3], 0.0, i0, 4.0, Sense::Reversed),
                ],
                vec![
                    tilted_circle([0.0, y, z], a, o1, 10.0, Sense::Forward),
                    tilted_circle([0.0, y, z], a, i1, 4.0, Sense::Reversed),
                ],
            ];
            let got = volume(&built_loops(&sections, 1).body);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{tilt} {turns:?}: {got} vs {want}"
            );
        }
    }
}

/// A circle moved far aside in a parallel plane: its point nearest the first one's start is half
/// a turn from it. The straight wall is an oblique cone's, of the upright one's volume
/// `pi h (r^2 + r s + s^2) / 3`; and a loft from a square is sheared, which keeps its volume too.
#[test]
fn a_circle_moved_aside_is_not_twisted() {
    let round = |x: f64, turn, r| tilted_circle([x, 0.0, 20.0], 0.0, turn, r, Sense::Forward);
    let (r, s) = (5.0, 3.0);
    let want = PI * 20.0 * (r * r + r * s + s * s) / 3.0;
    for turn in [0.0, 1.0, PI] {
        let first = tilted_circle([0.0; 3], 0.0, 0.0, r, Sense::Forward);
        let got = volume(&built(&[first, round(30.0, turn, s)], 1).body);
        assert!((got - want).abs() <= 1e-9 * want, "{turn}: {got} vs {want}");
    }
    // The square as one curve, as the circle is.
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let corner = |k: usize| [[10.0, 0.0], [0.0, 10.0], [-10.0, 0.0], [0.0, -10.0]][k % 4];
    let corners = (0..5).map(|k| [corner(k)[0], corner(k)[1], 0.0]).collect();
    let square = vec![PatchSide::new(
        Curve::Nurbs(NurbsCurve::new(knots, corners, None).unwrap().into()),
        Extent1d::new(0.0, 4.0).unwrap(),
    )];
    let from_square = |x| volume(&built(&[square.clone(), round(x, 0.0, 6.0)], 1).body);
    let (upright, aside) = (from_square(0.0), from_square(30.0));
    assert!(
        (upright - aside).abs() <= 1e-9 * upright,
        "{upright} {aside}"
    );
}

/// An arch through circles standing on a ring of radius 15 about y, at the angles 210, 180, 0 and
/// -30 degrees (PF7234): the two in the middle lie in one plane and face opposite ways, half a turn
/// apart, and of all half turns the one about the line square to the way between their centres
/// leaves the wall straight. Every circle then has its point `t` at `y = r sin t`, `t` counted from
/// the ring's outside, so along the loft each line of the wall's net keeps its `y`, whatever
/// start each circle was given and however the skin runs between them.
#[test]
fn an_arch_between_circles_in_one_plane_is_not_twisted() {
    let (r, y, h) = (3.0, Vec3::new(0.0, 1.0, 0.0), 0.75_f64.sqrt());
    let out = [[-h, -0.5], [-1.0, 0.0], [1.0, 0.0], [h, -0.5]].map(|[x, z]| Vec3::new(x, 0.0, z));
    let mut volumes = Vec::new();
    for turn in [0.0, 1.0, PI, 4.0] {
        let sections = [0, 1, 2, 3].map(|k| {
            let (s, c) = (fmath::sin(turn * k as f64), fmath::cos(turn * k as f64));
            let (at, n) = (Point3::ORIGIN + out[k] * 15.0, y.cross(out[k]));
            let frame = Frame::new(at, n, out[k] * c + y * s).unwrap();
            vec![PatchSide::new(
                Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
                Extent1d::new(0.0, TAU).unwrap(),
            )]
        });
        let made = built(&sections, 3);
        let mut walls = 0;
        for face in made.body.faces() {
            let Surface::Nurbs(net) = face.surface() else {
                continue;
            };
            let rows: Vec<&[[f64; 3]]> = net.points().rows().collect();
            let level = |line: &[f64]| line.iter().all(|y| (y - line[0]).abs() < 1e-9);
            let along: Vec<Vec<f64>> = rows
                .iter()
                .map(|row| row.iter().map(|p| p[1]).collect())
                .collect();
            let across: Vec<Vec<f64>> = (0..rows[0].len())
                .map(|j| rows.iter().map(|row| row[j][1]).collect())
                .collect();
            assert!(
                [&along, &across].iter().any(|n| n.iter().all(|l| level(l))),
                "{turn}: {along:?}"
            );
            walls += 1;
        }
        assert!(walls > 0);
        volumes.push(volume(&made.body));
    }
    for v in &volumes {
        assert!((v - volumes[0]).abs() <= 1e-9 * volumes[0], "{volumes:?}");
    }
}
