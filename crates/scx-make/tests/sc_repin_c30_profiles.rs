// Written for solidcorex. Apache-2.0.
//! Solidcore's profile sweep, coil and loft tests of repin-c30, each against a figure found
//! without a kernel: #37453 a coil of a spline section with a straight side along a rod, #37433 a
//! loft whose groove's flat floor turns round, #34210 a profile that crosses itself and a side
//! turned through a negative angle.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, loft};
use scx_make::{
    MakeError, Motion, Screw, ScrewAxis, Selection, Span, block, cylinder, extrude, extrude_sheet,
    screw, sweep_selected,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Polycurve, Region, Segment};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-7).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The full check's findings. What it leaves undecided is not among them.
fn listed(b: &Brep) -> Vec<String> {
    scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full)
        .unwrap()
        .list
        .iter()
        .map(|e| format!("{e:?}"))
        .collect()
}

/// The cubic through four control points in two halves (de Casteljau at 1/2).
fn halves([a, b, c, d]: [Point2; 4]) -> [Segment; 2] {
    let mid = |a: Point2, b: Point2| a + (b - a) * 0.5;
    let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    let m = mid(abc, bcd);
    [Segment::cubic(a, ab, abc, m), Segment::cubic(m, bcd, cd, d)]
}

/// #37453: a coil whose section is one closed cubic spline, its first span straight along the
/// wall of a rod of radius 11, coiled about the rod's axis at pitch 4 and bulging 1.5 into the
/// rod (`s = -1`) or out of it (`s = 1`), at radius `11 + s x` and height `z`: the straight span
/// (0, 0) to (0, 1), then the cubics (0, 1) (0, 1.6) (1.5, 1.6) (1.5, 0.5) and (1.5, 0.5)
/// (1.5, -0.6) (0, -0.6) (0, 0) in (x, z).
///
/// The section's area is 2.28 and its moment about the wall `2.25 x 1481 / 2100` (Green's
/// theorem; the straight span adds nothing, the second cubic is the first's mirror). A coil of
/// angle `t` that meets no turn of itself holds `t (11 A + s M)` (Pappus). The coil outside the
/// rod only touches it along the wall, and the coil inside lies within it.
#[test]
fn a_coil_of_a_spline_section_lying_along_a_rod_is_joined_and_cut() {
    let doc = Document::default();
    let (area, moment) = (2.28, 2.25 * 1481.0 / 2100.0);
    let rod = PI * 121.0 * 8.0;
    let body = cylinder(
        &Frame::new(Point3::new(0.0, 0.0, -1.5), Vec3::Z, Vec3::X).unwrap(),
        mm(11.0),
        mm(8.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The meridian plane, its x along +X and its y along +Z.
    let meridian = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let mut wrong = Vec::new();
    for (turns, s, op) in [
        (0.2, -1.0, BooleanOp::Subtract),
        (0.2, -1.0, BooleanOp::Intersect),
        (0.2, 1.0, BooleanOp::Union),
        (0.9, -1.0, BooleanOp::Subtract),
    ] {
        let q = |x: f64, z: f64| p(11.0 + s * x, z);
        // Each round cubic turns a half turn, more than a segment may, so it is two.
        let mut sides = vec![Segment::cubic(
            q(0.0, 0.0),
            q(0.0, 1.0 / 3.0),
            q(0.0, 2.0 / 3.0),
            q(0.0, 1.0),
        )];
        sides.extend(halves([q(0.0, 1.0), q(0.0, 1.6), q(1.5, 1.6), q(1.5, 0.5)]));
        sides.extend(halves([
            q(1.5, 0.5),
            q(1.5, -0.6),
            q(0.0, -0.6),
            q(0.0, 0.0),
        ]));
        let section = Region::new(sides, vec![], doc.resolution()).unwrap();
        let motion = Screw {
            pitch: 4.0,
            turns,
            law: vec![],
        };
        let coil = screw(
            &section,
            &meridian,
            ScrewAxis::of(&meridian),
            &motion,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let held = TAU * turns * (11.0 * area + s * moment);
        let want = match op {
            BooleanOp::Subtract => rod - held,
            BooleanOp::Intersect => held,
            BooleanOp::Union => rod + held,
        };
        match boolean(&body, &coil, op, &mut PlainCx::new().cx(&doc)) {
            Ok(made) => {
                // The full check of the long coil's cut takes most of half a minute.
                let list = if turns < 0.5 {
                    listed(&made.body)
                } else {
                    Vec::new()
                };
                let got = volume(&made.body);
                if (got - want).abs() > 1e-6 * want || !list.is_empty() {
                    wrong.push(format!("{turns} {s} {op:?}: {got}, want {want}, {list:?}"));
                }
            }
            Err(e) => wrong.push(format!("{turns} {s} {op:?}: refused: {e:?}")),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A plate 60 wide from `up` to `up + 30` at `x`, with a V-groove down to `up + floor`: its flat
/// floor `width` wide, its mouth 10 wider.
fn grooved(x: f64, width: f64, floor: f64, up: f64) -> Section {
    let (f, top) = (width / 2.0, up + 30.0);
    let corners = [
        p(-30.0, up),
        p(30.0, up),
        p(30.0, top),
        p(f + 5.0, top),
        p(f, up + floor),
        p(-f, up + floor),
        p(-f - 5.0, top),
        p(-30.0, top),
    ];
    let next = corners.iter().cycle().skip(1);
    Section::new(
        Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        corners
            .iter()
            .zip(next)
            .map(|(&a, &b)| Segment::line(a, b))
            .collect(),
    )
}

/// #37433: the quadratic across three sections 30 apart is one parabola, through the middle
/// section at a parameter `u` near 1/2. Through the floor widths a, b, b it is
/// `b + (a - b)(t - u)(t - 1) / u`, least at `t = (1 + u) / 2`, where it is
/// `b - (a - b)(1 - u)^2 / (4 u)`. For 10, 0.5, 0.5 and `u` = 1/2 that is -0.69: the floor's ends
/// pass each other, and both sides of the groove leave it upwards, so they cross. It stays
/// negative for every `u` below `(21 - sqrt(80)) / 19`, about 0.635. For 10, 5, 5 it is 4.4, and the groove stays open.
#[test]
fn a_loft_of_a_groove_whose_flat_floor_turns_round_is_refused() {
    let doc = Document::default();
    let made = |widths: [f64; 3], floors: [f64; 3], up: f64| {
        let [a, b, c] = [0, 1, 2].map(|i| (widths[i], floors[i]));
        let sections = [
            grooved(0.0, a.0, a.1, up),
            grooved(30.0, b.0, b.1, up),
            grooved(60.0, c.0, c.1, up),
        ];
        loft(
            &sections,
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
    };
    // A floor at one height is a plane; one at 12, 18 and 15 is a curved wall.
    for floors in [[15.0; 3], [12.0, 18.0, 15.0]] {
        for up in [0.0, 5.0] {
            let crossed = made([10.0, 0.5, 0.5], floors, up);
            assert!(
                matches!(
                    crossed,
                    Err(MakeError::Loft(LoftError::Refused(
                        LoftRefusal::WallsCross { .. }
                    )))
                ),
                "{floors:?} {up}: {crossed:?}"
            );
            let open = made([10.0, 5.0, 5.0], floors, up);
            assert!(open.is_ok(), "{floors:?} {up}: {:?}", open.err());
        }
    }
}

/// #34210: `x = 14 t^3 - 21 t^2 + 9 t`, `y = 9 t (1 - t)` passes (1, 9/7) at
/// `t = (1 +- sqrt(3/7)) / 2`: no chain is made of it, so no sheet is swept. A closed periodic
/// cubic round a square of 4 meets itself only at its seam and sweeps: its area is four times
/// 122/45 (Green's theorem on one of its four like spans), `488 / 45`, and 3 high `488 / 15`.
#[test]
fn a_profile_that_crosses_itself_is_refused_and_a_closed_one_swept() {
    let doc = Document::default();
    let crossing = Segment::cubic(p(0.0, 0.0), p(3.0, 3.0), p(-1.0, 3.0), p(2.0, 0.0));
    let chain = Polycurve::new(vec![crossing], doc.resolution());
    assert!(
        matches!(chain, Err(PlanarError::Touching { a, b }) if a == b),
        "{chain:?}"
    );
    let square = [p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)];
    // The spans of the uniform cubic over the square's corners, as Bezier cubics.
    let spans: Vec<Segment> = (0..4)
        .map(|i| {
            let [a, b, c, d] = [0, 1, 2, 3].map(|k| square[(i + k) % 4].to_vec());
            let at = |v: scx_num::vector2d::Vec2| Point2::ORIGIN + v;
            Segment::cubic(
                at((a + b * 4.0 + c) * (1.0 / 6.0)),
                at((b * 2.0 + c) * (1.0 / 3.0)),
                at((b + c * 2.0) * (1.0 / 3.0)),
                at((b + c * 4.0 + d) * (1.0 / 6.0)),
            )
        })
        .collect();
    let span = Span::new(mm(0.0), mm(3.0));
    let chain = Polycurve::new(spans.clone(), doc.resolution()).unwrap();
    assert!(chain.closed());
    extrude_sheet(&chain, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc)).unwrap();
    let region = Region::new(spans, vec![], doc.resolution()).unwrap();
    let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (got, want) = (volume(&body), 488.0 / 15.0);
    assert!((got - want).abs() < 1e-7 * want, "{got}, want {want}");
}

/// #34210: the side `y = 10` of the cube of side 10 turned through a negative angle about the
/// line along x through (5, -3) in (y, z), out of the cube. Its section there, from (5, 3) to
/// (5, 13) off the line, sweeps `(194 - 34) / 2` a radian, over a width of 10.
#[test]
fn a_side_turned_through_a_negative_angle_adds_its_sweep() {
    let doc = Document::default();
    let cube = block(&Frame::WORLD, [mm(10.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let side = cube
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, n) = (p.frame().origin(), p.frame().z());
                n.as_vec().y.abs() > 0.9 && (o.y - 10.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    for angle in [1.0, 2.0] {
        let motion = Motion::Turn {
            origin: Point3::new(0.0, 5.0, -3.0),
            axis: Vec3::X,
            angle: -angle,
        };
        let selection = Selection {
            faces: &[side],
            edges: &[],
            vertices: &[],
        };
        let made = sweep_selected(&cube, &selection, &motion, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let (got, want) = (volume(&made), 1000.0 + 800.0 * angle);
        assert!(
            (got - want).abs() < 1e-7 * want,
            "{angle}: {got}, want {want}"
        );
        // The sweep stays a cell of its own, and only that is listed.
        let mut list = listed(&made);
        list.retain(|f| !f.starts_with("NotSolid"));
        assert_eq!(list, Vec::<String>::new(), "{angle}");
    }
}
