// Written for solidcorex. Apache-2.0.
//! Issue #4819: `extend_sheet` at an edge that ends in a round, or beside any edge that runs along
//! it where the two meet. The strip starts square to the edge and the neighbour stays, unless the
//! neighbour leaves the edge outward: it then ends the strip. Every area is the old one and the
//! strip's, in closed form.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use common::{and_mirrored, doc, edge_through, mm, plain, rel, total_area, with_cx};
use core::f64::consts::PI;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_local::{
    Continuation, ExtendRefusal, LocalError, LocalRefusal, Measure, extend_sheet,
    extend_sheet_to_cut, mate_sheet_edge, meet_sheet_edges,
};
use scx_make::{Bound, Span, extrude_sheet, face, sheet};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

fn p([x, y]: [f64; 2]) -> Point2 {
    Point2::new(x, y)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p(a), p(b))
}

fn arc(c: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::arc(p(c), p(a), p(b), Sense::Forward)
}

fn hollow(c: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::arc(p(c), p(a), p(b), Sense::Reversed)
}

fn cubic(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> Segment {
    Segment::cubic(p(a), p(b), p(c), p(d))
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, vec![], doc().resolution()).unwrap()
}

fn plate(outer: Vec<Segment>) -> Brep {
    sheet(&[region(outer)], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The sheet 10 wide and 20 high, `left` from its top (3, 20) to (0, 17) and `right` from (10, 17)
/// to its top's other end; `top` the right end of the top.
fn post(left: Segment, right: Option<Segment>) -> Vec<Segment> {
    let (up, top) = if right.is_some() {
        (17.0, 7.0)
    } else {
        (20.0, 10.0)
    };
    let mut out = vec![line([0.0, 0.0], [10.0, 0.0]), line([10.0, 0.0], [10.0, up])];
    out.extend(right);
    out.extend([
        line([top, 20.0], [3.0, 20.0]),
        left,
        line([0.0, 17.0], [0.0, 0.0]),
    ]);
    out
}

fn left_round() -> Segment {
    arc([3.0, 17.0], [3.0, 20.0], [0.0, 17.0])
}

fn right_round() -> Segment {
    arc([7.0, 17.0], [10.0, 17.0], [7.0, 20.0])
}

fn rounded() -> Brep {
    plate(post(left_round(), Some(right_round())))
}

/// 200 less the two corners outside their rounds.
fn rounded_area() -> f64 {
    200.0 - 18.0 * (1.0 - PI / 4.0)
}

const TOP: [f64; 3] = [5.0, 20.0, 0.0];

/// `b` with every edge held as its spline form.
fn splines(b: &Brep) -> Brep {
    let mut d = b.edit();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            panic!("no curve")
        };
        let form = curve.nurbs_form(*interval).unwrap().curve;
        let interval = form.domain();
        d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(form),
            interval,
        };
    }
    for f in b.faces() {
        d.write_pcurves(f.id(), &doc()).unwrap();
    }
    d.finish(&doc()).unwrap().0
}

fn turned(b: &Brep) -> Brep {
    let mut d = b.edit();
    d.reverse_sheet(&doc()).unwrap();
    d.finish(&doc()).unwrap().0
}

/// `b`, its spline copy, each turned over, and their mirror images, every edge's id the same.
fn forms(b: &Brep) -> Vec<Brep> {
    [b.clone(), splines(b)]
        .iter()
        .flat_map(|b| [b.clone(), turned(b)])
        .flat_map(|b| and_mirrored(&b))
        .collect()
}

fn grown(b: &Brep, edges: &[EdgeId], by: f64) -> Result<Brep, LocalError> {
    with_cx(|cx| {
        let how = Continuation::Natural;
        extend_sheet(b, edges, mm(by), how, Measure::AllAlong, cx).map(|x| x.body)
    })
}

fn clean(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(report.is_clean(), "{what}: {report:?}");
}

fn adds(b: &Brep, edges: &[EdgeId], by: f64, want: f64, what: &str) -> Brep {
    let out = grown(b, edges, by).unwrap_or_else(|err| panic!("{what} by {by}: {err}"));
    let added = total_area(&out) - total_area(b);
    assert!(
        (added - want).abs() < 1e-6,
        "{what} by {by}: {added} for {want}"
    );
    clean(&out, what);
    out
}

/// Every form of `b` grown past its edge through `at` adds `want`.
fn all_add(b: &Brep, at: [f64; 3], by: f64, want: f64) {
    let e = edge_through(b, at);
    for (i, b) in forms(b).iter().enumerate() {
        adds(b, &[e], by, want, &format!("form {i}"));
    }
}

fn refusal(got: Result<Brep, LocalError>) -> ExtendRefusal {
    match got {
        Err(LocalError::Refused(LocalRefusal::Extend(r))) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

fn has_vertex(b: &Brep, [x, y]: [f64; 2]) -> bool {
    let at = Point3::new(x, y, 0.0);
    b.vertices().any(|v| v.point().distance(at) < 1e-9)
}

fn through(at: [f64; 2], n: [f64; 2]) -> Surface {
    let z = Vec3::new(n[0], n[1], 0.0);
    let f = Frame::new(Point3::new(at[0], at[1], 0.0), z, Vec3::Z).unwrap();
    Surface::Plane(Plane::new(f))
}

/// The issue's four rows: 196.137167 gains 4 x 5, by 5, up to the plane y = 25 and up to a slanted
/// one through (5, 25), its rounds as they were; the square sheet of 200 gains 50.
#[test]
fn an_edge_between_two_rounds_grows_square() {
    let b = rounded();
    assert!(rel(total_area(&b), 196.137_167) < 1e-8);
    all_add(&b, TOP, 5.0, 20.0);
    let e = edge_through(&b, TOP);
    let out = adds(&b, &[e], 5.0, 20.0, "rounds");
    assert_eq!((out.edges().count(), out.vertices().count()), (8, 8));
    for at in [[3.0, 20.0], [3.0, 25.0], [7.0, 25.0], [7.0, 20.0]] {
        assert!(has_vertex(&out, at), "{at:?}");
    }
    for (b, slant) in [b.clone(), splines(&b), turned(&b)]
        .iter()
        .flat_map(|b| [(b, 0.0), (b, -0.1), (b, 0.5), (b, 1.0)])
    {
        let to = through([5.0, 25.0], [slant, 1.0]);
        let got = with_cx(|cx| mate_sheet_edge(b, e, &to, cx)).unwrap().body;
        assert!(
            rel(total_area(&got), rounded_area() + 20.0) < 1e-9,
            "{slant}"
        );
        clean(&got, "mated");
    }
    let how = Continuation::Natural;
    let long = with_cx(|cx| extend_sheet_to_cut(&b, &[e], mm(9.0), how, Measure::AtMiddle, cx));
    assert!(rel(total_area(&long.unwrap().body), rounded_area() + 36.0) < 1e-9);
    let plain = plate(vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 20.0]),
        line([10.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ]);
    all_add(&plain, TOP, 5.0, 50.0);
}

/// The issue's sheet turned and moved far from the origin, plain and as splines.
#[test]
fn an_edge_between_rounds_far_out_grows_square() {
    for b in [rounded(), splines(&rounded())] {
        let e = edge_through(&b, TOP);
        for (turn, far) in [(0.7, 1e3), (2.5, 2e4)] {
            let mut d = b.edit();
            let axis = Vec3::new(0.3, -0.2, 1.0);
            let round = scx_num::math::Affine::rotation(Point3::ORIGIN, axis, turn).unwrap();
            d.transform(&round, &doc()).unwrap();
            let shift = scx_num::math::Affine::translation(Vec3::new(far, -2.0 * far, 0.5 * far));
            d.transform(&shift, &doc()).unwrap();
            let b = d.finish(&doc()).unwrap().0;
            adds(&b, &[e], 5.0, 20.0, &format!("{turn} {far}"));
        }
    }
}

/// One end a round, the other square or leaning out by 1 in 10: 7 x 5, and 12.5 tenths more.
#[test]
fn an_edge_with_a_round_at_one_end_keeps_its_other_end() {
    all_add(&plate(post(left_round(), None)), TOP, 5.0, 35.0);
    let leaning = vec![
        line([0.0, 0.0], [8.0, 0.0]),
        line([8.0, 0.0], [10.0, 20.0]),
        line([10.0, 20.0], [3.0, 20.0]),
        left_round(),
        line([0.0, 17.0], [0.0, 0.0]),
    ];
    all_add(&plate(leaning), TOP, 5.0, 36.25);
}

/// A U 40 wide, its left leg the rounded post's, its right one 35 high: the left leg's top by 5 is
/// 746.137167 + 20, though y = 25 crosses the right leg. Both tops together: 50 more.
#[test]
fn a_leg_of_a_u_grows_beside_the_longer_one() {
    let u = plate(vec![
        line([0.0, 0.0], [40.0, 0.0]),
        line([40.0, 0.0], [40.0, 35.0]),
        line([40.0, 35.0], [30.0, 35.0]),
        line([30.0, 35.0], [30.0, 10.0]),
        line([30.0, 10.0], [10.0, 10.0]),
        line([10.0, 10.0], [10.0, 17.0]),
        right_round(),
        line([7.0, 20.0], [3.0, 20.0]),
        left_round(),
        line([0.0, 17.0], [0.0, 0.0]),
    ]);
    assert!(rel(total_area(&u), 746.137_167) < 1e-8);
    all_add(&u, TOP, 5.0, 20.0);
    let tops = [TOP, [35.0, 35.0, 0.0]].map(|at| edge_through(&u, at));
    adds(&u, &tops, 5.0, 70.0, "both tops");
    let to = through([0.0, 25.0], [0.0, 1.0]);
    let got = with_cx(|cx| mate_sheet_edge(&u, tops[0], &to, cx)).unwrap();
    assert!(rel(total_area(&got.body), total_area(&u) + 20.0) < 1e-9);
}

/// Neighbours of other kinds tangent to the top: a quarter of an ellipse, a cubic, and the rest of
/// the top's own line.
#[test]
fn any_neighbour_that_runs_along_the_edge_is_kept() {
    let ellipse = Segment::ellipse(
        p([3.0, 17.0]),
        Vec2::new(3.0, 0.0),
        1.0 / 3.0,
        [p([3.0, 18.0]), p([0.0, 17.0])],
        Sense::Forward,
    );
    let low = plate(vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 18.0]),
        line([10.0, 18.0], [3.0, 18.0]),
        ellipse,
        line([0.0, 17.0], [0.0, 0.0]),
    ]);
    all_add(&low, [5.0, 18.0, 0.0], 5.0, 35.0);
    let bent = cubic([3.0, 20.0], [1.0, 20.0], [0.0, 19.0], [0.0, 17.0]);
    all_add(&plate(post(bent, Some(right_round()))), TOP, 5.0, 20.0);
    let halves = plate(vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 20.0]),
        line([10.0, 20.0], [3.0, 20.0]),
        line([3.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ]);
    all_add(&halves, TOP, 5.0, 35.0);
    all_add(&halves, [1.0, 20.0, 0.0], 5.0, 15.0);
}

/// An L whose inside corner (20, 10) is filled by `fill`, from (25, 10) to (20, 15).
fn with_fill(fill: Segment) -> Vec<Segment> {
    vec![
        line([0.0, 0.0], [40.0, 0.0]),
        line([40.0, 0.0], [40.0, 10.0]),
        line([40.0, 10.0], [25.0, 10.0]),
        fill,
        line([20.0, 15.0], [20.0, 25.0]),
        line([20.0, 25.0], [0.0, 25.0]),
        line([0.0, 25.0], [0.0, 0.0]),
    ]
}

/// That L, filled at radius 5 about (25, 15).
fn filled() -> Brep {
    plate(with_fill(hollow([25.0, 15.0], [25.0, 10.0], [20.0, 15.0])))
}

/// What the filled L gains by `d`: 15 wide to the fill's start, and on to the fill.
fn up_to_the_fill(d: f64) -> f64 {
    let under = |u: f64| 0.5 * u * (25.0 - u * u).sqrt() + 12.5 * fmath::asin(u / 5.0);
    15.0 * d + under(5.0) - under(5.0 - d)
}

/// The pin's `a_side_ends_on_a_neighbour_that_curves_away_from_the_face`: a neighbour that curves
/// out of the face bounds the strip, which ends on it at x = 25 - sqrt(25 - 4) by 3. By 5 and more
/// the fill is used up.
#[test]
fn a_neighbour_that_curves_out_of_the_face_ends_the_strip() {
    let b = filled();
    let at = [30.0, 10.0, 0.0];
    for d in [0.01, 3.0, 4.9] {
        all_add(&b, at, d, up_to_the_fill(d));
    }
    let e = edge_through(&b, at);
    let out = grown(&b, &[e], 3.0).unwrap();
    assert!(has_vertex(&out, [25.0 - 21f64.sqrt(), 13.0]));
    let fill = edge_through(&b, [25.0 - 12.5f64.sqrt(), 15.0 - 12.5f64.sqrt(), 0.0]);
    for d in [5.0, 6.0] {
        assert_eq!(refusal(grown(&b, &[e], d)), ExtendRefusal::UsedUp(fill));
    }
    // the cubic (25, 10), (23, 10), (21, 10), (20, 15) leaves the edge without curvature
    let flat = [[25.0, 10.0], [23.0, 10.0], [21.0, 10.0], [20.0, 15.0]];
    let flat = plate(with_fill(cubic(flat[0], flat[1], flat[2], flat[3])));
    let out = grown(&flat, &[edge_through(&flat, at)], 3.0).unwrap();
    clean(&out, "no curvature");
    let t = fmath::cbrt(0.6);
    let s = 1.0 - t;
    let x = 25.0 * s * s * s + 69.0 * t * s * s + 63.0 * t * t * s + 20.0 * t * t * t;
    assert!(
        out.vertices()
            .any(|v| v.point().distance(Point3::new(x, 13.0, 0.0)) < 1e-6)
    );
}

/// The pin's `a_neighbour_that_rises_between_two_steps_rises`: (-5 t, 1000 t^2 (1/64 - t)) rises
/// 0.000565 beside the edge at t = 1/96 and falls far below it after. It leaves the edge outward: a
/// strip of 0.0003 ends on it there, and one of 1 is refused.
#[test]
fn a_neighbour_that_rises_a_little_first_ends_the_strip() {
    let low = 1000.0 / 64.0 - 1000.0;
    let b = plate(vec![
        line([-5.0, low], [10.0, low]),
        line([10.0, low], [10.0, 0.0]),
        line([10.0, 0.0], [0.0, 0.0]),
        cubic(
            [0.0, 0.0],
            [-5.0 / 3.0, 0.0],
            [-10.0 / 3.0, 1000.0 / 192.0],
            [-5.0, low],
        ),
    ]);
    let e = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = grown(&b, &[e], 3e-4).unwrap();
    let on = |v: scx_brep::Vertex<'_>| {
        let (x, y) = (v.point().x, v.point().y);
        (y - 3e-4).abs() < 1e-9 && x > -5.0 / 96.0 && x < -0.01
    };
    assert!(out.vertices().any(on));
    assert!(matches!(
        refusal(grown(&b, &[e], 1.0)),
        ExtendRefusal::UsedUp(_)
    ));
}

/// A mate that trims the face back at a round cuts the round where the plane meets it. Where the
/// plane passes the whole round it is refused, and no part of the edge is left off the plane; so
/// is one past a fill. The areas are worked out from the plane's line and the circles.
#[test]
fn a_mate_past_a_neighbour_that_runs_along_the_edge_is_refused() {
    let one = plate(post(left_round(), None));
    let mate = |b: &Brep, at: [f64; 3], to: &Surface| {
        let e = edge_through(b, at);
        with_cx(|cx| mate_sheet_edge(b, e, to, cx)).map(|x| x.body)
    };
    // y = 20.5 + (x - 5) / 2 ends on the left round, and square to the edge at the right one
    for b in [rounded(), splines(&rounded())] {
        let out = mate(&b, TOP, &through([5.0, 20.5], [-0.5, 1.0])).unwrap();
        assert!(
            (total_area(&out) - 196.253_05).abs() < 1e-4,
            "{}",
            total_area(&out)
        );
        assert!(has_vertex(&out, [7.0, 21.5]));
    }
    // y = 19 + (x - 5) and y = 20.5 + 2 (x - 5) pass below the whole left round
    for (h, m) in [(19.0, -1.0), (20.5, -2.0)] {
        for b in [rounded(), splines(&rounded()), one.clone(), splines(&one)] {
            let got = refusal(mate(&b, TOP, &through([5.0, h], [m, 1.0])));
            assert!(
                matches!(got, ExtendRefusal::NeverMeets(_)),
                "{h} {m}: {got:?}"
            );
        }
    }
    // level at 6 over the fill of height 5
    let got = refusal(mate(
        &filled(),
        [30.0, 10.0, 0.0],
        &through([30.0, 16.0], [0.0, 1.0]),
    ));
    assert!(matches!(got, ExtendRefusal::UsedUp(_)), "{got:?}");
    // and level at 1 under it, where the fill is not in the way
    let got = refusal(mate(
        &filled(),
        [30.0, 10.0, 0.0],
        &through([30.0, 9.0], [0.0, 1.0]),
    ));
    assert!(matches!(got, ExtendRefusal::NeverMeets(_)), "{got:?}");
}

/// A quarter ring of radii 10 and 20 whose arcs are drawn in two halves.
fn halved_ring() -> Brep {
    let h = 0.5f64.sqrt();
    plate(vec![
        line([10.0, 0.0], [20.0, 0.0]),
        arc([0.0, 0.0], [20.0, 0.0], [20.0 * h, 20.0 * h]),
        arc([0.0, 0.0], [20.0 * h, 20.0 * h], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 10.0]),
        hollow([0.0, 0.0], [0.0, 10.0], [10.0 * h, 10.0 * h]),
        hollow([0.0, 0.0], [10.0 * h, 10.0 * h], [10.0, 0.0]),
    ])
}

/// Half of the ring's inner arc by 1
/// gains its half of the ring to radius 9, square at the middle. Half of the outer one bends away
/// from its tangent, which meets the circle of radius 21, and is as it was before.
#[test]
fn an_arc_in_two_halves_grows_half_by_half() {
    let ring = halved_ring();
    let on = |r: f64, turn: f64| [r * fmath::cos(turn), r * fmath::sin(turn), 0.0];
    for turn in [PI / 8.0, 3.0 * PI / 8.0] {
        all_add(&ring, on(10.0, turn), 1.0, PI / 8.0 * 19.0);
    }
    // the ring's eighth, less the piece of it past the tangent: a sector less a triangle
    let past = 220.5 * fmath::acos(20.0 / 21.0) - 10.0 * 41f64.sqrt();
    let want = PI / 8.0 * 41.0 - past;
    let e = edge_through(&ring, on(20.0, PI / 8.0));
    adds(&ring, &[e], 1.0, want, "outer half");
}

/// The top and a round picked together, and with the side beyond as well, by 1: the top's 4, the
/// round's quarter ring of 7 pi / 4, the side's 17. Without that side the ring ends on its line.
#[test]
fn an_edge_and_its_round_grow_together() {
    let b = rounded();
    let d = 3.0 - 4.5f64.sqrt();
    let [top, round, side] =
        [TOP, [d, 20.0 - d, 0.0], [0.0, 8.0, 0.0]].map(|at| edge_through(&b, at));
    let ring = 1.75 * PI;
    for picks in [[top, round, side], [side, round, top]] {
        adds(&b, &picks, 1.0, 21.0 + ring, "three");
    }
    let past = 4.0 * PI - 1.5 * 7f64.sqrt() - 8.0 * fmath::asin(0.75);
    adds(&b, &[round, top], 1.0, 4.0 + ring - past, "two");
}

/// Where the answer changes: a neighbour off the edge's line by half of `TANGENT_ANGLE` either way is
/// kept and the strip is square to the edge; by four times it, it is followed again: up, it is at an
/// inner corner and used up, down, it never comes to the moved edge within the work box.
#[test]
fn the_change_is_at_the_kernels_limit_for_a_smooth_joint() {
    let b = |angle: f64| {
        let end = 20.0 + 3.0 * angle;
        let b = plate(vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 20.0]),
            line([10.0, 20.0], [3.0, 20.0]),
            line([3.0, 20.0], [0.0, end]),
            line([0.0, end], [0.0, 0.0]),
        ]);
        let e = edge_through(&b, TOP);
        (b, e)
    };
    for part in [-0.5, 0.0, 0.5] {
        let (b, e) = b(part * scx_local::TANGENT_ANGLE);
        adds(&b, &[e], 5.0, 35.0, &format!("{part}"));
    }
    for part in [-4.0, 4.0] {
        let (b, e) = b(part * scx_local::TANGENT_ANGLE);
        match refusal(grown(&b, &[e], 5.0)) {
            ExtendRefusal::UsedUp(_) => assert!(part > 0.0),
            ExtendRefusal::NeverMeets(_) => assert!(part < 0.0),
            other => panic!("{part}: {other:?}"),
        }
    }
}

/// The sheet `target` cut out by `outline` seen along x: the outline's x is y, its y is z. `inside` is
/// a point of the piece kept.
fn cut_out(target: &Brep, outline: Vec<Segment>, inside: [f64; 3]) -> Brep {
    let along_x = Frame::new(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let outline = Polycurve::new(outline, doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    let tube = extrude_sheet(&outline, &along_x, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let facing = tube.faces().next().unwrap().id();
    let tool = scx_boolean::Tool::Sheet {
        sheet: &tube,
        facing,
    };
    let keep = [Point3::new(inside[0], inside[1], inside[2])];
    with_cx(|cx| scx_boolean::trim_by(target, tool, &keep, cx))
        .unwrap()
        .body
}

/// The cylinder's half towards x, from z = -10 to 40.
fn half_drum() -> Brep {
    let cyl = Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap();
    let at = |turn: f64, z: f64| cyl.from_step(Point2::new(turn, z));
    let (a, b) = (-0.45 * PI, 0.45 * PI);
    let on = [at(a, -10.0), at(b, -10.0), at(b, 40.0), at(a, 40.0)];
    let on = (0..4)
        .map(|i| Segment::line(on[i], on[(i + 1) % 4]))
        .collect();
    let on = Region::new(on, vec![], doc().resolution()).unwrap();
    face(
        &Surface::Cylinder(cyl),
        &Bound::Region(on),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// How far round the drum `y` is from the middle.
fn round(y: f64) -> f64 {
    10.0 * fmath::asin(y / 10.0)
}

fn on_drum(y: f64, z: f64) -> [f64; 3] {
    [(100.0 - y * y).sqrt(), y, z]
}

/// The post 10 wide and 20 high about y = 0, its four corners rounded at 3.
fn round_post() -> Vec<Segment> {
    vec![
        line([-2.0, 0.0], [2.0, 0.0]),
        arc([2.0, 3.0], [2.0, 0.0], [5.0, 3.0]),
        line([5.0, 3.0], [5.0, 17.0]),
        arc([2.0, 17.0], [5.0, 17.0], [2.0, 20.0]),
        line([2.0, 20.0], [-2.0, 20.0]),
        arc([-2.0, 17.0], [-2.0, 20.0], [-5.0, 17.0]),
        line([-5.0, 17.0], [-5.0, 3.0]),
        arc([-2.0, 3.0], [-5.0, 3.0], [-2.0, 0.0]),
    ]
}

/// A rounded post cut out of a cylinder, its rounds the cuts of its tool's: its top, a ring, rises
/// with rulings for sides, and its side, a ruling, turns on with rings for sides.
#[test]
fn an_edge_between_rounds_on_a_cylinder_grows_square() {
    let b = cut_out(&half_drum(), round_post(), on_drum(0.0, 10.0));
    assert_eq!(b.edges().count(), 8);
    for b in and_mirrored(&b).iter().flat_map(|b| [b.clone(), turned(b)]) {
        let up = if b.vertices().any(|v| v.point().z > 1.0) {
            1.0
        } else {
            -1.0
        };
        let top = edge_through(&b, on_drum(0.0, 20.0 * up));
        adds(&b, &[top], 5.0, 10.0 * round(2.0), "top");
        let side = edge_through(&b, on_drum(5.0, 10.0 * up));
        adds(&b, &[side], 5.0, 70.0, "side");
        adds(&b, &[top, side], 2.0, 4.0 * round(2.0) + 28.0, "both");
        adds(&b, &[top], 3e-5, 6e-5 * round(2.0), "least");
        // up to a level plane as by the distance to it, and round onto the sheet's other side
        let to = Frame::new(Point3::new(0.0, 0.0, 25.0 * up), Vec3::Z, Vec3::X).unwrap();
        let to = Surface::Plane(Plane::new(to));
        let got = with_cx(|cx| mate_sheet_edge(&b, top, &to, cx))
            .unwrap()
            .body;
        assert!(rel(total_area(&got), total_area(&b) + 10.0 * round(2.0)) < 1e-9);
        clean(&got, "mated");
        let gap = 20.0 * PI - 2.0 * round(5.0);
        adds(&b, &[side], gap - 0.1, 14.0 * (gap - 0.1), "nearly round");
        assert!(grown(&b, &[side], gap + 0.1).is_err());
    }
}

/// A plane that lies behind a side of the drum's post, mated to, is no reason to turn the side round
/// the back of the drum: behind both rounds, and behind one while it cuts the other. Ahead of both
/// it turns on to the plane, and where a plane cuts both rounds the side is trimmed back.
#[test]
fn a_mate_behind_a_side_of_a_cylinder_does_not_go_round_the_back() {
    let b = cut_out(&half_drum(), round_post(), on_drum(0.0, 10.0));
    let side = edge_through(&b, on_drum(5.0, 10.0));
    let mate = |y: f64, slope: f64, way: f64, proofs: Proofs| {
        let n = Vec3::new(0.0, 1.0, -slope) * way;
        let f = Frame::new(Point3::new(0.0, y, 10.0), n, Vec3::X).unwrap();
        let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        mate_sheet_edge(&b, side, &Surface::Plane(Plane::new(f)), &mut cx).map(|x| x.body)
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for way in [1.0, -1.0] {
            for slope in [0.02, -0.02, 0.1, -0.1, 0.5, -0.5] {
                let got = refusal(mate(1.0, slope, way, proofs));
                assert!(
                    matches!(got, ExtendRefusal::NeverMeets(_)),
                    "{slope}: {got:?}"
                );
            }
            // level at y = 6: 14 high, by the way round from 5 to 6
            let out = mate(6.0, 0.0, way, proofs).unwrap();
            let want = total_area(&b) + 14.0 * (round(6.0) - round(5.0));
            assert!(rel(total_area(&out), want) < 1e-9);
            // level at y = 4: the post cut off there
            let out = mate(4.0, 0.0, way, proofs).unwrap();
            assert!(total_area(&out) < total_area(&b));
            assert!(
                out.vertices()
                    .all(|v| v.point().x > 0.0 && v.point().y < 4.0 + 1e-6)
            );
        }
    }
}

/// So with a post of square corners: a plane behind its side trims it back, and one past the whole
/// post is refused.
#[test]
fn a_mate_behind_a_square_side_of_a_cylinder_does_not_go_round_the_back() {
    let square = vec![
        line([-5.0, 0.0], [5.0, 0.0]),
        line([5.0, 0.0], [5.0, 20.0]),
        line([5.0, 20.0], [-5.0, 20.0]),
        line([-5.0, 20.0], [-5.0, 0.0]),
    ];
    let b = cut_out(&half_drum(), square, on_drum(0.0, 10.0));
    let side = edge_through(&b, on_drum(5.0, 10.0));
    for way in [1.0, -1.0] {
        let mate = |y: f64| {
            let n = Vec3::new(0.0, way, 0.0);
            let f = Frame::new(Point3::new(0.0, y, 10.0), n, Vec3::X).unwrap();
            let to = Surface::Plane(Plane::new(f));
            with_cx(|cx| mate_sheet_edge(&b, side, &to, cx)).map(|x| x.body)
        };
        for y in [-4.0, 2.0, 6.0] {
            let want = 20.0 * (round(5.0) + round(y));
            assert!(rel(total_area(&mate(y).unwrap()), want) < 1e-9, "{y}");
        }
        assert!(matches!(refusal(mate(-6.0)), ExtendRefusal::NeverMeets(_)));
    }
}

/// A piece of a surface 1 rad wide about z, its side at angle 0 mated to a wall that meets it at two
/// places alike to either side: refused, whichever way the wall faces, mirrored, and turned over.
/// With the wall's middle 0.01 rad to the side the strip goes, that place is the nearer and the side
/// goes there; 0.01 rad to the other, it is the farther.
#[test]
fn a_mate_as_near_behind_a_side_as_ahead_is_refused() {
    type Step<'a> = Box<dyn Fn(Point2) -> Point2 + 'a>;
    let ring = Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap();
    let cone = Cone::new(plain(), mm(10.0), 0.2, Sense::Forward).unwrap();
    let ball = Sphere::new(plain(), mm(10.0), Sense::Forward).unwrap();
    let torus = Torus::new(plain(), mm(10.0), mm(2.0), Sense::Forward).unwrap();
    let spot = |c: f64, at: f64| Point3::new(c * fmath::cos(at), c * fmath::sin(at), 0.0);
    let plane = |c: f64, at: f64, way: f64| {
        let n = (spot(1.0, at) - Point3::ORIGIN) * way;
        Surface::Plane(Plane::new(Frame::new(spot(c, at), n, Vec3::Z).unwrap()))
    };
    let tube = |r: f64, at: f64, way: f64| {
        let f = Frame::new(spot(10.0, at), Vec3::Z * way, Vec3::X).unwrap();
        Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap())
    };
    let kinds: [(Surface, Step<'_>); 4] = [
        (ring.into(), Box::new(|p| ring.from_step(p))),
        (cone.into(), Box::new(|p| cone.from_step(p))),
        (ball.into(), Box::new(|p| ball.from_step(p))),
        (torus.into(), Box::new(|p| torus.from_step(p))),
    ];
    for (kind, (s, step)) in kinds.iter().enumerate() {
        for (mirror, way, over) in [1.0, -1.0].iter().flat_map(|m| {
            [(1.0, false), (-1.0, false), (1.0, true), (-1.0, true)].map(|(w, o)| (*m, w, o))
        }) {
            let (a, b) = if mirror > 0.0 {
                (0.0, 1.0)
            } else {
                (-1.0, 0.0)
            };
            let (lo, hi) = (step(Point2::new(a, -0.4)), step(Point2::new(b, 0.4)));
            let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
            let b = face(s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()));
            let b = b.unwrap().body;
            let at = s.point(step(Point2::new(0.0, 0.0)));
            let e = edge_through(&b, [at.x, at.y, at.z]);
            let was = total_area(&b);
            let b = if over { turned(&b) } else { b };
            let mate = |to: Surface| with_cx(|cx| mate_sheet_edge(&b, e, &to, cx)).map(|x| x.body);
            let what = format!("{kind} {mirror} {way} {over}");
            for to in [-5.0, 0.0, 3.0].map(|c| plane(c, 0.0, way)) {
                let got = refusal(mate(to));
                assert!(
                    matches!(
                        got,
                        ExtendRefusal::TwoAsNear(_) | ExtendRefusal::NeverMeets(_)
                    ),
                    "{what}: {got:?}"
                );
            }
            if kind > 0 {
                continue;
            }
            // A plane `c` from the axis meets the ring where the cosine is c/10, the tube of radius
            // 16 about a ruling where it is -.28.
            let walls: [(f64, &dyn Fn(f64) -> Surface); 3] = [
                (-0.5, &|at| plane(-5.0, at, way)),
                (-0.9, &|at| plane(-9.0, at, way)),
                (-0.28, &|at| tube(16.0, at, way)),
            ];
            for (cos, wall) in walls {
                assert_eq!(
                    refusal(mate(wall(0.0))),
                    ExtendRefusal::TwoAsNear(e),
                    "{what}"
                );
                let out = mate(wall(0.01 * mirror)).unwrap();
                let want = was * (1.0 + fmath::acos(cos) - 0.01);
                assert!(rel(total_area(&out), want) < 1e-9, "{what} {cos}");
                clean(&out, &what);
                let got = refusal(mate(wall(-0.01 * mirror)));
                assert!(
                    matches!(got, ExtendRefusal::NeverMeets(_)),
                    "{what}: {got:?}"
                );
            }
        }
    }
}

/// So on a flat sheet, its side mated to a tube about that side, which lies 3 before it and 3 behind:
/// which of the two it went to hung on the way the tube's axis ran. A little to one side of it the
/// nearer one is taken.
#[test]
fn a_flat_sheet_s_side_between_two_places_as_near_is_refused() {
    let b = plate(vec![
        line([0.0, 0.0], [10.0, 0.0]),
        line([10.0, 0.0], [10.0, 10.0]),
        line([10.0, 10.0], [0.0, 10.0]),
        line([0.0, 10.0], [0.0, 0.0]),
    ]);
    let over = Extent2d::from_bounds(0.0, 0.0, 10.0, 10.0).unwrap();
    let net = Surface::from(Plane::new(plain()).to_nurbs(&over).unwrap());
    let net = face(&net, &Bound::Box(over), &mut PlainCx::new().cx(&doc()));
    let net = net.unwrap().body;
    let sheets = [b.clone(), turned(&b), splines(&b), turned(&net), net];
    for b in &sheets {
        let e = edge_through(b, [5.0, 10.0, 0.0]);
        for way in [1.0, -1.0] {
            let mate = |y: f64| {
                let f = Frame::new(Point3::new(0.0, y, 0.0), Vec3::X * way, Vec3::Y).unwrap();
                let to = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap());
                with_cx(|cx| mate_sheet_edge(b, e, &to, cx)).map(|x| x.body)
            };
            assert_eq!(refusal(mate(10.0)), ExtendRefusal::TwoAsNear(e));
            // Two sheets to be joined are to take the same of the two: the first, either of them.
            let f = Frame::new(Point3::new(0.0, 10.0, 0.0), Vec3::X * way, Vec3::Y).unwrap();
            let to = Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap());
            let met = with_cx(|cx| meet_sheet_edges(b, &[(e, &to)], cx)).unwrap();
            let area = total_area(&met.body);
            assert!(
                [70.0, 130.0].iter().any(|a| (area - a).abs() < 1e-6),
                "{area}"
            );
            for (y, top) in [(10.1, 7.1), (9.9, 12.9)] {
                assert!((total_area(&mate(y).unwrap()) - 10.0 * top).abs() < 1e-6);
            }
        }
    }
}

/// A ball's side 1 rad round mated to a tube of radius 16 about the ball's ruling at angle 0. The two
/// meet in one closed curve, and where that starts hangs on the way the tube runs; it lies between
/// the side's new ends for one of them. At height 10 sin(h) the tube is at the angle whose cosine is
/// (100 cos^2 h - 156) / (200 cos h).
#[test]
fn a_mate_to_a_closed_curve_builds_wherever_that_starts() {
    let ball = Sphere::new(plain(), mm(10.0), Sense::Forward).unwrap();
    let s = Surface::Sphere(ball);
    let (n, top) = (2000, 0.4);
    let strip = |h: f64| {
        let c = fmath::cos(h);
        100.0 * c * fmath::acos((100.0 * c * c - 156.0) / (200.0 * c))
    };
    let want = (0..=n)
        .map(|i| {
            let k = if i % n == 0 {
                1.0
            } else {
                2.0 + 2.0 * f64::from(i % 2)
            };
            k * strip(-top + 2.0 * top * f64::from(i) / f64::from(n))
        })
        .sum::<f64>()
        * 2.0
        * top
        / (3.0 * f64::from(n));
    for (a, b, side) in [(0.0, 1.0, 1.0), (-1.0, 0.0, -1.0)] {
        let lo = ball.from_step(Point2::new(a, -top));
        let hi = ball.from_step(Point2::new(b, top));
        let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
        let b = face(&s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()));
        let b = b.unwrap().body;
        let at = s.point(ball.from_step(Point2::new(side, 0.0)));
        let e = edge_through(&b, [at.x, at.y, at.z]);
        for (way, b) in [
            (1.0, &b),
            (-1.0, &b),
            (1.0, &turned(&b)),
            (-1.0, &turned(&b)),
        ] {
            let f = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Z * way, Vec3::X).unwrap();
            let to = Surface::Cylinder(Cylinder::new(f, mm(16.0), Sense::Forward).unwrap());
            let out = with_cx(|cx| mate_sheet_edge(b, e, &to, cx)).unwrap().body;
            assert!(
                rel(total_area(&out), want) < 1e-6,
                "{side} {way}: {}",
                total_area(&out)
            );
            clean(&out, "mated to a tube");
        }
    }
}

/// A mate round a cylinder gives its whole answer under the least grant that is enough, and says that
/// it ran out under every one below it; a stop is a stop.
#[test]
fn a_short_budget_or_a_stop_in_a_mate_round_a_cylinder_is_said_as_such() {
    let b = cut_out(&half_drum(), round_post(), on_drum(0.0, 10.0));
    let e = edge_through(&b, on_drum(5.0, 10.0));
    let f = Frame::new(Point3::new(0.0, 6.0, 10.0), Vec3::Y, Vec3::X).unwrap();
    let to = Surface::Plane(Plane::new(f));
    let run = |limit: u64, stop: &Stop| {
        let (doc, mut settings, mut scratch) = (doc(), Settings::new(), Scratch::new());
        settings.budget = limit;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        mate_sheet_edge(&b, e, &to, &mut cx).map(|x| total_area(&x.body))
    };
    let whole = run(u64::MAX, &Stop::new()).unwrap();
    // the least grant that is enough, between none and plenty
    let (mut short, mut enough) = (0, 1 << 20);
    while enough - short > 1 {
        let limit = u64::midpoint(short, enough);
        match run(limit, &Stop::new()) {
            Ok(_) => enough = limit,
            Err(_) => short = limit,
        }
    }
    let same = run(enough, &Stop::new()).unwrap();
    assert_eq!(same.to_bits(), whole.to_bits());
    for limit in 0..enough {
        let err = run(limit, &Stop::new()).unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::Exhausted,
            "{limit} of {enough}: {err}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(run(u64::MAX, &stop), Err(LocalError::Stopped)));
}

/// An edge in two on a cylinder, a ring or a ruling, clear of its seam, across it, and from it.
#[test]
fn half_an_edge_of_a_cylinder_grows_square() {
    let cyl = Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap();
    for from in [1.0, 0.0, -5.0, 6.131, -12.0] {
        let at = |[s, z]: [f64; 2]| cyl.from_step(Point2::new((s + from) / 10.0, z));
        let on = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 8.0],
            [10.0, 20.0],
            [3.0, 20.0],
            [0.0, 20.0],
        ];
        let on = (0..6)
            .map(|i| Segment::line(at(on[i]), at(on[(i + 1) % 6])))
            .collect();
        let on = Region::new(on, vec![], doc().resolution()).unwrap();
        let s = Surface::Cylinder(cyl);
        let b = face(&s, &Bound::Region(on), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        for ([s, z], want) in [([5.0, 20.0], 35.0), ([10.0, 4.0], 40.0)] {
            let s = (s + from) / 10.0;
            let e = edge_through(&b, [10.0 * fmath::cos(s), 10.0 * fmath::sin(s), z]);
            for b in [turned(&b), b.clone()] {
                adds(&b, &[e], 5.0, want, &format!("from {from}, {z}"));
            }
        }
    }
}

/// An L on the cylinder, its inside corner filled: the step's top by 1.5 ends on the fill, as far
/// round as the fill is at each height.
#[test]
fn a_neighbour_that_curves_out_of_a_cylinder_s_face_ends_the_strip() {
    let b = cut_out(
        &half_drum(),
        vec![
            line([-7.0, 0.0], [7.0, 0.0]),
            line([7.0, 0.0], [7.0, 10.0]),
            line([7.0, 10.0], [1.0, 10.0]),
            hollow([1.0, 13.0], [1.0, 10.0], [-2.0, 13.0]),
            line([-2.0, 13.0], [-2.0, 20.0]),
            line([-2.0, 20.0], [-7.0, 20.0]),
            line([-7.0, 20.0], [-7.0, 0.0]),
        ],
        on_drum(0.0, 5.0),
    );
    let (n, h) = (20_000, 1.5 / 20_000.0);
    let want: f64 = (0..n)
        .map(|i| {
            let u = 3.0 - (f64::from(i) + 0.5) * h;
            (round(7.0) - round(1.0 - (9.0 - u * u).sqrt())) * h
        })
        .sum();
    let e = edge_through(&b, on_drum(5.0, 10.0));
    for b in [turned(&b), b] {
        adds(&b, &[e], 1.5, want, "fill");
        assert!(matches!(
            refusal(grown(&b, &[e], 3.5)),
            ExtendRefusal::UsedUp(_)
        ));
    }
}

/// The rounded post as a flat spline surface trimmed within its box, which grows by its trim on the
/// surface: inside the box, and past its side.
#[test]
fn an_edge_between_rounds_of_a_flat_spline_sheet_grows_square() {
    // in the plane x = 10
    let at = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    for top in [40.0, 22.0] {
        let over = Extent2d::from_bounds(-10.0, -5.0, 10.0, top).unwrap();
        let s = Surface::from(Plane::new(at).to_nurbs(&over).unwrap());
        let whole = face(&s, &Bound::Box(over), &mut PlainCx::new().cx(&doc()));
        let b = cut_out(&whole.unwrap().body, round_post(), [10.0, 0.0, 10.0]);
        for b in [turned(&b), b] {
            let e = edge_through(&b, [10.0, 0.0, 20.0]);
            adds(&b, &[e], 5.0, 20.0, &format!("{top}"));
        }
        let halves = vec![
            line([-5.0, 0.0], [5.0, 0.0]),
            line([5.0, 0.0], [5.0, 20.0]),
            line([5.0, 20.0], [-2.0, 20.0]),
            line([-2.0, 20.0], [-5.0, 20.0]),
            line([-5.0, 20.0], [-5.0, 0.0]),
        ];
        let b = face(
            &s,
            &Bound::Region(region(halves)),
            &mut PlainCx::new().cx(&doc()),
        );
        let b = b.unwrap().body;
        let e = edge_through(&b, [10.0, 2.0, 20.0]);
        adds(&b, &[e], 5.0, 35.0, "half an edge");
    }
}

/// The strip runs into the rest of the outline: a post with a rounded top under an arm 10 above it.
#[test]
fn a_strip_that_runs_into_the_outline_is_refused() {
    let b = plate(vec![
        line([0.0, 0.0], [20.0, 0.0]),
        line([20.0, 0.0], [20.0, 17.0]),
        arc([17.0, 17.0], [20.0, 17.0], [17.0, 20.0]),
        line([17.0, 20.0], [13.0, 20.0]),
        arc([13.0, 17.0], [13.0, 20.0], [10.0, 17.0]),
        line([10.0, 17.0], [10.0, 10.0]),
        line([10.0, 10.0], [4.0, 10.0]),
        line([4.0, 10.0], [4.0, 30.0]),
        line([4.0, 30.0], [20.0, 30.0]),
        line([20.0, 30.0], [20.0, 34.0]),
        line([20.0, 34.0], [0.0, 34.0]),
        line([0.0, 34.0], [0.0, 0.0]),
    ]);
    let e = edge_through(&b, [15.0, 20.0, 0.0]);
    adds(&b, &[e], 9.9, 39.6, "under the arm");
    let id = b.faces().next().unwrap().id();
    for d in [10.0, 12.0, 20.0] {
        assert_eq!(refusal(grown(&b, &[e], d)), ExtendRefusal::Crosses(id));
    }
}

/// Every grant gives the answer of an unlimited one or says that it ran out; a stop is a stop.
#[test]
fn a_short_budget_or_a_stop_beside_a_round_is_said_as_such() {
    let run = |b: &Brep, e: EdgeId, limit: u64, stop: &Stop| {
        let (doc, mut settings, mut scratch) = (doc(), Settings::new(), Scratch::new());
        settings.budget = limit;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let how = Continuation::Natural;
        extend_sheet(b, &[e], mm(3.0), how, Measure::AllAlong, &mut cx).map(|x| total_area(&x.body))
    };
    let (post, fill, ring) = (splines(&rounded()), filled(), splines(&halved_ring()));
    let inner = [
        10.0 * fmath::cos(PI / 8.0),
        10.0 * fmath::sin(PI / 8.0),
        0.0,
    ];
    for (b, at) in [(&post, TOP), (&fill, [30.0, 10.0, 0.0]), (&ring, inner)] {
        let e = edge_through(b, at);
        let whole = run(b, e, u64::MAX, &Stop::new()).unwrap();
        let (mut short, mut told) = (0, 0);
        let more = (0..14).map(|i| 6000 << i);
        for limit in (0..400).chain((400..6000).step_by(61)).chain(more) {
            match run(b, e, limit, &Stop::new()) {
                Err(err) if err.kind() == ErrorKind::Exhausted => short += 1,
                got => {
                    assert_eq!(got.unwrap().to_bits(), whole.to_bits(), "{limit}");
                    told += 1;
                }
            }
        }
        assert!(short > 0 && told > 0, "{short} {told}");
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            run(b, e, u64::MAX, &stop),
            Err(LocalError::Stopped)
        ));
    }
}
