// Written for solidcorex. Apache-2.0.
//! `extend_sheet` (research 78 LO8): every truth re-derived in closed form. A plane's edge
//! moved out by `d` adds `L·d` to its area where its neighbours stand square to it; the
//! trapezoid's top meets its leaning sides at `x = 2 + 5/3` and `x = 4.5` (the pin's
//! `trim_extend.rs:847-848`); the other boxes and areas are the elementary geometry each test
//! names.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{
    and_mirrored, class, doc, edge_through, mm, one_area, parabola_arc, parabola_sheet_to, plain,
    procedural_box, procedural_sheet, rel, round_blend, stepped, total_area, with_cx,
};
use scx_brep::op::Done;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    Measure, extend_sheet, extend_sheet_to_cut, mate_sheet_edge,
};
use scx_make::{Bound, Span, extrude, face, sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn arc(c: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::arc(
        Point2::new(c[0], c[1]),
        Point2::new(a[0], a[1]),
        Point2::new(b[0], b[1]),
        Sense::Forward,
    )
}

/// The 12 x 5 bar with a leg 4 wide up its left side to y = 12 and an arm from there along the top,
/// which hangs down 2 wide at its right end to y = `low`: 110 in all down to 7.
fn hook(low: f64) -> [[f64; 2]; 10] {
    [
        [0.0, 0.0],
        [12.0, 0.0],
        [12.0, 5.0],
        [4.0, 5.0],
        [4.0, 10.0],
        [10.0, 10.0],
        [10.0, low],
        [12.0, low],
        [12.0, 12.0],
        [0.0, 12.0],
    ]
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The one-face plane sheet of `outer` and `holes` in z = 0.
fn plate(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    let r = Region::new(outer, holes, doc().resolution()).unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn run(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    how: Continuation,
) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| extend_sheet(b, edges, mm(d), how, Measure::AllAlong, cx))
}

/// [`run`] with the distance met at the edge's middle.
fn at_middle(b: &Brep, e: EdgeId, d: f64) -> Result<Done<Extended>, LocalError> {
    all_at_middle(b, &[e], d)
}

/// [`at_middle`] for several edges.
fn all_at_middle(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| {
        extend_sheet(
            b,
            edges,
            mm(d),
            Continuation::Natural,
            Measure::AtMiddle,
            cx,
        )
    })
}

/// Several edges of `b`'s one face, one of them uneven, asked all along: refused by name (D102).
fn refused_together(b: &Brep, edges: &[EdgeId], d: f64) {
    let err = run(b, edges, d, Continuation::Natural).unwrap_err();
    let face = b.faces().next().unwrap().id();
    assert_eq!(refusal(err), ExtendRefusal::SeveralUneven(face), "{d}");
}

/// The edges of `b`, a sheet of several faces, whose first steps unevenly, asked all along: refused
/// by name (row `PF6811` builds it).
fn refused_in_sheet(b: &Brep, edges: &[EdgeId], d: f64) {
    let err = run(b, edges, d, Continuation::Natural).unwrap_err();
    let face = b.edge(edges[0]).unwrap().fins().next().unwrap().face;
    assert_eq!(refusal(err), ExtendRefusal::UnevenInSheet(face), "{d}");
}

fn natural(b: &Brep, e: EdgeId, d: f64) -> Brep {
    run(b, &[e], d, Continuation::Natural)
        .unwrap_or_else(|err| panic!("{err}"))
        .body
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for v in b.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

fn near_box(got: [f64; 6], want: [f64; 6]) -> bool {
    got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn refusal(e: LocalError) -> ExtendRefusal {
    match e {
        LocalError::Refused(LocalRefusal::Extend(r)) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

/// Each side of the 9 x 8 rectangle moves 5 out with its neighbours lengthened: the area is
/// `72 + L·5`, the edges and vertices the same four.
#[test]
fn a_rectangle_grows_on_the_side_of_its_edge() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    for (p, l, want) in [
        ([4.5, 0.0], 9.0, [0.0, -5.0, 9.0, 8.0]),
        ([9.0, 4.0], 8.0, [0.0, 0.0, 14.0, 8.0]),
        ([4.5, 8.0], 9.0, [0.0, 0.0, 9.0, 13.0]),
        ([0.0, 4.0], 8.0, [-5.0, 0.0, 9.0, 8.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert!(rel(total_area(&out), 72.0 + l * 5.0) < 1e-12, "{p:?}");
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let f = out.faces().next().unwrap();
        assert!(matches!(f.surface(), Surface::Plane(_)));
    }
    // The input is read only.
    assert!(rel(total_area(&b), 72.0) < 1e-12);
}

/// Two adjacent sides picked together meet at the moved corner: `(9 + 5)(8 + 5)`.
#[test]
fn two_picked_sides_meet_at_their_corner() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let (r, t) = (
        edge_through(&b, [9.0, 4.0, 0.0]),
        edge_through(&b, [4.5, 8.0, 0.0]),
    );
    let out = run(&b, &[r, t], 5.0, Continuation::Natural).unwrap().body;
    assert!(near_box(vbox(&out), [0.0, 0.0, 0.0, 14.0, 13.0, 0.0]));
    assert!(rel(total_area(&out), 14.0 * 13.0) < 1e-12);
}

/// The trapezoid (0, 0)-(10, 0)-(7, 6)-(2, 6). Its sides are `x = y/3` and `x = 10 - y/2`:
/// the top moved to y = 11 meets them at `x = 11/3 = 2 + 5/3` and `x = 4.5` (the pin's
/// `trim_extend.rs:847-848`); the bottom moved to y = -5 at `x = -5/3` and `x = 12.5`. The
/// left side's outward normal is `(-3, 1)/√10`: moved 5 it is `x = y/3 - 5√10/3`; the right
/// side's is `(2, 1)/√5`: `x = 10 - y/2 + 5√5/2`.
#[test]
fn a_trapezoid_s_sides_are_carried_along() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let mut xs: Vec<f64> = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| (p.y - 11.0).abs() < 1e-9)
        .map(|p| p.x)
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!((xs[0] - (2.0 + 5.0 / 3.0)).abs() < 1e-9, "{xs:?}");
    assert!((xs[1] - 4.5).abs() < 1e-9, "{xs:?}");
    // The new trapezoid: bottom 10, top 4.5 - 11/3, height 11.
    let want = (10.0 + (4.5 - 11.0 / 3.0)) / 2.0 * 11.0;
    assert!(rel(total_area(&out), want) < 1e-12);
    let s10 = 10f64.sqrt();
    let s5 = 5f64.sqrt();
    for (p, want) in [
        ([5.0, 0.0], [-5.0 / 3.0, -5.0, 12.5, 6.0]),
        ([1.0, 3.0], [-5.0 * s10 / 3.0, 0.0, 10.0, 6.0]),
        ([8.5, 3.0], [0.0, 0.0, 10.0 + 5.0 * s5 / 2.0, 6.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert_eq!(counts(&out), (1, 4, 4));
    }
}

/// Moved 7, the trapezoid's top would pass y = 12, where its sides cross: refused.
#[test]
fn sides_that_cross_before_the_distance_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let e = run(&b, &[top], 7.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::Flips(_)));
}

/// The arched sheet: (0, 0)-(10, 0), up x = 10 to (10, 5), the quarter circle about (5, 0) of
/// radius `5√2` over to (0, 5), down x = 0. Its arc moved 5 out is the circle of radius
/// `R = 5√2 + 5`; the sides meet it at `y = √(R² - 25) = √(50 + 50√2)`; the area under it
/// is `5√(R² - 25) + R² asin(5/R)`. Its bottom moved down 5 adds `10·5`.
#[test]
fn an_arc_is_offset_and_its_neighbours_meet_it() {
    let r0 = 5.0 * 2f64.sqrt();
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 0.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, r0, 0.0]);
    let out = natural(&b, top, 5.0);
    let big = r0 + 5.0;
    let h = (50.0 + 50.0 * 2f64.sqrt()).sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    edge_through(&out, [5.0, big, 0.0]);
    let want = 5.0 * (big * big - 25.0).sqrt() + big * big * fmath::asin(5.0 / big);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} vs {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let under = 5.0 * (r0 * r0 - 25.0).sqrt() + r0 * r0 * fmath::asin(5.0 / r0);
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 5.0, 0.0]));
    assert!(rel(total_area(&out), under + 50.0) < 1e-12);
}

/// The half circle of radius 5 about (5, 5) on the 10 x 5 box: moved 5 it is the circle of
/// radius 10, met by the sides at `y = 5 + √(100 - 25) = 5 + 5√3`. Its side x = 0 is
/// refused: the arc leaves (0, 5) along x = 0, so its end tangent never meets the moved side.
#[test]
fn a_half_arch_grows_and_its_side_is_refused() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 5.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, 10.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let h = 5.0 + 5.0 * 3f64.sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let side = edge_through(&b, [0.0, 2.5, 0.0]);
    let e = run(&b, &[side], 5.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::NeverMeets(_)));
}

const EL: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [12.0, 0.0],
    [12.0, 5.0],
    [4.0, 5.0],
    [4.0, 12.0],
    [0.0, 12.0],
];

/// `b`'s edge through `at` moved out by `d`: one face of area `want`, clean in the full check.
fn grows_to(b: &Brep, at: [f64; 3], d: f64, want: f64) -> Brep {
    let out = natural(b, edge_through(b, at), d);
    let area = total_area(&out);
    assert!(rel(area, want) < 1e-9, "by {d}: {area} for {want}");
    let report = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
    assert!(report.is_clean(), "by {d}: {report:?}");
    out
}

/// The refusal of `b`'s edge through `at` moved out by `d`.
fn refused(b: &Brep, at: [f64; 3], d: f64) -> ExtendRefusal {
    refusal(run(b, &[edge_through(b, at)], d, Continuation::Natural).unwrap_err())
}

/// Issue #4016: an edge that ends at an inner corner moves out along the edge beside it, which
/// gets shorter. An L (60 + 28), each inner edge by 1 (8 and 7 more); the L with a leaning side
/// (its edge ends at x = 4 + 2/7 then: 8 - 1/7 more on 60 + 35); a U with both ends at inner
/// corners (4 more on 104); one side of a square hole in a plate (4 less hole); and both inner
/// edges of the L, which meet at their new corner.
#[test]
fn an_edge_at_an_inner_corner_moves_out_along_its_neighbour() {
    let el = plate(polygon(&EL), vec![]);
    let up = [8.0, 5.0, 0.0];
    let out = grows_to(&el, up, 1.0, 96.0);
    assert_eq!(counts(&out), (1, 6, 6));
    assert!(has_vertex(&out, [4.0, 6.0, 0.0]) && !has_vertex(&out, [4.0, 5.0, 0.0]));
    grows_to(&el, up, 6.9, 88.0 + 8.0 * 6.9);
    grows_to(&el, [4.0, 8.0, 0.0], 1.0, 95.0);
    let mut leaning = EL;
    leaning[4] = [6.0, 12.0];
    let leaning = plate(polygon(&leaning), vec![]);
    grows_to(&leaning, up, 1.0, 95.0 + 8.0 - 1.0 / 7.0);
    let u = [
        [0.0, 0.0],
        [12.0, 0.0],
        [12.0, 9.0],
        [8.0, 9.0],
        [8.0, 5.0],
        [4.0, 5.0],
        [4.0, 12.0],
        [0.0, 12.0],
    ];
    let u = plate(polygon(&u), vec![]);
    grows_to(&u, [6.0, 5.0, 0.0], 1.0, 108.0);
    let hole = polygon(&[[3.0, 3.0], [3.0, 7.0], [7.0, 7.0], [7.0, 3.0]]);
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let holed = plate(polygon(&square), vec![hole]);
    grows_to(&holed, [3.0, 5.0, 0.0], 1.0, 88.0);
    let both = [edge_through(&el, up), edge_through(&el, [4.0, 8.0, 0.0])];
    let both = run(&el, &both, 1.0, Continuation::Natural).unwrap().body;
    assert!(rel(total_area(&both), 72.0 + 30.0) < 1e-9);
}

/// Issue #4016: the L on a cylinder of radius 10, unrolled the same as flat.
#[test]
fn an_edge_at_an_inner_corner_of_a_cylinder_s_face_moves_out_along_its_neighbour() {
    let el = rolled(&EL);
    let at = on_rolled;
    grows_to(&el, at(8.0, 5.0), 1.0, 96.0);
    grows_to(&el, at(4.0, 8.0), 1.0, 95.0);
    let ExtendRefusal::UsedUp(_) = refused(&el, at(8.0, 5.0), 7.0) else {
        panic!("not used up")
    };
}

/// Issue #4016: an edge moved to the far end of its neighbour at an inner corner, or past it, is
/// refused as using it up, never as not meeting it. The L's side is 7 long.
/// Two sides of a hole moved at each other each shorten the sides between them: they build until
/// they meet halfway.
#[test]
fn an_edge_moved_past_its_neighbour_at_an_inner_corner_uses_it_up() {
    let el = plate(polygon(&EL), vec![]);
    let side = edge_through(&el, [4.0, 8.0, 0.0]);
    for by in [7.0 - 1e-6, 7.0, 7.0 + 1e-6, 8.0, 100.0] {
        let got = refused(&el, [8.0, 5.0, 0.0], by);
        assert_eq!(got, ExtendRefusal::UsedUp(side), "by {by}");
    }
    let hole = polygon(&[[3.0, 3.0], [3.0, 7.0], [7.0, 7.0], [7.0, 3.0]]);
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let holed = plate(polygon(&square), vec![hole]);
    let sides = [[3.0, 5.0, 0.0], [7.0, 5.0, 0.0]].map(|at| edge_through(&holed, at));
    let by = |d: f64| run(&holed, &sides, d, Continuation::Natural);
    assert!(rel(total_area(&by(1.5).unwrap().body), 96.0) < 1e-9);
    for d in [2.0, 2.5] {
        let got = refusal(by(d).unwrap_err());
        assert!(matches!(got, ExtendRefusal::Flips(_)), "by {d}: {got:?}");
    }
}

/// Issue #4016: a curved neighbour at an inner corner that the moved edge meets twice is cut at
/// the crossing nearer the corner. A plate 12 by 5 with a half disc of radius 2 on its top, from
/// (4, 5) over to (0, 5), and the same with a cubic. The top beside it moved up by 1 ends at
/// `2 + sqrt 3`, not at `2 - sqrt 3`; past the half disc's top it uses the arc up.
#[test]
fn a_curved_neighbour_at_an_inner_corner_is_cut_at_the_nearer_crossing() {
    let on = |bump: Segment| {
        plate(
            vec![
                line([0.0, 0.0], [12.0, 0.0]),
                line([12.0, 0.0], [12.0, 5.0]),
                line([12.0, 5.0], [4.0, 5.0]),
                bump,
                line([0.0, 5.0], [0.0, 0.0]),
            ],
            vec![],
        )
    };
    let top = [8.0, 5.0, 0.0];
    let round = on(arc([2.0, 5.0], [4.0, 5.0], [0.0, 5.0]));
    let beside = 10.0 - (3f64.sqrt() / 2.0 + PI / 3.0);
    let out = grows_to(&round, top, 1.0, 60.0 + 2.0 * PI + beside);
    assert!(has_vertex(&out, [2.0 + 3f64.sqrt(), 6.0, 0.0]));
    assert!(matches!(
        refused(&round, top, 3.0),
        ExtendRefusal::UsedUp(_)
    ));
    let bent = on(cubic([4.0, 5.0], [3.0, 8.0], [1.0, 8.0], [0.0, 5.0]));
    // y = 5 + 9 t (1 - t), x = 4 - 3 t - 3 t^2 + 2 t^3, 6.3 between them: y is 6 first at this t
    let t = (1.0 - (5f64 / 9.0).sqrt()) / 2.0;
    let (cubed, fourth) = (fmath::powi(t, 3), fmath::powi(t, 4));
    let beside = 9.0 * t * (8.0 - 6.5 * t - t * t - 2.0 * cubed + 0.8 * fourth);
    grows_to(&bent, top, 1.0, 60.0 + 6.3 + beside);
}

/// Issue #4016: the moved edge runs into another part of the outline. A plate 12 by 5 with an arm
/// over it from the left, 5 above, whose end hangs down to 2 above: by 1 it grows by 8, by 2 it
/// touches the arm's end and by 3 it crosses it, both refused by name.
#[test]
fn an_edge_at_an_inner_corner_does_not_run_into_the_rest_of_the_outline() {
    let hook = plate(polygon(&hook(7.0)), vec![]);
    let at = [8.0, 5.0, 0.0];
    grows_to(&hook, at, 1.0, 118.0);
    let face = hook.faces().next().unwrap().id();
    for by in [2.0, 3.0] {
        assert_eq!(refused(&hook, at, by), ExtendRefusal::Crosses(face), "{by}");
    }
}

/// Issue #4016: the end of the arm that hangs down is a face of its own, sewn on along y = 8 or
/// apart from the arm. By 1 the L's edge builds (118 in all, 8 more); by 2 it lies along that
/// face's edge y = 7, and by 3 it runs into the face: refused with that face named. So is a face
/// standing upright on the way whose lowest corner alone is touched.
#[test]
fn an_edge_at_an_inner_corner_does_not_run_into_another_face() {
    use scx_num::frame::Frame;
    let at = [8.0, 5.0, 0.0];
    let end = plate(
        polygon(&[[10.0, 7.0], [12.0, 7.0], [12.0, 8.0], [10.0, 8.0]]),
        vec![],
    );
    let upright = Frame::new(Point3::new(0.0, 7.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let tip = Region::new(
        polygon(&[[8.0, 0.0], [9.0, 3.0], [7.0, 3.0]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let tip = sheet(&[tip], &upright, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for (arm, other, area) in [(8.0, &end, 118.0), (8.5, &end, 117.0), (8.0, &tip, 119.0)] {
        let both = stitched(&plate(polygon(&hook(arm)), vec![]), other);
        assert_eq!(both.faces().count(), 2);
        let grown = edge_through(&both, at);
        let mine = both.edge(grown).unwrap().fins().next().unwrap().face;
        let far = both
            .faces()
            .map(scx_brep::Face::id)
            .find(|f| *f != mine)
            .unwrap();
        grows_to(&both, at, 1.0, area);
        for by in [2.0, 2.5] {
            assert_eq!(
                refused(&both, at, by),
                ExtendRefusal::CrossesFace(far),
                "{arm} {by}"
            );
        }
    }
}

/// Issue #4016: a wall stands on the L's side x = 4, its sheet a NURBS trimmed within: each face is
/// grown alone. Alone the L's side looks like a free edge, but the wall holds it: it is not cut back,
/// and the edge beside it is refused as before, by itself and with the wall's end picked too.
#[test]
fn an_edge_at_an_inner_corner_does_not_cut_back_a_side_another_face_stands_on() {
    let far = [[-1.0, -1.0], [-1.0, 5.0], [14.0, -1.0], [14.0, 5.0]].map(|[y, z]| [4.0, y, z]);
    let net = bilinear_patch(far.to_vec());
    let net = net.faces().next().unwrap().surface().clone();
    let on = |y: f64, z: f64| [(y + 1.0) / 15.0, (z + 1.0) / 6.0];
    let wall = polygon(&[on(5.0, 0.0), on(12.0, 0.0), on(12.0, 3.0), on(5.0, 3.0)]);
    let wall = Region::new(wall, vec![], doc().resolution()).unwrap();
    let wall = face(&net, &Bound::Region(wall), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let both = stitched(&plate(polygon(&EL), vec![]), &wall);
    assert_eq!(both.edges().filter(|e| e.fins().len() == 2).count(), 1);
    let side = edge_through(&both, [4.0, 8.0, 0.0]);
    let [floor, end] = [[8.0, 5.0, 0.0], [4.0, 5.0, 1.5]].map(|p| edge_through(&both, p));
    let got = run(&both, &[floor], 1.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(got), ExtendRefusal::PickAcross(end));
    let got = run(&both, &[floor, end], 1.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(got), ExtendRefusal::NeverMeets(side));
}

/// The outline `pts` on a cylinder of radius 10, unrolled: x round it, y along it.
fn rolled(pts: &[[f64; 2]]) -> Brep {
    let cyl = Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap();
    let unrolled: Vec<[f64; 2]> = pts
        .iter()
        .map(|&[s, z]| {
            let uv = cyl.from_step(Point2::new(s / 10.0, z));
            [uv.x, uv.y]
        })
        .collect();
    let region = Region::new(polygon(&unrolled), vec![], doc().resolution()).unwrap();
    let cyl = Surface::Cylinder(cyl);
    face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The point `s` round that cylinder, `z` along it.
fn on_rolled(s: f64, z: f64) -> [f64; 3] {
    [10.0 * fmath::cos(s / 10.0), 10.0 * fmath::sin(s / 10.0), z]
}

/// Issue #4016: the hook on a cylinder, clear of its seam and lying across it: read as one outline
/// either way. By 1 it builds, by 2 the edge would lie along the arm's end, by 3 run through it.
#[test]
fn an_edge_at_an_inner_corner_on_a_cylinder_s_seam_does_not_run_through_the_outline() {
    for from in [1.0, -3.0, -8.0, -11.0] {
        let hook = rolled(&hook(7.0).map(|[s, z]| [s + from, z]));
        let id = hook.faces().next().unwrap().id();
        let at = on_rolled(from + 8.0, 5.0);
        grows_to(&hook, at, 1.0, 118.0);
        for by in [2.0, 3.0] {
            let got = refused(&hook, at, by);
            assert_eq!(got, ExtendRefusal::Crosses(id), "{from} {by}");
        }
    }
}

/// Issue #4016: the L on a cylinder, its bottom cut off along a slanted plane: that edge can't be
/// read in the surface's own coordinates, so the outline can't be checked. The edge at the inner
/// corner is refused as not checked, though nothing is in its way; the end of the bar, between two
/// outer corners, builds as before.
#[test]
fn an_edge_at_an_inner_corner_of_a_face_that_can_t_be_checked_is_refused() {
    use scx_num::frame::Frame;
    use scx_surface::Plane;
    let slanted = Frame::new(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.1, 0.0, 1.0),
        Vec3::Y,
    )
    .unwrap();
    let slanted = Surface::Plane(Plane::new(slanted));
    let cut = scx_boolean::Tool::Surface(&slanted);
    let [x, y, z] = on_rolled(6.0, 3.0);
    let el = with_cx(|cx| scx_boolean::trim_by(&rolled(&EL), cut, &[Point3::new(x, y, z)], cx))
        .unwrap()
        .body;
    let id = el.faces().next().unwrap().id();
    let inner = edge_through(&el, on_rolled(8.0, 5.0));
    let got = run(&el, &[inner], 1.0, Continuation::Natural).unwrap_err();
    let LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Unchecked(f))) = got else {
        panic!("{got:?}")
    };
    assert_eq!(f, id);
    let side = edge_through(&el, on_rolled(12.0, 3.0));
    let grown = natural(&el, side, 0.5);
    assert!(total_area(&grown) > total_area(&el) + 2.0);
}

/// Issue #4016: the L turned over, flat and on the cylinder: its corner is as much an inner one.
#[test]
fn an_edge_at_an_inner_corner_of_a_turned_face_moves_out() {
    for (el, at) in [
        (plate(polygon(&EL), vec![]), [8.0, 5.0, 0.0]),
        (rolled(&EL), on_rolled(8.0, 5.0)),
    ] {
        let mut d = el.edit();
        d.reverse_sheet(&doc()).unwrap();
        let turned = d.finish(&doc()).unwrap().0;
        grows_to(&turned, at, 1.0, 96.0);
        let ExtendRefusal::UsedUp(_) = refused(&turned, at, 7.0) else {
            panic!("not used up")
        };
    }
}

/// Issue #4016: the straight side of a half-disc hole of radius 3 moved 1 into it: the one arc is
/// cut at both its ends, and what is left of the hole is the segment 1 from the middle.
#[test]
fn an_arc_between_two_inner_corners_is_cut_at_both_ends() {
    let hole = vec![
        arc([5.0, 5.0], [8.0, 5.0], [2.0, 5.0]),
        line([2.0, 5.0], [8.0, 5.0]),
    ];
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![hole],
    );
    let left = 9.0 * fmath::acos(1.0 / 3.0) - 8.0_f64.sqrt();
    grows_to(&b, [5.0, 5.0, 0.0], 1.0, 100.0 - left);
}

/// Issue #4016: a cubic beside the edge that leaves the corner to the left and has turned by more
/// than 90 degrees where it is cut. It still runs the way it did.
#[test]
fn a_neighbour_that_has_turned_round_by_its_cut_keeps_its_way() {
    // from (4, 5) out to the left, up and back over the edge, to (6, 12)
    let bend = cubic([4.0, 5.0], [-1.0, 5.2], [-1.0, 9.0], [6.0, 12.0]);
    let mut outline = polygon(&[[-3.0, 0.0], [12.0, 0.0], [12.0, 5.0], [4.0, 5.0]]);
    outline.pop();
    outline.push(bend);
    outline.push(line([6.0, 12.0], [-3.0, 12.0]));
    outline.push(line([-3.0, 12.0], [-3.0, 0.0]));
    let b = plate(outline, vec![]);
    grows_to(&b, [8.0, 5.0, 0.0], 5.0, 109.94 + 54.158194307214);
}

/// Issue #4016: a neighbour in line with the picked edge is followed forward as before, and never
/// met. One that turns inward by a millionth of a radian is at an inner corner: used up.
#[test]
fn a_neighbour_in_line_with_the_edge_is_at_no_inner_corner() {
    for (up, inner) in [(0.0, false), (4e-6, true)] {
        let mut outline = EL.to_vec();
        outline.insert(3, [8.0, 5.0]);
        outline[4][1] += up;
        let got = refused(&plate(polygon(&outline), vec![]), [10.0, 5.0, 0.0], 1.0);
        match got {
            ExtendRefusal::UsedUp(_) => assert!(inner),
            ExtendRefusal::NeverMeets(_) => assert!(!inner),
            other => panic!("{other:?}"),
        }
    }
}

/// Issue #4016: the L's edge up to the plane y = 6. Moved onto it ([`mate_sheet_edge`]) and by the
/// distance to it the sheet is the same, 96. By a longer reach to be cut back
/// ([`extend_sheet_to_cut`]) it grows as well; the plane cuts the L's leg too, so which pieces to
/// keep is the caller's.
#[test]
fn an_edge_at_an_inner_corner_is_extended_up_to_a_plane() {
    use scx_num::frame::Frame;
    use scx_surface::Plane;
    let el = plate(polygon(&EL), vec![]);
    let e = edge_through(&el, [8.0, 5.0, 0.0]);
    let at = Frame::new(Point3::new(0.0, 6.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let to = Surface::Plane(Plane::new(at));
    let mated = with_cx(|cx| mate_sheet_edge(&el, e, &to, cx)).unwrap().body;
    let moved = grows_to(&el, [8.0, 5.0, 0.0], 1.0, 96.0);
    assert!(rel(total_area(&mated), 96.0) < 1e-9);
    assert_eq!(
        (counts(&mated), vbox(&mated)),
        (counts(&moved), vbox(&moved))
    );
    let how = Continuation::Natural;
    let long = with_cx(|cx| extend_sheet_to_cut(&el, &[e], mm(3.0), how, Measure::AtMiddle, cx))
        .unwrap()
        .body;
    assert!(rel(total_area(&long), 88.0 + 24.0) < 1e-9);
}

/// The least that is left of the edge beside the L's edge: 0.00003 builds, 0.000015 and less is used up, flat and on the cylinder. And the least a hole's side moves, both its ends at inner corners:
/// 0.000015.
#[test]
fn an_edge_at_an_inner_corner_leaves_no_less_than_the_tolerance() {
    for (el, at) in [
        (plate(polygon(&EL), vec![]), [8.0, 5.0, 0.0]),
        (rolled(&EL), on_rolled(8.0, 5.0)),
    ] {
        for by in [3e-5, 7.0 - 3e-5] {
            let out = grows_to(&el, at, by, 88.0 + 8.0 * by);
            assert_eq!(counts(&out), (1, 6, 6), "by {by}");
        }
        for by in [7.0 - 1.5e-5, 7.0 - 1e-5, 7.0 - 5e-6] {
            let got = refused(&el, at, by);
            assert!(matches!(got, ExtendRefusal::UsedUp(_)), "{by}: {got:?}");
        }
    }
    let hole = polygon(&[[3.0, 3.0], [3.0, 7.0], [7.0, 7.0], [7.0, 3.0]]);
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let holed = plate(polygon(&square), vec![hole]);
    grows_to(&holed, [3.0, 5.0, 0.0], 1.5e-5, 84.0 + 4.0 * 1.5e-5);
}

/// The L with the end of the arm over it a face of its own: every grant gives the answer of an
/// unlimited one or says that it ran out, by 1 (it builds), by 2 (it touches that face) and by 8 (the
/// side is used up). A stop is a stop.
#[test]
fn a_short_budget_or_a_stop_at_an_inner_corner_is_said_as_such() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    let end = [[10.0, 7.0], [12.0, 7.0], [12.0, 8.0], [10.0, 8.0]];
    let both = stitched(
        &plate(polygon(&hook(8.0)), vec![]),
        &plate(polygon(&end), vec![]),
    );
    let e = edge_through(&both, [8.0, 5.0, 0.0]);
    let run = |d: f64, limit: u64, stop: &Stop| {
        let (doc, mut settings, mut scratch) = (doc(), Settings::new(), Scratch::new());
        settings.budget = limit;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let how = Continuation::Natural;
        extend_sheet(&both, &[e], mm(d), how, Measure::AllAlong, &mut cx)
            .map(|x| total_area(&x.body))
    };
    for d in [1.0, 2.0, 8.0] {
        let whole = run(d, u64::MAX, &Stop::new());
        let (mut short, mut told) = (0, 0);
        for limit in (0..300).chain((300..6000).step_by(61)) {
            match run(d, limit, &Stop::new()) {
                Err(err) if err.kind() == ErrorKind::Exhausted => short += 1,
                got => {
                    assert_eq!(format!("{got:?}"), format!("{whole:?}"), "{d} {limit}");
                    told += 1;
                }
            }
        }
        assert!(short > 0 && told > 0, "{d}: {short} {told}");
        let stop = Stop::new();
        stop.set();
        assert!(matches!(run(d, u64::MAX, &stop), Err(LocalError::Stopped)));
    }
}

/// The quarter disc of radius 10: its bottom moved down 5 keeps the arc and adds a straight
/// edge along the arc's tangent at (10, 0) down to (10, -5). The area is `25π + 10·5`.
#[test]
fn a_curved_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            arc([0.0, 0.0], [10.0, 0.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 10.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), 25.0 * PI + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// A disc's circle moved out is the larger disc; a hole's circle moved out of the face
/// shrinks toward its centre, and past it is refused.
#[test]
fn circles_grow_and_holes_shrink() {
    let disc = plate(
        vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
    );
    let e = edge_through(&disc, [5.0, 0.0, 0.0]);
    let out = natural(&disc, e, 3.0);
    assert!(rel(total_area(&out), 64.0 * PI) < 1e-12);
    let holed = plate(
        polygon(&[[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]),
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            2.0,
            Sense::Reversed,
        )]],
    );
    let hole = edge_through(&holed, [2.0, 0.0, 0.0]);
    let out = natural(&holed, hole, 1.0);
    assert!(rel(total_area(&out), 400.0 - PI) < 1e-12);
    let e = run(&holed, &[hole], 3.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::PastCentre(_)));
}

/// On a plane every continuation is the plane itself.
#[test]
fn every_continuation_of_a_plane_is_the_same() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let base = natural(&b, top, 5.0);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[top], 5.0, how).unwrap().body;
        assert_eq!(vbox(&out), vbox(&base));
        assert_eq!(total_area(&out), total_area(&base));
    }
}

/// The quarter cylinder of radius 10 and height 20, its top arc moved up 5: height 25, area
/// `(π/2)·10·25 = 125π`.
#[test]
fn a_quarter_cylinder_grows_along_its_axis() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc())).unwrap();
    let h = 0.5f64.sqrt() * r;
    let top = edge_through(&m.body, [h, h, 20.0]);
    let out = natural(&m.body, top, 5.0);
    assert!(
        rel(total_area(&out), 125.0 * PI) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert!((vbox(&out)[5] - 25.0).abs() < 1e-9);
}

/// The arch on legs: the profile (5, -5) up to (5, 0), the half circle of radius 5 about the
/// origin to (-5, 0), down to (-5, -5), extruded 10 with the caps and the closing wall taken
/// away. Three faces, 3 + 3 boundary edges along the profile, 2 outer sides, 2 seams.
fn legs_arch() -> Brep {
    let outer = vec![
        line([5.0, -5.0], [5.0, 0.0]),
        arc([0.0, 0.0], [5.0, 0.0], [-5.0, 0.0]),
        line([-5.0, 0.0], [-5.0, -5.0]),
        line([-5.0, -5.0], [5.0, -5.0]),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let gone = [m.faces.start, m.faces.end, m.faces.walls[0][3]];
    with_cx(|cx| scx_local::remove_faces(&m.body, &gone, cx))
        .unwrap()
        .done
        .body
}

/// Extended 5 at its top from the arc's edge or a leg's, the whole top rises to z = 15:
/// the area is `1.5 (2·50 + 50π)`, the counts kept. A leg's outer side moved 5 adds `10·5`.
#[test]
fn the_whole_top_of_an_arch_rises_from_any_pick() {
    let b = legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    let a0 = 100.0 + 50.0 * PI;
    assert!(rel(total_area(&b), a0) < 1e-12);
    let w = 0.5f64.sqrt() * 5.0;
    for through in [[w, w, 10.0], [5.0, -2.5, 10.0], [-5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = natural(&b, e, 5.0);
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        assert!(rel(total_area(&out), 1.5 * a0) < 1e-12, "{through:?}");
        assert_eq!(class(&out), Class::Sheet);
    }
    let side = edge_through(&b, [5.0, -5.0, 5.0]);
    let out = natural(&b, side, 5.0);
    assert!(rel(total_area(&out), a0 + 50.0) < 1e-12);
    assert!(
        near_box(vbox(&out), [-5.0, -10.0, 0.0, 5.0, 0.0, 10.0]),
        "{:?}",
        vbox(&out)
    );
}

#[test]
fn bad_distances_and_edges_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let e = edge_through(&b, [4.5, 0.0, 0.0]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let err = run(&b, &[e], d, Continuation::Natural).unwrap_err();
        assert_eq!(refusal(err), ExtendRefusal::NotPositive, "{d}");
    }
    let err = run(&b, &[e], 1e-9, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::BelowResolution);
    let err = run(&b, &[], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdges);
    let err = run(&b, &[e, e], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Repeated(e));
    let arch = legs_arch();
    let seam = edge_through(&arch, [5.0, 0.0, 5.0]);
    let err = run(&arch, &[seam], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NotBoundary(seam));
    let far = arch.edges().map(scx_brep::Edge::id).max().unwrap();
    let err = run(&b, &[far], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdge(far));
}

/// The face of `s` over STEP's angles (or heights) `[u0, u1] x [v0, v1]`.
fn patch(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let step = |a: f64, b: f64| -> Point2 {
        match s {
            Surface::Cone(k) => k.from_step(Point2::new(a, b)),
            Surface::Sphere(k) => k.from_step(Point2::new(a, b)),
            Surface::Torus(k) => k.from_step(Point2::new(a, b)),
            _ => panic!("not a patch kind"),
        }
    };
    let (lo, hi) = (step(u[0], v[0]), step(u[1], v[1]));
    let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    face(s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The quarter cylinder of radius 10 and height 20, its ruling at angle 0 turned out by
/// `5/10` rad: the area `10·(π/2 + 0.5)·20`, the ruling at angle `-0.5`. Turned by 5 rad the
/// arcs would close over themselves: refused.
#[test]
fn a_ruling_turns_round_its_cylinder() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc())).unwrap();
    let ruling = edge_through(&m.body, [r, 0.0, 10.0]);
    let out = natural(&m.body, ruling, 5.0);
    let want = r * (PI / 2.0 + 0.5) * 20.0;
    assert!(rel(total_area(&out), want) < 1e-12, "{}", total_area(&out));
    assert_eq!(counts(&out), (1, 4, 4));
    let (c, s) = (fmath::cos(-0.5), fmath::sin(-0.5));
    edge_through(&out, [r * c, r * s, 7.0]);
    assert_eq!(class(&out), Class::Sheet);
    let err = run(&m.body, &[ruling], 50.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// A quarter of the cone of radius 10 at height 0 opening at 30 degrees, heights 0 to 10.
/// The top parallel moved 4 along the generators rises `4·cos 30°`; the area is the quarter
/// frustum's `(π/4)(r0 + r1)·slant`. The bottom one moved 25 passes the apex (20 down the
/// generator): refused. The same in a mirror.
#[test]
fn a_cone_s_parallel_moves_along_its_generators() {
    let a = PI / 6.0;
    let k = fmath::tan(a);
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + k * v;
    let top = edge_through(&b, [0.0, rad(10.0), 10.0]);
    let bottom = edge_through(&b, [0.0, 10.0, 0.0]);
    let v1 = 10.0 + 4.0 * fmath::cos(a);
    let want = PI / 4.0 * (rad(0.0) + rad(v1)) * v1 / fmath::cos(a);
    for (b, up) in and_mirrored(&b).into_iter().zip([1.0, 1.0, -1.0]) {
        let out = natural(&b, top, 4.0);
        assert!(
            rel(total_area(&out), want) < 1e-12,
            "{} {want}",
            total_area(&out)
        );
        let box_ = vbox(&out);
        let far = if up > 0.0 { box_[5] } else { -box_[2] };
        assert!((far - v1).abs() < 1e-9);
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let err = run(&b, &[bottom], 25.0, Continuation::Natural).unwrap_err();
        assert_eq!(refusal(err), ExtendRefusal::PastCentre(bottom));
    }
}

/// The quarter cone above, its ruling at angle 0 grown by 2 (solidcore#33017): every point of
/// the new edge 2 from the ruling across the cone. Unrolled, the strip added is the rectangle on
/// the ruling, its ends square to it: `2 slant`. The arcs beside it are kept and each run on
/// along its geodesic, an edge of its own. No distance is too far for it: 100 on, its lower corner
/// has turned `atan(100 / 20) / sin a`, 157 degrees of the 270 open.
#[test]
fn a_cone_s_ruling_moves_the_distance_all_along() {
    let a = PI / 6.0;
    let k = fmath::tan(a);
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + k * v;
    let ruling = edge_through(&b, [rad(5.0), 0.0, 5.0]);
    let slant = 10.0 / fmath::cos(a);
    for d in [2.0, 15.0, 60.0, 100.0] {
        let done = run(&b, &[ruling], d, Continuation::Natural).unwrap();
        let out = done.body;
        let want = (PI / 4.0 * (rad(0.0) + rad(10.0)) + d) * slant;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-7, "{d}: {got} {want}");
        assert_eq!(counts(&out), (1, 6, 6), "{d}");
        assert_eq!(class(&out), Class::Sheet);
        // unrolled, a point `rho` from the apex and `theta` round lies at the angle `theta sin a`
        for p in far_edge(&out, |p| p.y < -0.1, 20) {
            let ring = (p.x * p.x + p.y * p.y).sqrt();
            let at = ring / fmath::sin(a) * fmath::sin(-fmath::atan2(p.y, p.x) * fmath::sin(a));
            assert!((at - d).abs() < 1e-5, "{at} at {p:?}");
        }
        // each side runs on square to the ruling, straight when unrolled, to its corner
        for along in [rad(0.0) / fmath::sin(a), rad(10.0) / fmath::sin(a)] {
            let (rho, round) = (
                fmath::hypot(along, d),
                fmath::atan2(d, along) / fmath::sin(a),
            );
            let ring = rho * fmath::sin(a);
            let z = rho * fmath::cos(a) - rad(0.0) / k;
            let corner = [ring * fmath::cos(round), -ring * fmath::sin(round), z];
            assert!(near_vertex(&out, corner, 1e-5), "{d}: {corner:?}");
        }
    }
}

/// The quarter cone above, both its rulings picked, grown by 2 (D102). One step of the surface
/// turns each ruling round the axis, so asked at the middle each moves in proportion to the
/// distance `rho` from the apex: 2 at the middle (`rho` 25.774), 1.552 at the foot (20) and 2.448
/// at the top (31.547). Asked all along each moves 2 everywhere (row `PF6909`): the cone unrolled,
/// each side gains the strip `2 x slant`. At 60 the two moved rulings, `60 / tan 67.5` = 24.9 from
/// the apex, would cross behind the axis: refused, though each alone is grown so far. The
/// parallels, which move evenly, are grown together as ever; a ruling with a parallel it meets is
/// refused by name.
#[test]
fn a_cone_s_two_rulings_are_moved_all_along_together() {
    let a = PI / 6.0;
    let k = fmath::tan(a);
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + k * v;
    let one = edge_through(&b, [rad(5.0), 0.0, 5.0]);
    let two = edge_through(&b, [0.0, rad(5.0), 5.0]);
    let foot = edge_through(
        &b,
        [
            10.0 * fmath::cos(PI / 4.0),
            10.0 * fmath::sin(PI / 4.0),
            0.0,
        ],
    );
    let r = rad(10.0) * fmath::cos(PI / 4.0);
    let top = edge_through(&b, [r, r, 10.0]);
    let grow = |edges: &[EdgeId], measure| {
        with_cx(|cx| extend_sheet(&b, edges, mm(2.0), Continuation::Natural, measure, cx))
    };
    let out = grow(&[one, two], Measure::AtMiddle).unwrap().body;
    let turned = |x: f64, y: f64| -fmath::atan2(y, x);
    let mut ends = [f64::INFINITY, 0.0_f64];
    for p in far_edge(&out, |p| p.y < -0.1, 20) {
        let along = fmath::hypot(p.x, p.y) * turned(p.x, p.y);
        ends = [ends[0].min(along), ends[1].max(along)];
    }
    let step = 2.0 / rad(5.0);
    for (got, want) in ends.into_iter().zip([step * rad(0.0), step * rad(10.0)]) {
        assert!((got - want).abs() < 5e-3, "{ends:?} for {want}");
    }
    assert!(
        (ends[0] - 1.552).abs() < 5e-3 && (ends[1] - 2.448).abs() < 5e-3,
        "{ends:?}"
    );
    let face = b.faces().next().unwrap().id();
    let err = grow(&[one, top], Measure::AllAlong).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::SeveralUneven(face));
    let slant = 10.0 / fmath::cos(a);
    for d in [2.0, 15.0] {
        let out = run(&b, &[one, two], d, Continuation::Natural).unwrap().body;
        let want = (PI / 4.0 * (rad(0.0) + rad(10.0)) + 2.0 * d) * slant;
        assert!(
            rel(total_area(&out), want) < 1e-6,
            "{d}: {}",
            total_area(&out)
        );
        assert_eq!(class(&out), Class::Sheet, "{d}");
    }
    let err = run(&b, &[one, two], 60.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Crosses(face));
    for measure in [Measure::AllAlong, Measure::AtMiddle] {
        grow(&[foot, top], measure).unwrap();
    }
}

/// The cap of the sphere of radius 4 above latitude 30 degrees (a seam, a pole) grown by 0.8
/// down its meridians: latitude `π/6 - 0.2`, area `2πR²(1 - sin lat)`. Grown past the far
/// pole: refused.
#[test]
fn a_sphere_s_cap_grows_down_its_meridians() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, 2.0 * PI], [PI / 6.0, PI / 2.0]);
    let rim = edge_through(&b, [r * fmath::cos(PI / 6.0), 0.0, r * 0.5]);
    let out = natural(&b, rim, 0.8);
    let lat = PI / 6.0 - 0.2;
    let want = 2.0 * PI * r * r * (1.0 - fmath::sin(lat));
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert!((vbox(&out)[2] - r * fmath::sin(lat)).abs() < 1e-9);
    assert_eq!(counts(&out), counts(&b));
    assert_eq!(class(&out), Class::Sheet);
    let err = run(&b, &[rim], 4.0 * PI, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PastCentre(rim));
}

/// The sphere of radius 4 between longitudes 0 and π/2 and latitudes 0 and π/3, its
/// meridian at longitude 0 grown by 1 (solidcore#33017): every point of the new edge 1 from it
/// across the sphere, so on the small circle `R sin(1/R)` from the meridian's plane. The strip
/// added lies between two great circles square to the meridian, π/3 apart:
/// `(π/3)·R²·sin(1/R)`. A quarter of the way round the sphere (`R π/2`, 6.28) all the new points
/// meet in one: up to it the edge moves all along, past it no edge does. Grown 100: refused.
#[test]
fn a_sphere_s_meridian_moves_the_distance_all_along() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, PI / 2.0], [0.0, PI / 3.0]);
    let at = |lon: f64, lat: f64| {
        let (cl, sl) = (fmath::cos(lat), fmath::sin(lat));
        [r * cl * fmath::cos(lon), r * cl * fmath::sin(lon), r * sl]
    };
    let meridian = edge_through(&b, at(0.0, 0.4));
    for d in [1.0, 3.0, 6.0] {
        let done = run(&b, &[meridian], d, Continuation::Natural).unwrap();
        let out = done.body;
        let off = fmath::sin(d / r);
        let want = r * r * (PI / 2.0 * fmath::sin(PI / 3.0) + PI / 3.0 * off);
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-7, "{d}: {got} {want}");
        assert_eq!(class(&out), Class::Sheet);
        for p in far_edge(&out, |p| (p.y + r * off).abs() < 0.01, 20) {
            assert!((p.y + r * off).abs() < 1e-5, "{d}: {p:?}");
        }
        // each side runs on along its great circle, square to the meridian, to its corner
        for lat in [0.0, PI / 3.0] {
            let [x, _, z] = at(0.0, lat);
            let c = fmath::cos(d / r);
            assert!(near_vertex(&out, [x * c, -r * off, z * c], 1e-5), "{d}");
        }
    }
    // Past there the new points have crossed: refused, and built only where the distance is
    // asked at the middle, which itself ends where the face would wrap onto itself.
    let err = run(&b, &[meridian], 6.5, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Folds(meridian));
    at_middle(&b, meridian, 6.5).unwrap();
    assert!(run(&b, &[meridian], 100.0, Continuation::Natural).is_err());
    let err = at_middle(&b, meridian, 100.0).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// Rulings and meridians turned past half a turn, and a meridian just under and just over
/// one: the plane through the axis and the turned curve cuts the sides in two places each,
/// and past half a turn the one on the axis's far side is passed on the way. The sphere's
/// meridian (past 6.28) and the torus's are past where every point of them can move the
/// distance, so it is asked at their middle; a cylinder's ruling does both. Each area is the
/// turned angle's sector, the length across measured at the edge's middle: a sphere's
/// `θ·R²·(sin v1 - sin v0)`, a cylinder's `θ·r·h`, a torus's `θ·r·[R w + r sin w]`.
#[test]
fn a_side_turned_past_half_a_turn_ends_on_the_turned_curve() {
    let grown = |b: &Brep, at: [f64; 3], d: f64, want: f64, to: [f64; 3]| {
        let out = at_middle(b, edge_through(b, at), d).unwrap().body;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-12, "{d}: {got} {want}");
        assert_eq!(counts(&out), counts(b));
        assert_eq!(class(&out), Class::Sheet);
        edge_through(&out, to);
    };
    let round = |rho: f64, turn: f64, z: f64| [rho * fmath::cos(turn), -rho * fmath::sin(turn), z];
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, PI / 2.0], [0.0, PI / 3.0]);
    let (rho, z) = (r * fmath::cos(0.4), r * fmath::sin(0.4));
    // half a turn is 10.8828 across; the area is 21.7656 + 4 d
    for (d, past) in [(10.8, false), (11.0, true), (12.0, true), (16.0, true)] {
        let turn = d / (r * fmath::cos(PI / 6.0));
        assert_eq!(turn > PI, past);
        let want = (PI / 2.0 + turn) * r * r * fmath::sin(PI / 3.0);
        grown(&b, [rho, 0.0, z], d, want, round(rho, turn, z));
    }
    let b = quarter_cylinder();
    let want = 10.0 * (PI / 2.0 + 4.0) * 20.0;
    grown(&b, [10.0, 0.0, 9.0], 40.0, want, round(10.0, 4.0, 9.0));
    let torus = Surface::Torus(Torus::new(plain(), mm(10.0), mm(2.0), Sense::Forward).unwrap());
    let w = PI / 4.0;
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, w]);
    let turn = 45.0 / (10.0 + 2.0 * fmath::cos(w / 2.0));
    let want = (PI / 2.0 + turn) * 2.0 * (10.0 * w + 2.0 * fmath::sin(w));
    let (rho, z) = (10.0 + 2.0 * fmath::cos(0.3), 2.0 * fmath::sin(0.3));
    grown(&b, [rho, 0.0, z], 45.0, want, round(rho, turn, z));
}

/// The cylinder of radius 10 between angles 0 and π/2 and heights 0 and 20.
fn quarter_cylinder() -> Brep {
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap());
    let u = PI / 2.0 * 10.0;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A ruling or meridian and the parallel beside it, both picked, the first turned past a
/// quarter turn and past half of one: the corner is on the turned curve, though the far side
/// of the axis is nearer to where it was. The areas are the closed forms of
/// [`a_side_turned_past_half_a_turn_ends_on_the_turned_curve`] with the parallel moved too, the
/// distance met at the middle. All along, a cylinder's is the same; a cone's and a sphere's are
/// refused.
#[test]
fn a_corner_of_two_picked_edges_turns_with_the_ruling() {
    let grown = |b: &Brep, picks: [[f64; 3]; 2], d: f64, want: f64, even: bool| {
        let picks = picks.map(|p| edge_through(b, p));
        if !even {
            refused_together(b, &picks, d);
        }
        let out = if even {
            run(b, &picks, d, Continuation::Natural)
        } else {
            all_at_middle(b, &picks, d)
        }
        .unwrap_or_else(|err| panic!("{d}: {err}"))
        .body;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-12, "{d}: {got} {want}");
        assert_eq!(counts(&out), counts(b));
        assert_eq!(class(&out), Class::Sheet);
    };
    let b = quarter_cylinder();
    let h = 10.0 * fmath::cos(PI / 4.0);
    for d in [25.0, 40.0] {
        let want = 10.0 * (PI / 2.0 + d / 10.0) * (20.0 + d);
        grown(&b, [[10.0, 0.0, 9.0], [h, h, 20.0]], d, want, true);
    }
    let picks = [[10.0, 0.0, 9.0], [h, h, 20.0]].map(|p| edge_through(&b, p));
    let err = run(&b, &picks, 48.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
    let a = PI / 6.0;
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    let h = rad(10.0) * fmath::cos(PI / 4.0);
    for d in [30.0, 45.0] {
        let v1 = 10.0 + d * fmath::cos(a);
        let turned = PI / 2.0 + d / rad(5.0);
        let want = turned / 2.0 * (rad(0.0) + rad(v1)) * v1 / fmath::cos(a);
        grown(&b, [[rad(4.0), 0.0, 4.0], [h, h, 10.0]], d, want, false);
    }
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, PI / 2.0], [1.2, 1.4]);
    let h = r * fmath::cos(1.2) * fmath::cos(PI / 4.0);
    let meridian = [r * fmath::cos(1.25), 0.0, r * fmath::sin(1.25)];
    for d in [2.5, 4.0] {
        let turned = PI / 2.0 + d / (r * fmath::cos(1.3));
        let want = turned * r * r * (fmath::sin(1.4) - fmath::sin(1.2 - d / r));
        grown(&b, [meridian, [h, h, r * fmath::sin(1.2)]], d, want, false);
    }
}

/// A sphere's octant and a quarter cone from its apex, both sides that meet at the pole or the
/// apex picked: not taken yet at the middle, and refused at that vertex; refused all along.
#[test]
fn two_picked_edges_meeting_at_a_pole_or_an_apex_are_refused_there() {
    let q = PI / 2.0;
    let (r, k) = (4.0, fmath::tan(PI / 6.0));
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), PI / 6.0, Sense::Forward).unwrap());
    let (c, s) = (r * fmath::cos(0.7), r * fmath::sin(0.7));
    for (b, picks, tip) in [
        (
            patch(&sphere, [0.0, q], [0.0, q]),
            [[c, 0.0, s], [0.0, c, s]],
            r,
        ),
        (
            patch(&cone, [0.0, q], [-10.0 / k, 0.0]),
            [[4.0, 0.0, -6.0 / k], [0.0, 4.0, -6.0 / k]],
            -10.0 / k,
        ),
    ] {
        let picks = picks.map(|p| edge_through(&b, p));
        for d in [1.0, 4.0] {
            refused_together(&b, &picks, d);
            let err = all_at_middle(&b, &picks, d).unwrap_err();
            let LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Vertex(v))) = err
            else {
                panic!("{d}: {err:?}")
            };
            let at = b.vertex(v).unwrap().point();
            assert!(at.distance(Point3::new(0.0, 0.0, tip)) < 1e-9, "{at:?}");
        }
    }
}

/// Quarter patches of a cone and a sphere that lie across the seam of their parallels'
/// parameter, on either side of the surface, each ruling or meridian turned in turn: the
/// parallels, one run with its curve and one against it, grow over the seam by the turn, the distance
/// met at the middle.
#[test]
fn a_parallel_across_its_seam_grows_its_own_way_round_at_the_middle() {
    let q = PI / 2.0;
    let a = PI / 6.0;
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    // the point at STEP's `(u, v)`, on a reversed surface too
    let at = |s: &Surface, u: f64, v: f64| {
        let uv = match s {
            Surface::Cone(k) => k.from_step(Point2::new(u, v)),
            Surface::Sphere(k) => k.from_step(Point2::new(u, v)),
            _ => panic!("not a patch kind"),
        };
        let p = s.point(uv);
        [p.x, p.y, p.z]
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, sense).unwrap());
        let ball = Surface::Sphere(Sphere::new(plain(), mm(4.0), sense).unwrap());
        let frustum = 0.5 * (rad(0.0) + rad(10.0)) * 10.0 / fmath::cos(a);
        let zone = 16.0 * fmath::sin(PI / 3.0);
        for (s, top, v, radius, strip) in [
            (&cone, 10.0, 4.0, rad(5.0), frustum),
            (&ball, PI / 3.0, 0.4, 4.0 * fmath::cos(PI / 6.0), zone),
        ] {
            for lon in [-q / 2.0, 0.0, 3.5 * q] {
                let b = patch(s, [lon, lon + q], [0.0, top]);
                for (end, way) in [(lon, -1.0), (lon + q, 1.0)] {
                    for by in [0.3, 2.0, 4.0] {
                        let what = format!("{sense:?} {lon} {end} {by}");
                        let e = edge_through(&b, at(s, end, v));
                        let out = at_middle(&b, e, by * radius).unwrap().body;
                        let (got, want) = (total_area(&out), (q + by) * strip);
                        assert!(rel(got, want) < 1e-12, "{what}: {got} {want}");
                        edge_through(&out, at(s, end + way * by, v));
                        assert_eq!(counts(&out), counts(&b), "{what}");
                        assert_eq!(class(&out), Class::Sheet, "{what}");
                    }
                }
            }
        }
    }
}

/// Quarter patches of a cone and a sphere that lie across the seam of their parallels'
/// parameter, on either side of the surface, each ruling or meridian moved in turn, every point
/// the distance asked: the sides beside it run on over the seam, one with its curve and one
/// against it. The strip added is the rectangle `d` by the slant on the cone, which unrolls
/// flat, and `R² (v1 - v0) sin(d/R)` on the sphere.
#[test]
fn a_parallel_across_its_seam_grows_its_own_way_round() {
    let q = PI / 2.0;
    let a = PI / 6.0;
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    // the point at STEP's `(u, v)`, on a reversed surface too
    let at = |s: &Surface, u: f64, v: f64| {
        let uv = match s {
            Surface::Cone(k) => k.from_step(Point2::new(u, v)),
            Surface::Sphere(k) => k.from_step(Point2::new(u, v)),
            _ => panic!("not a patch kind"),
        };
        let p = s.point(uv);
        [p.x, p.y, p.z]
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, sense).unwrap());
        let ball = Surface::Sphere(Sphere::new(plain(), mm(4.0), sense).unwrap());
        let slant = 10.0 / fmath::cos(a);
        let frustum = 0.5 * (rad(0.0) + rad(10.0)) * slant;
        let zone = 16.0 * fmath::sin(PI / 3.0);
        for (s, top, v, whole) in [(&cone, 10.0, 4.0, frustum), (&ball, PI / 3.0, 0.4, zone)] {
            for lon in [-q / 2.0, 0.0, 3.5 * q] {
                let b = patch(s, [lon, lon + q], [0.0, top]);
                for end in [lon, lon + q] {
                    for d in [0.3, 2.0, 4.0] {
                        let what = format!("{sense:?} {lon} {end} {d}");
                        let out = natural(&b, edge_through(&b, at(s, end, v)), d);
                        let strip = if top > 9.0 {
                            d * slant
                        } else {
                            16.0 * top * fmath::sin(d / 4.0)
                        };
                        let (got, want) = (total_area(&out), q * whole + strip);
                        assert!(rel(got, want) < 1e-7, "{what}: {got} {want}");
                        assert_eq!(class(&out), Class::Sheet, "{what}");
                    }
                }
            }
        }
    }
}

/// A steep meridian and a flat cone's ruling moved far round the axis, every point the distance
/// asked, point back against where they ran, and still run from the same end. The strip added
/// is `R² (v1 - v0) sin(d/R)` on the sphere, and the rectangle `d` by the slant on the cone.
#[test]
fn a_flat_ruling_turned_across_the_axis_keeps_its_way() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let (v0, v1) = (PI / 3.0, 5.0 * PI / 12.0);
    let b = patch(&sphere, [0.0, PI / 2.0], [v0, v1]);
    let meridian = edge_through(&b, [r * fmath::cos(1.1), 0.0, r * fmath::sin(1.1)]);
    let out = natural(&b, meridian, 4.5);
    let was = PI / 2.0 * (fmath::sin(v1) - fmath::sin(v0));
    let want = r * r * (was + (v1 - v0) * fmath::sin(4.5 / r));
    let got = total_area(&out);
    assert!(rel(got, want) < 1e-7, "{got} {want}");
    assert_eq!(class(&out), Class::Sheet);
    let a = 7.0 * PI / 18.0;
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 2.0]);
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    let out = natural(&b, edge_through(&b, [rad(0.8), 0.0, 0.8]), 38.0);
    let want = (PI / 4.0 * (rad(0.0) + rad(2.0)) + 38.0) * 2.0 / fmath::cos(a);
    let got = total_area(&out);
    assert!(rel(got, want) < 1e-7, "{got} {want}");
    assert_eq!(class(&out), Class::Sheet);
}

/// A quarter of the torus of radii 10 and 2, its tube angles 0 to π/4. The parallel at π/4
/// moved 1 round the tube goes to `π/4 + 0.5` (a cylinder for its wall), the one at 0 moved
/// 0.6 to `-0.3` (a plane, which meets the torus twice more): the area is
/// `(π/2)·r·[R w + r sin w]` over the new angles. Moved 12 the meridians would close over
/// themselves: refused.
#[test]
fn a_torus_s_parallels_move_round_its_tube() {
    let (big, r) = (10.0, 2.0);
    let torus = Surface::Torus(Torus::new(plain(), mm(big), mm(r), Sense::Forward).unwrap());
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, PI / 4.0]);
    let ring = |w: f64| big + r * fmath::cos(w);
    let area =
        |w0: f64, w1: f64| PI / 2.0 * r * (big * (w1 - w0) + r * (fmath::sin(w1) - fmath::sin(w0)));
    let upper = edge_through(&b, [ring(PI / 4.0), 0.0, r * fmath::sin(PI / 4.0)]);
    let lower = edge_through(&b, [ring(0.0), 0.0, 0.0]);
    let out = natural(&b, upper, 1.0);
    let w1 = PI / 4.0 + 0.5;
    assert!(
        rel(total_area(&out), area(0.0, w1)) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert!((vbox(&out)[5] - r * fmath::sin(w1)).abs() < 1e-9);
    assert_eq!(class(&out), Class::Sheet);
    let out = natural(&b, lower, 0.6);
    assert!(
        rel(total_area(&out), area(-0.3, PI / 4.0)) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert!((vbox(&out)[2] - r * fmath::sin(-0.3)).abs() < 1e-9);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let both = run(&b, &[upper, lower], 0.6, Continuation::Natural)
        .unwrap()
        .body;
    assert!(rel(total_area(&both), area(-0.3, PI / 4.0 + 0.3)) < 1e-12);
    let err = run(&b, &[upper], 12.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// The quarter torus above, its meridian at angle 0 grown by 1 (solidcore#33017): every point
/// of the new edge 1 from it across the torus. The strip added is swept by geodesics square to
/// the meridian, itself one: with the curvature `K` between 0 and `1 / (r (R + r))` it is
/// shorter than the flat `1·r·π/4` by at most `K / 6` of it. Every point's chord to the
/// meridian's plane, its distance from the axis's half-plane, is at most 1. Grown 100: refused.
#[test]
fn a_torus_s_meridian_moves_the_distance_all_along() {
    let (big, r) = (10.0, 2.0);
    let torus = Surface::Torus(Torus::new(plain(), mm(big), mm(r), Sense::Forward).unwrap());
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, PI / 4.0]);
    let ring = |w: f64| big + r * fmath::cos(w);
    let meridian = edge_through(&b, [ring(0.3), 0.0, r * fmath::sin(0.3)]);
    let out = natural(&b, meridian, 1.0);
    let w1 = PI / 4.0;
    let flat = r * w1;
    let added = total_area(&out) - PI / 2.0 * r * (big * w1 + r * fmath::sin(w1));
    let k = 1.0 / (r * (big + r));
    assert!(
        added < flat && added > flat * (1.0 - k / 6.0),
        "{added} of {flat}"
    );
    assert_eq!(class(&out), Class::Sheet);
    // 1 across the torus, its paths bending by at most 1 / 2
    for p in far_edge(&out, |p| p.y < -0.5, 20) {
        assert!(-p.y <= 1.0 && -p.y > 0.98, "{p:?}");
    }
    assert!(run(&b, &[meridian], 100.0, Continuation::Natural).is_err());
    let err = at_middle(&b, meridian, 100.0).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// The J: a square with a cut-out whose lower arm turns up to a tip `(2, 5)-(0, 5)`. The tip
/// moved up 2 adds `2·2` to the area `100 - 42`; moved up 4 its sides run into the upper arm
/// (`y = 8`): the loop crosses itself and is refused.
#[test]
fn a_tip_grown_into_its_own_face_is_refused() {
    let b = plate(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 8.0],
            [8.0, 8.0],
            [8.0, 2.0],
            [2.0, 2.0],
            [2.0, 5.0],
            [0.0, 5.0],
        ]),
        vec![],
    );
    assert!(rel(total_area(&b), 58.0) < 1e-12);
    let tip = edge_through(&b, [1.0, 5.0, 0.0]);
    let out = natural(&b, tip, 2.0);
    assert!(rel(total_area(&out), 62.0) < 1e-12);
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    let r = refusal(e.clone());
    assert!(matches!(r, ExtendRefusal::Crosses(_)), "{e:?}");
}

/// The J of the test above in the uv of the cylinder of radius 10: the tip (an arc of angle
/// `θ`) moved up 2 adds `2·10·θ`; moved up 4 it crosses the upper arm, and the face's uv
/// loop is refused as the plane's is.
#[test]
fn a_tip_grown_into_its_own_cylinder_face_is_refused() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let j = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [0.0, 8.0],
        [8.0, 8.0],
        [8.0, 2.0],
        [2.0, 2.0],
        [2.0, 5.0],
        [0.0, 5.0],
    ]);
    let region = Region::new(j, vec![], doc().resolution()).unwrap();
    let b = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let tip = edge_through(&b, [r * fmath::cos(0.1), r * fmath::sin(0.1), 5.0]);
    let out = natural(&b, tip, 2.0);
    let EdgeShape::Curve { interval, .. } = &b.edge(tip).unwrap().geometry().shape else {
        panic!("collapsed tip");
    };
    let grown = total_area(&b) + 2.0 * r * (interval.max() - interval.min());
    assert!(rel(total_area(&out), grown) < 1e-12, "{}", total_area(&out));
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    assert_eq!(
        refusal(e),
        ExtendRefusal::Crosses(b.faces().next().unwrap().id())
    );
}

fn cubic(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> Segment {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    Segment::cubic(p(a), p(b), p(c), p(d))
}

/// How far `p` lies from edge `e`'s curve of `b`.
fn off(b: &Brep, e: EdgeId, p: Point3) -> f64 {
    let EdgeShape::Curve { curve, .. } = &b.edge(e).unwrap().geometry().shape else {
        panic!("no curve");
    };
    curve
        .invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

/// Points along each edge of `b` that is none of `old`'s, at its interval's quarters.
fn new_points(b: &Brep, old: &Brep) -> Vec<Point3> {
    let mut out = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            continue;
        };
        let mid = curve.point(interval.mid());
        if old.edges().any(|o| {
            let EdgeShape::Curve {
                curve: c,
                interval: i,
            } = &o.geometry().shape
            else {
                return false;
            };
            c.invert_within(mid, None, &mut Budget::unlimited(), &Stop::new())
                .is_ok_and(|f| {
                    let f = f.foot();
                    f.distance < 1e-9 && f.at >= i.min() - 1e-9 && f.at <= i.max() + 1e-9
                })
        }) {
            continue;
        }
        for k in 1..4 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
            out.push(curve.point(t));
        }
    }
    out
}

/// The 9-wide plate whose bottom is the cubic bowing down to `y = -1.5`, its bottom moved
/// down 2 (the pin's spline route: the edge to its offset in the plane, the vertical sides
/// lengthened to meet it): the new corners and the new bottom lie 2 from the old cubic, and
/// the plate is one face of four edges.
#[test]
fn a_cubic_edge_moves_to_its_offset() {
    let b = plate(
        vec![
            cubic([0.0, 0.0], [3.0, -2.0], [6.0, -2.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [4.5, -1.5, 0.0]);
    let out = natural(&b, bottom, 2.0);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let tol = doc().resolution().xsect().mm();
    let moved = new_points(&out, &b);
    assert!(moved.len() >= 3, "{moved:?}");
    for p in moved {
        let d = off(&b, bottom, p);
        assert!((d - 2.0).abs() <= 0.1 * tol, "{p:?}: {d}");
    }
    for v in out.vertices() {
        let p = v.point();
        if p.y < -1e-9 {
            assert!((off(&b, bottom, p) - 2.0).abs() <= 0.1 * tol, "{p:?}");
            assert!(p.x.abs() < 1e-9 || (p.x - 9.0).abs() < 1e-9, "{p:?}");
        }
    }
    assert!(total_area(&out) > total_area(&b) + 2.0 * 9.0);
}

/// A cubic whose control points lie on its chord is that line: it moves as the line does,
/// and the plate grows by exactly `9·5`.
#[test]
fn a_straight_cubic_moves_as_its_line() {
    let b = plate(
        vec![
            cubic([0.0, 0.0], [3.0, 0.0], [6.0, 0.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [4.5, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 9.0, 8.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert!(rel(total_area(&out), 72.0 + 45.0) < 1e-12);
    assert_eq!(counts(&out), (1, 4, 4));
    // A straight cubic side is lengthened as its line too.
    let b2 = plate(
        vec![
            line([0.0, 0.0], [9.0, 0.0]),
            cubic([9.0, 0.0], [9.0, 2.0], [9.0, 6.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b2, [4.5, 0.0, 0.0]);
    let out = natural(&b2, bottom, 5.0);
    assert!(rel(total_area(&out), 72.0 + 45.0) < 1e-12);
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [9.0, -2.5, 0.0]);
}

/// The cubic quarter round from `(10, 0)` to `(0, 10)`: its bottom moved down 5 keeps the
/// cubic and adds a straight edge along its tangent at `(10, 0)` down to `(10, -5)`, and the
/// face's loops, the cubic among them, are checked: the area grows by `10·5`.
#[test]
fn a_cubic_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            cubic([10.0, 0.0], [10.0, 5.0], [5.0, 10.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), total_area(&b) + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// The upper half of the ellipse of semi-axes 5 and 3 over its diameter: the arc moved out 1
/// meets the diameter, lengthened, at `(±6, 0)` (the arc stands square to it there), and the
/// area grows by Steiner's `L·1 + π/2` (`L` the half perimeter, the arc turning half a turn).
#[test]
fn an_ellipse_arc_moves_to_its_offset() {
    let b = plate(
        vec![
            Segment::ellipse(
                Point2::new(0.0, 0.0),
                scx_num::vector2d::Vec2::new(5.0, 0.0),
                0.6,
                [Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0)],
                Sense::Forward,
            ),
            line([-5.0, 0.0], [5.0, 0.0]),
        ],
        vec![],
    );
    let arc = edge_through(&b, [0.0, 3.0, 0.0]);
    let out = natural(&b, arc, 1.0);
    assert_eq!(counts(&out), (1, 2, 2));
    assert!(
        near_box(vbox(&out), [-6.0, 0.0, 0.0, 6.0, 0.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    // The half perimeter, by the midpoint rule on `|(−5 sin t, 3 cos t)|` over `[0, π]`.
    let n = 200_000;
    let h = PI / f64::from(n);
    let half: f64 = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * h;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            (25.0 * s * s + 9.0 * c * c).sqrt() * h
        })
        .sum();
    let want = 7.5 * PI + half + PI / 2.0;
    assert!(
        rel(total_area(&out), want) < 1e-7,
        "{} {want}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
}

/// The sheet of the parabola `y = x^2`, `x` in `[0, 1]` along u, extruded along z over
/// `[0, 1]` in v (the pin's `parabola` surface), as one NURBS face.
fn parabola_sheet() -> Brep {
    parabola_sheet_to(1.0)
}

/// After the pin's `extend_sheet` on one B-spline face (`one_face`, Natural): the parabola
/// sheet grown 0.75 past its `x = 1` side stays one face of four edges on the parabola, and its
/// new side lies where the arc from `x = 1` is 0.75 (closed form); past its `z = 1` side, along
/// its straight rulings, it grows by exactly 0.75.
#[test]
fn a_nurbs_sheet_grows_on_its_own_surface_by_the_length_across() {
    let b = parabola_sheet();
    let side = edge_through(&b, [1.0, 1.0, 0.5]);
    let out = natural(&b, side, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    for v in out.vertices() {
        let p = v.point();
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    let top = edge_through(&b, [0.5, 0.25, 1.0]);
    let out = natural(&b, top, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 1.0, 1.0, 1.75]),
        "{:?}",
        vbox(&out)
    );
}

/// A Tangent or Curvature continuation of a B-spline face is the pin's mirror construction:
/// the sheet grows past the side as it does naturally, one face of four edges.
#[test]
fn a_nurbs_sheet_grows_tangent_or_curvature_continuous() {
    let b = parabola_sheet();
    let side = edge_through(&b, [1.0, 1.0, 0.5]);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[side], 0.75, how)
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
    }
}

/// The pin takes an edge within ten tolerances of its box side as on it (`grown_side`): an
/// edge about five tolerances inside the parabola sheet's `x = 1` side grows the sheet as the
/// side does, the arc from `x = 1` to the new side 0.75. The band is decided by an enclosed
/// bound on the surface's speed across the strip, not by samples. Twenty tolerances in, the
/// face is trimmed within its surface (its box's `x = 1` side is on no edge of it) and grows
/// its trim instead (the pin's ops `one_face` over `trimmed_within`, row PF5269): the edge
/// moved 0.75 across the surface to where the arc from it is 0.75, the surface continued past
/// the side it crosses, and the top and bottom arcs kept, each carried on by its geodesic
/// (the parabola's own continuation) as an edge of its own: one face of six edges.
#[test]
fn a_nurbs_sheet_edge_near_its_box_side_grows_as_the_side() {
    let tol = doc().resolution().xsect().mm();
    // `|S_u|` is `√5` at `x = 1`: five tolerances in space.
    let u1 = 1.0 - 5.0 * tol / 5f64.sqrt();
    let b = parabola_sheet_to(u1);
    let side = edge_through(&b, [u1, u1 * u1, 0.5]);
    let out = natural(&b, side, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    // Twenty tolerances in is past the band: not a side, the trim grows.
    let far = parabola_sheet_to(1.0 - 20.0 * tol / 5f64.sqrt());
    let u = 1.0 - 20.0 * tol / 5f64.sqrt();
    let side = edge_through(&far, [u, u * u, 0.5]);
    let out = natural(&far, side, 0.75);
    assert_eq!(counts(&out), (1, 6, 6));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(u) - 0.75).abs() < 1e-6,
        "{end}"
    );
    let bb = vbox(&out);
    assert!(bb[2].abs() < 1e-9 && (bb[5] - 1.0).abs() < 1e-9, "{bb:?}");
}

/// The pin's legs arch (`brep_side_extend::legs_arch`), its top a polynomial cubic: at
/// `z = 0` and `z = 10` the leg from (5, -5) up to (5, 0), the cubic over to (-5, 0), the leg
/// down to (-5, -5), lofted: two plane legs and a NURBS top.
fn nurbs_legs_arch() -> Brep {
    use scx_make::PatchSide;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let line = |a: [f64; 3], b: [f64; 3]| {
        let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
        let c = scx_curve::Line::new(a, b - a).unwrap();
        PatchSide::new(scx_curve::Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
    };
    let section = |z: f64| {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let top = NurbsCurve::new(
            knots,
            vec![
                [5.0, 0.0, z],
                [5.0, 20.0 / 3.0, z],
                [-5.0, 20.0 / 3.0, z],
                [-5.0, 0.0, z],
            ],
            None,
        )
        .unwrap();
        vec![
            line([5.0, -5.0, z], [5.0, 0.0, z]),
            PatchSide::new(
                scx_curve::Curve::Nurbs(top.into()),
                Extent1d::new(0.0, 1.0).unwrap(),
            ),
            line([-5.0, 0.0, z], [-5.0, -5.0, z]),
        ]
    };
    with_cx(|cx| {
        scx_make::loft::loft_sheet(
            &[section(0.0), section(10.0)],
            1,
            [scx_make::loft::Leave::default(); 2],
            cx,
        )
    })
    .unwrap()
    .body
}

fn planes(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// Ported from the pin (`the_whole_top_rises_from_the_arc_or_a_leg`): the arch extended 5 at
/// its top, picked on the curved top's edge or on a leg's, rises whole to `z = 15`; the legs
/// stay planes, each seam one edge, the bottom where it was.
#[test]
fn the_whole_top_of_a_legs_arch_rises_from_the_top_or_a_leg() {
    let b = nurbs_legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    assert_eq!(planes(&b), 2);
    for through in [[0.0, 5.0, 10.0], [5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = run(&b, &[e], 5.0, Continuation::Natural)
            .unwrap_or_else(|err| panic!("{through:?}: {err}"))
            .body;
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        assert_eq!(planes(&out), 2, "{through:?}");
        assert_eq!(class(&out), Class::Sheet, "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        for p in [
            [5.0, 0.0, 12.5],
            [-5.0, 0.0, 12.5],
            [5.0, -2.5, 15.0],
            [0.0, 5.0, 15.0],
            [-5.0, -2.5, 15.0],
            [5.0, -2.5, 0.0],
        ] {
            edge_through(&out, p);
        }
    }
}

/// Ported from the pin (`a_legs_outer_edge_is_refused`): a leg's outer edge does not run on
/// into the curved top.
#[test]
fn a_legs_outer_edge_is_unsupported() {
    let b = nurbs_legs_arch();
    let e = edge_through(&b, [5.0, -5.0, 5.0]);
    let err = run(&b, &[e], 5.0, Continuation::Natural).unwrap_err();
    assert!(
        matches!(err, LocalError::Unsupported(LocalCause::Extend(_))),
        "{err:?}"
    );
}

/// A side for [`loft`]: the line from `a` to `b`.
fn side_line(a: [f64; 3], b: [f64; 3]) -> scx_make::PatchSide {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    let c = scx_curve::Line::new(a, b - a).unwrap();
    scx_make::PatchSide::new(scx_curve::Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

/// A side for [`loft`]: the quarter circle at height `z` from `p0` to `p2` about the corner
/// `p1`, one rational quadratic span (weights 1, 1/√2, 1).
fn side_quarter(p0: [f64; 2], p1: [f64; 2], p2: [f64; 2], z: f64) -> scx_make::PatchSide {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        knots,
        vec![[p0[0], p0[1], z], [p1[0], p1[1], z], [p2[0], p2[1], z]],
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    scx_make::PatchSide::new(
        scx_curve::Curve::Nurbs(c.into()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The skin through `sections`, degree 1.
fn loft(sections: &[Vec<scx_make::PatchSide>]) -> Brep {
    with_cx(|cx| scx_make::loft::loft_sheet(sections, 1, [scx_make::loft::Leave::default(); 2], cx))
        .unwrap()
        .body
}

/// The pin's compound arch (`extend_split_sheet.rs`), 10 high: the quarter circle of radius 5
/// about the origin from (5, 0) to (0, 5) running on, tangent, into the quarter circle of
/// radius 3 about (0, 2) to (-3, 2). The skin splits the wall at the join: two NURBS faces,
/// the pieces of one surface.
fn compound_arch() -> Brep {
    let section = |z: f64| {
        vec![
            side_quarter([5.0, 0.0], [5.0, 5.0], [0.0, 5.0], z),
            side_quarter([0.0, 5.0], [-3.0, 5.0], [-3.0, 2.0], z),
        ]
    };
    loft(&[section(0.0), section(10.0)])
}

/// A vertex of `b` within `tol` of `p`.
fn near_vertex(b: &Brep, [x, y, z]: [f64; 3], tol: f64) -> bool {
    let p = Point3::new(x, y, z);
    b.vertices().any(|v| v.point().distance(p) < tol)
}

fn has_vertex(b: &Brep, p: [f64; 3]) -> bool {
    b.vertices().any(|v| {
        let q = v.point();
        (q.x - p[0]).abs() < 1e-6 && (q.y - p[1]).abs() < 1e-6 && (q.z - p[2]).abs() < 1e-6
    })
}

/// Ported from the pin (`the_arch_top_grows_whole_from_either_face`,
/// `pieces_of_one_surface_are_extended_as_that_surface`; ops `pieces_extended`): the arch's
/// top extended 5 from either face grows the whole top to z = 15, the faces stay two, split
/// where they were, and the seam stays one edge, grown with the top. The wall is
/// `(5π/2 + 3π/2)` long, so its area goes from `40π` to `60π`. The input is unchanged.
#[test]
fn the_pieces_of_one_surface_grow_as_that_surface_from_either_face() {
    use core::f64::consts::FRAC_1_SQRT_2 as W;
    let b = compound_arch();
    assert_eq!(counts(&b), (2, 7, 6));
    let before = b.content_hash();
    for through in [[5.0 * W, 5.0 * W, 10.0], [-3.0 * W, 2.0 + 3.0 * W, 10.0]] {
        let e = edge_through(&b, through);
        for how in [
            Continuation::Natural,
            Continuation::Tangent,
            Continuation::Curvature,
        ] {
            let out = run(&b, &[e], 5.0, how)
                .unwrap_or_else(|err| panic!("{through:?} {how:?}: {err}"))
                .body;
            assert_eq!(counts(&out), (2, 7, 6), "{through:?} {how:?}");
            assert_eq!(class(&out), Class::Sheet, "{through:?} {how:?}");
            assert!(
                rel(total_area(&out), 60.0 * PI) < 1e-9,
                "{through:?} {how:?}: {}",
                total_area(&out)
            );
            for p in [[5.0, 0.0], [0.0, 5.0], [-3.0, 2.0]] {
                assert!(has_vertex(&out, [p[0], p[1], 15.0]), "{p:?} {how:?}");
                assert!(has_vertex(&out, [p[0], p[1], 0.0]), "{p:?} {how:?}");
                assert!(!has_vertex(&out, [p[0], p[1], 10.0]), "{p:?} {how:?}");
            }
            edge_through(&out, [0.0, 5.0, 12.5]);
            edge_through(&out, [5.0 * W, 5.0 * W, 15.0]);
            edge_through(&out, [-3.0 * W, 2.0 + 3.0 * W, 15.0]);
        }
    }
    assert_eq!(b.content_hash(), before);
}

/// The pin's `pieces_extended` grows a side of the whole box only: an end edge of the arch
/// (its side at u = 0, which no piece but the first is on) grows that end along the circle,
/// the length across met at the first face; the second face is left as it was.
#[test]
fn an_end_of_the_pieces_grows_its_own_piece() {
    let b = compound_arch();
    let e = edge_through(&b, [5.0, 0.0, 5.0]);
    let out = natural(&b, e, 1.0);
    assert_eq!(counts(&out), (2, 7, 6));
    assert_eq!(class(&out), Class::Sheet);
    // The radius-5 quarter runs on along its circle by 1: 10 more of area.
    assert!(
        rel(total_area(&out), 40.0 * PI + 10.0) < 1e-7,
        "{}",
        total_area(&out)
    );
}

/// NURBS faces that are not the pieces of one surface (a biquadratic patch stitched beside a
/// bilinear one, each on its own `[0, 1]²`) grow face by face (PF3217, SolidCraft's
/// `continued`): the bump's free side at x = 0, its two sides beside it boundary edges, grows
/// alone, its surface continued until the length across the side's middle is 5, the flat
/// patch kept as it was: the same counts, more area, the sheet reaching past x = 0 but no
/// farther than 5 (a length of 5 along the middle's iso spans at most 5 across), and its far
/// side still at x = 20.
#[test]
fn nurbs_faces_that_are_not_one_surfaces_pieces_grow_face_by_face() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let patch = |d: usize, pts: Vec<[f64; 3]>| {
        let n = d + 1;
        let k = || {
            let mut v = vec![0.0; n];
            v.extend(vec![1.0; n]);
            KnotVector::new(d, v).unwrap()
        };
        let s = NurbsSurface::new(k(), k(), Net::new(n, n, pts).unwrap(), None).unwrap();
        scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let mut bump = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { 2.0 } else { 0.0 };
            bump.push([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    let a = patch(2, bump);
    let b = patch(
        1,
        vec![
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [20.0, 0.0, 0.0],
            [20.0, 10.0, 0.0],
        ],
    );
    let body = with_cx(|cx| scx_stitch::stitch(&[&a, &b], scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body;
    assert_eq!(body.faces().count(), 2);
    let e = edge_through(&body, [0.0, 5.0, 0.0]);
    refused_in_sheet(&body, &[e], 5.0);
    let out = at_middle(&body, e, 5.0).unwrap().body;
    assert_eq!(counts(&out), counts(&body));
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
    assert!(total_area(&out) > total_area(&body) + 1.0);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for v in out.vertices() {
        lo = lo.min(v.point().x);
        hi = hi.max(v.point().x);
    }
    assert!((-5.0 - 1e-9..0.0).contains(&lo), "{lo}");
    assert!((hi - 20.0).abs() < 1e-12, "{hi}");
}

/// A bilinear NURBS patch through four net points (row-major `[u0v0, u0v1, u1v0, u1v1]`), a
/// one-face sheet.
fn bilinear_patch(pts: Vec<[f64; 3]>) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Two bilinear patches stitched along their shared side, a two-face sheet.
fn stitched(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_stitch::stitch(&[a, b], scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body
}

/// The trapezoid in y = 0 (its top from x = 3 to x = 10 at z = 10, its seam side x = 10).
fn trapezoid() -> Brep {
    bilinear_patch(vec![
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 10.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
    ])
}

/// Face by face (PF3217), the trapezoid beside a wall standing at x = 10 (a crease along the
/// seam), both tops picked: the faces stop at 4.945 and 5 on the seam, so the grown faces do
/// not meet again and the extension is refused as `Parts`, naming the seam.
#[test]
fn faces_grown_across_a_crease_that_stop_apart_on_the_seam_are_refused_as_parts() {
    let a = trapezoid();
    let b = bilinear_patch(vec![
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 0.0],
        [10.0, 10.0, 10.0],
    ]);
    let s = stitched(&a, &b);
    assert_eq!(s.faces().count(), 2);
    let seam = edge_through(&s, [10.0, 0.0, 5.0]);
    let ea = edge_through(&s, [6.5, 0.0, 10.0]);
    let eb = edge_through(&s, [10.0, 5.0, 10.0]);
    refused_in_sheet(&s, &[ea, eb], 5.0);
    let r = all_at_middle(&s, &[ea, eb], 5.0);
    assert_eq!(refusal(r.unwrap_err()), ExtendRefusal::Parts(seam));
}

/// Face by face (PF3217), a trapezoid beside a coplanar rectangle (one plane, a tangent
/// seam), the trapezoid's top picked alone: its seam side stops at 4.945 where the
/// rectangle's stops at 5, so the faces part along the seam: `Parts` naming it.
#[test]
fn coplanar_faces_grown_face_by_face_that_stop_apart_on_the_seam_are_refused_as_parts() {
    let a = trapezoid();
    let b = bilinear_patch(vec![
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [20.0, 0.0, 0.0],
        [20.0, 0.0, 10.0],
    ]);
    let s = stitched(&a, &b);
    assert_eq!(s.faces().count(), 2);
    let seam = edge_through(&s, [10.0, 0.0, 5.0]);
    let ea = edge_through(&s, [6.5, 0.0, 10.0]);
    refused_in_sheet(&s, &[ea], 5.0);
    let r = all_at_middle(&s, &[ea], 5.0);
    assert_eq!(refusal(r.unwrap_err()), ExtendRefusal::Parts(seam));
}

/// The same faces as equal rectangles beside each other, one top picked: both stop at 15 on
/// the seam, the faces meet again and the sheet builds with the same counts, 200 plus the
/// 10 x 5 grown on each: area 300, `Full` clean.
#[test]
fn equal_rectangles_grown_face_by_face_meet_on_the_seam() {
    let a = bilinear_patch(vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
    ]);
    let b = bilinear_patch(vec![
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [20.0, 0.0, 0.0],
        [20.0, 0.0, 10.0],
    ]);
    let s = stitched(&a, &b);
    let ea = edge_through(&s, [5.0, 0.0, 10.0]);
    let out = natural(&s, ea, 5.0);
    assert_eq!(counts(&out), counts(&s));
    assert!(
        (total_area(&out) - 300.0).abs() < 1e-6,
        "{}",
        total_area(&out)
    );
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
}

/// The pin's flat arch (`coplanar_faces_are_extended_as_one_plane_face`, ops
/// `merged_extended`): the line from (10, 0) to (0, 0) skinned to the half circle about
/// (5, 5) of radius 5, two plane faces of one plane with their seam at x = 5. Its bottom,
/// picked on either half, moves 5 out with the straight sides carried along, 10 by 5 more of
/// area. The pin merges the two faces into one first; here each keeps its face and the seam
/// runs on to the new bottom (the pin's result has one face of four edges).
#[test]
fn coplanar_plane_faces_grow_together_on_either_half() {
    let half = {
        let fr = scx_num::frame::Frame::new(
            Point3::new(5.0, 5.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = scx_curve::Circle::new(fr, mm(5.0), Sense::Forward).unwrap();
        scx_make::PatchSide::new(scx_curve::Curve::Circle(c), Extent1d::new(0.0, PI).unwrap())
    };
    let b = loft(&[
        vec![side_line([10.0, 0.0, 0.0], [0.0, 0.0, 0.0])],
        vec![half],
    ]);
    assert_eq!(counts(&b), (2, 7, 6));
    for through in [[2.5, 0.0, 0.0], [7.5, 0.0, 0.0]] {
        let e = edge_through(&b, through);
        let out = natural(&b, e, 5.0);
        assert_eq!(counts(&out), (2, 7, 6), "{through:?}");
        assert_eq!(class(&out), Class::Sheet, "{through:?}");
        for p in [[0.0, -5.0, 0.0], [10.0, -5.0, 0.0], [5.0, -5.0, 0.0]] {
            assert!(has_vertex(&out, p), "{through:?}: {p:?}");
        }
        assert!(!has_vertex(&out, [0.0, 0.0, 0.0]), "{through:?}");
        let grown = total_area(&out) - total_area(&b);
        assert!((grown - 50.0).abs() < 1e-9, "{through:?}: grew {grown}");
    }
}

/// The pin refuses two plane walls at a right angle (a skin of an L) as plane faces that do
/// not merge into one (`a_sheet_no_route_fits_is_refused_with_its_reason`). Here their top
/// rises whole when both walls' top edges are picked, the seam running on: `5·5` more on each
/// wall. One top edge alone would run its wall up past the other's along the crease:
/// refused, naming the other top edge (SolidCraft's `grown`, PF5287).
#[test]
fn an_l_of_walls_rises_whole_from_both_tops() {
    let b = loft(&[
        vec![
            side_line([0.0, 0.0, 0.0], [5.0, 0.0, 0.0]),
            side_line([5.0, 0.0, 0.0], [5.0, 5.0, 0.0]),
        ],
        vec![
            side_line([0.0, 0.0, 10.0], [5.0, 0.0, 10.0]),
            side_line([5.0, 0.0, 10.0], [5.0, 5.0, 10.0]),
        ],
    ]);
    assert_eq!(b.faces().count(), 2);
    let tops = [
        edge_through(&b, [2.5, 0.0, 10.0]),
        edge_through(&b, [5.0, 2.5, 10.0]),
    ];
    let out = run(&b, &tops, 5.0, Continuation::Natural).unwrap().body;
    assert_eq!(counts(&out), (2, 7, 6));
    assert!((total_area(&out) - 150.0).abs() < 1e-9);
    assert!(near_box(vbox(&out), [0.0, 0.0, 0.0, 5.0, 5.0, 15.0]));
    for (pick, across) in [(tops[0], tops[1]), (tops[1], tops[0])] {
        let err = run(&b, &[pick], 5.0, Continuation::Natural).unwrap_err();
        assert!(
            matches!(
                err,
                LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::PickAcross(e))) if e == across
            ),
            "{err:?}"
        );
    }
}

/// PF1794 (SolidCraft's `a_bspline_extended_naturally`): the sheet `z = x^2 / 20` over
/// `0 <= x, y <= 10` as SolidCraft writes it, cubic in `u in [0, 1]` and linear in
/// `v in [0, 10]`, its sides `x = 0` and `x = 10` straight lines on `t in [0, 1]` (so at
/// another pace than the rows they lie on). Grown past `x = 10` by 2 and 5, Natural, Tangent
/// or Curvature, it stays one face of four edges. Naturally the new side lies where the arc
/// from `x = 10` is the length asked, every vertex on the parabola, and the area is 10 times
/// the arc from `x = 0` (closed form).
#[test]
fn a_bspline_sheet_with_straight_sides_grows_past_its_side() {
    let b = scx_record::read_text(
        include_str!("data/pf1794-parabola-sheet.txt"),
        &doc(),
        scx_record::Limits::default(),
    )
    .unwrap();
    // The arc of `z = x^2 / 20` from `x = 0`: `10 (w sqrt(1 + w^2) + asinh w) / 2`, `w = x / 10`.
    let arc = |x: f64| {
        let w = x / 10.0;
        5.0 * (w * (1.0 + w * w).sqrt() + fmath::ln(w + (1.0 + w * w).sqrt()))
    };
    let side = edge_through(&b, [10.0, 5.0, 5.0]);
    for d in [2.0, 5.0] {
        let out = natural(&b, side, d);
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let end = vbox(&out)[3];
        assert!((arc(end) - arc(10.0) - d).abs() < 1e-7, "{d}: {end}");
        for v in out.vertices() {
            let p = v.point();
            assert!((p.z - p.x * p.x / 20.0).abs() < 1e-9, "{p:?}");
        }
        assert!(
            rel(total_area(&out), 10.0 * arc(end)) < 1e-7,
            "{d}: {}",
            total_area(&out)
        );
        for how in [Continuation::Tangent, Continuation::Curvature] {
            let out = run(&b, &[side], d, how)
                .unwrap_or_else(|err| panic!("{how:?} {d}: {err}"))
                .body;
            assert_eq!(counts(&out), (1, 4, 4));
            assert_eq!(class(&out), Class::Sheet);
        }
    }
}

/// PF1883 (the pin's ops `one_face` -> `surface_grown` over its B-spline form): a quarter
/// of the cylinder of radius 5, height 10, as a quarter circle extruded. Its top grown 3
/// Naturally rises to 13: area `(5 pi / 2) 13`; its straight side grown 2 Naturally runs
/// on round the circle (a rational quadratic's span continued is its circle): area
/// `(5 pi / 2 + 2) 10`, the new ruling at angle `2 / 5` past the quarter. Truth: closed form.
#[test]
fn a_one_face_extrusion_grows_by_its_exact_form() {
    let r = 5.0;
    let fr = plain();
    let c = scx_curve::Circle::new(fr, mm(r), Sense::Forward).unwrap();
    let e = scx_surface::Extrusion::new(
        &scx_curve::Curve::Circle(c),
        Extent1d::new(0.0, PI / 2.0).unwrap(),
        Vec3::new(0.0, 0.0, 10.0),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    let s: Surface = scx_surface::Procedural::new(e).unwrap().into();
    let b = procedural_sheet(&s, procedural_box(&s));
    let quarter = PI / 2.0 * r;
    assert!(rel(total_area(&b), quarter * 10.0) < 1e-12);
    let top = edge_through(
        &b,
        [
            r * core::f64::consts::FRAC_1_SQRT_2,
            r * core::f64::consts::FRAC_1_SQRT_2,
            10.0,
        ],
    );
    let out = natural(&b, top, 3.0);
    assert!(
        rel(total_area(&out), quarter * 13.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let side = edge_through(&b, [0.0, r, 5.0]);
    let out = natural(&b, side, 2.0);
    assert!(
        rel(total_area(&out), (quarter + 2.0) * 10.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    let a = PI / 2.0 + 2.0 / r;
    edge_through(&out, [r * fmath::cos(a), r * fmath::sin(a), 5.0]);
    assert_eq!(class(&out), Class::Sheet);
}

/// PF1883: a quarter turn of the line `x = 5` (`z` 0 to 10) about the `z` axis, as a
/// revolution: the same quarter cylinder. Its top grown 3 Naturally: area `(5 pi / 2) 13`;
/// its side round the axis grown 2: `(5 pi / 2 + 2) 10`. Truth: closed form.
#[test]
fn a_one_face_revolution_grows_by_its_exact_form() {
    let r = 5.0;
    let line = scx_curve::Line::new(Point3::new(r, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let rev = scx_surface::Revolution::new(
        &scx_curve::Curve::Line(line),
        Extent1d::new(0.0, 10.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let s: Surface = scx_surface::Procedural::new(rev).unwrap().into();
    let b = procedural_sheet(&s, procedural_box(&s));
    let quarter = PI / 2.0 * r;
    assert!(
        rel(total_area(&b), quarter * 10.0) < 1e-12,
        "{}",
        total_area(&b)
    );
    let top = edge_through(
        &b,
        [
            r * core::f64::consts::FRAC_1_SQRT_2,
            r * core::f64::consts::FRAC_1_SQRT_2,
            10.0,
        ],
    );
    let out = natural(&b, top, 3.0);
    assert!(
        rel(total_area(&out), quarter * 13.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
    let side = edge_through(&b, [0.0, r, 5.0]);
    let out = natural(&b, side, 2.0);
    assert!(
        rel(total_area(&out), (quarter + 2.0) * 10.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
}

/// A flat 10 x 8 patch as a NURBS, offset by 2: a sheet of one procedural face.
fn one_face_offset() -> Brep {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 8.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 8.0, 0.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let base = Surface::Nurbs(std::sync::Arc::new(net));
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::new(50_000_000);
    let o = scx_surface::Offset::new(base, mm(2.0), bx, 1e-9, &mut budget, &Stop::new()).unwrap();
    let s: Surface = scx_surface::Procedural::new(o).unwrap().into();
    procedural_sheet(&s, bx)
}

/// PF1883 (the pin's `offset_extended`): the plane `z = 0` over `[0, 10] x [0, 8]` as a
/// bilinear NURBS, offset 2 up: the plane `z = 2`. Its side `y = 8` grown 3 by its base:
/// area `10 x 11`, the new side at `y = 11`, `z = 2`. Truth: closed form.
#[test]
fn a_one_face_offset_grows_by_its_base() {
    let b = one_face_offset();
    assert!(rel(total_area(&b), 80.0) < 1e-12, "{}", total_area(&b));
    let side = edge_through(&b, [5.0, 8.0, 2.0]);
    let grown = run(&b, &[side], 3.0, Continuation::Natural).unwrap();
    assert!(grown.report.warnings.is_empty());
    let out = grown.body;
    assert!(rel(total_area(&out), 110.0) < 1e-9, "{}", total_area(&out));
    edge_through(&out, [5.0, 11.0, 2.0]);
    assert_eq!(class(&out), Class::Sheet);
}

/// The same sheet on every budget up to the first that grows it: each below it says that it ran out, also in
/// the fit of the grown offset, and none tells a defect.
#[test]
fn a_one_face_offset_grown_short_of_budget_says_so() {
    let (b, doc) = (one_face_offset(), doc());
    let side = [edge_through(&b, [5.0, 8.0, 2.0])];
    let run = |limit| {
        let mut short = PlainCx::with_budget(limit);
        let cx = &mut short.cx(&doc);
        extend_sheet(
            &b,
            &side,
            mm(3.0),
            Continuation::Natural,
            Measure::AllAlong,
            cx,
        )
    };
    let enough = (0..1000).find(|&limit| match run(limit) {
        Ok(_) => true,
        Err(e) => {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
            false
        }
    });
    assert!(enough.unwrap() > 20, "{enough:?}");
}

/// The quarter cylinder of radius 10 and height 8 as a rational NURBS, offset 2: a quarter
/// cylinder of radius 12 or 8. Its rows are one row moved square to itself, so one step past
/// its straight side or its round one is one distance all along (row `PF6493`): the straight
/// side grown 3 adds `3 x 8`, the round one a quarter turn's arc times 3, and nothing is said.
#[test]
fn an_offset_quarter_cylinder_grows_the_distance_all_along() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let pts = [[10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 8.0]])
        .collect();
    let net = scx_nurbs_surface::NurbsSurface::new(
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::new(50_000_000);
    let o =
        scx_surface::Offset::new(net.into(), mm(2.0), bx, 1e-9, &mut budget, &Stop::new()).unwrap();
    let s: Surface = scx_surface::Procedural::new(o).unwrap().into();
    let b = procedural_sheet(&s, bx);
    let r = s.point(Point2::new(0.0, 0.0)).x;
    assert!((r - 12.0).abs() < 1e-9 || (r - 8.0).abs() < 1e-9, "{r}");
    let quarter = r * PI / 2.0;
    assert!(rel(total_area(&b), quarter * 8.0) < 1e-9);
    for (at, more) in [
        ([0.0, r, 4.0], 3.0 * 8.0),
        ([r * h, r * h, 8.0], 3.0 * quarter),
    ] {
        let out = run(&b, &[edge_through(&b, at)], 3.0, Continuation::Natural).unwrap();
        assert!(out.report.warnings.is_empty(), "{at:?}");
        let area = total_area(&out.body);
        assert!(rel(area, quarter * 8.0 + more) < 1e-7, "{at:?}: {area}");
        assert_eq!(counts(&out.body), (1, 4, 4), "{at:?}");
    }
}

/// The ruled sheet between the line from (0, 0, 0) to (10, 0, 0) and the one from (0, 8, 0) to
/// (10, 8, 4), offset 2: its rows across the side at y = 8 differ, so that edge is moved the
/// distance all along it across the offset surface, in every continuation (row `PF6493`).
/// Truth: each point of the new edge lies the distance from the old one.
#[test]
fn an_uneven_offset_face_grows_the_distance_all_along() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 8.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 8.0, 4.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::new(50_000_000);
    let o =
        scx_surface::Offset::new(net.into(), mm(2.0), bx, 1e-9, &mut budget, &Stop::new()).unwrap();
    let s: Surface = scx_surface::Procedural::new(o).unwrap().into();
    let b = procedural_sheet(&s, bx);
    let at = s.point(Point2::new(0.5, 1.0));
    let e = edge_through(&b, [at.x, at.y, at.z]);
    let old = along(&b, e, 4000);
    for how in HOWS {
        let what = format!("{how:?}");
        let out = run(&b, &[e], 3.0, how).unwrap_or_else(|err| panic!("{what}: {err:?}"));
        // The moved edge keeps its name. It runs from one geodesic's end to the other's, and the
        // sides, not square to it, are met farther on by a run-on at each end.
        let moved = along(&out.body, e, 40);
        is_the_distance(&moved, &old, 3.0, 1.0 + 1e-6, &what);
        let on: Vec<EdgeId> = (out.body.edges())
            .filter(|x| x.id() != e)
            .filter(|x| (x.ends().iter()).all(|&v| out.body.vertex(v).unwrap().point().y > 9.5))
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(on.len(), 2, "{what}: {on:?}");
        // By the derivatives of the offset sheet at the corner u = 0, its side there meets the old
        // edge a = 9.854 degrees from square, and the sheet's curvature is K = -0.001872: the side
        // of the right triangle on it is atanh(tanh(3 k) / cos a) / k = 3.04544, k = sqrt(-K)
        // (3.04492 were it flat). At u = 1, 1.447 degrees and 3.00096.
        for (from, end, to) in [(moved[0], old[0], 3.04544), (moved[40], old[4000], 3.00096)] {
            let mut run = (on.iter().map(|&x| along(&out.body, x, 40)))
                .find(|run| run[0].distance(from).min(run[40].distance(from)) < 1e-6)
                .unwrap_or_else(|| panic!("{what}: no run-on from {from:?}"));
            if run[0].distance(from) > 1e-6 {
                run.reverse();
            }
            runs_on_past(&run, &old, end, to, &what);
        }
        assert_eq!(class(&out.body), Class::Sheet, "{what}");
    }
}

/// A ball's quarter of radius 4 from the equator to latitude 60 degrees as its exact rational
/// net, row `i`'s weights times `by^i` (the same surface at a projective map of its longitude),
/// kept a net: the face, and its side at longitude 0.
fn exact_dome(by: f64) -> (Brep, EdgeId) {
    let ball = Sphere::new(plain(), mm(4.0), Sense::Forward).unwrap();
    let lo = ball.from_step(Point2::new(0.0, 0.0));
    let hi = ball.from_step(Point2::new(PI / 2.0, PI / 3.0));
    let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    let n = ball.to_nurbs(&bx).unwrap();
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut w = n.weights().unwrap().points().to_vec();
    let mut scale = 1.0;
    for row in w.chunks_mut(cols) {
        for w in row {
            *w *= scale;
        }
        scale *= by;
    }
    let n = scx_nurbs_surface::NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        n.points().clone(),
        Some(scx_nurbs_surface::Net::new(rows, cols, w).unwrap()),
    )
    .unwrap();
    let dom = n.domain();
    let s = Surface::Nurbs(n.into());
    let b = kept_net(|cx| face(&s, &Bound::Box(dom), cx).unwrap().body);
    let (c, h) = (4.0 * fmath::cos(PI / 6.0), 2.0);
    let e = edge_through(&b, [c, 0.0, h]);
    (b, e)
}

/// `f` in a context that leaves a net a net, an exact ball's too.
fn kept_net<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
    let mut set = scx_brep::op::Settings::new();
    set.disable_geometry_promotion = true;
    let (doc, mut scr, stop) = (doc(), scx_brep::op::Scratch::new(), Stop::new());
    f(&mut scx_brep::op::Cx::new(
        &doc,
        &set,
        &mut scr,
        &stop,
        &scx_brep::op::NoTrace,
    ))
}

/// Row `PF6493`: a ball's side grown the distance all along it on the ball's exact net, up to
/// where the edge's geodesics meet: they leave the meridian square to it along great circles
/// that all meet a quarter turn on, `2 pi = 6.2832` away. Truth: the strip gained is
/// `L R sin(d / R)`, `L = 4 pi / 3` the edge's length, on the quarter's `8 pi sin 60`. The net
/// is continued no farther than the geodesics run: three times the distance past every side it
/// has no length for from 3 on.
#[test]
fn an_exact_ball_grows_all_along_to_where_its_geodesics_meet() {
    let (b, e) = exact_dome(1.0);
    let was = 8.0 * PI * fmath::sin(PI / 3.0);
    assert!(rel(total_area(&b), was) < 1e-9);
    for d in [1.0, 3.0, 6.0, 0.9995 * 2.0 * PI] {
        let out = kept_net(|cx| {
            extend_sheet(
                &b,
                &[e],
                mm(d),
                Continuation::Natural,
                Measure::AllAlong,
                cx,
            )
        })
        .unwrap_or_else(|err| panic!("{d}: {err:?}"));
        let (got, want) = (
            total_area(&out.body),
            was + 16.0 * PI / 3.0 * fmath::sin(d / 4.0),
        );
        assert!((got - want).abs() < 1e-5, "{d}: {got} against {want}");
        assert_eq!(class(&out.body), Class::Sheet, "{d}");
    }
    // Past where they meet no edge lies the distance off all along.
    let err = kept_net(|cx| {
        extend_sheet(
            &b,
            &[e],
            mm(6.3),
            Continuation::Natural,
            Measure::AllAlong,
            cx,
        )
    })
    .unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Folds(e));
}

/// Row `PF6493`: the same ball with its longitude's parameter mapped so that the net's infinity
/// lies 43.048 degrees past the side: it grows as the other up to there, and stops there by
/// name, never at the middle's distance instead. The limit is the parametrisation's: the ball's
/// plain net goes on to 6.28.
///
/// Truth. The equator's arc of weights 1, cos 45, 1 has its point at parameter `t` at the angle
/// `2 atan(tan 22.5 (2 t - 1))` from its middle, 45 degrees from the side. Row weights times
/// `0.4^i` put `0.4 t / (1 - 0.6 t)` for `t`, which is `-2 / 3` at `t = -infinity`: 88.048 degrees
/// back from the middle, `l` = 43.048 past the side. A great circle leaving the meridian square
/// at latitude `b` is at longitude `l` after `s = R atan(tan l cos b)`: 3.005316 at the base,
/// 2.720671 at latitude 30 (the middle) and 1.747738 at the top, latitude 60. The edge as a whole
/// goes as far as its first geodesic to run out: the top's.
#[test]
fn a_ball_whose_parameter_runs_out_stops_at_its_own_reach() {
    let (b, e) = exact_dome(0.4);
    let was = 8.0 * PI * fmath::sin(PI / 3.0);
    let grow = |d: f64| {
        kept_net(|cx| {
            extend_sheet(
                &b,
                &[e],
                mm(d),
                Continuation::Natural,
                Measure::AllAlong,
                cx,
            )
        })
    };
    let l = 2.0 * fmath::atan(fmath::tan(PI / 8.0) * (1.0 + 4.0 / 3.0)) - PI / 4.0;
    let limit_at = |lat: f64| 4.0 * fmath::atan(fmath::tan(l) * fmath::cos(lat));
    // Each station's own limit, one geodesic at a time.
    let f = b.faces().next().unwrap();
    let Surface::Nurbs(n) = f.surface() else {
        panic!("the net was not kept")
    };
    for (lat, want) in [
        (0.0, 3.005_316),
        (PI / 6.0, 2.720_671),
        (PI / 3.0, 1.747_738),
    ] {
        assert!((limit_at(lat) - want).abs() < 1e-6, "{lat}");
        let ray = scx_surface::Ray {
            from: Point3::new(4.0 * fmath::cos(lat), 0.0, 4.0 * fmath::sin(lat)),
            along: Vec3::new(0.0, -1.0, 0.0),
            length: mm(4.0),
        };
        let mut budget = Budget::new(50_000_000);
        let held = scx_surface::extend_to_hold(
            f.surface(),
            n.domain(),
            n.domain(),
            &[ray],
            mm(1e-6),
            &mut budget,
            &Stop::new(),
        );
        let Err(scx_surface::HoldError::Ends { ray: 0, reach }) = held else {
            panic!("{lat}: {held:?}")
        };
        assert!(
            (reach.mm() - want).abs() < 1e-4,
            "{lat}: {reach:?} for {want}"
        );
    }
    let limit = limit_at(PI / 3.0);
    for d in [1.0, 1.7, 0.999 * limit, 0.9997 * limit, 0.9999 * limit] {
        let out = grow(d).unwrap_or_else(|err| panic!("{d}: {err:?}"));
        let want = was + 16.0 * PI / 3.0 * fmath::sin(d / 4.0);
        assert!((total_area(&out.body) - want).abs() < 1e-5, "{d}");
    }
    for d in [1.001 * limit, 1.8, 3.0, 6.0] {
        let Err(LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::SurfaceEnds {
            edge,
            reach,
        }))) = grow(d)
        else {
            panic!("{d}: not stopped at its reach")
        };
        assert_eq!(edge, e, "{d}");
        assert!(
            (reach.mm() - limit).abs() < 1e-4,
            "{d}: {reach:?} for {limit}"
        );
    }
}

/// Row `PF6493`: the leaning plane patch `(0, 0) (10, 0) (6, 8) (16, 8)` as a net of degree one,
/// weights 0.3 and 0.5 on the side `u = 1`. Run back past `u = 0`, its bottom line ends where the
/// parameter does, `10 x 0.3 / 0.7 = 4.2857` out, and its top line 10 out. The side `u = 0`
/// moved `d` square to itself meets the bottom line `d / 0.8` out, its own geodesics staying well
/// inside: 3.3 builds (4.125 out) and gains the strip `10 x 3.3`; at 3.6 (4.5 out) the bottom
/// edge runs out of surface before the moved one does, and is the one named.
#[test]
fn a_neighbour_that_runs_out_of_surface_is_named() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [6.0, 8.0, 0.0],
        [10.0, 0.0, 0.0],
        [16.0, 8.0, 0.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 2, vec![1.0, 1.0, 0.3, 0.5]).unwrap()),
    )
    .unwrap();
    let bx = net.domain();
    let s = Surface::Nurbs(net.into());
    let b = kept_net(|cx| face(&s, &Bound::Box(bx), cx).unwrap().body);
    let e = edge_through(&b, [3.0, 4.0, 0.0]);
    let foot = edge_through(&b, [5.0, 0.0, 0.0]);
    let grow = |d: f64| {
        kept_net(|cx| {
            extend_sheet(
                &b,
                &[e],
                mm(d),
                Continuation::Natural,
                Measure::AllAlong,
                cx,
            )
        })
    };
    let out = grow(3.3).unwrap();
    let area = total_area(&out.body);
    assert!(rel(area, 80.0 + 33.0) < 1e-6, "{area}");
    let Err(LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::NeighbourEnds {
        edge,
        neighbour,
    }))) = grow(3.6)
    else {
        panic!("not stopped at the neighbour")
    };
    assert_eq!((edge, neighbour), (e, foot));
}

/// PF1883 / test gap (ledger-surface-4): a one-face blend sheet grows by its definition
/// (`mirror::blend_by_distance`): the round of radius 2 between `z = 0` and `y = 0` over spine
/// run `[0, 4]`, its end `x = 4` grown 1.5 Naturally, is the quarter cylinder over `[0, 5.5]`:
/// area `π · 5.5`. Truth: closed form.
#[test]
fn a_one_face_blend_grows_along_its_spine() {
    let (s, dom) = round_blend(2.0, 4.0);
    let b = procedural_sheet(&s, dom);
    let c = 2.0 - 2.0 * core::f64::consts::FRAC_1_SQRT_2;
    let end = edge_through(&b, [4.0, c, c]);
    let out = natural(&b, end, 1.5);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    assert!(
        rel(total_area(&out), PI * 5.5) < 1e-6,
        "{}",
        total_area(&out)
    );
}

/// The one-face plane sheet of the polygon `pts` in `frame`'s x, y plane.
fn polygon_in(frame: &scx_num::frame::Frame, pts: &[[f64; 2]]) -> Brep {
    let r = Region::new(polygon(pts), vec![], doc().resolution()).unwrap();
    sheet(&[r], frame, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// PF5242 (c), SolidCraft's `two_walls`: wall A on x = 0 (its plane's (u, v) is (0, u, v)) and
/// wall B on y = 0 (its (u, v) is (u, 0, v)), each the outline (0, 0) (20, 0) `top[0]` `top[1]`
/// with `top[1]` on the z axis, stitched along the edge from the origin up the z axis: one
/// sheet of two faces.
fn two_walls(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let fa = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let fb = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wa = polygon_in(&fa, &[[0.0, 0.0], [20.0, 0.0], a[0], a[1]]);
    let wb = polygon_in(&fb, &[[0.0, 0.0], [20.0, 0.0], b[0], b[1]]);
    let out = with_cx(|cx| scx_stitch::stitch(&[&wa, &wb], scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body;
    assert_eq!(out.faces().count(), 2);
    out
}

/// PF6811 (D108) on PF5242 (c), SolidCraft's `extend_both_sloping_tops_of_two_whole_box_flat_walls`
/// (the pin's corner solve, `trim_extend::corner::corner_distances`): wall A's top falls from
/// (0, 0, 8) to (0, 20, 2) (0.3 a unit), B's from (0, 0, 8) to (20, 0, 4) (0.2 a unit). Each top
/// moved 5 across its plane carries the seam (the z axis) up by 5 times the secant of its slope's
/// angle: A to 8 + 5√1.09, B to 8 + 5√1.04. All along, each wall gains its width (20) times its own
/// rise, the seam is shared to B's height and the rest of A's side is a free edge: one edge and one
/// vertex more. At the middle the farther wins, as the pin has it: B moves on too, and the sheet's
/// area goes from 220 to 220 + 40 · 5√1.09. The same in every continuation (a plane's is itself).
#[test]
fn sloping_tops_of_two_walls_end_in_a_step_or_meet_at_the_farther_corner() {
    let (a, z) = (5.0 * 1.09f64.sqrt(), 5.0 * 1.04f64.sqrt());
    let b = two_walls([[20.0, 2.0], [0.0, 8.0]], [[20.0, 4.0], [0.0, 8.0]]);
    assert!((total_area(&b) - 220.0).abs() < 1e-9, "{}", total_area(&b));
    let tops = [
        edge_through(&b, [0.0, 10.0, 5.0]),
        edge_through(&b, [10.0, 0.0, 6.0]),
    ];
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &tops, 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (2, 8, 7), "{how:?}");
        let want = 220.0 + 20.0 * (a + z);
        assert!(rel(total_area(&out), want) < 1e-9, "{how:?}");
        for p in [[0.0, 20.0, 2.0 + a], [20.0, 0.0, 4.0 + z]] {
            assert!(has_vertex(&out, p), "{how:?}: no vertex at {p:?}");
        }
        stepped(&out, [0.0, 0.0, 8.0 + z], [0.0, 0.0, 8.0 + a]);
    }
    let out = all_at_middle(&b, &tops, 5.0).unwrap().body;
    assert_eq!(counts(&out), (2, 7, 6));
    assert!(rel(total_area(&out), 220.0 + 40.0 * a) < 1e-9);
    for p in [
        [0.0, 0.0, 8.0 + a],
        [0.0, 20.0, 2.0 + a],
        [20.0, 0.0, 4.0 + a],
    ] {
        assert!(has_vertex(&out, p), "no vertex at {p:?}");
    }
}

/// PF6811 (D108) on PF5242 (c), SolidCraft's
/// `extend_refuses_a_face_that_must_move_on_with_a_second_pick`: the walls above with B's far end
/// (x = 20, z 0 to 4) picked too. All along no face moves on: B, a trapezoid from x = 0 to 25 whose
/// top runs from 8 + 5√1.04 down 0.2 a unit, is 25 (8 + 5√1.04 − 2.5), A is 100 + 20 · 5√1.09. At
/// the middle B must move on to meet A's corner, and it grows once past both its edges, so its far
/// end would move on with it: refused as the pin's corner solve refuses it (`TWO`), naming B.
#[test]
fn a_face_with_a_second_pick_steps_and_is_refused_where_it_must_move_on() {
    let (a, z) = (5.0 * 1.09f64.sqrt(), 5.0 * 1.04f64.sqrt());
    let b = two_walls([[20.0, 2.0], [0.0, 8.0]], [[20.0, 4.0], [0.0, 8.0]]);
    let edges = [
        edge_through(&b, [0.0, 10.0, 5.0]),
        edge_through(&b, [10.0, 0.0, 6.0]),
        edge_through(&b, [20.0, 0.0, 2.0]),
    ];
    let out = run(&b, &edges, 5.0, Continuation::Natural).unwrap().body;
    assert_eq!(counts(&out), (2, 8, 7));
    let want = 100.0 + 20.0 * a + 25.0 * (8.0 + z - 2.5);
    assert!(rel(total_area(&out), want) < 1e-9, "{}", total_area(&out));
    stepped(&out, [0.0, 0.0, 8.0 + z], [0.0, 0.0, 8.0 + a]);
    let err = all_at_middle(&b, &edges, 5.0).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::CornerSecondPick(_)))
        ),
        "{err:?}"
    );
    assert!(
        err.to_string().contains("can't meet at their corner"),
        "{err}"
    );
}

/// PF5242 (c), SolidCraft's `extend_both_tops_and_a_far_end_of_two_walls_that_meet`: both tops
/// fall 0.2 a unit, so each moved 5 carries the seam to 8 + 5√1.04: the corner already meets,
/// no face moves on, and B grows past its top and its far end by 5 (its far end to x = 25).
/// A gains 20 · 5√1.04; B, a trapezoid from x = 0 to 25 whose top runs from 8 + 5√1.04 at x = 0
/// down 0.2 a unit, is 25 · (8 + 5√1.04 − 2.5) .
#[test]
fn sloping_tops_that_already_meet_keep_their_distance() {
    let rise = 5.0 * 1.04f64.sqrt();
    let b = two_walls([[20.0, 4.0], [0.0, 8.0]], [[20.0, 4.0], [0.0, 8.0]]);
    let edges = [
        edge_through(&b, [0.0, 10.0, 6.0]),
        edge_through(&b, [10.0, 0.0, 6.0]),
        edge_through(&b, [20.0, 0.0, 2.0]),
    ];
    let out = run(&b, &edges, 5.0, Continuation::Natural)
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    assert_eq!(counts(&out), (2, 7, 6));
    assert!(has_vertex(&out, [0.0, 0.0, 8.0 + rise]));
    let want = 120.0 + 20.0 * rise + 25.0 * (8.0 + rise - 2.5);
    assert!(
        (total_area(&out) - want).abs() < 1e-9 * want,
        "{} vs {want}",
        total_area(&out)
    );
}

/// PF5242 (d), SolidCraft's `extend_a_wall_along_part_of_the_floor_s_edge` (#30988; the pin's
/// `Along`): the floor 0..20 × 0..20 in z = 0 and a wall 10 tall standing on its back edge over
/// x 0..10 (the plane y = 20), stitched into one sheet. The wall's free side x = 10 pushed 5
/// lengthens its bottom along the floor's edge, which does not grow: the wall grows to x 0..15
/// (400 + 15 · 10 = 550), its bottom sewn to the floor from x = 0 to 15 and the floor's free
/// part of that edge now from x = 15 to 20. Two faces, eight edges, seven vertices, as before.
/// Pushed 12 it would run 2 past the floor's corner: refused as `PastEnd`, naming the floor's
/// edge.
#[test]
fn a_wall_grows_along_part_of_the_floor_s_edge() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let floor = plate(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        vec![],
    );
    let fw = Frame::new(
        Point3::new(0.0, 20.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = polygon_in(&fw, &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let b =
        with_cx(|cx| scx_stitch::stitch(&[&floor, &wall], scx_stitch::Want::Sheets, cx).unwrap())
            .done
            .body;
    assert_eq!(counts(&b), (2, 8, 7));
    assert!((total_area(&b) - 500.0).abs() < 1e-9);
    let side = edge_through(&b, [10.0, 20.0, 5.0]);
    for how in [Continuation::Natural, Continuation::Tangent] {
        let out = run(&b, &[side], 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (2, 8, 7), "{how:?}");
        assert!(
            (total_area(&out) - 550.0).abs() < 1e-9,
            "{how:?}: {}",
            total_area(&out)
        );
        let shared = edge_through(&out, [12.0, 20.0, 0.0]);
        let e = out.edge(shared).unwrap();
        assert_eq!(
            e.fins().len(),
            2,
            "{how:?}: the wall's bottom is sewn to the floor to x = 15"
        );
        assert!(
            has_vertex(&out, [15.0, 20.0, 0.0]) && has_vertex(&out, [15.0, 20.0, 10.0]),
            "{how:?}"
        );
        let free = edge_through(&out, [18.0, 20.0, 0.0]);
        assert_eq!(out.edge(free).unwrap().fins().len(), 1, "{how:?}");
    }
    let floor_edge = edge_through(&b, [15.0, 20.0, 0.0]);
    let err = run(&b, &[side], 12.0, Continuation::Natural).unwrap_err();
    assert!(err.to_string().contains("past the end"), "{err}");
    assert_eq!(refusal(err), ExtendRefusal::PastEnd(floor_edge));
}

/// The pin's `cylinder_corner` (`trim_extend::corner` tests): the half cylinder of radius 10
/// about the z axis over y >= 0 (from (10, 0) round to (-10, 0)), up to its level top
/// at z = 15, and a flat wall on y = 0 from x = 10 to 30 whose top runs from (10, 0, 15) down to
/// (30, 0, `far`), sharing the cylinder's ruling at (10, 0) up to 15: one sheet of two faces.
fn cylinder_corner(far: f64) -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let rect = polygon(&[[0.0, 0.0], [PI * r, 0.0], [PI * r, 15.0], [0.0, 15.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let half = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // the plane y = 0, its (u, v) the world's (x, z)
    let fw = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = polygon_in(&fw, &[[10.0, 0.0], [30.0, 0.0], [30.0, far], [10.0, 15.0]]);
    let out =
        with_cx(|cx| scx_stitch::stitch(&[&half, &wall], scx_stitch::Want::Sheets, cx).unwrap())
            .done
            .body;
    assert_eq!(out.faces().count(), 2);
    out
}

/// Row `PF6811`, review 1222qS: face by face too, two ends one vertex holds are one, wherever the
/// sheet stands. The cylinder above beside a wall whose top falls so that it carries the ruling on by
/// `f` times the tolerance more than the cylinder's 5: one vertex short of it, a step past it, at the
/// origin and 2^27 along the ruling.
#[test]
fn a_cylinder_and_a_wall_share_a_corner_to_the_tolerance_far_out_too() {
    let tol = doc().resolution().xsect().mm();
    for (f, steps) in [(0.0, false), (0.4, false), (0.99, false), (1.01, true)] {
        let sec: f64 = 1.0 + f * tol / 5.0;
        let b = cylinder_corner(15.0 - 20.0 * (sec * sec - 1.0).sqrt());
        let was = counts(&b);
        for x in [0.0, 134_217_728.0] {
            let mut d = b.edit();
            let by = Affine::translation(Vec3::new(0.0, 0.0, x));
            d.transform(&by, &doc()).unwrap();
            let b = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
            let tops = [
                [0.0, 10.0, 15.0],
                [20.0, 0.0, 15.0 - 10.0 * (sec * sec - 1.0).sqrt()],
            ]
            .map(|[p, q, z]| edge_through(&b, [p, q, x + z]));
            let out = run(&b, &tops, 5.0, Continuation::Natural)
                .unwrap_or_else(|e| panic!("{f} at {x}: {e}"))
                .body;
            let extra = usize::from(steps);
            assert_eq!(
                counts(&out),
                (was.0, was.1 + extra, was.2 + extra),
                "{f} at {x}"
            );
        }
    }
}

/// PF6811 (D108) on PF5255, the pin's `a_trimmed_cylinder_moves_on_to_meet_a_slanted_wall` (the
/// corner solve's secant arm, `trim_extend::corner::reach`, on a curved face that falls short): the
/// half cylinder's level top beside a flat wall whose top falls 0.5 a unit away from the corner (to
/// (30, 0, 5)). Moved 5 across its plane the wall carries the ruling up 5√1.25 = 2.5√5, and the
/// cylinder (its top level, moved straight up its rulings) 5. All along, the cylinder becomes
/// 10π · 20 (half of 2π r h), the wall grows from 200 by 20 · 2.5√5, and from 20 to 15 + 2.5√5 the
/// ruling is the wall's alone. At the middle the wall sets the corner and the cylinder moves on
/// 2.5√5 (its corner rises exactly as far as it moves, so the secant's first step is exact), to
/// 10π (15 + 2.5√5). Every continuation (an analytic surface's is itself); Full clean.
#[test]
fn a_level_cylinder_top_and_a_sloping_wall_step_or_meet() {
    let rise = 2.5 * 5f64.sqrt();
    let b = cylinder_corner(5.0);
    let was = counts(&b);
    assert!(rel(total_area(&b), 150.0 * PI + 200.0) < 1e-9);
    let tops = [
        edge_through(&b, [0.0, 10.0, 15.0]),
        edge_through(&b, [20.0, 0.0, 10.0]),
    ];
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &tops, 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (was.0, was.1 + 1, was.2 + 1), "{how:?}");
        let want = 200.0 * PI + 200.0 + 20.0 * rise;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-9, "{how:?}: {got} vs {want}");
        for p in [[-10.0, 0.0, 20.0], [30.0, 0.0, 5.0 + rise]] {
            assert!(has_vertex(&out, p), "{how:?}: no vertex at {p:?}");
        }
        stepped(&out, [10.0, 0.0, 20.0], [10.0, 0.0, 15.0 + rise]);
    }
    let out = all_at_middle(&b, &tops, 5.0).unwrap().body;
    assert_eq!(counts(&out), was);
    let want = 10.0 * PI * (15.0 + rise) + 200.0 + 20.0 * rise;
    assert!(rel(total_area(&out), want) < 1e-9);
    for p in [
        [10.0, 0.0, 15.0 + rise],
        [-10.0, 0.0, 15.0 + rise],
        [30.0, 0.0, 5.0 + rise],
    ] {
        assert!(has_vertex(&out, p), "no vertex at {p:?}");
    }
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
}

/// The plane through `at` with normal `n`.
fn plane_through(at: [f64; 3], n: [f64; 3]) -> Surface {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let x = if n.z.abs() > 0.5 {
        x
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(scx_surface::Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

/// `b` cut by `tool`, the part holding `keep` kept.
fn cut_by(b: &Brep, tool: &Surface, keep: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_boolean::trim_by(
            b,
            scx_boolean::Tool::Surface(tool),
            &[Point3::new(keep[0], keep[1], keep[2])],
            cx,
        )
    })
    .unwrap()
    .body
}

/// The edge of `b` between the vertices at `p` and `q`.
fn edge_between(b: &Brep, p: [f64; 3], q: [f64; 3]) -> EdgeId {
    let at = |v: scx_brep::VertexId, w: [f64; 3]| {
        let x = b.vertex(v).unwrap().point();
        (x.x - w[0]).abs() < 1e-6 && (x.y - w[1]).abs() < 1e-6 && (x.z - w[2]).abs() < 1e-6
    };
    b.edges()
        .find(|e| {
            let [a, c] = e.ends();
            (at(a, p) && at(c, q)) || (at(a, q) && at(c, p))
        })
        .unwrap_or_else(|| panic!("no edge from {p:?} to {q:?}"))
        .id()
}

/// The pin's `cylinder_corner(slanted_top(), 15)` (`trim_extend::corner` tests): the half
/// cylinder of radius 10 about the z axis over y >= 0, 20 high, cut by the plane
/// z = 15 - y / 2 (its top the half ellipse from (10, 0, 15) over (0, 10, 10) to (-10, 0, 15)),
/// and the flat wall on y = 0 from x = 10 to 30 with its level top at 15, sharing the
/// cylinder's ruling at (10, 0) up to 15: one sheet of two faces.
fn slanted_cylinder_corner() -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let rect = polygon(&[[0.0, 0.0], [PI * r, 0.0], [PI * r, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let half = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let half = cut_by(
        &half,
        &plane_through([0.0, 0.0, 15.0], [0.0, 0.5, 1.0]),
        [0.0, 10.0, 1.0],
    );
    let fw = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = polygon_in(&fw, &[[10.0, 0.0], [30.0, 0.0], [30.0, 15.0], [10.0, 15.0]]);
    let out =
        with_cx(|cx| scx_stitch::stitch(&[&half, &wall], scx_stitch::Want::Sheets, cx).unwrap())
            .done
            .body;
    assert_eq!(out.faces().count(), 2);
    out
}

/// PF6811 (D108) on PF5302, the pin's `a_level_wall_moves_on_to_meet_a_slanted_cylinder` (a sheet
/// grown face by face: SolidCraft's `continued` over `one_face`): the half cylinder cut
/// by z = 15 - y / 2 beside a level wall (top at 15), both tops picked. The cylinder's top, an
/// ellipse, grows its trim on the cylinder (the pin's `extend_trim_on_surface`); alone, moved
/// 5, it carries the ruling at (10, 0) up to 15 + 2.5√5 (unrolled, the top leaves the ruling
/// falling 1/2, so the ruling rises 5√1.25), higher than the wall's 20. All along, the wall is
/// 20 · 20 and the ruling above 20 the cylinder's alone; at the middle the wall moves exactly 2.5√5
/// (a straight edge of a plane, the pin's `through_distance`), to 300 + 50√5. The cylinder grown 5 is
/// `a_slanted_trimmed_top_of_a_half_cylinder_grows_up_its_cylinder`'s 150π - 100 + 5 L -
/// 25 atan(1/2) + 12.5 (L the old top's length, Simpson's rule on 4096 spans), its two carried
/// ends added. Two faces, the corner at (10, 0, 15 + 2.5√5), every continuation (an analytic
/// surface's is itself), Full clean.
#[test]
fn a_level_wall_and_a_slanted_cylinder_step_or_meet() {
    let rise = 2.5 * 5f64.sqrt();
    let b = slanted_cylinder_corner();
    let was = counts(&b);
    let want0 = 150.0 * PI - 100.0 + 300.0;
    assert!(rel(total_area(&b), want0) < 1e-9, "{}", total_area(&b));
    let n = 4096;
    let f = |t: f64| (1.0 + fmath::cos(t) * fmath::cos(t) / 4.0).sqrt();
    let h = PI / f64::from(n);
    let mut sum = f(0.0) + f(PI);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(h * f64::from(i));
    }
    let l = 10.0 * sum * h / 3.0;
    let cylinder = 150.0 * PI - 100.0 + 5.0 * l - 25.0 * fmath::atan(0.5) + 12.5;
    let tops = [
        edge_through(&b, [0.0, 10.0, 10.0]),
        edge_through(&b, [20.0, 0.0, 15.0]),
    ];
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &tops, 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (was.0, was.1 + 3, was.2 + 3), "{how:?}");
        let (got, want) = (total_area(&out), cylinder + 400.0);
        assert!(rel(got, want) < 1e-6, "{how:?}: {got} vs {want}");
        assert!(has_vertex(&out, [30.0, 0.0, 20.0]), "{how:?}");
        stepped(&out, [10.0, 0.0, 20.0], [10.0, 0.0, 15.0 + rise]);
    }
    let out = all_at_middle(&b, &tops, 5.0).unwrap().body;
    assert_eq!(counts(&out), (was.0, was.1 + 2, was.2 + 2));
    let (got, want) = (total_area(&out), cylinder + 300.0 + 50.0 * 5f64.sqrt());
    assert!(rel(got, want) < 1e-6, "{got} vs {want}");
    for p in [[10.0, 0.0, 15.0 + rise], [30.0, 0.0, 15.0 + rise]] {
        assert!(has_vertex(&out, p), "no vertex at {p:?}");
    }
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
}

/// Wall B of the corner below, a cylinder over the cubic `xy` cut by z = 8 - 0.2 x - 0.3 y, unrolled
/// (arc length s along its foot, z up) and its top moved `d` square to itself: where the moved top
/// carries the seam s = 0 to (it leaves the seam falling, so it is run on straight to it), and the
/// area under it as far as the wall's other end, which it passes. Trapezoids on 2^16 steps.
fn unrolled_wall(xy: [[f64; 2]; 4], d: f64) -> (f64, f64) {
    let n = 1u32 << 16;
    let at = |t: f64| {
        let q = 1.0 - t;
        let (b, c) = (
            [q * q * q, 3.0 * q * q * t, 3.0 * q * t * t, t * t * t],
            [3.0 * q * q, 6.0 * q * t, 3.0 * t * t],
        );
        let p = |i: usize| (0..4).map(|k| b[k] * xy[k][i]).sum::<f64>();
        let v = |i: usize| {
            (0..3)
                .map(|k| c[k] * (xy[k + 1][i] - xy[k][i]))
                .sum::<f64>()
        };
        let speed = (v(0) * v(0) + v(1) * v(1)).sqrt();
        let slope = -(0.2 * v(0) + 0.3 * v(1)) / speed;
        (speed, 8.0 - 0.2 * p(0) - 0.3 * p(1), slope)
    };
    let h = 1.0 / f64::from(n);
    let mut s = 0.0;
    let mut moved: Vec<[f64; 2]> = Vec::new();
    let mut last = at(0.0);
    let first = 8.0 + d * (1.0 + last.2 * last.2).sqrt();
    for i in 0..=n {
        let now = at(h * f64::from(i));
        if i > 0 {
            s += 0.5 * h * (last.0 + now.0);
        }
        last = now;
        let long = (1.0 + now.2 * now.2).sqrt();
        moved.push([s - d * now.2 / long, now.1 + d / long]);
    }
    let mut area = 0.0;
    let mut from = [0.0, first];
    for to in moved {
        if to[0] > s {
            let z = from[1] + (to[1] - from[1]) * (s - from[0]) / (to[0] - from[0]);
            area += 0.5 * (from[1] + z) * (s - from[0]);
            break;
        }
        area += 0.5 * (from[1] + to[1]) * (to[0] - from[0]);
        from = to;
    }
    (first, area)
}

/// PF5302, PF5242 (b): SolidCraft's `extend_both_trimmed_tops_of_a_three_face_corner` (#31079)
/// from plain values: a floor in z = 0, a flat wall A on x = 0 and a spline wall B (a cubic
/// from (0, 0) to (20, 0) bowing to y < 0, raised 10 straight up: a NURBS surface), meeting
/// at the origin, the floor's edge along B its foot, the cubic, everything cut by the plane through (0, 0, 8) with normal (0.2, 0.3, 1):
/// the floor loses the corner past the line from (20, 40/3) to (10, 20), 400 - 100/3 and the
/// 141/4 between the cubic and its chord (its Bézier points (0, 0) (7, -4) (14, -3) (20, 0));
/// A is
/// the trapezoid under the top from (0, 0, 8) to (0, 20, 2), 100; B's top is a curve inside
/// its surface (B is trimmed within it). Both tops moved 5: A's top, falling 0.3 a unit,
/// carries the seam (the z axis) up to 8 + 5√1.09; B's, all but level where it leaves the
/// corner (`unrolled_wall`), lower: A is 100 + 20 · 5√1.09, its far end at (0, 20, 2 + 5√1.09),
/// B what it is unrolled, past its surface's top (10), which is continued along its rulings, and
/// the seam between the two heights A's alone (PF6811, D108). At the middle B moves on (the secant
/// rule on its grown trim) to meet A's corner. The floor stays. Three faces, Full clean, every
/// continuation. One top picked is refused:
/// the other's edge across the crease is not picked.
#[test]
fn both_trimmed_tops_of_a_three_face_corner_step_or_meet() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let rise = 5.0 * 1.09f64.sqrt();
    let xy = [[0.0, 0.0], [7.0, -4.0], [14.0, -3.0], [20.0, 0.0]];
    let q = |[x, y]: [f64; 2]| Point2::new(x, y);
    let mut outline = vec![Segment::cubic(q(xy[0]), q(xy[1]), q(xy[2]), q(xy[3]))];
    outline.extend(
        polygon(&[
            [20.0, 0.0],
            [20.0, 40.0 / 3.0],
            [10.0, 20.0],
            [0.0, 20.0],
            [0.0, 0.0],
        ])
        .into_iter()
        .take(4),
    );
    let floor = plate(outline, vec![]);
    let fa = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let wall_a = polygon_in(&fa, &[[0.0, 0.0], [20.0, 0.0], [20.0, 2.0], [0.0, 8.0]]);
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts: Vec<[f64; 3]> = xy
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 10.0]])
        .collect();
    let s = Surface::Nurbs(std::sync::Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let whole = face(&s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let cut = plane_through([0.0, 0.0, 8.0], [0.2, 0.3, 1.0]);
    // B at u = 1/2, z = 1
    let wall_b = cut_by(&whole, &cut, [10.375, -2.625, 1.0]);
    let b = with_cx(|cx| {
        scx_stitch::stitch(&[&floor, &wall_a, &wall_b], scx_stitch::Want::Sheets, cx).unwrap()
    })
    .done
    .body;
    assert_eq!(b.faces().count(), 3);
    let given = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
    assert!(given.is_clean(), "{:?}", given.list);
    let floor_area = 400.0 - 100.0 / 3.0 + 141.0 / 4.0;
    let a_top = edge_through(&b, [0.0, 10.0, 5.0]);
    let b_top = edge_between(&b, [0.0, 0.0, 8.0], [20.0, 0.0, 4.0]);
    let err = run(&b, &[a_top], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PickAcross(b_top));
    let (near, b_area) = unrolled_wall(xy, 5.0);
    let clean = |out: &Brep, corner: f64, want: &[f64]| {
        assert_eq!(out.faces().count(), 3);
        let areas: Vec<f64> = out.faces().map(|f| one_area(out, f.id())).collect();
        for &want in want {
            assert!(
                areas.iter().any(|&a| rel(a, want) < 1e-6),
                "no face of {want} in {areas:?}"
            );
        }
        for p in [[0.0, 0.0, corner], [0.0, 20.0, 2.0 + rise]] {
            assert!(has_vertex(out, p), "no vertex at {p:?}");
        }
        assert!((vbox(out)[5] - (8.0 + rise)).abs() < 1e-6);
        let found = with_cx(|cx| scx_check::check(out, cx, scx_check::Scope::Full)).unwrap();
        assert!(
            found.is_clean() && found.class == Class::Sheet,
            "{:?}",
            found.list
        );
    };
    let a_area = 100.0 + 20.0 * rise;
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &[a_top, b_top], 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        clean(&out, near, &[a_area, b_area, floor_area]);
        stepped(&out, [0.0, 0.0, near], [0.0, 0.0, 8.0 + rise]);
    }
    let out = all_at_middle(&b, &[a_top, b_top], 5.0).unwrap().body;
    clean(&out, 8.0 + rise, &[a_area, floor_area]);
}

/// SolidCraft #32916 (the pin's #33017, `a_lofted_sheet_is_extended_the_distance_all_along_its_edge`)
/// on the least sheet that shows it: the bilinear patch over 10 x 10 from the line `z = 0` at
/// `y = 0` to the line `z = x / 2` at `y = 10`, whose rows along y are `sqrt(1 + (x / 20)^2)`
/// as long as the flat one. Its edge at `y = 10` extended 10: every point of the new edge lies
/// 10 from the old one across the surface, so its chord to the old edge is at most 10, and
/// short of it by at most about `(kappa d)^2 / 24`, 1 % (`kappa <= 1 / 20`). Measured at the
/// side's middle alone, the ends would lie 9.70 and 10.85 away.
#[test]
fn a_twisted_sheet_grows_the_distance_all_along_its_edge() {
    let b = loft(&[
        vec![side_line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])],
        vec![side_line([0.0, 10.0, 0.0], [10.0, 10.0, 5.0])],
    ]);
    let e = edge_through(&b, [5.0, 10.0, 2.5]);
    // the old edge's line: from (0, 10, 0) along (2, 0, 1) / sqrt 5, sqrt 125 long
    let (l, s5) = (125.0_f64.sqrt(), 5.0_f64.sqrt());
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &[e], 10.0, how)
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        let mut at = Vec::new();
        for edge in out.edges() {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            for i in 0..=40 {
                let q = curve.point(interval.min() + interval.length() * f64::from(i) / 40.0);
                let along = (2.0 * q.x + q.z) / s5;
                // the far edge only, where its foot is within the old edge
                if q.y > 15.0
                    && curve.point(interval.min()).y > 15.0
                    && curve.point(interval.max()).y > 15.0
                    && (-1e-9..=l + 1e-9).contains(&along)
                {
                    let foot = Point3::new(2.0 * along / s5, 10.0, along / s5);
                    at.push((q - foot).length());
                }
            }
        }
        assert!(at.len() > 20, "{how:?}: {}", at.len());
        let (least, most) = at
            .iter()
            .fold((f64::INFINITY, 0.0_f64), |(a, b), &d| (a.min(d), b.max(d)));
        println!("{how:?}: {least} to {most}");
        assert!(
            least >= 9.8 && most <= 10.0 + 1e-5,
            "{how:?}: the new edge lies {least} to {most} from the old one, not 10"
        );
    }
}

/// Points along the edge `e` of `b`, `n + 1` evenly in its parameter.
fn along(b: &Brep, e: EdgeId, n: u32) -> Vec<Point3> {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("a pole's edge")
    };
    (0..=n)
        .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n)))
        .collect()
}

/// Points along every edge of `b` whose ends both pass `beyond`: a grown sheet's new far edge,
/// in one piece or several.
fn far_edge(b: &Brep, beyond: impl Fn(Point3) -> bool, n: u32) -> Vec<Point3> {
    let far: Vec<Point3> = b
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .all(|&v| beyond(b.vertex(v).unwrap().point()))
        })
        .flat_map(|e| along(b, e.id(), n))
        .collect();
    assert!(!far.is_empty(), "no edge past the old one");
    far
}

/// Every point of `far` lies `d` across the surface from the edge `old` (a polyline): its chord
/// to it is no longer than `d` and short of it by at most 2 %. Past an end of the old edge, where
/// the far edge runs on to meet a side at a slant `a` from square, its chord to that end is at
/// most `past` times `d` (`1 / cos a` on a flat sheet). At least half of the points face the old edge itself.
fn is_the_distance(far: &[Point3], old: &[Point3], d: f64, past: f64, what: &str) {
    let last = old.len() - 2;
    let mut facing = 0;
    for &p in far {
        let (at, end) = old
            .windows(2)
            .enumerate()
            .map(|(i, w)| {
                let leg = w[1] - w[0];
                let t = ((p - w[0]).dot(leg) / leg.dot(leg)).clamp(0.0, 1.0);
                let end = (i == 0 && t == 0.0) || (i == last && t == 1.0);
                ((p - (w[0] + leg * t)).length(), end)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        let most = if end { past * d } else { d * (1.0 + 1e-6) };
        assert!(at >= 0.98 * d && at <= most, "{what}: {at} at {p:?}");
        facing += usize::from(!end);
    }
    assert!(2 * facing >= far.len(), "{what}: {facing} of {}", far.len());
}

/// `run` runs on from the moved edge's end past the end `end` of the edge `old` (a polyline):
/// no point of the old edge is nearer it than that end, it goes steadily away from it, and it
/// stops `to` from it (its chord, so short of a length across the surface by its sag).
fn runs_on_past(run: &[Point3], old: &[Point3], end: Point3, to: f64, what: &str) {
    for (i, &p) in run.iter().enumerate() {
        let nearest = old
            .iter()
            .map(|q| q.distance(p))
            .fold(f64::INFINITY, f64::min);
        assert!(p.distance(end) <= nearest, "{what}: {i} at {p:?}");
    }
    for w in run.windows(2) {
        assert!(w[1].distance(end) > w[0].distance(end), "{what}: {w:?}");
    }
    let last = run[run.len() - 1].distance(end);
    assert!((last - to).abs() < 1e-4, "{what}: {last} for {to}");
}

const HOWS: [Continuation; 3] = [
    Continuation::Natural,
    Continuation::Tangent,
    Continuation::Curvature,
];

/// The skin of degree 3 through four cubic sections at y = 0, 40, 80 and 120 on `knots`, of
/// control points at `x` and the heights `z` of each.
fn wavy_loft<const N: usize>(knots: [&[f64]; 4], x: [f64; N], z: [[f64; N]; 4]) -> Brep {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let sections: Vec<Vec<scx_make::PatchSide>> = [0.0, 40.0, 80.0, 120.0]
        .into_iter()
        .zip(knots)
        .zip(z)
        .map(|((y, inner), z)| {
            let mut k = vec![0.0; 4];
            k.extend_from_slice(inner);
            k.extend([1.0; 4]);
            let pts = x.iter().zip(z).map(|(&x, z)| [x, y, z]).collect();
            let c = NurbsCurve::new(KnotVector::new(3, k).unwrap(), pts, None).unwrap();
            vec![scx_make::PatchSide::new(
                scx_curve::Curve::Nurbs(c.into()),
                Extent1d::new(0.0, 1.0).unwrap(),
            )]
        })
        .collect();
    let b = with_cx(|cx| {
        scx_make::loft::loft_sheet(&sections, 3, [scx_make::loft::Leave::default(); 2], cx)
    })
    .unwrap()
    .body;
    assert_eq!(b.faces().count(), 1);
    b
}

/// The edge of `b` at y = 120.
fn edge_at_120(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| {
            e.ends()
                .iter()
                .all(|&v| (b.vertex(v).unwrap().point().y - 120.0).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The pin's `a_lofted_sheet_is_extended_the_distance_all_along_its_edge` (solidcore#33017,
/// SolidCraft #32916): the issue's loft, 100 by 120 through four wavy sections, its edge at
/// y = 120 extended 10 and 20 in every continuation. The rows across that edge differ (its
/// heights run 0, 10, -5, 3), so one step of the surface past it is the distance at the middle
/// only: the flat row at x = 0 would lie 18.6 away, asked 20.
#[test]
fn a_lofted_sheet_grows_the_distance_all_along_its_edge() {
    let b = wavy_loft(
        [&[]; 4],
        [0.0, 30.0, 70.0, 100.0],
        [
            [0.0; 4],
            [0.0, 8.0, -4.0, 2.4],
            [0.0, -6.0, 3.0, -1.8],
            [0.0, 10.0, -5.0, 3.0],
        ],
    );
    let e = edge_at_120(&b);
    let old = along(&b, e, 4000);
    for d in [10.0, 20.0] {
        for how in HOWS {
            let what = format!("{how:?} {d}");
            let out = run(&b, &[e], d, how).unwrap_or_else(|err| panic!("{what}: {err}"));
            let out = out.body;
            assert_eq!(out.faces().count(), 1, "{what}");
            assert_eq!(class(&out), Class::Sheet, "{what}");
            is_the_distance(&far_edge(&out, |p| p.y > 121.0, 40), &old, d, 1.01, &what);
        }
    }
}

/// The pin's `a_fit_point_loft_is_extended_the_distance_across_its_knot_lines`
/// (solidcore#33017): the loft through sections with two simple interior knots each, a little
/// apart from one another's, so its edge at y = 120 crosses six knot lines where the surface is
/// only twice differentiable. The edge's offset is made piece by piece between them.
#[test]
fn a_loft_with_knot_lines_grows_the_distance_all_along_its_edge() {
    let b = wavy_loft(
        [
            &[0.3, 0.6],
            &[0.2985, 0.6058],
            &[0.2989, 0.61],
            &[0.2993, 0.615],
        ],
        [0.0, 15.0, 35.0, 65.0, 85.0, 100.0],
        [
            [0.0; 6],
            [0.0, 4.0, 8.0, -4.0, 1.0, 2.4],
            [0.0, -3.0, -6.0, 3.0, 1.0, -1.8],
            [0.0, 5.0, 10.0, -5.0, 0.0, 3.0],
        ],
    );
    let e = edge_at_120(&b);
    let old = along(&b, e, 4000);
    for d in [10.0, 20.0] {
        for how in HOWS {
            let what = format!("{how:?} {d}");
            let out = run(&b, &[e], d, how).unwrap_or_else(|err| panic!("{what}: {err}"));
            let out = out.body;
            assert_eq!(out.faces().count(), 1, "{what}");
            is_the_distance(&far_edge(&out, |p| p.y > 121.0, 40), &old, d, 1.01, &what);
        }
    }
}

/// The pin's `a_cone_is_extended_round_its_axis_the_distance_from_its_line` (solidcore#33017):
/// the quarter circles of radius 10 at z = 0 and 5 at z = 10 skinned, a B-spline face on the
/// cone of apex (0, 0, 20), and its analytic twin. The straight edge at 90 degrees extended 2:
/// the cone unrolls flat (a point `rho` from the apex, `theta` round it, at the angle `theta /
/// sqrt 5`), so every point of the new edge lies 2 from the edge's line there, and the strip
/// added, its ends square to the edge, is a rectangle: `2 sqrt 125`. Tangent leaves the
/// B-spline's cone.
#[test]
fn a_cone_grows_round_its_axis_the_distance_from_its_ruling() {
    let s5 = 5.0_f64.sqrt();
    let splined = loft(&[
        vec![side_quarter([10.0, 0.0], [10.0, 10.0], [0.0, 10.0], 0.0)],
        vec![side_quarter([5.0, 0.0], [5.0, 5.0], [0.0, 5.0], 10.0)],
    ]);
    let cone = Cone::new(plain(), mm(10.0), -fmath::atan2(1.0, 2.0), Sense::Forward).unwrap();
    let analytic = patch(&Surface::Cone(cone), [0.0, PI / 2.0], [0.0, 10.0]);
    // the quarter of the cone's side between slants 10 sqrt 5 and 5 sqrt 5
    let before = PI / 4.0 * (10.0 + 5.0) * 125.0_f64.sqrt();
    for (b, name, hows) in [
        (
            &splined,
            "B-spline",
            &[Continuation::Natural, Continuation::Curvature][..],
        ),
        (&analytic, "cone", &HOWS[..]),
    ] {
        assert!(rel(total_area(b), before) < 1e-9, "{name}");
        let e = edge_through(b, [0.0, 7.5, 5.0]);
        for &how in hows {
            let what = format!("{name} {how:?}");
            let out = run(b, &[e], 2.0, how)
                .unwrap_or_else(|err| panic!("{what}: {err}"))
                .body;
            assert_eq!(class(&out), Class::Sheet, "{what}");
            for p in far_edge(&out, |p| p.x < -0.1, 20) {
                let rho = (p.x * p.x + p.y * p.y + (20.0 - p.z) * (20.0 - p.z)).sqrt();
                let theta = fmath::atan2(p.y, p.x) - PI / 2.0;
                let at = rho * fmath::sin(theta / s5);
                assert!((at - 2.0).abs() < 1e-5, "{what}: {at} at {p:?}");
            }
            let area = total_area(&out);
            let want = before + 2.0 * 125.0_f64.sqrt();
            assert!(rel(area, want) < 1e-6, "{what}: {area}, not {want}");
        }
    }
}

/// The pin's `a_side_one_step_extends_all_along_grows_its_surface_as_before` (solidcore#33017):
/// the parabola `z = x^2 / 40`, x from 0 to 20, skinned between y = 0 and y = 30, has rows moved
/// square to themselves, so one step of its surface is the distance all along: it stays its
/// surface's whole box, one face of four edges. Past x = 20 by 5 it ends where its arc from 20
/// is 5, at x = 23.388225855808, its area 30 times the arc from 0 (838.676144817791).
#[test]
fn a_sheet_of_moved_rows_grows_by_its_surface() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let parabola = |y: f64| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, y, 0.0], [10.0, y, 0.0], [20.0, y, 10.0]];
        let c = NurbsCurve::new(knots, pts, None).unwrap();
        vec![scx_make::PatchSide::new(
            scx_curve::Curve::Nurbs(c.into()),
            Extent1d::new(0.0, 1.0).unwrap(),
        )]
    };
    let b = loft(&[parabola(0.0), parabola(30.0)]);
    for at in [[20.0, 15.0, 10.0], [10.0, 30.0, 2.5]] {
        let e = edge_through(&b, at);
        for how in HOWS {
            let out = run(&b, &[e], 5.0, how).unwrap().body;
            assert_eq!(counts(&out), (1, 4, 4), "{at:?} {how:?}");
        }
    }
    let out = natural(&b, edge_through(&b, [20.0, 15.0, 10.0]), 5.0);
    assert!(rel(total_area(&out), 838.676_144_817_791_2) < 1e-6);
    assert!(has_vertex(
        &out,
        [23.388_225_855_808_73, 0.0, 13.675_227_717_058]
    ));
}

/// The pin's `an_offset_that_cannot_be_built_keeps_the_middle_extension_and_says_so`
/// (solidcore#33017): the sheet ruled from a line at z = 0 to the quarter circle of radius 10
/// about (10, 30) at z = 5, bulging into it, the circle moved 20 on, past its centre. No curve
/// lies 20 from it all along: refused by that name, where the pin grows the sheet by one step and
/// notes it (D102). Asked at its middle, it is that step: the middle row runs straight from
/// (15, 0, 0) to the circle's middle, and 20 on along itself. The area is the pin's.
#[test]
fn an_edge_moved_past_its_centre_across_a_loft_grows_only_when_asked_at_its_middle() {
    let b = loft(&[
        vec![side_line([10.0, 0.0, 0.0], [20.0, 0.0, 0.0])],
        vec![side_quarter([10.0, 20.0], [20.0, 20.0], [20.0, 30.0], 5.0)],
    ]);
    assert_eq!(b.faces().count(), 1);
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let mid = Point3::new(10.0 + 10.0 * s, 30.0 - 10.0 * s, 5.0);
    let e = edge_through(&b, [mid.x, mid.y, mid.z]);
    let err = run(&b, &[e], 20.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Folds(e));
    let out = at_middle(&b, e, 20.0).unwrap();
    let row = mid - Point3::new(15.0, 0.0, 0.0);
    let far = mid + row * (20.0 / row.length());
    edge_through(&out.body, [far.x, far.y, far.z]);
    let area = total_area(&out.body);
    assert!(rel(area, 420.850_867_663_091_8) < 1e-7, "{area}");
    assert_eq!(class(&out.body), Class::Sheet);
}

/// Row `PF6493`, review 1222mR: the lofted arch turned in space, every coordinate of its net rounded,
/// is still even: it grows all along on its top (`40 pi` to `60 pi`) and at its end (10 more), as it
/// does where it was made.
#[test]
fn a_turned_arch_grows_all_along_as_the_arch_does() {
    let (about, axis) = (Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0));
    let to = Affine::rotation(about, axis, 0.7).unwrap();
    let mut turned = compound_arch().edit();
    turned.transform(&to, &doc()).unwrap();
    let b = turned.finish(&doc()).unwrap().0;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let at = |p: [f64; 3]| {
        let q = to.apply(Point3::from_array(p));
        [q.x, q.y, q.z]
    };
    let top = edge_through(&b, at([5.0 * w, 5.0 * w, 10.0]));
    let end = edge_through(&b, at([5.0, 0.0, 5.0]));
    let area = 40.0 * PI;
    for (e, d, more) in [(top, 5.0, 20.0 * PI), (end, 1.0, 10.0)] {
        let out = natural(&b, e, d);
        assert_eq!(counts(&out), (2, 7, 6), "{d}");
        assert!(rel(total_area(&out), area + more) < 1e-7, "{d}");
    }
}

/// A wave of `n` NURBS walls 10 high, each over a parabola from `x = 10 k` to `10 k + 10` that leaves
/// the next one's way: smooth over every seam, each wall on a net of its own.
fn wave(n: u32) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let wall = |k: u32| {
        let x = 10.0 * f64::from(k);
        let y = if k.is_multiple_of(2) { 4.0 } else { -4.0 };
        let row = |x: f64, y: f64| [[x, y, 0.0], [x, y, 10.0]];
        let points = [row(x, 0.0), row(x + 5.0, y), row(x + 10.0, 0.0)].concat();
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(along, up, Net::new(3, 2, points).unwrap(), None).unwrap();
        scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let walls: Vec<Brep> = (0..n).map(wall).collect();
    let all: Vec<&Brep> = walls.iter().collect();
    with_cx(|cx| scx_stitch::stitch(&all, scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body
}

/// Row `PF6493`, review 1222mR: a pick that runs on over many smooth seams. Judging the faces' steps
/// proves each seam and the growth takes those answers, so all along costs what the middle does. A
/// budget that runs out on a seam says so, whatever it had proved by then, and never calls the seam a
/// crease the pick stops at.
#[test]
fn a_long_smooth_chain_proves_each_seam_once_and_runs_out_by_name() {
    let b = wave(12);
    assert_eq!(b.faces().count(), 12);
    let e = edge_through(&b, [5.0, 2.0, 10.0]);
    let grow = |measure: Measure, limit: u64| {
        let mut budget = Budget::new(limit);
        let natural = Continuation::Natural;
        with_cx(|cx| {
            cx.metered(&mut budget, |cx| {
                extend_sheet(&b, &[e], mm(5.0), natural, measure, cx)
            })
        })
    };
    let whole = grow(Measure::AllAlong, u64::MAX).unwrap().body;
    assert!(rel(total_area(&whole), 1.5 * total_area(&b)) < 1e-9);
    // the least budget that proves every seam the pick runs on over
    let least = |measure: Measure| {
        let on_a_seam =
            |limit| matches!(grow(measure, limit), Err(LocalError::SeamProofExhausted(_)));
        // before the first seam the pick is asked whether it is an arc of a rim, on a few units
        let first = (0..1000).find(|&limit| on_a_seam(limit)).unwrap();
        let (mut short, mut enough) = (first, 1_u64 << 40);
        assert!(!on_a_seam(enough));
        while enough - short > 1 {
            let mid = short.midpoint(enough);
            if on_a_seam(mid) {
                short = mid;
            } else {
                enough = mid;
            }
        }
        (first, enough)
    };
    let (first, all) = least(Measure::AllAlong);
    assert_eq!((first, all), least(Measure::AtMiddle));
    // what comes before the first seam is on the same grant
    for limit in 0..first {
        let err = grow(Measure::AllAlong, limit).unwrap_err();
        assert_eq!(
            err.kind(),
            ErrorKind::Exhausted,
            "{limit} of {first}: {err}"
        );
    }
    // eleven seams, a unit at least each
    assert!(all >= first + 11, "{first} {all}");
    for part in 0..16 {
        let limit = first + (all - first) * part / 16;
        let err = grow(Measure::AllAlong, limit).unwrap_err();
        assert!(
            matches!(err, LocalError::SeamProofExhausted(_)),
            "{limit} of {all}: {err}"
        );
        assert_eq!(err.kind(), ErrorKind::Exhausted);
    }
}

/// Row `PF6909`: the leaning plane patch `(0, 0) (10, 0) (6, 8) (16, 8)` as a net whose far
/// weights differ, both slanting sides picked: its straight foot and top are lengthened at both
/// ends. Each side gains the strip `10 x d` square to it. At its sharp corner a moved side is
/// carried on to its neighbour by an edge of its own, as when it is picked alone.
#[test]
fn two_opposite_sides_with_straight_neighbours_are_moved_together() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [6.0, 8.0, 0.0],
        [10.0, 0.0, 0.0],
        [16.0, 8.0, 0.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 2, vec![1.0, 1.0, 0.8, 0.9]).unwrap()),
    )
    .unwrap();
    let bx = net.domain();
    let s = Surface::Nurbs(net.into());
    let b = kept_net(|cx| face(&s, &Bound::Box(bx), cx).unwrap().body);
    let sides = [[3.0, 4.0, 0.0], [13.0, 4.0, 0.0]].map(|p| edge_through(&b, p));
    let grow = |picks: &[EdgeId], d: f64| {
        kept_net(|cx| {
            let how = Continuation::Natural;
            extend_sheet(&b, picks, mm(d), how, Measure::AllAlong, cx)
        })
        .unwrap_or_else(|err| panic!("{d}: {err:?}"))
        .body
    };
    for d in [1.0, 3.0] {
        for side in sides {
            assert_eq!(counts(&grow(&[side], d)), (1, 5, 5), "{d}");
        }
        let out = grow(&sides, d);
        assert_eq!(counts(&out), (1, 6, 6), "{d}");
        assert!((total_area(&out) - (80.0 + 20.0 * d)).abs() < 1e-5, "{d}");
        assert_eq!(class(&out), Class::Sheet, "{d}");
        for (x, y) in [(-d / 0.8, 0.0), (10.0 + d / 0.8, 0.0)] {
            assert!(near_vertex(&out, [x, y, 0.0], 1e-6), "{d} {x}");
        }
    }
}

/// The pin's `the_two_edges_of_a_half_disc_each_move` and SolidCraft's
/// `surface_extend_moves_either_edge_of_a_half_disc` (#36941, #37363): a flat face of two edges.
/// The half disc's chord moved 3 out keeps the arc and adds a straight edge along its tangent at
/// each end, a 20 x 3 strip: `50 pi + 60`. Its arc moved 3 out is the half circle of radius 13,
/// the chord lengthened to its ends: `84.5 pi`.
#[test]
fn either_edge_of_a_half_disc_moves() {
    let b = plate(
        vec![
            line([-10.0, 0.0], [10.0, 0.0]),
            arc([0.0, 0.0], [10.0, 0.0], [-10.0, 0.0]),
        ],
        vec![],
    );
    for (at, want, area, n) in [
        (
            [0.0, 0.0, 0.0],
            [-10.0, -3.0, 0.0, 10.0, 0.0, 0.0],
            50.0 * PI + 60.0,
            4,
        ),
        (
            [0.0, 10.0, 0.0],
            [-13.0, 0.0, 0.0, 13.0, 0.0, 0.0],
            84.5 * PI,
            2,
        ),
    ] {
        let out = natural(&b, edge_through(&b, at), 3.0);
        assert!(near_box(vbox(&out), want), "{at:?}: {:?}", vbox(&out));
        assert_eq!(counts(&out), (1, n, n), "{at:?}");
        assert!((total_area(&out) - area).abs() < 1e-9 * area, "{at:?}");
        assert_eq!(class(&out), Class::Sheet, "{at:?}");
    }
}

/// A sheet on a tube closed with a sharp corner, its side `u = 0.02` the length `by` more than the
/// way to the corner from it: [`Measure::AllAlong`], the net kept.
fn to_the_corner(by: f64, how: Continuation) -> Result<(Brep, EdgeId), LocalError> {
    let k = |p: usize| {
        scx_nurbs::KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap()
    };
    let row = |x: f64, y: f64| [[x, y, 0.0], [x, y, 100.0]];
    let loop_ = [(0.0, 0.0), (1000.0, 600.0), (1000.0, -600.0), (0.0, 0.0)];
    let pts = loop_.map(|(x, y)| row(x, y)).concat();
    let net = scx_nurbs_surface::Net::new(4, 2, pts).unwrap();
    let net = scx_nurbs_surface::NurbsSurface::new(k(3), k(1), net, None).unwrap();
    let s = Surface::Nurbs(net.into());
    let cut = polygon(&[[0.02, 0.2], [0.2, 0.2], [0.2, 0.8], [0.02, 0.8]]);
    let cut = Region::new(cut, vec![], doc().resolution()).unwrap();
    let b = kept_net(|cx| face(&s, &Bound::Region(cut), cx).unwrap().body);
    let at = |u: f64| s.point(Point2::new(u, 0.5));
    let way: f64 = (0..20_000)
        .map(|i| at(0.02 * f64::from(i) / 2e4).distance(at(0.02 * f64::from(i + 1) / 2e4)))
        .sum();
    let m = at(0.02);
    let e = edge_through(&b, [m.x, m.y, m.z]);
    kept_net(|cx| extend_sheet(&b, &[e], mm(way + by), how, Measure::AllAlong, cx))
        .map(|out| (out.body, e))
}

/// Issue #4869: a tube's net is not continued past its sharp corner, and an edge that passes it by
/// less than the body's own 2e-5 is on the sheet to the tolerance. Each is the body built before an
/// offset's end was held to its surface's side: `x` of the new edge's middle and the area to the
/// bit, measured on 105fb78e0a. Farther past, the edge is refused as it was there.
#[test]
fn an_edge_within_the_tolerance_past_a_tubes_corner_is_extended_as_before() {
    let was = [
        (-0.1, 0x3fb5_f3c0_2ce1_5d4e_u64, 0x40de_2e23_38d2_a1bf_u64),
        (0.0, 0x3dda_1b70_efff_ff19, 0x40de_2fa3_38d2_a1b7),
        (1e-8, 0xbe42_35dd_f78c_846c, 0x40de_2fa3_38d5_25f4),
        (1e-6, 0xbeac_c4fd_f551_d054, 0x40de_2fa3_39ce_4a37),
        (1e-5, 0xbee1_fb94_401a_644d, 0x40de_2fa3_42a7_36ca),
    ];
    for how in HOWS {
        for (by, x, area) in was {
            let (b, e) = to_the_corner(by, how).unwrap_or_else(|err| panic!("{by}: {err:?}"));
            let got = (along(&b, e, 2)[1].x, total_area(&b));
            let want = (f64::from_bits(x), f64::from_bits(area));
            assert_eq!(got, want, "{by} {how:?}");
            assert_eq!(class(&b), Class::Sheet, "{by} {how:?}");
        }
        for by in [1e-4, 0.05] {
            let err = to_the_corner(by, how).unwrap_err();
            assert!(
                matches!(
                    &err,
                    LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::OffSurface(_)))
                ),
                "{by} {how:?}: {err:?}"
            );
        }
    }
}
