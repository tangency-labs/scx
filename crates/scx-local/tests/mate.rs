// Written for solidcorex. Apache-2.0.
//! `mate_sheet_edge` (the pin's `MateLaminaEdgeToSurface`) on the 10 by 10 square sheet in
//! `z = 0`, its edge `x = 10` moved onto a surface; each area in closed form:
//!
//! - the plane `x = 15`: the sheet grows to 15 by 10 (150);
//! - the plane `x = 6`: it is cut back to 6 by 10 (60);
//! - the plane `x + 0.1 y = 12`: a trapezoid, `∫ (12 − 0.1 y) dy` over `[0, 10]` (115);
//! - the cylinder `x² + y² = 144` about `z`: one neighbour grows to `x = 12`, the other is cut
//!   back to `x = √44`, the edge an arc, the area `∫ √(144 − y²) dy` over `[0, 10]`
//!   (`5√44 + 72 asin(5/6)`);
//! - the quarter disc of radius 10, its side `x = 0` onto `x = 5`: the arc cut back, the area
//!   `∫ √(100 − x²) dx` over `[5, 10]`;
//! - the plane `x = 10`: the edge is on it and nothing moves;
//! - refused: an edge of two faces, the sheet's own plane, a parallel plane apart.
//!
//! And on one NURBS face (row `PF1896`, the pin's route for any face surface: the surface
//! extended ruled past every side by 1.5 times the edge's distance), the parabola sheet
//! `y = x²`, `x` in `[0, 1]`, `z` in `[0, 1]`, each area in closed form with
//! `L = arc(0, 1)` the parabola's length:
//!
//! - its top `z = 1` onto `z = 1.5` (`1.5 L`), onto `z = 0.6` (`0.6 L`), onto the leaning
//!   plane `z = 1.2 + 0.2 x` (`1.2 L + 0.2 (5^1.5 − 1) / 12`), onto `z = 1` (unchanged);
//! - its side `x = 1` onto `y = 1.3`: the ruled extension runs along the tangent `(1, 2)` at
//!   `(1, 1)` and meets the plane at `(1.15, 1.3)`, `0.15 √5` on (`L + 0.15 √5`);
//! - its side `x = 1` onto `x = 0.8`: cut back along the parabola (`arc(0, 0.8)`);
//! - refused: its top onto `x = −5`, which its neighbours, the lines `x = 0` and `x = 1` along
//!   z, never meet; its side onto `x = 1.3`, past the end of the ruled extension (the pin's
//!   `NoMatingCurve`).
//!
//! And on one procedural face (ledger-surface-5 slice 2, the pin's `extended_sides` on its
//! extrusion and revolution arms), the quarter cylinder of radius 5 and height 10 (`Q = 5π/2`
//! round it): as an extrusion, its top onto `z = 13` (`13 Q`) and `z = 6` (`6 Q`), its
//! straight side at `(0, 5)` onto `x = −1`, run on along its tangent `(−1, 0)` (`(Q + 1) 10`);
//! as a revolution, its top onto `z = 13` (`13 Q`), its side round the axis left by the
//! extension (the pin's `AroundAxis`), so the side's mate meets nothing (`NoSection`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{
    class, doc, edge_through, mm, parabola_arc, parabola_sheet_to, plain, procedural_box,
    procedural_sheet, rel, round_blend, total_area, with_cx,
};
use scx_brep::Brep;
use scx_brep::op::{Cx, Done, Event, NoTrace, PlainCx, Scratch, Settings, Trace};
use scx_local::{
    ExtendRefusal, Extended, LocalError, LocalRefusal, mate_sheet_edge, mate_sheet_edges,
};
use scx_make::sheet;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Surface};

fn square() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = [p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)];
    let outer = (0..4)
        .map(|i| Segment::line(c[i % 4], c[(i + 1) % 4]))
        .collect();
    let r = Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() < 0.9 {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

fn mate(b: &Brep, s: &Surface) -> Result<Done<Extended>, LocalError> {
    let e = edge_through(b, [10.0, 5.0, 0.0]);
    with_cx(|cx| mate_sheet_edge(b, e, s, cx))
}

fn area_after(s: &Surface) -> f64 {
    let made = mate(&square(), s).unwrap_or_else(|e| panic!("{e}"));
    total_area(&made.body)
}

#[test]
fn a_plane_beyond_grows_the_sheet() {
    assert!(rel(area_after(&plane([15.0, 0.0, 0.0], [1.0, 0.0, 0.0])), 150.0) < 1e-12);
}

#[test]
fn a_plane_inside_cuts_the_sheet_back() {
    assert!(rel(area_after(&plane([6.0, 0.0, 0.0], [1.0, 0.0, 0.0])), 60.0) < 1e-12);
}

#[test]
fn a_leaning_plane_makes_a_trapezoid() {
    assert!(rel(area_after(&plane([12.0, 0.0, 0.0], [1.0, 0.1, 0.0])), 115.0) < 1e-12);
}

#[test]
fn a_cylinder_grows_one_side_and_cuts_the_other() {
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(12.0), Sense::Forward).unwrap());
    let made = mate(&square(), &cyl).unwrap_or_else(|e| panic!("{e}"));
    let exact = 5.0 * 44.0_f64.sqrt() + 72.0 * fmath::asin(5.0 / 6.0);
    assert!(rel(total_area(&made.body), exact) < 1e-9);
    // The mated edge runs on the circle of radius 12: its middle is there.
    let (c, s) = (fmath::cos(0.4), fmath::sin(0.4));
    let e = edge_through(&made.body, [12.0 * c, 12.0 * s, 0.0]);
    let scx_brep::EdgeShape::Curve { curve, interval } =
        &made.body.edge(e).unwrap().geometry().shape
    else {
        panic!("no curve")
    };
    let m = curve.point(interval.mid());
    assert!(((m.x * m.x + m.y * m.y).sqrt() - 12.0).abs() < 1e-12);
    assert!(m.x > 44.0_f64.sqrt() && m.y > 0.0 && m.y < 10.0);
}

#[test]
fn a_quarter_disc_cut_back_trims_its_arc() {
    // The quarter disc of radius 10, its side `x = 0` moved onto `x = 5`: the arc is cut at
    // `(5, √75)`, the area `∫ √(100 − x²) dx` over `[5, 10]` (`50π/3 − 2.5√75`).
    let p = |x: f64, y: f64| Point2::new(x, y);
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let r = Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    let b = sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = edge_through(&b, [0.0, 5.0, 0.0]);
    let made = with_cx(|cx| mate_sheet_edge(&b, e, &plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]), cx))
        .unwrap_or_else(|e| panic!("{e}"));
    let exact = 50.0 * core::f64::consts::PI / 3.0 - 2.5 * 75.0_f64.sqrt();
    assert!(rel(total_area(&made.body), exact) < 1e-12);
}

#[test]
fn an_edge_on_the_surface_stays() {
    let b = square();
    let made = mate(&b, &plane([10.0, 0.0, 0.0], [1.0, 0.0, 0.0])).unwrap();
    assert!(rel(total_area(&made.body), 100.0) < 1e-12);
    let pts = |b: &Brep| -> Vec<Point3> { b.vertices().map(scx_brep::Vertex::point).collect() };
    assert_eq!(pts(&made.body), pts(&b));
}

#[test]
fn refusals() {
    let refused = |r: Result<Done<Extended>, LocalError>| match r {
        Err(LocalError::Refused(LocalRefusal::Extend(why))) => why,
        other => panic!("{other:?}"),
    };
    let b = square();
    let e = edge_through(&b, [10.0, 5.0, 0.0]);
    assert_eq!(
        refused(mate(&b, &plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]))),
        ExtendRefusal::OnMating(e)
    );
    assert_eq!(
        refused(mate(&b, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]))),
        ExtendRefusal::NoSection(e)
    );
    let block = scx_make::block(&plain(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let edge = block.edges().next().unwrap().id();
    assert_eq!(
        refused(with_cx(|cx| mate_sheet_edge(
            &block,
            edge,
            &plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
            cx
        ))),
        ExtendRefusal::NotBoundary(edge)
    );
}

fn parabola_mate(through: [f64; 3], s: &Surface) -> Result<Done<Extended>, LocalError> {
    let b = parabola_sheet_to(1.0);
    let e = edge_through(&b, through);
    with_cx(|cx| mate_sheet_edge(&b, e, s, cx))
}

fn parabola_area(through: [f64; 3], s: &Surface) -> f64 {
    let made = parabola_mate(through, s).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(made.body.faces().count(), 1);
    assert_eq!(made.body.edges().count(), 4);
    assert_eq!(class(&made.body), scx_check::Class::Sheet);
    total_area(&made.body)
}

const TOP: [f64; 3] = [0.5, 0.25, 1.0];

#[test]
fn a_nurbs_sheet_s_top_mates_with_planes_above_and_below() {
    let l = parabola_arc(1.0);
    let up = parabola_area(TOP, &plane([0.0, 0.0, 1.5], [0.0, 0.0, 1.0]));
    assert!(rel(up, 1.5 * l) < 1e-9, "{up} {}", 1.5 * l);
    let down = parabola_area(TOP, &plane([0.0, 0.0, 0.6], [0.0, 0.0, 1.0]));
    assert!(rel(down, 0.6 * l) < 1e-9, "{down} {}", 0.6 * l);
    let lean = parabola_area(TOP, &plane([0.0, 0.0, 1.2], [-0.2, 0.0, 1.0]));
    let want = 1.2 * l + 0.2 * (fmath::powf(5.0, 1.5) - 1.0) / 12.0;
    assert!(rel(lean, want) < 1e-7, "{lean} {want}");
}

#[test]
fn a_nurbs_sheet_s_side_runs_on_its_ruled_extension() {
    let s = plane([0.0, 1.3, 0.0], [0.0, 1.0, 0.0]);
    let made = parabola_mate([1.0, 1.0, 0.5], &s).unwrap_or_else(|e| panic!("{e}"));
    for z in [0.0, 1.0] {
        assert!(
            made.body
                .vertices()
                .any(|v| v.point().distance(Point3::new(1.15, 1.3, z)) < 1e-12)
        );
    }
    let got = parabola_area([1.0, 1.0, 0.5], &s);
    let want = parabola_arc(1.0) + 0.15 * 5.0_f64.sqrt();
    assert!(rel(got, want) < 1e-9, "{got} {want}");
}

/// The side `x = 1` onto `x = c`. Cut back (`c = 0.8`): the neighbours run back along the
/// parabola to `(0.8, 0.64)` (`arc(0, 0.8)`). Pushed out (`c = 1.3`, the pin's probe
/// `ls5mate`): the extension is `1.5 · 0.3 = 0.45` along the tangent `(1, 2) / √5`, which
/// ends at `x = 1 + 0.45 / √5 ≈ 1.201`, short of the plane; the pin's `NoMatingCurve`, here
/// `NoSection`. Any `c > 1` is out of reach the same way: `1 + 1.5 (c − 1) / √5 < c`.
#[test]
fn a_nurbs_sheet_s_side_cut_back_or_past_its_extension() {
    let side = [1.0, 1.0, 0.5];
    let back = plane([0.8, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let got = parabola_area(side, &back);
    let want = parabola_arc(0.8);
    assert!(rel(got, want) < 1e-9, "{got} {want}");
    let b = parabola_sheet_to(1.0);
    let e = edge_through(&b, side);
    let out = plane([1.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
    match with_cx(|cx| mate_sheet_edge(&b, e, &out, cx)) {
        Err(LocalError::Refused(LocalRefusal::Extend(why))) => {
            assert_eq!(why, ExtendRefusal::NoSection(e));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_nurbs_sheet_s_edge_on_the_surface_stays() {
    let b = parabola_sheet_to(1.0);
    let e = edge_through(&b, TOP);
    let made = with_cx(|cx| mate_sheet_edge(&b, e, &plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), cx))
        .unwrap_or_else(|e| panic!("{e}"));
    let pts = |b: &Brep| -> Vec<Point3> { b.vertices().map(scx_brep::Vertex::point).collect() };
    assert_eq!(pts(&made.body), pts(&b));
}

#[test]
fn a_nurbs_sheet_s_neighbours_that_miss_the_section_are_refused() {
    let b = parabola_sheet_to(1.0);
    let e = edge_through(&b, TOP);
    match with_cx(|cx| mate_sheet_edge(&b, e, &plane([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0]), cx)) {
        Err(LocalError::Refused(LocalRefusal::Extend(why))) => {
            assert_eq!(why, ExtendRefusal::NoSection(e));
        }
        other => panic!("{other:?}"),
    }
}

/// The quarter cylinder of radius 5 and height 10 about z, from the x axis to the y axis: as
/// a circle's quarter extruded (`revolved` false), or a line revolved a quarter turn.
fn quarter(revolved: bool) -> Brep {
    use core::f64::consts::FRAC_PI_2;
    use scx_num::extent1d::Extent1d;
    let s: Surface = if revolved {
        let line =
            scx_curve::Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        scx_surface::Procedural::new(
            scx_surface::Revolution::new(
                &scx_curve::Curve::Line(line),
                Extent1d::new(0.0, 10.0).unwrap(),
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
        )
        .unwrap()
        .into()
    } else {
        let c = scx_curve::Circle::new(plain(), mm(5.0), Sense::Forward).unwrap();
        scx_surface::Procedural::new(
            scx_surface::Extrusion::new(
                &scx_curve::Curve::Circle(c),
                Extent1d::new(0.0, FRAC_PI_2).unwrap(),
                Vec3::new(0.0, 0.0, 10.0),
                Extent1d::new(0.0, 1.0).unwrap(),
            )
            .unwrap(),
        )
        .unwrap()
        .into()
    };
    procedural_sheet(&s, procedural_box(&s))
}

const QUARTER_TOP: [f64; 3] = [
    5.0 * core::f64::consts::FRAC_1_SQRT_2,
    5.0 * core::f64::consts::FRAC_1_SQRT_2,
    10.0,
];

fn quarter_mate(
    revolved: bool,
    through: [f64; 3],
    s: &Surface,
) -> Result<Done<Extended>, LocalError> {
    let b = quarter(revolved);
    let e = edge_through(&b, through);
    with_cx(|cx| mate_sheet_edge(&b, e, s, cx))
}

fn quarter_area(revolved: bool, through: [f64; 3], s: &Surface) -> f64 {
    let made = quarter_mate(revolved, through, s).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(made.body.faces().count(), 1);
    assert_eq!(made.body.edges().count(), 4);
    assert_eq!(class(&made.body), scx_check::Class::Sheet);
    total_area(&made.body)
}

#[test]
fn a_procedural_sheet_s_top_mates_with_planes() {
    let q = 2.5 * core::f64::consts::PI;
    for revolved in [false, true] {
        let up = quarter_area(
            revolved,
            QUARTER_TOP,
            &plane([0.0, 0.0, 13.0], [0.0, 0.0, 1.0]),
        );
        assert!(rel(up, 13.0 * q) < 1e-9, "{revolved}: {up}");
    }
    let down = quarter_area(false, QUARTER_TOP, &plane([0.0, 0.0, 6.0], [0.0, 0.0, 1.0]));
    assert!(rel(down, 6.0 * q) < 1e-9, "{down}");
}

#[test]
fn a_procedural_sheet_s_side_runs_on_its_ruled_extension() {
    let q = 2.5 * core::f64::consts::PI;
    let side = [0.0, 5.0, 5.0];
    let got = quarter_area(false, side, &plane([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    assert!(rel(got, (q + 1.0) * 10.0) < 1e-9, "{got}");
    // A revolution's side round its axis is left: the mate meets nothing there.
    let b = quarter(true);
    let e = edge_through(&b, side);
    match with_cx(|cx| mate_sheet_edge(&b, e, &plane([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]), cx)) {
        Err(LocalError::Refused(LocalRefusal::Extend(why))) => {
            assert_eq!(why, ExtendRefusal::NoSection(e));
        }
        other => panic!("{other:?}"),
    }
}

/// The quarter turn about z of the quarter circle of radius 3 about `(10, 0, 0)` in the xz
/// plane, `(10 + 3 cos t, 0, 3 sin t)` for `t` in `[0, pi/2]`: a torus but for its label.
fn quarter_torus() -> Brep {
    use core::f64::consts::FRAC_PI_2;
    use scx_num::extent1d::Extent1d;
    let c = scx_curve::Circle::new(
        Frame::new(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let s: Surface = scx_surface::Procedural::new(
        scx_surface::Revolution::new(
            &scx_curve::Curve::Circle(c),
            Extent1d::new(0.0, FRAC_PI_2).unwrap(),
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
    )
    .unwrap()
    .into();
    procedural_sheet(&s, procedural_box(&s))
}

/// The pin's `revolution_turned_on` under the mate (ledger-surface-7): the quarter torus's
/// side in the yz plane (`phi = pi/2` round z) onto the plane through the axis at
/// `phi = pi/2 + 0.2`. The extension turns the side on round the axis as a torus's, so the
/// section is the generator circle turned by 0.2 and the sheet runs `pi/2 + 0.2` round the
/// axis: area `(pi/2 + 0.2) 3 (5 pi + 3)` (`∫∫ (10 + 3 cos t) 3 dt dphi`). Before, the side
/// was left round the axis and the mate met nothing. Truth: closed form.
#[test]
fn a_revolved_circle_arc_s_side_mates_round_its_axis() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let b = quarter_torus();
    let h = 3.0 * core::f64::consts::FRAC_1_SQRT_2;
    let e = edge_through(&b, [0.0, 10.0 + h, h]);
    let phi = FRAC_PI_2 + 0.2;
    let to = plane([0.0, 0.0, 0.0], [-fmath::sin(phi), fmath::cos(phi), 0.0]);
    let made = with_cx(|cx| mate_sheet_edge(&b, e, &to, cx)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(made.body.faces().count(), 1);
    assert_eq!(made.body.edges().count(), 4);
    assert_eq!(class(&made.body), scx_check::Class::Sheet);
    let want = phi * 3.0 * (5.0 * PI + 3.0);
    let got = total_area(&made.body);
    assert!(rel(got, want) < 1e-9, "{got} vs {want}");
}

/// A one-face blend sheet (the round of radius 2 between `z = 0` and `y = 0`, spine along x
/// over `[0, 4]`, a quarter cylinder): its spine end `x = 4` onto `x = 5.5` (`π · 5.5`, the
/// round's quarter arc `π` times the run). Truth: closed form.
#[test]
fn a_blend_sheet_s_end_mates_with_a_plane() {
    let (s, dom) = round_blend(2.0, 4.0);
    let b = procedural_sheet(&s, dom);
    let end = edge_through(
        &b,
        [
            4.0,
            2.0 - 2.0 * core::f64::consts::FRAC_1_SQRT_2,
            2.0 - 2.0 * core::f64::consts::FRAC_1_SQRT_2,
        ],
    );
    let made = with_cx(|cx| mate_sheet_edge(&b, end, &plane([5.5, 0.0, 0.0], [1.0, 0.0, 0.0]), cx))
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(class(&made.body), scx_check::Class::Sheet);
    let got = total_area(&made.body);
    assert!(rel(got, core::f64::consts::PI * 5.5) < 1e-6, "{got}");
}

/// Edges of one sheet moved at once ([`mate_sheet_edges`]): three sides of the square with a corner
/// between each two, and the two arcs of a disc onto a wider cylinder, which run on into each
/// other. Truth: closed form.
#[test]
fn edges_that_share_corners_move_together() {
    let b = square();
    let (right, top, left) = (
        edge_through(&b, [10.0, 5.0, 0.0]),
        edge_through(&b, [5.0, 10.0, 0.0]),
        edge_through(&b, [0.0, 5.0, 0.0]),
    );
    let onto = [
        (right, &plane([13.0, 0.0, 0.0], [1.0, 0.0, 0.0])),
        (top, &plane([0.0, 8.0, 0.0], [0.0, 1.0, 0.0])),
        (left, &plane([-2.0, 0.0, 0.0], [1.0, 0.0, 0.0])),
    ];
    let made = with_cx(|cx| mate_sheet_edges(&b, &onto, cx)).unwrap_or_else(|e| panic!("{e}"));
    assert!(rel(total_area(&made.body), 15.0 * 8.0) < 1e-12);

    let p = Point2::new;
    let half = |a, b| Segment::arc(p(0.0, 0.0), a, b, Sense::Forward);
    let (e, w) = (p(5.0, 0.0), p(-5.0, 0.0));
    let r = Region::new(vec![half(e, w), half(w, e)], Vec::new(), doc().resolution()).unwrap();
    let disc = sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let arcs = [[0.0, 5.0, 0.0], [0.0, -5.0, 0.0]].map(|at| edge_through(&disc, at));
    let wide = Surface::Cylinder(Cylinder::new(plain(), mm(7.0), Sense::Forward).unwrap());
    let both = arcs.map(|e| (e, &wide));
    let made = with_cx(|cx| mate_sheet_edges(&disc, &both, cx)).unwrap_or_else(|e| panic!("{e}"));
    assert!(rel(total_area(&made.body), 49.0 * core::f64::consts::PI) < 1e-12);
    assert_eq!(class(&made.body), scx_check::Class::Sheet);

    // A stop set before the call ends it before an edge is read, and each edge is paid for first.
    let document = doc();
    let on = |grant: u64, stopped: bool| {
        let (settings, stop) = (Settings::new().with_budget(grant), Stop::new());
        if stopped {
            stop.set();
        }
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&document, &settings, &mut scratch, &stop, &NoTrace);
        let made = mate_sheet_edges(&b, &onto, &mut cx);
        let kind = made.as_ref().err().map(LocalError::kind);
        let work = made.map_or(0, |m| m.report.work);
        (kind, work, scratch.unreported())
    };
    assert_eq!(on(u64::MAX, true), (Some(ErrorKind::Cancelled), 0, 0));
    let (_, work, _) = on(u64::MAX, false);
    assert_eq!(on(work, false), (None, work, 0));
    for grant in [2, work - 1] {
        let (kind, _, lost) = on(grant, false);
        assert_eq!(kind, Some(ErrorKind::Exhausted), "{grant}");
        assert!(lost > grant, "{lost} of {grant}");
    }

    let none = with_cx(|cx| mate_sheet_edges(&b, &[], cx)).err();
    let none_named = LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::NoEdges));
    assert_eq!(none, Some(none_named));
    let twice = with_cx(|cx| mate_sheet_edges(&b, &[onto[0], onto[0]], cx)).err();
    let twice_named = LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::Repeated(right)));
    assert_eq!(twice, Some(twice_named));
}

/// Sets the stop when a moved face's pcurves are about to be fitted.
struct StopAtFit<'a>(&'a Stop);

impl Trace for StopAtFit<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("extend: fit") {
            self.0.set();
        }
    }
}

/// The top of the parabola sheet moved up to a level plane and to a leaning one: the fit of the face's
/// pcurves, most of the work, is on the call's one budget. What the report states is enough and one unit
/// less isn't; a stop as the fit begins ends the call with only the plan paid for.
#[test]
fn a_fitted_face_is_paid_from_the_mates_own_budget() {
    let b = parabola_sheet_to(1.0);
    let top = edge_through(&b, [0.5, 0.25, 1.0]);
    let document = doc();
    for onto in [
        plane([0.0, 0.0, 1.5], [0.0, 0.0, 1.0]),
        plane([0.0, 0.0, 1.2], [-0.2, 0.0, 1.0]),
    ] {
        let on = |grant: u64, at_fit: bool| {
            let (settings, stop) = (Settings::new().with_budget(grant), Stop::new());
            let (watch, mut scratch) = (StopAtFit(&stop), Scratch::new());
            let trace: &dyn Trace = if at_fit { &watch } else { &NoTrace };
            let mut cx = Cx::new(&document, &settings, &mut scratch, &stop, trace);
            let made = mate_sheet_edges(&b, &[(top, &onto)], &mut cx);
            let kind = made.as_ref().err().map(LocalError::kind);
            (
                kind,
                made.map_or(0, |m| m.report.work),
                scratch.unreported(),
            )
        };
        let (kind, work, lost) = on(u64::MAX, false);
        assert_eq!((kind, lost), (None, 0));
        let (kind, _, plan) = on(u64::MAX, true);
        assert_eq!(kind, Some(ErrorKind::Cancelled));
        assert!(0 < plan && 2 * plan < work, "{plan} of {work}");
        assert_eq!(on(work, false), (None, work, 0));
        // the plan's share alone, and what the fit alone took, were once enough to be told or to build
        for grant in [plan, work - plan, work - 1] {
            let (kind, _, lost) = on(grant, false);
            assert_eq!(kind, Some(ErrorKind::Exhausted), "{grant} of {work}");
            assert!(lost > grant, "{lost} of {grant}");
        }
    }
}

/// A ball of 10 cut flat at `x = 4`, its round face alone, its rim moved onto `x = 0`, where both of
/// its poles lie on the rim and the face's pcurves are fitted. A stop as that fit begins ends the call; the
/// same call without one gives the half ball.
#[test]
fn a_stop_as_a_balls_rim_is_fitted_is_told() {
    let document = doc();
    let x = Vec3::new(fmath::cos(0.6131), fmath::sin(0.6131), 0.0);
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let sheet = with_cx(|cx| {
        let whole = scx_make::sphere(&frame, mm(10.0), cx).unwrap().body;
        let by = plane([4.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let sides = scx_boolean::split(&whole, &scx_boolean::Tool::Surface(&by), cx).unwrap();
        let part = sides.done.body.part(&sides.back, &document).unwrap().0;
        let flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
        let flats: Vec<_> = part.faces().filter(flat).map(scx_brep::Face::id).collect();
        scx_local::remove_faces(&part, &flats, cx)
            .unwrap()
            .done
            .body
    });
    let middle = plane([0.0; 3], [1.0, 0.0, 0.0]);
    let rim = |e: &scx_brep::Edge<'_>| {
        e.fins().len() == 1 && !matches!(e.shape(), scx_brep::EdgeShape::Collapsed)
    };
    let onto: Vec<_> = (sheet.edges().filter(rim))
        .map(|e| (e.id(), &middle))
        .collect();
    assert!(!onto.is_empty());
    let on = |at_fit: bool| {
        let (settings, stop) = (Settings::new(), Stop::new());
        let (watch, mut scratch) = (StopAtFit(&stop), Scratch::new());
        let trace: &dyn Trace = if at_fit { &watch } else { &NoTrace };
        let mut cx = Cx::new(&document, &settings, &mut scratch, &stop, trace);
        let made = mate_sheet_edges(&sheet, &onto, &mut cx);
        (made, stop.is_set())
    };
    let (made, _) = on(false);
    let made = made.unwrap_or_else(|e| panic!("{e}"));
    assert!(rel(total_area(&made.body), 200.0 * core::f64::consts::PI) < 1e-9);
    let (made, told) = on(true);
    assert!(told, "the fit was begun");
    assert_eq!(made.err(), Some(LocalError::Stopped));
}
