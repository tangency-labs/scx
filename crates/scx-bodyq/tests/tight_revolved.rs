// Written for solidcorex. Apache-2.0.
//! `tight_box` of faces on revolutions and screw sweeps about a world axis (PF1689): the
//! sides come from the generator in closed form, judged against the exact extremes of the
//! turned profile; a face that holds the generator's farthest point searches no cell of its
//! own, and one that does not (half a turn, a skew generator) is still boxed to the truth.
//! Extrusions and drafted walls, affine along `v`, are boxed by their boundary alone.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_bodyq::{TightBox, tight_body_boxes, tight_box_charged, tight_boxes};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::frames::{Path, Piece};
use scx_surface::{
    DraftWall, Extrusion, NetProof, Offset, PathMotion, Procedural, Revolution, Screw, Surface,
    Sweep,
};

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// One face on the revolution of `g` over `range` about the line through `origin` along
/// `axis`, over the turn `u0..u1` (whole turns `0..1`) and the generator's whole range.
fn revolved_sheet(
    g: &Curve,
    range: (f64, f64),
    origin: [f64; 3],
    axis: [f64; 3],
    u: (f64, f64),
) -> Brep {
    let r = Revolution::new(
        g,
        Extent1d::new(range.0, range.1).unwrap(),
        pt(origin),
        v3(axis),
    )
    .unwrap();
    let v = r.range();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let over = Extent2d::from_bounds(u.0, v.min(), u.1, v.max()).unwrap();
    let net = s.to_nurbs(&over).unwrap();
    iso_sheet(
        &s,
        &net,
        box_loops(&over).unwrap(),
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

fn corners(b: &Extent3d) -> [f64; 6] {
    let (l, h) = (b.min(), b.max());
    [l.x, l.y, l.z, h.x, h.y, h.z]
}

fn zone(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

/// The body's tight boxes and its faces' own work: the work of boxing the body less that of
/// boxing its edges alone (each on a fresh scratch).
fn boxes_and_face_work(body: &Brep) -> (TightBox, u64) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let got = {
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        tight_body_boxes(body, &mut cx).unwrap()
    };
    let work = |es: Vec<Entity>| {
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        for e in es {
            tight_box_charged(body, e, &mut scratch, &mut budget, &stop).unwrap();
        }
        budget.used()
    };
    let faces = work(body.faces().map(|f| Entity::Face(f.id())).collect());
    let edges = work(body.edges().map(|e| Entity::Edge(e.id())).collect());
    (got, faces - edges)
}

/// `got.outer` holds `truth` and passes it by at most `slack` on every side; `got.inner` is
/// within `truth` (up to rounding) and short of it by at most `inner_slack`.
fn assert_box(what: &str, got: &TightBox, truth: [f64; 6], slack: f64, inner_slack: f64) {
    assert_fit_box(what, got, truth, slack, inner_slack, 0.0);
}

/// As `assert_box`, where `truth` is the surface's and the box reaches points on edges
/// fitted to it within `fit`: `got.inner` may pass `truth` by up to `fit`.
fn assert_fit_box(
    what: &str,
    got: &TightBox,
    truth: [f64; 6],
    slack: f64,
    inner_slack: f64,
    fit: f64,
) {
    let (o, i) = (corners(&got.outer), corners(&got.inner));
    for k in 0..6 {
        let (past, short) = if k < 3 {
            (truth[k] - o[k], i[k] - truth[k])
        } else {
            (o[k] - truth[k], truth[k] - i[k])
        };
        assert!(
            (-1e-12..=slack).contains(&past),
            "{what}: outer side {k} is {} against the true {} ({past:e}, slack {slack:e})",
            o[k],
            truth[k]
        );
        let round = 1e-12 * (1.0 + truth[k].abs()) + fit;
        assert!(
            short >= -round && short <= inner_slack,
            "{what}: inner side {k} is {} against the true {} ({short:e})",
            i[k],
            truth[k]
        );
    }
}

/// The barrel's generator: the arc of radius 25 about `(-10, 0, 15)` in the plane `y = 0`
/// from `(10, 0, 0)` to `(10, 0, 30)`, as `probe` revolves it in mass-perf4.
fn barrel_arc(c: [f64; 3], normal: [f64; 3], x: [f64; 3]) -> (Curve, (f64, f64)) {
    let f = Frame::new(pt(c), v3(normal), v3(x)).unwrap();
    let a = fmath::atan2(15.0, 20.0);
    let circle = Circle::new(f, Length::from_mm(25.0), Sense::Forward).unwrap();
    (Curve::Circle(circle), (-a, a))
}

/// A whole barrel about z: the largest distance from the axis, 15 at mid-height, is reached
/// inside the face on all four sides across the axis, and the heights are the boundary's.
/// The face adds no cell to its edges' work.
#[test]
fn a_barrel_about_z_is_boxed_in_closed_form() {
    let (g, range) = barrel_arc([-10.0, 0.0, 15.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let body = revolved_sheet(&g, range, [0.0; 3], [0.0, 0.0, 1.0], (0.0, 1.0));
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-15.0, -15.0, 0.0, 15.0, 15.0, 30.0];
    let tol = 1e-3 * zone(&body);
    assert_box("barrel z", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// The same barrel about the line through `(1, 2, 3)` along `-y`, its generator in the plane
/// `z = 3`: the axis's sense and an origin off the world's do not change the closed form.
#[test]
fn a_barrel_about_minus_y_off_the_origin_is_boxed_in_closed_form() {
    let (g, range) = barrel_arc([-9.0, 17.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let body = revolved_sheet(&g, range, [1.0, 2.0, 3.0], [0.0, -1.0, 0.0], (0.0, 1.0));
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-14.0, 2.0, -12.0, 16.0, 32.0, 18.0];
    let tol = 1e-3 * zone(&body);
    assert_box("barrel -y", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// The cubic `(10, 0, 0), (14, 0, 5), (14, 0, 10), (10, 0, 15)` (symmetric: its largest
/// distance from z is 13 at its middle) over half a turn about z: `+y` is reached inside at
/// the quarter turn, `+x` and `-x` are the boundary's generator lines, and `-y` lies outside
/// the turn (the search, capped by the closed form, finds the boundary's 0).
#[test]
fn a_half_turn_of_a_cubic_is_boxed_to_its_turn() {
    let g = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [10.0, 0.0, 0.0],
                [14.0, 0.0, 5.0],
                [14.0, 0.0, 10.0],
                [10.0, 0.0, 15.0],
            ],
            None,
        )
        .unwrap(),
    ));
    let body = revolved_sheet(&g, (0.0, 1.0), [0.0; 3], [0.0, 0.0, 1.0], (0.0, 0.5));
    let got = boxes(&body);
    let truth = [-13.0, 0.0, 0.0, 13.0, 13.0, 15.0];
    let tol = 1e-3 * zone(&body);
    assert_box("half cubic", &got, truth, zone(&body) + 1e-9, tol);
}

/// A skew line generator `(6, 0, 0)` to `(0, 6, 10)` about z (a hyperboloid's band): its
/// largest `|x|` and `|y|` are at opposite ends, so the closed form's `hypot` (8.49) is not
/// reached; a line revolved is affine along its generator, so the boundary decides: the
/// truth is the end circles' radius 6.
#[test]
fn a_skew_generator_is_boxed_to_its_end_circles() {
    let g = Curve::Line(Line::through(pt([6.0, 0.0, 0.0]), pt([0.0, 6.0, 10.0])).unwrap());
    let body = revolved_sheet(&g, (0.0, 1.0), [0.0; 3], [0.0, 0.0, 1.0], (0.0, 1.0));
    let got = boxes(&body);
    let truth = [-6.0, -6.0, 0.0, 6.0, 6.0, 10.0];
    let tol = 1e-3 * zone(&body);
    assert_box("skew line", &got, truth, zone(&body) + 1e-9, tol);
}

fn boxes(body: &Brep) -> TightBox {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = body.faces().next().unwrap();
    tight_boxes(body, Entity::Face(f.id()), &mut cx).unwrap()
}

/// One face on the screw sweep of `g` over `range` about the line through `origin` along
/// `axis`, of `pitch` per turn, over the turn `turn` (radians), no radial law.
fn screwed_sheet(
    g: &Curve,
    range: (f64, f64),
    origin: [f64; 3],
    axis: [f64; 3],
    pitch: f64,
    turn: (f64, f64),
) -> Brep {
    let doc = Document::default();
    let m = Screw::new(
        pt(origin),
        v3(axis),
        pitch,
        Extent1d::new(turn.0, turn.1).unwrap(),
        None,
        doc.resolution(),
    )
    .unwrap();
    let sw = Sweep::new(g, Extent1d::new(range.0, range.1).unwrap(), m).unwrap();
    let v = sw.range();
    let p = Procedural::new(sw).unwrap();
    let over = Extent2d::from_bounds(turn.0, v.min(), turn.1, v.max()).unwrap();
    // The screw's own net (within its bound of the definition: no exact NURBS image).
    let net = p.net_over(&over).unwrap().0.as_ref().clone();
    let s = Surface::Procedural(Arc::new(p));
    iso_sheet(
        &s,
        &net,
        box_loops(&over).unwrap(),
        true,
        &mut Budget::unlimited(),
        doc,
    )
    .unwrap()
    .0
}

/// A coil: the circle of radius 2 about `(20, 0, 0)` in `y = 0` screwed three turns about z
/// at pitch 8. Its farthest points from the axis (22) are reached inside on the four sides
/// across the axis; its heights are its end circles' (`-2` at the start, `24 + 2` at the
/// end). The face adds no cell to its edges' work.
#[test]
fn a_coil_about_z_is_boxed_in_closed_form() {
    let f = Frame::new(
        pt([20.0, 0.0, 0.0]),
        v3([0.0, -1.0, 0.0]),
        v3([1.0, 0.0, 0.0]),
    )
    .unwrap();
    let g = Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap());
    let body = screwed_sheet(
        &g,
        (0.0, TAU),
        [0.0; 3],
        [0.0, 0.0, 1.0],
        8.0,
        (0.0, 3.0 * TAU),
    );
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-22.0, -22.0, -2.0, 22.0, 22.0, 26.0];
    let tol = 1e-3 * zone(&body);
    assert_box("coil", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// A helical strip: the segment `(11, 2, 0)` to `(11, 2, 3)` screwed a turn and a half about
/// the line through `(1, 2, 0)` along `-z` at pitch 4, so it sinks 6 as it turns: radius 10
/// reached on all four sides across the axis, heights `-6` to `3`.
#[test]
fn a_strip_screwed_down_minus_z_is_boxed_in_closed_form() {
    let g = Curve::Line(Line::through(pt([11.0, 2.0, 0.0]), pt([11.0, 2.0, 3.0])).unwrap());
    let body = screwed_sheet(
        &g,
        (0.0, 1.0),
        [1.0, 2.0, 0.0],
        [0.0, 0.0, -1.0],
        4.0,
        (0.0, 3.0 * PI),
    );
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-9.0, -8.0, -6.0, 11.0, 12.0, 3.0];
    let tol = 1e-3 * zone(&body);
    assert_box("strip", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// A quarter turn of the same strip about z through the origin from `(10, 0, 0)`: `+x` is
/// the start line's, `+y` the end line's, `-x` and `-y` the axis side's (the generator's
/// farthest point turned there lies outside the turn: searched, capped by the closed form).
#[test]
fn a_quarter_turn_screw_is_boxed_to_its_turn() {
    let g = Curve::Line(Line::through(pt([10.0, 0.0, 0.0]), pt([10.0, 0.0, 3.0])).unwrap());
    let body = screwed_sheet(
        &g,
        (0.0, 1.0),
        [0.0; 3],
        [0.0, 0.0, 1.0],
        4.0,
        (0.0, 0.5 * PI),
    );
    let got = boxes(&body);
    let truth = [0.0, 0.0, 0.0, 10.0, 10.0, 4.0];
    let tol = 1e-3 * zone(&body);
    assert_box("quarter screw", &got, truth, zone(&body) + 1e-9, tol);
}

/// One face on `def` over its whole `u` range `(0, 1)` and the heights `v` in `(0, 10)`.
fn ruled_sheet(def: impl Into<scx_surface::Definition>) -> Brep {
    sheet(def, (1.0, 10.0))
}

/// One face on the surface `def` over `[0, u] x [0, v]`.
fn sheet(def: impl Into<scx_surface::Definition>, (u, v): (f64, f64)) -> Brep {
    let over = Extent2d::from_bounds(0.0, 0.0, u, v).unwrap();
    sheet_over(Procedural::new(def).unwrap(), over)
}

/// One face on `p` over `over`.
fn sheet_over(p: Procedural, over: Extent2d) -> Brep {
    let doc = Document::default();
    let net = p.net_over(&over).unwrap().0.clone();
    let s = Surface::Procedural(Arc::new(p));
    iso_sheet(
        &s,
        &net,
        box_loops(&over).unwrap(),
        true,
        &mut Budget::unlimited(),
        doc,
    )
    .unwrap()
    .0
}

/// The S-shaped cubic `(0, 0, 0), (10, -8, 0), (20, 8, 0), (30, 0, 0)` over `[0, 1]`: its `y`
/// peaks inside, at about `+-2.31`.
fn s_cubic() -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [0.0, 0.0, 0.0],
                [10.0, -8.0, 0.0],
                [20.0, 8.0, 0.0],
                [30.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap(),
    ))
}

/// The true box, `[min x, min y, min z, max x, max y, max z]`, of the face over the uv
/// rectangle `[0, 1] x [0, 10]`, from its boundary: each
/// side the best of 4000 samples on each of the four sides of the uv rectangle, refined by
/// golden section. A 200 x 200 grid over the inside is checked to reach no further (the
/// surface is affine along `v`, so the boundary holds each side).
fn ruled_truth(s: &Surface) -> [f64; 6] {
    boundary_truth(s, Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap())
}

/// The true box of `s` over the uv rectangle `uv`, from its four sides, as [`ruled_truth`].
fn boundary_truth(s: &Surface, uv: Extent2d) -> [f64; 6] {
    let (u0, v0, u1, v1) = (uv.min().x, uv.min().y, uv.max().x, uv.max().y);
    let at = move |a: f64, b: f64| Point2::new(u0 + a * (u1 - u0), v0 + b * (v1 - v0));
    let edges: [&dyn Fn(f64) -> Point2; 4] =
        [&|t| at(t, 0.0), &|t| at(t, 1.0), &|t| at(0.0, t), &|t| {
            at(1.0, t)
        }];
    let mut truth = [0.0; 6];
    for axis in 0..3 {
        for (k, sign) in [(axis, -1.0), (axis + 3, 1.0)] {
            let f = |q: Point2| {
                let p = s.point(q);
                sign * [p.x, p.y, p.z][axis]
            };
            let mut best = f64::NEG_INFINITY;
            for at in edges {
                let g = |t: f64| f(at(t));
                let n: u32 = 4000;
                let i = (0..=n)
                    .max_by(|&a, &b| {
                        g(f64::from(a) / f64::from(n)).total_cmp(&g(f64::from(b) / f64::from(n)))
                    })
                    .unwrap();
                let (mut a, mut b) = (
                    f64::from(i.saturating_sub(1)) / f64::from(n),
                    f64::from((i + 1).min(n)) / f64::from(n),
                );
                let gr = 0.5 * (5f64.sqrt() - 1.0);
                for _ in 0..200 {
                    let (c, d) = (b - gr * (b - a), a + gr * (b - a));
                    if g(c) < g(d) {
                        a = c;
                    } else {
                        b = d;
                    }
                }
                best = best
                    .max(g(f64::from(i) / f64::from(n)))
                    .max(g(0.5 * (a + b)));
            }
            for i in 1..200 {
                for j in 1..200 {
                    let q = at(f64::from(i) / 200.0, f64::from(j) / 200.0);
                    assert!(f(q) <= best + 1e-9, "inside past the boundary at {q:?}");
                }
            }
            truth[k] = sign * best;
        }
    }
    truth
}

/// PF1689 (staper): a drafted wall and an extrusion of an S-shaped cubic, whose `y` peaks
/// inside the generator: the sides are the boundary's (the bottom and top sections and the
/// end lines), and the face adds no cell to its edges' work.
#[test]
fn drafted_and_extruded_walls_are_boxed_by_their_boundary() {
    let g = s_cubic();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let heights = Extent1d::new(0.0, 10.0).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (what, body) in [
        (
            "drafted",
            ruled_sheet(
                DraftWall::new(
                    &g,
                    range,
                    up,
                    0.15,
                    heights,
                    Document::default().resolution().approx(),
                )
                .unwrap(),
            ),
        ),
        (
            "extruded",
            ruled_sheet(Extrusion::new(&g, range, Vec3::new(0.1, 0.2, 1.0), heights).unwrap()),
        ),
    ] {
        let s = body.faces().next().unwrap().surface().clone();
        let truth = ruled_truth(&s);
        let (got, work) = boxes_and_face_work(&body);
        // The edges lie on the face's net, certified within `bound` of the definition (the
        // drafted wall's rows are fitted within the resolution's approximation, PF2469), so
        // the box, grown by the zone, passes the surface's by at most the zone and `bound`.
        let Surface::Procedural(p) = &s else {
            panic!("{what}: not procedural");
        };
        let NetProof::Certified { bound } = p.proof() else {
            panic!("{what}: {:?}", p.proof());
        };
        assert!(bound <= zone(&body), "{what}: {bound}");
        assert_fit_box(
            what,
            &got,
            truth,
            zone(&body) + bound + 1e-9,
            zone(&body),
            bound,
        );
        assert_eq!(work, 0, "{what}: the face searches no cell");
    }
}

/// One face on the sweep of the line `a` to `b` (over `[0, 1]`) by `motion`, over the turn
/// or path parameter `u` in `us`.
fn line_swept(
    a: [f64; 3],
    b: [f64; 3],
    motion: impl Into<scx_surface::Motion>,
    us: (f64, f64),
) -> Brep {
    let doc = Document::default();
    let g = Curve::Line(Line::through(pt(a), pt(b)).unwrap());
    let sw = Sweep::new(&g, Extent1d::new(0.0, 1.0).unwrap(), motion).unwrap();
    let p = Procedural::new(sw).unwrap();
    let over = Extent2d::from_bounds(us.0, 0.0, us.1, 1.0).unwrap();
    let net = p.net_over(&over).unwrap().0.clone();
    let s = Surface::Procedural(Arc::new(p));
    iso_sheet(
        &s,
        &net,
        box_loops(&over).unwrap(),
        true,
        &mut Budget::unlimited(),
        doc,
    )
    .unwrap()
    .0
}

/// PF1689 (twist): lines carried by a motion that places the profile affinely are ruled
/// along `v`, so their faces are boxed by their boundary with no cell of their own: a side
/// of a square twisted a quarter turn over 40 (a screw about z through the square, the
/// line skew to the axis: the radius's closed form is not reached), the skew line revolved
/// about z, and a line carried along a quarter arc with a twist. Each against the true box
/// of its boundary, an inside grid checked to reach no further.
#[test]
fn lines_revolved_screwed_or_carried_are_boxed_by_their_boundary() {
    let res = Document::default().resolution();
    let quarter = 0.5 * PI;
    let twist = Screw::new(
        pt([0.0; 3]),
        v3([0.0, 0.0, 1.0]),
        40.0 / 0.25,
        Extent1d::new(0.0, quarter).unwrap(),
        None,
        res,
    )
    .unwrap();
    let arc = Path::new(
        &[Piece::Arc {
            centre: pt([0.0, 30.0, 0.0]),
            axis: UnitVec3::Z,
            start: pt([0.0; 3]),
            angle: quarter,
        }],
        res,
    )
    .unwrap();
    let carried = PathMotion::new(arc, 0.7, 1.0, res).unwrap();
    let length = 30.0 * quarter;
    let skew = {
        let g = Curve::Line(Line::through(pt([6.0, 0.0, 0.0]), pt([0.0, 6.0, 10.0])).unwrap());
        revolved_sheet(&g, (0.0, 1.0), [0.0; 3], [0.0, 0.0, 1.0], (0.0, 1.0))
    };
    for (what, body) in [
        (
            "twisted side",
            line_swept([5.0, -5.0, 0.0], [5.0, 5.0, 0.0], twist, (0.0, quarter)),
        ),
        ("skew revolved", skew),
        (
            "carried",
            line_swept([0.0, 0.0, -2.0], [0.0, 0.0, 3.0], carried, (0.0, length)),
        ),
    ] {
        let face = body.faces().next().unwrap();
        let s = face.surface().clone();
        let uv = face.uv_box().unwrap();
        // The edges are fits of the surface's boundary within the resolution's
        // approximation: the box is grown by the zone past them and reaches points on them.
        let acc = res.approx().mm();
        let truth = boundary_truth(&s, uv);
        let (got, work) = boxes_and_face_work(&body);
        assert_fit_box(
            what,
            &got,
            truth,
            zone(&body) + acc + 1e-9,
            zone(&body),
            acc,
        );
        assert_eq!(work, 0, "{what}: the face searches no cell");
    }
}

/// A quarter arc of radius 5 held as a rational curve, whose stored numerators are a rounding off
/// its control points.
fn rational_arc() -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[5.1, 0.3, 0.0], [5.1, 5.3, 0.0], [0.1, 5.3, 0.0]],
            Some(vec![1.0, 0.5f64.sqrt(), 1.0]),
        )
        .unwrap(),
    ))
}

/// PF8904: a rational arc carried 10 mm along z and grown to 8 times its size, and drafted, keeps a
/// box that holds its boundary to the zone.
#[test]
fn walls_of_a_rational_arc_are_boxed_where_their_size_is_known() {
    let res = Document::default().resolution();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let up = Extent1d::new(0.0, 10.0).unwrap();
    let z = v3([0.0, 0.0, 1.0]);
    let arc = rational_arc();
    let line = Piece::Line {
        from: pt([0.0; 3]),
        to: pt([0.0, 0.0, 10.0]),
    };
    let grown = PathMotion::new(Path::new(&[line], res).unwrap(), 0.0, 8.0, res).unwrap();
    let draft = DraftWall::new(&arc, range, z, 0.05, up, res.approx()).unwrap();
    for (what, body) in [
        (
            "grown",
            sheet(Sweep::new(&arc, range, grown).unwrap(), (10.0, 1.0)),
        ),
        ("drafted", sheet(draft, (1.0, 10.0))),
    ] {
        let face = body.faces().next().unwrap();
        let truth = boundary_truth(face.surface(), face.uv_box().unwrap());
        let got = corners(&boxes(&body).outer);
        for (k, (g, t)) in got.iter().zip(truth).enumerate() {
            let past = if k < 3 { t - g } else { g - t };
            assert!(
                (0.0..=2.0 * (zone(&body) + res.approx().mm())).contains(&past),
                "{what} side {k}: {g} for {t}"
            );
        }
    }
}

/// PF8904: an offset wall over a rational arc, or over its drafted wall, is read along the arc's
/// normal, and has a box from its base alone. It holds the wall, turned in space or run the other
/// way too, and is past it by no more than twice the distance (and the base's draft).
#[test]
fn an_offset_of_a_rational_arc_s_wall_is_boxed_by_its_base() {
    let aim = Document::default().resolution().approx();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let up = Extent1d::new(0.0, 10.0).unwrap();
    let z = v3([0.0, 0.0, 1.0]);
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
    let arc = rational_arc();
    let solid = |p: Procedural| Surface::Procedural(Arc::new(p));
    let extruded = solid(Procedural::new(Extrusion::new(&arc, range, z, up).unwrap()).unwrap());
    let drafted = DraftWall::new(&arc, range, z, 0.05, up, aim).unwrap();
    let drafted = solid(Procedural::new(drafted).unwrap());
    let offset = |base: &Surface, d: f64| {
        let (d, budget) = (Length::from_mm(d), &mut Budget::unlimited());
        let o = Offset::new(base.clone(), d, over, aim.mm(), budget, &Stop::new()).unwrap();
        Procedural::new(o).unwrap()
    };
    let tilt = Affine::rotation(pt([1.0, 2.0, 3.0]), v3([0.3, -0.5, 0.8]), 0.7).unwrap();
    let (back, _) = offset(&extruded, -1.0).reversed(ParamAxis::U);
    let run_back = Extent2d::from_bounds(-1.0, 0.0, 0.0, 10.0).unwrap();
    let (turned, _) = offset(&drafted, 1.0).transformed(&tilt).unwrap();
    for (what, made, over, most) in [
        ("out by 1", offset(&extruded, 1.0), over, 2.0),
        ("in by 1, reversed", back, run_back, 2.0),
        ("drafted, out by 1, turned", turned, over, 10.0),
    ] {
        let body = sheet_over(made, over);
        let face = body.faces().next().unwrap();
        let (lo, size) = (over.min(), over.size());
        let mut truth: Option<Extent3d> = None;
        for i in 0..=40 {
            for j in 0..=40 {
                let (a, b) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
                let q = Point2::new(lo.x + a * size.x, lo.y + b * size.y);
                let q = Extent3d::from_point(face.surface().point(q)).unwrap();
                truth = Some(truth.map_or(q, |t| t.union(q)));
            }
        }
        let truth = corners(&truth.unwrap());
        let mut scratch = Scratch::new();
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for got in [
            tight_boxes(&body, Entity::Face(face.id()), &mut cx).unwrap(),
            tight_body_boxes(&body, &mut cx).unwrap(),
        ] {
            let (out, inn) = (corners(&got.outer), corners(&got.inner));
            for k in 0..6 {
                let sign = if k < 3 { -1.0 } else { 1.0 };
                let past = sign * (out[k] - truth[k]);
                assert!(
                    (0.0..=most + 0.01).contains(&past) && sign * (out[k] - inn[k]) >= 0.0,
                    "{what} side {k}: {} for {}",
                    out[k],
                    truth[k]
                );
                // what is reached is as near the wall as before
                assert!(
                    (inn[k] - truth[k]).abs() < 1e-2,
                    "{what} side {k}: reached {} for {}",
                    inn[k],
                    truth[k]
                );
            }
        }
    }
}
