// Written for solidcorex. Apache-2.0.
//! A flat NURBS face beside a plane it lies in is one face with it (PF687): the plane stays,
//! whichever operand has it. A face a little tilted, a little curved, or with its material on
//! the other side stays apart. Every volume is a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_check::Contacts;
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::{
    BodyKind, Span, SplineBody, SplineEdge, SplineFace, SplinePcurve, extrude, spline_body,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The prism on the profile `outer`, `z` from 0 to 10.
fn prism(outer: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn polygon(c: &[[f64; 2]]) -> Brep {
    let n = c.len();
    prism(
        (0..n)
            .map(|i| {
                let (a, b) = (c[i], c[(i + 1) % n]);
                Segment::line(p(a[0], a[1]), p(b[0], b[1]))
            })
            .collect(),
    )
}

fn slab(x: [f64; 2], y: [f64; 2]) -> Brep {
    polygon(&[[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]])
}

/// `body` with its faces `pick` takes held as the NURBS images of their surfaces, in the same
/// uv; at least one is.
fn splined(body: &Brep, pick: impl Fn(Face<'_>) -> bool) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| pick(*f))
        .map(|f| {
            let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    assert!(!swaps.is_empty());
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft.finish(&Document::default()).unwrap().0
}

/// Whether `f` lies within `1e-2` of `y = at`.
fn on_y(f: Face<'_>, at: f64) -> bool {
    let b = f.bounding_box().unwrap();
    (b.min().y - at).abs() < 1e-2 && (b.max().y - at).abs() < 1e-2
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let body = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    scx_check::contract(&body, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
    body
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn splines(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .count()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, by: f64) {
    assert!((got - want).abs() <= by, "{got}, want {want}");
}

/// Two blocks side by side, the front of one a flat NURBS patch: the joined front is one
/// plane, whichever operand the patch is in and whichever comes first.
#[test]
fn a_flat_patch_beside_a_plane_is_one_face_on_the_plane() {
    let (l, r) = (
        slab([0.0, 10.0], [0.0, 10.0]),
        slab([10.0, 20.0], [0.0, 10.0]),
    );
    let front = |b: &Brep| splined(b, |f| on_y(f, 0.0));
    for (l, r) in [(front(&l), r.clone()), (l.clone(), front(&r))] {
        for (a, b) in [(&l, &r), (&r, &l)] {
            let u = run(a, b, BooleanOp::Union);
            assert_eq!(counts(&u), [6, 12, 8]);
            assert_eq!(splines(&u), 0, "the plane stays");
            near(volume(&u), 2000.0, 1e-8);
        }
    }
}

/// `boolean_coplanar_merge`'s near-coplanar fronts (solidcore #15418), one of them a flat
/// patch: one face within the zone (research 72: the pin's plane cover is narrower), two past
/// it.
#[test]
fn near_coplanar_fronts_merge_as_two_planes_do() {
    let a = slab([0.0, 10.0], [0.0, 10.0]);
    for (dy, one) in [
        (0.0, true),
        (2e-10, true),
        (1e-9, true),
        (4.5e-9, true),
        (1e-8, true),
        (1e-6, true),
        (1e-4, false),
        (1e-3, false),
    ] {
        let b = splined(&slab([5.0, 15.0], [dy, 10.0 + dy]), |f| on_y(f, dy));
        for (x, y) in [(&a, &b), (&b, &a)] {
            let u = run(x, y, BooleanOp::Union);
            assert_eq!(u.faces().count() == 6, one, "dy {dy}: {:?}", counts(&u));
            // PF4669: merged or apart, the patch is a rectangle the pin's face copy reads as
            // its plane (`IsNurbSurfacePlane`), so no face of the union is a spline.
            assert_eq!(splines(&u), 0, "dy {dy}");
            near(volume(&u), 1500.0 + 50.0 * dy, 1e-6 + 100.0 * dy.min(1e-5));
        }
    }
}

/// Solidcore's `may_cover` (`a_spline_beside_a_spline_never_covers_...`): a plane beside a
/// planar spline goes on to the cover, a plane beside a curved one does not. Here the patch
/// leaves the plane from the shared edge on, its far side along the plane `s` off it.
#[test]
fn a_slightly_curved_patch_stays_apart() {
    let r = slab([10.0, 20.0], [0.0, 10.0]);
    for s in [2e-5, 1e-4, 1e-3] {
        let l = splined(
            &prism(vec![
                Segment::cubic(
                    p(0.0, -s),
                    p(10.0 / 3.0, -s),
                    p(20.0 / 3.0, -s),
                    p(10.0, 0.0),
                ),
                Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
                Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
                Segment::line(p(0.0, 10.0), p(0.0, -s)),
            ]),
            |f| on_y(f, 0.0),
        );
        for (a, b) in [(&l, &r), (&r, &l)] {
            let u = run(a, b, BooleanOp::Union);
            assert_eq!(counts(&u), [7, 15, 10], "s {s}");
            assert_eq!(splines(&u), 1, "s {s}");
            // Under the cubic: the mean of its heights, `3 s / 4`, over 10 by 10.
            near(volume(&u), 2000.0 + 75.0 * s, 1e-8);
        }
    }
}

/// A flat patch through the shared edge, tilted so its far side is `t` off the plane.
#[test]
fn a_slightly_tilted_patch_stays_apart() {
    let r = slab([10.0, 20.0], [0.0, 10.0]);
    for t in [1e-4, -1e-4, 1e-3] {
        let l = splined(
            &polygon(&[[0.0, -t], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
            |f| on_y(f, 0.0),
        );
        for (a, b) in [(&l, &r), (&r, &l)] {
            let u = run(a, b, BooleanOp::Union);
            assert_eq!(counts(&u), [7, 15, 10], "t {t}");
            // The patch, apart, is a rectangle: written as its own plane (PF4669).
            assert_eq!(splines(&u), 0, "t {t}");
            near(volume(&u), 2000.0 + 50.0 * t, 1e-8);
        }
    }
}

/// Blocks on opposite sides of the plane `y = 0`, meeting along one line of it: the patch and
/// the plane are coplanar and share the line, their material on opposite sides.
#[test]
fn material_on_opposite_sides_stays_apart() {
    let above = slab([0.0, 10.0], [0.0, 10.0]);
    let below = slab([10.0, 20.0], [-10.0, 0.0]);
    let patch = splined(&above, |f| on_y(f, 0.0));
    for (a, b) in [(&patch, &below), (&below, &patch)] {
        let u = run(a, b, BooleanOp::Union);
        assert_eq!(u.faces().count(), 12);
        // The patch, apart, is a rectangle: written as its own plane (PF4669).
        assert_eq!(splines(&u), 0);
        near(volume(&u), 2000.0, 1e-8);
    }
}

/// A cut whose wall runs on from a step of the target: the tool's face is turned over, so its
/// material is on the step's side and they are one face, the patch on either of them.
#[test]
fn a_turned_wall_beside_a_step_is_one_face() {
    let step = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [5.0, 10.0],
        [5.0, 5.0],
        [0.0, 5.0],
    ]);
    let tool = slab([5.0, 12.0], [5.0, 12.0]);
    let at = |b: &Brep| splined(b, |f| on_y(f, 5.0));
    let planes = counts(&run(&step, &tool, BooleanOp::Subtract));
    assert_eq!(planes[0], 6);
    for (a, b) in [(at(&step), tool.clone()), (step.clone(), at(&tool))] {
        let cut = run(&a, &b, BooleanOp::Subtract);
        assert_eq!(counts(&cut), planes);
        assert_eq!(splines(&cut), 0);
        near(volume(&cut), 500.0, 1e-8);
    }
}

/// An operand's own edge between a plane and a flat patch in it is the operand's, not one the
/// union made: it stays, as solidcore keeps an edge with no mate in the other operand
/// (`4431-tapered-text-cut-over-block-edge` has 34 of them in its tool).
#[test]
fn an_operands_own_edge_stays() {
    let split = polygon(&[
        [0.0, 0.0],
        [5.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let own = splined(&split, |f| {
        on_y(f, 0.0) && f.bounding_box().unwrap().max().x < 6.0
    });
    let behind = slab([2.0, 8.0], [10.0, 15.0]);
    for (a, b) in [(&own, &behind), (&behind, &own)] {
        let u = run(a, b, BooleanOp::Union);
        // The patch, apart, is a rectangle: written as its own plane (PF4669).
        assert_eq!(splines(&u), 0);
        assert_eq!(u.faces().filter(|f| on_y(*f, 0.0)).count(), 2);
        near(volume(&u), 1300.0, 1e-8);
    }
}

/// A pyramid on the square of side 10 at `z = 10`, its apex over the middle of the side
/// `y = 0`. The upright wall is a patch whose net closes to a point at the apex, with the
/// collapsed edge that needs; the rest are planes.
fn pyramid() -> Brep {
    let c = [
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
        [5.0, 0.0, 20.0],
    ];
    let at = |i: usize| Point3::from(c[i]);
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let ends = [
        [0, 1],
        [1, 2],
        [2, 3],
        [3, 0],
        [0, 4],
        [1, 4],
        [2, 4],
        [3, 4],
    ];
    let edges = ends
        .iter()
        .map(|&[a, b]| SplineEdge {
            curve: Curve::Line(Line::new(at(a), at(b) - at(a)).unwrap()),
            interval: unit,
            ends: [a, b],
            accuracy: None,
        })
        .collect();
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let flat = |[i, j, k]: [usize; 3], lp: Vec<(usize, Sense)>| SplineFace {
        surface: Surface::Plane(Plane::new(
            Frame::new(at(i), (at(j) - at(i)).cross(at(k) - at(i)), at(j) - at(i)).unwrap(),
        )),
        front: f,
        loops: vec![lp],
        pcurves: Vec::new(),
    };
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, vec![c[0], c[4], c[1], c[4]]).unwrap();
    let wall = SplineFace {
        surface: Surface::Nurbs(Arc::new(
            NurbsSurface::new(line(), line(), net, None).unwrap(),
        )),
        front: f,
        loops: vec![vec![(0, f), (5, f), (8, r), (4, r)]],
        pcurves: vec![SplinePcurve {
            edge: 8,
            sense: r,
            pcurve: Curve2::Line(Line2::new(p(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap()),
            interval: unit,
        }],
    };
    let body = SplineBody {
        points: (0..5).map(at).collect(),
        edges,
        collapsed: vec![4],
        faces: vec![
            wall,
            flat([1, 2, 4], vec![(1, f), (6, f), (5, r)]),
            flat([2, 3, 4], vec![(2, f), (7, f), (6, r)]),
            flat([3, 0, 4], vec![(3, f), (4, f), (7, r)]),
            flat([0, 3, 2], vec![(3, r), (2, r), (1, r), (0, r)]),
        ],
        kind: BodyKind::Solid,
    };
    let doc = Document::default();
    spline_body(&body, &PlainCx::new().cx(&doc)).unwrap().body
}

/// The pyramid on a cube, its upright wall flush with the cube's: one five-sided plane face,
/// which has no pole, so the collapsed edge at the apex goes.
#[test]
fn a_patch_closed_to_a_tip_leaves_no_collapsed_edge() {
    let (cube, top) = (slab([0.0, 10.0], [0.0, 10.0]), pyramid());
    assert_eq!(splines(&top), 1);
    for (a, b) in [(&cube, &top), (&top, &cube)] {
        let u = run(a, b, BooleanOp::Union);
        // The cube's bottom and three walls, the pyramid's three leaning walls, the front.
        // Euler: 9 vertices, 8 faces, 15 edges.
        assert_eq!(counts(&u), [8, 15, 9]);
        assert_eq!(splines(&u), 0);
        near(volume(&u), 1000.0 + 1000.0 / 3.0, 1e-8);
    }
}

/// `body` with its face on `y = at` held on a net of degree 2 both ways of its own plane, every
/// weight `w` but the middle one, half that.
fn weighed(body: &Brep, at: f64, w: f64) -> Brep {
    let f = body.faces().find(|f| on_y(*f, at)).unwrap();
    let uv = f.uv_box().unwrap();
    let line = |lo: f64, hi: f64| KnotVector::new(2, [[lo; 3], [hi; 3]].concat()).unwrap();
    let (u, v) = ([uv.x_min(), uv.x_max()], [uv.y_min(), uv.y_max()]);
    let three = |[lo, hi]: [f64; 2]| [lo, 0.5 * (lo + hi), hi];
    let points = three(u)
        .iter()
        .flat_map(|&u| three(v).map(|v| f.surface().point(p(u, v))))
        .map(|q| [q.x, q.y, q.z])
        .collect();
    let mut weights = vec![w; 9];
    weights[4] = 0.5 * w;
    let net = NurbsSurface::new(
        line(u[0], u[1]),
        line(v[0], v[1]),
        Net::new(3, 3, points).unwrap(),
        Some(Net::new(3, 3, weights).unwrap()),
    )
    .unwrap();
    let id = f.id();
    let mut draft = body.clone().into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    draft.finish(&Document::default()).unwrap().0
}

/// A flat patch with weights, its stored products rounded in their last bit (row PF9014), is one
/// face with the plane beside it, and one plane with the patch of a block set against it.
#[test]
fn a_flat_patch_with_weights_is_its_plane() {
    let c = 1.1;
    let (l, r) = (slab([0.0, 10.0], [c, 10.0]), slab([10.0, 20.0], [c, 10.0]));
    let (low, high) = (slab([0.0, 10.0], [0.0, c]), slab([0.0, 10.0], [c, 10.0]));
    let high = splined(&high, |f| on_y(f, c));
    for w in [0.7, 1.0, 3e-9] {
        let (l, low) = (weighed(&l, c, w), weighed(&low, c, w));
        for (a, b) in [(&l, &r), (&r, &l)] {
            let u = run(a, b, BooleanOp::Union);
            assert_eq!(counts(&u), [6, 12, 8], "beside, weight {w}");
            assert_eq!(splines(&u), 0, "the plane stays");
            near(volume(&u), 1780.0, 1e-8);
        }
        for (a, b) in [(&low, &high), (&high, &low)] {
            let u = run(a, b, BooleanOp::Union);
            assert_eq!(counts(&u), [6, 12, 8], "against, weight {w}");
            near(volume(&u), 1000.0, 1e-8);
        }
    }
}

/// `body`, 10 by 10 by 10 from the origin, with its face on `y = 0` held on a net that stops `to` of its
/// last spans, `3 * 2^-24` each, short of `x = 10`. The face's four sides are in the plane and the net
/// is on its knots to under `1e-5`. `t` spans past them it stands `7e-9 lift t (to - t)^2 / 2` off in the
/// middle: in the plane at both ends, farthest off at a third of the way. Every weight is `w`, but the
/// second row's middle one, `uneven` of that.
fn run_on(body: &Brep, to: f64, lift: f64, weights: Option<(f64, f64)>) -> Brep {
    let h = 3.0 * fmath::powi(2.0, -24);
    let a = 10.0 - to * h;
    let (b, c) = (a - 2.0 * h, a - h);
    let knots = |runs: &[(f64, usize)]| {
        runs.iter()
            .flat_map(|&(x, n)| std::iter::repeat_n(x, n))
            .collect::<Vec<_>>()
    };
    let us = KnotVector::new(3, knots(&[(0.0, 4), (b, 3), (c, 3), (a, 4)])).unwrap();
    let vs = KnotVector::new(2, knots(&[(0.0, 3), (10.0, 3)])).unwrap();
    // `t (to - t)^2` on the last span, `t` from -1 to 0, by its values and slopes there, and the span
    // before it from the plane to that value and slope
    let start = -(to + 1.0) * (to + 1.0);
    let third = ((to + 1.0) * (to + 1.0) + 2.0 * (to + 1.0)) / 3.0;
    let heights = [start - third, start, start + third, -to * to / 3.0, 0.0];
    let heights = [0.0; 5].into_iter().chain(heights);
    let rows = [0.0, b / 3.0, 2.0 * b / 3.0, b]
        .into_iter()
        .chain([5.0, 4.0, 3.0, 2.0, 1.0, 0.0].map(|n| a - n * h / 3.0));
    let points = rows
        .zip(heights)
        .flat_map(|(x, y)| [[x, 0.0, 0.0], [x, 7e-9 * lift * y, 5.0], [x, 0.0, 10.0]])
        .collect();
    let weights = weights.map(|(w, uneven)| {
        let mut all = vec![w; 30];
        all[4] = uneven * w;
        Net::new(10, 3, all).unwrap()
    });
    let net = NurbsSurface::new(us, vs, Net::new(10, 3, points).unwrap(), weights).unwrap();
    let f = body.faces().find(|f| on_y(*f, 0.0)).unwrap().id();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    draft.finish(&Document::default()).unwrap().0
}

/// t2 1303D: a net in the plane beside it over its own knots, on a face that runs on past them, is
/// one face with the plane only where it stays in it. Run on 30 spans it stands `1.4e-5` off after 10 and
/// stays a face of its own; a tenth of that is in the plane to the zone. Run on 10 spans it stands at
/// most `5.2e-7` off, but steeply at its last knot, `1.8e-6` from the shared edge: one operand order
/// reads the normal there and keeps the net, the other merges, and both are the shape to the zone.
#[test]
fn a_patch_that_leaves_the_plane_past_its_knots_stays_apart() {
    let (l, r) = (
        slab([0.0, 10.0], [0.0, 10.0]),
        slab([10.0, 20.0], [0.0, 10.0]),
    );
    for weights in [None, Some((1.0, 1.0)), Some((1.0, 0.9)), Some((0.7, 0.9))] {
        for (to, lift, off) in [
            (30.0, 1.0, 1.4e-5),
            (30.0, 0.1, 1.4e-6),
            (30.0, 0.0, 0.0),
            (10.0, 1.0, 1.4e-5 / 27.0),
            (10.0, 0.0, 0.0),
        ] {
            let l = run_on(&l, to, lift, weights);
            let f = l.faces().find(|f| on_y(*f, 0.0)).unwrap();
            let farthest = p(10.0 - to * 2.0 * fmath::powi(2.0, -24), 5.0);
            near(f.surface().point(farthest).y, off, 1e-14);
            let apart = off > 1e-5;
            for (a, b) in [(&l, &r), (&r, &l)] {
                let u = run(a, b, BooleanOp::Union);
                if to > 10.0 || lift == 0.0 {
                    let want = if apart { [7, 15, 10] } else { [6, 12, 8] };
                    assert_eq!(counts(&u), want, "{weights:?}, {to} spans on, lift {lift}");
                    assert_eq!(splines(&u), usize::from(apart));
                }
                // `scx_mass::volume` refuses the run-on net with uneven weights in the operand
                // already (`IntegrandNotFinite`), so where that net stays the union has none either
                if !apart || weights.is_none_or(|(_, uneven)| uneven >= 1.0) {
                    near(volume(&u), 2000.0, 1e-8);
                }
            }
        }
    }
}
