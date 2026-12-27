// Written for solidcorex. Apache-2.0.
//! A round of 4 moved beside its two walls, each moved, leaned or left where it was (PF9428, from
//! PR #571). Where a wall cuts the moved round it crosses the end arcs twice; the round stands on
//! one side of its axis only, and the wall runs on to that one.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, PlainCx, Settings};
use scx_brep::{Brep, Document, FaceId, op::Scratch};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cosh, sinh, tanh};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3 as P, Vec3 as V};
use scx_offset::direct::replace_faces;
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const R: f64 = 4.0;

/// The section, in y and z: the round's axis at (6, 6), its walls at 10.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Shape {
    /// A block, one edge rounded: a quarter turn.
    Block,
    /// A drop, the walls running on to their corner: three quarters of a turn.
    Drop,
    /// The drop as a hole through a block of 40.
    Hole,
}

/// How far each wall stands inside the moved round at x = -10 and at x = 10; `None` leaves the
/// wall where it was.
type Depth = Option<[f64; 2]>;

#[derive(Debug, Clone, Copy)]
struct Case {
    shape: Shape,
    /// The round's move along z and y.
    by: [f64; 2],
    /// The top's and the side's depth.
    depth: [Depth; 2],
}

fn drop(way: Sense) -> Vec<Segment> {
    let p = Point2::new;
    let (corner, top, side) = (p(10., 10.), p(6., 10.), p(10., 6.));
    let (a, b) = if way == Sense::Forward {
        (top, side)
    } else {
        (side, top)
    };
    vec![
        Segment::line(corner, a),
        Segment::arc(p(6., 6.), a, b, way),
        Segment::line(b, corner),
    ]
}

fn body(shape: Shape, cx: &mut Cx<'_>) -> Brep {
    let p = Point2::new;
    let block = |h: f64| {
        let c = [p(-h, -h), p(h, -h), p(h, h), p(-h, h)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect()
    };
    let (outer, holes) = match shape {
        Shape::Block => (
            vec![
                Segment::line(p(-10., -10.), p(10., -10.)),
                Segment::line(p(10., -10.), p(10., 6.)),
                Segment::arc(p(6., 6.), p(10., 6.), p(6., 10.), Sense::Forward),
                Segment::line(p(6., 10.), p(-10., 10.)),
                Segment::line(p(-10., 10.), p(-10., -10.)),
            ],
            vec![],
        ),
        Shape::Drop => (drop(Sense::Forward), vec![]),
        Shape::Hole => (block(20.), vec![drop(Sense::Reversed)]),
    };
    let region = Region::new(outer, holes, cx.doc.resolution()).unwrap();
    let frame = Frame::new(P::new(-10., 0., 0.), V::X, V::Y).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(20.));
    scx_make::extrude(&region, &frame, span, cx).unwrap().body
}

/// How far the wall stands inside the round at `x`: a wall left alone by the round's own move.
fn depth(d: Depth, by: f64, x: f64) -> f64 {
    d.map_or(by, |[a, b]| a + (b - a) * (x + 10.) / 20.)
}

/// The area of the section, its walls `h` inside the round.
fn area(shape: Shape, by: [f64; 2], h: [f64; 2]) -> f64 {
    let [d, e] = h.map(|h| R - h);
    // the corner past the arc, between the two walls
    let half = |v: f64| (v * (R * R - v * v).max(0.).sqrt() + R * R * asin(v / R)) / 2.;
    let a = (R * R - d * d).max(0.).sqrt();
    let corner = d * (e - a) - (half(e) - half(a));
    let cap = |d: f64| R * R * acos(d / R) - d * (R * R - d * d).max(0.).sqrt();
    let drop = PI * R * R - cap(d) - cap(e) + corner;
    match shape {
        Shape::Block => (20. + by[0] - h[0]) * (20. + by[1] - h[1]) - corner,
        Shape::Drop => drop,
        Shape::Hole => 1600. - drop,
    }
}

/// The section's area summed along x by the tanh-sinh rule: the depth's root where a wall only
/// touches at an end costs it nothing.
fn truth(c: &Case) -> f64 {
    let step = 1. / 32.;
    (-120..=120)
        .map(|i| {
            let t = f64::from(i) * step;
            let u = FRAC_PI_2 * sinh(t);
            let weight = step * FRAC_PI_2 * cosh(t) / (cosh(u) * cosh(u));
            let x = 10. * tanh(u);
            let h = [0, 1].map(|k| depth(c.depth[k], c.by[k], x));
            10. * weight * area(c.shape, c.by, h)
        })
        .sum()
}

/// The faces of `body` to replace, each with its new surface.
fn request(body: &Brep, c: &Case) -> Vec<(FaceId, Surface)> {
    let by = V::Z * c.by[0] + V::Y * c.by[1];
    let shift = Affine::from_axes(V::X, V::Y, V::Z, P::ORIGIN + by);
    let mut with = Vec::new();
    for f in body.faces() {
        match f.surface() {
            Surface::Cylinder(_) => {
                with.push((f.id(), f.surface().transformed(&shift).unwrap().0));
            }
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                for (k, n) in [V::Z, V::Y].into_iter().enumerate() {
                    let on = (p.frame().origin() - P::ORIGIN).dot(z) * z.dot(n);
                    let Some([a, b]) = c.depth[k] else { continue };
                    if z.dot(n).abs() < 0.99 || (on - 10.).abs() > 1e-9 {
                        continue;
                    }
                    let at = P::new(-10., 0., 0.) + n * (10. + c.by[k] - a);
                    let lean = (n + V::X * ((b - a) / 20.)) * z.dot(n);
                    let frame = Frame::new(at, lean, V::X).unwrap();
                    with.push((f.id(), Surface::Plane(Plane::new(frame))));
                }
            }
            _ => {}
        }
    }
    with
}

/// Asked of `body`, whose faces have the ids of the plain one's, `case` gives a clean solid of the
/// true volume.
fn builds(body: &Brep, plain: &Brep, case: &Case, cx: &mut Cx<'_>) {
    let mut with = request(plain, case);
    assert_eq!(with.len(), 1 + case.depth.iter().flatten().count());
    check(body, case, &mut with, cx);
}

fn check(body: &Brep, case: &Case, with: &mut [(FaceId, Surface)], cx: &mut Cx<'_>) {
    for _ in 0..2 {
        with.reverse();
        let done = replace_faces(body, with, cx).unwrap_or_else(|e| panic!("{case:?}: {e:?}"));
        let check = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
        assert!(
            check.is_clean() && check.class == scx_check::Class::Solid,
            "{case:?}: {check:?}"
        );
        let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
        let acc = RelAccuracy::new(1e-11).unwrap();
        let v = volume(&done.body, acc, &mut s, &mut n, &Stop::new())
            .unwrap()
            .value;
        let want = truth(case);
        assert!((v - want).abs() < 1e-6, "{case:?}: {v} for {want}");
    }
}

const SHAPES: [Shape; 3] = [Shape::Block, Shape::Drop, Shape::Hole];

#[test]
fn a_wall_beside_a_moved_round_meets_it_on_the_rounds_side() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    let (even, lean) = (Some([0.1, 0.1]), Some([0.1, 0.5]));
    for shape in SHAPES {
        let plain = body(shape, cx);
        for (by, depth) in [
            ([0.1, 0.1], [None, None]),
            ([0.1, 0.1], [even, even]),
            ([0.1, 0.1], [even, None]),
            ([1., 1.], [lean, lean]),
            ([0.5, 0.5], [lean, None]),
            ([-0.5, -0.5], [lean, Some([0.5, 0.1])]),
            ([0., 0.], [lean, lean]),
            ([0., 0.], [Some([0.01, 1.5]), None]),
        ] {
            // a hole's round moved by itself takes the route that lifts a hole's walls out
            if shape != Shape::Hole || depth != [None, None] {
                builds(&plain, &plain, &Case { shape, by, depth }, cx);
            }
        }
    }
}

/// The wall touches the round at one end, and the other wall runs along it in a straight edge.
#[test]
fn a_wall_may_touch_the_moved_round_at_one_end() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for shape in SHAPES {
        let plain = body(shape, cx);
        for touch in [[0., 0.1], [0.5, 0.]] {
            for other in [None, Some([0.1, 0.1]), Some(touch)] {
                let depth = [Some(touch), other];
                let by = [0.1, 0.1];
                builds(&plain, &plain, &Case { shape, by, depth }, cx);
            }
        }
    }
}

/// Shear the *result* along the axis by x += y * k + z * l. This
/// leaves the cylinder and all standing side planes alone and preserves
/// volume, so the same integral holds with both ends oblique.
#[test]
fn the_ends_may_lean_where_the_wall_touches_the_round() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for shape in SHAPES {
        let plain = body(shape, cx);
        for [y, z] in [[0., -0.008], [0.02, -0.01], [0.01, 0.02]] {
            for touch in [[0., 0.1], [0.5, 0.]] {
                for other in [touch, [0.1, 0.1]] {
                    let case = Case {
                        shape,
                        by: [0.1, 0.1],
                        depth: [Some(touch), Some(other)],
                    };
                    let mut with = request(&plain, &case);
                    for f in plain.faces() {
                        if let Surface::Plane(p) = f.surface()
                            && p.frame().z().as_vec().x.abs() > 0.99
                        {
                            with.push((f.id(), f.surface().clone()));
                        }
                    }
                    // Plane points follow the shear, normals its inverse transpose.
                    for (_, surface) in &mut with {
                        if let Surface::Plane(p) = surface {
                            let o = p.frame().origin();
                            let n = p.frame().z().as_vec();
                            let normal = n - (V::Y * y + V::Z * z) * n.x;
                            let origin = o + V::X * (o.y * y + o.z * z);
                            let axis = if normal.x.abs() > 0.9 { V::Y } else { V::X };
                            *surface = Surface::Plane(Plane::new(
                                Frame::new(origin, normal, axis).unwrap(),
                            ));
                        }
                    }
                    check(&plain, &case, &mut with, cx);
                }
            }
        }
    }
}

/// The body on its NURBS nets: they touch along the same rulings.
#[test]
fn a_net_wall_beside_a_moved_round_meets_it_on_the_same_side() {
    let doc = Document::default();
    let mut scratch = PlainCx::new();
    let cx = &mut scratch.cx(&doc);
    for shape in SHAPES {
        let plain = body(shape, cx);
        let nets = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
        let (by, even) = ([0.1, 0.1], Some([0.1, 0.1]));
        builds(
            &nets,
            &plain,
            &Case {
                shape,
                by,
                depth: [even, even],
            },
            cx,
        );
    }
}

/// The round moved with the top past a side that stands, the side a net or the whole body on nets,
/// whether a net may be read as a plane or not (PF9483). Moved toward the side's far end the cut is
/// within its net. Moved the other way it lies past the net's end: a body, if there is one, is
/// right.
#[test]
fn a_standing_net_wall_meets_a_moved_round_on_the_same_side() {
    let doc = Document::default();
    for promotion_off in [false, true] {
        let settings = Settings::new().with_geometry_promotion_disabled(promotion_off);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for shape in SHAPES {
            let plain = body(shape, cx);
            let side = plain
                .faces()
                .find(|f| match f.surface() {
                    Surface::Plane(p) => {
                        p.frame().z().as_vec().dot(V::Y).abs() > 0.99
                            && (p.frame().origin().y - 10.).abs() < 1e-9
                    }
                    _ => false,
                })
                .unwrap()
                .id();
            let case = |by| Case {
                shape,
                by,
                depth: [Some([0., 0.]), None],
            };
            for nets in [
                scx_bodyq::nurbs_twin(&plain, &[]),
                scx_bodyq::nurbs_twin_of(&plain, &[side]),
            ] {
                let nets = nets.unwrap().body;
                // the block's side runs down from its round, the drop's up to its corner
                let far = if shape == Shape::Block { -0.1 } else { 0.1 };
                builds(&nets, &plain, &case([far, 0.1]), cx);
                let past = case([-far, 0.1]);
                if replace_faces(&nets, &request(&plain, &past), cx).is_ok() {
                    builds(&nets, &plain, &past, cx);
                }
            }
        }
    }
}
