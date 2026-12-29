// Written for solidcorex. Apache-2.0.
//! Row PF9587: a boss on a cube whose top is cut into pieces by lines drawn round the boss (two
//! squares), the boss's foot rounded over the lines. The lines part the top's faces and nothing
//! else, so the solid is the uncut cube's, whose round adds `2 pi (R + c) A` (Pappus: the
//! section's area `A = r^2 (1 - pi/4)`, its centroid `c = r (10 - 3 pi) / (3 (4 - pi))` off the
//! wall), and what the round leaves of the lines is still there.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};
use scx_testkit::bodies::made;

use crate::sc::{extrude_xy, polygon};

const BOSS: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn frame(o: [f64; 3]) -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn edges(body: &Brep, keep: impl Fn(&Curve, Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => keep(curve, curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The cube of 20 on `z = 0`, the boss 10 high on its top.
fn cube() -> Brep {
    let doc = Document::default();
    let block = made::block(&frame([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc).unwrap();
    let boss = made::cylinder(&frame([0.0, 0.0, 20.0]), mm(BOSS), mm(10.0), &doc).unwrap();
    with_cx(Proofs::Prove, |cx| {
        boolean(&block.body, &boss.body, BooleanOp::Union, cx)
    })
    .unwrap()
    .body
}

/// The faces of the cube's top.
fn tops(body: &Brep) -> Vec<FaceId> {
    level_with(body, 20.0)
}

/// `body` with the squares of half-widths `halves` about the axis drawn on its top.
fn drawn(body: &Brep, halves: &[f64]) -> Brep {
    let mut cuts = Vec::new();
    for h in halves {
        let c = [[-h, -h], [*h, -h], [*h, *h], [-h, *h]].map(|[x, y]| Point3::new(x, y, 20.0));
        for i in 0..4 {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            let over = Extent1d::new(0.0, (b - a).length()).unwrap();
            let line = Line::new(a, (b - a) * (1.0 / (b - a).length())).unwrap();
            cuts.push(Cut::over(Curve::Line(line), over));
        }
    }
    let &[top] = tops(body).as_slice() else {
        panic!("one top");
    };
    with_cx(Proofs::Prove, |cx| imprint_curves(body, top, &cuts, cx))
        .unwrap()
        .done
        .body
}

/// The contact is the circle of radius `6 + r`. Squares of half-widths 6.5 and 8.5, whose corners
/// lie 9.192 and 12.021 off the axis: at 1 it crosses the inner square alone, whose corners are
/// left, and at 3 both: the inner square's corners are left, the ring between the squares falls into
/// four, and with the top outside, 9 faces. At 3.5 it is past the whole inner square: 5.
#[test]
fn a_foot_round_over_lines_drawn_on_its_floor_is_the_uncut_floors() {
    let cube = cube();
    let cut = drawn(&cube, &[6.5, 8.5]);
    assert_eq!(tops(&cut).len(), 3);
    let foot = edges(&cut, |c, m| {
        matches!(c, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
            && (m.z - 20.0).abs() < 1e-9
    });
    let mut failed = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (r, pieces) in [(1.0, 6), (3.0, 9), (3.5, 5)] {
            let ask = BlendAsk {
                edges: foot.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let made = with_cx(proofs, |cx| {
                blend_with(&cut, &[ask], &BlendOptions::default(), cx)
            });
            let body = match made {
                Ok(b) => b.done.body,
                Err(e) => {
                    failed.push(format!("{proofs:?} {r}: {e}"));
                    continue;
                }
            };
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&body, cx, Scope::Full).unwrap().class
            });
            let centroid = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
            let ring = 2.0 * PI * (BOSS + centroid) * r * r * (1.0 - PI / 4.0);
            let (v, want) = (vol(&body), 8000.0 + PI * BOSS * BOSS * 10.0 + ring);
            let found = tops(&body).len();
            if class != Class::Solid || (v - want).abs() > 1e-6 || found != pieces {
                failed.push(format!(
                    "{proofs:?} {r}: {class:?}, {v} for {want}, {found} top faces for {pieces}"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// A foot whose band leaves the floor in two pieces, over two lines that cross: a plate 40 x 12, a
/// boss of radius 4 in its middle, its foot rounded 4, so the band (radius 8) runs out over both
/// long sides. `y = 5` goes on over the band into both pieces, `x = 7` meets the right one alone, in
/// two stretches either side of the band. The left piece is parted in 2, the right one in 5: the
/// strip past `y = 5` in two, the corner below, the piece between the band and the lines, and the
/// rest. The volume is the uncut plate's: the circle of radius `rho` is on the plate over four times
/// `asin(6 / rho)`.
#[test]
fn a_line_over_both_pieces_of_a_floor_and_one_over_a_single_piece_are_put_back() {
    let doc = Document::default();
    let block = made::block(
        &frame([-20.0, -6.0, 10.0]),
        [40.0, 12.0, 10.0].map(mm),
        &doc,
    )
    .unwrap();
    let boss = made::cylinder(&frame([0.0, 0.0, 20.0]), mm(4.0), mm(10.0), &doc).unwrap();
    let plate = with_cx(Proofs::Prove, |cx| {
        boolean(&block.body, &boss.body, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let &[top] = tops(&plate).as_slice() else {
        panic!("one top");
    };
    let line = |a: [f64; 2], b: [f64; 2]| {
        let [a, b] = [a, b].map(|p| Point3::new(p[0], p[1], 20.0));
        let line = Line::new(a, (b - a) * (1.0 / (b - a).length())).unwrap();
        Cut::over(
            Curve::Line(line),
            Extent1d::new(0.0, (b - a).length()).unwrap(),
        )
    };
    let lines = [
        line([-20.0, 5.0], [20.0, 5.0]),
        line([7.0, -6.0], [7.0, 6.0]),
    ];
    let cut = with_cx(Proofs::Prove, |cx| imprint_curves(&plate, top, &lines, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(tops(&cut).len(), 4);
    let foot = |body: &Brep| {
        edges(body, |c, m| {
            matches!(c, Curve::Circle(c) if (c.radius().mm() - 4.0).abs() < 1e-9)
                && (m.z - 20.0).abs() < 1e-9
        })
    };
    // Simpson over `rho = a + (b - a) sin^2 u`, smooth at the roots at its ends
    let piece = |a: f64, b: f64| {
        let n = 400_u32;
        (0..=n)
            .map(|i| {
                let u = PI / 2.0 * f64::from(i) / f64::from(n);
                let rho = a + (b - a) * fmath::sin(u) * fmath::sin(u);
                let on = if rho <= 6.0 {
                    2.0 * PI
                } else {
                    4.0 * fmath::asin(6.0 / rho)
                };
                let high = 4.0 - (16.0 - (8.0 - rho) * (8.0 - rho)).max(0.0).sqrt();
                let weight = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i => f64::from(2 + 2 * (i % 2)),
                };
                weight * rho * on * high * (b - a) * fmath::sin(2.0 * u)
            })
            .sum::<f64>()
            * PI
            / 2.0
            / f64::from(3 * n)
    };
    let want = 4800.0 + 160.0 * PI + piece(4.0, 6.0) + piece(6.0, 8.0);
    let mut failed = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (name, body, pieces) in [("uncut", &plate, 2), ("cut", &cut, 7)] {
            let ask = BlendAsk {
                edges: foot(body),
                size: Size::Radius(mm(4.0)),
                section: Section::Circle,
            };
            let made = with_cx(proofs, |cx| {
                blend_with(body, &[ask], &BlendOptions::default(), cx)
            });
            let out = match made {
                Ok(b) => b.done.body,
                Err(e) => {
                    failed.push(format!("{proofs:?} {name}: {e}"));
                    continue;
                }
            };
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap().class
            });
            let (v, found) = (vol(&out), tops(&out).len());
            if class != Class::Solid || (v - want).abs() > 1e-6 || found != pieces {
                failed.push(format!(
                    "{proofs:?} {name}: {class:?}, {v} for {want}, {found} top faces for {pieces}"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// `body` with the rectangles of half-widths `halves` about the axis drawn on its top.
fn rectangles(body: &Brep, halves: &[[f64; 2]]) -> Brep {
    let mut cuts = Vec::new();
    for [h, k] in halves {
        let c = [[-h, -k], [*h, -k], [*h, *k], [-h, *k]].map(|[x, y]| Point3::new(x, y, 20.0));
        for i in 0..4 {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            let long = (b - a).length();
            let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
            cuts.push(Cut::over(
                Curve::Line(line),
                Extent1d::new(0.0, long).unwrap(),
            ));
        }
    }
    let &[top] = tops(body).as_slice() else {
        panic!("one top");
    };
    with_cx(Proofs::Prove, |cx| imprint_curves(body, top, &cuts, cx))
        .unwrap()
        .done
        .body
}

/// The cube with a straight boss of `outline` 10 high on its top.
fn cube_with(outline: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let block = made::block(&frame([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc).unwrap();
    let boss = extrude_xy(outline, vec![], 20.0, 30.0);
    with_cx(Proofs::Prove, |cx| {
        boolean(&block.body, &boss, BooleanOp::Union, cx)
    })
    .unwrap()
    .body
}

/// Rows PF10768, PF10769, PF10770: feet that are no circle, over drawn lines. Every edge of the
/// foot is rounded, so the ball goes once round the outline whether it bends or turns corners, and
/// the round adds `A (L + 2 pi c)`, `L` the outline's length.
///
/// - A square of 12, a square of 17 drawn round it. At 0.5 the line is out of all reach and keeps
///   its edges. At 1 the round ends at 7, short of the line, which is whole (the top is parted
///   in 2). At 3 it ends at 9 along the sides and leaves the line's corners, 3.536 off the
///   foot's: 4 and the outside.
/// - A triangle in the circle of radius 6, the square of 12 drawn, which touches its corner at
///   (0, 6), and the square of 16. At 1 the round runs over the inner square at that corner and,
///   6.196 off the axis, at the other two: 3 pieces of it are left, the ring between, the outside.
/// - An ellipse of 3 and 6, the rectangle that touches it in four points drawn. At 1 its four
///   corners are left, and the outside. At 3 those corners, less than 2 off the ellipse,
///   are gone too.
#[test]
fn a_foot_that_is_no_circle_goes_over_drawn_lines_as_over_the_uncut_floor() {
    let far = 3.0 * 3.0_f64.sqrt();
    let quarter = |start: [f64; 2], end: [f64; 2]| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(0.0, 6.0),
        ratio: 0.5,
        start: Point2::new(start[0], start[1]),
        end: Point2::new(end[0], end[1]),
        sense: Sense::Forward,
    };
    let oval = [[3.0, 0.0], [0.0, 6.0], [-3.0, 0.0], [0.0, -6.0]];
    // the ellipse's length: equal steps of its angle, exact to rounding as it closes
    let step = 2.0 * PI / 64.0;
    let round_the_oval: f64 = (0..64_u32)
        .map(|i| f64::from(i) * step)
        .map(|t| fmath::hypot(3.0 * fmath::sin(t), 6.0 * fmath::cos(t)) * step)
        .sum();
    let square = polygon(&[[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]]);
    let triangle = polygon(&[[0.0, 6.0], [-far, -3.0], [far, -3.0]]);
    let ellipse = (0..4)
        .map(|i| quarter(oval[i], oval[(i + 1) % 4]))
        .collect();
    let feet = [
        (
            "square",
            square,
            vec![[8.5, 8.5]],
            [144.0, 48.0],
            vec![(0.5, 2), (1.0, 2), (3.0, 5)],
        ),
        (
            "triangle",
            triangle,
            vec![[6.0, 6.0], [8.0, 8.0]],
            [9.0 * far, 6.0 * far],
            vec![(1.0, 5)],
        ),
        (
            "ellipse",
            ellipse,
            vec![[3.0, 6.0]],
            [18.0 * PI, round_the_oval],
            vec![(1.0, 5), (3.0, 1)],
        ),
    ];
    let mut failed = Vec::new();
    for (name, outline, lines, [area, length], sizes) in feet {
        let uncut = cube_with(outline);
        let cut = rectangles(&uncut, &lines);
        // the foot's edges: on the top, beside a wall
        let on_top = tops(&cut);
        let foot = |body: &Brep| -> Vec<EdgeId> {
            let on_top = tops(body);
            body.edges()
                .filter(|e| {
                    let level = |v: scx_brep::Vertex<'_>| (v.point().z - 20.0).abs() < 1e-9;
                    let on = e.fins().filter(|x| on_top.contains(&x.face)).count();
                    let p = e.start().point();
                    on == 1 && level(e.start()) && level(e.end()) && p.x.abs().max(p.y.abs()) < 9.9
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for &(r, pieces) in &sizes {
                let rounded = |body: &Brep| {
                    let ask = BlendAsk {
                        edges: foot(body),
                        size: Size::Radius(mm(r)),
                        section: Section::Circle,
                    };
                    with_cx(proofs, |cx| {
                        blend_with(body, &[ask], &BlendOptions::default(), cx)
                    })
                    .map(|b| b.done.body)
                };
                let bare = vol(&rounded(&uncut).unwrap());
                let body = match rounded(&cut) {
                    Ok(b) => b,
                    Err(e) => {
                        failed.push(format!("{name} {proofs:?} {r}: {e}"));
                        continue;
                    }
                };
                let class = with_cx(Proofs::Prove, |cx| {
                    scx_check::check(&body, cx, Scope::Full).unwrap().class
                });
                let centroid = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
                let adds = (length + 2.0 * PI * centroid) * r * r * (1.0 - PI / 4.0);
                let (v, want) = (vol(&body), 8000.0 + 10.0 * area + adds);
                let found = tops(&body).len();
                // the oval's round under Sample is itself 2.5e-5 short at 1 and 5.2e-5 at 3, lines or none
                let sampled = name == "ellipse" && proofs == Proofs::Sample;
                let near = if sampled { 3e-5 } else { 2e-6 } * r;
                let off = (v - want).abs() > near || (v - bare).abs() > 1e-8;
                if class != Class::Solid || off || found != pieces {
                    failed.push(format!(
                        "{name} {proofs:?} {r}: {class:?}, {v} for {want} and {bare} with no lines, {found} top faces for {pieces}"
                    ));
                }
                if name == "square" && r == 0.5 {
                    let drawn = |e: &EdgeId| {
                        cut.edge(*e)
                            .unwrap()
                            .fins()
                            .all(|x| on_top.contains(&x.face))
                    };
                    let lines: Vec<EdgeId> =
                        cut.edges().map(scx_brep::Edge::id).filter(drawn).collect();
                    assert_eq!(lines.len(), 4);
                    assert!(lines.iter().all(|&e| body.edge(e).is_some()), "{proofs:?}");
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The faces of `body` that lie at the height `z`.
fn level_with(body: &Brep, z: f64) -> Vec<FaceId> {
    body.faces()
        .filter(|f| {
            f.uses().all(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0]
                    .iter()
                    .all(|&s| (curve.point(interval.evaluate(s)).z - z).abs() < 1e-6),
                EdgeShape::Collapsed => false,
            })
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// Row PF10768: lines that start on the outline itself, so that its edges are in pieces, rounded 1.
///
/// - On the top, from the middle of one side of a square boss of 12 and from another side out to
///   the cube's edge: the top is parted in 2 by what is left of them. The round adds
///   `A (48 + 2 pi c)`, as on the uncut top.
/// - Across the floor of a square pocket of 12, 5 deep: 2 pieces. The pocket's section is inset by
///   `i = 1 - sin a` at the height `1 - cos a`, so the round fills `48 i - 4 i^2` there, which is
///   `48 (1 - pi / 4) - 4 (5 / 3 - pi / 2)` in all.
#[test]
fn lines_that_start_on_the_foot_are_drawn_on_from_the_round() {
    let doc = Document::default();
    let square = || polygon(&[[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]]);
    let block = made::block(&frame([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc).unwrap();
    let hole = extrude_xy(square(), vec![], 15.0, 25.0);
    let pocket = with_cx(Proofs::Prove, |cx| {
        boolean(&block.body, &hole, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let area = 1.0 - PI / 4.0;
    let centroid = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let cases = [
        (
            "boss",
            cube_with(square()),
            20.0,
            vec![[[6.0, 0.0], [10.0, 0.0]], [[-6.0, 3.0], [-10.0, 3.0]]],
            8000.0 + 1440.0 + area * (48.0 + 2.0 * PI * centroid),
        ),
        (
            "pocket",
            pocket,
            15.0,
            vec![[[-6.0, 1.0], [6.0, 1.0]]],
            8000.0 - 720.0 + 48.0 * area - 4.0 * (5.0 / 3.0 - PI / 2.0),
        ),
    ];
    let mut failed = Vec::new();
    for (name, uncut, z, lines, want) in cases {
        let cuts: Vec<Cut> = lines
            .iter()
            .map(|ends| {
                let [a, b] = ends.map(|[x, y]| Point3::new(x, y, z));
                let long = (b - a).length();
                let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
                Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap())
            })
            .collect();
        let &[floor] = level_with(&uncut, z).as_slice() else {
            panic!("one floor");
        };
        let cut = with_cx(Proofs::Prove, |cx| imprint_curves(&uncut, floor, &cuts, cx))
            .unwrap()
            .done
            .body;
        let floors = level_with(&cut, z);
        assert_eq!(floors.len(), 2, "{name}");
        let foot = edges(&cut, |_, m| {
            (m.z - z).abs() < 1e-9 && (m.x.abs().max(m.y.abs()) - 6.0).abs() < 1e-9
        });
        assert_eq!(foot.len(), 6, "{name}: four sides, two of them in two");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: foot.clone(),
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            };
            let made = with_cx(proofs, |cx| {
                blend_with(&cut, &[ask], &BlendOptions::default(), cx)
            });
            let body = match made {
                Ok(b) => b.done.body,
                Err(e) => {
                    failed.push(format!("{name} {proofs:?}: {e}"));
                    continue;
                }
            };
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&body, cx, Scope::Full).unwrap().class
            });
            let (v, found) = (vol(&body), level_with(&body, z).len());
            if class != Class::Solid || (v - want).abs() > 1e-6 || found != 2 {
                failed.push(format!(
                    "{name} {proofs:?}: {class:?}, {v} for {want}, {found} pieces for 2"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Any size a refusal names is built on the same drawing, lines and all, and the lines take no size away
/// that the bare foot has.
///
/// - The triangle over its two squares (`PF10769`): rounded 2.5 it is built as without them. At 5 the ball
///   runs off the cube all round, and no size is told either way. With its walls leaning in 5 degrees, as
///   the user drew it, 2.1 is built, and so is 2.5, where two rounds meet past the cube's edge
///   (`PF10771`).
/// - A square boss of 14, a square of 17 round it: at 3.5 the band leaves the cube's top, and a size under
///   3 is named.
/// - A square pocket of 12, 5 deep, a line across its floor: at 5.5 the ball is over the walls, and a size
///   under 5 is named.
#[test]
fn a_size_named_over_drawn_lines_builds_over_them() {
    let doc = Document::default();
    let far = 3.0 * 3.0_f64.sqrt();
    let square = |h: f64| polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]]);
    let triangle = cube_with(polygon(&[[0.0, 6.0], [-far, -3.0], [far, -3.0]]));
    let leaning = with_cx(Proofs::Prove, |cx| {
        let outline = polygon(&[[0.0, 6.0], [-far, -3.0], [far, -3.0]]);
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let taper = Taper::new(5.0_f64.to_radians(), Corner::Extend);
        let span = Span::new(mm(0.0), mm(10.0));
        let up = frame([0.0, 0.0, 20.0]);
        let boss = scx_taper::extrude(&region, &up, span, taper, cx).unwrap();
        let block = made::block(&frame([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc).unwrap();
        boolean(&block.body, &boss.body, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let boss = cube_with(square(7.0));
    let block = made::block(&frame([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc).unwrap();
    let hole = extrude_xy(square(6.0), vec![], 15.0, 25.0);
    let pocket = with_cx(Proofs::Prove, |cx| {
        boolean(&block.body, &hole, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    let &[floor] = level_with(&pocket, 15.0).as_slice() else {
        panic!("one floor");
    };
    let across = Line::new(Point3::new(-6.0, 1.0, 15.0), Vec3::X).unwrap();
    let across = Cut::over(Curve::Line(across), Extent1d::new(0.0, 12.0).unwrap());
    let split = with_cx(Proofs::Prove, |cx| {
        imprint_curves(&pocket, floor, &[across], cx)
    })
    .unwrap()
    .done
    .body;
    let cases = [
        (
            "triangle",
            rectangles(&triangle, &[[6.0, 6.0], [8.0, 8.0]]),
            triangle,
            20.0,
        ),
        (
            "leaning triangle",
            rectangles(&leaning, &[[6.0, 6.0], [8.0, 8.0]]),
            leaning,
            20.0,
        ),
        ("boss", rectangles(&boss, &[[8.5, 8.5]]), boss, 20.0),
        ("pocket", split, pocket, 15.0),
    ];
    for ((name, cut, bare, z), sizes) in cases.into_iter().zip([
        vec![(2.5, None), (5.0, Some(0.0))],
        vec![(2.1, None), (2.5, None)],
        vec![(3.5, Some(2.9))],
        vec![(5.5, Some(4.9))],
    ]) {
        let round = |body: &Brep, r: f64| {
            let on = level_with(body, z);
            let edges = body
                .edges()
                .filter(|e| {
                    let level =
                        |p: Point3| (p.z - z).abs() < 1e-9 && p.x.abs().max(p.y.abs()) < 9.9;
                    e.fins().filter(|x| on.contains(&x.face)).count() == 1
                        && level(e.start().point())
                        && level(e.end().point())
                })
                .map(scx_brep::Edge::id)
                .collect();
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            with_cx(Proofs::Sample, |cx| {
                blend_with(body, &[ask], &BlendOptions::default(), cx)
            })
            .map(|b| vol(&b.done.body))
        };
        for (r, least) in sizes {
            let (over, plain) = (round(&cut, r), round(&bare, r));
            match (over, plain, least) {
                (Ok(v), Ok(w), None) => assert!((v - w).abs() < 1e-8, "{name} {r}: {v} not {w}"),
                (Err(e), Err(_), Some(least)) => {
                    let fits = match e {
                        InsertError::TooLarge { fits, .. } => fits,
                        _ => 0.0,
                    };
                    assert!(fits >= least && fits < r, "{name} {r}: {fits}");
                    if fits > 0.0 {
                        let (v, w) = (round(&cut, fits).unwrap(), round(&bare, fits).unwrap());
                        assert!((v - w).abs() < 1e-8, "{name} {fits}: {v} not {w}");
                    }
                }
                (over, plain, _) => panic!("{name} {r}: {over:?}, and {plain:?} with no lines"),
            }
        }
    }
}

/// Lines of other shapes about the round foot of 6: a square of 13 with rounded corners, whose arcs and
/// lines run on smoothly into each other, and a line drawn in two pieces, one going on as the other. The
/// round of 1 ends at 7, past the square's sides, 6.5 off the axis, and leaves its corners.
#[test]
fn lines_that_run_on_into_each_other_are_drawn_back() {
    let cube = cube();
    let &[top] = tops(&cube).as_slice() else {
        panic!("one top");
    };
    let (h, r) = (6.5, 1.0);
    let k = h - r;
    let line = |a: [f64; 2], b: [f64; 2]| {
        let [a, b] = [a, b].map(|p| Point3::new(p[0], p[1], 20.0));
        let long = (b - a).length();
        let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
        Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap())
    };
    let arc = |x: f64, y: f64, from: f64| {
        let c = scx_curve::Circle::new(frame([x, y, 20.0]), mm(r), Sense::Forward).unwrap();
        let over = Extent1d::new(from, from + 0.5 * PI).unwrap();
        Cut::over(Curve::Circle(c), over)
    };
    let rounded = vec![
        line([-k, -h], [k, -h]),
        arc(k, -k, -0.5 * PI),
        line([h, -k], [h, k]),
        arc(k, k, 0.0),
        line([k, h], [-k, h]),
        arc(-k, k, 0.5 * PI),
        line([-h, k], [-h, -k]),
        arc(-k, -k, PI),
    ];
    let in_two = vec![
        line([-10.0, 6.7], [1.0, 6.7]),
        line([1.0, 6.7], [10.0, 6.7]),
    ];
    let centroid = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let want = 8000.0 + 360.0 * PI + 2.0 * PI * (BOSS + centroid) * (1.0 - PI / 4.0);
    for (name, cuts, pieces) in [("rounded", rounded, 5), ("in two", in_two, 2)] {
        let cut = with_cx(Proofs::Prove, |cx| imprint_curves(&cube, top, &cuts, cx))
            .unwrap()
            .done
            .body;
        assert_eq!(tops(&cut).len(), 2, "{name}");
        let ask = BlendAsk {
            edges: edges(&cut, |c, m| {
                matches!(c, Curve::Circle(c) if (c.radius().mm() - BOSS).abs() < 1e-9)
                    && (m.z - 20.0).abs() < 1e-9
            }),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let body = with_cx(Proofs::Prove, |cx| {
            blend_with(&cut, &[ask], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body;
        let class = with_cx(Proofs::Prove, |cx| {
            scx_check::check(&body, cx, Scope::Full).unwrap().class
        });
        let v = vol(&body);
        assert!(
            class == Class::Solid && (v - want).abs() < 1e-6,
            "{name}: {class:?} {v} for {want}"
        );
        assert_eq!(tops(&body).len(), pieces, "{name}");
    }
}

/// Rounds of three feet asked at once, each on a floor of its own in pieces: a boss under the cube, the one
/// on it, and one on that. Every floor's lines are out of the one blend, whatever the order of the picks,
/// each is drawn back on its own floor, and each round is as on the uncut floor.
#[test]
fn feet_on_floors_of_their_own_are_rounded_in_one_request() {
    let doc = Document::default();
    let disc = |z: f64, r: f64, h: f64| {
        made::cylinder(&frame([0.0, 0.0, z]), mm(r), mm(h), &doc)
            .unwrap()
            .body
    };
    let joined = |a: &Brep, b: &Brep| {
        with_cx(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    let square = |body: &Brep, z: f64, h: f64| {
        let c = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point3::new(x, y, z));
        let cuts: Vec<Cut> = (0..4)
            .map(|i| {
                let (a, b) = (c[i], c[(i + 1) % 4]);
                let line = Line::new(a, (b - a) * (0.5 / h)).unwrap();
                Cut::over(Curve::Line(line), Extent1d::new(0.0, 2.0 * h).unwrap())
            })
            .collect();
        let &[floor] = level_with(body, z).as_slice() else {
            panic!("one floor");
        };
        with_cx(Proofs::Prove, |cx| imprint_curves(body, floor, &cuts, cx))
            .unwrap()
            .done
            .body
    };
    let body = joined(
        &joined(&cube(), &disc(30.0, 2.0, 5.0)),
        &disc(-5.0, 4.0, 5.0),
    );
    // the foot's radius and height, and the half-width of the square about it
    let feet = [(BOSS, 20.0, 6.5), (2.0, 30.0, 2.5), (4.0, 0.0, 4.5)];
    let body = feet.iter().fold(body, |b, &(_, z, h)| square(&b, z, h));
    let foot = |i: usize| {
        let (r, z, _) = feet[i];
        edges(&body, |c, m| {
            matches!(c, Curve::Circle(c) if (c.radius().mm() - r).abs() < 1e-9)
                && (m.z - z).abs() < 1e-9
        })
    };
    let bare = 8000.0 + PI * (360.0 + 20.0 + 80.0);
    let c = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let rings: f64 = feet
        .iter()
        .map(|&(r, ..)| 2.0 * PI * (r + c) * (1.0 - PI / 4.0))
        .sum();
    for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
        for together in [true, false] {
            let ask = |edges: Vec<EdgeId>| BlendAsk {
                edges,
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            };
            let asks: Vec<BlendAsk> = if together {
                vec![ask(order.iter().flat_map(|&i| foot(i)).collect())]
            } else {
                order.iter().map(|&i| ask(foot(i))).collect()
            };
            let out = with_cx(Proofs::Prove, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx)
            })
            .unwrap()
            .done
            .body;
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap().class
            });
            assert_eq!(class, Class::Solid);
            let v = vol(&out);
            assert!((v - bare - rings).abs() < 1e-6, "{v} for {}", bare + rings);
            // the four corners of each square, and the floor outside it
            for (_, z, _) in feet {
                assert_eq!(level_with(&out, z).len(), 5, "{order:?} at {z}");
            }
        }
    }
}

/// What happens to a line's edge. The foot of a square boss of 12 rounded 1 has lines drawn beside it from
/// side to side of a plate of 60: one at 7.5, which the round's reach takes in and its band, ending at 7,
/// does not, and one at 20. The near one is whole on the result, as a new edge, the old one gone. The far
/// one is the edge it was, untouched. As a rectangle, with sides at 7.5 and 20, all four part the same two
/// faces: one merge takes them all, and they come back as four new edges.
#[test]
fn a_line_out_of_reach_keeps_its_edge_unless_it_parts_the_faces_a_near_one_does() {
    let doc = Document::default();
    let block = made::block(
        &frame([-30.0, -30.0, 10.0]),
        [60.0, 60.0, 10.0].map(mm),
        &doc,
    );
    let boss = polygon(&[[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]]);
    let boss = extrude_xy(boss, vec![], 20.0, 30.0);
    let plate = with_cx(Proofs::Prove, |cx| {
        boolean(&block.unwrap().body, &boss, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let &[top] = tops(&plate).as_slice() else {
        panic!("one top");
    };
    let line = |a: [f64; 2], b: [f64; 2]| {
        let [a, b] = [a, b].map(|p| Point3::new(p[0], p[1], 20.0));
        let long = (b - a).length();
        let line = Line::new(a, (b - a) * (1.0 / long)).unwrap();
        Cut::over(Curve::Line(line), Extent1d::new(0.0, long).unwrap())
    };
    let upright = |x: f64| line([x, -30.0], [x, 30.0]);
    let c = [[-20.0, -20.0], [7.5, -20.0], [7.5, 20.0], [-20.0, 20.0]];
    let round = (0..4).map(|i| line(c[i], c[(i + 1) % 4])).collect();
    // the lines' middles: the near one first
    let cases = [
        (
            vec![upright(7.5), upright(20.0)],
            vec![[7.5, 0.0], [20.0, 0.0]],
            1,
        ),
        (
            round,
            vec![[7.5, 0.0], [-20.0, 0.0], [-6.25, 20.0], [-6.25, -20.0]],
            4,
        ),
    ];
    for (lines, middles, go) in cases {
        let cut = with_cx(Proofs::Prove, |cx| imprint_curves(&plate, top, &lines, cx))
            .unwrap()
            .done
            .body;
        let at = |body: &Brep, m: [f64; 2]| {
            let m = Point3::new(m[0], m[1], 20.0);
            let &[e] = edges(body, |_, p| (p - m).length() < 1e-9).as_slice() else {
                panic!("one edge at {m:?}");
            };
            e
        };
        let on = tops(&cut);
        let foot = edges(&cut, |_, m| {
            (m.z - 20.0).abs() < 1e-9 && (m.x.abs().max(m.y.abs()) - 6.0).abs() < 1e-9
        });
        assert_eq!(foot.len(), 4);
        let ask = BlendAsk {
            edges: foot,
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let done = with_cx(Proofs::Prove, |cx| {
            blend_with(&cut, &[ask], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done;
        assert_eq!(tops(&done.body).len(), on.len());
        for (i, &m) in middles.iter().enumerate() {
            let (was, is) = (at(&cut, m), at(&done.body, m));
            let ends = |body: &Brep, e: EdgeId| {
                body.edge(e)
                    .unwrap()
                    .ends()
                    .map(|v| body.vertex(v).unwrap().point())
            };
            let (a, b) = (ends(&cut, was), ends(&done.body, is));
            let same = |a: Point3, b: Point3| (a - b).length() < 1e-9;
            assert!(same(a[0], b[0]) && same(a[1], b[1]) || same(a[0], b[1]) && same(a[1], b[0]));
            let changes = &done.changes.edges;
            if i < go {
                assert_ne!(was, is);
                assert!(changes.removed.contains(&was) && done.body.edge(was).is_none());
                assert!(changes.origins(is).is_some());
            } else {
                assert_eq!(was, is);
                assert!(!changes.removed.contains(&was) && changes.touch(is).is_none());
            }
        }
    }
}

/// The edges of the foot of the boss on the cube's top: beside one top face, off its rim.
fn foot_of(body: &Brep) -> Vec<EdgeId> {
    let on_top = tops(body);
    body.edges()
        .filter(|e| {
            let level = e.ends().iter().all(|&v| {
                let p = body.vertex(v).unwrap().point();
                (p.z - 20.0).abs() < 1e-9 && p.x.abs().max(p.y.abs()) < 9.9
            });
            level && e.fins().filter(|x| on_top.contains(&x.face)).count() == 1
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Rows PF10769, PF10854: the floor of a foot held as nets. The twin of the parted cube writes each
/// piece of its top as a net over its own box, so a drawn line stands between two nets of one plane,
/// no two of them equal. The square foot of 12 in the square of 17 at 0.5, 1 (its rounds run on over
/// the line) and 3 (they cross it), and the round foot, one closed edge, in the squares of 13 and 17 at
/// 1 and 3. As
/// built, and turned about a skew axis 100 off the origin, where the nets' points are rounded: the
/// solid is the uncut cube's and the top is parted as with planes. The round one's fill is traced on
/// nets and 3.1e-5 short of the closed form at 1, 1.1e-4 at 3, lines or none.
#[test]
fn a_foot_on_a_floor_of_nets_goes_over_drawn_lines_as_over_planes() {
    let square = polygon(&[[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]]);
    let parts = [
        (
            "square",
            cube_with(square.clone()),
            rectangles(&cube_with(square), &[[8.5, 8.5]]),
            [144.0, 48.0],
            vec![(0.5, 2), (1.0, 2), (3.0, 5)],
        ),
        (
            "round",
            cube(),
            drawn(&cube(), &[6.5, 8.5]),
            [PI * 36.0, 12.0 * PI],
            vec![(1.0, 6), (3.0, 9)],
        ),
    ];
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let turn = Affine::rotation(Point3::new(100.0, -40.0, 7.0), axis, 0.7).unwrap();
    let doc = Document::default();
    let mut failed = Vec::new();
    for (name, uncut, flat, [area, length], sizes) in parts {
        let on_top = tops(&flat);
        let foot = foot_of(&flat);
        // the uncut cube's twin at each size
        let bare = scx_bodyq::nurbs_twin(&uncut, &[]).unwrap().body;
        let rounded = |body: &Brep, foot: Vec<EdgeId>, proofs, r| {
            let ask = BlendAsk {
                edges: foot,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            with_cx(proofs, |cx| {
                blend_with(body, &[ask], &BlendOptions::default(), cx)
            })
        };
        let mut draft = flat.edit();
        draft.transform(&turn, &doc).unwrap();
        let turned = draft.finish(&doc).unwrap().0;
        for (place, body) in [("as built", &flat), ("turned", &turned)] {
            let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
            let nets: Vec<_> = on_top
                .iter()
                .map(|&f| twin.face(f).unwrap().surface())
                .collect();
            assert!(nets.iter().all(|s| matches!(s, Surface::Nurbs(_))));
            assert!(nets.windows(2).all(|s| s[0] != s[1]), "{name}: one net");
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for &(r, pieces) in &sizes {
                    let what = format!("{name} {place} {proofs:?} {r}");
                    let made = match rounded(&twin, foot.clone(), proofs, r) {
                        Ok(b) => b.done,
                        Err(e) => {
                            failed.push(format!("{what}: {e}"));
                            continue;
                        }
                    };
                    let class = with_cx(Proofs::Prove, |cx| {
                        scx_check::check(&made.body, cx, Scope::Full).unwrap().class
                    });
                    let centroid = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
                    let adds = (length + 2.0 * PI * centroid) * r * r * (1.0 - PI / 4.0);
                    let (v, want) = (vol(&made.body), 8000.0 + 10.0 * area + adds);
                    // what each piece became, once: merged ones became the same faces
                    let left: BTreeSet<FaceId> = on_top
                        .iter()
                        .flat_map(|&f| match made.changes.faces.split_of(f) {
                            Some(s) => s.pieces.clone(),
                            None => made
                                .body
                                .face(f)
                                .map(scx_brep::Face::id)
                                .into_iter()
                                .collect(),
                        })
                        .collect();
                    let found = left.len();
                    let bare = vol(&rounded(&bare, foot_of(&uncut), proofs, r)
                        .unwrap()
                        .done
                        .body);
                    let near = if name == "round" { 4e-5 } else { 2e-6 } * r;
                    let off = (v - want).abs() > near || (v - bare).abs() > 1e-8;
                    if class != Class::Solid || off || found != pieces {
                        failed.push(format!(
                            "{what}: {class:?}, {v} for {want} and {bare} with no lines, {found} top faces for {pieces}"
                        ));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
