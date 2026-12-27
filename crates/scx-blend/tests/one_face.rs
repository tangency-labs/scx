// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers of a wall that closes on itself at a sharp edge, the one face on both
//! sides of it (rows PF9583, PF9605): the upright edge itself, and the rims that turn at it.
//!
//! The outline is one cubic with poles (0, 0), (20, -h), (20, h), (0, 0), `h` = 17.3205080757
//! (its ends meet at 81.79 degrees), raised by 10. It is written in pieces cut at 0.3 and 0.6
//! and joined as one curve, so the wall is one face whose knots lie nowhere special.
//!
//! What is known without the kernel: the round of the upright edge is a prism, and its section
//! is found here from the cubic ([`tip_area`]). Each other blend is that of the same outline
//! drawn as two curves, whose wall is two faces; the solid is the same, so the blend is too.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, OneFaceError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve2, Line2};
use scx_make::{Span, Turn, cylinder, extrude_joined, revolve_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const H: f64 = 17.320_508_075_7;
const TALL: f64 = 10.0;

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

type Outline = (Vec<Segment>, Vec<bool>);

fn cubic(c: [Point2; 4]) -> Segment {
    Segment::Cubic {
        start: c[0],
        c1: c[1],
        c2: c[2],
        end: c[3],
    }
}

/// The drop cut at `cuts`, its pieces one curve or each its own, moved by `x`.
fn drop_outline(cuts: &[f64], one: bool, x: f64) -> Outline {
    let poles = [at(x, 0.0), at(x + 20.0, -H), at(x + 20.0, H), at(x, 0.0)];
    cut_outline(poles, cuts, one)
}

/// The cubic with poles `rest` cut at `cuts` (de Casteljau), its pieces one curve or each its own.
fn cut_outline(mut rest: [Point2; 4], cuts: &[f64], one: bool) -> Outline {
    let mut done = 0.0;
    let mut segs = Vec::new();
    for &t in cuts {
        let s = (t - done) / (1.0 - done);
        let mid = |a: Point2, b: Point2| at(a.x + s * (b.x - a.x), a.y + s * (b.y - a.y));
        let [a, b, c] = [0, 1, 2].map(|i| mid(rest[i], rest[i + 1]));
        let (d, e) = (mid(a, b), mid(b, c));
        let m = mid(d, e);
        segs.push(cubic([rest[0], a, d, m]));
        rest = [m, e, c, rest[3]];
        done = t;
    }
    segs.push(cubic(rest));
    let joins = (0..segs.len()).map(|i| i > 0 && one).collect();
    (segs, joins)
}

/// The drop, its wall one face or two.
fn drop_as(one: bool, x: f64) -> Outline {
    if one {
        drop_outline(&[0.3, 0.6], true, x)
    } else {
        drop_outline(&[0.5], false, x)
    }
}

/// `outer` with the hole `hole`, raised by [`TALL`].
fn raised(outer: Outline, hole: Option<Outline>) -> Brep {
    let doc = Document::default();
    let mut joins = vec![outer.1];
    let holes = hole
        .map(|(segs, j)| {
            joins.push(j);
            segs
        })
        .into_iter()
        .collect();
    let region = Region::new(outer.0, holes, doc.resolution()).unwrap();
    extrude_joined(
        &region,
        &joins,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(TALL)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// A block round the drop, the drop a hole through it.
fn holed(one: bool) -> Brep {
    let c = [
        at(-10.0, -15.0),
        at(30.0, -15.0),
        at(30.0, 15.0),
        at(-10.0, 15.0),
    ];
    let sides = (0..4)
        .map(|i| Segment::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    raised((sides, vec![false; 4]), Some(drop_as(one, 0.0)))
}

/// The spline edges at height `z`, or the upright one at the tip.
fn edges(body: &Brep, z: Option<f64>) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.mid());
            match z {
                None => m.x.abs() < 1e-9 && m.y.abs() < 1e-9,
                Some(z) => (m.z - z).abs() < 1e-9 && matches!(curve, scx_curve::Curve::Nurbs(_)),
            }
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn tip(body: &Brep) -> Vec<EdgeId> {
    edges(body, None)
}

fn top(body: &Brep) -> Vec<EdgeId> {
    edges(body, Some(TALL))
}

fn blended(body: &Brep, edges: &[EdgeId], size: Size) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    }];
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks, &mut cx)
}

fn round(r: f64) -> Size {
    Size::Radius(mm(r))
}

fn measure(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `body` checked in full, its volume and its faces counted.
fn sound(body: &Brep, what: &str) -> (f64, usize) {
    let doc = Document::default();
    let class = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid, "{what}");
    (measure(body), body.faces().count())
}

/// The blend of `pick` on `one`, a body with the wall one face, against the same on `two`, with
/// the wall two: one volume, to the certified nets' agreement, and one face fewer.
fn as_of_two(
    [one, two]: [&Brep; 2],
    pick: impl Fn(&Brep) -> Vec<EdgeId>,
    size: &Size,
    what: &str,
) -> Brep {
    let [a, b] = [one, two].map(|x| {
        blended(x, &pick(x), size.clone())
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .done
            .body
    });
    let ((va, fa), (vb, fb)) = (sound(&a, what), sound(&b, what));
    assert!((va - vb).abs() <= 5e-9 * vb, "{what}: {va} against {vb}");
    assert_eq!(fa + 1, fb, "{what}: the wall is one face again");
    a
}

/// The area between the drop's tip and the circle of radius `r` that touches both its sides. By
/// symmetry its centre is on the axis: the foot is where the point `r` in from the curve is, and
/// each half is the area under the curve less that under the arc.
fn tip_area(r: f64) -> f64 {
    let p = |t: f64| {
        (
            60.0 * t * (1.0 - t),
            3.0 * H * t * (1.0 - t) * (2.0 * t - 1.0),
        )
    };
    let d = |t: f64| {
        (
            60.0 * (1.0 - 2.0 * t),
            3.0 * H * (2.0 * t * (1.0 - t) - (1.0 - 2.0 * t) * (1.0 - 2.0 * t)),
        )
    };
    let centre = |t: f64| {
        let ((x, y), (dx, dy)) = (p(t), d(t));
        let n = fmath::hypot(dx, dy);
        (x - r * dy / n, y + r * dx / n)
    };
    // the curve's widest place, where a circle of radius 5 fills it, is at (1 - 1 / sqrt 3) / 2
    let (mut lo, mut hi) = (0.0, 0.5 * (1.0 - 1.0 / 3.0_f64.sqrt()));
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if centre(m).1 > 0.0 { lo = m } else { hi = m }
    }
    let (n, step) = (2000, lo / 2000.0);
    let under: f64 = (0..=n)
        .map(|i| {
            let t = step * f64::from(i);
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            -w * p(t).1 * d(t).0
        })
        .sum::<f64>()
        * step
        / 3.0;
    let turn = fmath::atan2(-p(lo).1, centre(lo).0 - p(lo).0);
    2.0 * under - r * r * (turn - fmath::sin(turn) * fmath::cos(turn))
}

/// PF9583: the upright edge rounded, from slight to nearly all the room there is (the widest
/// circle inside the drop has radius 5): the prism of the section found here.
#[test]
fn the_edge_a_wall_closes_at_is_rounded() {
    let body = raised(drop_as(true, 0.0), None);
    assert_eq!(body.faces().count(), 3, "one wall and two caps");
    let whole = measure(&body);
    for r in [0.1, 0.5, 2.0, 4.9] {
        let made = blended(&body, &tip(&body), round(r)).unwrap();
        assert!(made.done.report.warnings.is_empty(), "r {r}");
        assert_eq!(made.made.len(), 1);
        assert_eq!(made.made[0].edge(), tip(&body)[0], "the edge asked");
        let (v, faces) = sound(&made.done.body, "tip");
        let want = whole - TALL * tip_area(r);
        assert!((v - want).abs() <= 1e-8 * want, "r {r}: {v} against {want}");
        assert_eq!(faces, 4, "r {r}");
    }
}

/// PF9583 inward: the drop a hole through a block, so the round fills its corner.
#[test]
fn the_edge_a_hole_closes_at_is_filled() {
    let body = holed(true);
    let whole = measure(&body);
    for r in [0.5, 2.0] {
        let made = blended(&body, &tip(&body), round(r)).unwrap();
        let (v, faces) = sound(&made.done.body, "hole");
        let want = whole + TALL * tip_area(r);
        assert!((v - want).abs() <= 1e-8 * want, "r {r}: {v} against {want}");
        assert_eq!(faces, 8, "r {r}");
    }
    let two = holed(false);
    let _ = as_of_two([&body, &two], top, &round(0.5), "the hole's rim");
}

/// PF9605: the rims alone, together and with the upright edge. The pin's volumes for the same
/// prism (its top rim alone, both rims) are the two-faced wall's.
#[test]
fn rims_that_turn_where_the_wall_closes_are_blended() {
    let one = raised(drop_as(true, 0.0), None);
    let two = raised(drop_as(false, 0.0), None);
    let both = |b: &Brep| [top(b), edges(b, Some(0.0))].concat();
    let corner = |b: &Brep| [tip(b), top(b)].concat();
    let all = |b: &Brep| [tip(b), both(b)].concat();
    let made = as_of_two([&one, &two], top, &round(0.5), "top");
    assert!((measure(&made) - 1_037.198_013_619).abs() < 1e-6);
    let made = as_of_two([&one, &two], both, &round(0.1), "both rims");
    assert!((measure(&made) - 1_039.065_245_656).abs() < 1e-6);
    let _ = as_of_two([&one, &two], corner, &round(0.5), "tip and top");
    let _ = as_of_two([&one, &two], all, &round(0.5), "all three");
    let cut = |a: f64| Size::Chamfer(Chamfer::Equal(mm(a)));
    let _ = as_of_two([&one, &two], corner, &cut(0.5), "chamfers");
}

/// A chamfer with two distances measures each on its own side of the edge: on the rim along the
/// wall, whichever piece of it, and on the upright edge the two ways round are mirror images.
#[test]
fn two_distances_are_measured_beside_each_edge() {
    let one = raised(drop_as(true, 0.0), None);
    let two = raised(drop_as(false, 0.0), None);
    let along = |body: &Brep, wall: bool, first: f64, second: f64| {
        let along = body
            .edge(top(body)[0])
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|&f| tip_faces(body).contains(&f) == wall)
            .unwrap();
        Size::Chamfer(Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along,
        })
    };
    let v = |body: &Brep, pick: &[EdgeId], size: Size| {
        measure(&blended(body, pick, size).unwrap().done.body)
    };
    let near = |a: f64, b: f64| assert!((a - b).abs() <= 1e-8 * b, "{a} against {b}");
    let deep = v(&one, &top(&one), along(&one, true, 2.0, 1.0));
    let wide = v(&one, &top(&one), along(&one, true, 1.0, 2.0));
    near(deep, v(&two, &top(&two), along(&two, false, 1.0, 2.0)));
    near(wide, v(&two, &top(&two), along(&two, false, 2.0, 1.0)));
    let left = v(&one, &tip(&one), along(&one, true, 2.0, 1.0));
    let right = v(&one, &tip(&one), along(&one, true, 1.0, 2.0));
    near(left, right);
    near(left, v(&two, &tip(&two), along(&two, true, 2.0, 1.0)));
}

/// The faces beside the upright edge.
fn tip_faces(body: &Brep) -> Vec<scx_brep::FaceId> {
    let e = body.edge(tip(body)[0]).unwrap();
    e.fins().map(|f| f.face).collect()
}

/// A round outline, ten in radius, whose wall closes `2 d` degrees short of smooth, in four
/// cubics that are one curve or each its own.
fn blunt(d: f64, one: bool) -> Brep {
    let k = 5.522_847_498_307_936;
    let (s, c) = (
        k * fmath::sin(d.to_radians()),
        k * fmath::cos(d.to_radians()),
    );
    let segs = [
        [
            at(0.0, 0.0),
            at(s, -c),
            at(10.0 - k, -10.0),
            at(10.0, -10.0),
        ],
        [
            at(10.0, -10.0),
            at(10.0 + k, -10.0),
            at(20.0, -k),
            at(20.0, 0.0),
        ],
        [
            at(20.0, 0.0),
            at(20.0, k),
            at(10.0 + k, 10.0),
            at(10.0, 10.0),
        ],
        [at(10.0, 10.0), at(10.0 - k, 10.0), at(s, c), at(0.0, 0.0)],
    ]
    .map(cubic)
    .to_vec();
    raised((segs, (0..4).map(|i| i > 0 && one).collect()), None)
}

/// A very blunt edge is still an edge, and its rim turns there; where the wall closes smoothly
/// there is none to round, and the rim runs on through.
#[test]
fn a_blunt_closing_edge_is_an_edge_until_it_is_smooth() {
    for d in [4.0, 0.01] {
        let [one, four] = [true, false].map(|one| blunt(d, one));
        for (what, pick) in [("tip", tip as fn(&Brep) -> Vec<EdgeId>), ("top", top)] {
            let v = [&one, &four].map(|b| {
                let made = blended(b, &pick(b), round(1.0)).unwrap();
                sound(&made.done.body, what).0
            });
            assert!((v[0] - v[1]).abs() <= 5e-9 * v[1], "{d} {what}: {v:?}");
        }
    }
    let smooth = blunt(0.0, true);
    let refused = blended(&smooth, &tip(&smooth), round(1.0)).unwrap_err();
    assert!(
        refused.to_string().contains("smooth across the edge"),
        "{refused}"
    );
    let made = blended(&smooth, &top(&smooth), round(1.0)).unwrap();
    let _ = sound(&made.done.body, "smooth rim");
}

/// The drop turned about an axis 30 from its tip, all the way round and part of it: the wall is
/// one turned face that closes on itself along a circle, and in the whole ring on its seam too.
#[test]
fn a_ring_that_closes_on_a_circle_is_rounded_there() {
    let doc = Document::default();
    for turn in [Turn::Full, Turn::Partial { from: 0.0, to: 1.5 }] {
        let ring = |one: bool| {
            let (segs, joins) = drop_as(one, 30.0);
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            let mut cx = PlainCx::new();
            revolve_joined(&region, &[joins], &Frame::WORLD, turn, &mut cx.cx(&doc))
                .unwrap()
                .body
        };
        let inner = |body: &Brep| -> Vec<EdgeId> {
            let axis = Frame::WORLD.y().as_vec();
            let on = |p: Vec3| {
                let up = p.dot(axis);
                up.abs() < 1e-6 && ((p - axis * up).length() - 30.0).abs() < 1e-6
            };
            body.edges()
                .filter(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        on(curve.point(interval.min()).to_vec())
                            && on(curve.point(interval.mid()).to_vec())
                    }
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        let _ = as_of_two([&ring(true), &ring(false)], inner, &round(2.0), "ring");
    }
}

/// The body made is an ordinary one: saved, read back and rounded again, tip first and then the
/// rim that now runs round it smoothly, as with the wall two faces.
#[test]
fn a_rounded_closing_edge_is_saved_and_rounded_on() {
    let doc = Document::default();
    let rim = |body: &Brep| -> Vec<EdgeId> {
        body.edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()).z - TALL).abs() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let [one, two] = [true, false].map(|one| {
        let body = raised(drop_as(one, 0.0), None);
        let first = blended(&body, &tip(&body), round(0.5)).unwrap().done.body;
        let text = scx_record::write_text(&first).unwrap();
        let again = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
        assert!((measure(&again) - measure(&first)).abs() <= 1e-9);
        again
    });
    let v = [&one, &two].map(|b| {
        let made = blended(b, &rim(b), round(0.3)).unwrap().done.body;
        sound(&made, "rounded on").0
    });
    assert!((v[0] - v[1]).abs() <= 5e-9 * v[1], "{v:?}");
}

/// A wall with a bore through it that comes within half a thousandth of its radius of the place
/// the wall is parted first, from the far side: the line there cuts a sliver off the bore's
/// mouth, between any two of a few samples of it. The line is not taken, another is, and the
/// body is that of the wall drawn as two curves, which part elsewhere.
#[test]
fn a_bore_beside_the_line_is_not_cut() {
    let doc = Document::default();
    for spin in 0..2 {
        let bored = |one: bool| {
            let cuts: &[f64] = if one { &[0.3, 0.6] } else { &[0.45] };
            let body = raised(drop_outline(cuts, one, 0.0), None);
            let (r, turn) = (1.0, f64::from(spin) * 0.05);
            let across = Vec3::new(0.0, fmath::cos(turn), fmath::sin(turn));
            let o = Point3::new(12.0, r * (1.0 - 5e-4), 5.0);
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let frame = Frame::new(o, Vec3::X, across).unwrap();
            let tool = cylinder(&frame, mm(r), mm(8.0), &mut cx).unwrap().body;
            let made = boolean(&body, &tool, BooleanOp::Subtract, &mut cx);
            made.unwrap().body
        };
        let [one, two] = [bored(true), bored(false)];
        let _ = as_of_two([&one, &two], tip, &round(0.5), "bored, tip");
        let _ = as_of_two([&one, &two], top, &round(0.5), "bored, top");
    }
}

/// A drop with one side long and one short, so nothing about its tip is even.
const UNEVEN: [Point2; 4] = [at(0.0, 0.0), at(24.0, -4.0), at(9.0, 22.0), at(0.0, 0.0)];

/// The length of the uneven drop's curve from its tip to the parameter `t`, from the end `t` is
/// nearer to.
fn from_tip(t: f64) -> f64 {
    let [_, b, c, _] = UNEVEN;
    let speed = |t: f64| {
        let s = 1.0 - t;
        let (p, q) = (3.0 * s * (s - 2.0 * t), 3.0 * t * (2.0 * s - t));
        fmath::hypot(p * b.x + q * c.x, p * b.y + q * c.y)
    };
    let end = if t < 0.5 { 0.0 } else { 1.0 };
    let (n, step) = (400, (t - end) / 400.0);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * speed(end + step * f64::from(i))
        })
        .sum();
    (sum * step / 3.0).abs()
}

/// Which side of the tip's edge takes the first of two distances (the [`Chamfer`] docs): the one
/// whose use of the edge runs forward. Read on an uneven tip, by the feet themselves: each end of
/// the chamfer's rails on the top is so far along the outline from the tip.
#[test]
fn the_first_distance_is_on_the_forward_side_of_the_tip() {
    let body = raised(cut_outline(UNEVEN, &[0.3, 0.6], true), None);
    let edge = tip(&body)[0];
    let wall = tip_faces(&body)[0];
    // whether the forward use is where the outline starts
    let face = body.face(wall).unwrap();
    let side = |sense: Sense| {
        let u = face
            .uses()
            .find(|u| u.edge().id() == edge && u.sense() == sense)
            .unwrap();
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            panic!("a pcurve")
        };
        // a little into the wall from there
        let q = curve.point(interval.mid());
        let d = face.uv_box().unwrap();
        let mid = 0.5 * (d.x_min() + d.x_max());
        let p = face
            .surface()
            .point(Point2::new(q.x + 1e-3 * (mid - q.x), q.y));
        // the outline leaves the tip below the line to its far middle, and comes back above
        p.y < 0.5 * p.x
    };
    let starts = side(Sense::Forward);
    assert_ne!(starts, side(Sense::Reversed));
    for (first, second) in [(2.0, 1.0), (1.0, 2.0), (0.7, 0.4)] {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along: wall,
        });
        let made = blended(&body, &[edge], size).unwrap();
        let _ = sound(&made.done.body, "uneven tip");
        let band = made.done.body.face(made.made[0].face()).unwrap();
        // the chamfer's corners on the top, by their parameter on the outline
        let mut feet: Vec<(bool, f64)> = band
            .uses()
            .flat_map(|u| u.edge().ends())
            .map(|v| made.done.body.vertex(v).unwrap().point())
            .filter(|p| (p.z - TALL).abs() < 1e-9)
            .map(|p| {
                let (t, off) = on_outline(p);
                assert!(off < 1e-5, "{p:?} is {off} off the outline");
                (t < 0.5, from_tip(t))
            })
            .collect();
        feet.sort_by(|a, b| a.partial_cmp(b).unwrap());
        feet.dedup_by(|a, b| a.0 == b.0 && (a.1 - b.1).abs() < 1e-9);
        assert_eq!(feet.len(), 2);
        for (start, d) in feet {
            let want = if start == starts { first } else { second };
            assert!((d - want).abs() < 1e-4, "{d} for {want}");
        }
    }
}

/// The parameter of the uneven outline nearest `p` near its tip, and how far off it is.
fn on_outline(p: Point3) -> (f64, f64) {
    let [_, b, c, _] = UNEVEN;
    let off = |t: f64| {
        let (u, w) = (3.0 * t * (1.0 - t) * (1.0 - t), 3.0 * t * t * (1.0 - t));
        fmath::hypot(u * b.x + w * c.x - p.x, u * b.y + w * c.y - p.y)
    };
    [(0.0, 0.3), (0.7, 1.0)]
        .map(|(mut lo, mut hi)| {
            for _ in 0..200 {
                let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if off(a) < off(b) { hi = b } else { lo = a }
            }
            (lo, off(lo))
        })
        .into_iter()
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

/// The ids: after a round the wall is the wall it was and each rim the rim it was, one edge, on
/// the body made and on the same body read back. No edge of the parting is left.
#[test]
fn the_wall_and_its_rims_keep_their_ids() {
    let doc = Document::default();
    let body = raised(drop_as(true, 0.0), None);
    let wall = tip_faces(&body)[0];
    let rims = [top(&body)[0], edges(&body, Some(0.0))[0]];
    // the rims the pick leaves alone
    let picks = [
        (tip(&body), &rims[..]),
        (top(&body), &rims[1..]),
        ([tip(&body), top(&body)].concat(), &rims[1..]),
    ];
    for (pick, left) in picks {
        let made = blended(&body, &pick, round(0.5)).unwrap();
        let (out, changes) = (&made.done.body, &made.done.changes);
        let text = scx_record::write_text(out).unwrap();
        let again = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
        assert_eq!(changes.faces.kept(wall), [wall]);
        assert!(changes.faces.split.is_empty());
        for b in [out, &again] {
            assert_eq!(
                b.face(wall).unwrap().surface(),
                body.face(wall).unwrap().surface()
            );
            for &rim in left {
                assert_eq!(changes.edges.kept(rim), [rim]);
                let e = b.edge(rim).unwrap();
                assert!(e.fins().any(|f| f.face == wall));
                // on the curve it had, not on a part of it
                let curve = |b: &Brep| match b.edge(rim).unwrap().shape() {
                    EdgeShape::Curve { curve, .. } => curve.clone(),
                    EdgeShape::Collapsed => panic!("a rim has a curve"),
                };
                assert_eq!(curve(b), curve(&body));
            }
            // the wall is on both sides of no edge but the one it closes at
            let within = b.edges().filter(|e| e.fins().all(|f| f.face == wall));
            assert!(
                within
                    .map(scx_brep::Edge::id)
                    .all(|e| e == edges(&body, None)[0])
            );
        }
    }
}

/// Two walls each closing at a tip, both parted in one blend and each one face again: an outline
/// with a hole of the same kind in it.
#[test]
fn two_walls_that_close_are_each_one_again() {
    let pair = |one: bool| {
        let hole = [at(4.0, 0.0), at(12.0, -5.0), at(12.0, 5.0), at(4.0, 0.0)];
        let cuts: &[f64] = if one { &[0.3, 0.6] } else { &[0.5] };
        raised(drop_as(one, 0.0), Some(cut_outline(hole, cuts, one)))
    };
    let tips = |b: &Brep| {
        b.edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let m = curve.point(interval.mid());
                m.y.abs() < 1e-9 && (m.x.abs() < 1e-9 || (m.x - 4.0).abs() < 1e-9)
            })
            .map(scx_brep::Edge::id)
            .collect::<Vec<_>>()
    };
    let both = |b: &Brep| [tips(b), top(b)].concat();
    for (what, pick) in [
        ("tips", &tips as &dyn Fn(&Brep) -> _),
        ("tips, rims", &both),
    ] {
        let [a, b] = [pair(true), pair(false)].map(|x| {
            let made = blended(&x, &pick(&x), round(0.3)).unwrap();
            sound(&made.done.body, what)
        });
        assert!((a.0 - b.0).abs() <= 5e-9 * b.0, "{what}: {a:?} {b:?}");
        assert_eq!(a.1 + 2, b.1, "{what}: each wall is one face again");
    }
}

/// A call stopped before it starts says so before a face is read, and the reading is charged: an
/// allowance of nothing ends in it.
#[test]
fn the_reading_stops_and_is_charged() {
    let body = raised(drop_as(true, 0.0), None);
    let doc = Document::default();
    let asks = [BlendAsk {
        edges: tip(&body),
        size: round(0.5),
        section: Section::Circle,
    }];
    let run = |settings: &Settings, stop: &Stop| {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
        blend(&body, &asks, &mut cx)
    };
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&Settings::new(), &stop),
        Err(InsertError::Stopped)
    ));
    let few = Settings::new().with_budget(3);
    let e = run(&few, &Stop::new()).unwrap_err();
    assert!(
        matches!(e, InsertError::Exhausted(x) if x.limit == 3),
        "{e}"
    );
}

/// `body` with the round parameter of its spline wall, and the wall's trims, moved by `by`.
fn renumbered(body: &Brep, by: f64) -> Brep {
    let mut draft = body.edit();
    for f in body.faces() {
        let Surface::Nurbs(net) = f.surface() else {
            continue;
        };
        let u: Vec<f64> = net.knots(ParamAxis::U).iter().map(|k| k + by).collect();
        let u = KnotVector::new(net.degree(ParamAxis::U), u).unwrap();
        let v = net.knot_vector(ParamAxis::V).clone();
        let net = NurbsSurface::new(u, v, net.points().clone(), None).unwrap();
        draft.edit_face(f.id(), |rec| {
            rec.surface = Surface::Nurbs(Arc::new(net));
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                    panic!("a wall's trim has a curve");
                };
                *curve = match &*curve {
                    Curve2::Line(l) => {
                        let o = l.origin();
                        Curve2::Line(Line2::new(at(o.x + by, o.y), l.direction()).unwrap())
                    }
                    Curve2::Nurbs(n) => {
                        let poles = n.points().iter().map(|p| [p[0] + by, p[1]]).collect();
                        let n = NurbsCurve::new(n.knot_vector().clone(), poles, None).unwrap();
                        Curve2::Nurbs(Arc::new(n))
                    }
                    other => panic!("a wall's trim is {other:?}"),
                };
            }
        });
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The wall parted where its round parameter is counted from a large number: the same body while
/// the number still tells the places apart to the resolution, and refused by name where it does
/// not (a step of it is 0.01 mm along the wall), as no line is proved to part it.
#[test]
fn a_wall_numbered_from_far_is_parted_or_refused_by_name() {
    let near = raised(drop_outline(&[0.25, 0.5], true, 0.0), None);
    let want = sound(
        &blended(&near, &tip(&near), round(0.5)).unwrap().done.body,
        "near",
    );
    let far = renumbered(&near, fmath::powi(2.0, 16));
    let got = sound(
        &blended(&far, &tip(&far), round(0.5)).unwrap().done.body,
        "2^16",
    );
    assert_eq!(got.1, want.1);
    assert!((got.0 / want.0 - 1.0).abs() < 1e-9, "{} {}", got.0, want.0);
    let lost = renumbered(&near, fmath::powi(2.0, 40));
    let e = blended(&lost, &tip(&lost), round(0.5)).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::OneFace {
                cause: OneFaceError::NoLine,
                ..
            }
        ),
        "{e}"
    );
}
