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

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude_joined, revolve_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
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

/// The drop cut at `cuts` (de Casteljau), its pieces one curve or each its own, moved by `x`.
fn drop_outline(cuts: &[f64], one: bool, x: f64) -> Outline {
    let mut rest = [at(x, 0.0), at(x + 20.0, -H), at(x + 20.0, H), at(x, 0.0)];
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
            let on = |p: scx_num::vector3d::Vec3| {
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
