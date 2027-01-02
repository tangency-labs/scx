// Written for solidcorex. Apache-2.0.
//! The rounds of one inside corner deleted together with the ball between them (row `PF10639`):
//! the walls and the floor meet again as they did, the floor flat or arched. After the pin's
//! `the_rounds_of_one_inside_corner_come_off_with_their_ball` and
//! `the_rounds_of_a_corner_on_an_arched_top_come_off` (SolidCraft's kernel `delete_face.rs`).
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::Scope;
use scx_local::delete_faces;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn extruded(segs: Vec<Segment>, frame: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let mut cx = PlainCx::new();
    extrude(&region, frame, Span::new(mm(z0), mm(z1)), &mut cx.cx(&doc))
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    let p = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
    (0..pts.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect()
}

fn both(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    under(Proofs::Prove, |cx| boolean(a, b, op, cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-11).unwrap();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    volume(b, rel, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn clean(b: &Brep) -> bool {
    under(Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap().is_clean()
    })
}

/// The three edges of `b` that meet at `corner`.
fn edges_at(b: &Brep, corner: Point3) -> Vec<EdgeId> {
    let out: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.max()]
                .iter()
                .any(|t| curve.point(*t).distance(corner) < 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(out.len(), 3, "the edges at {corner:?}");
    out
}

/// `part` with the edges at `corner` rounded, and the faces that made.
fn rounded(part: &Brep, corner: Point3, radius: f64) -> Result<(Brep, Vec<FaceId>), String> {
    let ask = BlendAsk {
        edges: edges_at(part, corner),
        size: Size::Radius(mm(radius)),
        section: Section::Circle,
    };
    let b = under(Proofs::Prove, |cx| blend(part, &[ask], cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let new = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| part.face(f).is_none())
        .collect();
    Ok((b, new))
}

/// A block 60 x 60 x 40 with a pocket from 4 over the floor up: a parallelogram from (4, 4) to
/// `x` along and across, its side leaning by `slant`.
fn pocket(x: f64, slant: f64, frame: &Frame) -> Brep {
    let block = extruded(
        polygon(&[[0.0, 0.0], [60.0, 0.0], [60.0, 60.0], [0.0, 60.0]]),
        frame,
        0.0,
        40.0,
    );
    let ring = [[4.0, 4.0], [x, 4.0], [x + slant, x], [4.0 + slant, x]];
    both(
        &block,
        &extruded(polygon(&ring), frame, 4.0, 44.0),
        BooleanOp::Subtract,
    )
}

/// The rounds at `corner` of `part` come off again: the part as it was, under both ways of proving.
fn comes_off(why: &str, part: &Brep, corner: Point3, radius: f64) {
    let (b, new) = rounded(part, corner, radius).unwrap_or_else(|e| panic!("{why}: {e}"));
    assert_eq!(
        new.len(),
        4,
        "{why}: three rounds and the ball between them"
    );
    let want = vol(part);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = under(proofs, |cx| delete_faces(&b, &new, cx));
        let made = made
            .unwrap_or_else(|e| panic!("{why} {proofs:?}: {e:?}"))
            .body;
        assert!((vol(&made) - want).abs() < 1e-9 * want, "{why} {proofs:?}");
        assert!(clean(&made), "{why} {proofs:?}");
        let count = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
        assert_eq!(count(&made), count(part), "{why} {proofs:?}");
    }
}

/// Two walls 4 thick and 30 high crossing on a plate 90 x 90 whose top is an arch along y.
struct Arch {
    r: f64,
    y: f64,
}

impl Arch {
    fn new(rise: f64) -> Self {
        let r = (45.0 * 45.0 + rise * rise) / (2.0 * rise);
        Self {
            r,
            y: 4.0 + rise - r,
        }
    }

    fn top(&self, x: f64) -> f64 {
        self.y + (self.r * self.r - (x - 45.0) * (x - 45.0)).sqrt()
    }

    /// The top's height summed from `a` to `b`.
    fn under(&self, a: f64, b: f64) -> f64 {
        let f = |x: f64| {
            let u = x - 45.0;
            let w = (self.r * self.r - u * u).sqrt();
            f64::midpoint(u * w, self.r * self.r * (u / self.r).asin())
        };
        self.y * (b - a) + f(b) - f(a)
    }

    fn part(&self) -> Brep {
        let p = Point2::new;
        let side = vec![
            Segment::line(p(0.0, 0.0), p(90.0, 0.0)),
            Segment::line(p(90.0, 0.0), p(90.0, 4.0)),
            Segment::arc(p(45.0, self.y), p(90.0, 4.0), p(0.0, 4.0), Sense::Forward),
            Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
        ];
        // local x along x, local y along z, the run along -y
        let up = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let mut b = extruded(side, &up, -90.0, 0.0);
        for [x0, y0, x1, y1] in [[0.0, 43.0, 90.0, 47.0], [43.0, 0.0, 47.0, 90.0]] {
            let wall = polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]);
            b = both(
                &b,
                &extruded(wall, &Frame::WORLD, 1.0, 30.0),
                BooleanOp::Union,
            );
        }
        b
    }

    fn volume(&self) -> f64 {
        let over = |a: f64, b: f64| 30.0 * (b - a) - self.under(a, b);
        90.0 * self.under(0.0, 90.0) + 4.0 * over(0.0, 90.0) + 86.0 * over(43.0, 47.0)
    }
}

/// The point `(x, y, z)` of `frame`.
fn at(frame: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    frame.origin() + frame.x().as_vec() * x + frame.y().as_vec() * y + frame.z().as_vec() * z
}

const SHAPES: [(&str, f64, f64); 6] = [
    // Open on two sides, closed all round, and with a side leaning in or out.
    ("tray", 64.0, 0.0),
    ("pocket", 54.0, 0.0),
    ("45 degrees", 30.0, 26.0),
    ("62 degrees", 30.0, 14.0),
    ("30 degrees", 24.0, 34.6),
    ("leaning out", 30.0, -3.0),
];

#[test]
fn the_rounds_of_one_inside_corner_come_off_with_their_ball() {
    for (name, x, slant) in SHAPES {
        let part = pocket(x, slant, &Frame::WORLD);
        let across = x.min(60.0) - 4.0;
        let by_hand = 144_000.0 - across * across * 36.0;
        assert!((vol(&part) - by_hand).abs() < 1e-9 * by_hand, "{name}");
        for r in [0.5, 1.0, 3.0, 5.0] {
            let why = format!("{name}, {r} mm");
            comes_off(&why, &part, Point3::new(4.0, 4.0, 4.0), r);
        }
    }
}

#[test]
fn it_does_not_matter_where_the_pocket_is() {
    let tilt = Frame::new(
        Point3::new(3.0, -7.0, 2.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    );
    let far = Frame::new(Point3::new(1e5, -1e5, 1e5), Vec3::Z, Vec3::Y);
    for (place, frame) in [("tilted", tilt), ("far", far)] {
        let frame = frame.unwrap();
        for (name, x, slant) in SHAPES {
            let part = pocket(x, slant, &frame);
            let why = format!("{place} {name}");
            comes_off(&why, &part, at(&frame, 4.0, 4.0, 4.0), 2.0);
        }
    }
}

/// The corner of a block, its three edges rounded outwards.
#[test]
fn the_rounds_of_an_outside_corner_come_off_with_their_ball() {
    let lean = [[0.0, 0.0], [30.0, 0.0], [38.0, 20.0], [8.0, 20.0]];
    let square = [[0.0, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]];
    for (name, ring) in [("square", square), ("leaning", lean)] {
        let part = extruded(polygon(&ring), &Frame::WORLD, 0.0, 15.0);
        for r in [0.5, 4.0] {
            comes_off(&format!("{name}, {r} mm"), &part, Point3::ORIGIN, r);
        }
    }
}

/// The upright edge of two walls ends where it meets the arch, and the arch's edge at a wall runs
/// round its circle to that corner.
#[test]
fn the_rounds_of_a_corner_on_an_arched_top_come_off() {
    for rise in [0.5, 5.0, 20.0] {
        let arch = Arch::new(rise);
        let part = arch.part();
        let by_hand = arch.volume();
        assert!((vol(&part) - by_hand).abs() < 1e-9 * by_hand, "{rise}");
        for x in [43.0, 47.0] {
            for r in [1.0, 3.0] {
                let corner = Point3::new(x, x, arch.top(x));
                comes_off(&format!("rise {rise}, {r} mm"), &part, corner, r);
            }
        }
    }
}

/// Every grant shorter than the whole work ends exhausted.
#[test]
fn a_short_grant_ends_a_corner_s_deletion() {
    let part = pocket(30.0, 14.0, &Frame::WORLD);
    let (b, new) = rounded(&part, Point3::new(4.0, 4.0, 4.0), 3.0).unwrap();
    let run = |limit: u64| {
        let mut budget = Budget::new(limit);
        let out = under(Proofs::Prove, |cx| {
            cx.metered(&mut budget, |cx| delete_faces(&b, &new, cx))
        });
        (out.map(|d| d.body), budget.used())
    };
    let (out, full) = run(u64::MAX);
    assert!((vol(&out.unwrap()) - vol(&part)).abs() < 1e-5);
    for limit in (0..full).step_by(usize::try_from(full / 200 + 1).unwrap()) {
        let e = run(limit).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
    }
}

/// With exact NURBS images of the walls or the rounds the corner is the same.
#[test]
fn nurbs_twins_of_a_corner_heal_the_same() {
    let part = pocket(54.0, 0.0, &Frame::WORLD);
    let (b, new) = rounded(&part, Point3::new(4.0, 4.0, 4.0), 3.0).unwrap();
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let flats: Vec<FaceId> = all.iter().copied().filter(|f| !new.contains(f)).collect();
    for (name, nets) in [("rounds", &new), ("flats", &flats), ("all", &all)] {
        let twin = nurbs_twin_of(&b, nets).unwrap().body;
        let made = under(Proofs::Prove, |cx| delete_faces(&twin, &new, cx));
        let made = made.unwrap_or_else(|e| panic!("{name}: {e:?}")).body;
        assert!((vol(&made) - vol(&part)).abs() < 1e-5, "{name}");
        assert!(clean(&made), "{name}");
    }
}

/// Pockets side by side, a corner of each rounded, all of it deleted at once: what a corner costs
/// does not grow with the corners closed before it, and a grant that ends in the last is spent.
#[test]
fn a_corner_costs_the_same_however_many_come_before_it() {
    let row = |n: usize| {
        let long = 60.0 * n as f64;
        let mut b = extruded(
            polygon(&[[0.0, 0.0], [long, 0.0], [long, 60.0], [0.0, 60.0]]),
            &Frame::WORLD,
            0.0,
            40.0,
        );
        for i in 0..n {
            let x = 60.0 * i as f64;
            let ring = [
                [x + 4.0, 4.0],
                [x + 54.0, 4.0],
                [x + 54.0, 54.0],
                [x + 4.0, 54.0],
            ];
            let hole = extruded(polygon(&ring), &Frame::WORLD, 4.0, 44.0);
            b = both(&b, &hole, BooleanOp::Subtract);
        }
        b
    };
    let used = [1, 2, 4, 8].map(|n| {
        let part = row(n);
        let (mut b, mut gone) = (part.clone(), Vec::new());
        for i in 0..n {
            let corner = Point3::new(60.0 * i as f64 + 4.0, 4.0, 4.0);
            let (next, new) = rounded(&b, corner, 3.0).unwrap();
            b = next;
            gone.extend(new);
        }
        assert_eq!(gone.len(), 4 * n);
        let run = |limit: u64| {
            let mut budget = Budget::new(limit);
            let out = under(Proofs::Prove, |cx| {
                cx.metered(&mut budget, |cx| delete_faces(&b, &gone, cx))
            });
            (out.map(|d| d.body), budget.used())
        };
        let (out, full) = run(u64::MAX);
        let made = out.unwrap();
        let want = vol(&part);
        assert!(
            (vol(&made) - want).abs() < 1e-9 * want && clean(&made),
            "{n}"
        );
        assert!(run(full).0.is_ok(), "{n}: exactly its work");
        for limit in [full / 2, full - full / (4 * n as u64), full - 1] {
            let e = run(limit).0.unwrap_err();
            assert_eq!(
                e.kind(),
                ErrorKind::Exhausted,
                "{n}, {limit} of {full}: {e}"
            );
        }
        full
    });
    // (a flat they share is read for once, and the boxes on it are looked up in a tree)
    for (one, two) in used.iter().zip(&used[1..]) {
        assert!(*two <= 2 * one + one / 16, "{used:?}");
    }
}
