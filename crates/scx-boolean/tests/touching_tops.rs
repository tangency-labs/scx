// Written for solidcorex. Apache-2.0.
//! Parts of one surface that only points join are faces of their own (#3608): nobody can walk from
//! one to the other inside the face. Two upright bosses on a plate that touch along a line have two
//! tops; a square cut by two notches that meet in a point is two faces. Parts that overlap by more
//! than the resolution are one face, and so is a face that two holes touching in it do not part.
//!
//! Every area and volume is a closed form of the drawing.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean, boolean_all, boolean_with};
use scx_brep::op::{MergeFaces, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape, Entity, Face, FaceId, Operand, Origin, Use};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_testkit::bodies::made::{self, Span};

pub(crate) const OR: BooleanOp = BooleanOp::Union;
pub(crate) const SUB: BooleanOp = BooleanOp::Subtract;
pub(crate) const AND: BooleanOp = BooleanOp::Intersect;

/// The radius of the bosses and rods.
pub(crate) const R: f64 = 3.0;
/// The area of one boss's top.
const TOP: f64 = PI * R * R;

/// Where the part stands: as drawn, and turned about a slanted axis away from the origin.
pub(crate) fn places() -> [Frame; 2] {
    let slanted = (Vec3::new(2.0, -1.0, 2.0), Vec3::new(1.0, 2.0, 0.0));
    [
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Frame::new(Point3::new(30.0, -40.0, 50.0), slanted.0, slanted.1).unwrap(),
    ]
}

fn polygon(at: &[[f64; 2]]) -> Vec<Segment> {
    let p = |i: usize| Point2::new(at[i % at.len()][0], at[i % at.len()][1]);
    (0..at.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect()
}

pub(crate) fn rect([x0, y0]: [f64; 2], [x1, y1]: [f64; 2]) -> Vec<Segment> {
    polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

pub(crate) fn disc([x, y]: [f64; 2], r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(x, y), r, Sense::Forward)]
}

/// `outline` in the plane of `f`, extruded from the height `z[0]` to `z[1]`.
pub(crate) fn prism(f: &Frame, outline: Vec<Segment>, z: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
    made::extrude(&region, f, span, &doc).unwrap().body
}

/// The plate 20 x 20, its top at z = 0, `deep` thick.
fn plate(f: &Frame, deep: f64) -> Brep {
    prism(f, rect([-10.0, -10.0], [10.0, 10.0]), [-deep, 0.0])
}

pub(crate) fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    boolean(a, b, how, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{how:?}: {e:?}"))
        .body
}

fn all(list: &[&Brep]) -> Brep {
    let mut plain = PlainCx::new();
    let doc = Document::default();
    boolean_all(list[0], &list[1..], OR, &mut plain.cx(&doc))
        .unwrap_or_else(|e| panic!("all: {e:?}"))
        .body
}

pub(crate) fn volume(b: &Brep) -> f64 {
    let (accuracy, budget) = (RelAccuracy::new(1e-12).unwrap(), &mut Budget::unlimited());
    scx_mass::volume(b, accuracy, &mut Scratch::new(), budget, &Stop::new())
        .unwrap()
        .value
}

/// The areas of the faces of `b` that `on` picks, ascending.
pub(crate) fn areas(b: &Brep, on: impl Fn(&Face<'_>) -> bool) -> Vec<f64> {
    let (accuracy, budget) = (RelAccuracy::new(1e-12).unwrap(), &mut Budget::unlimited());
    let mut list: Vec<f64> = (b.faces().filter(|f| on(f)))
        .map(|f| scx_mass::face_area(f, accuracy, &mut Scratch::new(), budget, &Stop::new()))
        .map(|a| a.unwrap().value)
        .collect();
    list.sort_by(f64::total_cmp);
    list
}

/// The areas of the faces at the height `z` over the plane of `f`, ascending.
fn level(b: &Brep, f: &Frame, z: f64) -> Vec<f64> {
    let up = f.z().as_vec();
    areas(b, |x| {
        let Surface::Plane(p) = x.surface() else {
            return false;
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        n.dot(up).abs() > 1.0 - 1e-9 && ((o - f.origin()).dot(up) - z).abs() < 1e-6
    })
}

/// A union closes the gap beside a touch where the two walls stand within the resolution, 1e-5, of
/// each other: under `2 sqrt(3e-5) x 1e-5 = 1.1e-7` of a top, 1.7e-7 for the rod in the bore.
fn same(got: &[f64], want: &[f64], what: &str) {
    let near = |(g, w): (&f64, &f64)| (g - w).abs() <= 1.7e-7;
    assert!(
        got.len() == want.len() && got.iter().zip(want).all(near),
        "{what}: {got:?}, not {want:?}"
    );
}

/// `b` is a solid of the volume `want` with nothing for the full check to find.
pub(crate) fn sound(b: &Brep, want: f64, what: &str) {
    let v = volume(b);
    assert!((v - want).abs() <= 1e-9 * want, "{what}: {v}, not {want}");
    let r = scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// Every way to unite the three: one after the other in each order, and all at once.
fn united(three: [&Brep; 3]) -> Vec<(String, Brep)> {
    let orders = [
        [0, 1, 2],
        [1, 0, 2],
        [1, 2, 0],
        [2, 1, 0],
        [0, 2, 1],
        [2, 0, 1],
    ];
    let mut out = Vec::new();
    for o in orders {
        let [a, b, c] = o.map(|i| three[i]);
        out.push((format!("{o:?} in turn"), op(&op(a, b, OR), c, OR)));
        out.push((format!("{o:?} last first"), op(c, &op(a, b, OR), OR)));
        out.push((format!("{o:?} at once"), all(&[a, b, c])));
    }
    out
}

/// The area two circles of radius `r` and `s` share, their centres `d` apart.
fn lens(r: f64, s: f64, d: f64) -> f64 {
    let x = (d * d + r * r - s * s) / (2.0 * d);
    let y = (r * r - x * x).sqrt();
    r * r * acos(x / r) + s * s * acos((d - x) / s) - d * y
}

/// The issue's part: a plate 20 x 20 x 2 and two bosses of radius 3 about (-3, 0) and (3, 0) from
/// z = -1 to 5. They touch along the line x = y = 0, their tops in one point. Volume:
/// `800 + 2 x 5 x 9 pi`.
#[test]
fn two_bosses_that_touch_have_two_tops() {
    for (i, f) in places().iter().enumerate() {
        let boss = |x: f64| prism(f, disc([x, 0.0], R), [-1.0, 5.0]);
        let (plate, left, right) = (plate(f, 2.0), boss(-R), boss(R));
        for (how, body) in united([&plate, &left, &right]) {
            let what = format!("place {i}, {how}");
            same(&level(&body, f, 5.0), &[TOP; 2], &what);
            same(&level(&body, f, 0.0), &[400.0 - 2.0 * TOP], &what);
            sound(&body, 800.0 + 10.0 * TOP, &what);
        }
    }
}

/// Bosses a little apart have two tops, and so do bosses that stand apart or overlap by no more than
/// the resolution, 1e-5; bosses that overlap by more have one, of the two discs less the lens they share.
#[test]
fn bosses_just_apart_have_two_tops_and_just_overlapping_one() {
    let f = &places()[0];
    let plate = plate(f, 2.0);
    for gap in [
        0.1, 1e-3, 9.9e-6, 5e-6, 0.0, -5e-6, -9.9e-6, -1.01e-5, -1e-3, -0.1,
    ] {
        let boss = |x: f64| prism(f, disc([x, 0.0], R), [-1.0, 5.0]);
        let (left, right) = (boss(-R - gap / 2.0), boss(R + gap / 2.0));
        let shared = if gap < 0.0 {
            lens(R, R, 2.0 * R + gap)
        } else {
            0.0
        };
        let tops = if gap < -1e-5 {
            vec![2.0 * TOP - shared]
        } else {
            vec![TOP; 2]
        };
        for (how, body) in united([&plate, &left, &right]) {
            let what = format!("gap {gap}, {how}");
            same(&level(&body, f, 5.0), &tops, &what);
            sound(&body, 800.0 + 5.0 * (2.0 * TOP - shared), &what);
        }
    }
}

/// Each top keeps its own origin: the first boss's is the face it was, taken into nothing, and the
/// second's comes from its boss's top alone.
#[test]
fn each_top_keeps_its_own_origin() {
    let f = &places()[0];
    let boss = |x: f64| prism(f, disc([x, 0.0], R), [-1.0, 5.0]);
    let first = op(&plate(f, 2.0), &boss(-R), OR);
    let second = boss(R);
    // the face at z = 5 whose rim comes to this side of the touch
    let top = |b: &Brep, side: f64| -> FaceId {
        let rim = |t: &Face<'_>| -> Vec<Point3> {
            (t.uses().map(Use::edge))
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => Some((curve, interval)),
                    EdgeShape::Collapsed => None,
                })
                .flat_map(|(c, i)| [0.25, 0.5, 0.75].map(|k| c.point(i.min() + k * i.length())))
                .collect()
        };
        let on = |t: &Face<'_>| {
            let at = rim(t);
            at.iter().all(|p| (p.z - 5.0).abs() < 1e-9) && at.iter().any(|p| p.x * side > 1.0)
        };
        let found: Vec<FaceId> = b.faces().filter(on).map(Face::id).collect();
        assert_eq!(found.len(), 1);
        found[0]
    };
    let done = boolean(
        &first,
        &second,
        OR,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let (left, right) = (top(&done.body, -1.0), top(&done.body, 1.0));
    let faces = &done.changes.faces;
    assert_eq!(left, top(&first, -1.0));
    assert!(
        faces
            .merged
            .iter()
            .all(|m| m.survivor != left && m.survivor != right)
    );
    let of = Origin::Operand(Operand::from_raw(1), Entity::Face(top(&second, 1.0)));
    assert_eq!(faces.origins(right).unwrap().as_slice(), &[of]);
}

/// The same beside a flat wall and in a bore: a boss that touches a rib (its top 20 x 4) as high as
/// it, and a rod of radius 2 that touches the wall of the bore of radius 5 it stands in, its end in
/// the plate's top.
#[test]
fn a_boss_beside_a_rib_and_a_rod_in_a_bore_have_tops_of_their_own() {
    for (i, f) in places().iter().enumerate() {
        let rib = prism(f, rect([-10.0, -4.0], [10.0, 0.0]), [-1.0, 5.0]);
        let boss = prism(f, disc([1.0, R], R), [-1.0, 5.0]);
        for (how, body) in united([&plate(f, 2.0), &rib, &boss]) {
            let what = format!("place {i}, a rib, {how}");
            same(&level(&body, f, 5.0), &[TOP, 80.0], &what);
            sound(&body, 800.0 + 5.0 * (80.0 + TOP), &what);
        }
        let bore = prism(f, disc([0.0; 2], 5.0), [-1.0, 1.0]);
        let bored = op(&plate(f, 2.0), &bore, SUB);
        let rod = prism(f, disc([3.0, 0.0], 2.0), [-1.5, 0.0]);
        for (how, body) in [
            ("first", op(&bored, &rod, OR)),
            ("last", op(&rod, &bored, OR)),
        ] {
            let what = format!("place {i}, a rod, the plate {how}");
            let tops = [4.0 * PI, 400.0 - 25.0 * PI];
            same(&level(&body, f, 0.0), &tops, &what);
            sound(&body, 800.0 - 21.0 * PI, &what);
        }
    }
}

/// A third boss of radius 1 over the touch joins the two tops to one: `18 pi + pi` less what it
/// shares with each.
#[test]
fn a_boss_over_the_touch_makes_the_two_tops_one() {
    let f = &places()[0];
    let boss = |x: f64, r: f64| prism(f, disc([x, 0.0], r), [-1.0, 5.0]);
    let two = op(&op(&plate(f, 2.0), &boss(-R, R), OR), &boss(R, R), OR);
    let top = 2.0 * TOP + PI - 2.0 * lens(R, 1.0, R);
    for (how, body) in [
        ("last", op(&two, &boss(0.0, 1.0), OR)),
        ("first", op(&boss(0.0, 1.0), &two, OR)),
    ] {
        same(&level(&body, f, 5.0), &[top], how);
        sound(&body, 800.0 + 5.0 * top, how);
    }
}

/// A square cut by two notches that meet in its middle: two square notches corner to corner leave two
/// squares of 100, two V notches tip to tip (8 wide at the side, 10 deep: 40 each) two halves of 160.
#[test]
fn a_square_cut_by_two_notches_that_meet_in_a_point_is_two_faces() {
    for (i, f) in places().iter().enumerate() {
        let notch = |at: &[[f64; 2]]| prism(f, polygon(at), [-3.0, 1.0]);
        let square = plate(f, 2.0);
        let corners = [
            notch(&[[0.0, 0.0], [12.0, 0.0], [12.0, 12.0], [0.0, 12.0]]),
            notch(&[[0.0, 0.0], [-12.0, 0.0], [-12.0, -12.0], [0.0, -12.0]]),
        ];
        let tips = [
            notch(&[[0.0, 0.0], [4.8, 12.0], [-4.8, 12.0]]),
            notch(&[[0.0, 0.0], [-4.8, -12.0], [4.8, -12.0]]),
        ];
        for ([a, b], left, name) in [(&corners, 100.0, "corners"), (&tips, 160.0, "tips")] {
            for (how, body) in [
                ("one, the other", op(&op(&square, a, SUB), b, SUB)),
                ("the other, one", op(&op(&square, b, SUB), a, SUB)),
                ("both as one tool", op(&square, &op(a, b, OR), SUB)),
            ] {
                let what = format!("place {i}, {name}, {how}");
                same(&level(&body, f, 0.0), &[left; 2], &what);
                same(&level(&body, f, -2.0), &[left; 2], &what);
                sound(&body, 4.0 * left, &what);
            }
        }
    }
}

/// What a slab and two rods that touch have in common: two discs of the slab's top and of its foot.
#[test]
fn the_common_part_of_a_slab_and_two_rods_that_touch_has_two_tops() {
    for (i, f) in places().iter().enumerate() {
        let rod = |x: f64| prism(f, disc([x, 0.0], R), [-5.0, 5.0]);
        let (slab, rods) = (plate(f, 2.0), op(&rod(-R), &rod(R), OR));
        for (how, body) in [
            ("slab first", op(&slab, &rods, AND)),
            ("rods first", op(&rods, &slab, AND)),
        ] {
            let what = format!("place {i}, {how}");
            same(&level(&body, f, 0.0), &[TOP; 2], &what);
            same(&level(&body, f, -2.0), &[TOP; 2], &what);
            sound(&body, 4.0 * TOP, &what);
        }
    }
}

/// The finished part cut and shared later, across the gap the union closed: the plate with its two
/// bosses cut at z = 4, a slab taken off its foot, what a slab from 1 to 3 has in common with it, and
/// with a round hole in a far corner. The sections of a rod in a bore and of a boss at a rib alike.
#[test]
fn a_cut_across_touching_bosses_leaves_two_tops() {
    for (i, f) in places().iter().enumerate() {
        let boss = |x: f64| prism(f, disc([x, 0.0], R), [-1.0, 5.0]);
        let slab = |z: [f64; 2]| prism(f, rect([-11.0; 2], [11.0; 2]), z);
        let whole = op(&op(&plate(f, 2.0), &boss(-R), OR), &boss(R), OR);
        let hole = prism(f, disc([8.0, 8.0], 1.0), [-3.0, 1.0]);
        let holed = op(&whole, &hole, SUB);
        let foot = 800.0 - 2.0 * PI;
        for (how, body, z, volume) in [
            (
                "cut",
                op(&whole, &slab([4.0, 6.0]), SUB),
                4.0,
                800.0 + 8.0 * TOP,
            ),
            (
                "holed, cut",
                op(&holed, &slab([4.0, 6.0]), SUB),
                4.0,
                foot + 8.0 * TOP,
            ),
            (
                "off its foot",
                op(&whole, &slab([-3.0, 1.0]), SUB),
                1.0,
                8.0 * TOP,
            ),
            ("common", op(&whole, &slab([1.0, 3.0]), AND), 3.0, 4.0 * TOP),
            (
                "common, foot",
                op(&slab([1.0, 3.0]), &whole, AND),
                1.0,
                4.0 * TOP,
            ),
        ] {
            let what = format!("place {i}, {how}");
            same(&level(&body, f, z), &[TOP; 2], &what);
            sound(&body, volume, &what);
        }
        let bored = op(
            &plate(f, 2.0),
            &prism(f, disc([0.0; 2], 5.0), [-1.0, 1.0]),
            SUB,
        );
        let rod = op(&bored, &prism(f, disc([3.0, 0.0], 2.0), [-1.5, 0.0]), OR);
        let lower = op(&rod, &slab([-0.5, 1.0]), SUB);
        same(
            &level(&lower, f, -0.5),
            &[4.0 * PI, 400.0 - 25.0 * PI],
            &format!("place {i}, a rod cut"),
        );
        let rib = prism(f, rect([-10.0, -4.0], [10.0, 0.0]), [-1.0, 5.0]);
        let boss = prism(f, disc([1.0, R], R), [-1.0, 5.0]);
        let beside = op(&op(&plate(f, 2.0), &rib, OR), &boss, OR);
        let lower = op(&beside, &slab([4.0, 6.0]), SUB);
        same(
            &level(&lower, f, 4.0),
            &[TOP, 80.0],
            &format!("place {i}, a rib cut"),
        );
    }
}

/// A hole through the bosses at their touch, drilled before the tops are cut lower: the way the cut
/// face is parted runs from (0, -0.0055) to (0, 0.0055), and a face is never parted through a hole. A
/// hole beside that way leaves the two tops as they are, less the hole. Either way the full check
/// finds nothing. By hand: `1152 + 8 x 9 pi` less six times the hole; what a hole takes of the closed
/// gap is under 1e-8 mm^3.
#[test]
fn a_small_hole_at_the_touch_is_not_cut_through() {
    for (i, f) in places().iter().enumerate() {
        let boss = |x: f64| prism(f, disc([x, 0.0], R), [-1.0, 5.0]);
        let plate = prism(f, rect([-12.0; 2], [12.0; 2]), [-2.0, 0.0]);
        let whole = op(&op(&plate, &boss(-R), OR), &boss(R), OR);
        let slab = prism(f, rect([-13.0; 2], [13.0; 2]), [4.0, 6.0]);
        let drilled = |at: [f64; 2], r: f64| {
            let holed = op(&whole, &prism(f, disc(at, r), [-3.0, 6.0]), SUB);
            op(&holed, &slab, SUB)
        };
        // on the way, in its middle and off it, and over one of the points asked beside it
        for (at, r) in [
            ([0.0, 0.0], 2e-5),
            ([0.0, 0.0], 5e-4),
            ([0.0, 0.0], 2e-3),
            ([0.0, 0.0], 2.5e-3),
            ([0.0, 3e-3], 1e-3),
            ([5e-4, 0.0], 1e-3),
            ([3e-3, 0.0], 5e-4),
        ] {
            let what = format!("place {i}, a hole of {r} at {at:?}");
            let body = drilled(at, r);
            let left = 2.0 * TOP - PI * r * r;
            same(&[level(&body, f, 4.0).iter().sum()], &[left], &what);
            sound(&body, 1152.0 + 8.0 * TOP - 6.0 * PI * r * r, &what);
        }
        // clear of the way and of both points
        for (at, r) in [([5e-3, 0.0], 1e-3), ([-0.5, 0.0], 0.1)] {
            let what = format!("place {i}, a hole of {r} at {at:?}");
            let body = drilled(at, r);
            same(&level(&body, f, 4.0), &[TOP - PI * r * r, TOP], &what);
            sound(&body, 1152.0 + 8.0 * TOP - 6.0 * PI * r * r, &what);
        }
    }
}

/// A rod of radius 2 touches the wall of the bore of radius 5 it stands in, and the plate has a shoulder
/// at z = -0.5. A cut down to the shoulder leaves the rod's end and the plate's top in its plane: the
/// tool's floor is followed to both, the shoulder to the plate's top alone.
#[test]
fn a_rods_end_in_its_bore_names_the_cut_and_not_the_shoulder() {
    let f = &places()[0];
    let step = prism(f, rect([-11.0, -11.0], [-8.0, 11.0]), [-0.5, 1.0]);
    let bore = prism(f, disc([0.0; 2], 5.0), [-1.0, 1.0]);
    let bored = op(&op(&plate(f, 2.0), &step, SUB), &bore, SUB);
    let whole = op(&bored, &prism(f, disc([3.0, 0.0], 2.0), [-1.5, 0.0]), OR);
    let slab = prism(f, rect([-11.0; 2], [11.0; 2]), [-0.5, 1.0]);
    // the faces at z = -0.5, the least first
    let at = |b: &Brep| -> Vec<FaceId> {
        let (accuracy, budget) = (RelAccuracy::new(1e-12).unwrap(), &mut Budget::unlimited());
        let mut list: Vec<(f64, FaceId)> = (b.faces())
            .filter(|x| {
                matches!(x.surface(), Surface::Plane(_))
                    && x.uses().all(|u| (u.start().point().z + 0.5).abs() < 1e-7)
            })
            .map(|x| {
                let a = scx_mass::face_area(x, accuracy, &mut Scratch::new(), budget, &Stop::new());
                (a.unwrap().value, x.id())
            })
            .collect();
        list.sort_by(|p, q| p.0.total_cmp(&q.0));
        list.into_iter().map(|(_, id)| id).collect()
    };
    let (shoulder, floor) = (at(&whole), at(&slab));
    assert_eq!((shoulder.len(), floor.len()), (1, 1));
    let doc = Document::default();
    let done = boolean(&whole, &slab, SUB, &mut PlainCx::new().cx(&doc)).unwrap();
    let tops = [4.0 * PI, 400.0 - 25.0 * PI];
    same(&level(&done.body, f, -0.5), &tops, "tops");
    sound(&done.body, 600.0 - 10.5 * PI, "cut");
    let [rod, top] = at(&done.body)[..] else {
        panic!("two faces");
    };
    let faces = &done.changes.faces;
    assert_eq!(faces.kept(shoulder[0]), [top]);
    let mut of: Vec<FaceId> = (faces.from_operand(Operand::from_raw(1), floor[0])).collect();
    of.sort_unstable();
    let mut both = [rod, top];
    both.sort_unstable();
    assert_eq!(of, both);
}

/// A pipe in a bore and a rod in the pipe, each touching the wall it stands in along the line through
/// (5, 0) or (4, 0), and a blind hole of radius 0.5 in the rod. Cut lower, they are three tops, the hole
/// in the rod's.
#[test]
fn a_hole_in_the_innermost_of_three_tops_stays_in_it() {
    for (i, f) in places().iter().enumerate() {
        let round = |x: f64, r: f64, z: [f64; 2]| prism(f, disc([x, 0.0], r), z);
        let bored = op(&plate(f, 2.0), &round(0.0, 5.0, [-1.0, 1.0]), SUB);
        let pipe = op(
            &round(1.0, 4.0, [-1.5, 0.0]),
            &round(1.0, 3.0, [-1.0, 1.0]),
            SUB,
        );
        let rod = op(
            &round(2.0, 2.0, [-1.5, 0.0]),
            &round(2.0, 0.5, [-0.8, 1.0]),
            SUB,
        );
        let slab = prism(f, rect([-11.0; 2], [11.0; 2]), [-0.5, 1.0]);
        for (how, whole) in [
            ("the pipe first", op(&op(&bored, &pipe, OR), &rod, OR)),
            ("the rod first", op(&op(&bored, &rod, OR), &pipe, OR)),
        ] {
            let what = format!("place {i}, {how}");
            let body = op(&whole, &slab, SUB);
            let tops = [3.75 * PI, 7.0 * PI, 400.0 - 25.0 * PI];
            // The straight edge over a gap takes the arc's segment off the inner top: the pipe's gap
            // is closed where `y^2 (1/4 - 1/5) / 2 <= 1e-5`, to 0.02 either way, and its segment there
            // is `2/3 x 0.02^3 / 4 = 1.34e-6`. The rod's is smaller.
            let got = level(&body, f, -0.5);
            let near = |(g, w): (&f64, &f64)| (g - w).abs() <= 1.4e-6;
            assert!(
                got.len() == 3 && got.iter().zip(&tops).all(near),
                "{what}: {got:?}, not {tops:?}"
            );
            // below the cut: the plate less the bore from -1, the pipe and the rod in it, the blind hole
            let volume = 600.0 + 0.5 * (-25.0 + 7.0 + 4.0) * PI - 0.3 * 0.25 * PI;
            sound(&body, volume, &what);
        }
    }
}

/// Four bosses in a square, each touching the next two, are four tops, as they are and cut lower.
#[test]
fn four_bosses_in_a_ring_have_four_tops() {
    let f = &places()[0];
    let mut body = plate(f, 2.0);
    for at in [[-R, -R], [R, -R], [R, R], [-R, R]] {
        body = op(&body, &prism(f, disc(at, R), [-1.0, 5.0]), OR);
    }
    same(&level(&body, f, 5.0), &[TOP; 4], "as they are");
    let lower = op(
        &body,
        &prism(f, rect([-11.0; 2], [11.0; 2]), [4.0, 6.0]),
        SUB,
    );
    same(&level(&lower, f, 4.0), &[TOP; 4], "cut lower");
    sound(&lower, 800.0 + 16.0 * TOP, "cut lower");
}

/// Holes of radius 3 through the plate. Two that touch leave its top whole: a way round them stays.
/// Three that touch each other part off the three-cornered piece between them, `9 (sqrt 3 - pi / 2)`.
#[test]
fn holes_that_touch_part_off_only_what_they_shut_in() {
    for (i, f) in places().iter().enumerate() {
        let hole = |at: [f64; 2]| prism(f, disc(at, R), [-3.0, 1.0]);
        let (a, b) = (hole([-R, 0.0]), hole([R, 0.0]));
        let c = hole([0.0, R * 3f64.sqrt()]);
        let two = op(&op(&plate(f, 2.0), &a, SUB), &b, SUB);
        let left = 400.0 - 2.0 * TOP;
        same(&level(&two, f, 0.0), &[left], &format!("place {i}, two"));
        sound(&two, 2.0 * left, &format!("place {i}, two"));
        let within = R * R * (3f64.sqrt() - PI / 2.0);
        let left = 400.0 - 3.0 * TOP - within;
        let at_once = op(&plate(f, 2.0), &all(&[&a, &b, &c]), SUB);
        for (how, body) in [("in turn", op(&two, &c, SUB)), ("at once", at_once)] {
            let what = format!("place {i}, three {how}");
            same(&level(&body, f, 0.0), &[within, left], &what);
            same(&level(&body, f, -2.0), &[within, left], &what);
            sound(&body, 2.0 * (within + left), &what);
        }
    }
}

/// Two pipes that touch, their bores of radius 1: each top keeps its own bore.
#[test]
fn each_of_two_pipes_that_touch_keeps_its_own_bore() {
    for (i, f) in places().iter().enumerate() {
        let rod = |x: f64, r: f64| prism(f, disc([x, 0.0], r), [0.0, 5.0]);
        let pipe = |x: f64| op(&rod(x, R), &rod(x, 1.0), SUB);
        let ring = TOP - PI;
        let bored = op(&op(&rod(-R, R), &rod(R, R), OR), &rod(-R, 1.0), SUB);
        for (how, body) in [
            ("bored first", op(&pipe(-R), &pipe(R), OR)),
            ("bored after", op(&bored, &rod(R, 1.0), SUB)),
        ] {
            let what = format!("place {i}, {how}");
            same(&level(&body, f, 0.0), &[ring; 2], &what);
            same(&level(&body, f, 5.0), &[ring; 2], &what);
            sound(&body, 10.0 * ring, &what);
        }
    }
}

/// A round bar of radius 10 less one quarter on top and the other at the foot: of its wall two half
/// turns 10 high are left, `100 pi` each, that meet in two points. The bar's seam is turned to lie in
/// a piece, beside it and through both points.
#[test]
fn a_round_wall_cut_by_two_notches_that_meet_in_points_is_two_faces() {
    for seam in [0.0_f64, 45.0, 90.0, 200.0] {
        let (s, c) = (sin(seam.to_radians()), cos(seam.to_radians()));
        let x = Vec3::new(c, s, 0.0);
        let turned = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let bar = prism(&turned, disc([0.0, 0.0], 10.0), [0.0, 20.0]);
        let f = &places()[0];
        let high = prism(f, rect([-12.0, 0.0], [12.0, 12.0]), [10.0, 22.0]);
        let low = prism(f, rect([-12.0, -12.0], [12.0, 0.0]), [-2.0, 10.0]);
        for (how, body) in [
            ("high first", op(&op(&bar, &high, SUB), &low, SUB)),
            ("low first", op(&op(&bar, &low, SUB), &high, SUB)),
        ] {
            let what = format!("seam {seam}, {how}");
            let round = |x: &Face<'_>| matches!(x.surface(), Surface::Cylinder(_));
            same(&areas(&body, round), &[100.0 * PI; 2], &what);
            sound(&body, 1000.0 * PI, &what);
        }
    }
}

/// Asked to merge faces across an operand's own edges, a later union elsewhere leaves the two tops as
/// they are, each the face it was.
#[test]
fn a_later_union_across_own_edges_keeps_the_two_tops() {
    let f = &places()[0];
    let boss = |at: [f64; 2], r: f64| prism(f, disc(at, r), [-1.0, 5.0]);
    let whole = op(
        &op(&plate(f, 2.0), &boss([-R, 0.0], R), OR),
        &boss([R, 0.0], R),
        OR,
    );
    let far = boss([8.0, 8.0], 1.0);
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let across = MergeFaces::AcrossOperandEdges;
    let done = boolean_with(&whole, &far, OR, across, &mut plain.cx(&doc)).unwrap();
    same(&level(&done.body, f, 5.0), &[PI, TOP, TOP], "tops");
    sound(&done.body, 800.0 + 5.0 * (2.0 * TOP + PI), "whole");
    assert!(
        done.changes.faces.merged.is_empty(),
        "{:?}",
        done.changes.faces.merged
    );
    assert_eq!(
        done.changes.faces.created.len(),
        2,
        "the far boss's wall and top"
    );
}

/// The union that closes the gap and the cut across it are paid for: a grant short of the work, by one
/// unit or by most of it, ends either as spent, a set stop as cancelled, and neither gives a body.
#[test]
fn a_short_grant_or_a_stop_ends_the_union_and_the_cut() {
    let f = &places()[0];
    let doc = Document::default();
    let boss = |x: f64| prism(f, disc([x, 0.0], R), [-1.0, 5.0]);
    let (one, other) = (op(&plate(f, 2.0), &boss(-R), OR), boss(R));
    let whole = op(&one, &other, OR);
    let slab = prism(f, rect([-11.0; 2], [11.0; 2]), [4.0, 6.0]);
    for (what, a, b, how) in [
        ("the union", &one, &other, OR),
        ("the cut", &whole, &slab, SUB),
    ] {
        let under = |units: u64| {
            let mut plain = PlainCx::with_budget(units);
            boolean(a, b, how, &mut plain.cx(&doc)).map(|d| d.report.work)
        };
        let all = under(u64::MAX).unwrap();
        assert!(all > 0);
        for units in (0..all)
            .step_by(1 + usize::try_from(all / 40).unwrap())
            .chain([all - 1])
        {
            let spent = matches!(under(units), Err(BooleanError::Exhausted { .. }));
            assert!(spent, "{what}: {units} of {all}");
        }
        let stop = Stop::new();
        stop.set();
        let halted = boolean(a, b, how, &mut PlainCx::new().cx_stopping(&doc, &stop));
        assert!(matches!(halted, Err(BooleanError::Cancelled)), "{what}");
    }
}
