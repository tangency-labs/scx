// Written for solidcorex. Apache-2.0.
//! A union's closed crevice between touching cylinders (PF2995) under later moves of its
//! faces (PF3101, linejoin review 2): a pair moved rigidly keeps its closed crevice, its mouth
//! lines carried and proved afresh; a rod in a bore, and pins whose ends are cut across them,
//! part where a move parts them. Each against its closed form, and checked in full.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::record::EdgeShape;
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_local::{LocalError, LocalRefusal, Motion, ReplaceRefusal, move_faces, replace_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::{Cylinder, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block_on(f: &Frame, s: [f64; 3]) -> Brep {
    scx_make::block(f, s.map(mm), &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn cyl(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &up(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn disc(r: f64) -> f64 {
    PI * r * r
}

/// `b` is a solid with no fault in a full check; `clean` asks no undecided either (a closed
/// crevice's mouth lines stand at their allowance, the PF2932 family).
fn checked(what: &str, b: &Brep, clean: bool) {
    let f = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(f.class, Class::Solid, "{what}");
    assert!(f.list.is_empty(), "{what}: {:?}", f.list);
    assert!(
        !clean || f.undecided.is_empty(),
        "{what}: {:?}",
        f.undecided
    );
}

/// `b`'s volume is `want` within 1e-12, the crevice opened and parted.
fn exact(what: &str, b: &Brep, want: f64) {
    let got = vol(b);
    assert!(
        (got - want).abs() <= 1e-12 * want,
        "{what}: {got} want {want}"
    );
    checked(what, b, true);
}

/// `b`'s volume is `want`, or more by at most its closed crevices' recorded bounds.
fn up_to_closed(what: &str, b: &Brep, want: f64) {
    let bound: f64 = b.removed().iter().map(|r| r.bound).sum();
    let got = vol(b);
    assert!(
        got >= want * (1.0 - 1e-12) && got <= want * (1.0 + 1e-12) + bound,
        "{what}: {got} want {want}, bound {bound}"
    );
    checked(what, b, false);
}

fn cylinders(b: &Brep) -> Vec<(FaceId, Cylinder)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f.id(), *c)),
            _ => None,
        })
        .collect()
}

/// The cylinder face of radius `r` whose axis passes `y`.
fn side(b: &Brep, y: f64, r: f64) -> (FaceId, Cylinder) {
    cylinders(b)
        .into_iter()
        .find(|(_, c)| {
            (c.frame().origin().y - y).abs() < 1e-9 && (c.radius().mm() - r).abs() < 1e-9
        })
        .unwrap()
}

fn moved(b: &Brep, f: &[FaceId], m: Motion) -> Brep {
    with_cx(|cx| move_faces(b, f, m, cx)).unwrap().body
}

fn offset(b: &Brep, f: &[(FaceId, f64)]) -> Brep {
    let by: Vec<_> = f.iter().map(|&(x, d)| (x, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &by, Join::Extend, cx))
        .unwrap()
        .body
}

fn area(f: scx_brep::Face<'_>) -> f64 {
    let (accuracy, budget) = (RelAccuracy::new(1e-12).unwrap(), &mut Budget::unlimited());
    scx_mass::face_area(f, accuracy, &mut Scratch::new(), budget, &Stop::new())
        .unwrap()
        .value
}

/// The block [-2,2]^2 x [0,1] with pins `(y, r)` about x 1.5 from z `-h` to 0.
fn pins(list: &[(f64, f64)], h: f64) -> Brep {
    let mut b = block_on(&up([-2.0, -2.0, 0.0]), [4.0, 4.0, 1.0]);
    for &(y, r) in list {
        b = op(&b, &cyl([1.5, y, -h], r, h), BooleanOp::Union);
    }
    b
}

/// Touching pins moved together, rigidly, keep their closed crevice: the mouth lines are
/// carried by the map and proved afresh off the moved walls (before, the carried line's
/// record was dropped and its pcurve read the zone's miss as a defect).
#[test]
fn touching_pins_moved_rigidly_keep_their_closed_crevice() {
    let r = 0.07;
    let b = pins(&[(-r, r), (r, r)], 0.14);
    let base = 16.0 + 0.14 * 2.0 * disc(r);
    let both = [side(&b, -r, r).0, side(&b, r, r).0];
    for (what, m) in [
        ("x", Motion::Translate(Vec3::new(0.01, 0.0, 0.0))),
        ("y", Motion::Translate(Vec3::new(0.0, 0.01, 0.0))),
        ("z", Motion::Translate(Vec3::new(0.0, 0.0, 0.01))),
        (
            "turned 1e-3",
            Motion::Rotate {
                point: Point3::new(1.5, 0.0, 0.0),
                axis: UnitVec3::Z,
                angle: 1.0e-3,
            },
        ),
        (
            "turned 0.3",
            Motion::Rotate {
                point: Point3::new(1.5, 0.0, 0.0),
                axis: UnitVec3::Z,
                angle: 0.3,
            },
        ),
    ] {
        up_to_closed(what, &moved(&b, &both, m), base);
    }
    // Radii 0.07 and 0.2.
    let b = pins(&[(-0.07, 0.07), (0.2, 0.2)], 0.14);
    let both = [side(&b, -0.07, 0.07).0, side(&b, 0.2, 0.2).0];
    let made = moved(&b, &both, Motion::Translate(Vec3::new(0.02, 0.0, 0.0)));
    up_to_closed("asym", &made, 16.0 + 0.14 * (disc(0.07) + disc(0.2)));
}

/// The ends of two touching pins in one plane are two faces (#3608), and both move together.
#[test]
fn the_two_ends_of_touching_pins_move_together() {
    let r = 0.07;
    let b = pins(&[(-r, r), (r, r)], 0.14);
    let low = |f: &scx_brep::Face<'_>| {
        let at = f.uses().next().map(|u| u.start().point().z);
        matches!(f.surface(), Surface::Plane(_)) && at.is_some_and(|z| (z + 0.14).abs() < 1e-9)
    };
    let ends: Vec<FaceId> = b.faces().filter(low).map(scx_brep::Face::id).collect();
    assert_eq!(ends.len(), 2);
    for d in [0.05, -0.05] {
        let made = moved(&b, &ends, Motion::Offset(mm(d)));
        up_to_closed("both ends", &made, 16.0 + 2.0 * (0.14 + d) * disc(r));
    }
}

/// The part of #3608: both tops moved together give what 0.8.0 gave for the one face they were, up and
/// down, and one alone is refused, naming the two.
#[test]
fn both_tops_of_touching_bosses_move_and_one_alone_names_the_other() {
    let plate = block_on(&up([-10.0, -10.0, -2.0]), [20.0, 20.0, 2.0]);
    let boss = |x: f64| cyl([x, 0.0, -1.0], 3.0, 6.0);
    let b = op(
        &op(&plate, &boss(-3.0), BooleanOp::Union),
        &boss(3.0),
        BooleanOp::Union,
    );
    let top = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(_)) && f.uses().all(|u| u.start().point().z > 4.0)
    };
    let tops: Vec<FaceId> = b.faces().filter(top).map(scx_brep::Face::id).collect();
    let &[one, other] = &tops[..] else {
        panic!("{tops:?}");
    };
    // 0.8.0's own volumes for its one top, 1111.017673 and 1054.469005, by hand
    for (d, on_0_8) in [(0.5, 1_111.017_673), (-0.5, 1_054.469_005)] {
        let want = 800.0 + 2.0 * (5.0 + d) * disc(3.0);
        assert!((want - on_0_8).abs() < 1e-6, "{want}");
        let along = Motion::Translate(Vec3::new(0.0, 0.0, d));
        for (what, made) in [
            ("moved", moved(&b, &tops, Motion::Offset(mm(d)))),
            ("offset", offset(&b, &[(one, d), (other, d)])),
            ("translated", moved(&b, &tops, along)),
        ] {
            up_to_closed(what, &made, want);
            // two tops still, each a disc at the new height; the closed gap adds under 1.1e-7
            let areas: Vec<f64> = (made.faces().filter(top))
                .inspect(|f| {
                    let level = |u: scx_brep::Use<'_>| u.start().point().z - 5.0 - d;
                    assert!(f.uses().all(|u| level(u).abs() < 1e-7), "{what}, {d}");
                })
                .map(area)
                .collect();
            let near = |a: &f64| (a - disc(3.0)).abs() < 2e-7;
            assert!(
                areas.len() == 2 && areas.iter().all(near),
                "{what}, {d}: {areas:?}"
            );
        }
        for faces in [[one, other], [other, one]] {
            let alone = with_cx(|cx| move_faces(&b, &faces[..1], Motion::Offset(mm(d)), cx));
            let e = alone.map(|m| m.body).unwrap_err();
            let refusal = LocalRefusal::Replace(ReplaceRefusal::GapEndsPart { faces });
            assert_eq!(e, LocalError::Refused(refusal), "{d}");
            let by = [(faces[0], mm(d))];
            let alone = with_cx(|cx| offset_faces(&b, &by, Join::Extend, cx));
            let e = format!("{:?}", alone.map(|m| m.body).unwrap_err());
            assert!(
                e.contains(&format!("GapEndsPart {{ faces: {faces:?} }}")),
                "{d}: {e}"
            );
        }
    }
}

/// The tops a later cut made move together, out and in: two bosses, a rod of radius 2 at the wall of a
/// bore of radius 5, and a boss at a rib.
#[test]
fn the_tops_a_cut_across_a_closed_crevice_made_move_together() {
    let plate = block_on(&up([-10.0, -10.0, -2.0]), [20.0, 20.0, 2.0]);
    let join = |list: &[Brep]| {
        list.iter()
            .fold(plate.clone(), |b, x| op(&b, x, BooleanOp::Union))
    };
    let boss = |x: f64, y: f64| cyl([x, y, -1.0], 3.0, 6.0);
    let rib = block_on(&up([-10.0, -4.0, -1.0]), [20.0, 4.0, 6.0]);
    let bored = op(
        &plate,
        &cyl([0.0, 0.0, -1.0], 5.0, 2.0),
        BooleanOp::Subtract,
    );
    let rod = op(&bored, &cyl([3.0, 0.0, -1.5], 2.0, 1.5), BooleanOp::Union);
    for (what, whole, z, base, tops) in [
        (
            "bosses",
            join(&[boss(-3.0, 0.0), boss(3.0, 0.0)]),
            4.0,
            800.0,
            2.0 * disc(3.0),
        ),
        (
            "a rib",
            join(&[rib, boss(1.0, 3.0)]),
            4.0,
            800.0,
            80.0 + disc(3.0),
        ),
        (
            "a rod",
            rod,
            -0.5,
            600.0 + 0.5 * (disc(2.0) - disc(5.0)),
            400.0 - disc(5.0) + disc(2.0),
        ),
    ] {
        let tool = block_on(&up([-11.0, -11.0, z]), [22.0, 22.0, 9.0]);
        let b = op(&whole, &tool, BooleanOp::Subtract);
        let at = |f: &scx_brep::Face<'_>| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| (u.start().point().z - z).abs() < 1e-7)
        };
        let ends: Vec<FaceId> = b.faces().filter(at).map(scx_brep::Face::id).collect();
        assert_eq!(ends.len(), 2, "{what}");
        let high = z.max(0.0);
        for d in [0.2, -0.2] {
            let made = moved(&b, &ends, Motion::Offset(mm(d)));
            let want = base + (high + d) * tops;
            up_to_closed(&format!("{what}, {d}"), &made, want);
        }
    }
}

/// A rod r 0.1 standing in a blind bore r 0.3, touching its wall: the union closes the
/// crevice, and a move that parts rod and wall opens it (both faces bend the same way at each
/// way out of the touch, the rod more; the rod's end is a face of its own again).
#[test]
fn a_rod_touching_its_bores_wall_parts_from_it() {
    let b = op(
        &block_on(&up([-2.0, -2.0, 0.0]), [4.0, 4.0, 1.0]),
        &cyl([0.0, 0.0, 0.5], 0.3, 1.0),
        BooleanOp::Subtract,
    );
    let b = op(&b, &cyl([0.0, -0.2, 0.5], 0.1, 0.5), BooleanOp::Union);
    let solid = |rod: f64, hole: f64| 16.0 - 0.5 * disc(hole) + 0.5 * disc(rod);
    let (rod, _) = side(&b, -0.2, 0.1);
    let (hole, k) = side(&b, 0.0, 0.3);
    exact("rod in", &offset(&b, &[(rod, -0.01)]), solid(0.09, 0.3));
    let made = moved(&b, &[rod], Motion::Translate(Vec3::new(0.0, 0.01, 0.0)));
    exact("rod away", &made, solid(0.1, 0.3));
    let wider = Cylinder::new(*k.frame(), mm(0.31), k.sense()).unwrap();
    let made = with_cx(|cx| replace_faces(&b, &[(hole, Surface::Cylinder(wider))], cx))
        .unwrap()
        .body;
    exact("bore wider", &made, solid(0.1, 0.31));
    let made = moved(
        &b,
        &[rod, hole],
        Motion::Translate(Vec3::new(0.02, 0.0, 0.0)),
    );
    up_to_closed("both moved", &made, solid(0.1, 0.3));
}

/// Touching pins from z -0.3, cut below the plane `z = -0.2 + 0.2 (x - 1.5)`: the crevice's
/// ends are ellipse arcs on the slanted face, and a move that parts the pins opens it there.
#[test]
fn touching_pins_cut_across_part_at_their_slanted_ends() {
    let r = 0.07;
    let b = pins(&[(-r, r), (r, r)], 0.3);
    let (s, n) = (0.2_f64, Vec3::new(-0.2, 0.0, 1.0));
    let along = Vec3::new(1.0, 0.0, s);
    let at = Point3::new(1.5, 0.0, -0.2) - n * (5.0 / n.length()) - along * (5.0 / along.length());
    let f = Frame::new(at, n, along).unwrap();
    let f = Frame::new(f.origin() - f.y().as_vec() * 5.0, n, along).unwrap();
    let b = op(&b, &block_on(&f, [10.0, 10.0, 5.0]), BooleanOp::Subtract);
    // Each pin is 0.2 high at its axis.
    let (a, c) = (side(&b, -r, r).0, side(&b, r, r).0);
    let one = 16.0 + 0.2 * (disc(r - 0.01) + disc(r));
    exact("one side", &offset(&b, &[(a, -0.01)]), one);
    exact(
        "one side moved",
        &moved(&b, &[a], Motion::Offset(mm(-0.01))),
        one,
    );
    let made = offset(&b, &[(a, -0.01), (c, -0.01)]);
    exact("both sides", &made, 16.0 + 0.2 * 2.0 * disc(r - 0.01));
    // Moved along x 0.01 together, each pin is 0.198 high at its axis.
    let made = moved(&b, &[a, c], Motion::Translate(Vec3::new(0.01, 0.0, 0.0)));
    up_to_closed("rigid", &made, 16.0 + 0.198 * 2.0 * disc(r));
}

/// Four touching pins in a row (three closed crevices), the block and pins moved by `o`, the
/// ends of the last crevice cut by a cylinder r 0.25, 4 long, along `axis` centred on `c`
/// (moved by `o` too), so its ends are sections of two cylinders, not conics; then pin 3
/// offset by -0.01.
fn four_pins_cut_pin_3_moved(o: [f64; 3], c: [f64; 3], axis: [f64; 3]) -> Brep {
    let r = 0.07;
    let mut b = block_on(&up([o[0] - 2.0, o[1] - 2.0, o[2]]), [4.0, 4.0, 1.0]);
    for y in [-3.0 * r, -r, r, 3.0 * r] {
        b = op(
            &b,
            &cyl([o[0] + 1.5, o[1] + y, o[2] - 0.4], r, 0.4),
            BooleanOp::Union,
        );
    }
    let a = Vec3::new(axis[0], axis[1], axis[2]);
    let x = if a.z.abs() < 0.9 {
        Vec3::new(0.0, 0.0, 1.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let x = x - a * (x.dot(a) / a.dot(a));
    let at = Point3::new(c[0] + o[0], c[1] + o[1], c[2] + o[2]) - a * (2.0 / a.length());
    let cutter = scx_make::cylinder(
        &Frame::new(at, a, x).unwrap(),
        mm(0.25),
        mm(4.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(&b, &cutter, BooleanOp::Subtract);
    let third: Vec<(FaceId, f64)> = cylinders(&b)
        .into_iter()
        .filter(|(_, k)| {
            (k.frame().origin().y - (o[1] + r)).abs() < 1e-6 && (k.radius().mm() - r).abs() < 1e-9
        })
        .map(|(f, _)| (f, -0.01))
        .collect();
    assert!(!third.is_empty());
    offset(&b, &third)
}

/// Four touching pins, crevice 3's ends cut by a cylinder along x through (0, 0.35, -0.4)
/// (linejoin review 3). Pin 3 moved in parts crevices 2 and 3: each is opened, the cut ends run
/// on to the touch line along their own sections; crevice 1 stays closed. Before, crevice 3
/// stayed closed and the replacement refused `MissesWall`. Main (no closed crevices) builds
/// 16.019718602011277, Full-clean: the answer here is that, plus no more than crevice 1's
/// recorded bound.
#[test]
fn four_touching_pins_cut_by_a_cylinder_part_where_one_moves() {
    let b = four_pins_cut_pin_3_moved([0.0; 3], [0.0, 0.35, -0.4], [1.0, 0.0, 0.0]);
    up_to_closed("pin 3 in", &b, 16.019_718_602_011_277);
    // The run-on sections' records state their own gaps (~1e-8, proved to 1/64 of the zone),
    // not the first bound under the refusal limit (5e-5, five zones: linejoin review 4).
    let zone = b.resolution().zone().mm();
    for e in b.edges() {
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(_),
            ..
        } = e.shape()
            && let Some(r) = e.accuracy()
        {
            assert!(r.acc.length().mm() < zone, "{:?}: {:?}", e.id(), r.acc);
        }
    }
}

/// The same moved by (100, 100, 100) and by (1000, -1000, 500) (linejoin review 4): the run-on's
/// Newton steps settle at rounding noise that grows with the coordinates (1e-13 at 100), so a
/// fixed stop width never met them and the replacement refused `MissesWall`. Main builds
/// 16.019718602011277 and 16.019718602011274.
#[test]
fn four_touching_pins_cut_by_a_cylinder_100_from_the_origin() {
    let b = four_pins_cut_pin_3_moved([100.0; 3], [0.0, 0.35, -0.4], [1.0, 0.0, 0.0]);
    up_to_closed("at 100", &b, 16.019_718_602_011_277);
}

/// As [`four_touching_pins_cut_by_a_cylinder_100_from_the_origin`], at (1000, -1000, 500).
#[test]
fn four_touching_pins_cut_by_a_cylinder_1000_from_the_origin() {
    let b = four_pins_cut_pin_3_moved([1000.0, -1000.0, 500.0], [0.0, 0.35, -0.4], [1.0, 0.0, 0.0]);
    up_to_closed("at 1000", &b, 16.019_718_602_011_274);
}

/// The cutter through (1.5, 0.35, -0.4) skewed along (1, 0.3, 0), and tilted along
/// (1, 0, 0.15) (linejoin review 4): the same noise stop. Main builds 16.019515643959128
/// (one `CurveShape` undecided, in its base too) and 16.019681931254475 (Full-clean).
#[test]
fn four_touching_pins_cut_by_a_skewed_or_tilted_cylinder() {
    let b = four_pins_cut_pin_3_moved([0.0; 3], [1.5, 0.35, -0.4], [1.0, 0.3, 0.0]);
    up_to_closed("skewed", &b, 16.019_515_643_959_128);
    let b = four_pins_cut_pin_3_moved([0.0; 3], [1.5, 0.35, -0.4], [1.0, 0.0, 0.15]);
    up_to_closed("tilted", &b, 16.019_681_931_254_475);
}
