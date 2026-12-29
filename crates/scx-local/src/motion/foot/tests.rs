// Written for solidcorex. Apache-2.0.
//! What the reads of [`super::foot`] are held to: the translation, what counts as tangent, and the work.

use core::f64::consts::FRAC_PI_4;
use std::sync::Arc;

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_make::Span;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Sphere, Torus};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A plane with the normal `n`.
fn plane(n: Vec3) -> Surface {
    let along = if n.x.abs() < 0.5 { X } else { Z };
    Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, along).unwrap()))
}

/// A cylinder of radius 2 about Z, its frame turned by `turn` about it.
fn upright(turn: f64) -> Surface {
    let x = X * fmath::cos(turn) + Y * fmath::sin(turn);
    let frame = Frame::new(Point3::ORIGIN, Z, x).unwrap();
    Surface::Cylinder(Cylinder::new(frame, mm(2.0), Sense::Forward).unwrap())
}

fn asks<'a>(walls: &[&'a Surface], moved: Vec3, whole: bool) -> Asks<'a> {
    Asks {
        walls: walls.to_vec(),
        moved: vec![moved],
        whole,
    }
}

/// t2 1381D: a move so long along the round that its rounding is more than the zone does not take the
/// round off its wall with it.
#[test]
fn no_wall_is_left_by_more_than_the_zone_however_long_the_move() {
    let zone = 1.0e-5;
    let far = f64::from(1_u32 << 28);
    let wall = plane(X);
    for (off, up, along) in [
        (1.0e-4, 1.0, far),
        (-1.0e-4, 1.0, far),
        (1.0e-4, -1.0, -far),
        (1.0e-4, 1.0, 0.0),
        (1.0e-4, 1.0, 1024.0 * far),
    ] {
        let t = Vec3::new(off, up, along);
        let by = asks(&[&wall], Y, false).translation(t, zone).unwrap();
        assert!(
            by.x.abs() <= zone && (by.y - up).abs() <= zone,
            "{t:?}: {by:?}"
        );
        // A curved face asked for with it goes all the way or not at all.
        let whole = asks(&[&wall], Y, true);
        assert_eq!(whole.translation(t, zone), None, "{t:?}");
    }
    // Along the wall to rounding the move asked for is the move made, bit for bit.
    let t = Vec3::new(1.0e-9, 1.0, far);
    for whole in [false, true] {
        assert_eq!(asks(&[&wall], Y, whole).translation(t, zone), Some(t));
    }
}

/// t2 1383Q: a cylinder is left by what its axis moves aside, not by what it moves along either of its frame's
/// directions. 9e-6 along each of them is 1.27e-5 and too far, 7e-6 is not, on any frame about the axis.
#[test]
fn a_cylinder_is_left_by_the_distance_of_its_axis_on_any_frame() {
    let zone = 1.0e-5;
    let far = f64::from(1_u32 << 24);
    for turn in [0.0, FRAC_PI_4, 0.3, 2.0] {
        let wall = upright(turn);
        for (x, y) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0)] {
            for up in [far, -far] {
                let near = Vec3::new(7.0e-6 * x, 7.0e-6 * y, up);
                let past = Vec3::new(9.0e-6 * x, 9.0e-6 * y, up);
                assert!(leaves(&wall, near) <= zone && leaves(&wall, past) > zone);
                for whole in [false, true] {
                    let asks = asks(&[&wall], Z, whole);
                    assert_eq!(asks.translation(near, zone), Some(near), "{turn}");
                    match asks.translation(past, zone) {
                        None => assert!(whole, "{turn}"),
                        Some(by) => {
                            assert!(!whole && leaves(&wall, by) <= zone, "{turn}: {by:?}");
                            assert!((by.z - up).abs() <= zone);
                        }
                    }
                }
            }
        }
    }
    // The short way out is held to the same: a second wall within `APART` of parallel to the axis is not
    // solved for, and leaves none that does.
    let (wall, lean) = (upright(0.0), 9.0e-7);
    let other = plane(Vec3::new(1.0, 0.0, lean));
    let t = Vec3::new(0.0, 1.0, 20.0);
    assert_eq!(asks(&[&wall, &other], Z, false).translation(t, zone), None);
}

/// t2 1383Q: the products of a long move and a leaning normal cancel, and their plain sum reads less than
/// the zone where the wall is left by more. The numbers are his.
#[test]
fn what_a_long_move_leaves_a_plane_by_is_not_lost_in_the_sum() {
    let zone = 1.0e-5;
    let n = Vec3::new(0.8, 0.6, 0.0);
    for s in [1.0_f64, -1.0] {
        let t = Vec3::new(1.0e8 * s, -133_333_333.333_316_67 * s, 1.0);
        let plain: f64 = n.dot(t);
        assert!(plain.abs() < zone, "{plain:e}");
        let wall = plane(n);
        assert!(leaves(&wall, t) > zone);
        assert_eq!(asks(&[&wall], Z, true).translation(t, zone), None);
        let by = asks(&[&wall], Z, false).translation(t, zone).unwrap();
        assert!(leaves(&wall, by) <= zone && (by.z - 1.0).abs() <= zone);
        // A moved plane goes where it was asked to, read as exactly.
        let by = asks(&[&plane(Z)], n, false).translation(t, zone).unwrap();
        assert!((goes(n, by).mid() - goes(n, t).mid()).abs() <= 1.0e-12);
    }
}

/// The circle of a ball of radius 2 on every surface it rolls out, a horn torus's among them, and none
/// where the circle, its size or its plane is off by what a crease of 5e-5 would be.
#[test]
fn a_circle_of_the_ball_is_told_from_one_a_hair_off() {
    let at = |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap();
    let c = Point3::new(12.0, 7.0, 3.0);
    let r = mm(2.0);
    let down = Some([0.0, 0.0]);
    for sense in [Sense::Forward, Sense::Reversed] {
        let mut on: Vec<Surface> = vec![
            Surface::Sphere(Sphere::new(at(c, Z, X), r, sense).unwrap()),
            Surface::Cylinder(Cylinder::new(at(c + Y * 40.0, Y, X), r, sense).unwrap()),
            Surface::Torus(Torus::horn(at(c - X * 2.0, Z, X), r, sense).unwrap()),
        ];
        let major = mm(5.0);
        on.push(Surface::Torus(
            Torus::new(at(c - X * 5.0, Z, X), major, r, sense).unwrap(),
        ));
        for s in &on {
            let told = |o: Point3, z: Vec3, r: f64, on: Option<[f64; 2]>| {
                let circle = Circle::new(at(o, z, X), mm(r), Sense::Forward).unwrap();
                off_ball(s, &circle, on)
                    .filter(|off| one_normal(off, off))
                    .map(|off| off.sign)
            };
            assert_eq!(told(c, Y, 2.0, down), Some(sense.sign()), "{s:?}");
            assert_eq!(told(c + X * 1.0e-4, Y, 2.0, down), None, "{s:?}");
            assert_eq!(told(c, Y, 2.0001, down), None, "{s:?}");
            if !matches!(s, Surface::Sphere(_)) {
                let tilted = (Y + Z * 5.0e-5) * (1.0 / (Y + Z * 5.0e-5).length());
                assert_eq!(told(c, tilted, 2.0, down), None, "{s:?}");
            }
            // A torus's normal here is the one on the meridian its own face runs down, and on no other.
            if matches!(s, Surface::Torus(_)) {
                for on in [
                    None,
                    Some([1.0e-5; 2]),
                    Some([0.0, 1.0e-5]),
                    Some([0.5, 0.5]),
                ] {
                    assert_eq!(told(c, Y, 2.0, on), None, "{on:?} {s:?}");
                }
            }
        }
        let flat = Surface::Plane(Plane::new(at(c, Z, X)));
        let circle = Circle::new(at(c, Y, X), r, Sense::Forward).unwrap();
        assert!(off_ball(&flat, &circle, down).is_none());
    }
}

/// t2 1383Q: each of two faces may be a little off the ball, the two together not more than the angle. His
/// cylinders of radius 2 stand 9e-9 aside and lean by 4.5e-9, either way: alone each is within, the normals
/// are 1.27e-8 apart. And a place so far off that its rounding could hide a crease tells nothing.
#[test]
fn what_two_faces_are_off_the_ball_by_counts_together() {
    let circle = |o: Point3| {
        let frame = Frame::new(o, Z, X).unwrap();
        Circle::new(frame, mm(2.0), Sense::Forward).unwrap()
    };
    let wall = |o: Point3, aside: f64, lean: f64| {
        let z = Vec3::new(lean, 0.0, 1.0);
        let frame = Frame::new(o + Y * aside, z, X).unwrap();
        Surface::Cylinder(Cylinder::new(frame, mm(2.0), Sense::Forward).unwrap())
    };
    let one = |o: Point3, a: Surface, b: Surface| {
        let [a, b] = [a, b].map(|s| off_ball(&s, &circle(o), None).unwrap());
        assert!(a.angle <= TANGENT_ANGLE && b.angle <= TANGENT_ANGLE || o.x > 0.0);
        one_normal(&a, &b)
    };
    let here = Point3::ORIGIN;
    let (a, l) = (9.0e-9, 4.5e-9);
    assert!(!one(here, wall(here, a, l), wall(here, -a, -l)));
    assert!(!one(here, wall(here, a, -l), wall(here, -a, l)));
    assert!(one(here, wall(here, a, 0.0), wall(here, -a, 0.0)));
    assert!(one(here, wall(here, 0.0, l), wall(here, 0.0, -l)));
    // The rounding of the two is 3.6e-9 a kilometre out: allowed, and no more than itself. At 1e7 it is
    // 3.6e-8, more than the angle asked.
    let out = Point3::new(1.0e6, 0.0, 0.0);
    assert!(one(out, wall(out, 0.0, 0.0), wall(out, 0.0, 0.0)));
    assert!(!one(out, wall(out, 0.0, 1.5e-8), wall(out, 0.0, -1.5e-8)));
    let out = Point3::new(1.0e7, 0.0, 0.0);
    assert!(!one(out, wall(out, 0.0, 0.0), wall(out, 0.0, 0.0)));
}

/// A plate with a rib whose foot is rounded by 2, `slots` slots across the floor and into the round,
/// so that the round meets the floor `slots + 1` times. With it the floor.
fn split(slots: u32) -> (Brep, FaceId) {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    let p = Point2::new;
    let long = 2.0 * f64::from(slots) + 2.0;
    let (foot, up) = (p(28.0, 20.0), p(30.0, 22.0));
    let corners = [p(38.0, 32.0), p(38.0, 0.0), p(0.0, 0.0), p(0.0, 20.0)];
    let sides = vec![
        Segment::arc(p(28.0, 22.0), foot, up, Sense::Forward),
        Segment::line(up, p(30.0, 32.0)),
        Segment::line(p(30.0, 32.0), corners[0]),
        Segment::line(corners[0], corners[1]),
        Segment::line(corners[1], corners[2]),
        Segment::line(corners[2], corners[3]),
        Segment::line(corners[3], foot),
    ];
    // Clockwise as drawn: turned round for the outline.
    let sides = sides.into_iter().rev().map(|s| s.reversed()).collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(long));
    let mut body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
        .unwrap()
        .body;
    for i in 0..slots {
        let from = Point3::new(20.0, 15.0, 1.5 + 2.0 * f64::from(i));
        let at = Frame::new(from, Z, X).unwrap();
        let tool = scx_make::block(&at, [9.0, 10.0, 1.0].map(mm), &mut cx).unwrap();
        body = boolean(&body, &tool.body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let mut floors = body.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().y.abs() > 0.5 && (p.frame().origin().y - 20.0).abs() < 1e-9)
    });
    let floor = floors.next().unwrap().id();
    assert!(floors.next().is_none());
    drop(floors);
    (body, floor)
}

fn read(
    b: &Brep,
    f: FaceId,
    t: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, LocalError> {
    let doc = scx_brep::Document::default();
    let settings = scx_brep::op::Settings::new();
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &scx_brep::op::NoTrace);
    foot(b, &BTreeSet::from([f]), t, budget, &cx)
}

/// t2 1381D: a round that meets the floor in many pieces is read once, not once a piece. Each grant
/// short of the whole ends as spent within a unit or one tangency, the last contact's too, and a stop before
/// anything is paid.
#[test]
fn a_round_in_many_pieces_is_read_once_and_every_part_of_it_is_paid() {
    let mut works = Vec::new();
    for slots in [8, 16, 32] {
        let (b, floor) = split(slots);
        let mut budget = Budget::unlimited();
        let found = read(&b, floor, Y, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(found.rounds.len(), 1);
        works.push(budget.used());
    }
    // Linear in the pieces: twice as many cost at most twice as much and a little.
    assert!(works.windows(2).all(|w| w[1] <= 2 * w[0] + 16), "{works:?}");
    let (b, floor) = split(8);
    for grant in 0..works[0] {
        let mut budget = Budget::new(grant);
        match read(&b, floor, Y, &mut budget, &Stop::new()) {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
            Ok(_) => panic!("{grant} of {} was enough", works[0]),
        }
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let stopped = read(&b, floor, Y, &mut budget, &stop);
    assert!(matches!(stopped, Err(LocalError::Stopped)));
    assert_eq!(budget.used(), 0);
}

/// `flat` with `spans` spans a way and every weight `w`.
fn dense(flat: &NurbsSurface<3>, spans: u32, w: f64) -> NurbsSurface<3> {
    let mut net = flat.clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let over = net.knot_vector(axis).domain();
        for i in 1..spans {
            let at = over.min() + over.length() * f64::from(i) / f64::from(spans);
            net = net.insert_knot(axis, at, 1).unwrap();
        }
    }
    let weights = net.points().map(|_| w);
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| net.knot_vector(axis).clone());
    NurbsSurface::new(u, v, net.points().clone(), Some(weights)).unwrap()
}

/// The rib of [`split`], its plate going on below as a step that meets the round at one corner only, with its
/// top on a net of `spans` spans a way, its weights all `w`. With it the floor.
fn stepped(spans: u32, w: f64) -> (Brep, FaceId) {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    let (b, _) = split(0);
    let from = Frame::new(Point3::new(28.0, 0.0, -5.0), Z, X).unwrap();
    let step = scx_make::block(&from, [10.0, 20.0, 5.0].map(mm), &mut cx).unwrap();
    let b = boolean(&b, &step.body, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let level = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Plane(p)
        if p.frame().z().y.abs() > 0.5 && (p.frame().origin().y - 20.0).abs() < 1e-9)
    };
    let below = |f: &scx_brep::Face<'_>| {
        let mut uses = f.uses();
        uses.any(|u| u.edge().middle().is_some_and(|p| p.z < -1.0))
    };
    let top = b.faces().find(|f| level(f) && below(f)).unwrap();
    let floor = b.faces().find(|f| level(f) && !below(f)).unwrap().id();
    let (id, over) = (top.id(), top.uv_box().unwrap());
    let flat = top.surface().to_nurbs(&over).unwrap();
    let net = dense(&flat, spans, w);
    let mut d = b.edit();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, floor)
}

/// t2 1383Q: a face the round meets at a corner only, off its own surface once the round has gone along,
/// is told from its kind. Its net is not moved to see it: it costs the same however dense it is, and weights
/// that would overflow moved don't. Every grant short of the whole is spent, the corner's walk too.
#[test]
fn a_net_met_only_at_a_corner_is_not_moved_to_see_that_it_goes() {
    let up = Y * 1.0e6;
    let mut works = Vec::new();
    for spans in [1, 40] {
        let (b, floor) = stepped(spans, 1.0e303);
        let mut budget = Budget::unlimited();
        let found = read(&b, floor, up, &mut budget, &Stop::new());
        let found = found.unwrap().unwrap();
        assert_eq!(found.rounds.len(), 1);
        let still = found.slid.unwrap().still;
        let net = b.faces().find(|f| matches!(f.surface(), Surface::Nurbs(_)));
        assert!(!still.contains(&net.unwrap().id()));
        works.push(budget.used());
        for grant in 0..budget.used() {
            let mut budget = Budget::new(grant);
            let e = read(&b, floor, up, &mut budget, &Stop::new());
            let e = e.map(|_| ()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
        }
    }
    assert_eq!(works[0], works[1]);
}
