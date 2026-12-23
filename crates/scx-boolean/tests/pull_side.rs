// Written for solidcorex. Apache-2.0.
//! [`pull_side_facts`] and [`faces_on_pull_plane`] on cut blocks (the pin's
//! `pull_side_finds_each_face_s_facts_on_a_block`, solidcore-ops `tests/measure.rs`), and what
//! the pin's one ray and one station miss. The expected facts follow from the shapes' plain
//! sizes.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{BodyqError, BodyqRefusal, Catch, Lie, NormalsPast, Pull, PullFacts};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{self, Region, Segment, Span, extrude};

const X: Vec3 = Vec3::X;
const Z: Vec3 = Vec3::Z;

fn frame(o: [f64; 3], z: Vec3) -> Frame {
    let x = if z == X { Vec3::Y } else { X };
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let size = size.map(Length::from_mm);
    made::block(&frame(o, Z), size, &Document::default())
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], axis: Vec3, r: f64, h: f64) -> Brep {
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    made::cylinder(&frame(o, axis), r, h, &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    run(a, b, BooleanOp::Subtract)
}

fn pull(direction: Vec3) -> Pull {
    Pull {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction,
        on_plane: 1e-9,
    }
}

fn facts(b: &Brep, p: &Pull) -> Vec<PullFacts> {
    let mut budget = Budget::unlimited();
    let out = scx_bodyq::pull_side_facts(b, p, &mut budget, &Stop::new()).unwrap();
    assert!(
        out.iter()
            .map(|f| f.face)
            .eq(b.faces().map(scx_brep::Face::id))
    );
    out
}

/// The faces on planes square to `n` at `level` along it.
fn planes_at(b: &Brep, n: Vec3, level: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().dot(n).abs() > 0.99
                && ((p.frame().origin().to_vec()).dot(n) - level).abs() < 1e-6)
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn of(facts: &[PullFacts], id: FaceId) -> &PullFacts {
    facts.iter().find(|f| f.face == id).unwrap()
}

/// The one face at `level` along the pull and its catch.
fn catch_at(b: &Brep, p: &Pull, level: f64) -> Catch {
    let ids = planes_at(b, p.direction, level);
    let [id] = ids[..] else {
        panic!("{ids:?} at {level}")
    };
    of(&facts(b, p), id).catch
}

fn base() -> Brep {
    block([-20.0, -15.0, -10.0], [40.0, 30.0, 20.0])
}

/// The four sides of a block pulled along x lie square to the pull to rounding, nothing
/// catches, and its six faces lie on six planes.
#[test]
fn a_plain_block_pulls_free() {
    let b = base();
    let f = facts(&b, &pull(X));
    assert!(f.iter().all(|f| f.catch == Catch::Free), "{f:?}");
    assert!(f.iter().all(|f| f.plane == Some(f.face)), "{f:?}");
    assert!(f.iter().all(|f| f.tangent.is_empty() && !f.full_round));
    let square = |[lo, hi]: [f64; 2]| lo > FRAC_PI_2 - 1e-9 && hi < FRAC_PI_2 + 1e-9;
    let walls = f.iter().filter(|f| f.normals.is_some_and(square));
    assert_eq!(walls.count(), 4, "{f:?}");
}

/// A bore across the pull is a hole; a bore along it is free, its normals square to the pull to
/// rounding (the cones alone read a degree past).
#[test]
fn a_bore_is_a_hole_across_the_pull_and_free_along_it() {
    let bore = |b: &Brep| {
        let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        b.faces().find(round).unwrap().id()
    };
    let b = less(&base(), &cylinder([5.0, 0.0, -15.0], Z, 3.0, 30.0));
    assert_eq!(of(&facts(&b, &pull(X)), bore(&b)).catch, Catch::Hole);
    let f = facts(&b, &pull(Z));
    let f = of(&f, bore(&b));
    assert_eq!(f.catch, Catch::Free);
    let [lo, hi] = f.normals.unwrap();
    assert!(lo > FRAC_PI_2 - 1e-9 && hi < FRAC_PI_2 + 1e-9, "{lo} {hi}");
}

/// The ceiling of a slot through the block is an overhang, with the floor straight under the
/// point given; so are the ceilings of windows 0.02 and 0.01 high through a block 10 m across.
#[test]
fn a_slot_s_ceiling_hangs_over_its_floor() {
    let b = less(&base(), &block([3.0, -20.0, -5.0], [4.0, 40.0, 10.0]));
    let Catch::Overhang { at, floor, under } = catch_at(&b, &pull(X), 7.0) else {
        panic!("{:?}", catch_at(&b, &pull(X), 7.0))
    };
    assert_eq!(vec![floor], planes_at(&b, X, 3.0));
    assert!((at.x - 7.0).abs() < 1e-9 && (under.x - 3.0).abs() < 1e-9);
    assert!((at - under).cross(X).length() < 1e-9, "{at:?} {under:?}");
    let big = block([-20.0, -5000.0, -5000.0], [40.0, 10000.0, 10000.0]);
    for thick in [0.02, 0.01] {
        let slit = block([7.0 - thick, -6000.0, -5.0], [thick, 12000.0, 10.0]);
        let found = catch_at(&less(&big, &slit), &pull(X), 7.0);
        assert!(
            matches!(found, Catch::Overhang { .. }),
            "{thick}: {found:?}"
        );
    }
}

/// A window from behind the parting plane, or whose floor lies just behind it, opens onto the
/// plane: its ceiling is free.
#[test]
fn a_window_open_to_the_plane_is_free() {
    let b = less(&base(), &block([-3.0, -20.0, -5.0], [10.0, 40.0, 10.0]));
    assert_eq!(catch_at(&b, &pull(X), 7.0), Catch::Free);
    let big = block([-20.0, -5000.0, -5000.0], [40.0, 10000.0, 10000.0]);
    let b = less(
        &big,
        &block([-0.005, -6000.0, -5.0], [7.005, 12000.0, 10.0]),
    );
    assert_eq!(catch_at(&b, &pull(X), 7.0), Catch::Free);
}

/// A slot whose floor is cut away to the parting plane but for one end: the ceiling's middle and
/// its point nearest the origin are open, and it still hangs over what is left (the pin's one
/// ray misses it).
#[test]
fn a_ceiling_only_partly_over_a_floor_is_an_overhang() {
    let slot = less(&base(), &block([3.0, -20.0, -5.0], [4.0, 40.0, 10.0]));
    let b = less(&slot, &block([-1.0, -20.0, -5.0], [5.0, 33.0, 10.0]));
    let Catch::Overhang { at, .. } = catch_at(&b, &pull(X), 7.0) else {
        panic!("{:?}", catch_at(&b, &pull(X), 7.0))
    };
    assert!((13.0..15.0).contains(&at.y) && at.z.abs() < 5.0, "{at:?}");
}

/// Sides leaning in as they rise look a little along the pull, and are no floor under the face
/// they rise from: a frustum's base, and the flat of a cylinder cut along its axis (the pin's
/// wedge and cut cylinder).
#[test]
fn a_side_rising_from_a_face_is_no_floor_under_it() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let up = frame([0.0, 0.0, 1.0], Z);
    let cone = made::cone(&up, [mm(3.0), mm(1.0)], mm(4.0), &doc)
        .unwrap()
        .body;
    assert_eq!(catch_at(&cone, &pull(Z), 1.0), Catch::Free);
    let rod = cylinder([0.0, 0.0, 0.0], Z, 2.0, 4.0);
    let cut = less(&rod, &block([-3.0, -3.0, -1.0], [4.0, 6.0, 6.0]));
    assert_eq!(catch_at(&cut, &pull(X), 1.0), Catch::Free);
}

/// A flange over a round foot is an overhang, over a foot no wider than its stem is free, and
/// one that begins just where a separate disc under it ends is never called an overhang.
#[test]
fn a_flange_hangs_over_a_wider_foot_only() {
    let stack = |foot: f64| {
        let stem = cylinder([0.0, 0.0, 1.0], Z, 4.0, 20.0);
        let top = cylinder([0.0, 0.0, 20.0], Z, 10.0, 5.0);
        let b = run(&stem, &top, BooleanOp::Union);
        if foot > 4.0 {
            let foot = cylinder([0.0, 0.0, 1.0], Z, foot, 5.0);
            run(&b, &foot, BooleanOp::Union)
        } else {
            b
        }
    };
    let found = catch_at(&stack(6.0), &pull(Z), 20.0);
    assert!(matches!(found, Catch::Overhang { .. }), "{found:?}");
    assert_eq!(catch_at(&stack(4.0), &pull(Z), 20.0), Catch::Free);
    let ring = less(
        &cylinder([0.0, 0.0, 10.0], Z, 10.0, 5.0),
        &cylinder([0.0, 0.0, 9.0], Z, 6.0, 7.0),
    );
    let disc = cylinder([0.0, 0.0, 1.0], Z, 6.0, 5.0);
    let found = catch_at(&run(&ring, &disc, BooleanOp::Union), &pull(Z), 10.0);
    assert!(matches!(found, Catch::Free | Catch::Undecided), "{found:?}");
}

/// A rod across the pull faces straight back at the plane along its lowest ruling. With that
/// ruling cut off all but one end the face still does; with a flat all along it, it does not.
#[test]
fn a_rod_faces_back_where_its_lowest_ruling_is_on_the_face() {
    let rod = cylinder([-10.0, 0.0, 10.0], X, 4.0, 20.0);
    let wall = |b: &Brep| {
        let f = facts(b, &pull(Z));
        let round = |id| matches!(b.face(id).unwrap().surface(), Surface::Cylinder(_));
        let mut of_wall = f.iter().filter(|f| round(f.face)).map(|f| f.catch);
        of_wall.find(|c| *c != Catch::Free).unwrap_or(Catch::Free)
    };
    let lies: Vec<_> = facts(&rod, &pull(Z)).iter().map(|f| f.lie).collect();
    let count = |lie| lies.iter().filter(|l| **l == lie).count();
    assert_eq!((count(Lie::RoundAcross), count(Lie::Along)), (1, 2));
    let Catch::FacesBack { at } = wall(&rod) else {
        panic!("{:?}", wall(&rod))
    };
    assert!(at.y.abs() < 1e-9 && (at.z - 6.0).abs() < 1e-9, "{at:?}");
    let notched = less(&rod, &block([-11.0, -5.0, 0.0], [18.0, 10.0, 7.0]));
    let Catch::FacesBack { at } = wall(&notched) else {
        panic!("{:?}", wall(&notched))
    };
    assert!((7.0..10.0).contains(&at.x), "{at:?}");
    let flat = less(&rod, &block([-11.0, -5.0, 0.0], [22.0, 10.0, 7.0]));
    assert_eq!(wall(&flat), Catch::Free);
}

/// A wedge cut from a rod with one side on the ruling that faces the plane, where the wall's seam
/// is, and its tip at the rod's end: the wall reaches round to the ruling both ways, along all of
/// it one way and only at the tip the other. It faces back with the wedge on either side, so
/// whichever of the two turns is read first.
#[test]
fn a_rod_that_only_touches_its_lowest_ruling_one_way_faces_back() {
    let (o, r) = (Point3::new(0.0, 0.0, -4.5), Length::from_mm(4.0));
    let seam_up = Frame::new(o, X, Z).unwrap();
    let rod = made::cylinder(&seam_up, r, Length::from_mm(20.0), &Document::default());
    let rod = rod.unwrap().body;
    for side in [1.0, -1.0] {
        let wedge = [[20.0, 0.0], [-1.0, 0.0], [-1.0, 1.05 * side]];
        let b = less(&rod, &crate::corner_spur::prism(&wedge, false));
        let walls = b.faces().filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some((f, c.arcs().length())),
            _ => None,
        });
        let [(wall, turn)] = walls.collect::<Vec<_>>()[..] else {
            panic!("{side}")
        };
        let round = wall.uv_extent().unwrap().size().x;
        assert!((round - turn).abs() < 1e-9, "{side}: {round} of {turn}");
        let found = of(&facts(&b, &pull(-Z)), wall.id()).catch;
        let Catch::FacesBack { at } = found else {
            panic!("{side}: {found:?}")
        };
        assert!(at.y.abs() < 1e-9 && (at.z + 0.5).abs() < 1e-9, "{at:?}");
    }
}

/// The bar 18 long under a rod of radius 4 about (y, z) = (0, 10) from `y0` to `y1`, drawn and
/// extruded, so that its wall's own frame starts at `y0`.
fn bar_under(y0: f64, y1: f64) -> Brep {
    let doc = Document::default();
    let low = |y: f64| Point2::new(y, -(16.0 - y * y).sqrt());
    let (a, b) = (low(y0), low(y1));
    let (c, d) = (Point2::new(y1, 0.0), Point2::new(y0, 0.0));
    let segs = vec![
        Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(18.0));
    extrude(&region, &frame([-9.0, 0.0, 10.0], X), span, &doc)
        .unwrap()
        .body
}

/// A strip of a rod's wall 18 long and 0.6 wide, that starts beside the lowest ruling, faces back
/// where it starts within the body's coincidence of it, 1e-5 mm, all along. That is the
/// straight way: the same on either side and wherever the wall's own frame has the ruling, at a
/// quarter's end or middle or between, or just before the frame's start, a turn on. (Not a rod
/// cut at its seam: the cut there joins the seam, and the wall's coincidence grows by it.)
#[test]
fn a_wall_that_starts_within_coincidence_of_its_ruling_faces_back_in_every_frame() {
    let (r, h) = (Length::from_mm(4.0), Length::from_mm(20.0));
    let rod = |turned: f64| {
        let (s, c) = fmath::sin_cos(-FRAC_PI_2 * (1.0 + turned));
        let at = Frame::new(Point3::new(-10.0, 0.0, 10.0), X, Vec3::new(0.0, c, s)).unwrap();
        made::cylinder(&at, r, h, &Document::default())
            .unwrap()
            .body
    };
    let mut wrong = Vec::new();
    for turned in [None, Some(0.3), Some(0.5), Some(1.0), Some(1.5), Some(2.0)] {
        let rod = turned.map(rod);
        for (gap, catches) in [
            (8.823_104e-6, true),
            (9.8e-6, true),
            (1.1e-5, false),
            (1.3e-5, false),
            (1e-3, false),
        ] {
            for side in [1.0, -1.0] {
                let y = if side > 0.0 { gap } else { -0.6 };
                let b = match &rod {
                    None => bar_under(y, y + 0.6 - gap),
                    Some(rod) => {
                        let beside = block([-9.0, y, 0.0], [18.0, 0.6 - gap, 10.0]);
                        run(rod, &beside, BooleanOp::Intersect)
                    }
                };
                let mut walls = b
                    .faces()
                    .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
                let (Some(wall), None) = (walls.next(), walls.next()) else {
                    panic!("{turned:?} {gap} {side}")
                };
                let own = wall.accuracy();
                assert!(
                    own.is_none_or(|a| a == Accuracy::ZERO),
                    "{turned:?}: {own:?}"
                );
                let found = of(&facts(&b, &pull(Z)), wall.id()).catch;
                let right = match found {
                    Catch::FacesBack { at } => {
                        catches && (at.y - side * gap).abs() < 1e-12 && (at.z - 6.0).abs() < 1e-9
                    }
                    _ => !catches && found == Catch::Free,
                };
                if !right {
                    wrong.push((turned, gap, side, found));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A groove splits the block's top in two faces that share a plane, at the origin and a
/// kilometre from it, where the body's nine planes stay nine.
#[test]
fn two_pieces_of_one_plane_share_it() {
    for off in [0.0, 1e6] {
        let b = less(
            &block([-20.0, off - 15.0, off - 10.0], [40.0, 30.0, 20.0]),
            &block([3.0, off - 20.0, off + 5.0], [4.0, 40.0, 10.0]),
        );
        let f = facts(&b, &pull(X));
        let tops = planes_at(&b, Z, off + 10.0);
        let [first, second] = tops[..] else {
            panic!("{tops:?}")
        };
        assert_eq!(of(&f, first).plane, Some(first));
        assert_eq!(of(&f, second).plane, Some(first));
        let mut planes: Vec<_> = f.iter().map(|f| f.plane.unwrap()).collect();
        planes.sort_unstable();
        planes.dedup();
        assert_eq!(planes.len(), 9, "{f:?}");
    }
}

/// A slot with round ends: each end is tangent to both sides and meets them, a full round. The
/// quarter round of a slot end cut in half meets one side only and is none.
#[test]
fn a_slot_s_round_end_is_a_full_round() {
    let plate = block([-20.0, -15.0, 0.0], [40.0, 30.0, 5.0]);
    let slot = [
        block([-6.0, -3.0, -1.0], [12.0, 6.0, 7.0]),
        cylinder([-6.0, 0.0, -1.0], Z, 3.0, 7.0),
        cylinder([6.0, 0.0, -1.0], Z, 3.0, 7.0),
    ];
    let b = slot.iter().fold(plate, |b, tool| less(&b, tool));
    let f = facts(&b, &pull(Z));
    let ends: Vec<_> = f
        .iter()
        .filter(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        .collect();
    assert!(ends.len() >= 2, "{f:?}");
    for e in &ends {
        assert!(e.full_round, "{e:?}");
        assert!(e.tangent.iter().any(|t| t.shares_edge), "{e:?}");
    }
    let half = less(&b, &block([-21.0, 0.0, -1.0], [42.0, 16.0, 7.0]));
    let f = facts(&half, &pull(Z));
    assert!(f.iter().all(|f| !f.full_round), "{f:?}");
}

/// The faces in the parting plane, and which way each looks: a block's end on the plane looks
/// back from the pull, that of the block behind it along the pull, and a block 0.001 off has
/// none. A pull of any length is one; one of none, not finite or with a tolerance below zero is
/// refused.
#[test]
fn faces_in_the_parting_plane_look_one_way_or_the_other() {
    let p = pull(X);
    let on = |x: f64, p: &Pull| {
        let b = block([x, -15.0, -10.0], [20.0, 30.0, 20.0]);
        let found = scx_bodyq::faces_on_pull_plane(&b, p).unwrap();
        found.iter().map(|f| f.along.unwrap()).collect::<Vec<_>>()
    };
    assert_eq!(on(0.0, &p), [false]);
    assert_eq!(on(-20.0, &p), [true]);
    assert_eq!(on(0.001, &p), [false; 0]);
    assert_eq!(on(0.0, &pull(X * 1e-200)), [false]);
    let b = base();
    let refused = |p: &Pull| {
        let a = scx_bodyq::pull_side_facts(&b, p, &mut Budget::unlimited(), &Stop::new());
        let a = a.unwrap_err();
        assert_eq!(a, scx_bodyq::faces_on_pull_plane(&b, p).unwrap_err());
        a
    };
    let no = |r| BodyqError::Refused(r);
    assert_eq!(refused(&pull(X * 0.0)), no(BodyqRefusal::NoDirection));
    assert_eq!(refused(&pull(X * f64::NAN)), no(BodyqRefusal::NotFinite));
    let below = Pull {
        on_plane: -1.0,
        ..p
    };
    assert_eq!(refused(&below), no(BodyqRefusal::Tolerance));
}

/// The pin's `normals_past_an_angle_on_a_holed_block` (#36095): pulled along z, past a quarter
/// turn and 0.01 degrees, a point of the bottom is found off the hole (the middle of its box is
/// in the hole); the top, the sides and the hole's wall are nowhere past it. A bore across the
/// pull leans back on part of its wall. A pull of any length is one; none, an angle outside a
/// half turn and a face the body does not have are refused.
#[test]
fn normals_past_an_angle_on_a_holed_block() {
    let b = less(&base(), &cylinder([0.0, 0.0, -15.0], Z, 3.0, 30.0));
    let ids: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let angle = FRAC_PI_2 + 0.01_f64.to_radians();
    let ask = |ids: &[FaceId], d: Vec3, angle: f64| {
        scx_bodyq::normals_past(&b, ids, d, angle, &mut Budget::unlimited(), &Stop::new())
    };
    for d in [Z, Z * 1e-160] {
        let past = ask(&ids, d, angle).unwrap();
        for (id, p) in ids.iter().zip(&past) {
            if planes_at(&b, Z, -10.0).contains(id) {
                let NormalsPast::Somewhere { point, .. } = p else {
                    panic!("the bottom: {p:?}")
                };
                assert!((point.z + 10.0).abs() < 1e-9 && fmath::hypot(point.x, point.y) > 3.0);
            } else {
                assert_eq!(*p, NormalsPast::Nowhere, "{id:?}");
            }
        }
    }
    let past = ask(&ids, X, angle).unwrap();
    for (f, p) in b.faces().zip(&past) {
        if matches!(f.surface(), Surface::Cylinder(_)) {
            // the material is outside the bore, so its normals look at the axis
            let NormalsPast::Somewhere { point, .. } = p else {
                panic!("the bore: {p:?}")
            };
            assert!(point.x > 0.0, "{point:?}");
        }
    }
    let no = |r| Err(BodyqError::Refused(r));
    assert_eq!(ask(&ids, X * 0.0, angle), no(BodyqRefusal::NoDirection));
    let nan = Vec3::new(f64::NAN, 0.0, 1.0);
    assert_eq!(ask(&ids, nan, angle), no(BodyqRefusal::NotFinite));
    assert_eq!(ask(&ids, Z, 4.0), no(BodyqRefusal::Tolerance));
    let absent = [FaceId::from_raw(9999)];
    assert!(matches!(
        ask(&absent, Z, angle),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}

/// The overhang found, its two points checked: on the faces' planes, one straight over the
/// other, both at or over the plane the pull starts from.
fn overhang(b: &Brep, p: &Pull, ceiling: FaceId) -> (Point3, Point3) {
    let found = of(&facts(b, p), ceiling).catch;
    let Catch::Overhang { at, floor, under } = found else {
        panic!("{found:?}")
    };
    let d = p.direction * (1.0 / p.direction.length());
    for (id, q) in [(ceiling, at), (floor, under)] {
        let Surface::Plane(s) = b.face(id).unwrap().surface() else {
            panic!("{id:?} is no plane")
        };
        let off = q - s.frame().origin();
        assert!(off.dot(s.frame().z().as_vec()).abs() < 1e-9, "{q:?}");
    }
    let size = at.to_vec().length().max(1.0);
    assert!(
        (at - under).cross(d).length() < 1e-12 * size,
        "{at:?} {under:?}"
    );
    assert!((under - p.origin).dot(d) > 0.0 && (at - under).dot(d) > 0.0);
    (at, under)
}

/// Two unit blocks, the second 1000 up and 0.0001 clear of the first to a side: straight up
/// nothing is under it, and a pull turned by 5e-7, still square to its underside within 1e-6,
/// carries the first block's top 0.0005 to that side, 0.0004 under it. To either side, to both,
/// and with either block first, so that either wall may line the ranges up.
#[test]
fn a_pull_turned_a_little_carries_a_far_floor_under() {
    let low = block([0.0; 3], [1.0; 3]);
    let t = 5e-7;
    for (x, y) in [(1.0, 1.0), (1.0, 0.0), (0.0, 1.0)] {
        let high = block([1.0001 * x, 1.0001 * y, 1000.0], [1.0; 3]);
        for b in [
            run(&low, &high, BooleanOp::Union),
            run(&high, &low, BooleanOp::Union),
        ] {
            let ids = planes_at(&b, Z, 1000.0);
            let [under] = ids[..] else { panic!("{ids:?}") };
            assert_eq!(of(&facts(&b, &pull(Z)), under).catch, Catch::Free);
            let (at, floor) = overhang(&b, &pull(Vec3::new(t * x, t * y, 1.0)), under);
            for (on, at, floor) in [(x, at.x, floor.x), (y, at.y, floor.y)] {
                if on > 0.0 {
                    assert!((1.0001..1.0005).contains(&at), "{at}");
                    assert!((0.9996..1.0).contains(&floor), "{floor}");
                }
            }
            let away = pull(Vec3::new(-t * x, -t * y, 1.0));
            assert_eq!(of(&facts(&b, &away), under).catch, Catch::Free);
        }
    }
}

/// A block cut from the far end of one a kilometre long, so that its underside's own point is
/// far from it: the pull turned by 5e-7 has that point under the parting plane and the face
/// above it, over another block's top.
#[test]
fn a_ceiling_is_read_at_its_own_height() {
    let far = 1e6;
    let long = block([-10.0, 0.0, -0.2], [far + 11.0, 1.0, 5.0]);
    let end = block([far, -1.0, -1.0], [3.0, 3.0, 10.0]);
    let high = run(&long, &end, BooleanOp::Intersect);
    let low = block([far, 0.0, -5.0], [1.0, 1.0, 4.6]);
    let b = run(&high, &low, BooleanOp::Union);
    let ids = planes_at(&b, Z, -0.2);
    let [under] = ids[..] else { panic!("{ids:?}") };
    let (at, floor) = overhang(&b, &pull(Vec3::new(5e-7, 0.0, 1.0)), under);
    assert!((at.z + 0.2).abs() < 1e-9 && (floor.z + 0.4).abs() < 1e-9);
}

/// A block that begins just where the top of another under it ends, or a hair to either side:
/// touching along a line, or overlapping by less than the body's coincidence, is free; an
/// overlap past it is an overhang however the search cuts the faces, or not decided.
#[test]
fn a_face_beside_a_floor_is_free_and_over_a_strip_of_it_is_not() {
    let low = block([0.0; 3], [1.0, 1.0, 1.0]);
    let zone = low.resolution().zone().mm();
    let at = |over: f64| {
        let high = block([1.0 - over, 0.0, 5.0], [1.0; 3]);
        catch_at(&run(&low, &high, BooleanOp::Union), &pull(Z), 5.0)
    };
    for over in [-0.5, 0.0, 0.3 * zone] {
        assert_eq!(at(over), Catch::Free, "{over}");
    }
    for over in [1.6 * zone, 4.0 * zone, 1e-3] {
        assert!(matches!(at(over), Catch::Overhang { .. }), "{over}");
    }
}

/// The pin's two controls beside the plain slot end: a round kept in two pieces, each meeting
/// one side of the slot, is a full round over both; a quarter round is none for a face elsewhere
/// that lies in the plane of the missing side.
#[test]
fn a_split_round_is_full_and_an_unrelated_plane_makes_none() {
    let plate = block([-20.0, -15.0, 0.0], [40.0, 30.0, 5.0]);
    let slot = [
        block([-6.0, -3.0, -1.0], [12.0, 6.0, 7.0]),
        cylinder([-6.0, 0.0, -1.0], Z, 3.0, 7.0),
        cylinder([6.0, 0.0, -1.0], Z, 3.0, 7.0),
    ];
    let b = slot.iter().fold(plate, |b, tool| less(&b, tool));
    let rounds = |b: &Brep| {
        let f = facts(b, &pull(Z));
        let round =
            |f: &PullFacts| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_));
        f.into_iter().filter(round).collect::<Vec<_>>()
    };
    let side = block([-21.0, 0.0, -1.0], [42.0, 16.0, 7.0]);
    let doc = Document::default();
    let split = imprint(&b, &side, Imprint::Edges, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let ends = rounds(&split);
    assert_eq!(ends.len(), 4, "{ends:?}");
    for e in &ends {
        assert!(e.full_round, "{e:?}");
        let met = e.tangent.iter().filter(|t| t.shares_edge);
        assert_eq!(met.count(), 1, "one side each: {e:?}");
    }
    let half = less(&b, &side);
    let with = run(&half, &block([30.0, 3.0, 0.0], [5.0; 3]), BooleanOp::Union);
    let far = planes_at(&with, Vec3::Y, 3.0);
    let ends = rounds(&with);
    assert_eq!((far.len(), ends.len()), (1, 2), "{ends:?}");
    for e in &ends {
        let far = e.tangent.iter().find(|t| t.face == far[0]).unwrap();
        assert!(!far.shares_edge && !e.full_round, "{e:?}");
    }
}

/// The upper half of a rod whose seam is turned, so that its ends lie between the quarter turns:
/// its normals run from the pull to square to it and no further, and none is past a quarter turn
/// and 0.01 degrees. Read over its pcurves' enclosures the range passed a quarter turn by 0.0158.
#[test]
fn a_half_rod_s_normals_end_square_to_the_pull() {
    let seam = Vec3::new(-0.8, 0.0, 0.6);
    let axis = Frame::new(Point3::new(0.0, -15.0, 0.0), Vec3::Y, seam).unwrap();
    let mm = Length::from_mm;
    let rod = made::cylinder(&axis, mm(20.0), mm(30.0), &Document::default())
        .unwrap()
        .body;
    let up = block([-30.0, -20.0, 0.0], [60.0, 40.0, 30.0]);
    let b = run(&rod, &up, BooleanOp::Intersect);
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let rounds: Vec<FaceId> = b.faces().filter(round).map(scx_brep::Face::id).collect();
    let f = facts(&b, &pull(Z));
    assert!(!rounds.is_empty());
    let mut least = f64::INFINITY;
    for id in &rounds {
        let [lo, hi] = of(&f, *id).normals.unwrap();
        least = least.min(lo);
        assert!((FRAC_PI_2..FRAC_PI_2 + 1e-9).contains(&hi), "{hi}");
    }
    assert!(least < 1e-9, "{least}");
    let angle = FRAC_PI_2 + 0.01_f64.to_radians();
    let mut budget = Budget::unlimited();
    let past = scx_bodyq::normals_past(&b, &rounds, Z, angle, &mut budget, &Stop::new()).unwrap();
    assert!(past.iter().all(|p| *p == NormalsPast::Nowhere), "{past:?}");
}
