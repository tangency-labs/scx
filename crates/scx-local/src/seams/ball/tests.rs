// Written for solidcorex. Apache-2.0.
//! What a ball's seam is laid again from: which edges go and which are rims, and where a pole is
//! to a rim (row `PF7666`).

use super::*;
use core::f64::consts::PI;
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::Plane;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// `body` less all of it from the height `from` to `from + 20`.
fn cut(body: &Brep, from: f64) -> Brep {
    let mm = Length::from_mm;
    with_cx(|cx| {
        let off = frame([-20.0, -20.0, from], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let off = scx_make::block(&off, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
        boolean(body, &off.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A ball of 5 about the origin, its axis leaning by `lean`.
fn ball(lean: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, -sin(lean), cos(lean)], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::sphere(&f, Length::from_mm(5.0), cx).unwrap().body)
}

fn on_ball(b: &Brep) -> BTreeSet<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(Face::id)
        .collect()
}

/// `body` without its flat faces: a sheet, open where they were.
fn opened(body: &Brep) -> Brep {
    let flats: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(Face::id)
        .collect();
    with_cx(|cx| crate::remove_faces(body, &flats, cx).unwrap().done.body)
}

/// The ball's faces of `body` parted by the plane through `at` square to `n`.
fn parted(body: &Brep, at: [f64; 3], n: [f64; 3]) -> Brep {
    let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
    let on: Vec<FaceId> = on_ball(body).into_iter().collect();
    with_cx(|cx| split_faces(body, &on, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// The edges with one use.
fn free(b: &Brep) -> BTreeSet<EdgeId> {
    b.edges()
        .filter(|e| e.fins().len() == 1 && !matches!(e.shape(), EdgeShape::Collapsed))
        .map(scx_brep::Edge::id)
        .collect()
}

fn area_of(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    area(b, acc, &mut s, &mut n, &Stop::new()).unwrap().value
}

/// A half ball as a sheet, its equator free, in two halves: they are joined into the half ball, not
/// into a whole one, and the equator is still its open rim. So is a band's at both ends.
#[test]
fn a_split_sheet_keeps_its_free_rims() {
    for lean in [0.0, 0.4, 1.2] {
        let half = cut(&ball(lean), 0.0);
        let band = {
            let under = frame([-20.0, -20.0, -23.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            with_cx(|cx| {
                let mm = Length::from_mm;
                let under = scx_make::block(&under, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
                boolean(&half, &under.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            })
        };
        // a part of a ball between two parallel planes has the area 2 pi r h
        for (what, solid, want) in [("half", half, 50.0 * PI), ("band", band, 30.0 * PI)] {
            let sheet = parted(&opened(&solid), [0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
            let pieces = on_ball(&sheet);
            assert!(pieces.len() > 1, "{what} at {lean}");
            assert!((area_of(&sheet) - want).abs() < 1e-9 * want);
            let mut draft = sheet.edit();
            assert!(with_cx(|cx| ball_in_one(&mut draft, &pieces, cx)).unwrap());
            let made = draft.finish(&Document::default()).unwrap().0;
            assert_eq!(made.faces().count(), 1, "{what} at {lean}");
            assert!(
                (area_of(&made) - want).abs() < 1e-9 * want,
                "{what} at {lean}: {} for {want}",
                area_of(&made)
            );
            assert!(free(&sheet).is_subset(&free(&made)), "{what} at {lean}");
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Sheet,
                "{what} at {lean}: {report:?}"
            );
        }
    }
}

/// Pieces that are not one part of one ball are left as they are: the two caps of a ball in three,
/// which do not meet, and faces of two balls.
#[test]
fn pieces_that_are_not_one_part_of_one_ball_are_left() {
    let b = parted(&ball(0.0), [0.0, 0.0, 2.0], [0.0, 0.0, 1.0]);
    let b = parted(&b, [0.0, 0.0, -2.0], [0.0, 0.0, 1.0]);
    let caps: BTreeSet<FaceId> = (b.faces())
        .filter(|f| {
            f.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        })
        .map(Face::id)
        .collect();
    assert_eq!((caps.len(), b.faces().count()), (2, 3));
    let mut draft = b.edit();
    assert!(!with_cx(|cx| ball_in_one(&mut draft, &caps, cx)).unwrap());
    let all = on_ball(&b);
    assert!(with_cx(|cx| ball_in_one(&mut draft, &all, cx)).unwrap());

    let other = frame([4.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let two = with_cx(|cx| {
        let other = scx_make::sphere(&other, Length::from_mm(5.0), cx).unwrap();
        boolean(&ball(0.0), &other.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let both = on_ball(&two);
    assert_eq!(both.len(), 2);
    assert!(!with_cx(|cx| ball_in_one(&mut two.edit(), &both, cx)).unwrap());
}

/// A leaning ball on a rod, cut off flat above and the flat left open: when the rod's wall moves,
/// the seam is lifted and the free rim is not. The same with a free hole in the ball's side.
#[test]
fn a_moved_wall_leaves_a_free_rim_of_the_ball() {
    let mm = Length::from_mm;
    let (rod, drill) = with_cx(|cx| {
        let up = frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let side = frame([0.0; 3], [0.0, 1.0, 0.7], [1.0, 0.0, 0.0]);
        (
            scx_make::cylinder(&up, mm(5.0), mm(10.0), cx).unwrap().body,
            scx_make::cylinder(&side, mm(1.0), mm(20.0), cx)
                .unwrap()
                .body,
        )
    });
    let whole = with_cx(|cx| boolean(&rod, &ball(0.4), BooleanOp::Union, cx))
        .unwrap()
        .body;
    let strip = opened(&cut(&whole, 4.0));
    let holed = with_cx(|cx| {
        let holed = boolean(&whole, &drill, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let inside: Vec<FaceId> = (holed.faces())
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 2.0))
            .map(Face::id)
            .collect();
        crate::remove_faces(&holed, &inside, cx).unwrap().done.body
    });
    for (what, b) in [("strip", strip), ("holed", holed)] {
        let (wall, dome) = (
            b.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap(),
            b.face(*on_ball(&b).first().unwrap()).unwrap(),
        );
        let Surface::Cylinder(c) = wall.surface() else {
            unreachable!()
        };
        let to = scx_surface::Cylinder::new(*c.frame(), mm(4.0), c.sense()).unwrap();
        let to = Surface::Cylinder(to);
        let zone = Document::default().resolution().zone().mm();
        let lifted = lifted(&b, dome, |f| (f == wall.id()).then_some(&to), zone).unwrap();
        let rims: BTreeSet<EdgeId> = (dome.uses().map(|u| u.edge().id()))
            .filter(|e| free(&b).contains(e))
            .collect();
        assert!(!rims.is_empty(), "{what}");
        assert!(lifted.own.is_disjoint(&rims), "{what}");
        assert_eq!(lifted.sides.len(), 2, "{what}");
        assert!(lifted.sides.iter().any(|(s, _)| *s == rims), "{what}");
    }
}

/// Where a pole is to a rim is measured to its circle. The rims are of 4 and of 0.01 on a ball of 5:
/// off the smaller by 0.001 a place is 2e-6 over its plane.
#[test]
fn a_pole_is_on_a_rim_only_where_the_rim_can_be_cut_at_it() {
    let res = Document::default().resolution();
    for rim in [4.0_f64, 0.01] {
        let height = (25.0 - rim * rim).sqrt();
        let b = cut(&ball(0.0), height);
        let dome = b.face(*on_ball(&b).first().unwrap()).unwrap();
        let Surface::Sphere(sphere) = dome.surface() else {
            unreachable!()
        };
        let of = Ball::of(sphere).unwrap();
        let own = own_with(&b, dome.id(), &BTreeSet::new()).unwrap();
        let uses: Vec<EdgeUse> = (dome.record().loops.iter())
            .flat_map(|l| l.uses.iter().cloned())
            .filter(|u| !own.contains(&u.edge))
            .collect();
        for off in [0.0, 4e-6, 6e-6, 9.9e-6, 1.01e-5, 1.5e-5, 1e-3] {
            for side in [1.0, -1.0] {
                // a place `off` from the rim, over it where the ball is cut away or under it
                let a = atan2(rim, height) + side * off / 5.0;
                let z = Vec3::new(0.0, sin(a), cos(a));
                // nearer than a check tells a rim from a pole it passes, it is on it
                let right = match beside(&b.edit(), &uses, &of, z, res) {
                    Some(Beside::On) => off < 1e-5,
                    Some(Beside::Off { held }) => off > 1e-5 && held == (side > 0.0),
                    None => false,
                };
                assert!(right, "rim {rim}, {off} to {side}");
            }
        }
    }
}
