// Written for solidcorex. Apache-2.0.
//! A straight divider between two patches of one cone or cylinder, the round face moved: the
//! divider stays a ruling, through the edge that stays at its end (PF9929, PR #691).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common::{mm, rel, with_cx};
use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::Cx;
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_local::{LocalError, replace_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// The middle of the balls and of every round tool, whose axis is +x.
const C: Point3 = Point3::new(6., 5., 8.);

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut n) = (scx_brep::op::Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut n, &Stop::new()).unwrap().value
}

fn cut(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, op, cx).unwrap().body
}

/// A ball about [`C`], its poles on x and its seam straight down.
fn ball(r: f64, cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(C, Vec3::X, -Vec3::Z).unwrap();
    scx_make::sphere(&f, mm(r), cx).unwrap().body
}

/// A slab up to `x` and to z = 9.4.
fn slab(x: f64, cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(-10., -14., -9.4), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&f, [x + 10., 28., 18.8].map(mm), cx)
        .unwrap()
        .body
}

/// A tool about the axis through `C + by`, radius `r[0]` at `x` and `r[1]` past the part, its
/// own seam straight up.
fn tool(x: f64, r: [f64; 2], by: Vec3, cx: &mut Cx<'_>) -> Brep {
    tool_at(x, r, &Affine::translation(by), cx)
}

/// [`tool`] about the axis through [`C`], carried by `map`.
fn tool_at(x: f64, r: [f64; 2], map: &Affine, cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(x, C.y, C.z), Vec3::X, Vec3::Z).unwrap();
    let f = f.transformed(map).unwrap().0;
    if r[0] == r[1] {
        return scx_make::cylinder(&f, mm(r[0]), mm(12.), cx).unwrap().body;
    }
    scx_make::cone(&f, r.map(mm), mm(r[1] - r[0]), cx)
        .unwrap()
        .body
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    let round = |s: &Surface| matches!(s, Surface::Cone(_) | Surface::Cylinder(_));
    b.faces()
        .filter(|f| round(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// `b` with its one round face split along the ruling straight down, through `at` along `dir`.
fn split(b: &Brep, at: Point3, dir: Vec3, cx: &mut Cx<'_>) -> Brep {
    let line = Curve::Line(Line::new(at, dir).unwrap());
    let run = Extent1d::new(0., 12.).unwrap();
    let done = imprint_curves(b, rounds(b)[0], &[Cut::over(line, run)], cx).unwrap();
    assert_eq!(done.regions.len(), 2);
    done.done.body
}

fn moved(b: &Brep, by: Vec3, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
    carried(b, &Affine::translation(by), cx)
}

/// `b` with its round faces carried by `map`.
fn carried(b: &Brep, map: &Affine, cx: &mut Cx<'_>) -> Result<Brep, LocalError> {
    let with: Vec<_> = rounds(b)
        .into_iter()
        .map(|f| (f, b.face(f).unwrap().surface().transformed(map).unwrap().0))
        .collect();
    replace_faces(b, &with, cx).map(|d| d.body)
}

fn valid(b: &Brep, want: f64, cx: &mut Cx<'_>) {
    let c = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == Class::Solid, "{c:?}");
    assert!(rel(vol(b), want) < 1e-10, "{} for {want}", vol(b));
}

/// The ends of the one edge between two round faces.
fn divider(b: &Brep) -> [Point3; 2] {
    let round = rounds(b);
    let mut all = b
        .edges()
        .filter(|e| e.fins().filter(|u| round.contains(&u.face)).count() == 2);
    let e = all.next().unwrap();
    assert!(all.next().is_none());
    [e.start().point(), e.end().point()]
}

/// A counterbore (a cylinder) and a bevel (a cone) of the rim of a ball's recess in a block's
/// side, moved sideways: the body is the one cut afresh, the divider ends on the ball's seam
/// and runs as a ruling, and moving the bevel back gives the first body.
#[test]
fn a_moved_divider_ends_on_the_seam_that_stays() {
    with_cx(|cx| {
        let recess = cut(&slab(10., cx), &ball(7., cx), BooleanOp::Subtract, cx);
        let bore = [Vec3::new(0., 0.03, 0.02), Vec3::new(0.02, -0.03, -0.01)];
        let bevel = [Vec3::new(0.1, 0.01, 0.), Vec3::new(0.1, -0.01, 0.005)];
        for (x, r, moves) in [(6.5, [6.1, 6.1], bore), (8.6, [4.5, 14.], bevel)] {
            let part = |by: Vec3, cx: &mut Cx<'_>| {
                let t = tool(x, r, by, cx);
                cut(&recess, &t, BooleanOp::Subtract, cx)
            };
            let still = part(Vec3::ZERO, cx);
            let dir = if r[0] == r[1] {
                Vec3::X
            } else {
                Vec3::X - Vec3::Z
            };
            let b = split(&still, Point3::new(x, C.y, C.z - r[0]), dir, cx);
            for by in moves {
                let out = moved(&b, by, cx).unwrap();
                valid(&out, vol(&part(by, cx)), cx);
                let ends = divider(&out);
                let seam = if ends[0].x < ends[1].x {
                    ends[0]
                } else {
                    ends[1]
                };
                assert!((seam.y - C.y).abs() < 1e-8 && (seam.distance(C) - 7.).abs() < 1e-8);
                let axis = C + by;
                let round = ends.map(|p| Vec3::new(0., p.y - axis.y, p.z - axis.z));
                assert!(round[0].cross(round[1]).length() < 1e-7, "{ends:?}");
                // A bore moved back onto the ball's axis is refused, divided or not: its rim's
                // end takes the far crossing of the recess's mouth.
                if r[0] != r[1] {
                    valid(&moved(&out, -by, cx).unwrap(), vol(&still), cx);
                }
            }
        }
    });
}

/// A bevel between two balls that stay, both with a seam at the divider: moved along its axis
/// it keeps the divider; moved sideways the two seams meet it on different rulings, and it is
/// refused by the edge's name.
#[test]
fn a_divider_between_two_seams_that_stay_is_a_ruling_or_refused() {
    with_cx(|cx| {
        let shell = cut(&ball(8.5, cx), &ball(7., cx), BooleanOp::Subtract, cx);
        let part = |by: Vec3, cx: &mut Cx<'_>| {
            let t = tool(5.1, [1., 16.], by, cx);
            cut(&shell, &t, BooleanOp::Subtract, cx)
        };
        let b = split(
            &part(Vec3::ZERO, cx),
            Point3::new(5.1, C.y, C.z - 1.),
            Vec3::X - Vec3::Z,
            cx,
        );
        let along = Vec3::new(0.1, 0., 0.);
        valid(&moved(&b, along, cx).unwrap(), vol(&part(along, cx)), cx);
        let refused = moved(&b, Vec3::new(0., 0.4, 0.), cx).unwrap_err();
        assert!(
            matches!(refused, LocalError::Refused(_)) && format!("{refused:?}").contains("NoCurve"),
            "{refused:?}"
        );
    });
}

/// The bevel between two balls of the test above, mirrored: a mirror turns a cone's axis against
/// its frame's z. The divider, held by a seam at each end, is kept as it is on the bevel itself.
#[test]
fn a_mirrored_divider_between_two_seams_is_kept() {
    with_cx(|cx| {
        let shell = cut(&ball(8.5, cx), &ball(7., cx), BooleanOp::Subtract, cx);
        let part = |by: Vec3, cx: &mut Cx<'_>| {
            let t = tool(5.1, [1., 16.], by, cx);
            cut(&shell, &t, BooleanOp::Subtract, cx)
        };
        let at = Point3::new(5.1, C.y, C.z - 1.);
        let b = split(&part(Vec3::ZERO, cx), at, Vec3::X - Vec3::Z, cx);
        let doc = Document::default();
        let mut d = b.edit();
        d.transform(&Affine::reflection(C, Vec3::Y).unwrap(), &doc)
            .unwrap();
        let b = d.finish(&doc).unwrap().0;
        for f in rounds(&b) {
            let s = b.face(f).unwrap().surface();
            assert!(matches!(s, Surface::Cone(c) if c.sense() == Sense::Reversed));
        }
        let along = Vec3::new(0.1, 0., 0.);
        valid(&moved(&b, along, cx).unwrap(), vol(&part(along, cx)), cx);
    });
}

/// A pit with its tip inside a ball, in two halves: one divider ends on the ball's seam, which
/// stays, the other on the ball alone, where nothing says which ruling it takes. Both halves
/// moved sideways and back.
#[test]
fn a_pit_in_two_halves_moves_with_both_dividers() {
    with_cx(|cx| {
        let whole = ball(8.5, cx);
        let part = |by: Vec3, cx: &mut Cx<'_>| {
            let t = tool(8., [0., 16.], by, cx);
            cut(&whole, &t, BooleanOp::Subtract, cx)
        };
        let still = part(Vec3::ZERO, cx);
        let b = split(&still, Point3::new(8., C.y, C.z), Vec3::X - Vec3::Z, cx);
        let by = Vec3::new(0.05, 0.1, -0.05);
        let out = moved(&b, by, cx).unwrap();
        valid(&out, vol(&part(by, cx)), cx);
        valid(&moved(&out, -by, cx).unwrap(), vol(&still), cx);
    });
}

/// A counterbore whose divider ends on the ball 0.006 mm beside the ball's seam and touches no edge
/// that stays, turned by 1.9 degrees with the side and the top moved too: the divider's end is
/// where its line meets the ball, on its own side of the seam's end.
#[test]
fn a_divider_close_beside_the_seam_stays_beside_it() {
    with_cx(|cx| {
        let part = |side: f64, top: f64, map: &Affine, cx: &mut Cx<'_>| {
            let f = Frame::new(Point3::new(-10., -14., -9.4), Vec3::Z, Vec3::X).unwrap();
            let slab = scx_make::block(&f, [side + 10., 28., top + 9.4].map(mm), cx).unwrap();
            let seam = Vec3::new(0., 1e-3, -1.);
            let f = Frame::new(C, Vec3::X, seam).unwrap();
            let ball = scx_make::sphere(&f, mm(7.), cx).unwrap().body;
            let recess = cut(&slab.body, &ball, BooleanOp::Subtract, cx);
            let t = tool_at(6.5, [6.1, 6.1], map, cx);
            cut(&recess, &t, BooleanOp::Subtract, cx)
        };
        let still = part(10., 9.4, &Affine::IDENTITY, cx);
        let b = split(&still, Point3::new(6.5, C.y, C.z - 6.1), Vec3::X, cx);
        let turn = Affine::rotation(C, Vec3::new(0.9275, 0.8796, -0.3622), 0.03367).unwrap();
        let map = Affine::translation(Vec3::new(0.1451, -0.0928, -0.1649)) * turn;
        let (side, top) = (9.9730, 9.5224);
        let mut with: Vec<_> = rounds(&b).into_iter().map(|f| (f, map)).collect();
        for f in b.faces() {
            let Some((_, n)) = f.outward_flat() else {
                continue;
            };
            if n.x > 0.99 {
                with.push((f.id(), Affine::translation(Vec3::X * (side - 10.))));
            } else if n.z > 0.99 {
                with.push((f.id(), Affine::translation(Vec3::Z * (top - 9.4))));
            }
        }
        let with: Vec<_> = with
            .into_iter()
            .map(|(f, m)| (f, b.face(f).unwrap().surface().transformed(&m).unwrap().0))
            .collect();
        let out = replace_faces(&b, &with, cx).unwrap().body;
        valid(&out, vol(&part(side, top, &map, cx)), cx);
    });
}
