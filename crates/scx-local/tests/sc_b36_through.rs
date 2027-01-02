// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of its repin-c27 group G (row PF6995): a blind hole's chamfer run on
//! past the hole's deleted floor (#36407, `kernel-solidcore/src/delete_face.rs`), and a flat
//! face moved through other faces of its body (#36456, `modify_history_tests.rs`). Each body is
//! made from plain values and each result is held to a closed form and the full check.
// Closed-form volumes in std's functions, not geometry.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use crate::common;

use core::f64::consts::PI;

use common::{doc, mm, with_cx};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteUnsupported, LocalCause, LocalError, Motion, delete_faces, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

type V = [f64; 3];

const X: V = [1.0, 0.0, 0.0];
const Y: V = [0.0, 1.0, 0.0];
const Z: V = [0.0, 0.0, 1.0];

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn v3(a: V) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn p3(a: V) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

/// The frame at `o` along `z`, its x axis any axis square to it.
fn along(o: V, z: V) -> Frame {
    let x = if z[0].abs() > 0.5 { Y } else { X };
    Frame::new(p3(o), v3(z), v3(x)).unwrap()
}

fn block(lo: V, hi: V) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    scx_make::block(&along(lo, Z), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cylinder(o: V, z: V, r: f64, h: f64) -> Brep {
    scx_make::cylinder(&along(o, z), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn ball(o: V, r: f64) -> Brep {
    scx_make::sphere(&along(o, Z), mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

/// `outline` in the plane of `at` extruded `h` along its z axis.
fn extruded(outline: Vec<Segment>, at: &Frame, h: f64) -> Brep {
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        at,
        scx_make::Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The plane faces square to z at height `z` whose box holds `(x, y)`.
fn level(b: &Brep, at: V) -> FaceId {
    let hit: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                n.z.abs() > 1.0 - 1e-12 && (p.frame().origin().z - at[2]).abs() < 1e-9
            }
            _ => false,
        })
        .filter(|f| {
            let ends: Vec<Point3> = f
                .loops()
                .flat_map(|l| l.uses().collect::<Vec<_>>())
                .map(|u| u.start().point())
                .collect();
            let far = ends
                .iter()
                .map(|p| (p.x - at[0]).hypot(p.y - at[1]))
                .fold(0.0, f64::max);
            far < 11.0
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(hit.len(), 1, "{at:?}: {hit:?}");
    hit[0]
}

/// A plate 40 x 30 x `thick` less `bore`, with a hole r 10 and 4 deep at its middle, its rim
/// chamfered 1.
fn blind(thick: f64, bore: Option<&Brep>) -> Brep {
    let plate = block([0.0; 3], [40.0, 30.0, thick]);
    let plate = bore.map_or_else(|| plate.clone(), |b| cut(&plate, b));
    // The hole and its chamfer turned as one tool about the hole's axis.
    let outline = polygon(&[
        [0.0, thick - 4.0],
        [10.0, thick - 4.0],
        [10.0, thick - 1.0],
        [12.0, thick + 1.0],
        [0.0, thick + 1.0],
    ]);
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let up = Frame::new(p3([20.0, 15.0, 0.0]), v3([0.0, -1.0, 0.0]), v3(X)).unwrap();
    let tool = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    cut(&plate, &tool)
}

/// The hole's wall and floor.
fn picks(b: &Brep, thick: f64) -> [FaceId; 2] {
    let wall = faces_where(
        b,
        |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9),
    );
    assert_eq!(wall.len(), 1, "{wall:?}");
    [wall[0], level(b, [20.0, 15.0, thick - 4.0])]
}

/// `b` is one solid that passes the full check, of volume `want` and `faces` faces.
#[track_caller]
fn holds(b: &Brep, want: f64, faces: usize) {
    let v = vol(b);
    assert!((v - want).abs() < 1e-9 * want, "{v} against {want}");
    assert_eq!(b.faces().count(), faces);
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
}

fn del(b: &Brep, f: &[FaceId]) -> Result<Brep, LocalError> {
    with_cx(|cx| delete_faces(b, f, cx)).map(|d| d.body)
}

/// The floor of `b` at `at` moved by `by`.
fn mv(b: &Brep, at: V, by: Motion) -> Brep {
    with_cx(|cx| move_faces(b, &[level(b, at)], by, cx))
        .unwrap()
        .body
}

/// The volume of the plate `thick` high less the chamfer's cone, 11 deep, down to the
/// underside.
fn coned(thick: f64) -> f64 {
    let out = (11.0 - thick).max(0.0);
    1200.0 * thick - PI * (1331.0 - out.powi(3)) / 3.0
}

/// #36407, and `cone_plug.rs`'s `an_apex_past_the_underside_gives_a_ring` and
/// `a_deleted_floor_short_of_the_apex_ends_the_plug`. The hole's wall and floor deleted, its
/// chamfer runs on as the cone `z = t - 11 + r`: out through the underside of a thin plate,
/// to its apex in a thick one.
#[test]
fn deleting_a_blind_chamfered_holes_wall_trims_the_cone_by_the_underside() {
    for thick in [5.0, 7.0, 10.95, 20.0] {
        let b = blind(thick, None);
        let gone = picks(&b, thick);
        let done = with_cx(|cx| delete_faces(&b, &gone, cx)).unwrap();
        holds(&done.body, coned(thick), 7);
        // The cone is still the chamfer's face, and every other face its own.
        for f in b.faces().map(scx_brep::Face::id) {
            let kept = done.changes.faces.kept(f).len();
            assert_eq!(kept, usize::from(!gone.contains(&f)), "{thick} {f}");
        }
        assert!(done.changes.faces.created.is_empty(), "{thick}");
    }
}

/// The hole's wall alone: its floor was not picked, so it stays, the cone's disc of radius 7.
/// (SolidCraft takes the floor along, `delete_faces_grown`.)
#[test]
fn deleting_the_wall_alone_keeps_the_holes_floor() {
    for thick in [5.0, 20.0] {
        let b = blind(thick, None);
        let made = del(&b, &picks(&b, thick)[..1]).unwrap();
        holds(&made, 1200.0 * thick - PI * (1331.0 - 343.0) / 3.0, 8);
    }
}

/// A floor thinner than a fiftieth of the hole's radius, and a bore 0.1 under the floor along
/// either axis: each is the plate less the bore and the cone, as cuts make it.
#[test]
fn a_thin_floor_over_air_does_not_hide_that_the_cone_needs_trimming() {
    let thin = blind(4.15, None);
    holds(&del(&thin, &picks(&thin, 4.15)).unwrap(), coned(4.15), 7);
    let whole = blind(20.0, None);
    let pit = del(&whole, &picks(&whole, 20.0)).unwrap();
    for (o, z) in [([-1.0, 15.0, 14.9], X), ([20.0, -1.0, 14.9], Y)] {
        let bore = cylinder(o, z, 1.0, 42.0);
        let b = blind(20.0, Some(&bore));
        let cuts = cut(&pit, &bore);
        holds(&del(&b, &picks(&b, 20.0)).unwrap(), vol(&cuts), 9);
    }
}

/// A bore across the plate, its axis 2 above the cone's apex: `40 pi` less what it shares with
/// the cone, in the slice at height `h` over the apex the disc of radius `h` and the strip of
/// half-width `sqrt(1 - (h - 2)^2)`.
#[test]
fn deleting_a_blind_chamfered_holes_wall_trims_the_cone_by_a_hole_across_it() {
    let bore = cylinder([-1.0, 15.0, 11.0], X, 1.0, 42.0);
    let b = blind(20.0, Some(&bore));
    let n = 200_000;
    let shared: f64 = (0..n)
        .map(|i| {
            let a = PI * (f64::from(i) + 0.5) / f64::from(n);
            let (h, w) = (2.0 - a.cos(), a.sin().min(2.0 - a.cos()));
            let half = w * (h * h - w * w).max(0.0).sqrt() + h * h * (w / h).asin();
            2.0 * half * a.sin() * PI / f64::from(n)
        })
        .sum();
    let made = del(&b, &picks(&b, 20.0)).unwrap();
    holds(&made, coned(20.0) - (40.0 * PI - shared), 9);
}

/// A boss under the plate at the hole's middle would be cut off by the cone: refused. A second
/// plate 2 under the first, joined by a post, is past the underside: the cone stops at the
/// first.
#[test]
fn the_cone_leaves_no_loose_piece_and_does_not_cross_a_gap() {
    let thin = blind(5.0, None);
    let bossed = union(&thin, &cylinder([20.0, 15.0, -8.0], Z, 2.0, 8.0));
    assert!(matches!(
        del(&bossed, &picks(&bossed, 5.0)),
        Err(LocalError::Unsupported(LocalCause::Delete(
            DeleteUnsupported::MeetsOtherFaces { .. }
        )))
    ));
    let post = block([0.0, 0.0, -2.0], [5.0, 5.0, 0.0]);
    let lower = block([0.0, 0.0, -7.0], [40.0, 30.0, -2.0]);
    let double = union(&union(&thin, &post), &lower);
    let made = del(&double, &picks(&double, 5.0)).unwrap();
    holds(&made, coned(5.0) + 6050.0, 13);
}

fn pocketed() -> Brep {
    cut(
        &block([0.0; 3], [60.0, 50.0, 20.0]),
        &block([17.0, 20.0, 5.0], [31.0, 30.0, 30.0]),
    )
}

/// The block with a pocket whose walls at x 17 and 31 lean out by `lean` per height from z 5.
fn leaning(lean: [f64; 2]) -> Brep {
    let at = Frame::new(p3([0.0, 30.0, 0.0]), v3([0.0, -1.0, 0.0]), v3(X)).unwrap();
    let up = 25.0;
    let tool = extruded(
        polygon(&[
            [17.0, 5.0],
            [31.0, 5.0],
            [31.0 + lean[1] * up, 30.0],
            [17.0 + lean[0] * up, 30.0],
        ]),
        &at,
        10.0,
    );
    cut(&block([0.0; 3], [60.0, 50.0, 20.0]), &tool)
}

fn turn_shift(by: f64, angle: f64) -> Motion {
    Motion::TurnThenShift {
        point: p3([24.0, 25.0, 5.0]),
        axis: v3(Y).normalized().unwrap(),
        angle,
        shift: Vec3::new(0.0, 0.0, by),
    }
}

const FLOOR: V = [24.0, 25.0, 5.0];
/// The tangent of the walls' draft in the bored cases.
const DRAFT: f64 = 0.105_104_235_265_676_46;

fn down(by: f64) -> Motion {
    Motion::Translate(Vec3::new(0.0, 0.0, by))
}

/// A bore of radius 1 along x under the pocket's floor.
fn bore() -> Brep {
    cylinder([-1.0, 25.0, 2.5], X, 1.0, 62.0)
}

/// #36456: short of the underside a deeper pocket, onto it and past it a through hole.
#[test]
fn a_pockets_floor_moved_out_through_the_underside_leaves_a_through_hole() {
    let b = pocketed();
    for (by, want, faces) in [
        (-4.5, 57270.0, 11),
        (-5.0, 57200.0, 10),
        (-5.5, 57200.0, 10),
        (-9.0, 57200.0, 10),
    ] {
        for by in [
            down(by),
            Motion::Offset(mm(by)),
            Motion::Translate(Vec3::new(3.0, 0.0, by)),
        ] {
            holds(&mv(&b, FLOOR, by), want, faces);
        }
    }
}

/// SolidCraft's Transform Face of the floor, given 57130 before: the 0.5 of the pocket below the
/// block was taken off its volume too. Short of the underside, onto it and past it, with every face
/// a plane, and with its exact NURBS image in place of every face, the floor alone or all but it.
#[test]
fn a_floor_moved_past_the_underside_takes_nothing_off_below_it() {
    let flat = pocketed();
    // The floor: the one face with all its corners at z 5.
    let floor = |b: &Brep| {
        let on =
            |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().z - 5.0).abs() < 1e-9);
        let found: Vec<FaceId> = b.faces().filter(on).map(scx_brep::Face::id).collect();
        let [one] = found[..] else {
            panic!("{found:?}")
        };
        one
    };
    let all: Vec<FaceId> = flat.faces().map(scx_brep::Face::id).collect();
    let bottom = floor(&flat);
    let rest: Vec<FaceId> = all.iter().copied().filter(|&f| f != bottom).collect();
    let nets = [("all", &all[..]), ("floor", &[bottom]), ("rest", &rest)];
    let twins = nets.map(|(name, f)| (name, nurbs_twin_of(&flat, f).unwrap().body));
    let bodies = twins.iter().map(|(name, b)| (*name, b));
    for (name, b) in bodies.chain([("none", &flat)]) {
        for by in [4.99, 5.0, 5.49, 5.5, 5.51] {
            println!("nets {name} by {by}");
            let made = with_cx(|cx| move_faces(b, &[floor(b)], down(-by), cx))
                .unwrap_or_else(|e| panic!("{name} {by}: {e:?}"));
            assert!(
                made.report.warnings.is_empty(),
                "{name} {by}: {:?}",
                made.report
            );
            assert!(made.body.removed().is_empty(), "{by}");
            let deep = f64::min(15.0 + by, 20.0);
            let faces = if by < 5.0 { 11 } else { 10 };
            holds(&made.body, 60_000.0 - 140.0 * deep, faces);
            // A floor taken onto the underside or out through it is gone: the cut is a hole.
            let kept = made.changes.faces.kept(floor(b));
            assert_eq!(kept.len(), usize::from(by < 5.0), "{name} {by}: {kept:?}");
        }
    }
}

/// A pocketed block, a half ring cut round the pocket in its top: a torus's net is one a Boolean
/// leaves a net.
fn ringed() -> (Brep, Brep, FaceId) {
    let ring =
        scx_testkit::bodies::made::torus(&along([24.0, 25.0, 20.0], Z), mm(15.0), mm(2.0), &doc());
    let b = cut(&pocketed(), &ring.unwrap().body);
    let floor = level(&b, FLOOR);
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let net = nurbs_twin_of(&b, &faces).unwrap().body;
    (b, net, floor)
}

/// The sweep of a net floor makes what a Boolean makes: the faces keep the ids the analytic body's
/// keep, and are on the kinds of surface the net body less a box has.
#[test]
fn a_swept_nets_faces_are_as_a_boolean_leaves_them() {
    let (flat, net, floor) = ringed();
    let move_out = |b: &Brep| with_cx(|cx| move_faces(b, &[floor], down(-5.5), cx)).unwrap();
    let (want, got) = (move_out(&flat).body, move_out(&net).body);
    let ids = |b: &Brep| {
        b.faces()
            .map(scx_brep::Face::id)
            .collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(ids(&want), ids(&got));
    let kind = |s: &Surface| core::mem::discriminant(s);
    // A box a little inside the pocket's outline touches no wall: the Boolean's own writing.
    let less = cut(&net, &block([18.0, 21.0, -0.5], [30.0, 29.0, 5.0]));
    let kinds = |b: &Brep| {
        let mut k: Vec<String> = b
            .faces()
            .map(|f| format!("{:?}", kind(f.surface())))
            .collect();
        k.sort();
        k.dedup();
        k
    };
    assert_eq!(kinds(&got), kinds(&less));
    // The ring's nets are the twin's, to the bit.
    for f in net.faces().filter(|f| {
        flat.face(f.id())
            .is_some_and(|x| matches!(x.surface(), Surface::Torus(_)))
    }) {
        assert_eq!(got.face(f.id()).unwrap().surface(), f.surface());
    }
}

/// With promotion off the body made keeps its nets: the move past the underside, and one onto it, is read
/// on the planes they are and each face goes back on its net (issue #1252). A plane stays a plane, and a
/// move that passes nothing is made on the nets as they are.
#[test]
fn a_net_floor_past_the_underside_keeps_its_nets_with_promotion_off() {
    let flat = pocketed();
    let faces: Vec<FaceId> = flat.faces().map(scx_brep::Face::id).collect();
    let net = nurbs_twin_of(&flat, &faces).unwrap().body;
    let floor = level(&flat, FLOOR);
    // A plane floor between net walls.
    let rest: Vec<FaceId> = faces.iter().copied().filter(|&f| f != floor).collect();
    let walls = nurbs_twin_of(&flat, &rest).unwrap().body;
    let d = doc();
    let settings = scx_brep::op::Settings::new().with_geometry_promotion_disabled(true);
    let ask = |b: &Brep, by: f64| {
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
        let trace = scx_brep::op::NoTrace;
        let mut cx = scx_brep::op::Cx::new(&d, &settings, &mut scratch, &stop, &trace);
        move_faces(b, &[floor], down(-by), &mut cx)
    };
    for (b, by) in [&net, &walls]
        .into_iter()
        .flat_map(|b| [5.0, 5.49, 5.5, 5.51].map(|by| (b, by)))
    {
        let through = ask(b, by).unwrap().body;
        holds(&through, 57_200.0, 10);
        let nets = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        assert!(through.faces().all(nets), "{by}");
        // A stored plane is no promotion.
        holds(&ask(&flat, by).unwrap().body, 57_200.0, 10);
    }
    let short = ask(&net, 4.5).unwrap().body;
    assert!(
        short
            .faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    holds(&short, 57_270.0, 11);
}

/// The same past a bore under the floor and out, on nets: the bore's 50 outside the pocket stays
/// cut once, and a floor stopped under the bore counts it once too.
#[test]
fn a_floor_that_is_a_net_moved_past_a_bore_counts_the_bore_once() {
    let b = cut(&pocketed(), &bore());
    let faces: Vec<FaceId> = (b.faces().map(scx_brep::Face::id)).collect();
    let net = nurbs_twin_of(&b, &faces).unwrap().body;
    let floor = level(&b, FLOOR);
    for by in [-4.5, -5.5] {
        let want = with_cx(|cx| move_faces(&b, &[floor], down(by), cx))
            .unwrap()
            .body;
        let got = with_cx(|cx| move_faces(&net, &[floor], down(by), cx))
            .unwrap()
            .body;
        let cut = 140.0 * f64::min(15.0 - by, 20.0) + 46.0 * PI;
        assert!((vol(&want) - (60_000.0 - cut)).abs() < 1e-5, "{by}");
        holds(&got, 60_000.0 - cut, want.faces().count());
    }
}

/// The floor's edge rounded 1.5 (the round's rim steps straight down from where the plane was
/// tangent), and a round pocket.
#[test]
fn a_rounded_or_round_pockets_floor_moved_through_the_underside_leaves_a_through_hole() {
    let quarter = PI / 4.0;
    let at = Frame::new(p3([17.0, 0.0, 0.0]), v3(X), v3(Y)).unwrap();
    let q = Point2::new;
    let tool = extruded(
        vec![
            Segment::line(q(21.5, 5.0), q(30.0, 5.0)),
            Segment::line(q(30.0, 5.0), q(30.0, 30.0)),
            Segment::line(q(30.0, 30.0), q(20.0, 30.0)),
            Segment::line(q(20.0, 30.0), q(20.0, 6.5)),
            Segment::arc(q(21.5, 6.5), q(20.0, 6.5), q(21.5, 5.0), Sense::Forward),
        ],
        &at,
        14.0,
    );
    let base = block([0.0; 3], [60.0, 50.0, 20.0]);
    let rounded = cut(&base, &tool);
    let ledge = 14.0 * (1.5 * 5.0 + (1.0 - quarter) * 1.5 * 1.5);
    let round = cut(&base, &cylinder(FLOOR, Z, 5.0, 20.0));
    for by in [-5.0, -5.5] {
        holds(&mv(&rounded, FLOOR, down(by)), 57200.0 + ledge, 12);
        holds(&mv(&round, FLOOR, down(by)), 60000.0 - 500.0 * PI, 7);
    }
}

#[test]
fn a_pockets_floor_moved_past_a_bore_counts_the_bore_once() {
    let b = cut(&pocketed(), &bore());
    let want = 60000.0 - 140.0 * 19.5 - PI * 46.0;
    for by in [down(-4.5), Motion::Offset(mm(-4.5))] {
        holds(&mv(&b, FLOOR, by), want, 13);
    }
    // A post on the floor (its hole in the floor's outline) goes down with it, the bore
    // still through it.
    let b = union(&b, &block([22.0, 23.0, 5.0], [26.0, 27.0, 12.0]));
    let f = faces_where(&b, |s| {
        matches!(s, Surface::Plane(p) if p.frame().z().z.abs() > 0.5
            && (p.frame().origin().z - 5.0).abs() < 1e-9)
    });
    let made = with_cx(|cx| move_faces(&b, &f, down(-4.5), cx)).unwrap();
    holds(&made.body, 60000.0 - 2730.0 + 184.0 - PI * 50.0, 19);
}

/// A boss's top moved down onto the block leaves the block; moved up into a plate over it, it
/// joins the plate, and past the plate it stands out of the top.
#[test]
fn a_bosss_top_moved_onto_the_block_or_through_a_plate() {
    let base = block([0.0; 3], [60.0, 50.0, 20.0]);
    let boss = union(&base, &block([17.0, 20.0, 20.0], [31.0, 30.0, 26.0]));
    let top = [24.0, 25.0, 26.0];
    holds(&mv(&boss, top, down(-6.0)), 60000.0, 6);
    let c = union(
        &union(&boss, &block([50.0, 0.0, 20.0], [60.0, 50.0, 30.0])),
        &block([0.0, 0.0, 30.0], [60.0, 50.0, 34.0]),
    );
    for (by, more, faces) in [
        (3.0, 420.0, 15),
        (4.0, 560.0, 14),
        (6.0, 560.0, 14),
        (10.0, 840.0, 19),
    ] {
        holds(&mv(&c, top, down(by)), 77840.0 + more, faces);
    }
}

/// SolidCraft refuses these (`a_drafted_or_turned_floor_through_the_underside_is_refused`): the
/// space of a floor between drafted walls, or of one that turns, is no straight prism there.
/// Here the walls go on to the underside, `10 (280 + 200 tan)` out of the block.
#[test]
fn a_drafted_or_turned_floor_through_the_underside_leaves_a_through_hole() {
    let tan = 0.1_f64.tan();
    let drafted = leaning([-tan, tan]);
    holds(
        &mv(&drafted, FLOOR, down(-4.0)),
        60000.0 - 2660.0 - 2090.0 * tan,
        11,
    );
    for by in [-5.0, -5.5] {
        holds(
            &mv(&drafted, FLOOR, down(by)),
            60000.0 - 2800.0 - 2000.0 * tan,
            10,
        );
    }
    let b = pocketed();
    holds(&mv(&b, FLOOR, turn_shift(-1.0, 0.2)), 60000.0 - 2240.0, 11);
    holds(&mv(&b, FLOOR, turn_shift(-9.0, 0.2)), 57200.0, 10);
    // Partly out: the floor's low side is past the underside.
    let slope = 0.2_f64.tan();
    let low = 7.0 * slope - 0.5;
    let want = 60000.0 - 2730.0 + 10.0 * low * low / (2.0 * slope);
    holds(&mv(&b, FLOOR, turn_shift(-4.5, 0.2)), want, 11);
}

/// SolidCraft refuses the first three (`a_floor_turned_or_drafted_past_a_bore_or_past_a_hollow_is_refused`);
/// the bore and the hollow are in the pocket's own air once.
#[test]
fn a_floor_turned_or_drafted_past_a_bore_or_past_a_hollow_counts_them_once() {
    let two = 2_f64.to_radians();
    let bored = cut(&pocketed(), &bore());
    let drafted = leaning([-DRAFT, DRAFT]);
    let dbored = cut(&drafted, &bore());
    let hollow = cut(&pocketed(), &ball([24.0, 25.0, 2.5], 1.5));
    let past = 60000.0 - 140.0 * 19.2;
    holds(
        &mv(&bored, FLOOR, turn_shift(-4.2, two)),
        past - 46.0 * PI,
        13,
    );
    let past = 60000.0 - 2730.0 - 2047.5 * DRAFT;
    let left = (46.0 + 5.0 * DRAFT) * PI;
    holds(&mv(&dbored, FLOOR, down(-4.5)), past - left, 13);
    holds(&mv(&hollow, FLOOR, down(-4.5)), 57270.0, 11);
    // Clear of them, and with nothing to pass, the plain move.
    let clear = 60000.0 - 2170.0;
    holds(
        &mv(&bored, FLOOR, turn_shift(-0.5, two)),
        clear - 60.0 * PI,
        12,
    );
    holds(&mv(&hollow, FLOOR, down(-0.5)), clear - 4.5 * PI, 12);
    let high = 60000.0 - 2240.0 - 2240.0 * DRAFT;
    holds(&mv(&dbored, FLOOR, down(-1.0)), high - 60.0 * PI, 12);
    holds(&mv(&pocketed(), FLOOR, turn_shift(-4.2, two)), 57312.0, 11);
    holds(&mv(&drafted, FLOOR, down(-4.5)), past, 11);
}

/// SolidCraft refuses the first three (`a_floor_moved_past_a_slot_or_onto_the_underside_past_a_bore_is_refused`).
#[test]
fn a_floor_moved_past_a_slot_or_onto_the_underside_past_a_bore_counts_it_once() {
    let two = 2_f64.to_radians();
    let slot = cut(&pocketed(), &block([18.0, -1.0, 3.0], [20.0, 51.0, 4.0]));
    let side = cut(&pocketed(), &block([-1.0, 21.5, 3.0], [22.0, 23.5, 4.0]));
    let past = 60000.0 - 2660.0;
    holds(&mv(&slot, FLOOR, turn_shift(-4.0, two)), past - 80.0, 19);
    holds(&mv(&side, FLOOR, turn_shift(-4.0, two)), past - 34.0, 15);
    let drafted = leaning([-DRAFT, DRAFT]);
    let through = 60000.0 - 2800.0 - 2000.0 * DRAFT;
    let left = (46.0 + 5.0 * DRAFT) * PI;
    let bored = cut(&drafted, &bore());
    holds(&mv(&bored, FLOOR, down(-5.0)), through - left, 12);
    holds(&mv(&drafted, FLOOR, down(-5.0)), through, 10);
    holds(
        &mv(&slot, FLOOR, turn_shift(-0.5, two)),
        57830.0 - 100.0,
        15,
    );
}

/// Walls that lean the same way carry the floor sideways as it goes down: at the bore it lies
/// between x 15.25 and 29.25 (lean 0.5), or 18.75 and 32.75. A bore clear of that keeps its 50,
/// one in it only the 40 outside the pocket. SolidCraft may refuse them.
#[test]
fn a_floor_between_walls_that_lean_the_same_way_slides_as_it_goes() {
    let area = PI * 0.25;
    for (lean, x, outside, faces) in [
        (0.5, 17.7, 40.0, 13),
        (0.5, 30.3, 50.0, 12),
        (-0.5, 17.7, 50.0, 12),
        (-0.5, 30.3, 40.0, 13),
    ] {
        let b = cut(
            &leaning([lean, lean]),
            &cylinder([x, -1.0, 1.5], Y, 0.5, 52.0),
        );
        let want = 60000.0 - 2730.0 - area * outside;
        holds(&mv(&b, FLOOR, down(-4.5)), want, faces);
    }
}

#[test]
fn two_floors_offset_together_past_a_bore_count_it_once() {
    let base = block([0.0; 3], [60.0, 50.0, 20.0]);
    let one = cut(&base, &block([10.0, 20.0, 5.0], [20.0, 30.0, 30.0]));
    let two = cut(&one, &block([40.0, 20.0, 5.0], [50.0, 30.0, 30.0]));
    let b = cut(&two, &bore());
    let floors = [level(&b, [15.0, 25.0, 5.0]), level(&b, [45.0, 25.0, 5.0])];
    let made = with_cx(|cx| move_faces(&b, &floors, Motion::Offset(mm(-4.5)), cx)).unwrap();
    holds(&made.body, 60000.0 - 3900.0 - 40.0 * PI, 19);
}

/// The heights of the plane faces square to z, each once, lowest first.
fn heights(b: &Brep) -> Vec<f64> {
    let mut out: Vec<f64> = b
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 1.0 - 1e-12 => {
                Some(p.frame().origin().z)
            }
            _ => None,
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    out
}

/// The one plane face square to z at height `z` with the largest box.
fn widest(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (p.frame().origin().z - z).abs() < 1e-9)
        })
        .max_by(|a, b| {
            let wide = |f: &scx_brep::Face<'_>| {
                let b = f.bounding_box().unwrap();
                (b.max().x - b.min().x) * (b.max().y - b.min().y)
            };
            wide(a).total_cmp(&wide(b))
        })
        .unwrap()
        .id()
}

/// `picks` moved in both orders: one body, of volume `want`, its level faces at `at`.
#[track_caller]
fn both_ways(b: &Brep, picks: [FaceId; 2], by: Motion, want: f64, at: &[f64]) -> Brep {
    let [p, q] = picks;
    let made = [[p, q], [q, p]].map(|f| {
        let made = with_cx(|cx| move_faces(b, &f, by, cx)).unwrap().body;
        let v = vol(&made);
        assert!((v - want).abs() < 1e-9 * want, "{f:?}: {v} against {want}");
        let is = heights(&made);
        assert!(
            is.len() == at.len() && is.iter().zip(at).all(|(a, b)| (a - b).abs() < 1e-9),
            "{f:?}: {is:?} against {at:?}"
        );
        let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
        assert!(report.is_clean(), "{f:?}: {report:?}");
        made
    });
    let [made, _] = made;
    made
}

/// An underside and a pocket's floor moved down together, past a bore (t2 on PF7149): each
/// stands at its target whichever is picked first, and back.
#[test]
fn an_underside_and_a_floor_moved_together_each_stand_at_their_target() {
    let left = 46.0 * PI;
    let plain = pocketed();
    let bored = cut(&plain, &bore());
    for (b, less) in [(&plain, 0.0), (&bored, left)] {
        let picks = [widest(b, 0.0), level(b, FLOOR)];
        let deep = both_ways(b, picks, down(-10.0), 86500.0 - less, &[-10.0, -5.0, 20.0]);
        // Back up, the floor fills what the pocket opened: the bore does not come back in it.
        let picks = [widest(&deep, -10.0), level(&deep, [24.0, 25.0, -5.0])];
        both_ways(&deep, picks, down(10.0), 57900.0 - less, &[0.0, 5.0, 20.0]);
    }
}

/// The floor and the underside offset into the block by 4: they pass each other, and the
/// pocket is a hole through the 16 that are left.
#[test]
fn a_floor_and_an_underside_offset_past_each_other_leave_a_through_hole() {
    let b = pocketed();
    let picks = [widest(&b, 0.0), level(&b, FLOOR)];
    let by = Motion::Offset(mm(-4.0));
    both_ways(&b, picks, by, 45760.0, &[4.0, 20.0]);
}

/// A base with a boss 10 x 10 up to z 26 under a plate from z 30 to 40 on a post.
fn under_a_plate() -> Brep {
    let base = block([0.0; 3], [60.0, 50.0, 10.0]);
    let post = block([50.0, 0.0, 10.0], [60.0, 50.0, 30.0]);
    let plate = block([0.0, 0.0, 30.0], [60.0, 50.0, 40.0]);
    let boss = block([10.0, 20.0, 10.0], [20.0, 30.0, 26.0]);
    union(&union(&union(&base, &post), &plate), &boss)
}

/// The boss's top and the plate's underside moved up 6 together. The boss ends at 32, in what
/// was the plate, and the plate starts at 36: each at its target, so the boss's material stands
/// where the underside's sweep cuts. With a bore in the plate for the underside to pass the
/// Boolean makes it, and the bore is gone with the slab.
#[test]
fn a_boss_and_the_plate_over_it_moved_up_together_each_stand_at_their_target() {
    let b = under_a_plate();
    let bore = cylinder([40.0, -1.0, 31.0], Y, 0.5, 52.0);
    for b in [b.clone(), cut(&b, &bore)] {
        let picks = [
            b.faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(p)
                        if (p.frame().origin().z - 30.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.99)
                })
                .unwrap()
                .id(),
            level(&b, [15.0, 25.0, 26.0]),
        ];
        both_ways(
            &b,
            picks,
            down(6.0),
            57200.0,
            &[0.0, 10.0, 32.0, 36.0, 40.0],
        );
    }
    // A bore through the part of the plate the boss ends in: the targets do not say whether the
    // boss is whole there.
    let b = cut(&b, &cylinder([15.0, -1.0, 31.0], Y, 0.5, 52.0));
    let picks = [
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if (p.frame().origin().z - 30.0).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.99)
            })
            .unwrap()
            .id(),
        level(&b, [15.0, 25.0, 26.0]),
    ];
    let e = with_cx(|cx| move_faces(&b, &picks, down(6.0), cx)).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Refused(scx_local::LocalRefusal::Move(
                scx_local::MoveRefusal::SweepsOverlap { .. }
            ))
        ),
        "{e:?}"
    );
}

/// The floor stopped about the zone short of the underside: a web under the zone is no wall, so
/// the pocket goes through and the web is named; one of the zone or more stands.
#[test]
fn a_web_under_the_zone_is_opened_and_named() {
    let b = pocketed();
    for t in [0.5, 0.999_998, 0.999_999_5, 1.0, 1.01] {
        let by = t * 1e-5 - 5.0;
        let web = 5.0 + by;
        let stands = web >= 1e-5;
        let done = with_cx(|cx| move_faces(&b, &[level(&b, FLOOR)], down(by), cx)).unwrap();
        holds(
            &done.body,
            57200.0 + if stands { 140.0 * web } else { 0.0 },
            if stands { 11 } else { 10 },
        );
        let gone: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        assert_eq!(done.report.warnings.is_empty(), stands, "{t}");
        // A bound, wider than the web by the zone at most on each side.
        let lost = if stands { 0.0 } else { 140.0 * web };
        assert!(gone >= lost && gone <= lost * (1.0 + 1e-5), "{t}: {gone}");
    }
}

/// A turn too small to move the floor's ends by the zone is still the turn asked for.
#[test]
fn a_floor_turned_by_less_than_the_zone_keeps_its_tilt() {
    let b = cut(&pocketed(), &bore());
    for ends in [8e-6, 12e-6] {
        let angle = ends / 14.0;
        let made = mv(&b, FLOOR, turn_shift(-4.2, angle));
        let tilt = made
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Plane(p) => Some(p.frame()).filter(|f| (f.origin().z - 0.8).abs() < 1e-3),
                _ => None,
            })
            .map(|f| (f.z().as_vec().x / f.z().as_vec().z).abs())
            .fold(0.0, f64::max);
        assert!(
            (tilt - angle).abs() < 1e-6 * angle,
            "{tilt} against {angle}"
        );
    }
}

/// Something in the hole, or cut into it, away from the chamfer's seam: the ring would bury it,
/// so the deletion is refused wherever it stands, by its whole ring and not by a few points.
#[test]
fn a_hole_that_is_not_empty_all_round_is_not_filled() {
    let blind = blind(20.0, None);
    let post = |x: f64, y: f64| {
        union(
            &blind,
            &block([x - 1.0, y - 1.0, 15.0], [x + 1.0, y + 1.0, 18.5]),
        )
    };
    let held = |x: f64, y: f64| union(&blind, &ball([x, y, 17.5], 0.5));
    let into =
        |x: [f64; 2], y: [f64; 2]| cut(&blind, &block([x[0], y[0], 16.5], [x[1], y[1], 17.5]));
    for b in [
        // On the hole's wall.
        union(&blind, &block([9.0, 13.0, 15.0], [12.0, 17.0, 17.5])),
        union(&blind, &block([18.0, 23.0, 15.0], [22.0, 26.0, 17.5])),
        // Free of it, on the floor.
        post(28.0, 15.0),
        post(12.0, 15.0),
        post(20.0, 23.0),
        post(20.0, 7.0),
        // On nothing.
        held(12.0, 15.0),
        held(20.0, 23.0),
        // Cuts through the wall from the side.
        into([18.0, 22.0], [22.0, 31.0]),
        into([-1.0, 13.0], [13.0, 17.0]),
    ] {
        let wall = faces_where(
            &b,
            |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9),
        );
        let mut both = wall.clone();
        both.push(widest(&b, 16.0));
        for picks in [&wall, &both] {
            let got = del(&b, picks).map(|b| (vol(&b), b.faces().count()));
            assert!(got.is_err(), "{} picked: {got:?}", picks.len());
        }
    }
}

/// `done` holds `want`, within what `gone` mm³ of web is lost of it, and its record says at
/// least that much and no more than `most` (to the zone the space's stored box is wider by).
#[track_caller]
fn web_named(done: &scx_brep::op::Done<impl Sized>, want: f64, gone: f64, most: f64, faces: usize) {
    holds(&done.body, want, faces);
    let said: f64 = done.body.removed().iter().map(|r| r.bound).sum();
    assert!(
        said >= gone && said <= most * (1.0 + 1e-5),
        "{said} of {gone}, at most {most}"
    );
    assert_eq!(done.report.warnings.len(), 1, "{:?}", done.report.warnings);
}

/// A web's place is where the space ends, not where the face was: the floor of a pocket whose
/// walls lean is wider (39 mm for 14) or narrower at the underside it stops just short of. The
/// record holds the slab that is gone, through `move_faces` and the sweep by itself.
#[test]
fn a_web_opened_between_leaning_walls_is_bounded_where_it_is() {
    let w = 2.0_f64.powi(-18);
    for lean in [0.25, -0.1] {
        // `leaning`'s pocket with the block's underside at -45.
        let tool = {
            let at = Frame::new(p3([0.0, 30.0, 0.0]), v3([0.0, -1.0, 0.0]), v3(X)).unwrap();
            let up = 25.0 * lean;
            let sides = [
                [17.0, 5.0],
                [31.0, 5.0],
                [31.0 - up, 30.0],
                [17.0 + up, 30.0],
            ];
            extruded(polygon(&sides), &at, 10.0)
        };
        let b = cut(&block([0.0, 0.0, -45.0], [60.0, 50.0, 20.0]), &tool);
        // The width of the pocket at z, and its section from the underside to the top.
        let wide = |z: f64| 14.0 - 2.0 * lean * (z - 5.0);
        let want = 195_000.0 - 10.0 * 65.0 * 0.5 * (wide(-45.0) + wide(20.0));
        let gone = 10.0 * (wide(-45.0) * w - lean * w * w);
        let most = 10.0 * wide(-45.0).max(14.0) * w;
        let floor = level(&b, FLOOR);
        let done = with_cx(|cx| move_faces(&b, &[floor], down(w - 50.0), cx)).unwrap();
        web_named(&done, want, gone, most, 10);
        let to = Frame::new(p3([24.0, 25.0, w - 45.0]), v3(Z), v3(X)).unwrap();
        let to = [(floor, Surface::Plane(scx_surface::Plane::new(to)))];
        let done = with_cx(|cx| scx_local::moved_through::<()>(&b, &to, cx)).unwrap();
        web_named(&done.unwrap(), want, gone, most, 10);
    }
}

/// The same where the space closes the gap: a boss whose walls lean, its top raised to just
/// short of the plate over it.
#[test]
fn a_gap_closed_between_leaning_walls_is_bounded_where_it_is() {
    let w = 2.0_f64.powi(-18);
    for lean in [0.5, -0.1] {
        let rest = {
            let base = block([0.0; 3], [60.0, 50.0, 10.0]);
            let post = block([50.0, 0.0, 10.0], [60.0, 50.0, 30.0]);
            let plate = block([0.0, 0.0, 30.0], [60.0, 50.0, 40.0]);
            union(&union(&base, &post), &plate)
        };
        // The boss's width at z: 10 at its top, z 14.
        let wide = |z: f64| 10.0 + 2.0 * lean * (z - 14.0);
        let half = |z: f64| 0.5 * wide(z);
        let at = Frame::new(p3([0.0, 30.0, 0.0]), v3([0.0, -1.0, 0.0]), v3(X)).unwrap();
        let sides = [
            [25.0 - half(10.0), 10.0],
            [25.0 + half(10.0), 10.0],
            [25.0 + half(14.0), 14.0],
            [25.0 - half(14.0), 14.0],
        ];
        let b = union(&rest, &extruded(polygon(&sides), &at, 10.0));
        let want = 30000.0 + 10000.0 + 30000.0 + 10.0 * 20.0 * 0.5 * (wide(10.0) + wide(30.0));
        let gone = 10.0 * (wide(30.0) * w - lean * w * w);
        let most = 10.0 * wide(30.0).max(10.0) * w;
        let top = level(&b, [25.0, 25.0, 14.0]);
        let done = with_cx(|cx| move_faces(&b, &[top], down(16.0 - w), cx)).unwrap();
        // The base's top, the boss's four walls, the plate's underside round it.
        web_named(&done, want, gone, most, b.faces().len() - 1);
    }
}

/// The same past a cross bore where the neighbour is round, and for two floors of one pocket:
/// a rod's end, the flat of a ball, the floor of a pocket whose wall is a ball, and a stepped
/// floor of which one half goes out through the underside.
#[test]
fn an_end_a_flat_and_a_ball_pockets_floor_past_a_bore_and_a_stepped_floor_out() {
    let rod = cut(
        &cylinder([0.0; 3], Z, 5.0, 60.0),
        &cylinder([0.0, -10.0, 45.0], Y, 2.0, 20.0),
    );
    let end = [0.0, 0.0, 60.0];
    holds(&mv(&rod, end, down(-20.0)), 1000.0 * PI, 3);

    let over = |z: f64| block([-30.0, -30.0, z], [30.0, 30.0, 40.0]);
    let flat = |z: f64| cut(&ball([0.0; 3], 20.0), &over(z));
    let b = cut(&flat(12.0), &cylinder([0.0, -30.0, 7.0], Y, 2.0, 60.0));
    let want = PI * (400.0 * 22.0 - (8.0 + 8000.0) / 3.0);
    let top = faces_where(&b, |s| matches!(s, Surface::Plane(_)));
    let made = with_cx(|cx| move_faces(&b, &top, down(-10.0), cx)).unwrap();
    holds(&made.body, want, 2);

    let base = block([0.0; 3], [60.0, 50.0, 20.0]);
    let under = |z: f64| {
        cut(
            &ball([30.0, 25.0, 20.0], 12.0),
            &block([10.0, 5.0, 0.0], [50.0, 45.0, z]),
        )
    };
    let bore = cylinder([30.0, -1.0, 11.0], Y, 0.8, 52.0);
    let b = cut(&cut(&base, &under(13.0)), &bore);
    let want = cut(&cut(&base, &under(9.0)), &bore);
    let made = mv(&b, [30.0, 25.0, 13.0], down(-4.0));
    holds(&made, vol(&want), want.faces().len());

    let step = union(
        &block([17.0, 20.0, 5.0], [24.0, 30.0, 30.0]),
        &block([24.0, 20.0, 6.0], [31.0, 30.0, 30.0]),
    );
    let b = cut(&base, &step);
    let floors = [level(&b, [20.5, 25.0, 5.0]), level(&b, [27.5, 25.0, 6.0])];
    for floors in [floors, [floors[1], floors[0]]] {
        let made = with_cx(|cx| move_faces(&b, &floors, down(-5.0), cx)).unwrap();
        holds(&made.body, 57270.0, 12);
    }
}

/// t2 on PF7149: a landing plane given by a point 2^20 mm off and tilted by 2^-51, parallel to
/// rounding, stands farther off over the face than its origin says. A boss under a plate with
/// that underside, its top moved up to `gap` short of where the plane is over it, and the same
/// upside down; and the very plane given by its point over the boss.
fn under_a_far_origin(gap: f64, up: f64, far: bool) -> (Brep, FaceId, Motion) {
    let tilt = 2.0_f64.powi(-51);
    let over = 2.0_f64.powi(20) * tilt;
    let z = |v: f64| up * v;
    let base = |a: f64, b: f64| {
        let (a, b) = (z(a), z(b));
        block([-30.0, -25.0, a.min(b)], [30.0, 25.0, a.max(b)])
    };
    let post = {
        let (a, b) = (z(-10.0), z(10.0));
        block([20.0, -25.0, a.min(b)], [30.0, 25.0, a.max(b)])
    };
    let boss = {
        let (a, b) = (z(-10.0), z(-4.0));
        block([-5.0, -5.0, a.min(b)], [5.0, 5.0, a.max(b)])
    };
    let b = union(
        &union(&union(&base(-20.0, -10.0), &post), &base(10.0, 20.0)),
        &boss,
    );
    let under = faces_where(&b, |s| {
        matches!(s, Surface::Plane(p) if p.frame().z().z.abs() > 0.5
            && (p.frame().origin().z - z(10.0)).abs() < 1e-9)
    });
    assert_eq!(under.len(), 1);
    // The plane `up z = 10 - tilt x`, by either of two of its points.
    let at = if far {
        [2.0_f64.powi(20), 0.0, z(10.0 - over)]
    } else {
        [0.0, 0.0, z(10.0)]
    };
    let Surface::Plane(p) = b.face(under[0]).unwrap().surface().clone() else {
        panic!()
    };
    let side = p.frame().z().z.signum();
    let n = Vec3::new(up * side * tilt, 0.0, side);
    let to = Frame::new(p3(at), n, v3(X)).unwrap();
    let to = scx_surface::Plane::new(to);
    let to = [(under[0], Surface::Plane(to))];
    let b = with_cx(|cx| scx_local::replace_faces(&b, &to, cx))
        .unwrap()
        .body;
    let top = faces_where(&b, |s| {
        matches!(s, Surface::Plane(p) if p.frame().z().z.abs() > 0.5
            && (p.frame().origin().z - z(-4.0)).abs() < 1e-9)
    });
    assert_eq!(top.len(), 1);
    (b, top[0], down(z(14.0 - gap)))
}

#[test]
fn a_web_is_read_over_the_face_not_at_a_far_origin() {
    // What the plane falls by between the boss and its far point.
    let over = 2.0_f64.powi(-31);
    let zone = doc().resolution().zone().mm();
    let w = 2.0_f64.powi(-18);
    for up in [1.0, -1.0] {
        for far in [false, true] {
            let (b, top, by) = under_a_far_origin(w + over, up, far);
            let whole = vol(&b);
            let done = with_cx(|cx| move_faces(&b, &[top], by, cx)).unwrap();
            let gone = 100.0 * (w + over);
            // To the rounding of heights of ten or so.
            let near = 1e-12;
            let said: f64 = done.body.removed().iter().map(|r| r.bound).sum();
            let name = format!("up {up} far {far}: {said} of {gone}");
            assert!(said >= gone - near && said <= gone * (1.0 + 1e-5), "{name}");
            assert_eq!(done.report.warnings.len(), 1, "{name}");
            assert!((vol(&done.body) - whole - 1400.0).abs() < 1e-6, "{name}");
            // Just over the zone at the boss, and under it at the far point: no web, it stands.
            let (b, top, by) = under_a_far_origin(zone + 0.5 * over, up, far);
            let done = with_cx(|cx| move_faces(&b, &[top], by, cx)).unwrap();
            assert!(done.body.removed().is_empty(), "{name}");
            assert!(done.report.warnings.is_empty(), "{name}");
            assert_eq!(done.body.faces().len(), b.faces().len(), "{name}");
        }
    }
}

/// What the reading cost before it left the move to the replacement is in the move's work.
#[test]
fn a_move_handed_on_reports_what_its_reading_cost() {
    // A blind hole from below in a corner of the box of the round pocket's way, clear of the way.
    let b = cut(
        &block([0.0; 3], [60.0, 50.0, 20.0]),
        &cylinder([24.0, 25.0, 8.0], Z, 5.0, 20.0),
    );
    let b = cut(&b, &cylinder([28.6, 29.6, -1.0], Z, 0.5, 8.0));
    let floor = level(&b, [24.0, 25.0, 8.0]);
    let Surface::Plane(p) = b.face(floor).unwrap().surface().clone() else {
        panic!()
    };
    let f = p.frame();
    let to = Frame::new(f.origin() + v3(Z) * -4.0, f.z().as_vec(), f.x().as_vec()).unwrap();
    let to = [(floor, Surface::Plane(scx_surface::Plane::new(to)))];
    let mut own = PlainCx::new();
    let d = doc();
    let mut cx = own.cx(&d);
    let left = scx_local::moved_through::<()>(&b, &to, &mut cx).unwrap();
    assert!(left.is_none());
    let read = cx.scratch.unreported();
    assert!(read > 0);
    let mut own = PlainCx::new();
    let mut cx = own.cx(&d);
    let done = move_faces(&b, &[floor], down(-4.0), &mut cx).unwrap();
    assert!(done.report.work >= read, "{} of {read}", done.report.work);
    assert_eq!(cx.scratch.unreported(), 0);
    holds(&done.body, 60000.0 - PI * 25.0 * 16.0 - PI * 0.25 * 7.0, 10);
}

/// The face `f` of `b` put on the plane of height `mid + rise (x - 24)` by the sweep alone.
fn swept_onto(b: &Brep, f: FaceId, mid: f64, rise: f64) -> scx_brep::op::Done<()> {
    let to = Frame::new(p3([24.0, 25.0, mid]), v3([-rise, 0.0, 1.0]), v3(X)).unwrap();
    let to = [(f, Surface::Plane(scx_surface::Plane::new(to)))];
    with_cx(|cx| scx_local::moved_through::<()>(b, &to, cx))
        .unwrap()
        .unwrap()
}

/// t2 1226C: a pocket's floor moved to just over the underside, the gap a web over the floor
/// and, where the leaning walls end at x 43.5, a zone and more, or none. The space is not landed
/// on the underside. The first gap is a thousandth under the zone and the Boolean opens that web: it
/// says so, and its bound holds all that is gone, the walls' lean included.
#[test]
fn a_gap_that_leaning_walls_carry_past_a_web_is_named_only_where_it_closes() {
    let t = 2.0_f64.powi(-51);
    let zone = doc().resolution().zone().mm();
    let at = Frame::new(p3([0.0, 30.0, 0.0]), v3([0.0, -1.0, 0.0]), v3(X)).unwrap();
    let sides = [[17.0, 50.0], [31.0, 50.0], [26.0, 70.0], [22.0, 70.0]];
    let b = cut(
        &block([0.0; 3], [60.0, 50.0, 65.0]),
        &extruded(polygon(&sides), &at, 10.0),
    );
    let floor = level(&b, [24.0, 25.0, 50.0]);
    // The pocket is 39 wide at the underside and 6.5 at the top.
    let through = 195_000.0 - 10.0 * 65.0 * 0.5 * (39.0 + 6.5);
    for (mid, rise, web) in [(0.999 * zone, t, true), (12.0 * t, -t, false)] {
        let done = swept_onto(&b, floor, mid, rise);
        holds(&done.body, through, 10);
        let said: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        assert_eq!(done.report.warnings.is_empty(), !web, "{mid}");
        // The walls' width is 39 at the underside, less half the height over it: the web holds
        // 390 m - 2.5 m^2, and its tilt adds nothing. The box round it holds more.
        let gone = if web { (390.0 * mid).next_up() } else { 0.0 };
        assert!(
            said >= gone && said <= gone * (1.0 + 1e-5),
            "{said} of {gone}"
        );
    }
    // A web of the resolution stays (#3964), so the sweep has nothing to open.
    let mid = zone;
    let done = with_cx(|cx| move_faces(&b, &[floor], down(mid - 50.0), cx)).unwrap();
    holds(&done.body, through + 390.0 * mid, 11);
    assert!(done.body.removed().is_empty() && done.report.warnings.is_empty());
}

/// t2 1226C: a boss's top moved to z = 0 under a plate whose underside is a zone off, or a
/// number beside it. That gap is no proven web, so it is not landed on; left standing it fails
/// the full check, whose bar has its rounding on top, and the Boolean closes and names it. At 0
/// the two meet and there is nothing to name. Half a zone is landed on; clear of the zone the
/// gap stands.
#[test]
fn a_gap_of_the_zone_is_closed_and_named_and_none_is_no_web() {
    let zone = doc().resolution().zone().mm();
    for (under, stands, warns, gone) in [
        (zone.next_down(), false, 2, 1),
        (zone, false, 2, 1),
        (zone.next_up(), false, 2, 1),
        (zone + 1e-12, true, 0, 0),
        (0.0, false, 0, 0),
        (0.5 * zone, false, 1, 1),
    ] {
        let base = block([-30.0, -25.0, -20.0], [30.0, 25.0, -10.0]);
        let post = block([20.0, -25.0, -10.0], [30.0, 25.0, 5.0]);
        let plate = block([-30.0, -25.0, under], [30.0, 25.0, 10.0]);
        let boss = block([-5.0, -5.0, -10.0], [5.0, 5.0, -4.0]);
        let b = union(&union(&union(&base, &post), &plate), &boss);
        let top = level(&b, [0.0, 0.0, -4.0]);
        let done = with_cx(|cx| move_faces(&b, &[top], down(4.0), cx)).unwrap();
        let gap = if stands { 0.0 } else { under };
        let want = 35_000.0 + 500.0 * under + 3000.0 * (10.0 - under) + 1000.0 + 100.0 * gap;
        let v = vol(&done.body);
        assert!((v - want).abs() < 1e-6, "{under}: {v} against {want}");
        holds(&done.body, want, b.faces().count() - usize::from(!stands));
        assert_eq!(done.report.warnings.len(), warns, "{under}");
        assert_eq!(done.body.removed().len(), gone, "{under}");
        let said: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        let lost = if gap > 0.0 {
            (100.0 * gap).next_up()
        } else {
            0.0
        };
        assert!(said >= lost, "{under}: {said} of {lost}");
    }
}

/// A block with a closed hollow and a boss out of its bottom. The boss's end pushed up into the
/// hollow, or on inside it, takes the boss off and opens the hollow through the bottom. The move
/// passes only the bottom, which stays as it was, and the hollow, which is no part of the outside.
#[test]
fn a_boss_pushed_into_a_hollow_opens_it_through_the_bottom() {
    let holed = cut(&block([-10.0; 3], [10.0; 3]), &block([-5.0; 3], [5.0; 3]));
    let b = union(&holed, &block([-3.0, -3.0, -17.0], [3.0, 3.0, -10.0]));
    let end = level(&b, [0.0, 0.0, -17.0]);
    for by in [18.0, 21.0] {
        let made = with_cx(|cx| move_faces(&b, &[end], down(by), cx))
            .unwrap_or_else(|e| panic!("{by}: {e:?}"));
        // The block less the hollow and an opening of 6 by 6 through the 5 under it.
        holds(&made.body, 8000.0 - 1000.0 - 180.0, 6 + 6 + 4);
    }
}

/// Row PF8079: a lone block's face pushed onto the far one or past it leaves nothing, and is
/// refused by name; the body came back with no face. With a box standing apart in the way the box
/// is the body. In planes, and in their exact NURBS image.
#[test]
fn a_block_pushed_right_through_itself_is_no_solid() {
    let lone = block([-10.0; 3], [10.0; 3]);
    let apart = union(&lone, &block([-2.0, -2.0, -16.0], [2.0, 2.0, -12.0]));
    for by in [20.0, 21.0, 24.0, 30.0] {
        for net in [false, true] {
            let made = |b: &Brep| {
                let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
                let b = if net {
                    nurbs_twin_of(b, &all).unwrap().body
                } else {
                    b.clone()
                };
                let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 9.9);
                let top = b.faces().find(top).unwrap().id();
                (top, with_cx(|cx| move_faces(&b, &[top], down(-by), cx)))
            };
            let (top, gone) = made(&lone);
            match gone {
                Err(LocalError::Refused(scx_local::LocalRefusal::Move(
                    scx_local::MoveRefusal::NoSolid { faces },
                ))) => assert_eq!(faces, [top], "{by} {net}"),
                other => panic!("{by} {net}: {:?}", other.map(|d| d.body.faces().len())),
            }
            let (top, left) = made(&apart);
            let left = left.unwrap_or_else(|e| panic!("{by} {net}: {e:?}"));
            holds(&left.body, 64.0, 6);
            assert!(left.changes.faces.kept(top).is_empty(), "{by} {net}");
        }
    }
    // Short of the far face a slab stands.
    let top = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 9.9);
    let top = lone.faces().find(top).unwrap().id();
    let slab = with_cx(|cx| move_faces(&lone, &[top], down(-19.0), cx)).unwrap();
    holds(&slab.body, 400.0, 6);
}

/// A block with a boss out of its bottom and a box standing apart over it. The boss's end pushed
/// up by 35 takes the boss off and a hole through the block, and goes on into the box, which shares
/// nothing with the face that moved: it stays whole. In planes, and in their exact NURBS image.
#[test]
fn a_boss_pushed_through_its_block_leaves_a_box_standing_apart_whole() {
    let block_and_boss = union(
        &block([-10.0; 3], [10.0; 3]),
        &block([-3.0, -3.0, -17.0], [3.0, 3.0, -10.0]),
    );
    let flat = union(
        &block_and_boss,
        &block([-4.0, -4.0, 12.0], [4.0, 4.0, 18.0]),
    );
    let all: Vec<FaceId> = flat.faces().map(scx_brep::Face::id).collect();
    let net = nurbs_twin_of(&flat, &all).unwrap().body;
    let below = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z < -16.9);
    // Into the box, onto its far side, and past it.
    for by in [30.0, 35.0, 40.0] {
        for (name, b) in [("planes", &flat), ("nets", &net)] {
            let end = b.faces().find(below).unwrap().id();
            let made = with_cx(|cx| move_faces(b, &[end], down(by), cx))
                .unwrap_or_else(|e| panic!("{name} {by}: {e:?}"));
            assert!(made.body.removed().is_empty(), "{name} {by}");
            // The block less a hole of 6 by 6, and the box.
            holds(&made.body, 8000.0 - 720.0 + 384.0, 10 + 6);
            assert!(made.changes.faces.kept(end).is_empty(), "{name} {by}");
            // The box is the same six faces.
            let of_box = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 11.0);
            let six = |b: &Brep| -> Vec<FaceId> {
                b.faces().filter(of_box).map(scx_brep::Face::id).collect()
            };
            assert_eq!(six(&made.body), six(b), "{name} {by}");
            assert_eq!(six(b).len(), 6);
        }
    }
}

/// A boss `x` along whose top is moved to z = 0 under a plate whose underside is at `under`; both
/// are moved there where `both` (the underside from 3 over it). `stands`: the gap is a wall.
#[track_caller]
fn gap_over_a_boss(x: f64, under: f64, both: bool, stands: bool) {
    let at = |lo: V, hi: V| block([lo[0] + x, lo[1], lo[2]], [hi[0] + x, hi[1], hi[2]]);
    let from = if both { 3.0 } else { under };
    let base = at([-30.0, -25.0, -20.0], [30.0, 25.0, -10.0]);
    let post = at([20.0, -25.0, -10.0], [30.0, 25.0, 5.0]);
    let plate = at([-30.0, -25.0, from], [30.0, 25.0, 10.0]);
    let boss = at([-5.0, -5.0, -10.0], [5.0, 5.0, -4.0]);
    let b = union(&union(&union(&base, &post), &plate), &boss);
    let mut with = vec![(level(&b, [x, 0.0, -4.0]), 0.0)];
    if both {
        // The plate's underside, the one flat at that height; `level` finds only small faces.
        let flat = |s: &Surface| {
            matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.9
                && (p.frame().origin().z - from).abs() < 1e-9)
        };
        let faces: Vec<FaceId> = b
            .faces()
            .filter(|f| flat(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(faces.len(), 1);
        with.push((faces[0], under));
    }
    let to: Vec<(FaceId, Surface)> = with
        .iter()
        .map(|&(f, z)| {
            let Surface::Plane(p) = b.face(f).unwrap().surface() else {
                panic!("not flat");
            };
            let at = Frame::new(p3([x, 0.0, z]), p.frame().z().as_vec(), v3(X)).unwrap();
            (f, Surface::Plane(scx_surface::Plane::new(at)))
        })
        .collect();
    let (body, warned) = if both {
        if let Some(d) = with_cx(|cx| scx_local::moved_through::<()>(&b, &to, cx)).unwrap() {
            (d.body, !d.report.warnings.is_empty())
        } else {
            let d = with_cx(|cx| scx_local::replace_faces(&b, &to, cx)).unwrap();
            (d.body, !d.report.warnings.is_empty())
        }
    } else {
        let d = with_cx(|cx| move_faces(&b, &[to[0].0], down(4.0), cx)).unwrap();
        (d.body, !d.report.warnings.is_empty())
    };
    let gap = if stands { 0.0 } else { under };
    let want = 35_000.0 + 500.0 * under + 3000.0 * (10.0 - under) + 1000.0 + 100.0 * gap;
    holds(&body, want, b.faces().count() - usize::from(!stands));
    assert_eq!(warned, !stands, "{x} {under}");
    let said: f64 = body.removed().iter().map(|r| r.bound).sum();
    let gone = if stands {
        0.0
    } else {
        (100.0 * under).next_up()
    };
    assert!(
        said >= gone && said <= gone * (1.0 + 1e-5),
        "{said} of {gone}"
    );
}

/// PF7544: the Boolean and the full check read two faces as one place up to the zone and the
/// rounding of the coordinates about them, 1.07e-13 here and 3.66e-12 a metre along. A gap in that
/// band is closed and named as one of the zone is; it stood, and the body failed the check. Past
/// the band it is a wall.
#[test]
fn a_gap_a_rounding_over_the_zone_is_closed_or_a_wall_and_never_fails_the_check() {
    let zone = doc().resolution().zone().mm();
    for (x, over, stands) in [
        (0.0, 5e-14, false),
        (0.0, 1.0e-13, false),
        (0.0, 1.2e-13, true),
        (0.0, 3e-13, true),
        (1000.0, 1e-12, false),
        (1000.0, 3.5e-12, false),
        (1000.0, 4.5e-12, true),
    ] {
        gap_over_a_boss(x, zone + over, false, stands);
    }
}

/// PF7544: the same where both faces of the gap are moved.
#[test]
fn a_gap_a_rounding_over_the_zone_between_two_moved_faces_is_closed_or_a_wall() {
    let zone = doc().resolution().zone().mm();
    for (over, stands) in [
        (0.0, false),
        (5e-14, false),
        (1.0e-13, false),
        (1.2e-13, true),
    ] {
        gap_over_a_boss(0.0, zone + over, true, stands);
    }
}
