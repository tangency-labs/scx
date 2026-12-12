// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel Delete Face tests (`crates/kernel-solidcore/src/delete_face.rs`, batch
//! B22 of row PF3018) whose bodies need no blend: turned and cut parts with their flats,
//! grooves, notches and turned rounds, each healed by [`delete_faces`] and held to the closed
//! form of the body without the faces, the full check and the face count, or refused by name.
//! Each test names its SolidCraft test.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, Deleted, LocalError, LocalRefusal, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// The body is one solid, clean under the full check.
fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

/// `faces` deleted: sound, its volume `want` (relative 1e-9) and `count` faces.
fn deleted(case: &str, b: &Brep, faces: &[FaceId], want: f64, count: usize) -> Done<Deleted> {
    let done = delete(b, faces).unwrap_or_else(|e| panic!("{case}: {faces:?}: {e:?}"));
    sound(case, &done.body);
    let v = vol(&done.body);
    assert!(
        (v - want).abs() <= 1e-9 * want.abs(),
        "{case}: volume {v} != {want}"
    );
    assert_eq!(done.body.faces().count(), count, "{case}");
    done
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The plane faces whose normal is along `n` (either way) and that pass through `p`.
fn planes_through(b: &Brep, n: [f64; 3], p: [f64; 3]) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    let p = Point3::new(p[0], p[1], p[2]);
    faces_where(b, |s| match s {
        Surface::Plane(pl) => {
            let (o, z) = (pl.frame().origin(), pl.frame().z().as_vec());
            z.cross(n).length() < 1e-9 && (p - o).dot(z).abs() < 1e-9
        }
        _ => false,
    })
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

/// The closed (rho, z) profile turned a full turn about the z axis (SolidCraft's `turned`).
fn turned(segs: Vec<Segment>) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn frame_at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    scx_make::block(&frame_at(lo), size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(&frame_at(o), mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The triangle (or polygon) `pts` in the xy plane extruded from `z0` to `z1`.
fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let region = Region::new(polygon(pts), vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &frame_at([0.0, 0.0, z0]),
        scx_make::Span::new(mm(0.0), mm(z1 - z0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let d = doc();
    let mut e = b.edit();
    e.transform(a, &d).unwrap();
    e.finish(&d).unwrap().0
}

/// `deleting_a_pocket_flat_alone_is_refused`: a shaft r10, 40 tall, with a pocket past
/// x = 8 from z = 10 to 30 (a flat and two end walls). The flat alone deleted: the shaft's
/// side closes over the pocket and its two end walls would be left inside the solid, so the
/// gap does not close by the flat's neighbours: refused.
#[test]
fn a_pocket_flat_deleted_alone_is_refused() {
    let pocketed = op(
        &cylinder([0.0; 3], 10.0, 40.0),
        &block([8.0, -11.0, 10.0], [11.0, 11.0, 30.0]),
        BooleanOp::Subtract,
    );
    let flat = planes_through(&pocketed, [1.0, 0.0, 0.0], [8.0, 0.0, 0.0]);
    assert_eq!(flat.len(), 1, "{flat:?}");
    let r = delete(&pocketed, &flat).map(|d| vol(&d.body));
    assert!(matches!(r, Err(LocalError::Refused(_))), "{r:?}");
}

/// `deleting_a_round_cut_on_a_post_gives_the_sharp_post`: a post r5, 10 tall, turned from
/// taller stock, with a round r1 cut on its top edge (a ring turned from a profile whose arc
/// is centred (4, 9)), so the wall and the top stop at the round. The round deleted: the sharp
/// post, 250 pi, of three faces.
#[test]
fn a_round_cut_on_a_post_deleted_gives_the_sharp_post() {
    let stock = turned(polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 12.0], [0.0, 12.0]]));
    let lid = turned(polygon(&[
        [0.0, 10.0],
        [9.0, 10.0],
        [9.0, 13.0],
        [0.0, 13.0],
    ]));
    let post = op(&stock, &lid, BooleanOp::Subtract);
    let cutter = turned(vec![
        Segment::line(p(5.0, 9.0), p(6.0, 9.0)),
        Segment::line(p(6.0, 9.0), p(6.0, 11.0)),
        Segment::line(p(6.0, 11.0), p(4.0, 11.0)),
        Segment::line(p(4.0, 11.0), p(4.0, 10.0)),
        Segment::arc(p(4.0, 9.0), p(4.0, 10.0), p(5.0, 9.0), Sense::Reversed),
    ]);
    let rounded = op(&post, &cutter, BooleanOp::Subtract);
    let round = faces_where(&rounded, |s| matches!(s, Surface::Torus(_)));
    assert_eq!(round.len(), 1, "{round:?}");
    deleted("round cut", &rounded, &round, 250.0 * PI, 3);
}

/// `deleting_a_shallow_flat_on_a_large_shaft_gives_the_round_shaft`: a shaft r 1e5, as tall,
/// with a flat at x = r cos 0.01 (0.005 r deep). The flat deleted: the round shaft, pi r^3,
/// of three faces.
#[test]
fn a_shallow_flat_on_a_large_shaft_deleted_gives_the_round_shaft() {
    let r = 1.0e5;
    let x = r * fmath::cos(0.01);
    let flatted = op(
        &cylinder([0.0; 3], r, r),
        &block([x, -1.1 * r, -1.0], [1.1 * r, 1.1 * r, r + 1.0]),
        BooleanOp::Subtract,
    );
    let flat = planes_through(&flatted, [1.0, 0.0, 0.0], [x, 0.0, 0.0]);
    assert_eq!(flat.len(), 1, "{flat:?}");
    deleted("shallow flat", &flatted, &flat, PI * r * r * r, 3);
}

/// `deleting_both_ring_chamfers_from_an_imported_annulus_restores_the_sharp_end`: an annulus
/// r 6 to 12, 8 tall, its top rims chamfered 1. Both chamfers deleted: the sharp annulus,
/// 8 x (144 - 36) pi, of four faces, two of them cylinders. (SolidCraft takes the part through
/// a STEP round trip first, which bounds its walls at the chamfer rails; scx's turned walls
/// are bounded there as made.)
#[test]
fn both_ring_chamfers_of_an_annulus_deleted_restore_the_sharp_end() {
    let bevelled = turned(polygon(&[
        [6.0, 0.0],
        [12.0, 0.0],
        [12.0, 7.0],
        [11.0, 8.0],
        [7.0, 8.0],
        [6.0, 7.0],
    ]));
    assert_eq!(bevelled.faces().count(), 6);
    let chamfers = faces_where(&bevelled, |s| matches!(s, Surface::Cone(_)));
    assert_eq!(chamfers.len(), 2, "{chamfers:?}");
    let done = deleted("annulus", &bevelled, &chamfers, 8.0 * 108.0 * PI, 4);
    let walls = faces_where(&done.body, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(walls.len(), 2);
}

/// `deleting_ring_groove_faces_restores_the_shaft_and_tracks_both_supports`: a core r4, 20
/// tall, with collars r5, 8 tall, at z = 0 and 12: the groove's three faces deleted give the
/// shaft r5, 500 pi, of three faces, its wall the two collars' walls merged (both in its
/// lineage) and its end caps kept.
#[test]
fn a_ring_groove_deleted_merges_both_supports_into_the_wall() {
    let core = cylinder([0.0; 3], 4.0, 20.0);
    let lower = op(&core, &cylinder([0.0; 3], 5.0, 8.0), BooleanOp::Union);
    let shaft = op(
        &lower,
        &cylinder([0.0, 0.0, 12.0], 5.0, 8.0),
        BooleanOp::Union,
    );
    let supports = faces_where(&shaft, |s| match s {
        Surface::Cylinder(c) => (c.radius().mm() - 5.0).abs() < 1e-9,
        _ => false,
    });
    assert_eq!(supports.len(), 2, "{supports:?}");
    let mut groove = faces_where(&shaft, |s| match s {
        Surface::Cylinder(c) => (c.radius().mm() - 4.0).abs() < 1e-9,
        _ => false,
    });
    groove.extend(planes_through(&shaft, [0.0, 0.0, 1.0], [0.0, 0.0, 8.0]));
    groove.extend(planes_through(&shaft, [0.0, 0.0, 1.0], [0.0, 0.0, 12.0]));
    assert_eq!(groove.len(), 3, "{groove:?}");
    let caps: Vec<FaceId> = [0.0, 20.0]
        .iter()
        .flat_map(|&z| planes_through(&shaft, [0.0, 0.0, 1.0], [0.0, 0.0, z]))
        .collect();
    assert_eq!(caps.len(), 2);

    let done = deleted("ring groove", &shaft, &groove, 500.0 * PI, 3);
    let wall = faces_where(&done.body, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(wall.len(), 1);
    let wall = wall[0];
    let f = &done.changes.faces;
    // The wall's lineage: a survivor with what it took in, or a new face with its origins.
    let mut lineage: Vec<FaceId> = Vec::new();
    for m in f.merged.iter().filter(|m| m.survivor == wall) {
        lineage.push(m.survivor);
        lineage.extend(&m.absorbed);
        lineage.extend(m.taken.iter().filter_map(|o| match o {
            Origin::Face(x) => Some(*x),
            _ => None,
        }));
    }
    for (_, o) in f.created.iter().filter(|(id, _)| *id == wall) {
        lineage.extend(o.as_slice().iter().filter_map(|o| match o {
            Origin::Face(x) => Some(*x),
            _ => None,
        }));
    }
    for s in &supports {
        assert!(
            lineage.contains(s),
            "{s:?} not in the wall's lineage {lineage:?}: {f:?}"
        );
    }
    for c in caps {
        assert!(done.body.face(c).is_some(), "cap {c:?} kept");
        assert!(!f.removed.contains(&c) && !f.created.iter().any(|(id, _)| *id == c));
    }
}

/// `filling_across_faces_on_two_surfaces_remakes_their_pcurves` (#16864): two notched halves
/// of a 40 x 20 x 10 block, the right one turned half a turn about y through its centre, so
/// their front faces lie on one plane on two surfaces of opposite u axes, either side of a
/// V notch (mouth x 15 to 25, apex (20, 5)). The notch's two sides deleted: the block, 8000,
/// one front face, six faces, clean under the full check (which reads every pcurve).
#[test]
fn a_notch_between_fronts_on_two_surfaces_deleted_fills_across_them() {
    let wedge = prism(&[[14.0, -1.0], [26.0, -1.0], [20.0, 5.0]], -1.0, 11.0);
    let left = op(
        &block([0.0; 3], [20.0, 20.0, 10.0]),
        &wedge,
        BooleanOp::Subtract,
    );
    let turn =
        Affine::rotation(Point3::new(30.0, 10.0, 5.0), Vec3::new(0.0, 1.0, 0.0), PI).unwrap();
    let right = moved(&block([20.0, 0.0, 0.0], [40.0, 20.0, 10.0]), &turn);
    let right = op(&right, &wedge, BooleanOp::Subtract);
    let notched = op(&left, &right, BooleanOp::Union);
    let fronts = planes_through(&notched, [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]);
    assert_eq!(fronts.len(), 2, "{fronts:?}");
    let s: Vec<&Surface> = fronts
        .iter()
        .map(|f| notched.face(*f).unwrap().surface())
        .collect();
    assert_ne!(
        s[0], s[1],
        "the fronts must be on two surfaces for this test"
    );
    let sides = faces_where(&notched, |s| match s {
        Surface::Plane(pl) => {
            let n = pl.frame().z().as_vec();
            n.y.abs() > 0.5 && n.x.abs() > 0.5
        }
        _ => false,
    });
    assert_eq!(sides.len(), 2, "{sides:?}");
    let done = deleted("two surfaces", &notched, &sides, 8000.0, 6);
    assert_eq!(
        planes_through(&done.body, [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]).len(),
        1
    );
}

/// `only_a_face_with_no_free_edge_goes_with_the_chosen_faces`: SolidCraft grows a pick by the
/// faces whose every edge borders it (`enclosed_faces`, its `delete_faces_grown`: a blind
/// hole's floor goes with its wall, a notch's floor does not go with its three walls). That
/// growth is the app's pick rule; what the kernel owes it is held here: the wall alone does
/// not close (refused by name, the floor's rim left open), the wall and floor give the plate
/// back (60 x 40 x 10), and the notch's three walls with its floor give the plate back too.
#[test]
fn only_a_face_with_no_free_edge_goes_with_the_chosen_faces() {
    let plate = block([0.0; 3], [60.0, 40.0, 10.0]);
    let holed = op(
        &plate,
        &cylinder([30.0, 20.0, 5.0], 3.0, 6.0),
        BooleanOp::Subtract,
    );
    let wall = faces_where(&holed, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(wall.len(), 1);
    let e = delete(&holed, &wall).err();
    assert!(
        matches!(
            e,
            Some(LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::GapDoesNotClose { .. }
            )))
        ),
        "{e:?}"
    );
    let mut pick = wall;
    pick.extend(planes_through(&holed, [0.0, 0.0, 1.0], [30.0, 20.0, 5.0]));
    assert_eq!(pick.len(), 2, "{pick:?}");
    deleted("blind hole wall and floor", &holed, &pick, 24_000.0, 6);

    let notched = op(
        &plate,
        &block([50.0, 15.0, 5.0], [61.0, 25.0, 11.0]),
        BooleanOp::Subtract,
    );
    let mut walls = planes_through(&notched, [0.0, 1.0, 0.0], [55.0, 15.0, 7.0]);
    walls.extend(planes_through(&notched, [0.0, 1.0, 0.0], [55.0, 25.0, 7.0]));
    walls.extend(planes_through(&notched, [1.0, 0.0, 0.0], [50.0, 20.0, 7.0]));
    assert_eq!(walls.len(), 3, "{walls:?}");
    walls.extend(planes_through(&notched, [0.0, 0.0, 1.0], [55.0, 20.0, 5.0]));
    assert_eq!(walls.len(), 4, "{walls:?}");
    deleted("notch walls and floor", &notched, &walls, 24_000.0, 6);
}
