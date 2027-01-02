// Written for solidcorex. Apache-2.0.
//! #4903: a chamfer along part of a curved sharp edge ends in two flat faces, which can lie in exactly one
//! plane. With the chamfer alone deleted they are not joined into one face: that cut the body off along
//! their plane with no error. The gap is refused as with the two planes a rounding apart. A bar across a
//! flat face goes on joining the two pieces it leaves, whatever its feet are made of.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    DeleteRefusal, DeleteUnsupported, LocalCause, LocalError, LocalRefusal, NoClosure,
};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// A block standing on the middle of its foot, `o`, along `z`; the first of its sizes along y.
fn block(o: [f64; 3], z: Vec3, size: [f64; 3]) -> Brep {
    let y = Vec3::new(0.0, 1.0, 0.0);
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, y).unwrap();
    let corner = f.to_world(Point3::new(-0.5 * size[0], -0.5 * size[1], 0.0));
    let f = Frame::new(corner, z, y).unwrap();
    scx_make::block(
        &f,
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// An upright cylinder from z = 0, its seam toward `seam`.
fn upright(r: f64, h: f64, seam: Vec3) -> Brep {
    let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), seam).unwrap();
    scx_make::cylinder(
        &f,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let doc = Document::default();
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let opts = BlendOptions::default();
    blend_with(b, &[ask], &opts, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

/// The edges of `b` that `on` holds for at three places.
fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.2, 0.5, 0.8]
                .iter()
                .all(|&t| on(curve.point(interval.evaluate(t)))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The chamfer `d` of `edges`, the plane of its second flat end made exactly the first one's: the body, the
/// chamfer's faces and its ends.
fn chamfered(was: &Brep, edges: Vec<EdgeId>, d: f64) -> (Brep, Vec<FaceId>, [FaceId; 2]) {
    let doc = Document::default();
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    let cut = blended(was, edges, size, Section::Chord);
    let (ends, chamfer): (Vec<_>, Vec<_>) = (cut.faces())
        .filter(|f| was.face(f.id()).is_none())
        .partition(|f| matches!(f.surface(), Surface::Plane(_)));
    // (a hollow's block may have a side renewed: an end is beside the chamfer)
    let beside = |f: &scx_brep::Face<'_>| {
        let mut others = f.uses().flat_map(|u| u.edge().fins());
        others.any(|x| {
            chamfer
                .iter()
                .any(|c: &scx_brep::Face<'_>| c.id() == x.face)
        })
    };
    let ends: Vec<_> = ends.into_iter().filter(beside).collect();
    let (ends, chamfer) = [ends, chamfer]
        .map(|l| l.iter().map(|f| f.id()).collect::<Vec<FaceId>>())
        .into();
    let &[a, b] = ends.as_slice() else {
        panic!("{d}: ends {ends:?}")
    };
    let plane = cut.face(a).unwrap().surface().clone();
    let mut draft = cut.edit();
    let uses: Vec<Vec<_>> = (cut.face(b).unwrap().record().loops.iter())
        .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
        .collect();
    let loops = draft.exact_loops(&plane, &uses, &doc).unwrap();
    draft
        .edit_face(b, |f| (f.surface, f.loops) = (plane, loops))
        .unwrap();
    (draft.finish(&doc).unwrap().0, chamfer, [a, b])
}

/// `faces` of `b` deleted alone, under both proofs: what `hold` is given.
fn alone(b: &Brep, faces: &[FaceId], hold: impl Fn(Result<Brep, LocalError>, Proofs)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        hold(
            scx_local::delete_picks_alone(b, faces, &mut cx).map(|d| d.body),
            proofs,
        );
    }
}

/// Deleting `chamfer` alone is refused: its neighbours do not meet.
fn refused(b: &Brep, chamfer: &[FaceId], what: &str) {
    alone(b, chamfer, |got, proofs| {
        let e = match got {
            Ok(body) => panic!("{what}, {proofs:?}: left {}", volume(&body)),
            Err(e) => e,
        };
        assert!(
            matches!(&e, LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                faces, why: NoClosure::NoMeet, ..
            })) if faces == chamfer),
            "{what}, {proofs:?}: {e:?}"
        );
    });
}

/// SolidCraft's elbow, its outer half chamfered: 633581.053 of 804247.719 was left. With its ends the
/// chamfer gives the elbow back.
#[test]
fn a_mitres_chamfer_is_refused() {
    let text = include_str!("data/mitred_elbow_753.txt");
    let limits = scx_record::Limits::default();
    let elbow = scx_record::read_text(text, &Document::default(), limits).unwrap();
    // two tubes of radius 40, each 80 long along its axis
    let whole = 2.0 * PI * 40.0 * 40.0 * 80.0;
    for d in [0.5, 2.5, 6.0] {
        let outer = [19, 16].map(EdgeId::from_raw).to_vec();
        let (cut, chamfer, ends) = chamfered(&elbow, outer, d);
        refused(&cut, &chamfer, &format!("{d}"));
        let mut cx = PlainCx::new();
        let doc = Document::default();
        let back = scx_local::delete_faces(&cut, &chamfer, &mut cx.cx(&doc)).unwrap();
        let v = volume(&back.body);
        assert!(
            (v - whole).abs() < 1e-12 * whole,
            "{d}: {v} against {whole}"
        );
        // a pocket in one of the ends: an end with more to it is an end too
        let y = cut.face(ends[0]).unwrap().bounding_box().unwrap();
        let y = 0.5 * (y.min().y + y.max().y);
        if d == 6.0 {
            let out = Vec3::new(-1.0, 0.0, 1.0);
            let pocket = block([0.07, y, 79.93], out, [0.05, 0.05, 1.0]);
            let pocketed = op(&cut, &pocket, BooleanOp::Subtract);
            assert!(volume(&pocketed) < volume(&cut));
            refused(&pocketed, &chamfer, "a pocket in an end");
        }
    }
}

/// `b` with the edge that passes `p` inside cut there.
fn cut_at(b: &Brep, p: Point3) -> Brep {
    let at = b.edges().find_map(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let inv = curve.invert(p, None).ok()?;
        let (near, turn) = (inv.foot(), curve.domain().period()?);
        let t = near.at + ((interval.min() - near.at) / turn).ceil() * turn;
        let inside = interval.min() + 1e-6 < t && t < interval.max() - 1e-6;
        (near.distance < 1e-6 && inside).then_some((e.id(), t))
    });
    let Some((e, t)) = at else {
        return b.clone();
    };
    let doc = Document::default();
    scx_local::split_edge(b, e, t, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

/// One tube cut off at a slant, the high half of its rim chamfered: one side is the slant itself, a plane.
/// Its seam ends on the low half in two places, then under the chamfer, whose two faces are refused for the
/// seam that ends between them.
#[test]
fn a_slanted_rims_chamfer_is_refused() {
    let slant = Vec3::new(1.0, 0.0, 1.0);
    let half = block([0.0, 0.0, 80.0], slant, [500.0, 500.0, 300.0]);
    // 80 long on its axis
    let whole = PI * 40.0 * 40.0 * 80.0;
    for seam in [[1.0, 0.0], [0.6, 0.8], [-1.0, 0.0], [-0.6, 0.8]] {
        let tube = upright(40.0, 200.0, Vec3::new(seam[0], seam[1], 0.0));
        let tube = op(&tube, &half, BooleanOp::Subtract);
        let v = volume(&tube);
        assert!((v - whole).abs() < 1e-12 * whole, "{v} against {whole}");
        // the rim cut where the chamfer is to end
        let tube = [40.0, -40.0]
            .iter()
            .fold(tube, |b, &y| cut_at(&b, Point3::new(0.0, y, 80.0)));
        let high = edges(&tube, |p| (p.x + p.z - 80.0).abs() < 1e-6 && p.x < -1e-6);
        for d in [2.5, 6.0] {
            let (cut, chamfer, _) = chamfered(&tube, high.clone(), d);
            let what = format!("{d}, seam at {seam:?}");
            if seam[0] > 0.0 {
                refused(&cut, &chamfer, &what);
                continue;
            }
            assert_eq!(chamfer.len(), 2, "{what}");
            alone(&cut, &chamfer, |got, proofs| {
                let e = got.map(|b| volume(&b)).expect_err(&what);
                let at_seam = matches!(
                    e,
                    LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::Junction { .. }))
                );
                assert!(at_seam, "{what}, {proofs:?}: {e:?}");
            });
        }
    }
}

/// The elbow as a hollow in a block of 40: the material lies outside the tubes, and the join filled the
/// hollow up to the plane of the two ends (54093.096 for 51433.629).
#[test]
fn a_hollow_mitres_chamfer_is_refused() {
    let bend = core::f64::consts::FRAC_PI_2;
    let tubes = crate::mitre_elbow::elbow(10.0, bend, 0.5, -1.1);
    let cube = block([0.0, 0.0, -20.0], Vec3::new(0.0, 0.0, 1.0), [40.0; 3]);
    let hollow = op(&cube, &tubes, BooleanOp::Subtract);
    let hollow = crate::elbow_halves::cut_joint(hollow, bend);
    // each tube 20 long from the mitre's middle to the block's side
    let whole = 64_000.0 - 2.0 * PI * 100.0 * 20.0;
    let v = volume(&hollow);
    assert!((v - whole).abs() < 1e-12 * whole, "{v} against {whole}");
    let outer = crate::elbow_halves::half_at(&hollow, bend, -1.0);
    let (cut, chamfer, _) = chamfered(&hollow, outer, 0.6);
    refused(&cut, &chamfer, "a hollow");
}

/// A bar 12 wide and 8 high across a disc's top, flush with its round side, its two feet blended with a
/// section that no cylinder holds: deleted with its feet it leaves the disc.
#[test]
fn a_bar_with_blended_feet_leaves_one_flat_face() {
    let back = Vec3::new(-1.0, 0.0, 0.0);
    let (disc, whole) = (upright(20.0, 10.0, back), PI * 400.0 * 10.0);
    let strip = block([0.0; 3], Vec3::new(0.0, 0.0, 1.0), [12.0, 100.0, 40.0]);
    let bar = op(&upright(20.0, 18.0, back), &strip, BooleanOp::Intersect);
    let body = op(&disc, &bar, BooleanOp::Union);
    let feet = edges(&body, |p| {
        (p.z - 10.0).abs() < 1e-6 && (p.y.abs() - 6.0).abs() < 1e-6
    });
    assert_eq!(feet.len(), 2);
    let conic = Section::Conic(Rho::new(0.6).unwrap());
    let body = blended(&body, feet, Size::Radius(mm(2.0)), conic);
    let gone: Vec<FaceId> = (body.faces())
        .filter(|f| {
            let on = f.bounding_box().unwrap();
            !matches!(f.surface(), Surface::Cylinder(_)) && on.max().z > 10.1
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(gone.len(), 5);
    let nets = |f: &&FaceId| !matches!(body.face(**f).unwrap().surface(), Surface::Plane(_));
    assert_eq!(gone.iter().filter(nets).count(), 2);
    alone(&body, &gone, |got, proofs| {
        let left = got.unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        let v = volume(&left);
        assert!((v - whole).abs() < 1e-9 * whole, "{proofs:?}: {v}");
        assert_eq!(left.faces().len(), 3, "{proofs:?}");
        let doc = Document::default();
        let report = scx_check::check(&left, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
    });
}
