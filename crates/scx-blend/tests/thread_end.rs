// Written for solidcorex. Apache-2.0.
//! A thread's own chamfered end (row `PF2604`, SolidCraft's solidcore after the pin,
//! tangency-labs/solidcraft#12993, `blend::chamfer_end_by_cone`, which SolidCraft's
//! `smlib_chamfer_end` calls for a Thread's chamfered start): the cut by the chamfer's cone,
//! laid out from the thread rather than read from the rim's edges.
//!
//! The truth each test holds the cut to is the other order of the two cuts, which commute: the
//! plain end chamfered by the blend (its ring in closed form) and then threaded. Every result
//! passes the full check (`scx_check`, Import scope) and has the truth's cone-face count.
//!
//! The bolt is SolidCraft's M10 case (`an_m10_bolts_end_chamfer_trims_its_thread_by_one_
//! construction`): radius 5, pitch 1.5, chamfered 1 x 45 degrees on its end. The groove is the
//! pin's `threaded_rod` groove at M10's pitch: 60 degrees, its flat P/4 wide at `5 - 5H/8`, its
//! flanks out past the crest, screw-swept through both ends of a part 2P high.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, Chamfer, EndChamfered, RimConeError, Size, ThreadEnd, blend, chamfer_end_by_cone,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_make::{Screw, ScrewAxis, screw};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const PI: f64 = core::f64::consts::PI;

/// M10's coarse pitch.
const PITCH: f64 = 1.5;

/// The bolt's crest: M10's major radius.
const MAJOR: f64 = 5.0;

/// M10's minor radius, `D1 / 2 = (10 - 1.082532 P) / 2`: the groove's root on the bolt, and
/// the crest of a tapped M10 bore.
const MINOR: f64 = 4.188_201;

/// The part's height: two pitches, the groove through both ends.
const HEIGHT: f64 = 2.0 * PITCH;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::default()
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// A 60-degree groove, its flat P/4 wide at radius `root`, its flanks out (or in) to `out`
/// past the crest, screw-swept 3.5 turns about the z axis from z = -P: through both ends of a
/// part 2P high.
fn groove(root: f64, out: f64) -> Brep {
    let doc = doc();
    let flank = (out - root).abs() * (1.0 / 3.0_f64.sqrt()); // tan 30 degrees
    let (low, high) = (-PITCH - PITCH / 8.0, -PITCH + PITCH / 8.0);
    let c = [
        [root, low],
        [out, low - flank],
        [out, high + flank],
        [root, high],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the meridian half plane: the region's x is the radius (world x), its y world z
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    };
    let motion = Screw {
        pitch: PITCH,
        turns: 3.5,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The groove that threads the M10 bolt.
fn bolt_groove() -> Brep {
    groove(MINOR, MAJOR + 0.075)
}

/// The groove that threads an M10 bore of the minor radius.
fn bore_groove() -> Brep {
    groove(MAJOR, MINOR - 0.075)
}

/// The plain bolt: radius 5, 2P high.
fn plain_bolt() -> Brep {
    made::cylinder(&upright([0.0; 3]), mm(MAJOR), mm(HEIGHT), &doc())
        .unwrap()
        .body
}

/// A block 30 x 30 x 2P with a bore of M10's minor radius through it.
fn plain_block() -> Brep {
    let doc = doc();
    let block = made::block(
        &upright([-15.0, -15.0, 0.0]),
        [mm(30.0), mm(30.0), mm(HEIGHT)],
        &doc,
    )
    .unwrap()
    .body;
    let drill = made::cylinder(
        &upright([0.0, 0.0, -1.0]),
        mm(MINOR),
        mm(HEIGHT + 2.0),
        &doc,
    )
    .unwrap()
    .body;
    cut(&block, &drill)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The whole circle of `radius` about the z axis at height `z`: a plain part's rim.
fn rim(b: &Brep, radius: f64, z: f64) -> EdgeId {
    let arcs: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } = e.shape()
            else {
                return false;
            };
            (c.radius().mm() - radius).abs() < 1e-9 && (c.frame().origin().z - z).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(arcs.len(), 1, "the rim at z = {z}: {arcs:?}");
    arcs[0]
}

/// The planar face of `b` at height `z`.
fn flat_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - z).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The blend's chamfer of the plain part's rim at `z` (crest `radius`), `distance` along the
/// end face and `depth` down the wall.
fn blend_chamfer(b: &Brep, radius: f64, z: f64, distance: f64, depth: f64) -> Brep {
    let edge = rim(b, radius, z);
    let size = if distance == depth {
        Size::Chamfer(Chamfer::Equal(mm(distance)))
    } else {
        Size::Chamfer(Chamfer::Distances {
            first: mm(distance),
            second: mm(depth),
            along: flat_at(b, z),
        })
    };
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section: Section::Chord,
    };
    blend(b, &[ask], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .done
        .body
}

fn end(centre: [f64; 3], axis: Vec3, radius: f64, d: f64, depth: f64, bore: bool) -> ThreadEnd {
    ThreadEnd {
        centre: Point3::new(centre[0], centre[1], centre[2]),
        axis,
        radius: mm(radius),
        distance: mm(d),
        depth: mm(depth),
        bore,
        wall: None,
    }
}

fn chamfer_end(b: &Brep, e: &ThreadEnd) -> Result<EndChamfered, RimConeError> {
    chamfer_end_by_cone(b, e, &mut PlainCx::new().cx(&doc()))
}

/// The body passes the full check: no finding and no pair undecided (row `PF2616`).
fn whole(b: &Brep, what: &str) {
    let doc = doc();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{what}: {:?} undecided {:?}",
        found.list,
        found.undecided
    );
}

/// The cone faces of `b`.
fn cones(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .count()
}

/// The ring a chamfer `d` along the end face and `h` down the wall takes off a plain crest of
/// radius `r`: its triangle turned at its centroid, `pi d h (r -+ d/3)` (Pappus).
fn ring(r: f64, d: f64, h: f64, bore: bool) -> f64 {
    let centroid = if bore { r + d / 3.0 } else { r - d / 3.0 };
    PI * d * h * centroid
}

/// `got`, the end chamfered on `threaded` by its cone, against the truth: the plain part
/// chamfered by the blend (its ring in closed form off it) and then threaded by `thread`. The
/// same volume to 1e-9, the full check clean, the same cone faces, and what the cut took off
/// some and less than the ring (the groove crosses the cone).
#[allow(clippy::too_many_arguments)]
fn held_to_truth(
    got: &EndChamfered,
    threaded: &Brep,
    plain: &Brep,
    thread: &Brep,
    crest: (f64, f64),
    d: f64,
    h: f64,
    bore: bool,
    what: &str,
) {
    let body = &got.done.body;
    whole(body, what);
    let chamfered = blend_chamfer(plain, crest.0, crest.1, d, h);
    let ring = ring(crest.0, d, h, bore);
    assert!(
        (vol(plain) - vol(&chamfered) - ring).abs() < 1e-9 * ring,
        "{what}: the plain chamfer is not its ring"
    );
    let truth = cut(&chamfered, thread);
    let (v, t) = (vol(body), vol(&truth));
    assert!((v - t).abs() < 1e-9 * t, "{what}: {v} against {t}");
    // some, and less than the ring: the groove's air fills part of it
    let taken = vol(threaded) - v;
    assert!(
        taken > 0.0 && taken < ring * (1.0 - 1e-6),
        "{what}: took {taken} of {ring}"
    );
    assert_eq!(cones(body), cones(&truth), "{what}: the cone faces");
    assert_eq!(got.cone_faces.len(), cones(body), "{what}: the faces made");
    for &f in &got.cone_faces {
        assert!(matches!(body.face(f).unwrap().surface(), Surface::Cone(_)));
    }
}

/// SolidCraft's M10 case: the bolt's lead-in chamfer, 1 x 45 degrees on its threaded end, is
/// the plain bolt's end chamfered (`pi (5 - 1/3)` off it) and then threaded; and so on its
/// other end, whose outward normal is down.
#[test]
fn an_m10_bolts_end_chamfer_is_the_plain_end_chamfered_then_threaded() {
    let (plain, thread) = (plain_bolt(), bolt_groove());
    let threaded = cut(&plain, &thread);
    let d = 1.0;
    for (z, axis) in [(HEIGHT, Vec3::Z), (0.0, -Vec3::Z)] {
        let e = end([0.0, 0.0, z], axis, MAJOR, d, d, false);
        let got = chamfer_end(&threaded, &e).unwrap();
        held_to_truth(
            &got,
            &threaded,
            &plain,
            &thread,
            (MAJOR, z),
            d,
            d,
            false,
            &format!("z {z}"),
        );
    }
}

/// A Thread's chamfered start at 30 degrees to the axis: 0.5 along the end face, `0.5 / tan 30`
/// down the wall, the plain end chamfered by those two distances and then threaded.
#[test]
fn a_bolts_end_chamfer_at_thirty_degrees_is_the_plain_end_chamfered_then_threaded() {
    let (plain, thread) = (plain_bolt(), bolt_groove());
    let threaded = cut(&plain, &thread);
    let (d, h) = (0.5, 0.5 * 3.0_f64.sqrt());
    let e = end([0.0, 0.0, HEIGHT], Vec3::Z, MAJOR, d, h, false);
    let got = chamfer_end(&threaded, &e).unwrap();
    held_to_truth(
        &got,
        &threaded,
        &plain,
        &thread,
        (MAJOR, HEIGHT),
        d,
        h,
        false,
        "30 degrees",
    );
}

/// A tapped M10 bore's entry chamfer, 0.5 out from the minor crest: the plain bore's
/// countersink (`pi 0.25 (r + 1/6)` off it) then threaded.
#[test]
fn a_tapped_bores_entry_chamfer_is_the_plain_countersink_then_threaded() {
    let (plain, thread) = (plain_block(), bore_groove());
    let threaded = cut(&plain, &thread);
    let d = 0.5;
    let e = end([0.0, 0.0, HEIGHT], Vec3::Z, MINOR, d, d, true);
    let got = chamfer_end(&threaded, &e).unwrap();
    held_to_truth(
        &got,
        &threaded,
        &plain,
        &thread,
        (MINOR, HEIGHT),
        d,
        d,
        true,
        "bore",
    );
}

/// The cut builds on a plain end alike: exactly the blend's ring off it, one cone face; with
/// the centre given 1e-4 off the end face (moved onto it) the same.
#[test]
fn a_plain_ends_chamfer_by_its_cone_is_the_blends_ring() {
    let plain = plain_bolt();
    let d = 1.0;
    let ring = ring(MAJOR, d, d, false);
    for z in [HEIGHT, HEIGHT + 1e-4] {
        let got = chamfer_end(&plain, &end([0.0, 0.0, z], Vec3::Z, MAJOR, d, d, false)).unwrap();
        let body = &got.done.body;
        whole(body, "plain");
        let taken = vol(&plain) - vol(body);
        assert!(
            (taken - ring).abs() < 1e-9 * ring,
            "z {z}: took {taken} of {ring}"
        );
        assert_eq!(got.cone_faces.len(), 1, "z {z}");
        assert_eq!(cones(body), 1, "z {z}");
    }
}

/// An end already chamfered past the cone (1 x 45 degrees, then asked 0.5) takes nothing more:
/// no cone face made, the volume as it was, not refused (the pin's "a thread's end whose cone
/// the part's own end already clears takes nothing more").
#[test]
fn an_end_already_clear_of_its_cone_takes_nothing() {
    let plain = plain_bolt();
    let chamfered = blend_chamfer(&plain, MAJOR, HEIGHT, 1.0, 1.0);
    let got = chamfer_end(
        &chamfered,
        &end([0.0, 0.0, HEIGHT], Vec3::Z, MAJOR, 0.5, 0.5, false),
    )
    .unwrap();
    assert!(got.cone_faces.is_empty());
    let (v, before) = (vol(&got.done.body), vol(&chamfered));
    assert!((v - before).abs() < 1e-9 * before, "{v} against {before}");
}

/// Numbers that make no section are refused, typed: a centre not finite, an axis of no
/// length, a distance not positive, a boss's section that reaches its axis.
#[test]
fn a_thread_end_with_no_section_is_refused() {
    let plain = plain_bolt();
    let ok = end([0.0, 0.0, HEIGHT], Vec3::Z, MAJOR, 1.0, 1.0, false);
    let mut bad = vec![
        ThreadEnd {
            centre: Point3::new(f64::NAN, 0.0, HEIGHT),
            ..ok
        },
        ThreadEnd {
            axis: Vec3::ZERO,
            ..ok
        },
        ThreadEnd {
            distance: mm(-1.0),
            ..ok
        },
        ThreadEnd {
            radius: mm(1.0),
            ..ok
        },
    ];
    bad.push(ThreadEnd {
        wall: Some(mm(f64::NAN)),
        ..ok
    });
    for e in &bad {
        let err = chamfer_end(&plain, e).unwrap_err();
        assert_eq!(err, RimConeError::NoSection, "{e:?}");
        assert_eq!(err.kind(), ErrorKind::Refused);
    }
}
