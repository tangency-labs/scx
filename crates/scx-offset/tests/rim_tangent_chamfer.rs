// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered past a round's tangent line (row `PF6113`, D59), its chamfer split
//! at the rim's joints `x = 10` into pieces with their own nets, then offset and shelled. The
//! body: a block `[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10, a
//! through hole r 5 about the vertical axis at `(hx, 25)`, its top rim chamfered d (scx-blend's
//! `rim_tangent_chamfer` tests build it at its D59 volume).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blend(body: &Brep, ask: BlendAsk) -> Brep {
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The rim of the hole about `(hx, 25)` chamfered d.
fn chamfered(hx: f64, d: f64) -> Brep {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = edges(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    let rounded = blend(
        &b,
        BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        },
    );
    let hole = cylinder(
        &up(Point3::new(hx, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let holed = with_cx(|cx| boolean(&rounded, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - hx) * (q.x - hx) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && q.z > 1.0
    });
    blend(
        &holed,
        BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        },
    )
}

/// Every face of `b` moved `d` along its normal.
fn grown(b: &Brep, d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|done| done.body)
}

/// Whether `e` says by name what the offset can't do, and is no fault of its own.
fn refused_by_name(e: &OffsetError) -> bool {
    e.kind() != ErrorKind::Defect
}

/// A solid with no fault in a full check, its volume `truth` to within what the chamfer's faces are
/// held to, the zone, over their area: the other faces are exact planes and cylinders. What the
/// check may leave undecided is where two of the chamfer's nets meet at the rib between them, and
/// only where `creased`.
fn at_its_truth(b: &Brep, truth: f64, creased: bool, what: &str) {
    let chamfer = |f: FaceId| {
        let f = b.face(f).unwrap();
        !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_))
    };
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    for u in &report.undecided {
        assert!(
            matches!(u, Undecided::SsiRefused { a, b, .. } if creased && chamfer(*a) && chamfer(*b)),
            "{what}: {u:?}"
        );
    }
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    let v = volume(b, rel, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value;
    let rel = RelAccuracy::new(1e-6).unwrap();
    let area: f64 = b
        .faces()
        .filter(|f| chamfer(f.id()))
        .map(|f| {
            face_area(f, rel, &mut Scratch::new(), &mut budget, &stop)
                .unwrap()
                .value
        })
        .sum();
    let allowed = Document::default().resolution().zone().mm() * area;
    assert!(
        (v - truth).abs() <= allowed,
        "{what}: {v} against {truth}, {allowed:e} allowed"
    );
}

/// The chamfer split at both of its rim's joints (hx 13, d 8.1) is Full clean; offset either way it
/// is built at its truth, and shelled inward 0.5 with no face open it is refused by name: never a
/// body across the new edges that is not one, and never a defect (row `PF1992`: the offset net's fit
/// ran in on a place of the held net it can't follow until its breaks were a few roundings apart).
/// At hx 12, d 1, whose pieces turn 0.03 degrees, the shell is built at its truth too
/// ([`shelled_at_its_truth`]).
///
/// The offsets were refused before issue 2996: where the chamfer's foot on the top comes to the
/// round's tangent line two smooth edges cross at a corner of four faces, which comes apart as they
/// move. At hx 13 the offset in 0.1 is held to the integral of row `PF12044` too
/// ([`offset_in_at_its_truth`]).
///
/// The truth: every face moved `t` along its normal and extended. The stock, a closed form and a
/// quadrature over the hole's disc, less what the moved chamfer cuts off it. The chamfer is made
/// from its definition alone: the chord between the two feet, each d along the section in the plane
/// square to the rim. It is moved along the normal of that ruled surface, and what is between it and
/// the top or the round is integrated about the hole's axis, with both pieces at a joint run on
/// till they meet. Not moved it gives 23127.081840 and 21565.863140 where the bodies have
/// 23127.081833 and 21565.863125.
#[test]
fn a_rim_chamfer_split_at_its_joints_is_offset_at_its_truth() {
    for (hx, d, truths) in [
        (13.0, 8.1, [22_248.545_854, 20_892.636_325]),
        (12.0, 1.0, [23_819.330_885, 22_443.834_768]),
    ] {
        let body = chamfered(hx, d);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "hx {hx} d {d}: {report:?}"
        );
        let slight = (hx, d) == (12.0, 1.0);
        for (t, truth) in [0.1, -0.1].into_iter().zip(truths) {
            let what = format!("hx {hx} d {d} offset {t}");
            let made = grown(&body, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(made.faces().len(), body.faces().len(), "{what}");
            at_its_truth(&made, truth, !slight, &what);
            if (hx, t) == (13.0, -0.1) {
                offset_in_at_its_truth(&body);
            }
        }
        if slight {
            shelled_at_its_truth(&body);
            continue;
        }
        let e = with_cx(|cx| shell(&body, &[], mm(-0.5), Join::Extend, cx))
            .map(|_| ())
            .unwrap_err();
        assert!(refused_by_name(&e), "hx {hx} d {d} shell: {e:?}");
    }
}

/// The body at hx 13, d 8.1 with every face moved in 0.1, at its truth.
///
/// The truth is an integral without a kernel. The unchamfered body moved in, in closed form and a
/// quadrature over the hole's disc, is 22456.797566. Off it comes the height, over the plan,
/// between its top and the chamfer's rulings moved in along their normals, 1564.370692. The rib at
/// each joint, where the pieces turn 2.55 degrees and overlap moved in, is taken once: 0.209462
/// back on. (The same integral with nothing moved gives the body's D59 truth, 21565.863141.)
///
/// The check finds nothing. It may leave open only whether the chamfer's pieces meet anywhere but
/// at the rib or the joint they share.
fn offset_in_at_its_truth(body: &Brep) {
    const TRUTH: f64 = 20_892.636_336;
    let made = grown(body, -0.1).unwrap();
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    let chamfer = |f: FaceId| {
        let s = made.face(f).unwrap().surface();
        !matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
    };
    assert!(
        report.list.is_empty()
            && report.class == Class::Solid
            && (report.undecided.iter()).all(|u| {
                matches!(*u, Undecided::SsiRefused { a, b, .. } if chamfer(a) && chamfer(b))
            }),
        "{report:?}"
    );
    let rel = RelAccuracy::new(1e-12).unwrap();
    let mut budget = Budget::unlimited();
    let v = volume(&made, rel, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value;
    assert!((v - TRUTH).abs() < 1e-3, "{v} against {TRUTH}");
}

/// The body at hx 12, d 1 shelled inward 0.5 with no face open, at its truth.
///
/// The truth is the chamfered body's D59 volume, 23127.081833, less the inner solid's,
/// 19800.717146: every face moved in 0.5 and extended. That is the unchamfered body moved in
/// (19808.888429, a closed form and a quadrature over the hole's disc) less its part nearer
/// than 0.5 to the chamfer's ruled surface, 8.171283, integrated in the surface's normal
/// coordinates with the overlap at the 0.0318 degree crease on each joint's rib taken off
/// (the same integration gives the chamfer's own wedge at its D59 truth, 16.671841).
///
/// The miss allowed is what the chamfer's faces are held to, the zone, over their area on both
/// skins, measured here: the other faces are exact planes and cylinders.
fn shelled_at_its_truth(body: &Brep) {
    const TRUTH: f64 = 23_127.081_833 - 19_800.717_146;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let mut settings = Settings::new();
        settings.proofs = proofs;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(body, &[], mm(-0.5), Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .body;
        let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        let rel = RelAccuracy::new(1e-12).unwrap();
        let mut budget = Budget::unlimited();
        let v = volume(&made, rel, &mut Scratch::new(), &mut budget, &stop)
            .unwrap()
            .value;
        let chamfer: f64 = made
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
            .map(|f| {
                let rel = RelAccuracy::new(1e-6).unwrap();
                face_area(f, rel, &mut Scratch::new(), &mut budget, &stop)
                    .unwrap()
                    .value
            })
            .sum();
        let allowed = doc.resolution().zone().mm() * chamfer;
        assert!(
            (v - TRUTH).abs() <= allowed,
            "{proofs:?}: {v} against {TRUTH}, {allowed:e} allowed"
        );
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{proofs:?}: {report:?}"
        );
    }
}
