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
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, offset_faces, shell};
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

/// Whether `e` is the offset's typed refusal of a held chamfer's face of `body`: its size is
/// a law (`Size::Chords`, D59), which no reblend is asked at ([`BlendWhy::Size`]).
fn refused_held(e: &OffsetError, body: &Brep) -> bool {
    let OffsetError::Unsupported(OffsetUnsupported::Blend {
        face,
        why: BlendWhy::Size,
    }) = e
    else {
        return false;
    };
    body.face(*face)
        .is_some_and(|f| matches!(f.surface(), Surface::Procedural(_)))
}

/// The chamfer split at both of its rim's joints (hx 13, d 8.1) is Full clean; offset either
/// way, and shelled inward 0.5 with no face open, it is refused as every held chamfer is (the
/// offset does not reblend a chamfer whose size is held along the face chain, `BlendWhy::Size`,
/// split or not: the same at hx 12, d 1, whose pieces turn 0.03 degrees), naming one of the
/// chamfer's pieces: never a body across the new edges that is not one.
#[test]
fn a_rim_chamfer_split_at_its_joints_is_refused_by_offset_as_any_held_chamfer() {
    for (hx, d) in [(13.0, 8.1), (12.0, 1.0)] {
        let body = chamfered(hx, d);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "hx {hx} d {d}: {report:?}"
        );
        for t in [0.1, -0.1] {
            let e = grown(&body, t).map(|_| ()).unwrap_err();
            assert!(refused_held(&e, &body), "hx {hx} d {d} offset {t}: {e:?}");
        }
        let e = with_cx(|cx| shell(&body, &[], mm(-0.5), Join::Extend, cx))
            .map(|_| ())
            .unwrap_err();
        assert!(refused_held(&e, &body), "hx {hx} d {d} shell: {e:?}");
    }
}
