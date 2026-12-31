// Written for solidcorex. Apache-2.0.
//! A round of a loft's rim that fades to nothing where the loft touches the post on it (the
//! pin's `a_round_of_a_loft_rim_fades_where_the_loft_touches_the_post`, #22694, #12047).
//!
//! **Truth.** The loft between the r25 circle about (25, 0) at z = 0 and the r15 circle about
//! (15, 0) at z = 30 is an oblique cone (apex (0, 0, 75)); both circles pass through the
//! origin, so its generator there is the line x = y = 0, which also lies on the r15 cylinder
//! extruded 20 up from its top. Along that line the cone and the cylinder share their tangent
//! plane, so the rim where they meet is sharp everywhere but at (0, 0, 30), where its angle
//! falls to zero and a round's width with it. The joined body is Cavalieri's oblique frustum,
//! 10 (625 + 375 + 225) pi, plus the cylinder, 4500 pi: 16750 pi.
//!
//! The round fades to nothing at (0, 0, 30), the rim's middle: its ball's system is singular
//! there and the fading round is not built, so the pin refuses it naming that point
//! (`TraceFailure::RoundFades`, Unsupported); scx refuses it by
//! [`TraceError::RoundFades`](scx_blend::TraceError::RoundFades). Before the pin's change both
//! refused it as a smooth edge, which it is not. A chamfer of the rim is not a constant
//! round, and keeps the smooth edge's refusal (the pin names the fade in its constant-radius
//! solver only).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::loft::{Loft, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn circle(c: f64) -> Segment {
    Segment::circle(Point2::new(c, 0.0), c, Sense::Forward)
}

fn body() -> Brep {
    let sections = [
        Profile::new(level(0.0), vec![circle(25.0)]),
        Profile::new(level(30.0), vec![circle(15.0)]),
    ];
    let cone = cx_run(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body;
    let doc = Document::default();
    let region = Region::new(vec![circle(15.0)], vec![], doc.resolution()).unwrap();
    let post = made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(30.0), Length::from_mm(50.0)),
        &doc,
    )
    .unwrap()
    .body;
    cx_run(|cx| boolean(&cone, &post, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - 30.0).abs() < 1e-9 && (fmath::hypot(p.x - 15.0, p.y) - 15.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn refusal(size: Size, section: Section) -> InsertError {
    let b = body();
    let v = vol(&b);
    assert!((v - 16_750.0 * PI).abs() <= 1e-9 * v, "{v}");
    let edges = rim(&b);
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    cx_run(|cx| blend(&b, &[ask], cx)).unwrap_err()
}

#[test]
fn a_round_of_the_rim_fades_where_the_loft_touches_the_post() {
    let e = refusal(Size::Radius(Length::from_mm(1.0)), Section::Circle);
    let InsertError::Plan(PlanError::Read {
        cause: cause @ TraceError::RoundFades { at, .. },
        ..
    }) = e
    else {
        panic!("{e:?}");
    };
    assert!((at - Point3::new(0.0, 0.0, 30.0)).length() < 1e-9, "{at:?}");
    assert_eq!(cause.kind(), ErrorKind::Unsupported);
    assert_eq!(cause.name(), "trace_round_fades");
    assert!(
        cause
            .to_string()
            .starts_with("the round fades to nothing at (0, "),
        "{cause}"
    );
}

#[test]
fn a_chamfer_of_the_rim_keeps_the_smooth_refusal() {
    let e = refusal(
        Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        Section::Chord,
    );
    assert!(
        matches!(
            e,
            InsertError::Plan(PlanError::Read {
                cause: TraceError::Smooth { .. },
                ..
            })
        ),
        "{e:?}"
    );
}
