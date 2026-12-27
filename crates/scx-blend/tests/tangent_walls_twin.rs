// Written for solidcorex. Apache-2.0.
//! Row `PF6047`: cylinder `a` (radius 1, length 6, along `x`, centred on the origin) united
//! with cylinder `b` (radius 1, along `z`, from `a`'s axis up to 2 past its wall): equal
//! radii, square to each other, so their walls are tangent where they meet at `(0, +-1, 0)`,
//! the ends of the joint's two half ellipses (the case lab's `two_cylinders` at lean 90,
//! `rb` 1). The union's NURBS twin (each face its exact NURBS image, geometry promotion
//! disabled) has its own seams: `a`'s image crosses the joint at a tangent point, `b`'s at
//! the top of one half ellipse, splitting it in two links. Each link with a tangent end is
//! traced from that end, as the pin's `c3_trace_start` starts it, also where its rail
//! crosses its support's own seam (`Owed::TraceAtSeam`): before the row the rail runs across
//! `a`'s seam were marched toward the tangent point, ran out short of it, and the corner
//! there was read as a turn and refused (`blend_via_setback`). A run across a seam with no tangent
//! end keeps its own kind (`scx_blend::trace`'s tests, the drum's rim).
//!
//! No closed form is known for the round; the volume and area are compared with the pin's (the
//! twin and the analytic union build the same body there), each within a regression tolerance of
//! its own ([`VOLUME_WITHIN`], [`AREA_WITHIN`]): neither is a proved bound.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, decided, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{RailError, Section};
use scx_testkit::bodies::made;

/// How near the pin's volume, in mm^3: a regression tolerance, about ten times the difference
/// seen (8.1e-8).
const VOLUME_WITHIN: f64 = 1e-6;

/// How near the pin's area, in mm^2: a regression tolerance, about ten times the difference
/// seen (5.2e-7).
const AREA_WITHIN: f64 = 5e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion disabled as the case lab runs a twin.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The union of `a` and `b`.
fn joined() -> Brep {
    let doc = Document::default();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let fa = Frame::new(Point3::new(-3.0, 0.0, 0.0), x, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let a = made::cylinder(&fa, mm(1.0), mm(6.0), &doc).unwrap().body;
    let fb = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let b = made::cylinder(&fb, mm(1.0), mm(3.0), &doc).unwrap().body;
    within(Proofs::Prove, |cx| boolean(&a, &b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The joint: the edges whose middle lies on both walls.
fn joint(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (fmath::hypot(q.y, q.z) - 1.0).abs() <= 1e-7
                    && (fmath::hypot(q.x, q.y) - 1.0).abs() <= 1e-7
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Row `PF6047`: the twin's joint rounded 0.1 in Sample builds one solid, the pin's 8 faces,
/// with the pin's volume and area.
#[test]
fn the_twin_of_tangent_walls_rounds_from_its_tangent_points() {
    let twin = nurbs_twin(&joined(), &[]).unwrap().body;
    let edges = joint(&twin);
    // two half ellipses, one split at `b`'s seam
    assert_eq!(edges.len(), 3, "{edges:?}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.1)),
        section: Section::Circle,
    };
    let got = within(Proofs::Sample, |cx| blend(&twin, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let report = within(Proofs::Sample, |cx| {
        scx_check::check(&got, cx, Scope::Full).unwrap()
    });
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(report.class, Class::Solid);
    // the links across `a`'s seam are the caller's sampled trace too: the decision is marked,
    // and nothing is left owing the seam's kind
    let marks = decided(&got);
    assert!(
        marks.iter().any(|(_, o)| *o == Owed::SampledTrace),
        "{marks:?}"
    );
    let owed: Vec<_> = sampled_warnings(&got).iter().map(|w| w.kind).collect();
    assert!(
        !owed
            .iter()
            .any(|k| format!("{k:?}").contains("TraceAtSeam")),
        "{owed:?}"
    );
    assert_eq!(got.faces().count(), 8);
    // every face of it is drawn
    let size = scx_tess::extent(&got);
    let spec = scx_tess::MeshTolerance::display_of(size)
        .spec(size, got.resolution())
        .unwrap();
    let (_, drawn) =
        scx_tess::display_mesh(&got, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(drawn.unmeshed.is_empty(), "{:?}", drawn.unmeshed);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    let v = volume(&got, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(&got, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let (pin_v, pin_a) = (25.613_043_910_894, 57.871_633_186_420);
    assert!(
        (v - pin_v).abs() <= VOLUME_WITHIN,
        "volume {v} vs the pin's {pin_v}"
    );
    assert!(
        (a - pin_a).abs() <= AREA_WITHIN,
        "area {a} vs the pin's {pin_a}"
    );
}

/// The same twin, ask and settings under Prove, which builds no body. Both walls have a knot line
/// at the top of each half ellipse, `(+-1, 0, 1)`: a proved rail crosses one line at a station by a
/// joint, so the run is refused there by name (row `PF6964`). A clean solid at the pin's volume is
/// accepted for when two lines are crossed at one station.
///
/// Row `PF6405` is what comes next and stays owed: Prove has no traced start at a tangent end,
/// so a corner at a tangent point is read as a turn and refused (`ViaSetback`), where Sample
/// builds. The rail stops before that corner is reached.
#[test]
fn the_twin_under_prove_is_refused_where_both_walls_have_a_knot_line() {
    let twin = nurbs_twin(&joined(), &[]).unwrap().body;
    let edges = joint(&twin);
    let walls =
        |e: EdgeId| -> BTreeSet<FaceId> { twin.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let pair = walls(edges[0]);
    assert_eq!(pair.len(), 2);
    assert!(edges.iter().all(|&e| walls(e) == pair), "{edges:?}");
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.1)),
        section: Section::Circle,
    };
    match within(Proofs::Prove, |cx| blend(&twin, &[ask], cx)) {
        Err(InsertError::Plan(PlanError::Trace {
            cause:
                TraceError::Rail {
                    edge,
                    cause: RailError::KnotLine { t },
                },
            ..
        })) => {
            // the half ellipses' middle: a quarter of a net's turn from the tangent points
            let shape = twin.edge(edge).unwrap().shape().clone();
            let EdgeShape::Curve { curve, .. } = &shape else {
                panic!("{shape:?}");
            };
            for t in t {
                let at = curve.point(t);
                let off = [1.0, -1.0].map(|x| at.distance(Point3::new(x, 0.0, 1.0)));
                assert!(off.iter().any(|&d| d <= 1e-9), "{at:?}");
            }
        }
        Err(e) => panic!("{e:?}"),
        Ok(built) => {
            let got = built.done.body;
            let report = within(Proofs::Prove, |cx| {
                scx_check::check(&got, cx, Scope::Full).unwrap()
            });
            assert!(report.list.is_empty(), "{report:?}");
            assert_eq!(report.class, Class::Solid);
            let acc = RelAccuracy::new(1e-12).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = volume(&got, acc, &mut scratch, &mut budget, &Stop::new())
                .unwrap()
                .value;
            assert!((v - 25.613_043_910_894).abs() <= VOLUME_WITHIN, "{v}");
        }
    }
}
