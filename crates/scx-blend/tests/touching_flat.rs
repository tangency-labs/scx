// Written for solidcorex. Apache-2.0.
//! Row `PF2082` (the pin's #26813, `blend::touching_faces`): a flat that just touches a
//! cone's top rim, rounded along the tangent chain of its outline and the rim.
//!
//! The cone has radius 100 at z 0 and 50 at z 100; the upright flat y = 50 touches the top
//! rim at (0, 50, 100) only. The flat and the top share no edge, only that vertex, where the
//! flat's outline (a hyperbola on y = 50) and the rim leave along one line. The rounded body
//! is the body one rolling ball leaves: between the two balls that touch all three faces it
//! is the cylinder of the ball rolling on the flat and the top alone.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, InsertError, Size, TouchingError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The tangent chain through the flat's outline at z 50 (where the cone's radius is 75),
/// within half a degree, as SolidCraft picks it: both halves of the outline and the rim (the
/// pin's Boolean splits the rim at the touching point; scx's leaves it one closed edge
/// through it, which the chain takes whole, row PF2209).
fn chain(body: &Brep) -> Vec<EdgeId> {
    let pick = edge_at(body, [3125.0_f64.sqrt(), 50.0, 50.0]);
    let chain = scx_bodyq::tangent_edge_chain(
        body,
        &[pick],
        &[],
        scx_bodyq::ChainAngles::one(0.5_f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    assert!(chain.edges.contains(&edge_at(body, [-50.0, 0.0, 100.0])));
    chain.edges
}

/// SolidCraft #26813's body: the cone cut by the upright flat y = 50, which touches the top
/// rim at (0, 50, 100) only.
fn cone_with_a_flat_touching_its_rim() -> Brep {
    let cone = made::cone(
        &Frame::WORLD,
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let beyond = block([-150.0, 50.0, -10.0], [300.0, 200.0, 120.0]);
    op(&cone, &beyond, BooleanOp::Subtract)
}

/// The body before: the frustum, pi h (R^2 + R r + r^2) / 3, less the segment beyond y = 50,
/// the pin's 1 602 067.7916.
const BEFORE: f64 = 1_602_067.791_6;

/// The pin's volumes of the chain rounded at whole radii 1 to 20 (index r - 1), derived by
/// hand as the opening of the convex body by the ball (the pin's `TOUCHING_FLAT_ROUNDED`,
/// ops `tests/blend.rs`): the integrals over the hyperbola, the rim, the segment between the
/// flat and the top and the two balls at its ends, by adaptive quadrature to 1e-4 mm^3.
const ROUNDED: [f64; 20] = [
    1_602_037.276_0,
    1_601_943.114_4,
    1_601_782.635_0,
    1_601_553.751_2,
    1_601_254.641_1,
    1_600_883.637_8,
    1_600_439.173_0,
    1_599_919.743_3,
    1_599_323.885_6,
    1_598_650.160_3,
    1_597_897.137_0,
    1_597_063.382_1,
    1_596_147.448_9,
    1_595_147.867_6,
    1_594_063.135_9,
    1_592_891.709_7,
    1_591_631.994_5,
    1_590_282.335_3,
    1_588_841.007_0,
    1_587_306.203_6,
];

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<scx_blend::Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

/// The rounded body at radius `r`: a solid with nothing wrong, of six faces more than before
/// (the two rounds along the flat's outline, the rim's round, the cylinder between the flat
/// and the top and the two balls at its ends), the cylinder among the faces made, and of the
/// volume derived by hand, to 2e-3 mm^3. The pin makes seven: its Boolean splits the rim at
/// the touching point, so its rim's round is in two pieces; scx's rim is one closed edge
/// (row `PF2209`), and its round one face. The check is of `scope`; a full check decides
/// every crossing of the cone, but at the radii of `CONE_UNDECIDED` (row `PF2307`).
fn rounds_as_derived(r: usize, scope: Scope) {
    let body = cone_with_a_flat_touching_its_rim();
    assert!((vol(&body) - BEFORE).abs() < 1e-3, "{}", vol(&body));
    let faces = body.faces().len();
    let edges = chain(&body);
    let made = round(&body, edges, r as f64).unwrap_or_else(|e| panic!("r {r}: {e} {e:?}"));
    let out = &made.done.body;
    let report = with_cx(|cx| scx_check::check(out, cx, scope)).unwrap();
    assert!(report.list.is_empty(), "r {r}: {:?}", report.list);
    if matches!(scope, Scope::Full) && !CONE_UNDECIDED.contains(&r) {
        let cone = (out.faces())
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .id();
        let on_cone: Vec<_> = (report.undecided.iter())
            .filter(|u| match u {
                Undecided::SsiRefused { a, b, .. } | Undecided::FacesCross { a, b, .. } => {
                    *a == cone || *b == cone
                }
                _ => false,
            })
            .collect();
        assert!(on_cone.is_empty(), "r {r}: {on_cone:?}");
    }
    if matches!(scope, Scope::Full) && !SPHERE_UNDECIDED.contains(&r) {
        let on_ball = |f: &scx_brep::FaceId| {
            out.face(*f)
                .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
        };
        let on_balls: Vec<_> = (report.undecided.iter())
            .filter(|u| match u {
                Undecided::SsiRefused { a, b, .. } | Undecided::FacesCross { a, b, .. } => {
                    on_ball(a) || on_ball(b)
                }
                _ => false,
            })
            .collect();
        assert!(on_balls.is_empty(), "r {r}: {on_balls:?}");
    }
    assert_eq!(report.class, Class::Solid, "r {r}");
    assert_eq!(out.faces().len(), faces + 6, "r {r}");
    assert!(made.removed.is_empty(), "r {r}: {:?}", made.removed);
    let mut named: Vec<_> = made.made.iter().map(scx_blend::MadeFace::face).collect();
    named.sort_unstable();
    named.dedup();
    assert_eq!(named.len(), 6, "r {r}: {:?}", made.made);
    let (v, expected) = (vol(out), ROUNDED[r - 1]);
    assert!((v - expected).abs() < 2e-3, "r {r}: {v} against {expected}");
}

/// The radii at which the full check leaves the cone's crossing of a round undecided (row
/// `PF2307`). At 3 the tube along the cone's joint with the round drops end runs of 8.4 and
/// 13.4 mm, the corner balls asked to reach that far stay open, and the uv box of the cone
/// along the run goes unresolved. At 14 and 15 the ball held the runs but its hole, square
/// about the foot, stopped short of them; the hole now grows toward the runs (row `PF2307`).
const CONE_UNDECIDED: [usize; 1] = [3];

/// The radii at which the full check leaves a ball's crossing of the rim's round undecided
/// (row `PF2297`). Through 9 the round's tube along the ball's edge is never taken, so the
/// pair is asked as it is and refused (the round is procedural); at 15 to 17 the tube drops
/// its run at the pole, but an ask beside the ball's other vertex goes unresolved. At the
/// other radii the corner ball at the pole, on the ball turned so the pole is on its
/// equator, proves what the tube dropped.
const SPHERE_UNDECIDED: [usize; 12] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17];

/// Where a flat just touches a cone's top rim, the flat's outline and the rim, one tangent
/// chain, round to the body one rolling ball leaves (the pin's
/// `a_flat_touching_a_cone_s_rim_rounds_with_it_at_small_radii`).
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_small_radii() {
    for r in 1..=7 {
        rounds_as_derived(r, Scope::Full);
    }
}

/// As the small radii, radii 8 to 14.
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_middle_radii() {
    for r in 8..=14 {
        rounds_as_derived(r, Scope::Full);
    }
}

/// As the small radii, radii 15 to 20. The full check at 16 to 19 took over a minute each
/// while the corner balls at the cone's ends were open, with the cone's crossings of the
/// rim's round undecided; with the balls proved it takes seconds (row `PF2297`).
#[test]
fn a_flat_touching_a_cone_s_rim_rounds_with_it_at_large_radii() {
    for r in 15..=20 {
        rounds_as_derived(r, Scope::Full);
    }
}

/// The cut ahead of the rounds takes nothing but the wedge between the two faces. The body
/// with a block beside it (x from 92, clear of the flat and the top by 0.1) and a bar from
/// the block towards the touching point, from x = 95 back to x = 89, of section y 49 to 49.8,
/// z 99 to 99.8: inside the corner the flat's plane and the top's plane make, outside the
/// round of radius 5 between them. At radius 5 the cut runs to x = 91.6 (the flat's outline
/// reaches 86.6, and a radius more), so the bar enters it through its end and nothing else.
/// The round is refused, naming the corner (the pin's
/// `a_flat_touching_a_cone_s_rim_is_refused_where_the_cut_would_take_other_material`).
#[test]
fn a_flat_touching_a_cone_s_rim_is_refused_where_the_cut_would_take_other_material() {
    let body = cone_with_a_flat_touching_its_rim();
    let body = op(
        &body,
        &block([92.0, 0.0, 0.0], [48.0, 49.9, 99.9]),
        BooleanOp::Union,
    );
    let body = op(
        &body,
        &block([89.0, 49.0, 99.0], [6.0, 0.8, 0.8]),
        BooleanOp::Union,
    );
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid);
    let edges = chain(&body);
    match round(&body, edges, 5.0) {
        Err(e @ InsertError::Touching { .. }) => {
            // The pin answers `Error::CornerUnsupported` here ("not supported yet"), so the
            // refusal is `Unsupported`, not `Refused`: the count file's landing for the pin's
            // case (PF2322).
            assert_eq!(e.kind(), ErrorKind::Unsupported);
            assert_eq!(e.name(), "blend_touching_faces");
            let InsertError::Touching { at, cause, .. } = e else {
                unreachable!()
            };
            assert_eq!(cause, TouchingError::OtherMaterial);
            assert!(
                at.x.abs() < 1e-6 && (at.y - 50.0).abs() < 1e-6 && (at.z - 100.0).abs() < 1e-6,
                "{at:?}"
            );
        }
        other => panic!("expected the corner refused, got {other:?}"),
    }
}
