// Written for solidcorex. Apache-2.0.
//! Six edges at one vertex, three concave and three convex, every one rounded (row `PF5933`,
//! the pin's convex N x N corner and its n-sided patch), against the closed form.
//!
//! A tower `(-5..5)^2 x 10..20` on an L of three squares `(-5..5)^2`, `(5..15) x (-5..5)`,
//! `(-5..5) x (5..15)`, all `0..10` high. At `V = (5, 5, 10)` six edges meet: the tower's
//! upright edge, each wing's top edge beside the other wing (convex), the tower's foot on each
//! wing and the wings' inner upright edge (concave). No face's corner at `V` is concave, so the
//! pin builds its convex N x N corner (`find_concave_edgeuses` finds none), its patch the
//! n-sided one of six sides. The body's volume is `100 * 10 * 3 + 100 * 10 = 4000`; near `V`
//! the solid is the point reflection through `V` of its complement (`H = 2 h`, wings and tower
//! of 10), so rounding all six with one radius `r < 5` adds as much as it removes: `4000`
//! exactly, as the pin builds it. That is the reflection's doing, not the patch's: any patch
//! through the same rims keeps it, so the patch's tangency to its rounds is asserted on its
//! own, along every join. `h = 15` (`H = 20`) is the control the reflection does not cancel:
//! only the concave run past the tower's reflection, 10 long, survives, so
//! `V = 5000 + 10 * r^2 (1 - pi / 4)`, `5019.31416529423` at `r = 3`.
//!
//! The patch is an interpolation over sections of six centres, built in no rolling pass:
//! the rolling ball's corner refuses it (`RollingBallWhy::Shape`), blend-wide and picked at
//! the vertex; the setback corner refuses it as mixed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::rolling_corner::RollingBallWhy;
use scx_blend::{
    BlendAsk, BlendOptions, CornerAt, CornerChoice, CornerRoute, FillError, InsertError,
    SetbackStyleWhy, Size, blend_with, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// `scx_make::G1_ANGLE`, 0.5 degrees: the patch's joins are proved within it.
const G1: f64 = 0.5 * core::f64::consts::PI / 180.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tower on its L of wings `h` high, the tower to 20.
fn tower(h: f64) -> Brep {
    let wings = prism(
        &[
            [-5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
        ],
        0.0,
        h,
    );
    let up = prism(
        &[[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]],
        h,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&wings, &up, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The six edges at `V = (5, 5, h)`, by their middles.
fn six(body: &Brep, h: f64) -> Vec<EdgeId> {
    let middles = [
        [5.0, 5.0, (h + 20.0) / 2.0],
        [10.0, 5.0, h],
        [5.0, 10.0, h],
        [5.0, 0.0, h],
        [0.0, 5.0, h],
        [5.0, 5.0, h / 2.0],
    ];
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                middles
                    .iter()
                    .any(|m| (p - Point3::new(m[0], m[1], m[2])).length() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 6, "{found:?}");
    found
}

fn asks(body: &Brep, h: f64, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: six(body, h),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn vertex_at(body: &Brep, at: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - at).length() < 1e-9)
        .unwrap()
        .id()
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

/// `b` is a solid with no Full finding, nothing undecided or unchecked, and keeps its
/// contract.
fn clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    assert!(report.unchecked.is_empty(), "{:?}", report.unchecked);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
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

/// The largest angle between the normals of the two faces of edge `e` along it, at 33
/// points, each read on its face's surface at the use's pcurve.
fn crease(b: &Brep, e: EdgeId) -> f64 {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("edge {e:?} is collapsed");
    };
    let n = 32;
    (0..=n)
        .map(|i| {
            let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
            let normals: Vec<Vec3> = edge
                .uses()
                .map(|u| {
                    let UseGeom::Pcurve { curve, .. } = u.geom() else {
                        panic!("edge {e:?} has a use with no pcurve");
                    };
                    u.face()
                        .surface()
                        .normal(curve.point(t), [Approach::Above; 2])
                        .unwrap()
                        .into()
                })
                .collect();
            let [a, b] = normals.as_slice() else {
                panic!("edge {e:?} is not between two faces");
            };
            fmath::atan2(a.cross(*b).length(), a.dot(*b).abs())
        })
        .fold(0.0, f64::max)
}

/// The largest crease of the patch: its joins to the rounds (outer) and between its own
/// faces (inner).
fn patch_creases(b: &Brep) -> [f64; 2] {
    let mut worst = [0.0_f64; 2];
    for e in b.edges() {
        let kinds: Vec<bool> = e
            .uses()
            .map(|u| matches!(u.face().surface(), Surface::Nurbs(_)))
            .collect();
        let k = match kinds.as_slice() {
            [true, true] => 1,
            [true, false] | [false, true] => 0,
            _ => continue,
        };
        worst[k] = worst[k].max(crease(b, e.id()));
    }
    worst
}

#[test]
fn six_rounds_at_one_vertex_keep_the_volume() {
    let body = tower(10.0);
    assert!((vol(&body) - 4000.0).abs() < 1e-7);
    for r in [1.0, 3.0] {
        let asks = asks(&body, 10.0, r);
        // the pin's convex N x N corner: no face's corner at V is concave
        let p = plan(
            &body,
            &asks,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let at_v = p.corners().iter().find(|c| c.blended().len() == 6).unwrap();
        assert_eq!(
            classify(&body, &p, &asks, at_v, &BlendOptions::default()),
            CornerRoute::ConvexNxN
        );
        let out = run(&body, &asks, &BlendOptions::default()).unwrap();
        clean(&out);
        // 12 planes, 6 cylinders, 6 patch faces: the pin's 24
        assert_eq!(out.faces().count(), 24, "r {r}");
        let v = vol(&out);
        assert!((v - 4000.0).abs() < 1e-7, "r {r}: {v}");
    }
}

#[test]
fn the_six_sided_patch_is_tangent_to_its_rounds_and_itself() {
    let body = tower(10.0);
    for r in [0.25, 3.0, 4.9] {
        let out = run(&body, &asks(&body, 10.0, r), &BlendOptions::default()).unwrap();
        let [outer, inner] = patch_creases(&out);
        assert!(
            outer < G1 && inner < G1,
            "r {r}: outer {outer}, inner {inner}"
        );
    }
}

#[test]
fn a_lower_pair_of_wings_is_the_closed_form_s() {
    let body = tower(15.0);
    let r = 3.0;
    let out = run(&body, &asks(&body, 15.0, r), &BlendOptions::default()).unwrap();
    clean(&out);
    assert_eq!(out.faces().count(), 24);
    let want = 5000.0 + 10.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
    let v = vol(&out);
    assert!((v - want).abs() < 1e-7, "{v} against {want}");
}

#[test]
fn no_ball_rolls_the_six_sided_corner_and_no_setback_takes_it() {
    let body = tower(10.0);
    let asks = asks(&body, 10.0, 3.0);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    let style = |corner| BlendOptions {
        corner,
        ..BlendOptions::default()
    };
    let picked = |corner| BlendOptions {
        corner_at: vec![CornerAt { vertex: v, corner }],
        ..BlendOptions::default()
    };
    for opts in [
        style(CornerChoice::RollingBall),
        picked(CornerChoice::RollingBall),
    ] {
        match run(&body, &asks, &opts) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::RollingBall { why, .. },
            }) => {
                assert_eq!(vertex, v);
                assert_eq!(why, RollingBallWhy::Shape);
            }
            other => panic!("{other:?}"),
        }
    }
    for opts in [style(CornerChoice::Setback), picked(CornerChoice::Setback)] {
        match run(&body, &asks, &opts) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::Setback { why, .. },
            }) => {
                assert_eq!(vertex, v);
                assert_eq!(why, SetbackStyleWhy::Mixed);
            }
            other => panic!("{other:?}"),
        }
    }
}
