// Written for solidcorex. Apache-2.0.
//! Rounds whose edges run on into each other past a sharp side edge turn there (88 row
//! `PF901`, group 15; the pin's `blend_corner::classify`, `side_edges_tangent`, and its kernel
//! case `12034-round-loft-square-to-circle-circular-rim`).
//!
//! The body is the ruled loft from the square of side 30 at `z = 0` to the circle of radius 10
//! at `z = 30`, its sides' ends joined to the quarter arcs' ends. The four walls are tangent in
//! pairs at the circle's quarter points and nowhere else along the edges between them, so the
//! circular rim is one smooth curve whose rounds have two balls at each such edge.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, CornerKind, Size, blend, plan};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::loft::{Loft, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

/// The walls' volume before rounding, and after the rim is rounded 2: eight wedges by symmetry,
/// each the cone over its piece of wall, of round and of top, integrated by Gauss-Legendre from
/// the ball's closed conditions (its centre 2 off the top and off the ruled wall) apart from the
/// kernel, 24 and 40 points a side agreeing to 1e-13. The round is cut at the mirror plane of
/// the side edge.
const LOFT: f64 = 17_518.306_041_212_04;
const ROUNDED: f64 = 17_488.126_762_179_36;

/// The frame at height `z`, its axes the model's.
fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn square_to_circle() -> Brep {
    let turned = |h: f64| [(h, -h), (h, h), (-h, h), (-h, -h)].map(|(x, y)| Point2::new(x, y));
    let sides = turned(15.0);
    let rim = turned(10.0 * core::f64::consts::FRAC_1_SQRT_2);
    let square = (0..4)
        .map(|i| Segment::line(sides[i], sides[(i + 1) % 4]))
        .collect();
    let circle = (0..4)
        .map(|i| {
            Segment::arc(
                Point2::new(0.0, 0.0),
                rim[i],
                rim[(i + 1) % 4],
                Sense::Forward,
            )
        })
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    loft(
        &[
            Profile::new(level(0.0), square),
            Profile::new(level(30.0), circle),
        ],
        &Loft::new(LoftRules::as_saved()),
        &mut cx,
    )
    .unwrap()
    .body
}

/// The edges whose both ends are at height `z`.
fn edges_at(body: &Brep, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().z - z).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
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

#[test]
fn the_rim_of_a_square_to_circle_loft_turns_at_each_side_edge() {
    let body = square_to_circle();
    let got = vol(&body);
    assert!((got - LOFT).abs() <= 1e-9 * LOFT, "{got} != {LOFT}");

    let asks = [BlendAsk {
        edges: edges_at(&body, 30.0),
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    assert_eq!(asks[0].edges.len(), 4);
    let planned = plan(
        &body,
        &asks,
        Length::from_mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(planned.chains().len(), 4);
    let kinds: Vec<CornerKind> = planned
        .corners()
        .iter()
        .map(scx_blend::Corner::kind)
        .collect();
    assert_eq!(kinds, [CornerKind::Turn; 4]);

    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&body, &asks, &mut cx).unwrap().done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    // four walls, four rounds, the top and the bottom
    assert_eq!(out.faces().count(), 10);
    // the mitres are nets within the approximation tolerance
    let got = vol(&out);
    assert!(
        (got - ROUNDED).abs() <= 2e-8 * ROUNDED,
        "{got} != {ROUNDED}"
    );
}

/// The body of the closed polygon `at` in `frame`, from its plane to `height` above it.
fn prism(frame: &Frame, at: &[[f64; 2]], height: f64) -> Brep {
    let doc = Document::default();
    let sides = (0..at.len())
        .map(|i| {
            let ([a, b], [c, d]) = (at[i], at[(i + 1) % at.len()]);
            Segment::line(Point2::new(a, b), Point2::new(c, d))
        })
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(height));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// A fin one wide with its underside at `z = 5 + 3y/4`, joined to a 10 x 1 x 10 base. Its two
/// root edges meet at `(1, 0, 5)`, and their rounds go on past the fin's width.
fn sloping_fin(mirrored: bool) -> Brep {
    let (base_x, fin_x) = if mirrored { (-10.0, -1.0) } else { (0.0, 0.0) };
    let base = [[0.0, -1.0], [10.0, -1.0], [10.0, 0.0], [0.0, 0.0]].map(|[x, y]| [x + base_x, y]);
    // the fin's section lies in y and z, swept along x
    let across = Frame::new(
        Point3::new(fin_x, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let fin = [[-0.5, 4.625], [6.0, 9.5], [6.0, 10.0], [-0.5, 10.0]];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(
        &prism(&level(0.0), &base, 10.0),
        &prism(&across, &fin, 1.0),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap()
    .body
}

/// The fin's volume with both root edges rounded at `r`, its circular sections integrated
/// apart from the kernel (the pin's closed form): at the height `y = r t`, with
/// `q = sqrt(2t - t^2)`, the side strip is `r (1 - q)` and the bottom strip
/// `r (3t/4 + 1/2 - q)`, which ends at `t = 2/5`, where the circle touches the sloping plane.
/// The strips give the square term, their common rectangle and the side strip's sloping end
/// the cube. The fin unrounded is `100 + 30 - 13.5`.
fn sloping_fin_volume(r: f64) -> f64 {
    let (pi, a) = (core::f64::consts::PI, scx_num::fmath::atan(0.75));
    let strips = 5.5 - 1.5 * pi + 0.5 * a;
    let corner = 53.0 / 120.0 - 3.0 * pi / 8.0 + 9.0 * a / 8.0;
    116.5 + strips * r * r + corner * r * r * r
}

/// The pin's `rounds_at_a_sloping_fin_root_are_independent_of_its_short_edge`.
#[test]
fn rounds_at_a_sloping_fin_root_do_not_depend_on_its_short_edge() {
    for mirrored in [false, true] {
        let body = sloping_fin(mirrored);
        assert!((vol(&body) - 116.5).abs() < 1e-9);
        let sign = if mirrored { -1.0 } else { 1.0 };
        let roots = [
            Point3::new(0.5 * sign, 0.0, 5.0),
            Point3::new(sign, 0.0, 7.5),
        ]
        .map(|p| {
            body.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - p).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        });
        for reversed in [false, true] {
            for r in [1.0, 2.5] {
                let mut edges = roots.to_vec();
                if reversed {
                    edges.reverse();
                }
                let asks = [BlendAsk {
                    edges,
                    size: Size::Radius(Length::from_mm(r)),
                    section: Section::Circle,
                }];
                let doc = Document::default();
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let out = blend(&body, &asks, &mut cx)
                    .unwrap_or_else(|e| {
                        panic!("mirrored {mirrored} reversed {reversed} r {r}: {e:?}")
                    })
                    .done
                    .body;
                let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
                assert_eq!(report.class, Class::Solid, "{report:?}");
                let (got, want) = (vol(&out), sloping_fin_volume(r));
                assert!(
                    (got - want).abs() < 1e-8 * want,
                    "mirrored {mirrored} reversed {reversed} r {r}: {got} != {want}"
                );
            }
        }
    }
}
