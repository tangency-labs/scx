// Written for solidcorex. Apache-2.0.
//! The pin's `open_shaft_flat_end_refusals_name_the_interior_peak_that_fits` (SolidCraft #21938,
//! pin #2864): a shaft of radius 5 with a flat cut by the plane x = 3 + z tan 8 degrees. The
//! flat's side edge, where the plane meets the cylinder, runs up from the bottom cap and back
//! down to it; the cylinder's seam at x = 5 splits it in two at its top. One piece is asked,
//! and the round (or chamfer) runs on across the seam's vertex into the other piece, as the
//! pin's session runs it on (`runs_on_across_seams`): a seam is the surface's
//! parameterisation, not a feature, so no round ends at one.
//!
//! The pin builds a round of 3, the named fit 3.9704 and the chamfer fit 0.9774, all valid,
//! with 6 faces, 11 edges and 7 vertices; the volumes below are the pin's (pin 303f928276).
//! scx builds them with 5 faces, 9 edges and 6 vertices (row `PF2703`, beyond the pin, docs/12
//! `seam-split-blend-face`): the pin splits the blend at the seam's vertex into two faces,
//! where its surface runs on smoothly across it, and scx makes it one.
//! scx runs the asked edge on across the seam before it plans, as the pin does (PF1515), so
//! the round of 3 and both fits build from the one piece as from both. Larger sizes are
//! refused by both. The pin names its fit (`TooLarge`) there;
//! scx names the same fit for the chamfer of 2 and the round of 5.05 (rows `PF1682`,
//! `PF1691`); the round of 4 and the chamfer of 1 it refuses by another name (coord
//! test-gaps line).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    within(Settings::new(), f)
}

fn within<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The work a built size may spend (rows `SD46`, `SD310`): past the flat's bottom end the run
/// on past the net's open end creeps toward a limit point of the rails' system, where the
/// step's box test shrinks the step without end. The leg stops at the first span whose feet
/// each move less than the tolerance there, as it does where a rail has left its face (row
/// `PF1087`), or sooner, once the step there taken for every span the cap still allows falls
/// short of the leg's limit (SD46 slice 2); with the first stop alone the fits spent about
/// 48,000 and 60,000 units, and marched to the 65,536-span cap at both ends about 550,000. The
/// blend traced on as one face across the seam's vertex (row PF2703) costs more than its two
/// pieces (SD310): the round fit builds in 51,768 units (47,374 as two faces) and the chamfer
/// fit in 35,170 (30,289), each within 500; the budget is the round's cost and about 5%.
const FIT_BUDGET: u64 = 54_500;
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn sound(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
}
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's shaft: a cylinder of radius 5, 30 long up z, its seam at x = 5, less the box
/// [3, 20] x [-20, 40] x [-20, 80] turned 8 degrees about the y axis through (3, 0, 0).
fn shaft() -> Brep {
    let doc = Document::default();
    let region = Region::new(
        vec![Segment::circle(q(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let c = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(30.0)), &doc)
        .unwrap()
        .body;
    // the box's (x, z) section, turned about (3, 0)
    let a = 8_f64.to_radians();
    let (s, k) = (fmath::sin(a), fmath::cos(a));
    let at = |rx: f64, rz: f64| q(3.0 + rx * k + rz * s, -rx * s + rz * k);
    let c4 = [
        at(0.0, -20.0),
        at(17.0, -20.0),
        at(17.0, 80.0),
        at(0.0, 80.0),
    ];
    let cut = (0..4)
        .map(|i| Segment::line(c4[i], c4[(i + 1) % 4]))
        .collect();
    let region = Region::new(cut, vec![], doc.resolution()).unwrap();
    // local (x, z), extruded from y = 40 down to y = -20
    let frame = Frame::new(
        Point3::new(0.0, 40.0, 0.0),
        -Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cutter = made::extrude(&region, &frame, Span::new(mm(0.0), mm(60.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&c, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The pin's pick: the piece of the flat's side edge through (5 cos 30, 2.5, (5 cos 30 - 3) /
/// tan 8), from the bottom cap at (3, 4, 0) up to the seam's vertex: the curved edge ending
/// there.
fn side_piece(b: &Brep) -> EdgeId {
    piece_from(b, Point3::new(3.0, 4.0, 0.0))
}

/// The piece of the flat's side edge from the bottom cap at `foot` up to the seam's vertex.
fn piece_from(b: &Brep, foot: Point3) -> EdgeId {
    let picked: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                !matches!(curve, Curve::Line(_) | Curve::Circle(_))
                    && [interval.min(), interval.max()]
                        .iter()
                        .any(|&t| (curve.point(t) - foot).length() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = picked[..] else {
        panic!("{picked:?}")
    };
    e
}

fn ask(e: EdgeId, size: Size) -> BlendAsk {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    BlendAsk {
        edges: vec![e],
        size,
        section,
    }
}

/// The asked size runs on across the seam's vertex, to the pin's volume, as one face.
fn runs_on(size: &Size, pin: f64) {
    built(size, pin, false);
}

/// `size` on the side piece, or on `both` pieces asked together, within [`FIT_BUDGET`], to
/// the pin's volume, the blend one face across the seam's vertex.
fn built(size: &Size, pin: f64, both: bool) {
    let body = shaft();
    let mut asked = ask(side_piece(&body), size.clone());
    if both {
        asked
            .edges
            .push(piece_from(&body, Point3::new(3.0, -4.0, 0.0)));
    }
    let before = vol(&body);
    assert!(
        (before - 2_291.305_695_872).abs() <= 1e-8 * before,
        "{before}"
    );
    let out = within(Settings::new().with_budget(FIT_BUDGET), |cx| {
        blend(&body, &[asked], cx)
    })
    .unwrap_or_else(|err| panic!("{size:?}: {err:?}"))
    .done
    .body;
    sound(&out);
    let v = vol(&out);
    assert!((v - pin).abs() <= 1e-8 * pin, "{size:?}: {v} (pin {pin})");
    assert_eq!(counts(&out), [5, 9, 6], "{size:?}");
}

#[test]
fn a_round_of_the_flat_s_side_edge_runs_on_across_the_seam() {
    runs_on(&Size::Radius(mm(3.0)), 2_281.199_318_723);
}

/// At the pin's fits, asked on the side piece alone: run on across the seam before the plan
/// (PF1515), the pin's volumes.
#[test]
fn the_round_at_the_pin_s_fit_runs_on_across_the_seam() {
    runs_on(&Size::Radius(mm(3.970_440_963_887_304)), 2_248.518_916_113);
}

#[test]
fn the_chamfer_at_the_pin_s_fit_runs_on_across_the_seam() {
    runs_on(
        &Size::Chamfer(Chamfer::Equal(mm(0.977_416_890_966_976_5))),
        2_079.133_556_136,
    );
}

/// At the pin's fits, asked on both pieces: the pin's volumes.
#[test]
fn the_round_at_the_pin_s_fit_on_both_pieces() {
    built(
        &Size::Radius(mm(3.970_440_963_887_304)),
        2_248.518_916_113,
        true,
    );
}

#[test]
fn the_chamfer_at_the_pin_s_fit_on_both_pieces() {
    built(
        &Size::Chamfer(Chamfer::Equal(mm(0.977_416_890_966_976_5))),
        2_079.133_556_136,
        true,
    );
}

/// Rounds of 4 and 5.05 and chamfers of 1 and 2 are refused, as the pin refuses them.
#[test]
fn sizes_past_the_interior_peak_are_refused() {
    let body = shaft();
    let e = side_piece(&body);
    for size in [
        Size::Radius(mm(4.0)),
        Size::Radius(mm(5.05)),
        Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Size::Chamfer(Chamfer::Equal(mm(2.0))),
    ] {
        let got = with_cx(|cx| blend(&body, &[ask(e, size.clone())], cx));
        assert!(got.is_err(), "{size:?} built");
    }
}

/// The chamfer of 2, an equal chamfer, rolls one ball whose radius, its offsets at the wedge
/// it is measured at, is wider than the shaft (row `PF1682`), and the round of 5.05 is wider
/// than it too. The pin judges each ball not enclosed by the cylinder
/// (`refuse_irregular_balls`), then names its second cause where smaller: the End at the
/// bottom cap, whose rail runs past the flat's bottom edge, both of whose ends lie back on the
/// cylinder (`max_ball_over_side_edge`, row `PF1691`). So does scx: the pin's fits, the round's
/// radius `8 cos 8 / (1 + cos 8)` less the fit margin and the chamfer's distance that rolls a
/// ball of that radius.
#[test]
fn balls_wider_than_the_shaft_name_the_end_s_fit_past_its_side_edge() {
    let body = shaft();
    let e = side_piece(&body);
    for (size, pin) in [
        (
            Size::Chamfer(Chamfer::Equal(mm(2.0))),
            0.977_416_890_967_431_2,
        ),
        (Size::Radius(mm(5.05)), 3.970_440_963_886_279_7),
    ] {
        match with_cx(|cx| blend(&body, &[ask(e, size.clone())], cx)) {
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!((fits - pin).abs() <= 1e-9, "{size:?}: {fits} (pin {pin})");
            }
            Err(e) => panic!("{size:?}: {e:?}"),
            Ok(_) => panic!("{size:?}: built"),
        }
    }
}
