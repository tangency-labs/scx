// Written for solidcorex. Apache-2.0.
//! An unequal chamfer round the top rim of a spline extrusion with a notch cut through its seam
//! (the pin's case `19691-chamfer-notch-beside-a-spline-s-seam-0-4-by-0-2`, PR #23818): a 1 mm
//! extrusion of a closed periodic cubic through eight points (one B-spline wall, its seam at
//! `(500, 0)`), a notch of radius 0.24 about `(499.9744372, 0.2387329)` cut down 0.5 from the
//! top, its circle crossing the outline 0.0001 clear of the seam. The top rim is then the
//! spline's long edge, the arc of the notch, and the 0.0001 piece of the spline between the
//! notch's ends; chamfered 0.4 across the top and 0.2 down the wall, the three mitre at the
//! notch's two corners.
//!
//! The expected volume is the case file's own quadrature, not scx's: Green's theorem over the
//! outline's eight cubic spans, the notch's area inside the circle, Pappus' sweep of the
//! chamfer's triangle (legs 0.4 and 0.2) along the spline edge and the notch's arc, and the
//! mitres integrated over each strip's normal coordinates. V = 160478.0419587, within 0.002.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The control points of the pin's periodic cubic (degree 3, its interior knots triple: eight
/// Bezier spans, `P[3 k ..= 3 k + 3]`), counter-clockwise from `(500, 0)` and closed there.
const OUTLINE: [[f64; 2]; 25] = [
    [500.0, 0.0],
    [497.577_172_865_501_9, 24.408_742_026_855_32],
    [435.703_052_275_154_85, 56.330_873_412_643_07],
    [379.0, 75.7],
    [228.324_318_426_641_24, 127.169_122_612_107_2],
    [114.162_159_213_320_6, 90.0],
    [0.0, 90.0],
    [-114.162_159_213_320_6, 90.0],
    [-228.324_318_426_641_24, 127.169_122_612_107_2],
    [-379.0, 75.7],
    [-435.703_052_275_154_85, 56.330_873_412_643_07],
    [-497.577_172_865_501_9, 24.408_742_026_855_32],
    [-500.0, 0.0],
    [-503.109_608_867_559_64, -31.327_716_109_804_1],
    [-408.286_460_453_658_04, -50.278_797_605_327_1],
    [-329.0, -65.7],
    [-185.318_130_641_677_27, -93.646_097_923_173_17],
    [-92.659_065_320_838_64, -110.0],
    [0.0, -110.0],
    [92.659_065_320_838_64, -110.0],
    [185.318_130_641_677_27, -93.646_097_923_173_17],
    [329.0, -65.7],
    [408.286_460_453_658_04, -50.278_797_605_327_1],
    [503.109_608_867_559_64, -31.327_716_109_804_1],
    [500.0, 0.0],
];

/// The 1 mm extrusion of the outline as one wall (the eight spans are one run of one spline),
/// less the notch; `mirrored`, the same body mirrored in `x` (the outline read back so it stays
/// counter-clockwise, the notch's circle and its seam mirrored).
fn notched(mirrored: bool) -> Brep {
    let doc = Document::default();
    let sx = if mirrored { -1.0 } else { 1.0 };
    let mut outline = OUTLINE.map(|[x, y]| [sx * x, y]);
    if mirrored {
        outline.reverse();
    }
    let spans = outline.windows(4).step_by(3).map(|c| Segment::Cubic {
        start: pt(c[0][0], c[0][1]),
        c1: pt(c[1][0], c[1][1]),
        c2: pt(c[2][0], c[2][1]),
        end: pt(c[3][0], c[3][1]),
    });
    let region = Region::new(spans.collect(), vec![], doc.resolution()).unwrap();
    let wall = extrude_joined(
        &region,
        &[vec![true; 8]],
        &Frame::WORLD,
        Span::new(mm(0.0), mm(1.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(wall.faces.walls[0].len(), 8);
    // The notch's circle starts at angle 0.6131 from +x, as the pin's arc does.
    let (centre, r) = (
        pt(sx * 499.974_437_182_250_14, 0.238_732_922_790_607_6),
        0.24,
    );
    let seam = pt(
        centre.x + sx * r * fmath::cos(0.6131),
        centre.y + r * fmath::sin(0.6131),
    );
    let circle = Region::new(
        vec![Segment::circle_seamed_at(centre, r, seam, Sense::Forward).unwrap()],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let notch = extrude(
        &circle,
        &Frame::WORLD,
        Span::new(mm(0.5), mm(1.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&wall.body, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The top face (the plane at `z = 1`) and the edges of its loop.
fn top_rim(b: &Brep) -> (FaceId, Vec<EdgeId>) {
    let top = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| {
                    let e = u.edge();
                    (e.start().point().z - 1.0).abs() < 1e-9
                        && (e.end().point().z - 1.0).abs() < 1e-9
                })
        })
        .expect("the top face");
    let mut edges: Vec<EdgeId> = top.uses().map(|u| u.edge().id()).collect();
    edges.sort();
    edges.dedup();
    (top.id(), edges)
}

/// The pin's case: the notched body is a solid, its rim is three edges, and the chamfer of
/// 0.4 along the top and 0.2 down the wall comes out at the case's quadrature volume.
#[test]
fn an_unequal_chamfer_of_a_spline_extrusion_s_notched_top_loop_builds_to_the_case_volume() {
    let body = notched(false);
    assert_eq!(
        with_cx(|cx| scx_check::check(&body, cx, Scope::Import).unwrap().class),
        Class::Solid
    );
    let got = chamfered(&body);
    // The case file: V = 160478.0419587 within 0.002 (the outline less the notch,
    // 160562.1986601, less the chamfers' 84.1567014).
    let want = 160_478.041_958_7;
    assert!(
        (got - want).abs() <= 0.002,
        "{got} against the case's {want}"
    );
}

/// Row PF5703 (the coordinator's 12-19 ruling: a held chamfer's station is seeded on its faces'
/// side of the edge): the case mirrored in `x` takes the same chamfer, to the case's volume and
/// to the unmirrored body's. Its march runs the other way round the rim, so its steps and their
/// seeds differ; seeded by the rails' first-order prediction, a long step on the bending spline
/// put a foot past the edge, where the held distances' Newton settles at the mirror root across
/// it (a foot out across the edge), which the wedge's law refuses.
#[test]
fn the_case_mirrored_takes_the_mirrored_chamfer() {
    let [got, mirrored] = [false, true].map(|m| chamfered(&notched(m)));
    let want = 160_478.041_958_7;
    assert!(
        (mirrored - want).abs() <= 0.002,
        "{mirrored} against the case's {want}"
    );
    assert!(
        (mirrored - got).abs() <= 1e-6 * want,
        "{mirrored} mirrored against {got}"
    );
}

/// The body's volume after the case's chamfer (0.4 across the top, 0.2 down the wall) of its
/// top rim, checked to the contract.
fn chamfered(body: &Brep) -> f64 {
    let (top, rim) = top_rim(body);
    assert_eq!(
        rim.len(),
        3,
        "the spline's long edge, its 0.0001 piece, the notch's arc"
    );
    let asks = [BlendAsk {
        edges: rim,
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(0.4),
            second: mm(0.2),
            along: top,
        }),
        section: Section::Chord,
    }];
    let done = with_cx(|cx| blend(body, &asks, cx)).expect("the chamfer builds");
    let out = &done.done.body;
    with_cx(|cx| scx_check::contract(out, cx, Contacts::Refused)).expect("contract");
    vol(out)
}
