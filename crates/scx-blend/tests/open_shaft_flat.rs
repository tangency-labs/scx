// Written for solidcorex. Apache-2.0.
//! The pin's `open_shaft_flat_end_refusals_name_the_interior_peak_that_fits` (SolidCraft #21938,
//! pin #2864): a shaft of radius 5 with a flat cut by the plane x = 3 + z tan 8 degrees. The
//! flat's side edge, where the plane meets the cylinder, runs up from the bottom cap and back
//! down to it. In the pin's body the cylinder's seam at x = 5 splits it in two at its top; the
//! pin's session runs a round of one piece on across the seam's vertex into the other
//! (`runs_on_across_seams`): a seam is the surface's parameterisation, not a feature.
//!
//! scx's Boolean takes that seam off the smooth side edge (row `PF5460`, docs/12
//! `seam-splits-a-smooth-cut-curve`): onto the ruling at 180 degrees, the bottom rim's arc
//! split there, so the side edge is one edge. The body is the pin's with its cylinder turned
//! 180 degrees before the cut. The rounds and fits below are the same wherever the shaft's
//! seam was made (0, 90 or 180 degrees): the fit's search past the End's side edge (the
//! bottom rim) follows it across the seam's vertex (row `PF5460`).
//!
//! The pin builds a round of 3, the named fit 3.9704 and the chamfer fit 0.9774, all valid,
//! with 6 faces, 11 edges and 7 vertices; the volumes below are the pin's (pin 303f928276).
//! The chamfer's are not (row `PF2971`, docs/12 `chamfer-wedge-at-link-middle`): the pin reads
//! its wedge at each piece's middle, where the faces' normals part by 27.7 degrees, which only
//! the seam's vertex at the peak puts there. With the cylinder's seam turned off the edge
//! (90 or 180 degrees about z, the same solid) the edge is one piece read at its middle, and
//! the pin (3c52d2d4a3) then names 0.209 at 90 and 0.278 or 0 at 180, and refuses the round
//! of 3.9 at both (fit 3.980). scx reads the edge at its middle, the peak, where the normals
//! part by 8 degrees, so its chamfer is the seam-free one: the fit is the round's times tan 4
//! degrees, 0.27764, wherever the seam was made.
//! scx builds them with 5 faces, 9 edges and 6 vertices (row `PF2703`, beyond the pin, docs/12
//! `seam-split-blend-face`): one blend face. The pin refuses larger sizes, naming its fit
//! (`TooLarge`). scx builds them up to a ball of the shaft's radius (row `PF7432`, docs/12
//! `shaft-flat-round-refused-past-its-end-s-fit`).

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
/// pieces (SD310): the round fit built in 51,768 units (47,374 as two faces) and the chamfer
/// fit in 35,170 (30,289), each within 500. On the side edge whole, the seam at 180 degrees
/// (row `PF5460`), the round fit builds in 56,500 to 57,000 units; the budget is that and
/// about 5%.
const FIT_BUDGET: u64 = 59_500;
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
    shaft_seam(0.0)
}

/// [`shaft`] with the cylinder's seam made `deg` degrees about z from +x (the same solid).
fn shaft_seam(deg: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(
        vec![Segment::circle(q(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let t = deg.to_radians();
    let seam = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
    )
    .unwrap();
    let c = made::extrude(&region, &seam, Span::new(mm(0.0), mm(30.0)), &doc)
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

/// The pin's pick: the flat's side edge through (5 cos 30, 2.5, (5 cos 30 - 3) / tan 8), the
/// curved edge from the bottom cap at (3, 4, 0). It is one edge, up over the peak and back to
/// (3, -4, 0), wherever the shaft's seam was made (row `PF5460`).
fn side_edge(b: &Brep) -> EdgeId {
    let e = edge_from(b, Point3::new(3.0, 4.0, 0.0));
    assert_eq!(
        edge_from(b, Point3::new(3.0, -4.0, 0.0)),
        e,
        "one side edge"
    );
    e
}

/// The curved edge of the flat's side ending on the bottom cap at `foot`.
fn edge_from(b: &Brep, foot: Point3) -> EdgeId {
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

/// `size` on the side edge of the shaft whose seam was made at `seam` degrees, within
/// [`FIT_BUDGET`], to the pin's volume, the blend one face.
fn built(size: &Size, pin: f64, seam: f64) {
    let body = shaft_seam(seam);
    let asked = ask(side_edge(&body), size.clone());
    let before = vol(&body);
    assert!(
        (before - 2_291.305_695_872).abs() <= 1e-8 * before,
        "{before}"
    );
    let out = within(Settings::new().with_budget(FIT_BUDGET), |cx| {
        blend(&body, &[asked], cx)
    })
    .unwrap_or_else(|err| panic!("{size:?} seam {seam}: {err:?}"))
    .done
    .body;
    sound(&out);
    let v = vol(&out);
    assert!(
        (v - pin).abs() <= 1e-8 * pin,
        "{size:?} seam {seam}: {v} (pin {pin})"
    );
    assert_eq!(counts(&out), [5, 9, 6], "{size:?} seam {seam}");
}

#[test]
fn a_round_of_the_flat_s_side_edge_is_one_face() {
    built(&Size::Radius(mm(3.0)), 2_281.199_318_723, 0.0);
}

/// At the pin's fit: the pin's volume.
#[test]
fn the_round_at_the_pin_s_fit_builds() {
    built(&Size::Radius(mm(ROUND_FIT)), ROUND_FIT_VOLUME, 0.0);
}

/// The pin's round fit and its volume.
const ROUND_FIT: f64 = 3.970_440_963_887_304;
const ROUND_FIT_VOLUME: f64 = 2_248.518_916_113;

/// The seam-free chamfer fit (module doc): the round's fit times tan 4 degrees, as measured
/// by the side edge's sampled search (`past_side::most_over`, the pin's), not a proved
/// maximum of the ball over the edge. The pin names
/// 0.9774 at the seam, read at the pieces' middles (row `PF2971`). Both distances roll the
/// same ball, the round's fit, the one at the peak's wedge and the other at the middles', so
/// this chamfer is the pin's body at its own fit: its volume is the pin's. (Within a budget
/// four times [`FIT_BUDGET`] the run on past the net's open end goes further and gives
/// 2079.478140, alike with the seam at the peak or turned off it.)
const CHAMFER_FIT: f64 = 0.277_640_278_613_715_1;
const CHAMFER_FIT_VOLUME: f64 = 2_079.133_556_136;

#[test]
fn the_seam_free_chamfer_fit_builds() {
    built(
        &Size::Chamfer(Chamfer::Equal(mm(CHAMFER_FIT))),
        CHAMFER_FIT_VOLUME,
        0.0,
    );
}

/// The shaft made with its seam at 90 degrees (where it splits the bottom rim, not the side
/// edge) and at 180 (the body the Boolean makes from the seam at 0): the round and chamfer
/// fits build to the same volumes (row `PF5460`: a seam's place does not change what a blend
/// builds; the pin refuses the round of 3.9 at both).
#[test]
fn the_fits_build_wherever_the_seam_was_made() {
    for seam in [90.0, 180.0] {
        built(&Size::Radius(mm(ROUND_FIT)), ROUND_FIT_VOLUME, seam);
        built(
            &Size::Chamfer(Chamfer::Equal(mm(CHAMFER_FIT))),
            CHAMFER_FIT_VOLUME,
            seam,
        );
    }
}

/// Past the round of 3.9704 the band's foot on the shaft lies above the bottom cap all the way
/// round: the cap's own rim is gone, and the band of the whole ellipse, cut by the cap's plane,
/// is one ring (row `PF7432`; the pin refuses these sizes). Volumes by an integral over the
/// ball's centre ellipse, no kernel: it gives the pin's own 2281.19932 and 2248.51892 at the
/// rounds of 3 and 3.9704, and 2079.13356 at the chamfer of 0.27764. The round of 4 goes on from
/// the one of 3.9704, 3.2 mm3 less. At 4.5 the ball in the ellipse's low end clears the cap's
/// plane, so the cap is gone too.
#[test]
fn sizes_past_the_end_face_s_rim_are_one_ring() {
    for seam in [0.0, 40.0, 90.0, 180.0] {
        let body = shaft_seam(seam);
        let e = side_edge(&body);
        for (size, truth, faces) in [
            (Size::Radius(mm(4.0)), 2_245.356_02, 5),
            (Size::Radius(mm(4.5)), 1_944.385_4, 4),
            (Size::Chamfer(Chamfer::Equal(mm(0.3))), 1_822.227_16, 4),
        ] {
            let out = with_cx(|cx| blend(&body, &[ask(e, size.clone())], cx))
                .unwrap_or_else(|err| panic!("{size:?} seam {seam}: {err:?}"))
                .done
                .body;
            sound(&out);
            let v = vol(&out);
            assert!(
                (v - truth).abs() <= 2e-4,
                "{size:?} seam {seam}: {v} (integral {truth})"
            );
            assert_eq!(counts(&out)[0], faces, "{size:?} seam {seam}");
        }
    }
}

/// The chamfer of 2, an equal chamfer, rolls one ball whose radius, its offsets at the wedge
/// it is measured at, is wider than the shaft (row `PF1682`), and the round of 5.05 is wider
/// than it too. The balls' centres run about the axis at 5 less the radius, so every ball under 5
/// has a body (row `PF7432`), and the size named is the largest near it that builds: a ball of
/// over 4.9, for the chamfer the distance that rolls it at the run's wedge, the peak's (row
/// `PF2971`: its normals part by 8 degrees, so the distance is the radius times tan 4 degrees).
/// The pin names 3.9704, the largest that ends on the bottom cap's own rim (its
/// `max_ball_over_side_edge`), and 0.9774 for the chamfer.
#[test]
fn balls_wider_than_the_shaft_name_a_size_near_its_radius() {
    let body = shaft();
    let e = side_edge(&body);
    let turn = fmath::tan(4_f64.to_radians());
    for (size, per) in [
        (Size::Chamfer(Chamfer::Equal(mm(2.0))), turn),
        (Size::Radius(mm(5.05)), 1.0),
    ] {
        match with_cx(|cx| blend(&body, &[ask(e, size.clone())], cx)) {
            Err(InsertError::TooLarge { fits, .. }) => {
                let ball = fits / per;
                assert!(
                    ball > 4.9 && ball < 5.0,
                    "{size:?}: {fits}, a ball of {ball}"
                );
            }
            Err(e) => panic!("{size:?}: {e:?}"),
            Ok(_) => panic!("{size:?}: built"),
        }
    }
}

/// The shaft of [`shaft_seam`] from z = -80 to 30, cut by the same plane all the way across: its
/// slanted end is bounded by one whole ellipse, whose one vertex is the seam's.
fn long_shaft_seam(deg: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(
        vec![Segment::circle(q(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let t = deg.to_radians();
    let seam = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
    )
    .unwrap();
    let c = made::extrude(&region, &seam, Span::new(mm(-80.0), mm(110.0)), &doc)
        .unwrap()
        .body;
    let a = 8_f64.to_radians();
    let (s, k) = (fmath::sin(a), fmath::cos(a));
    let at = |rx: f64, rz: f64| q(3.0 + rx * k + rz * s, -rx * s + rz * k);
    let c4 = [
        at(0.0, -120.0),
        at(40.0, -120.0),
        at(40.0, 80.0),
        at(0.0, 80.0),
    ];
    let cut = (0..4)
        .map(|i| Segment::line(c4[i], c4[(i + 1) % 4]))
        .collect();
    let region = Region::new(cut, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 40.0, 0.0),
        -Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cutter = made::extrude(&region, &frame, Span::new(mm(0.0), mm(80.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&c, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// A round of the whole slanted rim is one ring of one volume wherever the shaft's seam stands (row
/// `PF7615`: refused with the seam's vertex off the ellipse's long axis).
///
/// Volumes with no kernel. The rounded end is every ball that fits in the shaft under the plane, so
/// the shaft drawn in by `r`, grown again by a ball: Steiner's `V + S r + M r^2 + 4/3 pi r^3` of the
/// drawn in shaft (radius `5 - r`, cut `r` under the plane), `M` its mean curvature's integral, `pi`
/// times its length and half the turn of the normals along each rim. The one part with no closed form,
/// the turn along the ellipse, `acos(cos 8 cos u)`, is summed at 20000 points.
#[test]
fn a_whole_slanted_rim_is_one_ring_at_every_seam() {
    for seam in [0.0, 1.0, 40.0, 90.0, 180.0, 270.0] {
        let body = long_shaft_seam(seam);
        let rim: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, .. }
                    if !matches!(curve, Curve::Line(_) | Curve::Circle(_)))
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(rim.len(), 1, "seam {seam}");
        for (r, truth) in [(2.0, 9_888.731_215_785), (4.0, 8_654.134_939_873)] {
            let asked = BlendAsk {
                edges: rim.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let out = with_cx(|cx| blend(&body, &[asked], cx))
                .unwrap_or_else(|e| panic!("seam {seam} round {r}: {e:?}"))
                .done
                .body;
            sound(&out);
            assert_eq!(counts(&out)[0], 4, "seam {seam} round {r}");
            let v = vol(&out);
            assert!(
                (v - truth).abs() <= 1e-6,
                "seam {seam} round {r}: {v}, not {truth}"
            );
        }
    }
}
