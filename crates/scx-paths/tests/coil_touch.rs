// Written for solidcorex. Apache-2.0.
//! Coils that touch a round wall (row PF7888, the pin's #37001): a wire coiled about a rod's
//! axis, touching the rod from inside or from outside along one helix. The rod's volume and the
//! wire's are closed forms: a section square to the axis keeps its area as it rises, so the wire
//! holds that area times its rise; one in a plane through the axis its area times its middle's way
//! round (Pappus). Asked under Prove and Sample, and the result under the full check.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment, Sense, nurbs_segments};
use scx_surface::Surface;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::from_array(o), z, x).unwrap()
}

fn rod(z: f64, r: f64, h: f64) -> Brep {
    let mm = Length::from_mm;
    under(Proofs::Prove, |cx| {
        scx_make::cylinder(&frame([0.0, 0.0, z], Vec3::Z, Vec3::X), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

fn circle(middle: [f64; 2], wire: f64) -> Vec<Segment> {
    vec![Segment::circle(
        Point2::new(middle[0], middle[1]),
        wire,
        Sense::Forward,
    )]
}

/// The coil of `section` in `plane` about the z axis.
fn coil(plane: &Frame, section: Vec<Segment>, pitch: f64, turns: f64) -> Brep {
    let helix = Helix {
        pitch,
        turns,
        law: &[],
    };
    under(Proofs::Prove, |cx| {
        let profile = Region::new(section, Vec::new(), cx.doc.resolution()).unwrap();
        sweep_helix(&profile, plane, Point3::ORIGIN, Vec3::Z, &helix, cx)
            .unwrap()
            .body
    })
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-9).unwrap();
    volume(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The proofs the full check leaves open, each by its two faces and its cause, in order.
fn opened(made: &Brep, open: &[Undecided]) -> Vec<String> {
    let name = |f| match made.face(f).unwrap().surface() {
        Surface::Procedural(_) => "coil".to_owned(),
        Surface::Cylinder(_) => "rod".to_owned(),
        Surface::Plane(p) => format!("plane at {:.3}", p.frame().origin().z),
        s => format!("{s:?}"),
    };
    let mut open: Vec<String> = open
        .iter()
        .map(|u| match u {
            Undecided::FacesCross { a, b, why, .. } => {
                format!("{}, {}: crossing {why:?}", name(*a), name(*b))
            }
            Undecided::SsiRefused { a, b, cause } => {
                format!("{}, {}: {}", name(*a), name(*b), cause.name())
            }
            u => format!("{u:?}"),
        })
        .collect();
    open.sort();
    open
}

/// What a case should come to.
struct Want<'a> {
    volume: f64,
    within: f64,
    /// So many faces, or one more where a helix parts a wall.
    faces: usize,
    /// The proofs the full check leaves open ([`opened`]), of the body made under Prove and
    /// under Sample.
    open: [&'a [&'a str]; 2],
}

/// `a how b` in both modes against `want`, the full check with no finding.
fn case(name: &str, (a, b, how): (&Brep, &Brep, BooleanOp), want: &Want<'_>) {
    for (proofs, open) in [Proofs::Prove, Proofs::Sample].into_iter().zip(want.open) {
        let made = under(proofs, |cx| boolean(a, b, how, cx).map(|d| d.body))
            .unwrap_or_else(|e| panic!("{name} {how:?} {proofs:?}: {e:?}"));
        let found = made.faces().count();
        if want.faces == 0 {
            assert_eq!(found, 0, "{name} {how:?} {proofs:?}");
            continue;
        }
        let v = vol(&made);
        assert!(
            (v - want.volume).abs() <= want.within,
            "{name} {how:?} {proofs:?}: {v}, want {}",
            want.volume
        );
        assert!(
            (want.faces..=want.faces + 1).contains(&found),
            "{name} {how:?} {proofs:?}: {found} faces"
        );
        let report = under(Proofs::Prove, |cx| {
            scx_check::check(&made, cx, Scope::Full).unwrap()
        });
        assert!(
            report.list.is_empty(),
            "{name} {how:?} {proofs:?}: {report:?}"
        );
        let found = opened(&made, &report.undecided);
        assert_eq!(found, open, "{name} {how:?} {proofs:?}");
    }
}

/// The pin's `a_coil_that_touches_a_rod_joins_and_meets_it_by_closed_form`.
fn touches(turns: f64, across: bool) {
    let (pitch, height) = (4.0, 6.0);
    let post = rod(-1.0, 11.0, height);
    let whole = PI * 121.0 * height;
    let plane = if across {
        frame([0.0; 3], Vec3::Z, Vec3::X)
    } else {
        frame([0.0; 3], Vec3::X, Vec3::Y)
    };
    for middle in [10.0, 12.0] {
        let (at, wire) = if across {
            ([0.0, middle], PI * pitch * turns)
        } else {
            ([middle, 0.0], PI * TAU * middle * turns)
        };
        let turned = coil(&plane, circle(at, 1.0), pitch, turns);
        let wants = if middle < 11.0 {
            [(whole, 3), (whole - wire, 6), (wire, 3)]
        } else {
            [(whole + wire, 6), (whole, 3), (0.0, 0)]
        };
        let hows = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect];
        for (how, (want, faces)) in hows.into_iter().zip(wants) {
            let name = format!("{turns} turns about {middle}, across {across}");
            // The body made under Sample leaves the wall undecided beside the three faces that end
            // on the helix's edge or its caps' rims: no closed form took the pair, and the general
            // intersector reads no screw wall.
            let top = if across { pitch * turns } else { 0.0 };
            let cap = |z: f64| format!("coil, plane at {z:.3}: ssi_procedural");
            let sampled = [cap(0.0), cap(top), "rod, coil: ssi_procedural".to_owned()];
            let sampled = sampled.each_ref().map(String::as_str);
            // Nothing is left of a section through the axis that touches from inside.
            let left = faces == 6 && (across || middle > 11.0);
            let want = Want {
                volume: want,
                within: 1e-9 * whole,
                faces,
                open: [&[], if left { &sampled } else { &[] }],
            };
            case(&name, (&post, &turned, how), &want);
        }
    }
}

#[test]
fn a_short_coil_touches_a_rod() {
    touches(0.2, true);
    touches(0.2, false);
}

/// Most of a turn, so its helix runs over the rod's seam.
#[test]
fn a_coil_touches_a_rod_over_its_seam() {
    touches(0.9, true);
    touches(0.9, false);
}

/// The pin's `whole_turns_of_a_coil_that_touches_a_rod_from_inside_are_cut_out_of_it`. The helix
/// starts and ends inside the rod's wall, so it parts nothing: the rod's three faces and the coil's.
#[test]
fn whole_turns_of_a_coil_are_cut_out_of_the_rod_they_touch() {
    for (radius, height, middle, wire, pitch, turns, open) in [
        (
            7.255,
            5.033_135_220_057_119,
            5.581_910_736_216_77,
            1.673_089_263_783_229_5,
            3.804_976_417_991_938_3,
            1.0,
            [
                &[][..],
                &[
                    "coil, plane at 1.000: ssi_procedural",
                    "coil, plane at 4.805: ssi_procedural",
                    "rod, coil: ssi_procedural",
                ],
            ],
        ),
        (
            6.248,
            11.020_968_660_121_204,
            5.295_787_490_238_009,
            0.952_212_509_761_991_3,
            3.558_271_820_298_610_3,
            2.0,
            [&[][..], &["rod, coil: ssi_procedural"]],
        ),
    ] {
        let plane = frame([0.0, 0.0, 1.0], Vec3::Z, Vec3::X);
        let turned = coil(&plane, circle([0.0, middle], wire), pitch, turns);
        let want = PI * (radius * radius * height - wire * wire * pitch * turns);
        case(
            &format!("{turns} whole turns"),
            (&rod(0.0, radius, height), &turned, BooleanOp::Subtract),
            &Want {
                volume: want,
                within: 1e-7 * want,
                faces: 6,
                open,
            },
        );
    }
}

/// The pin's `a_coil_of_a_spline_section_lying_along_a_rod_is_joined_and_cut` (#37418): a section
/// with a straight side of length 1 along the rod's wall shares a strip with it, no single helix.
/// The section holds `A = 2.28` and its moment about that side is `M = 2.25 1481 / 2100`; the coil
/// holds `2 pi turns (11 A + side M)`.
#[test]
fn a_coil_with_a_straight_side_along_a_rod_shares_a_strip_with_it() {
    let (area, moment) = (2.28, 2.25 * 1481.0 / 2100.0);
    let whole = PI * 121.0 * 8.0;
    let post = rod(-1.5, 11.0, 8.0);
    let knots = [
        0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0,
    ];
    let out = [0.0, 0.0, 0.0, 0.0, 0.0, 1.5, 1.5, 1.5, 0.0, 0.0];
    let up = [
        0.0,
        1.0 / 3.0,
        2.0 / 3.0,
        1.0,
        1.6,
        1.6,
        0.5,
        -0.6,
        -0.6,
        0.0,
    ];
    // The plane through the axis: its x out along the world's x, its y along the world's z.
    let plane = frame([0.0; 3], -Vec3::Y, Vec3::X);
    for turns in [0.2, 0.9] {
        for side in [-1.0, 1.0] {
            let points = out
                .iter()
                .zip(up)
                .map(|(x, z)| [11.0 + side * x, z])
                .collect();
            let knots = KnotVector::new(3, knots.to_vec()).unwrap();
            let section = NurbsCurve::new(knots, points, None).unwrap();
            let turned = coil(&plane, nurbs_segments(&section).unwrap(), 4.0, turns);
            let held = TAU * turns * (11.0 * area + side * moment);
            let wants = if side < 0.0 {
                vec![
                    (BooleanOp::Subtract, whole - held),
                    (BooleanOp::Intersect, held),
                ]
            } else {
                vec![(BooleanOp::Union, whole + held)]
            };
            for (how, want) in wants {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let made = under(proofs, |cx| boolean(&post, &turned, how, cx))
                        .unwrap_or_else(|e| panic!("{turns} {side} {how:?} {proofs:?}: {e:?}"));
                    let v = vol(&made.body);
                    assert!(
                        (v - want).abs() < 1e-6 * want,
                        "{turns} {side} {how:?} {proofs:?}: {v}, want {want}"
                    );
                }
            }
        }
    }
}
