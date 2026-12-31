// Written for solidcorex. Apache-2.0.
//! Row PF12665 (issue #3376): the foot of a loft from a circle to a hexagon, standing on a plate,
//! rounded. The six walls meet smoothly at the circle and at a growing angle above it, so two
//! neighbouring rounds leave the crease between their walls a little apart: farther than their
//! reach from a radius of 0.85, nearer than the corner tolerance up to 1. They end there at one
//! vertex, whichever of the two edges was picked first.
//!
//! The volumes of the whole foot are the ones issue #3376 gives, worked by solidcore; a body
//! grown by 1.3, its radius with it, holds 1.3 cubed times as much.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::loft::{Loft, LoftRules, Section as Profile, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

const HEXAGON: [[f64; 2]; 6] = [
    [11.0, -6.5],
    [11.0, 6.5],
    [0.0, 13.5],
    [-11.0, 6.5],
    [-11.0, -6.5],
    [0.0, -13.5],
];

/// The whole foot's radii and the volumes of issue #3376.
const WHOLE: [(f64, f64); 6] = [
    (0.8, 39789.9689),
    (0.85, 39791.4659),
    (0.9, 39793.0575),
    (0.95, 39794.7443),
    (1.0, 39796.5267),
    (1.05, 39798.4050),
];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The plate with the loft on it, grown by `scale`; the hexagon mirrored, and turned by `turn`.
struct Foot {
    body: Brep,
    /// The foot's six edges round the circle, the first from the hexagon's first corner.
    edges: Vec<EdgeId>,
}

fn foot(scale: f64, mirrored: bool, turn: f64) -> Foot {
    let (c, s) = (fmath::cos(turn), fmath::sin(turn));
    let mut corners = HEXAGON.map(|[x, y]| {
        let y = if mirrored { -y } else { y };
        Point2::new(scale * (c * x - s * y), scale * (s * x + c * y))
    });
    if mirrored {
        corners.reverse();
    }
    let level = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let sides = (0..6).map(|i| Segment::line(corners[i], corners[(i + 1) % 6]));
    let round = Segment::circle(Point2::new(0.0, 0.0), 9.0 * scale, Sense::Forward);
    let sections = [
        Profile::new(level(0.0), vec![round]),
        Profile::new(level(18.0 * scale), sides.collect()),
    ];
    let body = with(Proofs::Sample, |cx| {
        let loft = loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
        let low = Point3::new(-35.0 * scale, -30.0 * scale, -8.0 * scale);
        let size = [70.0, 60.0, 8.0].map(|x| Length::from_mm(x * scale));
        let frame = Frame::new(low, Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&frame, size, cx).unwrap().body;
        boolean(&plate, &loft, BooleanOp::Union, cx).unwrap().body
    });
    let first = fmath::atan2(corners[0].y, corners[0].x);
    let mut at: Vec<(f64, EdgeId)> = body
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let p = curve.point(interval.mid());
            let on = p.z.abs() < 1e-6 && (fmath::hypot(p.x, p.y) - 9.0 * scale).abs() < 1e-3;
            on.then(|| ((fmath::atan2(p.y, p.x) - first).rem_euclid(TAU), e.id()))
        })
        .collect();
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(at.len(), 6);
    Foot {
        body,
        edges: at.into_iter().map(|(_, e)| e).collect(),
    }
}

/// The volume of `foot` with the edges `picks` rounded by `radius`, in that order; the full check,
/// under `Sample`, finds nothing on it.
fn rounded(foot: &Foot, picks: &[usize], radius: f64, proofs: Proofs) -> f64 {
    let ask = BlendAsk {
        edges: picks.iter().map(|&i| foot.edges[i]).collect(),
        size: Size::Radius(Length::from_mm(radius)),
        section: Section::Circle,
    };
    let made = with(proofs, |cx| blend(&foot.body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{picks:?} at {radius}: {e:?}"))
        .done
        .body;
    let found = with(Proofs::Sample, |cx| {
        scx_check::check(&made, cx, Scope::Full)
    })
    .unwrap();
    assert!(found.is_clean(), "{picks:?} at {radius}: {found:?}");
    volume(
        &made,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

const ALL: [usize; 6] = [0, 1, 2, 3, 4, 5];

#[test]
fn the_whole_foot_of_a_loft_is_rounded_at_every_radius() {
    let foot = foot(1.0, false, 0.0);
    for (radius, want) in WHOLE {
        let got = rounded(&foot, &ALL, radius, Proofs::Sample);
        assert!((got - want).abs() < 5e-4, "{radius}: {got} is not {want}");
    }
}

/// The gaps grow with the body, the tolerances do not: the band is at other radii.
#[test]
fn the_whole_foot_of_a_larger_loft_is_rounded_at_every_radius() {
    let foot = foot(1.3, false, 0.0);
    for (radius, want) in WHOLE {
        let got = rounded(&foot, &ALL, 1.3 * radius, Proofs::Sample);
        let want = fmath::powi(1.3, 3) * want;
        assert!((got - want).abs() < 1e-3, "{radius}: {got} is not {want}");
    }
}

#[test]
fn two_edges_of_a_lofts_foot_are_rounded_alike_in_either_order() {
    let foot = foot(1.0, false, 0.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for i in 0..6 {
            let j = (i + 1) % 6;
            let [ij, ji] = [[i, j], [j, i]].map(|p| rounded(&foot, &p, 0.95, proofs));
            assert!((ij - ji).abs() < 1e-6, "{i} and {j}: {ij} and {ji}");
        }
    }
}

#[test]
fn a_lofts_foot_is_rounded_alike_mirrored_and_turned() {
    for (mirrored, turn) in [(true, 0.0), (false, 0.6131), (true, 0.6131)] {
        let foot = foot(1.0, mirrored, turn);
        for (radius, want) in [WHOLE[1], WHOLE[4]] {
            let got = rounded(&foot, &ALL, radius, Proofs::Sample);
            let what = format!("mirrored {mirrored}, turned {turn}, {radius}");
            assert!((got - want).abs() < 5e-4, "{what}: {got} is not {want}");
        }
    }
}
