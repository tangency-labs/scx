// Written for solidcorex. Apache-2.0.
//! PF7886, the pin's #36782 (tangency-labs/solidcraft#31189): a join of two bodies with a corner
//! in common, where a side of one leaves the corner at a shallow angle to a side of the other.
//!
//! The wedge stands on the plate's top with its corner 3.5e-6 to 8e-6 beside the plate's, one side
//! along the plate's edge that leaves it and the next at 5.6 to 25 degrees to that edge. The
//! second side crosses the edge up to 3.9e-5 from the corner. That crossing is the corner: read as
//! a second place it cut the plate's edge and the wedge's second side, and not the wedge's first,
//! which lies along the plate's edge. Volumes are areas times heights, in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods,
    clippy::cast_possible_truncation
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

fn prism(outline: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let sides = (0..outline.len())
        .map(|i| Segment::line(at(outline[i]), at(outline[(i + 1) % outline.len()])))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

fn area(p: &[[f64; 2]]) -> f64 {
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - b[0] * a[1];
    let twice: f64 = (0..p.len())
        .map(|i| cross(p[i], p[(i + 1) % p.len()]))
        .sum();
    twice.abs() / 2.0
}

fn joined(what: &str, a: &Brep, b: &Brep, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

/// `b` is one solid, clean under the full check, of volume `want` to `rel` of it.
fn right(what: &str, b: &Brep, want: f64, rel: f64) {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    let got = volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop).unwrap();
    assert!(
        got.error <= rel * want && (got.value - want).abs() <= rel * want,
        "{what}: {got:?}, want {want}"
    );
}

/// The pin's wedges, in both orders and both proofs modes, and their NURBS twins. The plate's
/// eight faces and the wedge's but for its foot: twelve, the two sides along the shared edge
/// apart by up to 8e-6 and each kept on its own plane.
#[test]
fn a_wedge_whose_side_leaves_a_shared_corner_at_a_shallow_angle_joins_its_plate() {
    for (turn, gap) in [
        (9.0_f64, 3.5e-6),
        (15.0, 8e-6),
        (5.625, 3.8e-6),
        (15.0, 3.5e-6),
        (25.0, 8e-6),
    ] {
        let (sin, cos) = turn.to_radians().sin_cos();
        let foot = [-4.0 * cos, -4.0 * sin];
        let plate = [
            foot,
            [0.0, 0.0],
            [3.5, 3.5],
            [3.5, 14.0],
            [-12.0, 14.0],
            [-12.0, foot[1]],
        ];
        let wedge = [[foot[0], foot[1] - gap], [0.0, -gap], [foot[0], -gap]];
        let want = area(&plate) * 5.0 + area(&wedge) * 7.0;
        let (a, b) = (prism(&plate, -5.0, 0.0), prism(&wedge, 0.0, 7.0));
        let twins = [&a, &b].map(|x| scx_bodyq::nurbs_twin(x, &[]).unwrap().body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (kind, p, q) in [
                ("plate, wedge", &a, &b),
                ("wedge, plate", &b, &a),
                ("twins", &twins[0], &twins[1]),
            ] {
                let what = format!("{turn} degrees, {gap} apart, {kind}, {proofs:?}");
                let got = joined(&what, p, q, proofs);
                right(&what, &got, want, 1e-9);
                assert_eq!(got.faces().count(), 12, "{what}");
            }
        }
    }
}

/// The pin's valve key: a cross of four arms with faceted fillets, an arm's upper half raised on
/// each in turn. The plate's corners are rounded to `f32`, so each raised arm stands a few
/// millionths off the plate's sides.
#[test]
fn a_raised_half_arm_joins_each_arm_of_a_faceted_plate() {
    let round = |v: f64| f64::from(v as f32);
    let turns = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let c = [113.0, 17.3];
    for facets in [3_i32, 5, 6, 8] {
        let start = (14.0_f64 * 14.0 - 49.0).sqrt();
        let quarter = core::f64::consts::FRAC_PI_2;
        let mut side: Vec<[f64; 2]> = (0..=facets)
            .map(|i| {
                let (sin, cos) = (quarter * (2.0 + f64::from(i) / f64::from(facets))).sin_cos();
                [start + 3.0 + 3.0 * cos, 7.0 + 3.0 * sin]
            })
            .collect();
        side.extend([[23.0, 4.0], [24.5, 7.0]]);
        let arm: Vec<[f64; 2]> = side
            .iter()
            .map(|p| [p[0], -p[1]])
            .chain(side.iter().rev().copied())
            .collect();
        let plate: Vec<[f64; 2]> = turns
            .iter()
            .flat_map(|[co, si]| {
                arm.iter().map(move |p| {
                    [
                        round(c[0] + p[0] * co - p[1] * si),
                        round(c[1] + p[0] * si + p[1] * co),
                    ]
                })
            })
            .collect();
        let upper = &plate[side.len()..arm.len()];
        let cut = round(c[1] + 2.5);
        let mut raised = vec![[upper[0][0], cut]];
        raised.extend_from_slice(upper);
        raised.push([upper[upper.len() - 1][0], cut]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let mut body = prism(&plate, -8.0, 0.0);
            for (k, [co, si]) in (1_i32..).zip(turns) {
                let arm: Vec<[f64; 2]> = raised
                    .iter()
                    .map(|p| {
                        let d = [p[0] - c[0], p[1] - c[1]];
                        [c[0] + d[0] * co - d[1] * si, c[1] + d[0] * si + d[1] * co]
                    })
                    .collect();
                let what = format!("{facets} facets, arm {k}, {proofs:?}");
                body = joined(&what, &body, &prism(&arm, 0.0, 12.0), proofs);
                // a side taken on the plate's moves up to 1e-5 over an outline of 60 by 12
                let want = area(&plate) * 8.0 + f64::from(k) * area(&raised) * 12.0;
                right(&what, &body, want, 1e-6);
            }
        }
    }
}

/// Without a side along the shared edge the crossing is one: the wedge's other side runs into
/// the plate, so past the crossing its side lies over the plate and before it hangs out by up
/// to 3.5e-6.
#[test]
fn a_side_that_crosses_beside_a_shared_corner_alone_still_joins() {
    let gap = 3.5e-6;
    let (sin, cos) = 9.0_f64.to_radians().sin_cos();
    let foot = [-4.0 * cos, -4.0 * sin];
    let plate = [
        foot,
        [0.0, 0.0],
        [3.5, 3.5],
        [3.5, 14.0],
        [-12.0, 14.0],
        [-12.0, foot[1]],
    ];
    let wedge = [[-3.0, -gap], [0.0, -gap], [-3.0, 3.0]];
    let want = area(&plate) * 5.0 + area(&wedge) * 7.0;
    let (a, b) = (prism(&plate, -5.0, 0.0), prism(&wedge, 0.0, 7.0));
    for (what, p, q) in [("plate, wedge", &a, &b), ("wedge, plate", &b, &a)] {
        right(what, &joined(what, p, q, Proofs::Prove), want, 1e-6);
    }
}

/// A block beside a slab whose top stands half the resolution higher and, over the half disc on
/// the slab's next side, leans up from the diameter by 0.01. On the block's top the line between
/// the slab's two tops would go 50 resolutions into the square, so each top keeps its plane. The
/// disc's two vertices, with the arc in one piece, both stand on the block's top.
#[test]
fn a_top_beside_a_leaning_half_disc_keeps_its_plane() {
    let (doc, high, lean) = (Document::default(), 5e-6, 0.01);
    let at = Point2::new;
    let (centre, start, crown, end) = (at(0.5, 0.0), at(1.0, 0.0), at(0.5, 0.5), at(0.0, 0.0));
    let solid = |sides: Vec<Segment>, on: &Frame, z: [f64; 2]| {
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
        extrude(&region, on, span, &doc).unwrap().body
    };
    let across = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let bent = [
        at(-1.5, -1.0),
        at(2.0, -1.0),
        at(2.0, high + 2.0 * lean),
        at(0.0, high),
        at(-1.5, high),
    ];
    let bent = (0..5)
        .map(|i| Segment::line(bent[i], bent[(i + 1) % 5]))
        .collect();
    let bent = solid(bent, &across, [-1.0, 2.0]);
    let block = prism(
        &[[1.0, -1.0], [2.0, -1.0], [2.0, 0.0], [1.0, 0.0]],
        -1.0,
        0.0,
    );
    // the square, the half disc of radius 1/2, the lean over it (2 r^3 / 3), the block
    let disc = core::f64::consts::PI / 8.0;
    let want = (1.0 + disc) * (1.0 + high) + lean / 12.0 + 1.0;
    for parted in [false, true] {
        let mut sides = vec![
            Segment::line(end, at(0.0, -1.0)),
            Segment::line(at(0.0, -1.0), at(1.0, -1.0)),
            Segment::line(at(1.0, -1.0), start),
        ];
        if parted {
            sides.push(Segment::arc(centre, start, crown, Sense::Forward));
            sides.push(Segment::arc(centre, crown, end, Sense::Forward));
        } else {
            sides.push(Segment::arc(centre, start, end, Sense::Forward));
        }
        let post = solid(sides, &Frame::WORLD, [-2.0, 2.0]);
        let slab = {
            let settings = Settings::new();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            boolean(&post, &bent, BooleanOp::Intersect, &mut cx)
                .unwrap()
                .body
        };
        let twins = [&slab, &block].map(|x| scx_bodyq::nurbs_twin(x, &[]).unwrap().body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (kind, p, q) in [
                ("slab, block", &slab, &block),
                ("block, slab", &block, &slab),
                ("twins", &twins[0], &twins[1]),
            ] {
                let what = format!("{kind}, parted {parted}, {proofs:?}");
                right(&what, &joined(&what, p, q, proofs), want, 1e-9);
            }
        }
    }
}

/// A block whose top `z = 0` ends at a square corner in two walls, `z = x / 2` and `z = y / 2`,
/// with its foot at `z = -1`, and a box at the far wall `x = 10` with its top `gap` higher.
fn leaning_corner(gap: f64) -> [Brep; 2] {
    let doc = Document::default();
    // the profile (across, z), run out past the block along the other direction
    let half = |across: Vec3, along: Vec3| {
        let up = along.cross(across).z;
        let at = |x: f64, z: f64| Point2::new(x, z * up);
        let corners = [at(-2.0, -1.0), at(10.0, -1.0), at(10.0, 0.0), at(0.0, 0.0)];
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, along, across).unwrap();
        let span = Span::new(Length::from_mm(-20.0), Length::from_mm(20.0));
        extrude(&region, &frame, span, &doc).unwrap().body
    };
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let block = boolean(&half(x, y), &half(y, x), BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    let outline = [[10.0, 2.0], [14.0, 2.0], [14.0, 8.0], [10.0, 8.0]];
    [block, prism(&outline, -1.0, gap)]
}

/// PF7546, t2's 1283S: two walls of slope 0.5 each let their edge go no farther than
/// `sqrt(5) gap`, and the line they meet in lets the corner go `3 gap`. At 4e-6 that is 1.2e-5, so
/// the block's top does not go onto the box's net; at 3e-6 it is 9e-6, and it does. The box's own
/// corners are square, and its top goes onto the block's net at both.
///
/// The block's six faces and the box's, less the one between them, with the wall `x = 10` left in
/// two pieces: twelve, and the tops and the feet are one each, ten.
#[test]
fn a_corner_that_two_leaning_walls_move_past_the_zone_stays_on_its_own_net() {
    for (gap, turned) in [(0.0, 10), (3e-6, 10), (4e-6, 11)] {
        let [a, b] = leaning_corner(gap).map(|x| scx_bodyq::nurbs_twin(&x, &[]).unwrap().body);
        // the integral of (10 - 2 z)^2 over the block's height, and the box
        let want = 728.0 / 6.0 + 24.0 * (1.0 + gap);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (kind, p, q, faces) in [("block, box", &a, &b, 10), ("box, block", &b, &a, turned)]
            {
                let what = format!("{gap} apart, {kind}, {proofs:?}");
                let got = joined(&what, p, q, proofs);
                // the tops, 124 square, moved by no more than the gap
                right(&what, &got, want, 5e-6);
                assert_eq!(got.faces().count(), faces, "{what}");
            }
        }
    }
}
