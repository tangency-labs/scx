// Written for solidcorex. Apache-2.0.
//! Issue 1088: a curved edge that starts at a corner on an edge of the other body, runs along that
//! edge and crosses it before it leaves, where another edge leaves the corner along the same edge.
//!
//! A fin stands on a plate, one side of its foot on the plate's edge. The next side is an arc that
//! leaves the corner between the two at 1e-3 to the edge, over the plate's rim by up to 5e-6, and
//! comes back over the edge 0.02 from the corner. A fitted line that touches the edge at its end
//! starts the same way. The arc has not left the edge there: read as a place of its own, the crossing
//! cut the plate's edge and the arc, and not the fin's side along the edge. Where the fin's side runs
//! the other way from the corner, the same crossing is a real one. Volumes are in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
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
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

/// The angle at which the arc leaves the edge.
const LEAN: f64 = 1e-3;

fn prism(outline: Vec<Segment>, z: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let [z0, z1] = z.map(Length::from_mm);
    extrude(&region, &Frame::WORLD, Span::new(z0, z1), &doc)
        .unwrap()
        .body
}

/// The union of `a` and `b` is one solid, clean under the full check, of volume `want`: in either
/// order, as they are and as NURBS, in both proofs modes. `faces` counts its faces as they are, then
/// as NURBS.
fn joins(what: &str, [a, b]: [&Brep; 2], want: f64, faces: [usize; 2]) {
    let doc = Document::default();
    let twins = [a, b].map(|x| scx_bodyq::nurbs_twin(x, &[]).unwrap().body);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (kind, p, q, faces) in [
            ("plate, fin", a, b, faces[0]),
            ("fin, plate", b, a, faces[0]),
            ("twins", &twins[0], &twins[1], faces[1]),
        ] {
            let what = format!("{what}, {kind}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(p, q, BooleanOp::Union, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Solid,
                "{what}: {report:?}"
            );
            assert_eq!(got.faces().count(), faces, "{what}");
            let accuracy = RelAccuracy::new(1e-11).unwrap();
            let mut budget = Budget::unlimited();
            let v = volume(&got, accuracy, &mut Scratch::new(), &mut budget, &stop).unwrap();
            // the arc's strip over the rim is 5e-6 by 0.02
            assert!(
                (v.value - want).abs() <= 1e-9 * want + v.error,
                "{what}: {v:?}, want {want}"
            );
        }
    }
}

/// The plate is a block, its edge the line `y = 0`. The fin's corner stands in the middle of it.
#[test]
fn an_arc_that_crosses_a_straight_edge_beside_its_corner_on_it_joins() {
    let at = Point2::new;
    let block = [at(-5.0, -5.0), at(5.0, -5.0), at(5.0, 0.0), at(-5.0, 0.0)];
    let block = (0..4)
        .map(|i| Segment::line(block[i], block[(i + 1) % 4]))
        .collect();
    let block = prism(block, [-1.0, 0.0]);
    let (radius, end) = (10.0_f64, 3.0);
    let (sin, cos) = LEAN.sin_cos();
    let centre = at(radius * sin, -radius * cos);
    let half = (radius * radius - (end - centre.x) * (end - centre.x)).sqrt();
    let (corner, far, low) = (at(0.0, 0.0), at(end, 0.0), at(end, centre.y + half));
    let fin = prism(
        vec![
            Segment::line(corner, far),
            Segment::line(far, low),
            Segment::arc(centre, low, corner, Sense::Forward),
        ],
        [0.0, 1.0],
    );
    // the triangle of the three corners, and between its long side and the arc the arc's sector less
    // the triangle about the centre
    let turn = LEAN + ((end - centre.x) / radius).asin();
    let segment = radius * radius * (turn - turn.sin()) / 2.0;
    let area = -end * low.y / 2.0 - segment;
    joins("block", [&block, &fin], 50.0 + area, [9; 2]);
}

/// The plate is a disc, its edge the rim, its seam before, at, beside and past the corner and the
/// crossing. The corner is at the angle 0, the crossing at 2e-3.
#[test]
fn an_arc_that_crosses_a_rim_beside_its_corner_on_it_joins_wherever_the_seam_is() {
    let at = Point2::new;
    let (rim, radius, sweep) = (10.0_f64, 5.0, 0.6_f64);
    let (sin, cos) = LEAN.sin_cos();
    let centre = at(rim - radius * cos, radius * sin);
    let corner = at(rim, 0.0);
    let near = at(
        centre.x + radius * sweep.cos(),
        centre.y + radius * sweep.sin(),
    );
    let beta = near.y.atan2(near.x);
    let far = at(rim * beta.cos(), rim * beta.sin());
    let fin = prism(
        vec![
            Segment::arc(at(0.0, 0.0), corner, far, Sense::Forward),
            Segment::line(far, near),
            Segment::arc(centre, near, corner, Sense::Reversed),
        ],
        [0.0, 1.0],
    );
    let across = centre.x * near.y - centre.y * (near.x - rim);
    let area = (rim * rim * beta - across - radius * radius * (sweep + LEAN)) / 2.0;
    let want = core::f64::consts::PI * rim * rim + area;
    for seam in [-0.5_f64, 0.0, 5e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 0.1, 3.0] {
        let x = Vec3::new(seam.cos(), seam.sin(), 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, x).unwrap();
        let (r, h) = (Length::from_mm(rim), Length::from_mm(1.0));
        let disc = cylinder(&frame, r, h, &Document::default()).unwrap().body;
        // the two walls on the rim's cylinder are one face, and as NURBS two
        joins(&format!("seam at {seam}"), [&disc, &fin], want, [6, 7]);
    }
}

/// The fin's side along the edge runs the other way from the corner. The arc goes 1e-5 over the edge
/// and crosses it 0.02 from the corner, once and for good, with no side beside it: the crossing stays.
#[test]
fn an_arc_that_crosses_an_edge_with_nothing_beside_it_is_cut_there() {
    let at = Point2::new;
    let (over, chord, end) = (1e-5_f64, 0.02_f64, 1.02);
    let radius = (chord * chord / 4.0 + over * over) / (2.0 * over);
    let centre = at(chord / 2.0, over - radius);
    let low = centre.y + (radius * radius - (end - centre.x) * (end - centre.x)).sqrt();
    let outline = [
        at(0.0, 0.0),
        at(-3.0, 0.0),
        at(-3.0, -4.5),
        at(end, -4.5),
        at(end, low),
    ];
    let mut sides: Vec<_> = (0..4)
        .map(|i| Segment::line(outline[i], outline[i + 1]))
        .collect();
    sides.push(Segment::arc(centre, outline[4], outline[0], Sense::Forward));
    let block = [at(-5.0, -5.0), at(5.0, -5.0), at(5.0, 0.0), at(-5.0, 0.0)];
    let block = (0..4)
        .map(|i| Segment::line(block[i], block[(i + 1) % 4]))
        .collect();
    let (block, fin) = (prism(block, [-1.0, 0.0]), prism(sides, [0.0, 1.0]));
    let across: f64 = (0..5)
        .map(|i| {
            let (p, q) = (outline[i], outline[(i + 1) % 5]);
            p.x * q.y - q.x * p.y
        })
        .sum();
    // the arc lies outside the outline's last side by its sector less the triangle about the centre
    let turn = 2.0 * (end.hypot(low) / 2.0 / radius).asin();
    let area = across / 2.0 + radius * radius * (turn - turn.sin()) / 2.0;
    joins("the other way", [&block, &fin], 50.0 + area, [11, 12]);
}

/// A plate with `n` fins of the first test on its edge, 10 apart, held together by a bar behind them.
fn comb(n: u32) -> [Brep; 2] {
    let line =
        |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
    let (sin, cos) = LEAN.sin_cos();
    let (cx, cy) = (10.0 * sin, -10.0 * cos);
    let low = cy + (100.0 - (3.0 - cx) * (3.0 - cx)).sqrt();
    let start = [-1.0, -3.0];
    let mut last = [-1.0, -2.0];
    let mut outline = vec![line(start, last)];
    for i in 0..n {
        let x = 10.0 * f64::from(i);
        let (foot, next) = ([x + 3.0, low], [x + 4.0, -2.0]);
        outline.extend([
            line(last, [x + 3.0, -2.0]),
            line([x + 3.0, -2.0], foot),
            Segment::arc(
                Point2::new(x + cx, cy),
                Point2::new(foot[0], foot[1]),
                Point2::new(x, 0.0),
                Sense::Forward,
            ),
            line([x, 0.0], [x + 4.0, 0.0]),
            line([x + 4.0, 0.0], next),
        ]);
        last = next;
    }
    let end = 10.0 * f64::from(n);
    outline.extend([
        line(last, [end, -2.0]),
        line([end, -2.0], [end, -3.0]),
        line([end, -3.0], start),
    ]);
    let plate = [
        [-5.0, -5.0],
        [end + 5.0, -5.0],
        [end + 5.0, 0.0],
        [-5.0, 0.0],
    ];
    let plate = (0..4).map(|i| line(plate[i], plate[(i + 1) % 4])).collect();
    [prism(plate, [-1.0, 0.0]), prism(outline, [0.0, 1.0])]
}

/// Four times the fins are about four times the work, all of it within the caller's budget: the very
/// grant is enough, one unit less is not.
#[test]
fn many_arcs_beside_their_corners_are_paid_for_and_grow_evenly() {
    let doc = Document::default();
    let joined = |[a, b]: &[Brep; 2], grant: u64, stop: &Stop| {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        boolean(a, b, BooleanOp::Union, &mut cx).map(|done| done.report.work)
    };
    let work = [8, 32].map(|n| {
        let bodies = comb(n);
        let work = joined(&bodies, u64::MAX, &Stop::new()).unwrap();
        assert_eq!(joined(&bodies, work, &Stop::new()), Ok(work), "{n}");
        let short = joined(&bodies, work - 1, &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{n}: {short:?}"
        );
        work
    });
    assert!(work[1] < 5 * work[0], "{work:?}");
}
