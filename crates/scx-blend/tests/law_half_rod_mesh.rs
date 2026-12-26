// Written for solidcorex. Apache-2.0.
//! The proved mesh under a smallest angle of a half rod whose top arc is rounded by a ball of
//! varying radius (row `PF8454`): the cylinder of radius 10 and height 10, its half `x > 0`,
//! the arc from `(0, -10, 10)` to `(0, 10, 10)` rounded by a law of three radii evenly apart.
//!
//! The round's net has knot lines its surface is not proved smooth across at these chords, and
//! the round's end on the plane `x = 0` crosses the last of them at a small angle. Shaping cuts
//! the end's samples closely there, some within the resolution of the line. Moved onto the line
//! beside the sample at the crossing itself they bent the face's boundary, every triangle on
//! them folded, and the face was refused after the most rounds.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_tess::{MESH_MIN_ANGLE, TessSpec, tessellate};
use scx_testkit::mesh as oracle;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// The half rod, its arc in one piece or in two that meet at `(10, 0)`.
fn half_rod(pieces: usize) -> Brep {
    let p = Point2::new;
    let (o, from, to) = (p(0.0, 0.0), p(0.0, -10.0), p(0.0, 10.0));
    let mut sides = if pieces == 2 {
        let mid = p(10.0, 0.0);
        vec![
            Segment::arc(o, from, mid, Sense::Forward),
            Segment::arc(o, mid, to, Sense::Forward),
        ]
    } else {
        vec![Segment::arc(o, from, to, Sense::Forward)]
    };
    sides.push(Segment::line(to, from));
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

/// `body` with its top arc rounded by a ball whose radius runs straight between `radii`, the
/// first at `(0, -10, 10)`, the second half way.
fn rounded(body: &Brep, radii: [f64; 3]) -> Brep {
    with_cx(|cx| rounded_in(body, radii, cx))
}

/// [`rounded`] in the context `cx`.
fn rounded_in(body: &Brep, radii: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.mid());
            (m.z - 10.0).abs() < 1e-9 && m.x > 1.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    let from = body
        .vertices()
        .find(|v| (v.point().y + 10.0).abs() < 1e-9 && (v.point().z - 10.0).abs() < 1e-9)
        .unwrap()
        .id();
    let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
    let round = LawRound::RollingBall;
    let law = EdgeLaw::bspline(Measure::Radius, round, 1, &knots, &radii.map(mm), from).unwrap();
    let ask = BlendAsk {
        edges,
        size: Size::law(law),
        section: Section::Circle,
    };
    blend_with(body, &[ask], &BlendOptions::default(), cx)
        .unwrap()
        .done
        .body
}

/// `body`'s proved mesh at `chord` under the smallest angle is closed and manifold, each face's
/// stated bound within the chord, and its volume within the chord of the body's own.
fn meshes(body: &Brep, chord: f64) {
    let exact = volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let spec = TessSpec::new(mm(chord), Resolution::DEFAULT)
        .unwrap()
        .with_min_angle(MESH_MIN_ANGLE)
        .unwrap();
    let m = tessellate(body, &spec, &mut Budget::new(1 << 32), &Stop::new())
        .unwrap_or_else(|e| panic!("chord {chord}: {e}"));
    for (face, bound) in &m.chord_bound {
        assert!(
            bound.mm() <= chord + 2.0 * Resolution::DEFAULT.zone().mm(),
            "chord {chord}: f{} states {}",
            face.raw(),
            bound.mm()
        );
    }
    let m = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::violations(&m, oracle::Limits::default());
    assert!(bad.is_empty(), "chord {chord}: {:?}", bad.first());
    let gap = oracle::volume_gap(&m, exact.value, oracle::chord_bound(chord, m.area()));
    assert!(gap.holds(), "chord {chord}: {gap:?}");
}

/// Samples within the resolution of the knot line, beside the one at the crossing, stay where
/// the edge has them.
#[test]
fn a_rounds_end_crosses_a_knot_line_at_a_small_angle() {
    let body = rounded(&half_rod(1), [2.0, 3.0, 4.0]);
    for chord in [0.02, 0.004899] {
        meshes(&body, chord);
    }
}

/// The same where the sample at the crossing is on the line to a rounding only.
#[test]
fn a_crossing_sampled_a_rounding_off_the_knot_line_is_one() {
    meshes(&rounded(&half_rod(1), [3.0, 4.0, 5.0]), 0.006);
    meshes(&rounded(&half_rod(2), [4.0, 3.0, 2.0]), 0.0045);
}

/// As SolidCraft makes it: the whole rod less a box over `x < 0`, both steps and the round under
/// [`Proofs::Sample`], and its snapshot's chord (2e-4 of the box's diagonal) among those asked.
#[test]
fn a_rod_cut_by_a_box_and_rounded_in_sample_meshes() {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let rod = cylinder(&Frame::WORLD, mm(10.0), mm(10.0), cx)
        .unwrap()
        .body;
    let p = Point2::new;
    let q = [p(-20.0, -20.0), p(0.0, -20.0), p(0.0, 20.0), p(-20.0, 20.0)];
    let sides = vec![
        Segment::line(q[0], q[1]),
        Segment::line(q[1], q[2]),
        Segment::line(q[2], q[3]),
        Segment::line(q[3], q[0]),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let over = Span::new(mm(-1.0), mm(11.0));
    let tool = extrude(&region, &Frame::WORLD, over, cx).unwrap().body;
    let half = boolean(&rod, &tool, BooleanOp::Subtract, cx).unwrap().body;
    let body = rounded_in(&half, [2.0, 3.0, 4.0], cx);
    for chord in [0.01, 0.004899, 0.002] {
        meshes(&body, chord);
    }
}
