// Written for solidcorex. Apache-2.0.
//! A rail that grazes its face's boundary (ruling 12-09 on grazing touches, as amended): a
//! foot within the tolerance of a boundary edge is held on the face, undecided. A rail that
//! returns onto the face without being certified past the tolerance touched the edge and
//! runs on; one that is certified past it left, and its exit is bracketed back at the true
//! crossing, not at the held foot.
//!
//! The body is a slab `z` in `[0, 4]` over the profile `x` in `[0, 10]`, `y` in `[0, W]`,
//! with a half-disc notch of radius 2 about `(7, W)` cut into its far side, so the notch's
//! lowest point is `(7, W - 2)`. The round of radius 1 on the top edge along `y = 0` has its
//! cap rail on the line `y = 1, z = 4`. With `W = 3 - d` the rail passes `d` inside the notch
//! (off the face) over `x = 7 +- sqrt(4 d - d^2)`: a touch where `d` is within the trace's
//! tolerance, a crossing where it is well past it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{Chain, Run, Size, TraceEnd, trace};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The trace's tolerance.
const TOL: f64 = 1e-4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The notched slab, its far side at `y = 3 - d`.
fn notched(d: f64) -> Brep {
    let w = 3.0 - d;
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, w)),
        Segment::line(p(10.0, w), p(9.0, w)),
        Segment::arc(p(7.0, w), p(9.0, w), p(5.0, w), Sense::Reversed),
        Segment::line(p(5.0, w), p(0.0, w)),
        Segment::line(p(0.0, w), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// The top edge along `y = 0`.
fn top_edge(body: &Brep) -> EdgeId {
    body.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.mid());
            (m - Point3::new(5.0, 0.0, 4.0)).length() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .expect("the top edge")
}

fn run(d: f64) -> Run {
    let body = notched(d);
    let chain = Chain::new(&body, &[top_edge(&body)]).unwrap();
    let t = trace(
        &body,
        &chain,
        &Size::Radius(mm(1.0)),
        Section::Circle,
        mm(TOL),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(t.runs().len(), 1);
    t.runs()[0].clone()
}

/// The cap rail (its foot at `y = 1`) and where it ends toward `+x`: the point at the
/// bracket's outside end.
fn cap_end(run: &Run) -> Point3 {
    let point = |j: usize, t: f64| {
        let s = &run.blend().supports()[j];
        s.surface().point(s.rail().point(t))
    };
    let j = (0..2)
        .find(|&j| (point(j, run.rails()[j][0]).y - 1.0).abs() < 1e-6)
        .expect("the cap rail");
    let TraceEnd::Boundary { bracket } = run.ends()[j][1] else {
        panic!("the cap rail's +x end: {:?}", run.ends()[j][1]);
    };
    point(j, bracket[1])
}

/// The notch dips `d = TOL / 100` past the rail: within the tolerance, the rail's feet over
/// the dip are held on the face and it runs on to the slab's end at `x = 10`, not cut at the
/// notch.
#[test]
fn a_dip_within_the_tolerance_is_a_touch() {
    let p = cap_end(&run(0.01 * TOL));
    assert!((p.x - 10.0).abs() <= TOL, "{p:?}");
    assert!((p.y - 1.0).abs() <= TOL, "{p:?}");
}

/// Dips of `TOL / 10` to `TOL / 2`, deep enough that the exit search's cells over the dip are
/// proved off the face, are touches too (row PF2434): a cell proved off the face is an exit
/// only where its feet are past the tolerance, so the rail runs on to `x = 10`.
#[test]
fn a_dip_whose_cells_are_off_the_face_but_within_the_tolerance_is_a_touch() {
    for d in [0.1 * TOL, 0.2 * TOL, 0.5 * TOL] {
        let p = cap_end(&run(d));
        assert!((p.x - 10.0).abs() <= TOL, "d = {d}: {p:?}");
        assert!((p.y - 1.0).abs() <= TOL, "d = {d}: {p:?}");
    }
}

/// The notch dips `d = 0.05` past the rail, far past the tolerance: the rail leaves at the
/// notch's first crossing, `x = 7 - sqrt(4 d - d^2)`, within the tolerance.
#[test]
fn a_dip_past_the_tolerance_leaves_at_the_first_crossing() {
    let d: f64 = 0.05;
    let p = cap_end(&run(d));
    let x = 7.0 - (4.0 * d - d * d).sqrt();
    assert!((p.x - x).abs() <= TOL, "{p:?} against x = {x}");
    assert!((p.y - 1.0).abs() <= TOL, "{p:?}");
}
