// Written for solidcorex. Apache-2.0.
//! The continued-support trace (row `BL16r`) against closed forms. A step whose riser is
//! 0.2 high, its top edge chamfered 0.4: the riser's foot lies below the riser all along, so
//! [`trace`] refuses it [`TraceError::StartsOutside`]; [`trace_past`] marches that rail on
//! the riser's plane continued, at `x = 5, y = 0.8`, the top's rail at `x = 4.6, y = 1.2`
//! ending where the top ends, the chamfer an exact plane. A disc 0.2 thick, its rim rounded
//! 0.4: the wall's rail runs the whole circle on the wall's cylinder continued, at radius 5
//! and height `-0.2`, the cap's at radius 4.6, the round an exact torus; as a chord, a cone.
//! The low step again, its top only 0.2 wide before a tangent arc of radius 1 drops away
//! (row `BL63`): the top's foot lies on the arc, a smooth neighbour of the top, so that rail
//! runs on the arc while the riser's runs on the riser's plane continued.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{Chain, Chamfer, Run, Size, Trace, TraceEnd, TraceError, trace, trace_past};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::{ExactRound, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {p:?}");
    best.1.unwrap()
}

fn traced(body: &Brep, e: EdgeId, size: &Size, section: Section, past: &[FaceId]) -> Trace {
    let chain = Chain::new(body, &[e]).unwrap();
    let mut budget = Budget::new(1_000_000);
    let t = trace_past(
        body,
        &chain,
        size,
        section,
        mm(TOL),
        past,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(t.runs().len(), 1);
    t
}

/// The face [`trace`] refuses the edge's first foot on.
fn off_face(body: &Brep, e: EdgeId, size: &Size, section: Section) -> FaceId {
    let chain = Chain::new(body, &[e]).unwrap();
    let mut budget = Budget::new(1_000_000);
    match trace(
        body,
        &chain,
        size,
        section,
        mm(TOL),
        &mut budget,
        &Stop::new(),
    ) {
        Err(TraceError::StartsOutside { edge, face }) => {
            assert_eq!(edge, e);
            face
        }
        other => panic!("expected StartsOutside, got {other:?}"),
    }
}

/// Rail `j`'s point in space at `t`.
fn foot(run: &Run, j: usize, t: f64) -> Point3 {
    let s = &run.blend().supports()[j];
    let uv: Point2 = s.rail().point(t);
    s.surface().point(uv)
}

/// Samples each rail over its run against `truth(past, p)`, the distance from the true
/// locus of the rail on a continued support (`past`) or on its face, within the run's
/// certified bound.
fn check_rails(run: &Run, truth: impl Fn(bool, Point3) -> f64) {
    let bound = run.bound();
    assert!(bound.is_finite() && bound <= TOL, "bound {bound}");
    for j in 0..2 {
        let [lo, hi] = run.rails()[j];
        assert!(lo < hi);
        for i in 0..=40 {
            let t = lo + (hi - lo) * f64::from(i) / 40.0;
            let d = truth(run.past()[j], foot(run, j, t));
            assert!(d <= bound + 1e-9, "rail {j} at {t}: off by {d}");
        }
    }
}

/// A step 0.2 high at `x = 5` on a slab 1 thick, 6 long in `z`.
fn step() -> (Brep, EdgeId) {
    let profile = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 1.0],
        [5.0, 1.0],
        [5.0, 1.2],
        [0.0, 1.2],
    ];
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(6.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(5.0, 1.2, 3.0));
    (body, e)
}

#[test]
fn a_chamfer_past_a_low_riser_runs_on_the_riser_plane_continued() {
    let (body, e) = step();
    let size = Size::Chamfer(Chamfer::Equal(mm(0.4)));
    let riser = off_face(&body, e, &size, Section::Chord);
    let t = traced(&body, e, &size, Section::Chord, &[riser]);
    let run = &t.runs()[0];
    // exactly the riser's rail runs on, and it is the one off its face
    let j = run.past().iter().position(|p| *p).unwrap();
    assert_eq!(run.past(), [j == 0, j == 1]);
    assert_eq!(run.faces()[j], riser);
    check_rails(run, |past, p| {
        if past {
            (p.x - 5.0).abs().max((p.y - 0.8).abs())
        } else {
            (p.x - 4.6).abs().max((p.y - 1.2).abs())
        }
    });
    // the continued rail spans the whole edge and never meets a boundary; the top's rail
    // leaves its face at the slab's ends, z = 0 and z = 6
    for k in 0..2 {
        assert!(
            !matches!(run.ends()[j][k], TraceEnd::Boundary { .. }),
            "{:?}",
            run.ends()
        );
        assert!(matches!(run.ends()[1 - j][k], TraceEnd::Boundary { .. }));
        let z = foot(run, 1 - j, run.rails()[1 - j][k]).z;
        assert!((z - 6.0 * k as f64).abs() <= TOL + run.bound(), "z {z}");
    }
    let [lo, hi] = run.rails()[j];
    let (z0, z1) = (foot(run, j, lo).z, foot(run, j, hi).z);
    assert!(z0 < 0.0 && z1 > 6.0, "{z0} {z1}");
    assert!(
        matches!(run.exact(), Some(ExactRound::Plane(_))),
        "{:?}",
        run.exact()
    );
}

/// A disc of radius 5, 0.2 thick, its rim's run with the wall continued.
fn disc_rim(section: Section) -> Run {
    let (radius, h, r) = (5.0, 0.2, 0.4);
    let body = made::cylinder(&Frame::WORLD, mm(radius), mm(h), &Document::default())
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(-radius, 0.0, h));
    let size = Size::Radius(mm(r));
    let wall = off_face(&body, e, &size, section);
    let t = traced(&body, e, &size, section, &[wall]);
    let run = t.runs()[0].clone();
    check_rails(&run, |past, p| {
        let rho = fmath::hypot(p.x, p.y);
        if past {
            (rho - radius).abs().max((p.z - (h - r)).abs())
        } else {
            (rho - (radius - r)).abs().max((p.z - h).abs())
        }
    });
    // a closed chain: each rail runs the whole circle and joins itself
    for j in 0..2 {
        for k in 0..2 {
            assert!(
                matches!(run.ends()[j][k], TraceEnd::Join { .. }),
                "{:?}",
                run.ends()
            );
        }
    }
    run
}

#[test]
fn a_round_past_a_thin_disc_wall_runs_on_the_cylinder_continued() {
    let run = disc_rim(Section::Circle);
    assert!(
        matches!(run.exact(), Some(ExactRound::Torus(_))),
        "{:?}",
        run.exact()
    );
}

#[test]
fn a_chord_past_a_thin_disc_wall_is_an_exact_cone() {
    let run = disc_rim(Section::Chord);
    assert!(
        matches!(run.exact(), Some(ExactRound::Cone(_))),
        "{:?}",
        run.exact()
    );
}

#[test]
fn trace_past_with_no_face_is_trace() {
    // a round inside both faces: the same run either way
    let body = made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(5.0, 0.0, 10.0));
    let chain = Chain::new(&body, &[e]).unwrap();
    let size = Size::Radius(mm(1.0));
    let mut b0 = Budget::new(1_000_000);
    let mut b1 = Budget::new(1_000_000);
    let a = trace(
        &body,
        &chain,
        &size,
        Section::Circle,
        mm(TOL),
        &mut b0,
        &Stop::new(),
    )
    .unwrap();
    let b = trace_past(
        &body,
        &chain,
        &size,
        Section::Circle,
        mm(TOL),
        &[],
        &mut b1,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(a, b);
    assert_eq!(b0.remaining(), b1.remaining());
}

/// The low step of [`step`], its top `y = 1.2` only 0.2 wide (`x` in [4.8, 5]) before a
/// tangent arc about `(4.8, 0.2)` of radius 1 drops away to `y = 0.7`.
fn step_on_arc() -> (Brep, EdgeId) {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let (c, r) = (p(4.8, 0.2), 1.0);
    let arc_end = p(c.x - r * 0.75_f64.sqrt(), c.y + 0.5 * r);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 1.0)),
        Segment::line(p(10.0, 1.0), p(5.0, 1.0)),
        Segment::line(p(5.0, 1.0), p(5.0, 1.2)),
        Segment::line(p(5.0, 1.2), p(4.8, 1.2)),
        Segment::arc(c, p(4.8, 1.2), arc_end, Sense::Forward),
        Segment::line(arc_end, p(0.0, arc_end.y)),
        Segment::line(p(0.0, arc_end.y), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(6.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, Point3::new(5.0, 1.2, 3.0));
    (body, e)
}

#[test]
fn a_chamfer_past_a_low_riser_whose_top_rail_lies_on_a_tangent_arc_runs_on_the_arc() {
    let (body, e) = step_on_arc();
    let size = Size::Chamfer(Chamfer::Equal(mm(0.4)));
    let riser = off_face(&body, e, &size, Section::Chord);
    let t = traced(&body, e, &size, Section::Chord, &[riser]);
    let run = &t.runs()[0];
    let j = run.past().iter().position(|p| *p).unwrap();
    assert_eq!(run.past(), [j == 0, j == 1]);
    assert_eq!(run.faces()[j], riser);
    // the other rail is on the arc's face, not the edge's own top
    let own: Vec<FaceId> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
    assert!(!own.contains(&run.faces()[1 - j]), "{:?}", run.faces());
    // the chamfer is held from the edge (ruling D59, row PF5695): each foot 0.4 from the
    // edge along its section in the plane z = const. On the riser's plane continued that is
    // y = 1.2 - 0.4; over the top, 0.2 wide, and on along the arc for 0.2, an angle of 0.2
    // about the arc's axis (4.8, 0.2) from the top's end (4.8, 1.2). Read with the edge's
    // constant offsets (the straight-section shortcut's law carried onto the arc), the
    // feet were the ones of a centre 0.4 inside both faces: the riser's at
    // y = 0.2 + sqrt(0.32) = 0.766, 0.034 low: a setback of 0.434, past the 0.4 asked
    let cy = 0.8;
    let (ax, ay) = (4.8 - fmath::sin(0.2), 0.2 + fmath::cos(0.2));
    check_rails(run, |past, p| {
        if past {
            (p.x - 5.0).abs().max((p.y - cy).abs())
        } else {
            (p.x - ax).abs().max((p.y - ay).abs())
        }
    });
    // the arc's rail leaves its face at the slab's ends, z = 0 and z = 6
    for k in 0..2 {
        assert!(matches!(run.ends()[1 - j][k], TraceEnd::Boundary { .. }));
        let z = foot(run, 1 - j, run.rails()[1 - j][k]).z;
        assert!((z - 6.0 * k as f64).abs() <= TOL + run.bound(), "z {z}");
    }
}
