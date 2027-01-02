// Written for solidcorex. Apache-2.0.
//! The plan against geometry (row `BL8a`'s truth): which asked edges form one chain and in
//! what order, the event at each vertex, and where a round leaves its face before its
//! corner, all read off closed-form bodies (blocks, prisms, a cylinder, a tangent line and
//! arc), never off the pin's output.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    Bend, BlendAsk, CornerKind, EndKind, JoinKind, Overflow, Plan, PlanError, Size, TraceEnd,
    TraceError, plan,
};
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    made::block(&frame(lo), size, &Document::default())
        .unwrap()
        .body
}

fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extrude(segs, h)
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)`, closed by two
/// lines, `h` high: its cap edges along the line and the arc meet tangentially at `(10, 0)`.
fn line_and_arc(h: f64) -> Brep {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    extrude(segs, h)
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

/// The vertex at `p`.
fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - p).length() < 1e-6)
        .unwrap_or_else(|| panic!("no vertex at {p:?}"))
        .id()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn plan_of(body: &Brep, asks: &[BlendAsk]) -> Result<Plan, PlanError> {
    let mut budget = Budget::new(10_000_000);
    plan(body, asks, mm(TOL), &mut budget, &Stop::new())
}

fn kind_at(plan: &Plan, v: VertexId) -> CornerKind {
    plan.corner(v)
        .unwrap_or_else(|| panic!("no corner at {v:?}"))
        .kind()
}

fn edges_of(plan: &Plan, chain: usize) -> Vec<EdgeId> {
    plan.chains()[chain]
        .chain()
        .links()
        .iter()
        .map(scx_blend::Link::lead)
        .collect()
}

#[test]
fn a_block_edge_is_one_chain_ending_on_its_end_faces() {
    let body = cuboid([0.0; 3], [10.0; 3]);
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let plan = plan_of(&body, &[ask(vec![e], 1.0)]).unwrap();
    assert_eq!(plan.chains().len(), 1);
    let c = &plan.chains()[0];
    assert_eq!(edges_of(&plan, 0), vec![e]);
    assert_eq!(c.bend(), Bend::Convex);
    assert!(!c.chain().is_closed());
    // both rails leave onto the end faces at both ends: four leaves, none an overflow
    assert_eq!(c.leaves().len(), 1);
    assert_eq!(c.leaves()[0].len(), 4);
    assert!(plan.overflows().is_empty());
    assert_eq!(plan.corners().len(), 2);
    for v in [p(0.0, 0.0, 10.0), p(10.0, 0.0, 10.0)] {
        let corner = plan.corner(vertex_at(&body, v)).unwrap();
        assert_eq!(corner.kind(), CornerKind::End(EndKind::OnEndFace));
        assert_eq!(corner.blended(), &[e]);
        assert_eq!(corner.others().len(), 2);
    }
}

#[test]
fn the_top_edges_of_a_block_are_four_chains_turning_at_four_corners() {
    let body = cuboid([0.0; 3], [10.0; 3]);
    let edges = vec![
        edge_at(&body, p(5.0, 0.0, 10.0)),
        edge_at(&body, p(10.0, 5.0, 10.0)),
        edge_at(&body, p(5.0, 10.0, 10.0)),
        edge_at(&body, p(0.0, 5.0, 10.0)),
    ];
    let plan = plan_of(&body, &[ask(edges.clone(), 1.0)]).unwrap();
    // square corners do not link: one chain per edge, in the order asked
    assert_eq!(plan.chains().len(), 4);
    for (i, e) in edges.iter().enumerate() {
        assert_eq!(edges_of(&plan, i), vec![*e]);
    }
    assert_eq!(plan.corners().len(), 4);
    for c in plan.corners() {
        assert_eq!(c.kind(), CornerKind::Turn);
        assert_eq!(c.blended().len(), 2);
        assert_eq!(c.others().len(), 1);
    }
    assert!(plan.overflows().is_empty());
}

#[test]
fn three_block_edges_at_a_vertex_meet_there_convex() {
    let body = cuboid([0.0; 3], [10.0; 3]);
    let edges = vec![
        edge_at(&body, p(5.0, 10.0, 10.0)),
        edge_at(&body, p(10.0, 5.0, 10.0)),
        edge_at(&body, p(10.0, 10.0, 5.0)),
    ];
    let plan = plan_of(&body, &[ask(edges.clone(), 1.0)]).unwrap();
    assert_eq!(plan.chains().len(), 3);
    let top = vertex_at(&body, p(10.0, 10.0, 10.0));
    let corner = plan.corner(top).unwrap();
    assert_eq!(
        corner.kind(),
        CornerKind::Meet {
            bend: Some(Bend::Convex)
        }
    );
    assert_eq!(corner.blended(), edges.as_slice());
    assert!(corner.others().is_empty());
    // each edge's far end ends on its end faces
    assert_eq!(plan.corners().len(), 4);
    for v in [p(0.0, 10.0, 10.0), p(10.0, 0.0, 10.0), p(10.0, 10.0, 0.0)] {
        assert_eq!(
            kind_at(&plan, vertex_at(&body, v)),
            CornerKind::End(EndKind::OnEndFace)
        );
    }
}

#[test]
fn a_tangent_line_and_arc_are_one_chain_in_path_order_whatever_the_ask_order() {
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + 5.0 * s, 5.0 - 5.0 * s, 4.0));
    let joint = vertex_at(&body, p(10.0, 0.0, 4.0));
    for edges in [vec![line, arc], vec![arc, line]] {
        let plan = plan_of(&body, &[ask(edges, 1.0)]).unwrap();
        assert_eq!(plan.chains().len(), 1);
        let chain = plan.chains()[0].chain();
        assert!(!chain.is_closed());
        let mut got = edges_of(&plan, 0);
        assert_eq!(got.len(), 2);
        got.sort();
        let mut want = vec![line, arc];
        want.sort();
        assert_eq!(got, want);
        // three corners along the path: an end, the joint, the other end
        assert_eq!(plan.corners().len(), 3);
        assert_eq!(plan.corners()[1].vertex(), joint);
        // the seam between the wall and the quarter cylinder is smooth: a plain join
        assert_eq!(kind_at(&plan, joint), CornerKind::Join(JoinKind::Plain));
        for v in [p(0.0, 0.0, 4.0), p(15.0, 5.0, 4.0)] {
            assert_eq!(
                kind_at(&plan, vertex_at(&body, v)),
                CornerKind::End(EndKind::OnEndFace)
            );
        }
        // Each run's rails join at the joint and leave at its far end. The arc's wall rail
        // meets the smooth seam to the wall only at the joint, where the chain runs on: the
        // closed-form run (research 80, OF4f) reads the join there. (The marched trace read
        // a boundary at the seam with no clean crossing, the faces being tangent, and left
        // the run unsettled.)
        assert!(plan.overflows().is_empty(), "{:?}", plan.overflows());
        let runs = plan.chains()[0].trace().unwrap().runs();
        let mut run_edges: Vec<_> = runs.iter().map(scx_blend::Run::lead).collect();
        run_edges.sort();
        assert_eq!(run_edges, want);
        for (k, r) in runs.iter().enumerate() {
            assert!(r.closed_form());
            for ends in r.ends() {
                assert!(
                    ends.contains(&TraceEnd::Join { vertex: joint }),
                    "{:?}",
                    r.ends()
                );
            }
            assert_eq!(plan.chains()[0].leaves()[k].len(), 2);
        }
    }
}

#[test]
fn a_line_asked_alone_runs_on_past_the_smooth_vertex_into_the_arc() {
    // the arc turns into the top, the face the two share, toward the round's side: the wall
    // falls away from the round run on, which runs out of the part (row `BL41`), so no cap
    // stands at the vertex and the wall rail's running out ends the round there
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let plan = plan_of(&body, &[ask(vec![line], 1.0)]).unwrap();
    assert_eq!(
        kind_at(&plan, vertex_at(&body, p(10.0, 0.0, 4.0))),
        CornerKind::End(EndKind::RunsOut)
    );
    assert_eq!(
        kind_at(&plan, vertex_at(&body, p(0.0, 0.0, 4.0))),
        CornerKind::End(EndKind::OnEndFace)
    );
    // the wall rail runs across the smooth seam onto the tangent cylinder: unsettled
    assert!(matches!(
        plan.overflows(),
        [Overflow::Unsettled { chain: 0, run: 0, cause: TraceError::NoCrossing { edge, .. }, open }]
            if *edge == line && open.iter().flatten().count() == 1
    ));
}

/// `body` with face `f`'s surface rewritten as its NURBS image over the face's box.
pub(crate) fn as_nurbs(body: &Brep, f: scx_brep::FaceId) -> Brep {
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let b = face.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[test]
fn a_line_asked_alone_runs_out_at_the_smooth_seam_of_a_nurbs_round() {
    // as above with the cylinder as its NURBS image: the wall rail's crossing of the seam is
    // certified across the seam's fence (row `BL47`), and the round ends on the cylinder from
    // there to where the top rail meets the arc (row `PF936`), so the ball does not roll on
    let body = line_and_arc(4.0);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let body = as_nurbs(&body, wall);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let plan = plan_of(&body, &[ask(vec![line], 1.0)]).unwrap();
    assert_eq!(
        kind_at(&plan, vertex_at(&body, p(10.0, 0.0, 4.0))),
        CornerKind::End(EndKind::RunsOut)
    );
    assert!(plan.overflows().is_empty(), "{:?}", plan.overflows());
}

#[test]
fn a_line_asked_alone_is_capped_where_its_rail_meets_the_seam_of_a_hollow_nurbs_round() {
    // the arc turns away from the top instead, and the part goes on past the vertex. The wall
    // rail meets the seam onto the NURBS round exactly on the End's plane `x = 10`, where the
    // cap cuts the round: nothing rolls on (row PF2414; the pin's End at a smooth vertex finds
    // the rail's end on the End's plane on its own face, #2406). Truth: the round of the
    // straight edge alone, capped at both ends, `V - (1 - pi / 4) r^2 L` with `L` 10, `r` 1;
    // the pin (ba1011fe0d) builds 319.314165294230 from 321.460183660255.
    let q = Point2::new;
    let doc = Document::default();
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(10.0, 0.0)),
        Segment::arc(q(10.0, -5.0), q(10.0, 0.0), q(15.0, -5.0), Sense::Reversed),
        Segment::line(q(15.0, -5.0), q(15.0, 5.0)),
        Segment::line(q(15.0, 5.0), q(0.0, 5.0)),
        Segment::line(q(0.0, 5.0), q(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body;
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let body = as_nurbs(&body, wall);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let plan = plan_of(&body, &[ask(vec![line], 1.0)]).unwrap();
    assert!(plan.overflows().is_empty(), "{:?}", plan.overflows());
    let (settings, mut scratch, stop) = (
        scx_brep::op::Settings::new(),
        scx_brep::op::Scratch::new(),
        Stop::new(),
    );
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let got = scx_blend::blend(&body, &[ask(vec![line], 1.0)], &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&got, &mut cx, scx_check::Scope::Import).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid, "{report:?}");
    let v = |b: &Brep| {
        scx_mass::volume(
            b,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let want = v(&body) - (1.0 - core::f64::consts::FRAC_PI_4) * 10.0;
    let got = v(&got);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    assert!(
        (got - 319.314_165_294_230).abs() <= 1e-9 * got,
        "{got} vs the pin's"
    );
}

#[test]
fn a_tangent_pair_asked_with_two_radii_is_two_chains_joining_unequally() {
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + 5.0 * s, 5.0 - 5.0 * s, 4.0));
    let plan = plan_of(&body, &[ask(vec![line], 1.0), ask(vec![arc], 0.5)]).unwrap();
    assert_eq!(plan.chains().len(), 2);
    assert_eq!(plan.chains()[0].ask(), 0);
    assert_eq!(plan.chains()[1].ask(), 1);
    assert_eq!(
        kind_at(&plan, vertex_at(&body, p(10.0, 0.0, 4.0))),
        CornerKind::Join(JoinKind::Unequal)
    );
}

#[test]
fn cylinder_rims_are_separate_closed_chains_joining_themselves() {
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body;
    let top = edge_at(&body, p(-5.0, 0.0, 4.0));
    let bottom = edge_at(&body, p(-5.0, 0.0, 0.0));
    let plan = plan_of(&body, &[ask(vec![top, bottom], 1.0)]).unwrap();
    assert_eq!(plan.chains().len(), 2);
    assert_eq!(edges_of(&plan, 0), vec![top]);
    assert_eq!(edges_of(&plan, 1), vec![bottom]);
    for c in plan.chains() {
        assert!(c.chain().is_closed());
        assert_eq!(c.bend(), Bend::Convex);
        assert!(c.leaves().iter().all(Vec::is_empty));
    }
    assert_eq!(plan.corners().len(), 2);
    for c in plan.corners() {
        assert_eq!(c.kind(), CornerKind::Join(JoinKind::Plain));
    }
    assert!(plan.overflows().is_empty());
}

#[test]
fn a_cap_narrowing_below_the_radius_overflows_where_its_width_is_the_radius() {
    // the cap z = 5 of a prism whose profile narrows from 4 at x = 0 to 1 at x = 10: the
    // cap's rail y = r = 2 crosses the slanted side where the width is 2, at x = 20 / 3,
    // away from both end vertices
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [0.0, 4.0]], 5.0);
    let e = edge_at(&body, p(5.0, 0.0, 5.0));
    let plan = plan_of(&body, &[ask(vec![e], 2.0)]).unwrap();
    assert_eq!(plan.overflows().len(), 1, "{:?}", plan.overflows());
    let Overflow::Leaves { chain, run, leave } = plan.overflows()[0] else {
        panic!("{:?}", plan.overflows()[0]);
    };
    assert_eq!((chain, run), (0, 0));
    let x = 20.0 / 3.0;
    let truth = p(x, 2.0, 5.0);
    assert!(
        (leave.point() - truth).length() <= leave.bound() + 1e-9,
        "{:?} vs {truth:?} (bound {})",
        leave.point(),
        leave.bound()
    );
    let slant = edge_at(&body, p(5.0, 2.5, 5.0));
    assert_eq!(leave.edge(), slant);
    // the side across the slanted edge holds neither end vertex
    let side = body
        .edge(slant)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| f == leave.onto());
    assert!(side.is_some());
    // the corners still end on their end faces
    for v in [p(0.0, 0.0, 5.0), p(10.0, 0.0, 5.0)] {
        assert_eq!(
            kind_at(&plan, vertex_at(&body, v)),
            CornerKind::End(EndKind::OnEndFace)
        );
    }
}

#[test]
fn a_round_wider_than_its_wall_is_off_the_wall() {
    // a plate 1 thick: the wall rail of a round of 2 on a top edge lies at z = -1, below the
    // wall, all along
    let body = cuboid([0.0; 3], [10.0, 10.0, 1.0]);
    let e = edge_at(&body, p(5.0, 0.0, 1.0));
    let plan = plan_of(&body, &[ask(vec![e], 2.0)]).unwrap();
    assert_eq!(plan.overflows().len(), 1);
    let Overflow::Off { chain, edge, face } = plan.overflows()[0] else {
        panic!("{:?}", plan.overflows()[0]);
    };
    assert_eq!((chain, edge), (0, e));
    let wall = body
        .edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| f == face);
    assert!(wall.is_some());
    assert!(plan.chains()[0].trace().is_none());
}

#[test]
fn a_convex_and_a_concave_round_meet_mixed() {
    // an L: the inner vertical edge at (5, 5) is concave, the cap edge into it convex
    let body = prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [5.0, 5.0],
            [5.0, 10.0],
            [0.0, 10.0],
        ],
        4.0,
    );
    let inner = edge_at(&body, p(5.0, 5.0, 2.0));
    let cap = edge_at(&body, p(7.5, 5.0, 4.0));
    let plan = plan_of(&body, &[ask(vec![inner, cap], 1.0)]).unwrap();
    assert_eq!(plan.chains().len(), 2);
    assert_eq!(plan.chains()[0].bend(), Bend::Concave);
    assert_eq!(plan.chains()[1].bend(), Bend::Convex);
    assert_eq!(
        kind_at(&plan, vertex_at(&body, p(5.0, 5.0, 4.0))),
        CornerKind::Mixed
    );
}

#[test]
fn no_asks_plan_nothing_and_bad_asks_are_named() {
    let body = cuboid([0.0; 3], [10.0; 3]);
    let plan = plan_of(&body, &[]).unwrap();
    assert!(plan.chains().is_empty() && plan.corners().is_empty());
    let err = plan_of(&body, &[ask(vec![], 1.0)]).unwrap_err();
    assert_eq!(err, PlanError::NoEdges { ask: 0 });
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let err = plan_of(&body, &[ask(vec![e], 1.0), ask(vec![e], 2.0)]).unwrap_err();
    assert_eq!(err, PlanError::Twice { edge: e });
}

#[test]
fn a_smooth_edge_asked_is_refused_by_name() {
    let body = line_and_arc(4.0);
    let seam = edge_at(&body, p(10.0, 0.0, 2.0));
    let err = plan_of(&body, &[ask(vec![seam], 1.0)]).unwrap_err();
    assert!(
        matches!(
            err,
            PlanError::Read {
                cause: TraceError::Smooth { .. },
                ..
            }
        ),
        "{err:?}"
    );
}

/// A prism 20 high over a regular polygon of `n` corners 500 from its axis, and a round of 0.2 along
/// every edge of its foot.
fn polygon_s_foot(n: u32) -> (Brep, BlendAsk) {
    let corner = |i: u32| {
        let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
        [500.0 * fmath::cos(a), 500.0 * fmath::sin(a)]
    };
    let body = prism(&(0..n).map(corner).collect::<Vec<_>>(), 20.0);
    let foot = (body.edges())
        .filter(|e| e.start().point().z == 0.0 && e.end().point().z == 0.0)
        .map(scx_brep::Edge::id)
        .collect();
    (body, ask(foot, 0.2))
}

/// The plan of a plain polygon is paid in step with its edges (row `PF12088`): what each corner asks of the
/// plan's chains is looked up, not searched for, so 2,304 edges fit a grant of 10,000,000 many
/// times over. Every grant held here is the least one. 34 units at each corner ask where the straight rails
/// run on past it come to the side edge (`runout::run_on`, row `PF13337`), and 2 whether a rail leaves its
/// face over a smooth edge it may come back over (`leaves_unlinked`, #3416).
#[test]
fn a_polygon_s_plan_costs_as_much_for_each_edge_however_many() {
    for (n, least) in [(128, 12_392), (512, 49_448), (2_304, 221_184)] {
        let (body, foot) = polygon_s_foot(n);
        let asks = [foot];
        let of = |grant: u64| {
            let mut budget = Budget::new(grant);
            let made = plan(&body, &asks, mm(5e-6), &mut budget, &Stop::new());
            (made, budget.charged())
        };
        let (made, work) = of(10_000_000);
        let corners = made.unwrap();
        let corners = corners.corners();
        assert_eq!(corners.len(), usize::try_from(n).unwrap());
        assert!(corners.iter().all(|c| c.kind() == CornerKind::Turn));
        assert_eq!(work, least, "{n}");
        assert!(of(least).0.is_ok(), "{n}");
        for short in [least - 1, least / 2, least / 16, 0] {
            let err = of(short).0.unwrap_err();
            assert!(
                matches!(err, PlanError::Exhausted(_)),
                "{n}, {short}: {err:?}"
            );
        }
    }
}

#[test]
fn a_spent_budget_and_a_stop_are_the_plans_own() {
    let body = cuboid([0.0; 3], [10.0; 3]);
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let mut budget = Budget::new(3);
    let err = plan(
        &body,
        &[ask(vec![e], 1.0)],
        mm(TOL),
        &mut budget,
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(err, PlanError::Exhausted(_)), "{err:?}");
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(1_000_000);
    let err = plan(&body, &[ask(vec![e], 1.0)], mm(TOL), &mut budget, &stop).unwrap_err();
    assert_eq!(err, PlanError::Stopped);
}
