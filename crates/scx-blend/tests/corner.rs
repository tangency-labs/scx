// Written for solidcorex. Apache-2.0.
//! Corners against closed forms (row `BL9`'s truth). Each built body passes the check as a
//! solid, and its volume is the block's less each round's corner section along its edge,
//! corrected at each corner:
//!
//! - a mitre of two rounds `r` at a turn of interior angle `α` on the top face: each round
//!   stops at the bisector plane, so at depth `b` into the face it is `b cot(α/2)` short, and
//!   the section's first moment `∫ b = r³ (5/6 − π/4)` gives the correction; an end cut by a
//!   face at angle `β` to the edge is short by `b cot β` the same way;
//! - a ball where three equal rounds meet on a block corner: the corner cube `r³` less the
//!   sphere's octant, `r³ (1 − π/6)`, with each round's straight part `L − r`.
//!
//! - a suitcase corner (row `BL13`), rounds `r` on the block's x and y edges and `R >= 2 r`
//!   on its z edge: below the top `r` each section is the square with its corner rounded by
//!   `R`; within it, at `s` below the top with `h = √(r² − s²)`, the square `[0, 10 − r + h]²`
//!   with its corner rounded by `R − r + h` about the large axis (the torus's section).
//!
//! - a mixed corner on an L prism of height `h` (row `BL11`): the concave fillet adds its
//!   section along `h`, and each convex round, ending on the fillet's tangent line on the
//!   top face, takes its section off its length `5 − r` from there.
//!
//! [`setbacks`] gives the least, default and chosen distances read off the block's faces by
//! hand; a corner that is not a closed form is routed to the vertex blend by name and, where
//! the Setback's fill takes it, filled (row `BL14d`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerEvent, CornerKind, CornerRoute, EdgeLaw,
    InsertError, LeastSetbackError, SetBack, SetbackError, SetbackWhy, Size, TurnKind, blend,
    blend_with, classify, least_setback, plan, setbacks, vertex_least_setback,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Rho, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// `h` (the height of the slanted side's run) for the prism below.
const H: f64 = 8.660_254_037_844_386;

/// A prism 10 high on the quadrilateral `(0,0) (10,0) (15,H) (0,H)`: interior angles 90°,
/// 120°, 60°, 90°; both sides from `(10, 0)` are 10 long.
fn prism() -> Brep {
    let doc = Document::default();
    let pts = [[0.0, 0.0], [10.0, 0.0], [15.0, H], [0.0, H]];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run_with(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn planned(body: &Brep, asks: &[BlendAsk]) -> scx_blend::Plan {
    let doc = Document::default();
    plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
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

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The corner section's area at `r`.
fn section(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// The corner section's first moment about the edge, across one face: `∫ b`.
fn moment(r: f64) -> f64 {
    r * r * r * (5.0 / 6.0 - FRAC_PI_4)
}

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn spheres(b: &Brep) -> Vec<scx_surface::Sphere> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(*s),
            _ => None,
        })
        .collect()
}

#[test]
fn three_equal_rounds_at_a_block_corner_meet_on_a_sphere_octant() {
    for r in [0.5, 1.0, 2.5] {
        let body = block();
        let got = run(&body, &[ask(corner_edges(&body).to_vec(), r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        let removed = r * r * r * (1.0 - PI / 6.0) + 3.0 * section(r) * (10.0 - r);
        close(vol(out), 1000.0 - removed);
        // six faces, three rounds and the ball
        assert_eq!(out.faces().len(), 10);
        let s = spheres(out);
        assert_eq!(s.len(), 1);
        close(s[0].radius().mm(), r);
        let c = s[0].frame().origin();
        assert!(
            (c - p(10.0 - r, 10.0 - r, 10.0 - r)).length() < 1e-9,
            "{c:?}"
        );
    }
}

#[test]
fn every_edge_of_a_block_rounds_to_eight_balls() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let r = 1.5;
    let got = run(&body, &[ask(all, r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let removed = 8.0 * r * r * r * (1.0 - PI / 6.0) + 12.0 * section(r) * (10.0 - 2.0 * r);
    close(vol(out), 1000.0 - removed);
    assert_eq!(out.faces().len(), 6 + 12 + 8);
    assert_eq!(spheres(out).len(), 8);
}

#[test]
fn a_turn_of_two_block_edges_is_a_mitre_on_the_bisector_plane() {
    for r in [0.5, 1.0, 3.0] {
        let body = block();
        let [x, y, _] = corner_edges(&body);
        let got = run(&body, &[ask(vec![x, y], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        let removed = 2.0 * (section(r) * 10.0 - moment(r));
        close(vol(out), 1000.0 - removed);
        assert_eq!(out.faces().len(), 8);
        // the shared rib: one ellipse, its ends on the plane x = y
        let ribs: Vec<_> = out
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Ellipse(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(ribs.len(), 1);
        for v in [ribs[0].start(), ribs[0].end()] {
            let q = v.point();
            assert!((q.x - q.y).abs() < 1e-9, "{q:?}");
        }
    }
}

#[test]
fn a_mitre_at_a_120_degree_turn_on_a_prism() {
    let body = prism();
    let a = edge_at(&body, p(5.0, 0.0, 10.0));
    let b = edge_at(&body, p(12.5, H / 2.0, 10.0));
    let before = 12.5 * H * 10.0;
    close(vol(&body), before);
    for r in [0.5, 1.0] {
        let got = run(&body, &[ask(vec![a, b], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        // the turn's bisector at 60° to each edge; a's far end square, b's far end at 60°
        let cot60 = 1.0 / 3.0_f64.sqrt();
        let removed =
            2.0 * section(r) * 10.0 - (cot60 + 0.0) * moment(r) - (cot60 + cot60) * moment(r);
        close(vol(out), before - removed);
    }
}

#[test]
fn three_equal_rounds_at_a_prism_corner_meet_on_a_ball_equidistant_from_its_planes() {
    let body = prism();
    let edges =
        [p(5.0, 0.0, 10.0), p(12.5, H / 2.0, 10.0), p(10.0, 0.0, 5.0)].map(|q| edge_at(&body, q));
    let r = 1.0;
    let got = run(&body, &[ask(edges.to_vec(), r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let s = spheres(out);
    assert_eq!(s.len(), 1);
    let c = s[0].frame().origin();
    // r below the top, r inside y = 0, r inside the slanted side through (10, 0)
    let n = Vec3::new(3.0_f64.sqrt() / 2.0, -0.5, 0.0);
    let d = [10.0 - c.z, c.y, -(c - p(10.0, 0.0, 0.0)).dot(n)];
    for x in d {
        assert!((x - r).abs() < 1e-9, "{d:?}");
    }
    assert!(vol(out) < vol(&body));
}

#[test]
fn unequal_rounds_at_a_corner_are_set_back_by_closed_forms_and_filled() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)];
    let plan = planned(&body, &asks);
    let opts = BlendOptions::default();
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    assert_eq!(
        classify(&body, &plan, &asks, corner, &opts),
        CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::UnequalSizes,
            fallback: None,
        }
    );
    // on a block each rail lies r into each face, so the least along an edge is the larger
    // of its neighbours' radii, and the default max(1.5 r, least + r/4)
    let got = setbacks(
        &body,
        &plan,
        &asks,
        corner,
        &opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = [(x, 3.0, 3.25), (y, 3.0, 3.5), (z, 2.0, 4.5)];
    for (e, least, default) in want {
        let s = got.iter().find(|s| s.edge == e).unwrap();
        close(s.least.mm(), least);
        close(s.default.mm(), default);
        close(s.chosen.mm(), default);
    }
    // x's section at 3.25 from the corner, 1 into the top and into y = 10
    let sx = got.iter().find(|s| s.edge == x).unwrap();
    for q in sx.section {
        let ok =
            (q - p(6.75, 9.0, 10.0)).length() < 1e-9 || (q - p(6.75, 10.0, 9.0)).length() < 1e-9;
        assert!(ok, "{q:?}");
    }
    // the vertex blend fills the hole the setbacks leave (row BL14d; setback_insert.rs
    // bounds its volume)
    let out = run(&body, &asks).unwrap();
    sound(&out.done.body);
    assert_eq!(out.fills().len(), 1);
}

#[test]
fn an_asked_setback_is_honoured_and_one_under_the_least_refused() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x, y, z], 1.0)];
    let plan = planned(&body, &asks);
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let plain = BlendOptions::default();
    assert_eq!(
        classify(&body, &plan, &asks, corner, &plain),
        CornerRoute::Built(CornerEvent::Ball)
    );
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: Some(corner.vertex()),
            distance: mm(2.0),
        }],
        ..BlendOptions::default()
    };
    let got = setbacks(
        &body,
        &plan,
        &asks,
        corner,
        &opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    for s in &got {
        close(s.least.mm(), 1.0);
        close(s.default.mm(), 1.5);
        close(s.chosen.mm(), if s.edge == x { 2.0 } else { 1.5 });
    }
    assert_eq!(
        classify(&body, &plan, &asks, corner, &opts),
        CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::AskedSetback,
            fallback: None,
        }
    );
    let out = run_with(&body, &asks, &opts).unwrap();
    sound(&out.done.body);
    assert_eq!(out.fills().len(), 1);
    let short = BlendOptions {
        setbacks: vec![SetBack {
            edge: y,
            vertex: None,
            distance: mm(0.5),
        }],
        ..BlendOptions::default()
    };
    let err = setbacks(
        &body,
        &plan,
        &asks,
        corner,
        &short,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    let SetbackError::TooShort { edge, least } = err else {
        panic!("{err:?}");
    };
    assert_eq!(edge, y);
    close(least.mm(), 1.0);
    // an asked setback at another corner leaves this one a ball
    let elsewhere = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: Some(edge_far(&body, x, corner.vertex())),
            distance: mm(2.0),
        }],
        ..BlendOptions::default()
    };
    assert_eq!(
        classify(&body, &plan, &asks, corner, &elsewhere),
        CornerRoute::Built(CornerEvent::Ball)
    );
}

fn edge_far(body: &Brep, e: EdgeId, v: scx_brep::VertexId) -> scx_brep::VertexId {
    let [a, b] = body.edge(e).unwrap().ends();
    if a == v { b } else { a }
}

#[test]
fn every_corner_gets_a_route() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let cases: Vec<Vec<BlendAsk>> = vec![
        vec![ask(vec![x], 1.0)],
        vec![ask(vec![x, y], 1.0)],
        vec![ask(vec![x, y], 1.0), ask(vec![z], 2.0)],
        vec![ask(vec![x], 1.0), ask(vec![y], 2.0)],
        vec![ask(body.edges().map(scx_brep::Edge::id).collect(), 1.0)],
    ];
    let opts = BlendOptions::default();
    for asks in cases {
        let plan = planned(&body, &asks);
        for c in plan.corners() {
            let route = classify(&body, &plan, &asks, c, &opts);
            let want = match c.kind() {
                CornerKind::End(_) => {
                    CornerRoute::Built(CornerEvent::End(scx_blend::EndKind::OnEndFace))
                }
                // equal or not, a turn is mitred (row `PF933`)
                CornerKind::Turn => CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre)),
                // equal rounds meet on a sphere; x and y at 1 with z at 2 are a suitcase
                // corner on a horn torus (row BL13)
                CornerKind::Meet { .. } => CornerRoute::Built(CornerEvent::Ball),
                other => panic!("no such corner here: {other:?}"),
            };
            assert_eq!(route, want, "{:?}", c.kind());
        }
    }
}

/// An L prism of height `h`: the inside edge along z at `(5, 5)` is concave, the top edges
/// convex.
fn l_prism(h: f64) -> Brep {
    let doc = Document::default();
    let pts = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [5.0, 5.0],
        [5.0, 10.0],
        [0.0, 10.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// Whether some vertex of `b` is at `q`, within the document's resolution (an end cut by
/// a face lands within it of the face, not on it).
fn vertex_at(b: &Brep, q: Point3) -> bool {
    let tol = Document::default().resolution().approx().mm();
    b.vertices().any(|v| (v.point() - q).length() <= tol)
}

/// The worst angle in degrees between the normals of `b`'s NURBS faces and each neighbour's,
/// 63 stations along each edge they share: 0 where the patches are tangent to their sides.
fn worst_seam_degrees(b: &Brep) -> f64 {
    use scx_nurbs::Approach;
    let normal = |f: scx_brep::FaceId, q: Point3| -> Option<Vec3> {
        let s = b.face(f)?.surface();
        let at = s
            .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
            .ok()?
            .foot()
            .at;
        Some(s.normal(at, [Approach::Above; 2])?.as_vec())
    };
    let mut worst = 0.0_f64;
    for f in b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
    {
        for e in b.edges().filter(|e| e.fins().any(|u| u.face == f.id())) {
            let others: Vec<_> = e.fins().map(|u| u.face).filter(|g| *g != f.id()).collect();
            let ([g], EdgeShape::Curve { curve, interval }) = (&others[..], e.shape()) else {
                continue;
            };
            for i in 1..64 {
                let q = curve.point(interval.min() + interval.length() * f64::from(i) / 64.0);
                let (a, c) = (normal(f.id(), q).unwrap(), normal(*g, q).unwrap());
                let d = scx_num::fmath::atan2(a.cross(c).length(), a.dot(c)).to_degrees();
                worst = worst.max(d.min(180.0 - d));
            }
        }
    }
    worst
}

/// Blends `asks` twice: both runs pass, are solids, and give the same record bytes.
fn twice(body: &Brep, asks: &[BlendAsk]) -> Blended {
    let a = run(body, asks).unwrap();
    let b = run(body, asks).unwrap();
    sound(&a.done.body);
    assert_eq!(
        scx_record::encode(&a.done.body).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
    a
}

#[test]
fn a_three_two_mixed_corner_is_the_pin_s_three_sided_patch() {
    // the 3x2 (the L notch, row PT11e): the concave inside edge and one convex top edge
    // meet at (5, 5, h), the third edge (the top edge along y at x = 5) convex and not asked
    let h = 4.0;
    let body = l_prism(h);
    let before = vol(&body);
    let inside = edge_at(&body, p(5.0, 5.0, h / 2.0));
    let top = edge_at(&body, p(7.5, 5.0, h));
    let plan = planned(&body, &[ask(vec![inside, top], 1.0)]);
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.blended().len() == 2)
        .unwrap();
    assert_eq!(corner.kind(), CornerKind::Mixed);
    assert_eq!(
        classify(
            &body,
            &plan,
            &[ask(vec![inside, top], 1.0)],
            corner,
            &BlendOptions::default()
        ),
        CornerRoute::ThreeTwo {
            edges: [inside, top]
        }
    );
    for r in [0.5, 1.0, 2.0] {
        let got = twice(&body, &[ask(vec![inside, top], r)]);
        let b = &got.done.body;
        sound(b);
        // the fillet adds its section along the full height and the round takes its
        // section off past x = 5 + r; the plane x + z = 5 + h would cut the round's wedge
        // before x = 5 + r and the fillet's above its top (their moments sum to r · section).
        // The pin's patch (PF1104), refined and its side rows projected as the pin's WR-547
        // (PF1119), bulges past that plane by the same share of r · section at every radius
        // (the corner scales with r). The pin's own reads 8.016e-3 to 8.021e-3 (r 0.5 to 2):
        // its patch interpolates non-rational approximations of the sides, as this one does
        // (row PF5127). Two patches whose sides keep within half the approximation tolerance
        // (5e-6 mm) of the same exact sides lie within that tolerance of each other where the
        // sides lead them, so the corners' volumes differ by at most the patch's area (under
        // pi r^2 / 2, a quarter round's three-sided corner) times it
        let plane = before + section(r) * (h - 5.0);
        let share = (vol(b) - plane) / (section(r) * r);
        let slack = core::f64::consts::FRAC_PI_2 * r * r * 5e-6 / (section(r) * r);
        assert!(
            (8.016e-3 - slack..=8.021e-3 + slack).contains(&share),
            "r {r}: the corner's share {share:e}, the pin's 8.016e-3 to 8.021e-3 +- {slack:e}"
        );
        // the fillet's rail on the wall x = 5 meets the unblended edge (fv0), the rails
        // cross on the wall y = 5 (fv1), the round's top rail meets the edge's line past
        // the vertex (fv2); the round's far end stays
        for q in [
            p(5.0, 5.0 + r, h),
            p(5.0 + r, 5.0, h - r),
            p(5.0, 5.0 - r, h),
            p(10.0, 5.0, h - r),
            p(10.0, 5.0 - r, h),
        ] {
            assert!(vertex_at(b, q), "r {r}: no vertex at {q:?}");
        }
        assert!(!vertex_at(b, p(5.0, 5.0, h)), "r {r}: the vertex stays");
        // one corner face, the pin's patch: a NURBS surface
        let patches: Vec<_> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .collect();
        assert_eq!(patches.len(), 1, "r {r}");
        // the patch's sides are tangent to the round, the fillet and the walls, so the true
        // seam angle is 0; the pin's patch keeps within the seam check's 0.5 degrees
        // (WR-547), refining until it does. The pin's fill of its sides' approximations
        // (row PF5127) reads 0.3197 degrees at r 0.5; the homogeneous fill of the exact sides
        // read 0.2948, the Euclidean blend of the exact sides 0.4277 (row PF2385)
        let seam = worst_seam_degrees(b);
        assert!(seam < 0.5, "r {r}: seam {seam} degrees");
        // one face per asked edge, named by the asked plan's chain and ask
        assert_eq!(got.made.len(), 2);
        assert!(got.made.iter().all(|m| m.ask() == 0));
        let edges: Vec<EdgeId> = got.made.iter().map(scx_blend::MadeFace::edge).collect();
        assert!(edges.contains(&inside) && edges.contains(&top));
    }
}

#[test]
fn a_concave_edge_between_two_asked_convex_edges_is_built_concave_first() {
    // both top edges at the inside corner and the inside edge: one concave and two convex
    // rounds at (5, 5, h); the convex round runs on around the fillet's tangent arc on the
    // top face from one top edge to the other (row BL32): a quarter torus about the fillet's
    // axis, removing the section at its centroid's radius r + d (Pappus)
    let h = 4.0;
    let body = l_prism(h);
    let before = vol(&body);
    let inside = edge_at(&body, p(5.0, 5.0, h / 2.0));
    let tops = [p(7.5, 5.0, h), p(5.0, 7.5, h)].map(|q| edge_at(&body, q));
    for r in [0.5, 1.0] {
        let asks = [ask(vec![inside], r), ask(tops.to_vec(), r)];
        let got = twice(&body, &asks);
        let d = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        close(
            vol(&got.done.body),
            before + section(r) * h
                - 2.0 * section(r) * (5.0 - r)
                - PI / 2.0 * (r + d) * section(r),
        );
        let mut asked: Vec<usize> = got.made.iter().map(scx_blend::MadeFace::ask).collect();
        asked.sort_unstable();
        assert_eq!(asked, [0, 1, 1, 1]);
    }
}

/// The three-round corner of `asks` on `body`.
fn three(plan: &scx_blend::Plan) -> &scx_blend::Corner {
    plan.corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap()
}

fn linear(e: EdgeId, from: scx_brep::VertexId, a: f64, b: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::law(
            EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(a), mm(b)],
                from,
            )
            .unwrap(),
        ),
        section: Section::Circle,
    }
}

#[test]
fn law_chord_width_and_conic_corners_go_to_the_vertex_blend_by_name() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let v = three(&planned(&body, &[ask(vec![x, y, z], 1.0)])).vertex();
    let width = |edges| BlendAsk {
        edges,
        size: Size::ChordWidth(mm(2.0_f64.sqrt())),
        section: Section::Circle,
    };
    let conic = |edges| BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Conic(Rho::new(0.5).unwrap()),
    };
    let cases = [
        (
            vec![linear(x, v, 1.0, 6.0), ask(vec![y, z], 1.0)],
            SetbackWhy::SizeNotRadius,
        ),
        (vec![conic(vec![x, y, z])], SetbackWhy::Section),
        (
            vec![conic(vec![x]), linear(y, v, 1.0, 2.0), ask(vec![z], 1.0)],
            SetbackWhy::SizeNotRadius,
        ),
    ];
    // a chord width's corner goes to the vertex blend by name where it is planned as a width;
    // the blend reads it as its radius first where the faces' angle holds along each edge (row
    // PF12367), and three equal radii meet in a ball
    let asks = [width(vec![x, y, z])];
    let plan = planned(&body, &asks);
    assert_eq!(
        classify(&body, &plan, &asks, three(&plan), &BlendOptions::default()),
        CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::SizeNotRadius,
            fallback: None,
        }
    );
    let (got, ball) = (run(&body, &asks), run(&body, &[ask(vec![x, y, z], 1.0)]));
    let (got, ball) = (got.unwrap(), ball.unwrap());
    assert!(got.fills().is_empty());
    close(vol(&got.done.body), vol(&ball.done.body));
    for (asks, why) in cases {
        let plan = planned(&body, &asks);
        let corner = three(&plan);
        assert_eq!(
            classify(&body, &plan, &asks, corner, &BlendOptions::default()),
            CornerRoute::ViaSetback {
                event: CornerEvent::Ball,
                why,
                fallback: None,
            }
        );
        let err = run(&body, &asks).unwrap_err();
        assert!(
            matches!(err, InsertError::ViaSetback { why: w, .. } if w == why),
            "{err:?}"
        );
        assert_eq!(err.row(), Some("BL14g"));
    }
}

#[test]
fn a_linear_law_s_setbacks_are_where_its_straight_rails_meet() {
    // on a block every wedge is square, so a radius r lies r into each face; x's law runs
    // 1 -> 6 over its 10 mm from the corner, its rail 1 + x/2 (module docs of `corner`)
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let v = three(&planned(&body, &[ask(vec![x, y, z], 1.0)])).vertex();
    let asks = [linear(x, v, 1.0, 6.0), ask(vec![y, z], 1.0)];
    let plan = planned(&body, &asks);
    let got = setbacks(
        &body,
        &plan,
        &asks,
        three(&plan),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // x clears its neighbours' rails at 1 (its radius 1 at the corner: default 1.5); y's
    // rail, 1 off y, crosses the face 1 along x, where x's rail lies 1.5 out: y's least is
    // 1.5, and z's the same
    for (e, least, default) in [(x, 1.0, 1.5), (y, 1.5, 1.75), (z, 1.5, 1.75)] {
        let s = got.iter().find(|s| s.edge == e).unwrap();
        close(s.least.mm(), least);
        close(s.default.mm(), default);
    }
    let sx = got.iter().find(|s| s.edge == x).unwrap();
    for q in sx.section {
        // 1.5 back from the corner, the rail 1.75 into each face
        let ok =
            (q - p(8.5, 8.25, 10.0)).length() < 1e-9 || (q - p(8.5, 10.0, 8.25)).length() < 1e-9;
        assert!(ok, "{q:?}");
    }
    // rails parallel to each other never meet: two laws of slope 1 at a square corner
    let apart = [
        linear(x, v, 1.0, 11.0),
        linear(y, v, 1.0, 11.0),
        ask(vec![z], 1.0),
    ];
    let plan = planned(&body, &apart);
    let err = setbacks(
        &body,
        &plan,
        &apart,
        three(&plan),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(err, SetbackError::NeverClears { .. }), "{err:?}");
    assert_eq!(err.kind(), ErrorKind::Refused);
    // a law that bends has no straight rail
    let bent = [
        BlendAsk {
            edges: vec![x],
            size: Size::law(
                EdgeLaw::new(
                    Measure::Radius,
                    LawRound::CrossSection,
                    &[mm(1.0), mm(3.0), mm(2.0)],
                    v,
                )
                .unwrap(),
            ),
            section: Section::Circle,
        },
        ask(vec![y, z], 1.0),
    ];
    let plan = planned(&body, &bent);
    let err = setbacks(
        &body,
        &plan,
        &bent,
        three(&plan),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(err, SetbackError::LawNotLinear { edge: x });
    // evenly stepped values are linear whatever the degree: 1, 2, 3 is the 1 -> 3 line
    let even = [
        BlendAsk {
            edges: vec![x],
            size: Size::law(
                EdgeLaw::new(
                    Measure::Radius,
                    LawRound::CrossSection,
                    &[mm(1.0), mm(3.5), mm(6.0)],
                    v,
                )
                .unwrap(),
            ),
            section: Section::Circle,
        },
        ask(vec![y, z], 1.0),
    ];
    let plan = planned(&body, &even);
    let same = setbacks(
        &body,
        &plan,
        &even,
        three(&plan),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(same, got);
}

#[test]
fn chord_width_and_chamfer_rails_set_the_setbacks_per_face() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    // a chord √2 across a square wedge is the radius-1 ball's: rail 1, radius 1
    let asks = [BlendAsk {
        edges: vec![x, y, z],
        size: Size::ChordWidth(mm(2.0_f64.sqrt())),
        section: Section::Circle,
    }];
    let plan = planned(&body, &asks);
    for s in setbacks(
        &body,
        &plan,
        &asks,
        three(&plan),
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    {
        close(s.least.mm(), 1.0);
        close(s.default.mm(), 1.5);
    }
    // x chamfered 1 back along the top and 2 down the side y = 10
    let faces = |e: EdgeId| -> Vec<scx_brep::FaceId> {
        body.edge(e).unwrap().fins().map(|f| f.face).collect()
    };
    let top = faces(x).into_iter().find(|f| faces(y).contains(f)).unwrap();
    let asks = [
        BlendAsk {
            edges: vec![x],
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(1.0),
                second: mm(2.0),
                along: top,
            }),
            section: Section::Chord,
        },
        ask(vec![y, z], 1.0),
    ];
    let plan = planned(&body, &asks);
    let corner = three(&plan);
    // unasked, the pin's convex N x N patch (row `PF2442`), which the blend comes to only
    // where no order lets the rounds end on the chamfer (row `PF8825`); the setbacks below are
    // the ones the setback fill takes when a setback is asked
    assert_eq!(
        classify(&body, &plan, &asks, corner, &BlendOptions::default()),
        CornerRoute::ConvexNxN
    );
    let got = setbacks(
        &body,
        &plan,
        &asks,
        corner,
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // y shares the top with x (rail 1), z the side (rail 2); x's radius at the corner is its
    // larger offset, 2, so its default is 3
    for (e, least, default) in [(x, 1.0, 3.0), (y, 1.0, 1.5), (z, 2.0, 2.25)] {
        let s = got.iter().find(|s| s.edge == e).unwrap();
        close(s.least.mm(), least);
        close(s.default.mm(), default);
    }
    let sx = got.iter().find(|s| s.edge == x).unwrap();
    for q in sx.section {
        let ok = (q - p(7.0, 9.0, 10.0)).length() < 1e-9 || (q - p(7.0, 10.0, 8.0)).length() < 1e-9;
        assert!(ok, "{q:?}");
    }
}

/// The volume the suitcase corner leaves of the block: rounds `r` on x and y, `big` on z.
fn suitcase_volume(r: f64, big: f64) -> f64 {
    let (c, k, m) = (10.0 - r, 1.0 - FRAC_PI_4, big - r);
    let slab = 100.0 * r - (c * c * r + c * PI * r * r / 2.0 + 2.0 * r * r * r / 3.0);
    let corner = k * (m * m * r + m * PI * r * r / 2.0 + 2.0 * r * r * r / 3.0);
    1000.0 - (k * big * big * c + slab + corner)
}

fn tori(b: &Brep) -> Vec<scx_surface::Torus> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some(*t),
            _ => None,
        })
        .collect()
}

#[test]
fn the_suitcase_volume_at_equal_radii_is_the_ball_s() {
    for r in [0.5, 1.0, 2.5] {
        let ball = r * r * r * (1.0 - PI / 6.0) + 3.0 * section(r) * (10.0 - r);
        close(suitcase_volume(r, r), 1000.0 - ball);
    }
}

#[test]
fn two_equal_rounds_and_a_larger_square_one_meet_on_a_torus() {
    // R = 2 r is the horn torus
    for (r, big) in [(1.0, 2.0), (1.0, 3.0), (1.0, 4.0), (0.5, 2.5), (2.0, 4.0)] {
        let body = block();
        let [x, y, z] = corner_edges(&body);
        let asks = [ask(vec![x, y], r), ask(vec![z], big)];
        let plan = planned(&body, &asks);
        let corner = plan
            .corners()
            .iter()
            .find(|c| c.blended().len() == 3)
            .unwrap();
        assert_eq!(
            classify(&body, &plan, &asks, corner, &BlendOptions::default()),
            CornerRoute::Built(CornerEvent::Ball)
        );
        let got = run(&body, &asks).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), suitcase_volume(r, big));
        // six faces, three rounds and the torus
        assert_eq!(out.faces().len(), 10);
        let t = tori(out);
        assert_eq!(t.len(), 1, "{r} {big}");
        close(t[0].major().mm(), big - r);
        close(t[0].minor().mm(), r);
        let o = t[0].frame().origin();
        assert!(
            (o - p(10.0 - big, 10.0 - big, 10.0 - r)).length() < 1e-9,
            "{o:?}"
        );
        assert!(spheres(out).is_empty());
    }
}

#[test]
fn the_suitcase_corner_is_bit_equal_run_to_run() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [ask(vec![x, y], 1.0), ask(vec![z], 3.0)];
    let a = run(&body, &asks).unwrap();
    let b = run(&body, &asks).unwrap();
    assert_eq!(tori(&a.done.body), tori(&b.done.body));
    assert_eq!(vol(&a.done.body).to_bits(), vol(&b.done.body).to_bits());
}

/// The corner classifier sends these to the setback fill; the two with an equal pair are
/// saddle corners (row `PF2160`) and build in two passes with no fill, the third is filled.
#[test]
fn unequal_rounds_off_the_suitcase_go_to_the_vertex_blend_and_are_filled() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let cases = [
        // r < R < 2 r: a spindle torus
        (
            vec![ask(vec![x, y], 1.0), ask(vec![z], 1.5)],
            SetbackWhy::SpindleTorus,
            0,
        ),
        // the odd round smaller
        (
            vec![ask(vec![x, y], 2.0), ask(vec![z], 1.0)],
            SetbackWhy::UnequalSizes,
            0,
        ),
        // no two equal
        (
            vec![ask(vec![x], 1.0), ask(vec![y], 2.0), ask(vec![z], 3.0)],
            SetbackWhy::UnequalSizes,
            1,
        ),
    ];
    for (asks, why, fills) in cases {
        let plan = planned(&body, &asks);
        let corner = plan
            .corners()
            .iter()
            .find(|c| c.blended().len() == 3)
            .unwrap();
        assert_eq!(
            classify(&body, &plan, &asks, corner, &BlendOptions::default()),
            CornerRoute::ViaSetback {
                event: CornerEvent::Ball,
                why,
                fallback: None,
            }
        );
        let out = run(&body, &asks).unwrap();
        sound(&out.done.body);
        assert_eq!(out.fills().len(), fills);
    }
}

/// The vertex at `q`.
fn vertex_id(body: &Brep, q: Point3) -> scx_brep::VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .map(scx_brep::Vertex::id)
        .unwrap()
}

fn vertex_least(body: &Brep, q: Point3, r: f64) -> Result<f64, LeastSetbackError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    vertex_least_setback(body, vertex_id(body, q), mm(r), &mut cx).map(|l| l.length.mm())
}

/// The pin app's least setback (`fillet_least_setback`'s test): rounds of 5 at a box corner,
/// their rails 5 from each edge and square on each face, cross 5 along every edge; the least
/// is the largest [`setbacks`] gives there.
#[test]
fn the_least_setback_at_a_box_corner_is_the_radius() {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let body = made::block(&frame, [mm(60.0), mm(40.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    // the frame's x is the block's first side: find the far corner by its coordinates
    let far = body
        .vertices()
        .map(scx_brep::Vertex::point)
        .fold(p(0.0, 0.0, 0.0), |a, b| {
            if b.x + b.y + b.z > a.x + a.y + a.z {
                b
            } else {
                a
            }
        });
    close(vertex_least(&body, far, 5.0).unwrap(), 5.0);
    let r = 1.0;
    let body = block();
    let asks = [ask(corner_edges(&body).to_vec(), r)];
    let plan = planned(&body, &asks);
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let least = least_setback(
        &body,
        &plan,
        &asks,
        corner,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(least.owed, None, "the planes' closed form owes nothing");
    let least = least.length.mm();
    let sets = setbacks(
        &body,
        &plan,
        &asks,
        corner,
        &BlendOptions::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    close(least, sets.iter().map(|s| s.least.mm()).fold(0.0, f64::max));
    close(least, r);
}

/// At the prism's 60° corner the upright round's rail lies `r tan 60°` from its edge (its
/// faces' normals 120° apart) and the top rounds' rails `r` from theirs, crossing on the top
/// face `(r + r cos 60°) / sin 60° = √3 r` along each top edge: the pin app's closed form.
#[test]
fn the_least_setback_at_a_60_degree_prism_corner_is_the_closed_form() {
    let body = prism();
    for r in [0.5, 1.0, 2.0] {
        let (a, s) = (
            scx_num::fmath::cos(60_f64.to_radians()),
            scx_num::fmath::sin(60_f64.to_radians()),
        );
        let top = (r + r * a) / s;
        let upright = r * scx_num::fmath::tan(60_f64.to_radians());
        let want = top.max(upright).max(r);
        close(vertex_least(&body, p(15.0, H, 10.0), r).unwrap(), want);
    }
}

/// Row `PF6266` (slice 1): on the NURBS twin of the block and of the 60° prism
/// ([`crate::curved_setback::refined_twin`]; refined copies are the D prism's, the plan
/// refusing the block's elevated twin before any corner), the least setback solved on the nets themselves
/// is the planes' closed form: `r` at the block's corner, `max(√3 r, r tan 60°, r)` at the
/// prism's, to `2e-3` of the resolution (the station's Newton stops within `1e-3` of it and
/// its arc length is a bracket as wide).
#[test]
fn the_least_setback_on_nurbs_twins_is_the_planes_closed_form() {
    let tol = Document::default().resolution().approx().mm();
    let body = block();
    let far = body
        .vertices()
        .map(scx_brep::Vertex::point)
        .fold(p(0.0, 0.0, 0.0), |a, b| {
            if b.x + b.y + b.z > a.x + a.y + a.z {
                b
            } else {
                a
            }
        });
    let (a, s) = (
        scx_num::fmath::cos(60_f64.to_radians()),
        scx_num::fmath::sin(60_f64.to_radians()),
    );
    {
        let refine = false;
        let twin = crate::curved_setback::refined_twin(&body, refine);
        // solved on the nets: a sampled crossing, reported as such in either proof mode
        // (t2 review 1221zzSC); the block itself, by the planes' closed form, owes nothing
        for (b, owed) in [(&body, None), (&twin, Some(Owed::CrossingNewton))] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let doc = Document::default();
                let (settings, mut scratch, stop) = (
                    Settings::new().with_proofs(proofs),
                    Scratch::new(),
                    Stop::new(),
                );
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let least = vertex_least_setback(b, vertex_id(b, far), mm(1.0), &mut cx).unwrap();
                assert_eq!(least.owed, owed, "{proofs:?}");
            }
        }
        for r in [1.0, 2.5] {
            let got = vertex_least(&twin, far, r)
                .unwrap_or_else(|e| panic!("block, refined {refine}: {e:?}"));
            assert!(
                (got - r).abs() <= 2e-3 * tol,
                "block, refined {refine}: {got} != {r}"
            );
        }
        let twin = crate::curved_setback::refined_twin(&prism(), refine);
        for r in [0.5, 1.0, 2.0] {
            let want = ((r + r * a) / s)
                .max(r * scx_num::fmath::tan(60_f64.to_radians()))
                .max(r);
            let got = vertex_least(&twin, p(15.0, H, 10.0), r)
                .unwrap_or_else(|e| panic!("prism, refined {refine}: {e:?}"));
            assert!(
                (got - want).abs() <= 2e-3 * tol,
                "prism, refined {refine}: {got} != {want}"
            );
        }
    }
}

/// Three rounds of radii 1, 2 and 3 at a block corner, the 3 on each edge in turn: no sphere takes
/// their sections, so the corner is set back and filled, as the pin's `create_corners` classifies a
/// corner of unequal radii its Setback (its sphere-or-constant-radius corner patch,
/// `make_analytic_corner_surface` falling back to `make_constant_radius_fillet`, is never reached
/// here; pin-probed: 15 faces, 36 edges and 23 vertices in all six orders). A mirror image of the
/// block maps one order onto another, so every order leaves the same solid, as the pin's does where
/// the 3 is on the x edge (970.199456566 to 970.199456570). The three orders here put the 3 on each
/// edge. Where the 3 is on the y or z edge the pin leaves 970.0713472 (`docs/12-solidcore-bugs.md`,
/// `setback-corner-depends-on-edge-order`).
#[test]
fn three_unequal_rounds_at_a_corner_set_back_alike_in_any_order() {
    let pin = 970.199_456_566_134;
    for rs in [[1.0, 2.0, 3.0], [2.0, 3.0, 1.0], [3.0, 1.0, 2.0]] {
        let body = block();
        let [x, y, z] = corner_edges(&body);
        let asks = [
            ask(vec![x], rs[0]),
            ask(vec![y], rs[1]),
            ask(vec![z], rs[2]),
        ];
        let plan = planned(&body, &asks);
        let corner = plan
            .corners()
            .iter()
            .find(|c| c.blended().len() == 3)
            .unwrap();
        assert_eq!(
            classify(&body, &plan, &asks, corner, &BlendOptions::default()),
            CornerRoute::ViaSetback {
                event: CornerEvent::Ball,
                why: SetbackWhy::UnequalSizes,
                fallback: None,
            }
        );
        let got = run(&body, &asks).unwrap();
        let out = &got.done.body;
        sound(out);
        assert_eq!(
            [out.faces().len(), out.edges().len(), out.vertices().len()],
            [15, 36, 23],
            "{rs:?}"
        );
        // the fills of the different orders are not one patch: 3.7e-7 apart at most
        let v = vol(out);
        assert!((v - pin).abs() < 1e-6, "{rs:?} {v}");
    }
}

/// Row `PF6266` (slice 2): on the block's NURBS twin the corner's setbacks, solved on the
/// nets themselves (the least, the default within the room, the ball's feet in the plane
/// square to the edge), are the planes' closed form: rounds of 1 and 2.5 at the corner, the
/// leasts and chosen setbacks to `2e-3` of the resolution (a station's Newton and bracket)
/// and the feet to `4e-3` of it; the hole there is built, its springs proved on the nets.
#[test]
fn the_setbacks_on_a_blocks_nurbs_twin_are_the_planes_closed_form() {
    let tol = Document::default().resolution().approx().mm();
    let body = block();
    let twin = crate::curved_setback::refined_twin(&body, false);
    for r in [1.0, 2.5] {
        let asks = [ask(corner_edges(&body).to_vec(), r)];
        let sets = |b: &Brep| {
            let plan = planned(b, &asks);
            let corner = plan
                .corners()
                .iter()
                .find(|c| c.blended().len() == 3)
                .unwrap()
                .clone();
            let s = setbacks(
                b,
                &plan,
                &asks,
                &corner,
                &BlendOptions::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let hole = scx_blend::setback_hole(
                b,
                &plan,
                &asks,
                &corner,
                &BlendOptions::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .err();
            (s, hole)
        };
        let (want, open) = sets(&body);
        let want = want.unwrap();
        assert_eq!(open, None, "the planes' hole at {r}");
        let (got, hole) = sets(&twin);
        let got = got.unwrap_or_else(|e| panic!("the twin at {r}: {e:?}"));
        assert_eq!(hole, None, "the twin's hole at {r}");
        for w in &want {
            let g = got.iter().find(|g| g.edge == w.edge).unwrap();
            for (what, a, b) in [
                ("least", g.least.mm(), w.least.mm()),
                ("chosen", g.chosen.mm(), w.chosen.mm()),
            ] {
                assert!(
                    (a - b).abs() <= 2e-3 * tol,
                    "at {r}, edge {:?}: {what} {a} on the nets, {b} on the planes",
                    w.edge
                );
            }
            for x in &w.section {
                assert!(
                    g.section.iter().any(|y| (*x - *y).length() <= 4e-3 * tol),
                    "at {r}, edge {:?}: foot {x:?} on the planes, {:?} on the nets",
                    w.edge,
                    g.section
                );
            }
        }
    }
}
