// Written for solidcorex. Apache-2.0.
//! Chamfer corners against closed forms (row `BL15`'s truth). Each built body passes the
//! check as a solid, and its volume is the 10 mm block's less the region the chamfer planes
//! cut off. Writing `a, b, c` for the depths `10 - x, 10 - y, 10 - z` below the corner at
//! `(10, 10, 10)`:
//!
//! - a mitre of two chamfers on the top face's x and y edges, setbacks `t` along the top and
//!   `s` down the sides: the cut is the union of the prisms `b/t + c/s < 1` and
//!   `a/t + c/s < 1`, each of area `t s / 2` along 10, overlapping in
//!   `∫₀ˢ t² (1 - c/s)² dc = t² s / 3`;
//! - a facet of three equal chamfers `d`: the plane `a + b + c = 2d` through the three rails'
//!   crossings `(d, d, 0)` and its turns, so the cut is that simplex, `(2d)³/6`, and the three
//!   prisms' parts beyond it, each `(10 - 2d) d²/2 + d³/3` (disjoint: beyond the plane a
//!   prism's points lie more than `d` along its edge), `15 d² - 2 d³/3` in all.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, ChamferCorner, CornerEvent, CornerRoute, InsertError,
    SetBack, SetbackWhy, Size, TurnKind, blend_with, classify, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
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

/// The block's face on the plane through `q` normal to `n`.
fn face_at(body: &Brep, q: Point3, n: Vec3) -> FaceId {
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let z = s.frame().z().as_vec();
                z.cross(n).length() < 1e-12 && z.dot(q - s.frame().origin()).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The block corner at `(10, 10, 10)`: its edges along x, y and z.
fn corner_edges(body: &Brep) -> [EdgeId; 3] {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(body, q))
}

fn chord(edges: Vec<EdgeId>, size: &Size) -> BlendAsk {
    BlendAsk {
        edges,
        size: size.clone(),
        section: Section::Chord,
    }
}

fn equal(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
    chord(edges, &Size::Chamfer(Chamfer::Equal(mm(d))))
}

fn facet() -> BlendOptions {
    BlendOptions {
        chamfer_corner: ChamferCorner::Facet,
        ..BlendOptions::default()
    }
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

/// The route of the corner at `(10, 10, 10)`.
fn route(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> CornerRoute {
    let doc = Document::default();
    let plan = plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let corner = plan
        .corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|v| (v.point() - p(10.0, 10.0, 10.0)).length() < 1e-9)
        })
        .unwrap();
    classify(body, &plan, asks, corner, opts)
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

/// The mitre's volume: setbacks `t` along the top, `s` down the sides.
fn mitre_volume(t: f64, s: f64) -> f64 {
    1000.0 - (10.0 * t * s - t * t * s / 3.0)
}

#[test]
fn two_equal_chamfers_at_a_turn_mitre_on_the_line_their_planes_meet_in() {
    for d in [0.5, 1.0, 2.5] {
        let body = block();
        let [x, y, _] = corner_edges(&body);
        let asks = [equal(vec![x, y], d)];
        assert_eq!(
            route(&body, &asks, &BlendOptions::default()),
            CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre))
        );
        let out = run(&body, &asks, &BlendOptions::default())
            .unwrap()
            .done
            .body;
        sound(&out);
        close(vol(&out), mitre_volume(d, d));
        // the mitre's ends: on the top at (10-d, 10-d, 10), on the sharp edge at z = 10-d
        for q in [p(10.0 - d, 10.0 - d, 10.0), p(10.0, 10.0, 10.0 - d)] {
            assert!(
                out.vertices().any(|v| (v.point() - q).length() < 1e-9),
                "{d}: no vertex at {q:?}"
            );
        }
    }
}

#[test]
fn a_mitre_of_equal_chamfers_at_a_120_degree_turn_on_a_prism() {
    // symmetric about the turn's bisector, at 60° to each edge: each chamfer, section
    // d²/2 with first moment d³/6 across the top, is short by b cot 60° at depth b there, and
    // b's far end, cut by a face at 60°, the same again
    let body = prism();
    let a = edge_at(&body, p(5.0, 0.0, 10.0));
    let b = edge_at(&body, p(12.5, H / 2.0, 10.0));
    let before = 12.5 * H * 10.0;
    for d in [0.5, 1.0] {
        let asks = [equal(vec![a, b], d)];
        let out = run(&body, &asks, &BlendOptions::default())
            .unwrap()
            .done
            .body;
        sound(&out);
        let (cot60, m) = (1.0 / 3.0_f64.sqrt(), d * d * d / 6.0);
        let removed = d * d * 10.0 - 3.0 * cot60 * m;
        close(vol(&out), before - removed);
    }
}

#[test]
fn a_chord_of_a_radius_mitres_as_the_chamfer_of_its_feet() {
    // a radius-r chord between square faces has its feet r back on each
    let body = block();
    let [x, y, _] = corner_edges(&body);
    let asks = [chord(vec![x, y], &Size::Radius(mm(1.5)))];
    let out = run(&body, &asks, &BlendOptions::default())
        .unwrap()
        .done
        .body;
    sound(&out);
    close(vol(&out), mitre_volume(1.5, 1.5));
}

#[test]
fn unequal_distances_mitre_where_the_side_rails_meet_on_the_sharp_edge() {
    // x and y each 2 back along the top and 1 down their sides: both side rails reach the
    // z edge at z = 9
    let body = block();
    let [x, y, _] = corner_edges(&body);
    let top = face_at(&body, p(0.0, 0.0, 10.0), Vec3::new(0.0, 0.0, 1.0));
    let two_one = |e| {
        chord(
            vec![e],
            &Size::Chamfer(Chamfer::Distances {
                first: mm(2.0),
                second: mm(1.0),
                along: top,
            }),
        )
    };
    let asks = [two_one(x), two_one(y)];
    let out = run(&body, &asks, &BlendOptions::default())
        .unwrap()
        .done
        .body;
    sound(&out);
    close(vol(&out), mitre_volume(2.0, 1.0));
    assert!(
        out.vertices()
            .any(|v| (v.point() - p(8.0, 8.0, 10.0)).length() < 1e-9)
    );
    assert!(
        out.vertices()
            .any(|v| (v.point() - p(10.0, 10.0, 9.0)).length() < 1e-9)
    );
}

#[test]
fn a_turn_whose_side_rails_miss_each_other_cuts_the_deeper_chamfer_on_the_side_face() {
    // 1 and 2: the side rails reach the z edge at z = 9 and z = 8, so no one-point mitre
    // closes. The pin's side-face turn (row PT8): the chamfers mitre on the top from (8, 9,
    // 10) to (9, 10, 9), and the deeper one runs on to the shallower one's side face y = 10.
    // The body is the block less the union of the wedges y + z > 19 and x + z > 18: they
    // share the 5/6 of z in [9, 10] where both hold, so 1000 - (5 + 20 - 5/6).
    let body = block();
    let [x, y, _] = corner_edges(&body);
    for (asks, (shallow, deep)) in [
        (
            [equal(vec![x], 1.0), equal(vec![y], 2.0)],
            (p(9.0, 10.0, 9.0), p(10.0, 10.0, 8.0)),
        ),
        (
            [equal(vec![y], 1.0), equal(vec![x], 2.0)],
            (p(10.0, 9.0, 9.0), p(10.0, 10.0, 8.0)),
        ),
    ] {
        assert_eq!(
            route(&body, &asks, &BlendOptions::default()),
            CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre))
        );
        let got = run(&body, &asks, &BlendOptions::default()).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), 1000.0 - (25.0 - 5.0 / 6.0));
        for q in [shallow, deep] {
            assert!(
                out.vertices().any(|v| (v.point() - q).length() < 1e-9),
                "{q:?}"
            );
        }
    }
}

#[test]
fn three_equal_chamfers_meet_on_a_planar_facet() {
    for d in [0.5, 1.0, 2.5] {
        let body = block();
        let asks = [equal(corner_edges(&body).to_vec(), d)];
        assert_eq!(
            route(&body, &asks, &facet()),
            CornerRoute::Built(CornerEvent::Facet)
        );
        let got = run(&body, &asks, &facet()).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), 1000.0 - (15.0 * d * d - 2.0 * d * d * d / 3.0));
        // the facet: a plane normal to (1, 1, 1) through the rails' crossings
        let n = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap().as_vec();
        let facets: Vec<_> = out
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Plane(s) if s.frame().z().as_vec().cross(n).length() < 1e-12 => Some(*s),
                _ => None,
            })
            .collect();
        assert_eq!(facets.len(), 1, "{d}");
        let s = facets[0];
        for q in [
            p(10.0, 10.0 - d, 10.0 - d),
            p(10.0 - d, 10.0, 10.0 - d),
            p(10.0 - d, 10.0 - d, 10.0),
        ] {
            let off = s.frame().z().as_vec().dot(q - s.frame().origin());
            assert!(off.abs() < 1e-12, "{d}: {off}");
            assert!(out.vertices().any(|v| (v.point() - q).length() < 1e-9));
        }
    }
}

#[test]
fn unequal_chamfers_meet_on_the_facet_through_their_crossings() {
    // 1, 2 and 2 on x, y and z: on the top x's rail y = 9 crosses y's x = 8, and so on
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let asks = [
        equal(vec![x], 1.0),
        equal(vec![y], 2.0),
        equal(vec![z], 2.0),
    ];
    let out = run(&body, &asks, &facet()).unwrap().done.body;
    sound(&out);
    let cross = [p(8.0, 9.0, 10.0), p(8.0, 10.0, 9.0), p(10.0, 8.0, 8.0)];
    let n = (cross[1] - cross[0])
        .cross(cross[2] - cross[0])
        .normalized()
        .unwrap()
        .as_vec();
    let plane = out
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Plane(s) if s.frame().z().as_vec().cross(n).length() < 1e-12 => Some(*s),
            _ => None,
        })
        .unwrap();
    for q in cross {
        assert!(
            plane
                .frame()
                .z()
                .as_vec()
                .dot(q - plane.frame().origin())
                .abs()
                < 1e-12
        );
        assert!(out.vertices().any(|v| (v.point() - q).length() < 1e-9));
    }
    // 1, 2 and 3: the crossings (8, 9, 10), (7, 10, 9), (10, 7, 8) span the plane
    // x + y = 17, z's own chamfer, which no facet cuts across
    let flat = [
        equal(vec![x], 1.0),
        equal(vec![y], 2.0),
        equal(vec![z], 3.0),
    ];
    assert_eq!(
        route(&body, &flat, &facet()),
        CornerRoute::Unsupported {
            event: CornerEvent::Facet,
            row: "BL22b"
        }
    );
}

#[test]
fn chamfer_corners_off_the_closed_forms_are_routed_by_name() {
    let body = block();
    let [x, y, z] = corner_edges(&body);
    let three = [equal(vec![x, y, z], 1.0)];
    // the default mitre at three chamfers runs on to the apex (row `BL22`; built and
    // measured in `chamfer_apex`)
    assert_eq!(
        route(&body, &three, &BlendOptions::default()),
        CornerRoute::Built(CornerEvent::Apex)
    );
    // a setback asked at a chamfer's corner is the vertex blend's
    let asked = BlendOptions {
        setbacks: vec![SetBack {
            edge: x,
            vertex: None,
            distance: mm(2.0),
        }],
        ..facet()
    };
    assert!(matches!(
        route(&body, &three, &asked),
        CornerRoute::ViaSetback {
            event: CornerEvent::Facet,
            why: SetbackWhy::AskedSetback,
            ..
        }
    ));
    // a chamfer meeting rounds at every edge: no plane meets a ball tangentially, so the
    // pin's three-sided patch through the three crossings (row `PF2442`); with an edge left
    // sharp, the setback fill
    let round = BlendAsk {
        edges: vec![y, z],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    assert_eq!(
        route(&body, &[equal(vec![x], 1.0), round.clone()], &facet()),
        CornerRoute::ConvexNxN
    );
    let asks = vec![
        equal(vec![x], 1.0),
        BlendAsk {
            edges: vec![y],
            ..round
        },
    ];
    assert!(
        matches!(
            route(&body, &asks, &facet()),
            CornerRoute::ViaSetback {
                why: SetbackWhy::Section,
                ..
            }
        ),
        "{asks:?}"
    );
}

#[test]
fn the_facet_is_bit_equal_run_to_run() {
    let body = block();
    let asks = [equal(corner_edges(&body).to_vec(), 1.0)];
    let a = run(&body, &asks, &facet()).unwrap().done.body;
    let b = run(&body, &asks, &facet()).unwrap().done.body;
    let pts = |x: &Brep| {
        x.vertices()
            .map(scx_brep::Vertex::point)
            .collect::<Vec<_>>()
    };
    assert_eq!(pts(&a), pts(&b));
}

/// The pin's `sloping_top_chamfers_do_not_depend_on_the_edges_orientation`
/// (`blend_chamfer_corner.rs`): a trapezoid prism (top z = 10, corners (-1, 0), (1, 0),
/// (3, 10), (-3, 10)), its two sloping top edges chamfered 1.2. Their bands on the top reach
/// past each other across the short top edge (each 1.2 / sin of its angle to it, 1.224 of
/// its 2), so the band check would refuse them; the two passes are decided from the geometry
/// first (the pin's `crossing_in_turns`, #19967) and build the same valid solid whichever way
/// the edges run, at the pin's volume. The pin draws the profile reversed; scx's regions are
/// counter-clockwise, so the prism is also extruded down from its top in a frame whose `z`
/// is -z, which mirrors the profile and reverses every edge.
#[test]
fn sloping_top_chamfers_do_not_depend_on_the_edges_orientation() {
    let doc = Document::default();
    let corners = [[-1.0, 0.0], [1.0, 0.0], [3.0, 10.0], [-3.0, 10.0]];
    let up = (Frame::WORLD, corners);
    let down_frame = Frame::new(
        p(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // (x, y) of the world is (x, -y) in `down_frame`; reversed to run counter-clockwise
    let mut down = corners.map(|[x, y]| [x, -y]);
    down.reverse();
    let mut results = Vec::new();
    let mut runs = Vec::new();
    for (frame, at) in [up, (down_frame, down)] {
        let segs = (0..4)
            .map(|i| {
                let (a, b) = (at[i], at[(i + 1) % 4]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let body = made::extrude(&region, &frame, Span::new(mm(0.0), mm(10.0)), &doc)
            .unwrap()
            .body;
        let picked = vec![
            edge_at(&body, p(2.0, 5.0, 10.0)),
            edge_at(&body, p(-2.0, 5.0, 10.0)),
        ];
        runs.push(
            picked
                .iter()
                .map(|&e| body.edge(e).unwrap().start().point())
                .collect::<Vec<_>>(),
        );
        let out = run(&body, &[equal(picked, 1.2)], &BlendOptions::default())
            .unwrap()
            .done
            .body;
        sound(&out);
        let counts = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        results.push((counts, vol(&out)));
    }
    // the two prisms' sloping edges start at opposite ends
    assert_ne!(runs[0], runs[1]);
    assert_eq!(results[0].0, results[1].0);
    // the pin's volume (its probe reads 385.33313457512764 and ...776 the two ways round)
    for (_, v) in &results {
        close(*v, 385.333_134_575_127_7);
    }
    close(results[0].1, results[1].1);
}

/// The prism 10 high on the triangle `(0,0) (10,-8) (10,8)`: an equal chamfer 0.6 on the top
/// edge to `(10, 8)` and circle rounds 1 on the top edge to `(10, -8)` and the upright at the
/// origin, Facet corners (t2's convex reproducer for row `PF5935`). The corner at `(0, 0, 10)`
/// is the convex N x N pin fill (`FillBlend::Homogeneous`), whose round side is a cylinder
/// rib split into two arcs, each normalised on its own: before the fix the fill's two
/// one-sided normals across its `v = 0.5` break differed by `1.3e-3` at `u = 0.25` and
/// `4.2e-4` at `u = 0.75`; now `1e-13`. The fix moves the fill's middle 0.025 mm (the same
/// curve on its sides, other weights inside); a right-angle triangle (8 for 10) keeps it.
#[test]
fn a_convex_corner_fill_on_a_split_round_side_has_no_crease() {
    use scx_nurbs::Approach;
    let doc = Document::default();
    let pts = [[0.0, 0.0], [10.0, -8.0], [10.0, 8.0]];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let round = |q: Point3| BlendAsk {
        edges: vec![edge_at(&body, q)],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let asks = [
        equal(vec![edge_at(&body, p(5.0, 4.0, 10.0))], 0.6),
        round(p(5.0, -4.0, 10.0)),
        round(p(0.0, 0.0, 5.0)),
    ];
    let done = run(&body, &asks, &facet()).unwrap();
    let body = done.done.body;
    sound(&body);
    let fills: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.surface().clone(), n.domain())),
            _ => None,
        })
        .collect();
    assert_eq!(fills.len(), 1, "{}", fills.len());
    let (s, d) = &fills[0];
    let (u, v) = (d.x_interval(), d.y_interval());
    for a in [0.25, 0.75] {
        let uv = Point2::new(u.min() + a * u.length(), v.min() + 0.5 * v.length());
        let below = s.normal(uv, [Approach::Above, Approach::Below]).unwrap();
        let above = s.normal(uv, [Approach::Above, Approach::Above]).unwrap();
        let jump = (above.as_vec() - below.as_vec()).length();
        assert!(jump < 1e-9, "{a}: {jump}");
    }
}
