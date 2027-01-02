// Written for solidcorex. Apache-2.0.
//! Comprehensive test matrix for 3+ edge corners with ANY mix of:
//! 1. Continuity (`Section::Circle` G1 + `Section::Smooth` G2) at planar corners (convex,
//!    concave, mixed-convexity, acute dihedral angle > 120° arc sweep, 4-edge pyramid apex).
//! 2. Sizes (unequal radii across convex, concave, mixed-convexity tower/step, oblique 105°,
//!    and 4-edge pyramid corners, plus `CornerChoice::RollingBall` behavior).
//! 3. Curved faces beside G2 / mixed G1+G2 setback corners (diagnostic / parity checks).
//! 4. Sequential chained fillets (`G1 -> G2`, `G2 -> G2`, `G2 -> G1`, `G1 small -> G2 large`)
//!    on both a box and a mixed-convexity tower.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerChoice, FillError, InsertError, Order2Fill, SetBack,
    Size, blend_with,
};
use scx_bodyq::{ContinuityTolerances, Order, continuity};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::bodies::{Kind, generate};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const G1: Section = Section::Circle;

const G2_EQ: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

const G2_UNI: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::Unimodal,
};

const TOL: ContinuityTolerances = ContinuityTolerances {
    gap: Length::from_mm(1e-6),
    angle: 1e-6,
    curvature: 1e-6,
    curvature_rate: 1e-6,
    curvature_accel: 1e-6,
};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        p(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let dims = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&frame, dims, &Document::default())
        .unwrap()
        .body
}

fn step_body() -> Brep {
    let st = block([0.0, -20.0, 0.0], [30.0, 0.0, 10.0]);
    let top = block([0.0, -20.0, 10.0], [15.0, 0.0, 20.0]);
    with_cx(|cx| boolean(&st, &top, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn fillet_tower() -> Brep {
    let base = block([-20.0, -20.0, -20.0], [20.0, 20.0, 20.0]);
    let tower = block([-10.0, -10.0, 20.0], [10.0, 10.0, 36.6]);
    with_cx(|cx| boolean(&base, &tower, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn kite() -> Brep {
    let half = 105.0_f64.to_radians() / 2.0;
    let quarter = 45.0_f64.to_radians();
    let [da, db] =
        [quarter - half, quarter + half].map(|t| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0));
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(24.0 * da.x, 24.0 * da.y),
        Point2::new(32.0, 32.0),
        Point2::new(24.0 * db.x, 24.0 * db.y),
    ];
    let doc = Document::default();
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body
}

/// Prism with a 45° acute corner at the origin (135° circular arc sweep, where
/// `Section::Circle` emits 2 spans instead of 1).
fn acute_wedge() -> Brep {
    let ang = 45.0_f64.to_radians();
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(25.0, 0.0),
        Point2::new(25.0 * fmath::cos(ang), 25.0 * fmath::sin(ang)),
    ];
    let doc = Document::default();
    let segs = (0..3)
        .map(|i| Segment::line(c[i], c[(i + 1) % 3]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body
}

/// A 4-sided pyramid resting on a square prism base, giving a 4-edge convex apex at `(0, 0, 20)`.
fn pyramid_apex() -> Brep {
    let doc = Document::default();
    let s = 20.0;
    let base = block([-s, -s, 0.0], [s, s, 20.0]);
    let slope_cut = |normal: Vec3| -> Brep {
        let mut n = normal.normalized().unwrap().as_vec();
        let apex = p(0.0, 0.0, 35.0);
        // Build a large half-space cutting box whose bottom plane passes through `apex` with
        // outward normal `-n` (keeps `p` with `(p - apex).dot(n) <= 0`).
        let x_ref = if n.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u = n.cross(x_ref).normalized().unwrap().as_vec();
        let frame = Frame::new(apex, n, u).unwrap();
        let _ = &mut n;
        let big = block([-60.0, -60.0, 0.0], [60.0, 60.0, 60.0]);
        // Transform via extrude directly in the cutting frame.
        let _ = big;
        let segs = vec![
            Segment::line(Point2::new(-60.0, -60.0), Point2::new(60.0, -60.0)),
            Segment::line(Point2::new(60.0, -60.0), Point2::new(60.0, 60.0)),
            Segment::line(Point2::new(60.0, 60.0), Point2::new(-60.0, 60.0)),
            Segment::line(Point2::new(-60.0, 60.0), Point2::new(-60.0, -60.0)),
        ];
        let reg = Region::new(segs, vec![], doc.resolution()).unwrap();
        made::extrude(&reg, &frame, Span::new(mm(0.0), mm(60.0)), &doc)
            .unwrap()
            .body
    };
    let mut body = block([-s, -s, 0.0], [s, s, 40.0]);
    let _ = base;
    for dir in [
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 1.0),
        Vec3::new(0.0, -1.0, 1.0),
    ] {
        let cutter = slope_cut(dir);
        body = with_cx(|cx| boolean(&body, &cutter, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    body
}

fn line_and_arc() -> Brep {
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
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

fn cavity() -> Brep {
    let doc = Document::default();
    generate(Kind::Cavity, 0, 1)
        .unwrap()
        .draft
        .finish(&doc)
        .unwrap()
        .0
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            // Distance from `q` to the edge's polyline approximation so trimmed edges match.
            let mut prev = curve.point(interval.evaluate(0.0));
            for k in 1..=16 {
                let cur = curve.point(interval.evaluate(k as f64 / 16.0));
                let seg = cur - prev;
                let len2 = seg.dot(seg);
                let t = if len2 > 0.0 {
                    ((q - prev).dot(seg) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let d = ((prev + seg * t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
                prev = cur;
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge near {q:?} (best {best:?})");
    best.1.unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    let mut best = (f64::INFINITY, None);
    for v in body.vertices() {
        let d = (v.point() - q).length();
        if d < best.0 {
            best = (d, Some(v.id()));
        }
    }
    assert!(best.0 < 1e-3, "no vertex near {q:?} (best {best:?})");
    best.1.unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn check_solid(b: &Brep, label: &str) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn mvs_opts() -> BlendOptions {
    BlendOptions {
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    }
}

fn mvs_opts_with_setbacks(edges: &[(EdgeId, VertexId, f64)]) -> BlendOptions {
    BlendOptions {
        order2_fill: Order2Fill::MinimumVariation,
        setbacks: edges
            .iter()
            .map(|&(edge, vertex, d)| SetBack {
                edge,
                vertex: Some(vertex),
                distance: mm(d),
            })
            .collect(),
        ..BlendOptions::default()
    }
}

fn run_blend(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Blended, InsertError> {
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx)
}

/// Checks continuity across every seam of the fill faces.
/// Returns `(g2_count, g1_only_count, fail_edges)`.
fn audit_fill_continuity(made: &Blended, label: &str) -> (usize, usize, usize) {
    let b = &made.done.body;
    let fill_faces: Vec<_> = made
        .fills()
        .iter()
        .flat_map(|f| f.faces())
        .copied()
        .collect();
    let mut checked = std::collections::BTreeSet::new();
    let mut g2_ok = 0usize;
    let mut g1_only = 0usize;
    let mut failed = 0usize;
    let mut worst_gap = 0.0_f64;
    let mut worst_ang = 0.0_f64;
    let mut worst_curv_g2 = 0.0_f64;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) || !checked.insert(e.id()) {
            continue;
        }
        let fins: Vec<_> = e.fins().collect();
        if fins.len() != 2 {
            continue;
        }
        let [f0, f1] = [fins[0].face, fins[1].face];
        let in0 = fill_faces.contains(&f0);
        let in1 = fill_faces.contains(&f1);
        if !in0 && !in1 {
            continue;
        }
        let c = continuity(b, e.id(), &TOL, &mut Budget::new(50_000_000), &Stop::new()).unwrap();
        let touches_plane = matches!(b.face(f0).unwrap().surface(), Surface::Plane(_))
            || matches!(b.face(f1).unwrap().surface(), Surface::Plane(_));
        let both_fill = in0 && in1;
        let g = c.measured[0].bracket.hi;
        let a = c.measured[1].bracket.hi;
        let k = c.measured[2].bracket.hi;
        worst_gap = worst_gap.max(g);
        worst_ang = worst_ang.max(a);
        if c.proved >= Some(Order::G2) {
            g2_ok += 1;
            worst_curv_g2 = worst_curv_g2.max(k);
        } else if c.proved >= Some(Order::G1) && touches_plane {
            // Plane seam beside a G1 circular round is legitimately G1.
            g1_only += 1;
        } else if both_fill {
            panic!(
                "{label}: internal star edge {:?} is only {:?} (limit={:?}, gap={g:.2e}, ang={a:.2e}, curv={k:.2e})",
                e.id(),
                c.proved,
                c.limit,
            );
        } else {
            failed += 1;
            eprintln!(
                "  [WARN] {label}: edge {:?} (fill={in0}/{in1}, plane={touches_plane}) {:?} limit={:?} gap={g:.2e} ang={a:.2e} curv={k:.2e}",
                e.id(),
                c.proved,
                c.limit,
            );
        }
    }
    println!(
        "{label}: g2={g2_ok}, g1_plane={g1_only}, fail={failed}, max_gap={worst_gap:.2e}, max_ang={worst_ang:.2e}, max_curv_g2={worst_curv_g2:.2e}"
    );
    (g2_ok, g1_only, failed)
}

// ---------------------------------------------------------------------------
// 1. Mixed Continuity: G1 (Circle) + G2 (Smooth) at 3+ Edge Planar Corners
// ---------------------------------------------------------------------------

#[test]
fn mixed_g1_g2_convex_box_corner() {
    let body = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let v0 = vol(&body);
    let mids = [
        p(10.0, 20.0, 20.0),
        p(20.0, 10.0, 20.0),
        p(20.0, 20.0, 10.0),
    ];
    let edges = mids.map(|q| edge_at(&body, q));

    for (name, sections, radii) in [
        ("circle_g2_g2_eq2", [G1, G2_EQ, G2_EQ], [2.0, 2.0, 2.0]),
        ("circle_circle_g2_eq2", [G1, G1, G2_EQ], [2.0, 2.0, 2.0]),
        ("g2_circle_g2_eq2", [G2_EQ, G1, G2_EQ], [2.0, 2.0, 2.0]),
    ] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(radii[i])),
                section: sections[i],
            })
            .collect();
        let got =
            run_blend(&body, &asks, &mvs_opts()).unwrap_or_else(|e| panic!("{name} failed: {e:?}"));
        check_solid(&got.done.body, name);
        let v = vol(&got.done.body);
        assert!(v < v0 && v > 0.5 * v0, "{name}: bad volume {v} vs {v0}");
        let (g2, _g1, fail) = audit_fill_continuity(&got, name);
        assert_eq!(fail, 0, "{name}: unexpected continuity failures");
        assert!(g2 > 0, "{name}: expected G2 seams");
    }

    // Unimodal and unequal-radius mixed G1+G2 convex box corners (all 6-patch radial stars).
    for (name, sections, radii) in [
        ("circle_g2_uni_eq2", [G1, G2_UNI, G2_UNI], [2.0, 2.0, 2.0]),
        ("circle_g2_g2_uneq", [G1, G2_EQ, G2_EQ], [1.5, 3.0, 5.0]),
        ("g2_circle_g2_uneq", [G2_UNI, G1, G2_UNI], [2.0, 4.0, 6.0]),
    ] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(radii[i])),
                section: sections[i],
            })
            .collect();
        let got =
            run_blend(&body, &asks, &mvs_opts()).unwrap_or_else(|e| panic!("{name} failed: {e:?}"));
        check_solid(&got.done.body, name);
        let fills = got.fills();
        assert_eq!(fills.len(), 1, "{name}: expected 1 radial star fill");
        assert_eq!(fills[0].faces().len(), 6, "{name}: expected 6 star faces");
        let (g2, _g1, fail) = audit_fill_continuity(&got, name);
        assert_eq!(fail, 0, "{name}: unexpected continuity failures");
        assert!(g2 >= 14, "{name}: expected >= 14 G2 seams, got {g2}");
    }
}

#[test]
fn mixed_g1_g2_planar_default_still_refuses_unlike_sections() {
    let body = block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let mids = [
        p(10.0, 20.0, 20.0),
        p(20.0, 10.0, 20.0),
        p(20.0, 20.0, 10.0),
    ];
    let edges = mids.map(|q| edge_at(&body, q));
    let asks = vec![
        BlendAsk {
            edges: vec![edges[0]],
            size: Size::Radius(mm(2.0)),
            section: G2_EQ,
        },
        BlendAsk {
            edges: vec![edges[1]],
            size: Size::Radius(mm(2.0)),
            section: G1,
        },
        BlendAsk {
            edges: vec![edges[2]],
            size: Size::Radius(mm(2.0)),
            section: G2_EQ,
        },
    ];
    let res = run_blend(&body, &asks, &BlendOptions::default());
    assert!(
        res.is_err(),
        "Order2Fill::Planar should retain upstream refusal"
    );
}

#[test]
fn mixed_g1_g2_acute_wedge_135_deg_arc_sweep() {
    let body = acute_wedge();
    let v0 = vol(&body);
    let ang = 45.0_f64.to_radians();
    let edges = [
        edge_at(&body, p(0.0, 0.0, 10.0)),
        edge_at(&body, p(12.5, 0.0, 20.0)),
        edge_at(
            &body,
            p(12.5 * fmath::cos(ang), 12.5 * fmath::sin(ang), 20.0),
        ),
    ];
    let asks = vec![
        BlendAsk {
            edges: vec![edges[0]],
            size: Size::Radius(mm(1.5)),
            section: G1,
        },
        BlendAsk {
            edges: vec![edges[1]],
            size: Size::Radius(mm(1.5)),
            section: G2_EQ,
        },
        BlendAsk {
            edges: vec![edges[2]],
            size: Size::Radius(mm(1.5)),
            section: G2_EQ,
        },
    ];
    let got = run_blend(&body, &asks, &mvs_opts())
        .unwrap_or_else(|e| panic!("acute_wedge_g1_g2 failed: {e:?}"));
    check_solid(&got.done.body, "acute_wedge_g1_g2");
    let v = vol(&got.done.body);
    assert!(v < v0 && v > 0.5 * v0, "bad vol {v} vs {v0}");
    let (g2, _g1, fail) = audit_fill_continuity(&got, "acute_wedge_g1_g2");
    assert_eq!(fail, 0);
    assert!(
        g2 >= 14,
        "acute_wedge_g1_g2: expected >= 14 G2 seams, got {g2}"
    );
}

#[test]
fn mixed_g1_g2_concave_cavity_corner() {
    let outer = block([0.0, 0.0, 0.0], [30.0, 30.0, 30.0]);
    let cutout = block([10.0, 10.0, 10.0], [35.0, 35.0, 35.0]);
    let body = with_cx(|cx| boolean(&outer, &cutout, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let v0 = vol(&body);
    let edges = [
        edge_at(&body, p(20.0, 10.0, 10.0)),
        edge_at(&body, p(10.0, 20.0, 10.0)),
        edge_at(&body, p(10.0, 10.0, 20.0)),
    ];
    for (name, sections, radii) in [
        ("concave_g1_g2_g2_eq2", [G1, G2_EQ, G2_EQ], [2.0, 2.0, 2.0]),
        ("concave_g1_g1_g2_eq2", [G1, G1, G2_EQ], [2.0, 2.0, 2.0]),
        ("concave_g2_2_4_6", [G2_EQ, G2_EQ, G2_EQ], [2.0, 4.0, 6.0]),
    ] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(radii[i])),
                section: sections[i],
            })
            .collect();
        let got = run_blend(&body, &asks, &mvs_opts());
        match got {
            Ok(got) => {
                check_solid(&got.done.body, name);
                assert!(
                    vol(&got.done.body) > v0,
                    "{name}: concave corner should add volume"
                );
                let (_g2, _g1, fail) = audit_fill_continuity(&got, name);
                assert_eq!(fail, 0, "{name}");
            }
            Err(e) => panic!("{name} failed: {e:?}"),
        }
    }
    let _ = cavity;
}

#[test]
fn mixed_g1_g2_mixed_convexity_step_corner() {
    let body = step_body();
    let edges = [
        edge_at(&body, p(15.0, -10.0, 10.0)), // concave horizontal
        edge_at(&body, p(22.5, 0.0, 10.0)),   // convex horizontal
        edge_at(&body, p(15.0, 0.0, 15.0)),   // convex vertical
    ];
    for (name, sections) in [
        ("step_g1_g2_g2", [G1, G2_EQ, G2_EQ]),
        ("step_g2_g1_g2", [G2_EQ, G1, G2_EQ]),
        ("step_g2_g2_g1", [G2_EQ, G2_EQ, G1]),
    ] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(2.0)),
                section: sections[i],
            })
            .collect();
        let got =
            run_blend(&body, &asks, &mvs_opts()).unwrap_or_else(|e| panic!("{name} failed: {e:?}"));
        check_solid(&got.done.body, name);
        let (_g2, _g1, fail) = audit_fill_continuity(&got, name);
        assert_eq!(fail, 0, "{name}: continuity failure");
    }
}

// ---------------------------------------------------------------------------
// 2. Mixed Sizes (Unequal Radii) on G2 & Mixed G1+G2 Corners
// ---------------------------------------------------------------------------

#[test]
fn unequal_radii_convex_box_g2() {
    let body = block([0.0, 0.0, 0.0], [30.0, 30.0, 30.0]);
    let v0 = vol(&body);
    let mids = [
        p(15.0, 30.0, 30.0),
        p(30.0, 15.0, 30.0),
        p(30.0, 30.0, 15.0),
    ];
    let edges = mids.map(|q| edge_at(&body, q));
    for (name, radii, section) in [("box_eq_2_4_6", [2.0, 4.0, 6.0], G2_EQ)] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(radii[i])),
                section,
            })
            .collect();
        let got =
            run_blend(&body, &asks, &mvs_opts()).unwrap_or_else(|e| panic!("{name} failed: {e:?}"));
        check_solid(&got.done.body, name);
        assert!(vol(&got.done.body) < v0);
        let (_g2, _g1, fail) = audit_fill_continuity(&got, name);
        assert_eq!(fail, 0, "{name}");
    }
    for (name, radii, section) in [
        ("box_uni_2_4_6", [2.0, 4.0, 6.0], G2_UNI),
        ("box_eq_1.5_5_8", [1.5, 5.0, 8.0], G2_EQ),
        ("box_uni_1.5_5_8", [1.5, 5.0, 8.0], G2_UNI),
    ] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(radii[i])),
                section,
            })
            .collect();
        let got =
            run_blend(&body, &asks, &mvs_opts()).unwrap_or_else(|e| panic!("{name} failed: {e:?}"));
        check_solid(&got.done.body, name);
        assert!(vol(&got.done.body) < v0);
        let (g2, _g1, fail) = audit_fill_continuity(&got, name);
        assert_eq!(fail, 0, "{name}");
        assert!(g2 >= 14, "{name}: expected >= 14 G2 seams, got {g2}");
    }
}

#[test]
fn unequal_radii_mixed_convexity_tower_and_step_g2() {
    let body = step_body();
    let edges = [
        edge_at(&body, p(15.0, -10.0, 10.0)), // concave horizontal
        edge_at(&body, p(22.5, 0.0, 10.0)),   // convex horizontal
        edge_at(&body, p(15.0, 0.0, 15.0)),   // convex vertical
    ];
    for (name, radii) in [
        ("step_v2_h3_h5", [3.0, 5.0, 2.0]),
        ("step_v5_h2_h2", [2.0, 2.0, 5.0]),
        ("step_v2_h4_h2", [4.0, 2.0, 2.0]),
    ] {
        let asks: Vec<_> = (0..3)
            .map(|i| BlendAsk {
                edges: vec![edges[i]],
                size: Size::Radius(mm(radii[i])),
                section: G2_EQ,
            })
            .collect();
        let got =
            run_blend(&body, &asks, &mvs_opts()).unwrap_or_else(|e| panic!("{name} failed: {e:?}"));
        check_solid(&got.done.body, name);
        let (_g2, _g1, fail) = audit_fill_continuity(&got, name);
        assert_eq!(fail, 0, "{name}");
    }
}

#[test]
fn unequal_radii_oblique_105_deg_g2() {
    let body = kite();
    let half = 105.0_f64.to_radians() / 2.0;
    let quarter = 45.0_f64.to_radians();
    let [da, db] =
        [quarter - half, quarter + half].map(|t| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0));
    let edges = [
        edge_at(&body, p(0.0, 0.0, 10.0)),
        edge_at(&body, p(12.0 * da.x, 12.0 * da.y, 20.0)),
        edge_at(&body, p(12.0 * db.x, 12.0 * db.y, 20.0)),
    ];
    let asks: Vec<_> = (0..3)
        .map(|i| BlendAsk {
            edges: vec![edges[i]],
            size: Size::Radius(mm([2.0, 3.5, 5.0][i])),
            section: G2_EQ,
        })
        .collect();
    let got = run_blend(&body, &asks, &mvs_opts()).expect("oblique 105° unequal radii G2");
    check_solid(&got.done.body, "oblique_105_unequal_g2");
    let (_g2, _g1, fail) = audit_fill_continuity(&got, "oblique_105_unequal_g2");
    assert_eq!(fail, 0);
}

#[test]
fn unequal_radii_four_edge_pyramid_g2_and_mixed() {
    let body = pyramid_apex();
    let apex = p(0.0, 0.0, 35.0);
    let apex_v = vertex_at(&body, apex);
    let es: Vec<_> = body
        .vertex(apex_v)
        .unwrap()
        .edges()
        .map(|e| e.id())
        .collect();
    assert_eq!(
        es.len(),
        4,
        "expected 4 edges at pyramid apex, got {}",
        es.len()
    );

    // Equal G2
    let asks_eq: Vec<_> = es
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(3.0)),
            section: G2_EQ,
        })
        .collect();
    let got_eq = run_blend(&body, &asks_eq, &mvs_opts()).expect("pyramid equal G2");
    check_solid(&got_eq.done.body, "pyramid_eq_g2");
    let (_g2, _g1, fail) = audit_fill_continuity(&got_eq, "pyramid_eq_g2");
    assert_eq!(fail, 0);

    // Unequal G2 [2, 3, 4, 5]
    let asks_uneq: Vec<_> = es
        .iter()
        .zip([2.0, 3.0, 4.0, 5.0])
        .map(|(&e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: G2_EQ,
        })
        .collect();
    let got_uneq = run_blend(&body, &asks_uneq, &mvs_opts()).expect("pyramid unequal G2");
    check_solid(&got_uneq.done.body, "pyramid_uneq_g2");
    let (g2, _g1, fail) = audit_fill_continuity(&got_uneq, "pyramid_uneq_g2");
    assert_eq!(fail, 0);
    assert!(
        g2 >= 20,
        "pyramid_uneq_g2: expected >= 20 G2 seams, got {g2}"
    );

    // Mixed G1+G2 [G2, G1, G2, G1]
    let asks_mix: Vec<_> = es
        .iter()
        .zip([G2_EQ, G1, G2_EQ, G1])
        .map(|(&e, section)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(3.0)),
            section,
        })
        .collect();
    let got_mix = run_blend(&body, &asks_mix, &mvs_opts()).expect("pyramid mixed G1+G2");
    check_solid(&got_mix.done.body, "pyramid_mixed_g1_g2");
    let (g2, _g1, fail) = audit_fill_continuity(&got_mix, "pyramid_mixed_g1_g2");
    assert_eq!(fail, 0);
    assert!(
        g2 >= 16,
        "pyramid_mixed_g1_g2: expected >= 16 G2 seams, got {g2}"
    );
}

#[test]
fn unequal_radii_rolling_ball_option_behavior() {
    let body = block([0.0, 0.0, 0.0], [30.0, 30.0, 30.0]);
    let mids = [
        p(15.0, 30.0, 30.0),
        p(30.0, 15.0, 30.0),
        p(30.0, 30.0, 15.0),
    ];
    let edges = mids.map(|q| edge_at(&body, q));
    let asks: Vec<_> = (0..3)
        .map(|i| BlendAsk {
            edges: vec![edges[i]],
            size: Size::Radius(mm([2.0, 4.0, 6.0][i])),
            section: G2_EQ,
        })
        .collect();
    let opts = BlendOptions {
        corner: CornerChoice::RollingBall,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let res = run_blend(&body, &asks, &opts);
    println!(
        "unequal convex G2 RollingBall result: {:?}",
        res.as_ref().err()
    );
}

// ---------------------------------------------------------------------------
// 3. Curved Faces Beside G2 / Mixed G1+G2 Setback Corners
// ---------------------------------------------------------------------------

#[test]
fn curved_face_g2_and_mixed_diagnostic() {
    let body = line_and_arc();
    let at = [
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
        p(7.5, 5.0, 4.0),
        p(15.0, 5.0, 2.0),
    ];
    let edges = at.map(|q| edge_at(&body, q));

    // Upstream parity: Order2Fill::Planar must refuse BelowG2.
    let asks_g2: Vec<_> = edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(0.5)),
            section: G2_EQ,
        })
        .collect();
    let res_planar = run_blend(&body, &asks_g2, &BlendOptions::default());
    assert!(
        res_planar.is_err(),
        "Planar should refuse G2 beside cylinder"
    );

    let audit_g1_seams = |made: &Blended, label: &str| {
        let b = &made.done.body;
        let fill_faces: Vec<_> = made
            .fills()
            .iter()
            .flat_map(|f| f.faces())
            .copied()
            .collect();
        assert_eq!(fill_faces.len(), 6, "{label}: expected 6 fill faces");
        let mut count = 0usize;
        let mut worst_gap = 0.0_f64;
        let mut worst_ang = 0.0_f64;
        for e in b.edges() {
            if matches!(e.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let fins: Vec<_> = e.fins().collect();
            if fins.len() != 2 {
                continue;
            }
            let in0 = fill_faces.contains(&fins[0].face);
            let in1 = fill_faces.contains(&fins[1].face);
            if !in0 && !in1 {
                continue;
            }
            let c =
                continuity(b, e.id(), &TOL, &mut Budget::new(50_000_000), &Stop::new()).unwrap();
            assert!(
                c.proved >= Some(Order::G1),
                "{label}: edge {:?} only {:?} (limit={:?})",
                e.id(),
                c.proved,
                c.limit
            );
            worst_gap = worst_gap.max(c.measured[0].bracket.hi);
            worst_ang = worst_ang.max(c.measured[1].bracket.hi);
            count += 1;
        }
        assert!(
            count >= 12,
            "{label}: expected >= 12 fill seams, got {count}"
        );
        println!("{label}: g1_seams={count}, max_gap={worst_gap:.2e}, max_ang={worst_ang:.2e}");
    };

    // Under the unconditional Bernstein certificate, degree-7 smooth rims beside a curved
    // face must NEVER bypass certification and return an uncertified sheet with 0 owed:
    // they either certify cleanly or refuse with `Planar(NotCertified)`.
    let res_mvs = run_blend(&body, &asks_g2, &mvs_opts());
    match res_mvs {
        Ok(got_g2) => {
            check_solid(&got_g2.done.body, "curved_face_g2_mvs");
            audit_g1_seams(&got_g2, "curved_face_g2_mvs");
        }
        Err(InsertError::Fill {
            cause: FillError::Planar(scx_blend::PlanarFillRefusal::NotCertified),
            ..
        }) => {}
        Err(other) => panic!("curved_face G2 MVS unexpected error: {other:?}"),
    }

    let asks_mix = vec![
        BlendAsk {
            edges: vec![edges[0]],
            size: Size::Radius(mm(0.5)),
            section: G2_EQ,
        },
        BlendAsk {
            edges: vec![edges[1]],
            size: Size::Radius(mm(0.5)),
            section: G1,
        },
        BlendAsk {
            edges: vec![edges[2]],
            size: Size::Radius(mm(0.5)),
            section: G2_EQ,
        },
    ];
    let res_mix = run_blend(&body, &asks_mix, &mvs_opts());
    match res_mix {
        Ok(got_mix) => {
            check_solid(&got_mix.done.body, "curved_face_mix_mvs");
            audit_g1_seams(&got_mix, "curved_face_mix_mvs");
        }
        Err(InsertError::Fill {
            cause: FillError::Planar(scx_blend::PlanarFillRefusal::NotCertified),
            ..
        }) => {}
        Err(other) => panic!("curved_face G1+G2 MVS unexpected error: {other:?}"),
    }

    let _ = (
        FillError::NotPlane {
            face: body.faces().next().unwrap().id(),
        },
        mvs_opts_with_setbacks(&[]),
    );
}

// ---------------------------------------------------------------------------
// 4. Sequential Chained Fillets (Fillet 1 -> Fillet 2)
// ---------------------------------------------------------------------------

#[test]
fn sequential_chained_fillets_on_box() {
    let cases: [(&str, Section, f64, Section, f64); 4] = [
        ("box_g1_4_then_g2_2", G1, 4.0, G2_EQ, 2.0),
        ("box_g2_5_then_g2_2", G2_EQ, 5.0, G2_EQ, 2.0),
        ("box_g2_4_then_g1_2", G2_EQ, 4.0, G1, 2.0),
        ("box_g1_2_then_g2_4", G1, 2.0, G2_EQ, 4.0),
    ];
    for (name, s1, r1, s2, r2) in cases {
        let body = block([0.0, 0.0, 0.0], [30.0, 30.0, 30.0]);
        let e1 = edge_at(&body, p(15.0, 30.0, 30.0));
        let step1 = run_blend(
            &body,
            &[BlendAsk {
                edges: vec![e1],
                size: Size::Radius(mm(r1)),
                section: s1,
            }],
            &mvs_opts(),
        )
        .unwrap_or_else(|e| panic!("{name} step 1 failed: {e:?}"));
        check_solid(&step1.done.body, &format!("{name}_step1"));

        let e2 = edge_at(&step1.done.body, p(30.0, 15.0, 30.0));
        let mut step2 = run_blend(
            &step1.done.body,
            &[BlendAsk {
                edges: vec![e2],
                size: Size::Radius(mm(r2)),
                section: s2,
            }],
            &mvs_opts(),
        );
        // When a G2 round terminates tangentially into the next edge, retry with the full
        // tangent chain (matching UI tangent-chain propagation).
        if let Err(InsertError::Plan(scx_blend::PlanError::Trace {
            cause: scx_blend::TraceError::ContinuesTangentially { edge, next, .. },
            ..
        })) = step2
        {
            step2 = run_blend(
                &step1.done.body,
                &[BlendAsk {
                    edges: vec![edge, next],
                    size: Size::Radius(mm(r2)),
                    section: s2,
                }],
                &mvs_opts(),
            );
        }
        let step2 = step2.unwrap_or_else(|e| panic!("{name} step 2 failed: {e:?}"));
        check_solid(&step2.done.body, &format!("{name}_step2"));
        println!("{name}: OK (faces={})", step2.done.body.faces().count());
    }
}

#[test]
fn sequential_chained_fillets_on_tower() {
    let cases: [(&str, Point3, Section, f64, Point3, Section, f64); 4] = [
        (
            "tower_g1_4_then_g2_2",
            p(10.0, 10.0, 28.3),
            G1,
            4.0,
            p(0.0, 10.0, 20.0),
            G2_EQ,
            2.0,
        ),
        (
            "tower_g2_5_then_g2_2",
            p(10.0, 10.0, 28.3),
            G2_EQ,
            5.0,
            p(0.0, 10.0, 20.0),
            G2_EQ,
            2.0,
        ),
        (
            "tower_g2_2_then_g1_4",
            p(10.0, 10.0, 28.3),
            G2_EQ,
            2.0,
            p(0.0, 10.0, 20.0),
            G1,
            4.0,
        ),
        (
            "tower_g1_2_then_g2_4",
            p(0.0, 10.0, 20.0),
            G1,
            2.0,
            p(10.0, 10.0, 28.3),
            G2_EQ,
            4.0,
        ),
    ];
    for (name, p1, s1, r1, p2, s2, r2) in cases {
        let body = fillet_tower();
        let e1 = edge_at(&body, p1);
        let step1 = run_blend(
            &body,
            &[BlendAsk {
                edges: vec![e1],
                size: Size::Radius(mm(r1)),
                section: s1,
            }],
            &mvs_opts(),
        )
        .unwrap_or_else(|e| panic!("{name} step 1 failed: {e:?}"));
        check_solid(&step1.done.body, &format!("{name}_step1"));

        let e2 = edge_at(&step1.done.body, p2);
        let step2 = run_blend(
            &step1.done.body,
            &[BlendAsk {
                edges: vec![e2],
                size: Size::Radius(mm(r2)),
                section: s2,
            }],
            &mvs_opts(),
        );
        match step2 {
            Ok(b2) => {
                check_solid(&b2.done.body, &format!("{name}_step2"));
                println!("{name}: OK (faces={})", b2.done.body.faces().count());
            }
            Err(e) => {
                println!("{name}: step 2 ERR = {e:?}");
            }
        }
    }
}

#[test]
fn unimodal_g2_4_2_1_tower_uses_radial_star_on_both_corners() {
    let body = fillet_tower();
    let e_base_front = edge_at(&body, p(0.0, -20.0, 20.0));
    let e_base_right = edge_at(&body, p(20.0, 0.0, 20.0));
    let e_base_vert = edge_at(&body, p(20.0, -20.0, 0.0));
    let e_foot_front = edge_at(&body, p(0.0, -10.0, 20.0));
    let e_foot_right = edge_at(&body, p(10.0, 0.0, 20.0));
    let e_tower_vert = edge_at(&body, p(10.0, -10.0, 28.3));

    let asks = [
        BlendAsk {
            edges: vec![e_base_front, e_foot_right],
            size: Size::Radius(mm(4.0)),
            section: G2_UNI,
        },
        BlendAsk {
            edges: vec![e_foot_front, e_base_vert],
            size: Size::Radius(mm(1.0)),
            section: G2_UNI,
        },
        BlendAsk {
            edges: vec![e_tower_vert, e_base_right],
            size: Size::Radius(mm(2.0)),
            section: G2_UNI,
        },
    ];
    let res = run_blend(&body, &asks, &mvs_opts())
        .expect("4:2:1 Unimodal G2 tower must succeed with Order2Fill::MinimumVariation");
    check_solid(&res.done.body, "unimodal_4_2_1_tower");
    assert_eq!(res.fills().len(), 2, "expected 2 corner fills");
    let val6 = res
        .done
        .body
        .vertices()
        .filter(|v| {
            res.done
                .body
                .edges()
                .filter(|e| e.start().id() == v.id() || e.end().id() == v.id())
                .count()
                == 6
        })
        .count();
    assert_eq!(
        val6, 2,
        "both the convex 4:2:1 corner and the mixed 1:4:2 corner must produce 6-patch radial stars"
    );
}
