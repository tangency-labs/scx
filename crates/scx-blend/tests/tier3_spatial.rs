// Written for solidcorex. Apache-2.0.
//! Focused integration tests for read-only Tier-3 spatial search (`scx_blend::tier3`),
//! certified NURBS Bézier control-net proxy bounds, oracle determinism (`CpuSpatialOracle`,
//! `ExecutorSpatialOracle`, scrambled oracle), budget/cancellation enforcement, and all 18
//! PR #4447 review regression cases.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_algo::executor::{Executor, Serial};
use scx_algo::spatial::{
    AnalyticKind, CandidateSitePair, CpuSpatialOracle, ExecutorSpatialOracle, OracleQuery,
    SiteRole, SpatialBandSnapshot, SpatialError, SpatialSiteOracle,
};
use scx_blend::tier3::gear1::{point_to_segment_distance, segment_to_segment_distance};
use scx_blend::tier3::{
    FootprintRange, Gear1Flag, Gear1Verdict, PlanVerdict, UndecidedReason, UnreadFact,
    UnreadReason, build_tier3_scene, check_gear1, diagnose_tier3,
};
use scx_blend::{BlendAsk, Chamfer, EdgeLaw, InsertError, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, block, cone, cylinder, extrude, sphere, torus};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, LawRound, LeadIn, Measure, Section, SmoothOrder};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(
        &doc,
        &settings,
        &mut Scratch::new(),
        &Stop::new(),
        &NoTrace,
    ))
}

fn transform_body(body: &Brep, xform: &Affine) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut edit = body.edit();
    edit.transform(xform, &doc).unwrap();
    edit.finish(&doc).unwrap().0
}

fn double_turn() -> Affine {
    let r1 = Affine::rotation(Point3::new(3.0, -2.0, 5.0), Vec3::new(0.6, 0.8, 0.0), 0.53).unwrap();
    let r2 = Affine::rotation(Point3::new(-1.0, 4.0, 2.0), Vec3::new(0.0, 0.6, 0.8), 0.71).unwrap();
    r2 * r1
}

struct SkippingExecutor;
impl Executor for SkippingExecutor {
    fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
        for i in 1..n {
            f(i);
        }
    }
}

fn edge_near(body: &Brep, target: Point3, tol: f64) -> EdgeId {
    let mut best: Option<(EdgeId, f64)> = None;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let mid = curve.point(interval.mid());
        let d = mid.distance(target);
        if d <= tol && best.is_none_or(|(_, bd)| d < bd) {
            best = Some((e.id(), d));
        }
    }
    best.unwrap().0
}

fn point_to_triangle_distance(p: Point3, a: Point3, b: Point3, c: Point3) -> f64 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return p.distance(a);
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return p.distance(b);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return p.distance(a + ab * v);
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return p.distance(c);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return p.distance(a + ac * w);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return p.distance(b + (c - b) * w);
    }
    let denom = va + vb + vc;
    if denom.abs() <= 1.0e-18 {
        return p.distance(a).min(p.distance(b)).min(p.distance(c));
    }
    let v = vb / denom;
    let w = vc / denom;
    p.distance(a + ab * v + ac * w)
}

fn polygon_extrude(pts: &[Point2], height: f64) -> Brep {
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::Line {
            start: *pts.get(i).unwrap(),
            end: *pts.get((i + 1) % pts.len()).unwrap(),
        })
        .collect();
    let reg = Region::new(segs, Vec::new(), Document::default().resolution()).unwrap();
    under(Proofs::Prove, |cx| {
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(height)),
            cx,
        )
        .unwrap()
        .body
    })
}

/// Wrapper oracle that reverses and scrambles candidate output order (simulating GPU atomic
/// append non-determinism) to prove `canonicalize_candidates` yields identical plans.
struct ScrambledOracle;

impl SpatialSiteOracle for ScrambledOracle {
    fn query_candidates(
        &self,
        snapshot: &SpatialBandSnapshot,
        query: &OracleQuery,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CandidateSitePair>, SpatialError> {
        let mut out = CpuSpatialOracle.query_candidates(snapshot, query, budget, stop)?;
        out.reverse();
        if out.len() >= 3 {
            let n = out.len();
            out.rotate_left(n / 2);
        }
        Ok(out)
    }
}

#[test]
fn gear1_fast_path_clears_clean_block_and_skips_snapshot() {
    let body = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(40.0),
                Length::from_mm(30.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let top_front = edge_near(&body, Point3::new(20.0, 0.0, 20.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![top_front],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        diag.gear1.is_clear(),
        "clean 40x30x20 block with r=3 must clear Gear 1"
    );
    assert!(diag.scene.is_none());
    assert!(diag.candidates.is_empty());
    assert!(diag.refined.cliff_hold_lines.is_empty());
    assert!(diag.refined.foreign_obstructions.is_empty());
}

#[test]
fn certified_nurbs_hull_proxy_bounds_enclose_surface() {
    let segs = vec![
        Segment::Ellipse {
            centre: Point2::ORIGIN,
            major: Vec2::new(10.0, 0.0),
            ratio: 0.4,
            start: Point2::new(10.0, 0.0),
            end: Point2::new(-10.0, 0.0),
            sense: Sense::Forward,
        },
        Segment::Ellipse {
            centre: Point2::ORIGIN,
            major: Vec2::new(10.0, 0.0),
            ratio: 0.4,
            start: Point2::new(-10.0, 0.0),
            end: Point2::new(10.0, 0.0),
            sense: Sense::Forward,
        },
    ];
    let reg = Region::new(segs, Vec::new(), Document::default().resolution()).unwrap();
    let body = under(Proofs::Prove, |cx| {
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
            cx,
        )
        .unwrap()
        .body
    });

    let nurbs_fids: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert!(
        !nurbs_fids.is_empty(),
        "extruded elliptical cylinder must contain NURBS wall faces"
    );

    let top_edge = body
        .edges()
        .find(|e| e.middle().is_some_and(|m| (m.z - 2.0).abs() < 1.0e-3))
        .unwrap()
        .id();
    let asks = vec![BlendAsk {
        edges: vec![top_edge],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Circle,
    }];
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let verdict = check_gear1(&body, &asks, &mut budget, &stop).unwrap();
    let Gear1Verdict::Escalate { edges, .. } = verdict else {
        panic!("expected escalation for r=3 on height-2 elliptical NURBS wall");
    };
    let scene = build_tier3_scene(&body, &edges, &mut budget, &stop).unwrap();
    assert!(budget.used() > 0, "snapshot build must charge budget");

    let mut checked_faces = 0_usize;
    for &fid in &nurbs_fids {
        let face = body.face(fid).unwrap();
        let tris: Vec<_> = scene
            .snapshot
            .tris
            .iter()
            .filter(|t| t.entity_raw == fid.raw())
            .collect();
        if tris.is_empty() {
            continue;
        }
        checked_faces += 1;
        let uv_box = face.uv_box().unwrap();
        let u0 = uv_box.min().x;
        let u1 = uv_box.max().x;
        let v0 = uv_box.min().y;
        let v1 = uv_box.max().y;
        for iu in 0..=8_u32 {
            let u = u0 + (u1 - u0) * (f64::from(iu) / 8.0);
            for iv in 0..=6_u32 {
                let v = v0 + (v1 - v0) * (f64::from(iv) / 6.0);
                let pt = face.surface().point(Point2::new(u, v));
                let enclosed = tris.iter().any(|tri| {
                    let a = Point3::new(
                        f64::from(tri.v0[0]),
                        f64::from(tri.v0[1]),
                        f64::from(tri.v0[2]),
                    );
                    let b = Point3::new(
                        f64::from(tri.v1[0]),
                        f64::from(tri.v1[1]),
                        f64::from(tri.v1[2]),
                    );
                    let c = Point3::new(
                        f64::from(tri.v2[0]),
                        f64::from(tri.v2[1]),
                        f64::from(tri.v2[2]),
                    );
                    point_to_triangle_distance(pt, a, b, c) <= f64::from(tri.chord_margin) + 1.0e-5
                });
                assert!(
                    enclosed,
                    "NURBS point {pt:?} at ({u:.3}, {v:.3}) must lie within certified proxy hull bound"
                );
            }
        }
    }
    assert!(
        checked_faces > 0,
        "expected at least one NURBS face with certified proxy triangles"
    );

    // Point 11: verify curved non-circle hold-line edge primitives in the snapshot carry
    // mathematically certified enclosure bounds (`dist(C(t), seg) <= sag`).
    let mut checked_curved_edges = 0_usize;
    for (&eid, &site_id) in &scene.edge_sites {
        let ev = body.edge(eid).unwrap();
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            continue;
        };
        if matches!(
            curve,
            scx_curve::Curve::Line(_) | scx_curve::Curve::Circle(_)
        ) {
            continue;
        }
        let segs: Vec<_> = scene
            .snapshot
            .primitives
            .iter()
            .filter(|pr| pr.site_id == site_id && pr.kind == AnalyticKind::LineSeg.as_raw())
            .collect();
        assert!(
            !segs.is_empty(),
            "curved hold-line edge must emit certified LineSeg primitives"
        );
        checked_curved_edges += 1;
        for k in 0..=64_u32 {
            let t = interval.min() + (interval.max() - interval.min()) * (f64::from(k) / 64.0);
            let p = curve.point(t);
            let enclosed = segs.iter().any(|pr| {
                let a = Point3::new(f64::from(pr.a[0]), f64::from(pr.a[1]), f64::from(pr.a[2]));
                let b = Point3::new(f64::from(pr.b[0]), f64::from(pr.b[1]), f64::from(pr.b[2]));
                point_to_segment_distance(p, a, b) <= f64::from(pr.c[0]) + 1.0e-5
            });
            assert!(
                enclosed,
                "curved hold-line point {p:?} at t={t:.4} exceeded certified segment enclosure bound"
            );
        }
    }
    assert!(
        checked_curved_edges > 0,
        "expected at least one curved (ellipse/NURBS) hold-line edge checked"
    );
}

#[test]
fn cliff_and_foreign_detection_is_deterministic_across_oracles() {
    let plate_with_posts = under(Proofs::Prove, |cx| {
        let ax = Vec3::new(0.8, 0.6, 0.0);
        let frame = Frame::from_axes(Point3::ORIGIN, ax, Vec3::Z).unwrap();
        let ay = Vec3::Z.cross(ax);
        let plate = block(
            &frame,
            [
                Length::from_mm(40.0),
                Length::from_mm(20.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let post_origin = Point3::ORIGIN + ax * 10.0 + ay * 5.0 + Vec3::Z * 10.0;
        let post_frame = Frame::from_axes(post_origin, ax, Vec3::Z).unwrap();
        let post = cylinder(&post_frame, Length::from_mm(3.0), Length::from_mm(8.0), cx)
            .unwrap()
            .body;
        let with_post = boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body;
        let cone_origin = Point3::ORIGIN + ax * 30.0 + ay * 5.0 + Vec3::Z * 10.0;
        let cone_frame = Frame::from_axes(cone_origin, ax, Vec3::Z).unwrap();
        let tapered = cone(
            &cone_frame,
            [Length::from_mm(3.5), Length::from_mm(1.5)],
            Length::from_mm(8.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&with_post, &tapered, BooleanOp::Union, cx)
            .unwrap()
            .body
    });

    let ax = Vec3::new(0.8, 0.6, 0.0);
    let edge = edge_near(
        &plate_with_posts,
        Point3::ORIGIN + ax * 20.0 + Vec3::Z * 10.0,
        0.2,
    );
    let asks = vec![BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];

    let d_cpu = under(Proofs::Prove, |cx| {
        diagnose_tier3(&plate_with_posts, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    let exec_oracle = ExecutorSpatialOracle::new(&Serial);
    let d_exec = under(Proofs::Prove, |cx| {
        diagnose_tier3(&plate_with_posts, &asks, &exec_oracle, cx)
    })
    .unwrap();
    let d_scrambled = under(Proofs::Prove, |cx| {
        diagnose_tier3(&plate_with_posts, &asks, &ScrambledOracle, cx)
    })
    .unwrap();

    assert!(
        !d_cpu.gear1.is_clear(),
        "posts within r=4 must escalate Gear 1"
    );
    assert!(
        d_cpu.refined.foreign_obstructions.len() >= 2,
        "must detect both cylindrical post and tapered cone on rotated frame, got {:?}",
        d_cpu.refined.foreign_obstructions
    );
    assert_eq!(d_cpu.candidates, d_exec.candidates);
    assert_eq!(d_cpu.candidates, d_scrambled.candidates);
    assert_eq!(
        d_cpu.refined.foreign_obstructions,
        d_exec.refined.foreign_obstructions
    );
    assert_eq!(
        d_cpu.refined.foreign_obstructions,
        d_scrambled.refined.foreign_obstructions
    );

    // Narrow 30 x 3 x 12 bar rotated along (0.8, 0.6) with r=4 must detect Mode B cliff.
    let bar = under(Proofs::Prove, |cx| {
        let frame = Frame::from_axes(Point3::ORIGIN, ax, Vec3::Z).unwrap();
        block(
            &frame,
            [
                Length::from_mm(30.0),
                Length::from_mm(3.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let bar_edge = edge_near(&bar, Point3::ORIGIN + ax * 15.0 + Vec3::Z * 12.0, 0.2);
    let bar_asks = vec![BlendAsk {
        edges: vec![bar_edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let b_cpu = under(Proofs::Prove, |cx| {
        diagnose_tier3(&bar, &bar_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    let b_scr = under(Proofs::Prove, |cx| {
        diagnose_tier3(&bar, &bar_asks, &ScrambledOracle, cx)
    })
    .unwrap();
    assert_eq!(b_cpu.refined.cliff_hold_lines.len(), 1);
    assert_eq!(
        b_cpu.refined.cliff_hold_lines[0].stations.len(),
        b_scr.refined.cliff_hold_lines[0].stations.len()
    );
    assert_eq!(b_cpu.candidates, b_scr.candidates);
}

#[test]
fn colliding_rib_vs_tangent_full_round_and_stop_cancellation() {
    let rib = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(10.0),
                Length::from_mm(15.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let e0 = edge_near(&rib, Point3::new(15.0, 0.0, 15.0), 0.1);
    let e1 = edge_near(&rib, Point3::new(15.0, 10.0, 15.0), 0.1);

    let colliding = vec![BlendAsk {
        edges: vec![e0, e1],
        size: Size::Radius(Length::from_mm(6.0)),
        section: Section::Circle,
    }];
    let d_col = under(Proofs::Prove, |cx| {
        diagnose_tier3(&rib, &colliding, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert_eq!(
        d_col.refined.colliding_ribs.len(),
        1,
        "2*r=12 > width=10 must detect colliding rib"
    );

    let tangent = vec![BlendAsk {
        edges: vec![e0, e1],
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    }];
    let d_tan = under(Proofs::Prove, |cx| {
        diagnose_tier3(&rib, &tangent, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        d_tan.refined.colliding_ribs.is_empty(),
        "exact tangent full-round (2*r == width) must not false-positive as colliding rib"
    );

    // Pre-triggered Stop must return InsertError::Stopped immediately.
    let doc = Document::default();
    let settings = Settings::default();
    let stop = Stop::new();
    stop.set();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let stopped = diagnose_tier3(&rib, &colliding, &CpuSpatialOracle, &mut cx);
    assert!(matches!(stopped, Err(InsertError::Stopped)));
}

#[test]
fn review_pt1_hole_between_sample_points_axis_and_double_turned() {
    // PR #4447 Review Point 1: Block 100 x 20 x 10, top edge of length 100 rounded r = 4,
    // hole of radius 0.5 through top centered 3 from edge and 6.25 from end (dead-center
    // between 9-sample stations 0 and 12.5). Must escalate Gear 1 and detect the hole wall
    // both axis-aligned and double-turned about two axes.
    let base = under(Proofs::Prove, |cx| {
        let blk = block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(20.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let hole_frame = Frame::from_axes(Point3::new(6.25, 3.0, -1.0), Vec3::X, Vec3::Z).unwrap();
        let hole = cylinder(&hole_frame, Length::from_mm(0.5), Length::from_mm(12.0), cx)
            .unwrap()
            .body;
        boolean(&blk, &hole, BooleanOp::Subtract, cx).unwrap().body
    });

    let turn = double_turn();
    for (label, body, target) in [
        ("axis_aligned", base.clone(), Point3::new(50.0, 0.0, 10.0)),
        (
            "double_turned",
            transform_body(&base, &turn),
            turn.apply(Point3::new(50.0, 0.0, 10.0)),
        ),
    ] {
        let edge = edge_near(&body, target, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            !diag.gear1.is_clear(),
            "{label}: hole at (6.25, 3) inside r=4 strip must NOT clear Gear 1"
        );
        assert!(
            !diag.refined.foreign_obstructions.is_empty(),
            "{label}: hole wall at (6.25, 3) must be reported in foreign_obstructions"
        );
    }
}

#[test]
fn review_pt2_three_sided_face_escalates_gear1() {
    // PR #4447 Review Point 2: Triangular prism (0,0), (20,0), (10,5), height 30;
    // long top edge rounded r = 8 (top face is only 5 deep, every other edge shares a corner).
    let prism = polygon_extrude(
        &[
            Point2::new(0.0, 0.0),
            Point2::new(20.0, 0.0),
            Point2::new(10.0, 5.0),
        ],
        30.0,
    );
    let long_top = edge_near(&prism, Point3::new(10.0, 0.0, 30.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![long_top],
        size: Size::Radius(Length::from_mm(8.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&prism, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag.gear1.is_clear(),
        "3-sided face of depth 5 with r=8 must NOT clear Gear 1"
    );
    assert!(
        diag.gear1
            .flags()
            .iter()
            .any(|f| matches!(f, Gear1Flag::BoundaryOverflow { .. })),
        "expected BoundaryOverflow flag on 3-sided face, got {:?}",
        diag.gear1.flags()
    );
}

#[test]
fn review_pt3_chamfer_at_obtuse_150_deg_edge_escalates() {
    // PR #4447 Review Point 3: Two faces meeting at 150 degrees (interior angle 5*PI/6),
    // one face 4 mm wide, equal chamfer of 5 mm. Setback along the 4-wide face is 5 mm (> 4 mm),
    // NOT 5 / tan(75 deg) = 1.34 mm!
    let ang = 30.0_f64.to_radians();
    // Edge at (0,0) between segment along +X (width 4) and segment tilted 150 deg inside:
    // vector (-cos 30, sin 30) gives interior angle 150 deg with (+1, 0).
    let p_a = Point2::new(4.0, 0.0);
    let p_b = Point2::new(0.0, 0.0);
    let p_c = Point2::new(-20.0 * ang.cos(), 20.0 * ang.sin());
    let p_d = Point2::new(-20.0 * ang.cos(), 20.0 * ang.sin() + 15.0);
    let p_e = Point2::new(4.0, 20.0 * ang.sin() + 15.0);
    let body = polygon_extrude(&[p_b, p_a, p_e, p_d, p_c], 25.0);

    let obtuse_edge = edge_near(&body, Point3::new(0.0, 0.0, 12.5), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![obtuse_edge],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(5.0))),
        section: Section::Chord,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag.gear1.is_clear(),
        "equal chamfer of 5 on 150-deg edge beside 4-wide face must NOT clear Gear 1"
    );
    assert!(
        !diag.refined.cliff_hold_lines.is_empty(),
        "expected cliff detection on 4-wide face beside obtuse chamfer, got {:?}",
        diag.refined
    );
}

#[test]
fn review_pt4_multi_piece_far_edge_subdivided_into_three() {
    // PR #4447 Review Point 4: Wall 30 x 3 x 12, long top edge rounded r = 4, middle third of
    // far side stands out by 0.2 so far edge is 3 edges of length 10 each.
    let body = polygon_extrude(
        &[
            Point2::new(0.0, 0.0),
            Point2::new(30.0, 0.0),
            Point2::new(30.0, 3.0),
            Point2::new(20.0, 3.0),
            Point2::new(20.0, 3.2),
            Point2::new(10.0, 3.2),
            Point2::new(10.0, 3.0),
            Point2::new(0.0, 3.0),
        ],
        12.0,
    );
    let long_top = edge_near(&body, Point3::new(15.0, 0.0, 12.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![long_top],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(!diag.gear1.is_clear());
    assert_eq!(
        diag.refined.cliff_hold_lines.len(),
        3,
        "all 3 far-edge pieces of length 10 must be reported as cliff hold-lines, got {:?}",
        diag.refined.cliff_hold_lines
    );
    assert!(
        diag.refined.collapsed_faces.is_empty(),
        "3 mm wide top face must not be misclassified as collapsed"
    );
}

#[test]
fn review_pt5_spline_wall_turned_off_axes() {
    // PR #4447 Review Point 5: Wall 30 x 3 x 12 converted to NURBS/spline faces, turned about
    // two axes, long top edge r = 4. Must produce a CliffHoldLineEvent and NO CollapsedFaceEvent.
    let wall = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(3.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let nurbs_wall = scx_bodyq::nurbs_twin(&wall, &[]).unwrap().body;
    let turn = double_turn();
    let turned = transform_body(&nurbs_wall, &turn);
    let edge = edge_near(&turned, turn.apply(Point3::new(15.0, 0.0, 12.0)), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&turned, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(!diag.gear1.is_clear());
    assert_eq!(
        diag.refined.cliff_hold_lines.len(),
        1,
        "double-turned NURBS wall must detect 1 CliffHoldLineEvent, got {:?}",
        diag.refined
    );
    assert!(
        diag.refined.cliff_hold_lines[0].stations.len() >= 2,
        "NURBS wall must converge hold-line stations"
    );
    assert!(
        diag.refined.collapsed_faces.is_empty(),
        "3 mm NURBS wall must NOT emit CollapsedFaceEvent"
    );
    assert!(diag.refined.unsolved_cliffs.is_empty());
}

#[test]
fn review_pt6_and_pt12_narrowing_strip_and_ball_center_normal_plane() {
    // PR #4447 Review Points 6 & 12: Narrowing strip 1 wide at x=0 -> 2 wide at x=20 (exact
    // 1-in-20 slope!), height 12, long front top edge rounded r = 4.
    // Must:
    //  - emit ZERO CollapsedFaceEvents (width is 1..2 mm >> resolution)
    //  - emit 1 CliffHoldLineEvent with solved stations
    //  - satisfy |(C - E(t)) · E'(t)| < 1e-9 on EVERY station (ball center in cliff normal plane,
    //    NOT contact point P_kept, which would be off by ~0.2 mm on a 1-in-20 slope at r = 4!).
    let strip = polygon_extrude(
        &[
            Point2::new(0.0, 0.0),
            Point2::new(20.0, 0.0),
            Point2::new(20.0, 2.0),
            Point2::new(0.0, 1.0),
        ],
        12.0,
    );
    let front_top = edge_near(&strip, Point3::new(10.0, 0.0, 12.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![front_top],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&strip, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(!diag.gear1.is_clear());
    assert!(
        diag.refined.collapsed_faces.is_empty(),
        "1..2 mm narrowing strip must NEVER be misclassified as CollapsedFaceEvent"
    );
    assert_eq!(
        diag.refined.cliff_hold_lines.len(),
        1,
        "expected 1 CliffHoldLineEvent on narrowing strip, got {:?}",
        diag.refined
    );

    let ev = &diag.refined.cliff_hold_lines[0];
    assert!(ev.stations.len() >= 2);
    let t_cliff = Vec3::new(20.0, 1.0, 0.0);
    let t_len = t_cliff.length();
    let t_unit = Vec3::new(t_cliff.x / t_len, t_cliff.y / t_len, 0.0);
    for (idx, st) in ev.stations.iter().enumerate() {
        let normal_plane_err = (st.center - st.cliff_point).dot(t_unit).abs();
        assert!(
            normal_plane_err < 1.0e-9,
            "station {idx}: ball center must lie in cliff normal plane, got |(C - E) · E'| = {normal_plane_err:e}"
        );
        let r_kept = (st.center - st.kept_point).length();
        let r_cliff = (st.center - st.cliff_point).length();
        assert!(
            (r_kept - 4.0).abs() < 1.0e-9 && (r_cliff - 4.0).abs() < 1.0e-9,
            "station {idx}: expected r=4, got r_kept={r_kept}, r_cliff={r_cliff}"
        );
    }
}

#[test]
fn review_pt7_pt8_pt9_executor_budget_and_unread_facts() {
    // Point 8: Budget = 0 on a clean block must return Err(InsertError::Exhausted), NEVER Clear!
    let clean = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(40.0),
                Length::from_mm(30.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let top_front = edge_near(&clean, Point3::new(20.0, 0.0, 20.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![top_front],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let zero_budget = Settings::new().with_budget(0);
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &zero_budget, &mut scratch, &stop, &NoTrace);
    let res_zero = diagnose_tier3(&clean, &asks, &CpuSpatialOracle, &mut cx);
    assert!(
        matches!(res_zero, Err(InsertError::Exhausted(_))),
        "clean block with budget=0 must return Err(Exhausted), got {res_zero:?}"
    );

    // Point 7: Executor skipping items must fail explicitly inside diagnose_tier3 (not return 0 candidates).
    let narrow = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(3.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let n_edge = edge_near(&narrow, Point3::new(15.0, 0.0, 12.0), 0.1);
    let n_asks = vec![BlendAsk {
        edges: vec![n_edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let broken_oracle = ExecutorSpatialOracle::new(&SkippingExecutor);
    let res_broken = under(Proofs::Prove, |cx| {
        diagnose_tier3(&narrow, &n_asks, &broken_oracle, cx)
    });
    let err_broken = res_broken.expect_err("skipped executor items must fail explicitly");
    assert_eq!(err_broken, InsertError::ExecutorIncomplete);
    assert_eq!(err_broken.name(), "blend_executor_incomplete");

    // Point 9: Unreadable/missing edge ID escalates with explicit UnreadFact (never returns Clear).
    let missing_edge = EdgeId::from_raw(999_999);
    let bad_asks = vec![BlendAsk {
        edges: vec![missing_edge],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let diag_bad = under(Proofs::Prove, |cx| {
        diagnose_tier3(&clean, &bad_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(!diag_bad.gear1.is_clear());
    assert!(diag_bad.refined.unread_facts.contains(&UnreadFact::Edge {
        edge: missing_edge,
        reason: UnreadReason::MissingEdge,
    }));

    // Review Point 18: diagnose_tier3 must report all spent work via cx.scratch.note_charged(...).
    for (label, body_ref, asks_ref) in [("clear", &clean, &asks), ("escalated", &narrow, &n_asks)] {
        let mut scratch_work = Scratch::new();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let mut cx_work = Cx::new(&doc, &settings, &mut scratch_work, &stop, &NoTrace);
        let _ = diagnose_tier3(body_ref, asks_ref, &CpuSpatialOracle, &mut cx_work).unwrap();
        assert!(
            scratch_work.charged() > 0,
            "{label}: diagnose_tier3 must report spent work via scratch.note_charged, got 0"
        );
    }
}

#[test]
fn review_pt10_smooth_face_chain_exceeds_8_hops() {
    // PR #4447 Review Point 10: Build a 12-strip smooth (G1) tangent chain (11 smooth hops > 8)
    // using 12 coplanar/tangent linear segments along the top profile of an extruded slab, and
    // verify `build_tier3_scene` discovers all >8 smooth continuation faces without truncating at 8.
    let n_strips = 12_usize;
    let strip_w = 1.0_f64;
    let mut segs: Vec<Segment> = Vec::new();
    // Bottom edge along y = 0 from x = 0 to x = n_strips
    segs.push(Segment::Line {
        start: Point2::new(0.0, 0.0),
        end: Point2::new(n_strips as f64 * strip_w, 0.0),
    });
    // Right upright edge
    segs.push(Segment::Line {
        start: Point2::new(n_strips as f64 * strip_w, 0.0),
        end: Point2::new(n_strips as f64 * strip_w, 6.0),
    });
    // Top face broken into 12 tangent G1 collinear/gently-curved arc strips (each turning 1 deg,
    // strictly within SMOOTH_G1_ANGLE_RAD ~ 2 deg, so B-Rep keeps 12 distinct faces joined smoothly).
    let mut cur = Point2::new(n_strips as f64 * strip_w, 6.0);
    let step_angle = 0.01_f64; // ~0.57 deg (< 2 deg G1 threshold)
    let mut heading = PI; // pointing along -X
    for _ in 0..n_strips {
        let next = Point2::new(
            cur.x + strip_w * heading.cos(),
            cur.y + strip_w * heading.sin(),
        );
        segs.push(Segment::Line {
            start: cur,
            end: next,
        });
        cur = next;
        heading += step_angle;
    }
    // Left upright edge closing back to (0, 0)
    segs.push(Segment::Line {
        start: cur,
        end: Point2::new(0.0, 0.0),
    });
    let reg = Region::new(segs, Vec::new(), Document::default().resolution()).unwrap();
    let body = under(Proofs::Prove, |cx| {
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
            cx,
        )
        .unwrap()
        .body
    });

    // Pick the sharp edge between the right upright face (x = 12, y in [0, 6]) and the first
    // top strip (strip_w = 1.0), rounded r = 10.0 so the rail marches across all 12 strips!
    let right_top = edge_near(
        &body,
        Point3::new(n_strips as f64 * strip_w, 6.0, 10.0),
        0.1,
    );
    let asks = vec![BlendAsk {
        edges: vec![right_top],
        size: Size::Radius(Length::from_mm(10.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    let scene = diag
        .scene
        .expect("expected escalation on 12-strip smooth chain");
    let max_hops = scene
        .smooth_groups
        .iter()
        .map(|g| g.continuations.len())
        .max()
        .unwrap_or(0);
    assert!(
        max_hops >= 11,
        "expected all 11 smooth continuation hops (> old cap of 8), got {max_hops}"
    );
    // Verify snapshot keeps smooth continuations with role SmoothContinuation.
    let cont_count = scene
        .snapshot
        .sites
        .iter()
        .filter(|s| s.site_role() == Some(SiteRole::SmoothContinuation))
        .count();
    assert!(
        cont_count >= 11,
        "expected >= 11 SmoothContinuation sites in snapshot, got {cont_count}"
    );
}

#[test]
fn review_pt13_seam_invariant_obstacle_clearance_all_nine_seams() {
    // PR #4447 Review Point 13: Plate 100 x 40 x 10, long top edge rounded with r = 6.0 and r = 5.1,
    // round post of radius 3 whose foot is exactly 5.000 mm from the edge (center at y = 8.0),
    // tested across 9 seam angles including 0, pi/2, pi, 3pi/2, 0.6131, 1.226, 1.9 rad.
    // Clearance must be 5.000 mm (within 1e-6) at EVERY seam angle and detected at BOTH r=6.0 and r=5.1!
    let plate = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(40.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let seams = [
        0.0_f64,
        0.5 * PI,
        PI,
        1.5 * PI,
        0.6131,
        1.226,
        1.9,
        2.5,
        5.1,
    ];
    for &seam in &seams {
        let seam_x = Vec3::new(seam.cos(), seam.sin(), 0.0);
        let body = under(Proofs::Prove, |cx| {
            let post_frame =
                Frame::from_axes(Point3::new(50.0, 8.0, 10.0), seam_x, Vec3::Z).unwrap();
            let post = cylinder(&post_frame, Length::from_mm(3.0), Length::from_mm(10.0), cx)
                .unwrap()
                .body;
            boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
        });
        let edge = edge_near(&body, Point3::new(50.0, 0.0, 10.0), 0.1);
        for r_mm in [6.0_f64, 5.1_f64] {
            let asks = vec![BlendAsk {
                edges: vec![edge],
                size: Size::Radius(Length::from_mm(r_mm)),
                section: Section::Circle,
            }];
            let diag = under(Proofs::Prove, |cx| {
                diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                !diag.gear1.is_clear(),
                "seam={seam:.4}, r={r_mm}: post at 5.000 mm must NOT clear Gear 1"
            );
            let cyl_obs = diag
                .refined
                .foreign_obstructions
                .iter()
                .find(|obs| {
                    body.face(obs.obstacle_face)
                        .is_some_and(|f| matches!(f.surface(), Surface::Cylinder(_)))
                })
                .unwrap_or_else(|| {
                    panic!(
                        "seam={seam:.4}, r={r_mm}: cylindrical post must be reported in foreign_obstructions, got {:?}",
                        diag.refined.foreign_obstructions
                    )
                });
            assert!(
                (cyl_obs.clearance - 5.0).abs() < 1.0e-6,
                "seam={seam:.4}, r={r_mm}: expected seam-invariant clearance 5.000, got {:.6}",
                cyl_obs.clearance
            );
            assert!(
                diag.refined.undecided.is_empty(),
                "seam={seam:.4}, r={r_mm}: confirmed round-post obstruction must NOT also emit spurious UndecidedEvent, got {:?}",
                diag.refined.undecided
            );
        }
    }

    // Review Point 17: A flat planar wall (comb tooth / boss side) at y = 5.000 mm must also
    // report exact 5.000 mm clearance (never overestimated by boundary sampling) at BOTH
    // r = 6.0 and r = 5.1, axis-aligned AND double-turned off axes.
    let flat_wall_body = under(Proofs::Prove, |cx| {
        let wall_frame = Frame::from_axes(Point3::new(40.0, 5.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let wall = block(
            &wall_frame,
            [
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&plate, &wall, BooleanOp::Union, cx).unwrap().body
    });
    let turned_wall_body = transform_body(&flat_wall_body, &double_turn());
    let rot = double_turn();
    for (label, body_ref, edge_pt) in [
        (
            "axis_flat_wall",
            &flat_wall_body,
            Point3::new(50.0, 0.0, 10.0),
        ),
        (
            "turned_flat_wall",
            &turned_wall_body,
            rot.apply(Point3::new(50.0, 0.0, 10.0)),
        ),
    ] {
        let edge = edge_near(body_ref, edge_pt, 0.2);
        for r_mm in [6.0_f64, 5.1_f64] {
            let asks = vec![BlendAsk {
                edges: vec![edge],
                size: Size::Radius(Length::from_mm(r_mm)),
                section: Section::Circle,
            }];
            let diag = under(Proofs::Prove, |cx| {
                diagnose_tier3(body_ref, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                !diag.gear1.is_clear(),
                "{label}, r={r_mm}: flat wall at 5.000 mm must NOT clear Gear 1"
            );
            let min_plane_clearance = diag
                .refined
                .foreign_obstructions
                .iter()
                .filter(|obs| {
                    body_ref
                        .face(obs.obstacle_face)
                        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
                })
                .map(|obs| obs.clearance)
                .fold(f64::INFINITY, f64::min);
            assert!(
                (min_plane_clearance - 5.0).abs() < 1.0e-6,
                "{label}, r={r_mm}: expected exact flat-wall clearance 5.000, got {min_plane_clearance:.6} (all={:?})",
                diag.refined.foreign_obstructions
            );
        }
    }
}

#[test]
fn review_pt14_far_from_origin_double_turned_wall_1e3_1e4_1e5() {
    // PR #4447 Review Point 14: Wall 30 x 3 x 12, long top edge rounded r = 4, double-turned
    // about two axes, translated by 1_000, 10_000, and 100_000 from the origin.
    // Must report 1 CliffHoldLineEvent with solved stations and ZERO CollapsedFaceEvent /
    // ZERO UnsolvedCliffEvent at every distance and in both proof modes.
    let base = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(3.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let rot = double_turn();
    for dist in [1_000.0_f64, 10_000.0_f64, 100_000.0_f64] {
        let shift = Affine::translation(Vec3::new(0.6 * dist, -0.5 * dist, 0.6245 * dist));
        let xf = shift * rot;
        let body = transform_body(&base, &xf);
        let edge = edge_near(&body, xf.apply(Point3::new(15.0, 0.0, 12.0)), 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let diag = under(proofs, |cx| {
                diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                !diag.gear1.is_clear(),
                "dist={dist}, proofs={proofs:?}: must escalate"
            );
            assert_eq!(
                diag.refined.cliff_hold_lines.len(),
                1,
                "dist={dist}, proofs={proofs:?}: expected 1 CliffHoldLineEvent, got {:?}",
                diag.refined
            );
            assert!(
                diag.refined.cliff_hold_lines[0].stations.len() >= 2,
                "dist={dist}, proofs={proofs:?}: expected converged hold-line stations"
            );
            assert!(
                diag.refined.collapsed_faces.is_empty(),
                "dist={dist}, proofs={proofs:?}: 3 mm wall must NOT emit CollapsedFaceEvent"
            );
            assert!(
                diag.refined.unsolved_cliffs.is_empty(),
                "dist={dist}, proofs={proofs:?}: must NOT emit UnsolvedCliffEvent"
            );
        }
    }
}

#[test]
fn review_pt19_cliff_and_turned_rib_do_not_emit_spurious_foreign_wall() {
    // PR #4510 Item #2: A 3-thick wall standing on a plate with one top edge rounded r = 4
    // (cliff) or both top edges rounded r = 4 (rib), in both the world frame and the turned
    // frame x = (0.8, 0.6, 0), z = (0.48, -0.64, 0.6), origin = (3, 7, 11), must NOT count
    // the event's own drop-off face or distant plate faces as a ForeignObstructionEvent.
    let turned_frame = Frame::from_axes(
        Point3::new(3.0, 7.0, 11.0),
        Vec3::new(0.8, 0.6, 0.0),
        Vec3::new(0.48, -0.64, 0.6),
    )
    .unwrap();

    for (label, frame) in [("world", Frame::WORLD), ("turned", turned_frame)] {
        let local_pt = |x: f64, y: f64, z: f64| -> Point3 {
            frame.origin()
                + frame.x().as_vec() * x
                + frame.y().as_vec() * y
                + frame.z().as_vec() * z
        };
        let body = under(Proofs::Prove, |cx| {
            let plate = block(
                &frame,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(20.0),
                    Length::from_mm(6.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let wall_frame = Frame::from_axes(
                local_pt(5.0, 8.5, 6.0),
                frame.x().as_vec(),
                frame.z().as_vec(),
            )
            .unwrap();
            let wall = block(
                &wall_frame,
                [
                    Length::from_mm(30.0),
                    Length::from_mm(3.0),
                    Length::from_mm(12.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&plate, &wall, BooleanOp::Union, cx).unwrap().body
        });

        let front_top = edge_near(&body, local_pt(20.0, 8.5, 18.0), 0.2);
        let back_top = edge_near(&body, local_pt(20.0, 11.5, 18.0), 0.2);

        // 1. One top edge rounded r = 4 -> 1 CliffHoldLineEvent, 0 ForeignObstructionEvent.
        let cliff_asks = vec![BlendAsk {
            edges: vec![front_top],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag_cliff = under(Proofs::Prove, |cx| {
            diagnose_tier3(&body, &cliff_asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert_eq!(
            diag_cliff.refined.cliff_hold_lines.len(),
            1,
            "{label} cliff: expected 1 CliffHoldLineEvent, got {:?}",
            diag_cliff.refined
        );
        assert!(
            diag_cliff.refined.foreign_obstructions.is_empty(),
            "{label} cliff: drop-off face behind cliff edge must NOT be emitted as ForeignObstructionEvent, got {:?}",
            diag_cliff.refined.foreign_obstructions
        );

        // 2. Both top edges rounded r = 4 -> 1 CollidingRibEvent, 0 CliffHoldLineEvent, 0 ForeignObstructionEvent.
        let rib_asks = vec![BlendAsk {
            edges: vec![front_top, back_top],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag_rib = under(Proofs::Prove, |cx| {
            diagnose_tier3(&body, &rib_asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert_eq!(
            diag_rib.refined.colliding_ribs.len(),
            1,
            "{label} rib: expected 1 CollidingRibEvent, got {:?}",
            diag_rib.refined
        );
        assert!(
            diag_rib.refined.cliff_hold_lines.is_empty(),
            "{label} rib: expected 0 CliffHoldLineEvent, got {:?}",
            diag_rib.refined.cliff_hold_lines
        );
        assert!(
            diag_rib.refined.foreign_obstructions.is_empty(),
            "{label} rib: expected 0 ForeignObstructionEvent, got {:?}",
            diag_rib.refined.foreign_obstructions
        );
    }
}

#[test]
fn review_pass2_pt1_slit_under_edge_escalates() {
    // PR #4447 Pass-2 Must-Fix 1: Block 100 x 30 x 20, top edge along y = 0 rounded r = 8.
    // A slit from x = 20..80 has its mouth in the top face at y = 10..14 (outside r = 8 on the
    // top face!) and angles back under the edge to a tip at (y = 2, z = 18), cutting into the
    // r = 8 rolling ball. Must escalate (never Clear) and report ForeignObstructionEvent both
    // axis-aligned and double-turned.
    let base = under(Proofs::Prove, |cx| {
        let blk = block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(30.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        // Slit cross-section in the YZ plane (frame origin at (20, 0, 0), X_local = +Y, Y_local = +Z,
        // Z_local = +X so extrude runs along +X from x = 20 to x = 80).
        let slit_frame = Frame::from_axes(Point3::new(20.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        // Verify local axes: x_ax = Y, z_ax = X -> y_ax = z_ax x x_ax = X x Y = Z!
        // Extend mouth slightly above z = 20 (to z = 22) for a clean boolean cut.
        let slit_profile = Region::new(
            vec![
                Segment::line(Point2::new(10.0, 22.0), Point2::new(10.0, 20.0)),
                Segment::line(Point2::new(10.0, 20.0), Point2::new(2.0, 18.0)),
                Segment::line(Point2::new(2.0, 18.0), Point2::new(14.0, 20.0)),
                Segment::line(Point2::new(14.0, 20.0), Point2::new(14.0, 22.0)),
                Segment::line(Point2::new(14.0, 22.0), Point2::new(10.0, 22.0)),
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        let slit = extrude(
            &slit_profile,
            &slit_frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(60.0)),
            cx,
        )
        .unwrap()
        .body;
        boolean(&blk, &slit, BooleanOp::Subtract, cx).unwrap().body
    });

    let rot = double_turn();
    let turned = transform_body(&base, &rot);
    for (label, body, target_pt) in [
        ("axis", &base, Point3::new(50.0, 0.0, 20.0)),
        ("turned", &turned, rot.apply(Point3::new(50.0, 0.0, 20.0))),
    ] {
        let edge = edge_near(body, target_pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(8.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            !diag.gear1.is_clear(),
            "{label}: slit plunging under edge at (y=2, z=18) must NOT clear Gear 1"
        );
        assert_eq!(
            diag.refined.verdict,
            PlanVerdict::EventsFound,
            "{label}: expected EventsFound for slit under edge, got {:?}",
            diag.refined
        );
        assert!(
            !diag.refined.foreign_obstructions.is_empty(),
            "{label}: expected slit face in foreign_obstructions, got {:?}",
            diag.refined
        );
    }
}

#[test]
fn review_pass2_pt2_cubic_side_returning_between_samples_escalates() {
    // PR #4447 Pass-2 Must-Fix 2: Plan (0,0), (100,0), (100,20), (28,20), then a cubic Bézier
    // back to (0,0) with control points (20,-30) and (0,40), extruded 12 high. Edge along y = 0
    // rounded r = 4. Near x = 19 the top face narrows to 1.17 mm between sample stations.
    // Must escalate Gear 1 (never Clear) and never return ProvedClear, both axis-aligned and turned.
    let base = under(Proofs::Prove, |cx| {
        let region = Region::new(
            vec![
                Segment::line(Point2::new(0.0, 0.0), Point2::new(100.0, 0.0)),
                Segment::line(Point2::new(100.0, 0.0), Point2::new(100.0, 20.0)),
                Segment::line(Point2::new(100.0, 20.0), Point2::new(28.0, 20.0)),
                Segment::Cubic {
                    start: Point2::new(28.0, 20.0),
                    c1: Point2::new(20.0, -30.0),
                    c2: Point2::new(0.0, 40.0),
                    end: Point2::new(0.0, 0.0),
                },
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(12.0)),
            cx,
        )
        .unwrap()
        .body
    });

    let rot = double_turn();
    let turned = transform_body(&base, &rot);
    for (label, body, target_pt) in [
        ("axis", &base, Point3::new(50.0, 0.0, 12.0)),
        ("turned", &turned, rot.apply(Point3::new(50.0, 0.0, 12.0))),
    ] {
        let edge = edge_near(body, target_pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            !diag.gear1.is_clear(),
            "{label}: cubic Bézier returning to y=1.17 near x=19 must NOT clear Gear 1"
        );
        assert_ne!(
            diag.refined.verdict,
            PlanVerdict::ProvedClear,
            "{label}: returning cubic side overflow must not produce an empty ProvedClear plan: {:?}",
            diag.refined
        );
        assert!(
            diag.refined.has_events(),
            "{label}: expected concrete or undecided event for returning cubic side"
        );
    }
}

#[test]
fn review_pass2_pt4_spline_copy_narrowing_strip_normal_plane() {
    // PR #4447 Pass-2 Item 4: Spline (NURBS) copy of the 2 -> 1 mm narrowing strip (r = 4).
    // Every single solved hold-line station (all 9, including open endpoints) must place its
    // rolling-ball center strictly in the normal plane of the sloping far edge `|(C - E)·E'| < 1e-6`,
    // both axis-aligned and double-turned.
    let plain = under(Proofs::Prove, |cx| {
        let region = Region::new(
            vec![
                Segment::line(Point2::new(0.0, 0.0), Point2::new(20.0, 0.0)),
                Segment::line(Point2::new(20.0, 0.0), Point2::new(20.0, 1.0)),
                Segment::line(Point2::new(20.0, 1.0), Point2::new(0.0, 2.0)),
                Segment::line(Point2::new(0.0, 2.0), Point2::new(0.0, 0.0)),
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(12.0)),
            cx,
        )
        .unwrap()
        .body
    });
    // Rewrite every planar face of the narrowing strip as its NURBS image.
    let face_ids: Vec<_> = plain.faces().map(scx_brep::Face::id).collect();
    let mut spline_body = plain;
    for fid in face_ids {
        spline_body = crate::plan::as_nurbs(&spline_body, fid);
    }

    let rot = double_turn();
    let turned_spline = transform_body(&spline_body, &rot);
    let t_cliff_local = {
        let v = Vec3::new(20.0, -1.0, 0.0);
        let l = v.length();
        Vec3::new(v.x / l, v.y / l, 0.0)
    };
    let t_cliff_turned = {
        let v = rot.apply(Point3::new(20.0, 1.0, 12.0)) - rot.apply(Point3::new(0.0, 2.0, 12.0));
        let l = v.length();
        Vec3::new(v.x / l, v.y / l, v.z / l)
    };

    for (label, body, target_pt, t_unit) in [
        (
            "axis_spline",
            &spline_body,
            Point3::new(10.0, 0.0, 12.0),
            t_cliff_local,
        ),
        (
            "turned_spline",
            &turned_spline,
            rot.apply(Point3::new(10.0, 0.0, 12.0)),
            t_cliff_turned,
        ),
    ] {
        let edge = edge_near(body, target_pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert_eq!(
            diag.refined.cliff_hold_lines.len(),
            1,
            "{label}: expected 1 CliffHoldLineEvent, got {:?}",
            diag.refined
        );
        let ev = &diag.refined.cliff_hold_lines[0];
        assert_eq!(ev.stations.len(), 9, "{label}: expected all 9 stations");
        for (idx, st) in ev.stations.iter().enumerate() {
            let err = (st.center - st.cliff_point).dot(t_unit).abs();
            assert!(
                err < 1.0e-6,
                "{label} station {idx}: ball center off cliff normal plane by {err:e}"
            );
            let r_kept = (st.center - st.kept_point).length();
            let r_cliff = (st.center - st.cliff_point).length();
            assert!(
                (r_kept - 4.0).abs() < 1.0e-6 && (r_cliff - 4.0).abs() < 1.0e-6,
                "{label} station {idx}: expected r=4, got r_kept={r_kept}, r_cliff={r_cliff}"
            );
        }
    }
}

#[test]
fn review_pass2_pt5_turned_torus_ring_at_7_not_obstruction_for_r6() {
    // PR #4447 Pass-2 Item 5: Plate 100 x 60 x 10 with a torus ring (major = 10, minor = 3)
    // centered at (50, 20, 10) whose nearest point to the front top edge (y = 0, z = 10) is
    // exactly 7.000 mm away. With r = 6, it must NOT be reported as a ForeignObstructionEvent
    // (axis-aligned OR double-turned); with r = 8, it MUST be reported at clearance 7.000 mm!
    let base = under(Proofs::Prove, |cx| {
        let plate = block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(60.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let ring_frame = Frame::from_axes(Point3::new(50.0, 20.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let ring = torus(&ring_frame, Length::from_mm(10.0), Length::from_mm(3.0), cx)
            .unwrap()
            .body;
        boolean(&plate, &ring, BooleanOp::Union, cx).unwrap().body
    });

    let rot = double_turn();
    let turned = transform_body(&base, &rot);
    for (label, body, target_pt) in [
        ("axis", &base, Point3::new(50.0, 0.0, 10.0)),
        ("turned", &turned, rot.apply(Point3::new(50.0, 0.0, 10.0))),
    ] {
        let edge = edge_near(body, target_pt, 0.2);

        // r = 6.0 (< 7.0): torus must NOT be reported as a foreign obstruction.
        let asks_r6 = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        let diag_r6 = under(Proofs::Prove, |cx| {
            diagnose_tier3(body, &asks_r6, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            diag_r6.refined.foreign_obstructions.is_empty(),
            "{label}, r=6: torus at true distance 7.0 must NOT be reported as obstruction, got {:?}",
            diag_r6.refined.foreign_obstructions
        );
        assert_eq!(
            diag_r6.refined.verdict,
            PlanVerdict::ProvedClear,
            "{label}, r=6: expected ProvedClear, got {:?}",
            diag_r6.refined
        );

        // r = 8.0 (> 7.0): torus MUST be reported with exact rotation-invariant clearance 7.000.
        let asks_r8 = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(8.0)),
            section: Section::Circle,
        }];
        let diag_r8 = under(Proofs::Prove, |cx| {
            diagnose_tier3(body, &asks_r8, &CpuSpatialOracle, cx)
        })
        .unwrap();
        let tor_obs = diag_r8
            .refined
            .foreign_obstructions
            .iter()
            .find(|obs| {
                body.face(obs.obstacle_face)
                    .is_some_and(|f| matches!(f.surface(), Surface::Torus(_)))
            })
            .unwrap_or_else(|| {
                panic!(
                    "{label}, r=8: expected torus in foreign_obstructions, got {:?}",
                    diag_r8.refined.foreign_obstructions
                )
            });
        assert!(
            (tor_obs.clearance - 7.0).abs() < 1.0e-4,
            "{label}, r=8: expected exact clearance 7.000, got {:.6}",
            tor_obs.clearance
        );
    }
}

#[test]
fn review_pass2_pt6_three_sided_face_and_tube_outer_rim_never_empty() {
    // PR #4447 Pass-2 Item 6:
    // (a) Three-sided face with real overflow (triangle (0,0)-(100,0)-(50,3), extruded 12, r = 4):
    //     must escalate Gear 1 AND return a non-empty RefinedPlan (`verdict != ProvedClear`).
    let tri_body = under(Proofs::Prove, |cx| {
        let tri = Region::new(
            vec![
                Segment::line(Point2::new(0.0, 0.0), Point2::new(100.0, 0.0)),
                Segment::line(Point2::new(100.0, 0.0), Point2::new(50.0, 3.0)),
                Segment::line(Point2::new(50.0, 3.0), Point2::new(0.0, 0.0)),
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        extrude(
            &tri,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(12.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let tri_edge = edge_near(&tri_body, Point3::new(50.0, 0.0, 12.0), 0.2);
    let tri_asks = vec![BlendAsk {
        edges: vec![tri_edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let tri_diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&tri_body, &tri_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(!tri_diag.gear1.is_clear());
    assert_ne!(
        tri_diag.refined.verdict,
        PlanVerdict::ProvedClear,
        "three-sided face overflow must NOT return an empty ProvedClear plan: {:?}",
        tri_diag.refined
    );
    assert!(
        tri_diag.refined.has_events(),
        "three-sided face overflow must report concrete or undecided events"
    );

    // (b) Outer rim of a tube (R_outer = 20, R_inner = 10, height = 20) rounded with r = 2:
    //     plenty of room (10 mm radial width >> 2 mm) -> must prove Clear (both axis-aligned
    //     and double-turned), never leaving an empty unexplained escalation!
    let tube = under(Proofs::Prove, |cx| {
        let outer = cylinder(
            &Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(20.0),
            cx,
        )
        .unwrap()
        .body;
        let inner_frame = Frame::from_axes(Point3::new(0.0, 0.0, -2.0), Vec3::X, Vec3::Z).unwrap();
        let inner = cylinder(
            &inner_frame,
            Length::from_mm(10.0),
            Length::from_mm(24.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&outer, &inner, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let rot = double_turn();
    let turned_tube = transform_body(&tube, &rot);
    for (label, body, target_pt) in [
        ("axis_tube", &tube, Point3::new(20.0, 0.0, 20.0)),
        (
            "turned_tube",
            &turned_tube,
            rot.apply(Point3::new(20.0, 0.0, 20.0)),
        ),
    ] {
        // Find the outer circular top rim (radius ~20) near target_pt.
        let outer_rim = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    ..
                } = e.shape()
                else {
                    return false;
                };
                (c.radius().mm() - 20.0).abs() < 1.0e-3
                    && c.point(0.0).distance(target_pt) < 40.5
                    && (c.frame().origin() - target_pt).length() < 25.0
            })
            .expect("expected outer top rim of tube")
            .id();
        let asks = vec![BlendAsk {
            edges: vec![outer_rim],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            diag.gear1.is_clear(),
            "{label}: tube outer rim (R=20, R_inner=10, r=2) has 10 mm room and must clear Gear 1, got {:?}",
            diag.gear1
        );
        assert_eq!(diag.refined.verdict, PlanVerdict::ProvedClear);
    }
}

/// Pass-3 Must-Fix #3 & Smaller Item #4: Through-block slit `(2, 18), (26, 22), (18, 22)` in
/// `(y, z)` through a `100 x 30 x 20` block (mouth edges at `y = 10` and `y = 14` on `z = 20`,
/// tip at `(2, 18)`):
/// - Picking `y = 0` (`r = 8`) alone, OR together with either or BOTH mouth edges (`r = 0.1`),
///   must NEVER return wrong `Clear`: `y = 0` must always confirm the slit walls as obstructions,
///   while the `r = 0.1` mouth edges must NOT confirm the opposite slit wall across air.
/// - Picking `y = 0` (`r = 4`) alone: tip `(2, 18)` lies inside the uncut rolling-ball core
///   (`||(2,18)-(4,16)|| = 2.83 < 4.0`) -> must prove clear with zero confirmed obstructions.
/// - Picking mouth edge `y = 10` (`r = 0.1`) alone: opposite slit wall lies across air ->
///   must prove clear with zero confirmed obstructions.
#[test]
fn review_pass3_pt1_through_block_slit_with_mouth_edges_picked() {
    let body = under(Proofs::Prove, |cx| {
        let blk = block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(30.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        // Triangular slit prism in the `(y, z)` plane extruded across `x in [-5, 105]`.
        let yz_frame = Frame::from_axes(Point3::new(-5.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let slit_region = Region::new(
            vec![
                Segment::line(Point2::new(2.0, 18.0), Point2::new(26.0, 22.0)),
                Segment::line(Point2::new(26.0, 22.0), Point2::new(18.0, 22.0)),
                Segment::line(Point2::new(18.0, 22.0), Point2::new(2.0, 18.0)),
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        let slit_prism = extrude(
            &slit_region,
            &yz_frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(110.0)),
            cx,
        )
        .unwrap()
        .body;
        boolean(&blk, &slit_prism, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    let rot = double_turn();
    let turned = transform_body(&body, &rot);

    for (frame_label, b, xform) in [("axis", &body, None), ("turned", &turned, Some(&rot))] {
        let pt = |x: f64, y: f64, z: f64| {
            let p = Point3::new(x, y, z);
            xform.map_or(p, |t| t.apply(p))
        };
        let e_main = edge_near(b, pt(50.0, 0.0, 20.0), 0.2);
        let e_m10 = edge_near(b, pt(50.0, 10.0, 20.0), 0.2);
        let e_m14 = edge_near(b, pt(50.0, 14.0, 20.0), 0.2);

        for proofs in [Proofs::Prove, Proofs::Sample] {
            // (a)-(d): y=0 (r=8) with none, y=10, y=14, and BOTH mouth edges (r=0.1).
            let combos: [(&str, Vec<BlendAsk>); 4] = [
                (
                    "only_main",
                    vec![BlendAsk {
                        edges: vec![e_main],
                        size: Size::Radius(Length::from_mm(8.0)),
                        section: Section::Circle,
                    }],
                ),
                (
                    "main_plus_y10",
                    vec![
                        BlendAsk {
                            edges: vec![e_main],
                            size: Size::Radius(Length::from_mm(8.0)),
                            section: Section::Circle,
                        },
                        BlendAsk {
                            edges: vec![e_m10],
                            size: Size::Radius(Length::from_mm(0.1)),
                            section: Section::Circle,
                        },
                    ],
                ),
                (
                    "main_plus_y14",
                    vec![
                        BlendAsk {
                            edges: vec![e_main],
                            size: Size::Radius(Length::from_mm(8.0)),
                            section: Section::Circle,
                        },
                        BlendAsk {
                            edges: vec![e_m14],
                            size: Size::Radius(Length::from_mm(0.1)),
                            section: Section::Circle,
                        },
                    ],
                ),
                (
                    "main_plus_both_mouths",
                    vec![
                        BlendAsk {
                            edges: vec![e_main],
                            size: Size::Radius(Length::from_mm(8.0)),
                            section: Section::Circle,
                        },
                        BlendAsk {
                            edges: vec![e_m10, e_m14],
                            size: Size::Radius(Length::from_mm(0.1)),
                            section: Section::Circle,
                        },
                    ],
                ),
            ];
            for (combo_label, asks) in combos {
                let diag =
                    under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
                assert!(
                    !diag.gear1.is_clear(),
                    "{frame_label}/{proofs:?}/{combo_label}: y=0 (r=8) cuts into slit tip (2,18) and must NOT clear Gear 1"
                );
                assert_eq!(
                    diag.refined.verdict,
                    PlanVerdict::EventsFound,
                    "{frame_label}/{proofs:?}/{combo_label}: expected EventsFound, got {:?}",
                    diag.refined
                );
                assert!(
                    diag.refined
                        .foreign_obstructions
                        .iter()
                        .any(|o| o.blend_edge == e_main),
                    "{frame_label}/{proofs:?}/{combo_label}: expected confirmed ForeignObstructionEvent on main edge, got {:?}",
                    diag.refined.foreign_obstructions
                );
                assert!(
                    diag.refined
                        .foreign_obstructions
                        .iter()
                        .all(|o| o.blend_edge != e_m10 && o.blend_edge != e_m14),
                    "{frame_label}/{proofs:?}/{combo_label}: mouth edges (r=0.1) must NOT report opposite slit wall across air, got {:?}",
                    diag.refined.foreign_obstructions
                );
            }

            // (e) Item #4 Repro A: y=0 rounded with r=4 -> tip (2,18) is inside uncut ball core.
            let r4_asks = vec![BlendAsk {
                edges: vec![e_main],
                size: Size::Radius(Length::from_mm(4.0)),
                section: Section::Circle,
            }];
            let r4_diag = under(proofs, |cx| {
                diagnose_tier3(b, &r4_asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                r4_diag.refined.foreign_obstructions.is_empty(),
                "{frame_label}/{proofs:?}/r4_slit: r=4 round does not touch slit tip inside uncut ball core, got {:?}",
                r4_diag.refined.foreign_obstructions
            );
            assert_eq!(
                r4_diag.refined.verdict,
                PlanVerdict::ProvedClear,
                "{frame_label}/{proofs:?}/r4_slit: expected ProvedClear, got {:?}",
                r4_diag.refined
            );

            // (f) Item #4 Repro B: mouth edge y=10 rounded with r=0.1 -> opposite slit wall is across air.
            let m10_asks = vec![BlendAsk {
                edges: vec![e_m10],
                size: Size::Radius(Length::from_mm(0.1)),
                section: Section::Circle,
            }];
            let m10_diag = under(proofs, |cx| {
                diagnose_tier3(b, &m10_asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                m10_diag.refined.foreign_obstructions.is_empty(),
                "{frame_label}/{proofs:?}/m10_r01: opposite slit wall across air must NOT be confirmed, got {:?}",
                m10_diag.refined.foreign_obstructions
            );
            assert_eq!(
                m10_diag.refined.verdict,
                PlanVerdict::ProvedClear,
                "{frame_label}/{proofs:?}/m10_r01: expected ProvedClear, got {:?}",
                m10_diag.refined
            );
        }
    }
}

/// Pass-3 Must-Fix #1: Corner-sharing edges must NEVER produce false `collapsed_faces` because
/// they touch the picked edge at a shared corner vertex:
/// (a) Half-disc (`R = 20, H = 10`, circular arc `r = 2`) -> clears Gear 1 (`ProvedClear`), 0 collapsed.
/// (b) Returning cubic side (`1.17` pinch near `x = 19`, `20` wide elsewhere, `r = 4`) -> escalates, 0 collapsed.
/// (c) Three-sided top (`20` long, `5` deep, `H = 12`, `r = 8`) -> escalates, 0 collapsed.
#[test]
fn review_pass3_pt2_no_false_collapsed_faces_on_corner_sharing_edges() {
    let rot = double_turn();

    // (a) Half-disc R = 20, H = 10 (cut away y < 0).
    let half_disc = under(Proofs::Prove, |cx| {
        let cyl = cylinder(
            &Frame::WORLD,
            Length::from_mm(20.0),
            Length::from_mm(10.0),
            cx,
        )
        .unwrap()
        .body;
        let cut_frame =
            Frame::from_axes(Point3::new(-25.0, -25.0, -2.0), Vec3::X, Vec3::Z).unwrap();
        let cut = block(
            &cut_frame,
            [
                Length::from_mm(50.0),
                Length::from_mm(25.0),
                Length::from_mm(14.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&cyl, &cut, BooleanOp::Subtract, cx).unwrap().body
    });
    let turned_half_disc = transform_body(&half_disc, &rot);
    for (label, b, pt) in [
        ("axis_half_disc", &half_disc, Point3::new(0.0, 20.0, 10.0)),
        (
            "turned_half_disc",
            &turned_half_disc,
            rot.apply(Point3::new(0.0, 20.0, 10.0)),
        ),
    ] {
        let arc_edge = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![arc_edge],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            diag.gear1.is_clear(),
            "{label}: half-disc R=20 with r=2 must clear Gear 1, got {:?}",
            diag.gear1
        );
        assert_eq!(diag.refined.verdict, PlanVerdict::ProvedClear);
        assert!(
            diag.refined.collapsed_faces.is_empty(),
            "{label}: must NOT report collapsed_faces, got {:?}",
            diag.refined.collapsed_faces
        );
    }

    // (b) Plate with returning cubic side `(0,0),(100,0),(100,20),(28,20)` + cubic `(20,-30),(0,40)` to `(0,0)`.
    let cubic_body = under(Proofs::Prove, |cx| {
        let region = Region::new(
            vec![
                Segment::line(Point2::new(0.0, 0.0), Point2::new(100.0, 0.0)),
                Segment::line(Point2::new(100.0, 0.0), Point2::new(100.0, 20.0)),
                Segment::line(Point2::new(100.0, 20.0), Point2::new(28.0, 20.0)),
                Segment::Cubic {
                    start: Point2::new(28.0, 20.0),
                    c1: Point2::new(20.0, -30.0),
                    c2: Point2::new(0.0, 40.0),
                    end: Point2::new(0.0, 0.0),
                },
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(12.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let turned_cubic = transform_body(&cubic_body, &rot);
    for (label, b, pt) in [
        ("axis_cubic", &cubic_body, Point3::new(50.0, 0.0, 12.0)),
        (
            "turned_cubic",
            &turned_cubic,
            rot.apply(Point3::new(50.0, 0.0, 12.0)),
        ),
    ] {
        let e = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(!diag.gear1.is_clear());
        assert_ne!(diag.refined.verdict, PlanVerdict::ProvedClear);
        assert!(
            diag.refined.collapsed_faces.is_empty(),
            "{label}: returning cubic side (1.17 mm pinch, 20 mm wide) must NOT be classified as collapsed_faces, got {:?}",
            diag.refined.collapsed_faces
        );
    }

    // (c) Three-sided top: 20 long, 5 deep, edge rounded r = 8.
    let tri_body = under(Proofs::Prove, |cx| {
        let tri = Region::new(
            vec![
                Segment::line(Point2::new(0.0, 0.0), Point2::new(20.0, 0.0)),
                Segment::line(Point2::new(20.0, 0.0), Point2::new(10.0, 5.0)),
                Segment::line(Point2::new(10.0, 5.0), Point2::new(0.0, 0.0)),
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        extrude(
            &tri,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(12.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let turned_tri = transform_body(&tri_body, &rot);
    for (label, b, pt) in [
        ("axis_tri", &tri_body, Point3::new(10.0, 0.0, 12.0)),
        (
            "turned_tri",
            &turned_tri,
            rot.apply(Point3::new(10.0, 0.0, 12.0)),
        ),
    ] {
        let e = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(8.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(!diag.gear1.is_clear());
        assert_ne!(diag.refined.verdict, PlanVerdict::ProvedClear);
        assert!(
            diag.refined.collapsed_faces.is_empty(),
            "{label}: 20x5 three-sided top overflows r=8 but is NOT narrower than resolution, got {:?}",
            diag.refined.collapsed_faces
        );
    }
}

/// Pass-3 Must-Fix #2: Plate `100 x 60 x 10` with edge `y = 0` rounded `r = 6`, plus a
/// triangular-section slab from `x = 40` to `60` with `(y, z)` section `(20, 10), (30, 10), (3, 40)`
/// leaning over the plate (nearest real point is `17.4` mm from the edge, while its end faces'
/// UV-box corner `(y = 3, z = 10)` lies in empty air at `3.0` mm).
/// Must report ZERO confirmed obstructions and prove clear (both axis-aligned & double-turned,
/// in both `Proofs::Prove` and `Proofs::Sample`).
#[test]
fn review_pass3_pt3_leaning_triangular_slab_no_empty_air_obstruction() {
    let body = under(Proofs::Prove, |cx| {
        let plate = block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(60.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let yz_frame = Frame::from_axes(Point3::new(40.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let slab_region = Region::new(
            vec![
                Segment::line(Point2::new(20.0, 10.0), Point2::new(30.0, 10.0)),
                Segment::line(Point2::new(30.0, 10.0), Point2::new(3.0, 40.0)),
                Segment::line(Point2::new(3.0, 40.0), Point2::new(20.0, 10.0)),
            ],
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        let slab = extrude(
            &slab_region,
            &yz_frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
            cx,
        )
        .unwrap()
        .body;
        boolean(&plate, &slab, BooleanOp::Union, cx).unwrap().body
    });

    let rot = double_turn();
    let turned = transform_body(&body, &rot);

    for (label, b, pt) in [
        ("axis_slab", &body, Point3::new(50.0, 0.0, 10.0)),
        (
            "turned_slab",
            &turned,
            rot.apply(Point3::new(50.0, 0.0, 10.0)),
        ),
    ] {
        let edge = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
            assert!(
                diag.refined.foreign_obstructions.is_empty(),
                "{label}/{proofs:?}: leaning slab at 17.4 mm must NOT report empty-air obstructions for r=6, got {:?}",
                diag.refined.foreign_obstructions
            );
            assert!(
                diag.refined.undecided.is_empty(),
                "{label}/{proofs:?}: leaning slab at 17.4 mm must NOT be Undecided for r=6, got {:?}",
                diag.refined.undecided
            );
            assert_eq!(
                diag.refined.verdict,
                PlanVerdict::ProvedClear,
                "{label}/{proofs:?}: expected ProvedClear, got {:?}",
                diag.refined
            );
        }
    }
}

/// Pass-4 Must-Fix #1 & #2: Outward-leaning ends (`45°` and `3:1`) on both ends (`p0` and `p1`),
/// with rounds AND chamfers, blind shafts AND top posts, axis-aligned AND double-turned, in both
/// `Proofs::Prove` and `Proofs::Sample`:
/// - Plain square block keeps `ext_start == 0.0`, `ext_end == 0.0`, `!unbounded`, and `Clear`.
/// - Repro 1 (`45°` oblique end `x = 50 + y`, `r = 6`, blind shaft `x = 50.4..51.2, y = 1.5..2.7, z <= 9.5`):
///   must NOT answer `Clear` / `ProvedClear` (for both round and chamfer).
/// - Repro 2 (`3:1` oblique end `x = 50 + 3y`, `r = 6`):
///   - blind shaft `x = 57.2..58.0, y = 3.0..3.6, z <= 9.7` -> NOT `Clear` / NOT `ProvedClear`,
///   - top post `x = 57.2..58.0, y = 3.0..3.6, z = 10..20` -> NOT `Clear` / NOT `ProvedClear`,
///   - plain `3:1` oblique plate without shaft/post -> still `Clear` / `ProvedClear`.
/// - Mirrored `start` end (`x = 0 - 3y`, blind shaft `x = -8.0..-7.2, y = 3.0..3.6, z <= 9.7`) ->
///   NOT `Clear` / NOT `ProvedClear` (verifies symmetry on `p0` as well as `p1`).
#[test]
fn review_pass4_pt1_and_pt2_outward_leaning_ends_shaft_post_both_ends_and_chamfer() {
    let rot = double_turn();

    // 0. Plain square-ended block: ext_start == 0.0, ext_end == 0.0, Clear.
    let plain_block = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(50.0),
                Length::from_mm(30.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let plain_edge = edge_near(&plain_block, Point3::new(25.0, 0.0, 10.0), 0.2);
    let plain_asks = vec![BlendAsk {
        edges: vec![plain_edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let plain_selected = under(Proofs::Prove, |cx| {
        let mut budget = cx.budget();
        scx_blend::tier3::gear1::collect_selected_edges(
            &plain_block,
            &plain_asks,
            &mut budget,
            cx.stop,
        )
    })
    .unwrap();
    assert_eq!(plain_selected.len(), 1);
    assert_eq!(plain_selected[0].end_extension.start.run_on, 0.0);
    assert_eq!(plain_selected[0].end_extension.end.run_on, 0.0);
    assert!(!plain_selected[0].end_extension.is_unbounded());
    let plain_diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&plain_block, &plain_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(plain_diag.gear1.is_clear());
    assert_eq!(plain_diag.refined.verdict, PlanVerdict::ProvedClear);

    // Helper to extrude a 2D CCW polygon outline from z = 0..10.
    let make_plate = |pts: &[(f64, f64)]| -> Brep {
        under(Proofs::Prove, |cx| {
            let mut segs = Vec::with_capacity(pts.len());
            for i in 0..pts.len() {
                let (x0, y0) = pts[i];
                let (x1, y1) = pts[(i + 1) % pts.len()];
                segs.push(Segment::line(Point2::new(x0, y0), Point2::new(x1, y1)));
            }
            let reg = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            extrude(
                &reg,
                &Frame::WORLD,
                Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
                cx,
            )
            .unwrap()
            .body
        })
    };

    // 1. Repro 1: 45-deg outward end `(0,0),(50,0),(80,30),(0,30)`, blind shaft from below
    //    `x = 50.4..51.2, y = 1.5..2.7, z <= 9.5`.
    let repro1_base = make_plate(&[(0.0, 0.0), (50.0, 0.0), (80.0, 30.0), (0.0, 30.0)]);
    let repro1_shaft = under(Proofs::Prove, |cx| {
        let sf = Frame::from_axes(Point3::new(50.4, 1.5, -2.0), Vec3::X, Vec3::Z).unwrap();
        let shaft = block(
            &sf,
            [
                Length::from_mm(0.8),
                Length::from_mm(1.2),
                Length::from_mm(11.5),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&repro1_base, &shaft, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    // 2. Repro 2: 3:1 outward end `(0,0),(50,0),(80,10),(80,30),(0,30)`
    //    (a) blind shaft `x = 57.2..58.0, y = 3.0..3.6, z <= 9.7`
    //    (b) top post `x = 57.2..58.0, y = 3.0..3.6, z = 10..20`
    //    (c) plain plate without shaft/post (must stay Clear!)
    let repro2_plain = make_plate(&[
        (0.0, 0.0),
        (50.0, 0.0),
        (80.0, 10.0),
        (80.0, 30.0),
        (0.0, 30.0),
    ]);
    let repro2_shaft = under(Proofs::Prove, |cx| {
        let sf = Frame::from_axes(Point3::new(57.2, 3.0, -2.0), Vec3::X, Vec3::Z).unwrap();
        let shaft = block(
            &sf,
            [
                Length::from_mm(0.8),
                Length::from_mm(0.6),
                Length::from_mm(11.7),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&repro2_plain, &shaft, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let repro2_post = under(Proofs::Prove, |cx| {
        let pf = Frame::from_axes(Point3::new(57.2, 3.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let post = block(
            &pf,
            [
                Length::from_mm(0.8),
                Length::from_mm(0.6),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&repro2_plain, &post, BooleanOp::Union, cx)
            .unwrap()
            .body
    });

    // 3. Mirrored start end (`x = 0` leans 3:1 outward to `(-30, 10)`), blind shaft
    //    `x = -8.0..-7.2, y = 3.0..3.6, z <= 9.7`.
    let mirror_base = make_plate(&[
        (0.0, 0.0),
        (50.0, 0.0),
        (50.0, 30.0),
        (-30.0, 30.0),
        (-30.0, 10.0),
    ]);
    let mirror_shaft = under(Proofs::Prove, |cx| {
        let sf = Frame::from_axes(Point3::new(-8.0, 3.0, -2.0), Vec3::X, Vec3::Z).unwrap();
        let shaft = block(
            &sf,
            [
                Length::from_mm(0.8),
                Length::from_mm(0.6),
                Length::from_mm(11.7),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&mirror_base, &shaft, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    // Verify plain 3:1 oblique plate (no shaft/post) still clears Gear 1 (axis + double-turned).
    let repro2_plain_turned = transform_body(&repro2_plain, &rot);
    for (label, b, pt) in [
        (
            "axis_plain_3to1",
            &repro2_plain,
            Point3::new(25.0, 0.0, 10.0),
        ),
        (
            "turned_plain_3to1",
            &repro2_plain_turned,
            rot.apply(Point3::new(25.0, 0.0, 10.0)),
        ),
    ] {
        let edge = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            diag.gear1.is_clear(),
            "{label}: plain 3:1 oblique plate without obstacles should clear Gear 1, got {:?}",
            diag.gear1
        );
        assert_eq!(diag.refined.verdict, PlanVerdict::ProvedClear);
    }

    // Verify all 4 obstructed outward-leaning bodies (Repro 1, Repro 2 shaft, Repro 2 post,
    // mirrored start-end shaft) across round & chamfer, axis & double-turned, Prove & Sample!
    let cases = [
        ("repro1_45deg_shaft", &repro1_shaft),
        ("repro2_3to1_shaft", &repro2_shaft),
        ("repro2_3to1_post", &repro2_post),
        ("mirror_start_3to1_shaft", &mirror_shaft),
    ];
    for (case_name, body_axis) in cases {
        let body_turned = transform_body(body_axis, &rot);
        for (frame_label, b, pt) in [
            ("axis", body_axis, Point3::new(25.0, 0.0, 10.0)),
            (
                "turned",
                &body_turned,
                rot.apply(Point3::new(25.0, 0.0, 10.0)),
            ),
        ] {
            let edge = edge_near(b, pt, 0.2);
            let ask_variants = [
                (
                    "round_r6",
                    vec![BlendAsk {
                        edges: vec![edge],
                        size: Size::Radius(Length::from_mm(6.0)),
                        section: Section::Circle,
                    }],
                ),
                (
                    "chamfer_6",
                    vec![BlendAsk {
                        edges: vec![edge],
                        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(6.0))),
                        section: Section::Circle,
                    }],
                ),
            ];
            for (kind_label, asks) in ask_variants {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let diag = under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx))
                        .unwrap();
                    assert!(
                        !diag.gear1.is_clear(),
                        "{case_name}/{frame_label}/{kind_label}/{proofs:?}: obstacle past outward-leaning end must NOT clear Gear 1"
                    );
                    assert_ne!(
                        diag.refined.verdict,
                        PlanVerdict::ProvedClear,
                        "{case_name}/{frame_label}/{kind_label}/{proofs:?}: obstacle past outward-leaning end must NOT return ProvedClear, got {:?}",
                        diag.refined
                    );
                    assert!(
                        !diag.refined.foreign_obstructions.is_empty(),
                        "{case_name}/{frame_label}/{kind_label}/{proofs:?}: expected confirmed ForeignObstructionEvent in extended end stretch, got {:?}",
                        diag.refined
                    );
                }
            }
        }
    }
}

/// Pass-5 Review Point 1: Rounded-corner plate `100 x 60 x 10` (`R = 10`), all 8 top-rim edges
/// picked with `r = 4`, both plain and with four `r = 3` holes at the corner arc centers (7 mm
/// from the rim). Smooth G1 continuation onto another picked edge must NOT mark the end unbounded;
/// both bodies must clear Gear 1 and report `PlanVerdict::ProvedClear` (axis & double-turned,
/// `Proofs::Prove` & `Proofs::Sample`).
#[test]
fn review_pass5_pt1_rounded_corner_plate_smooth_continuation_clears() {
    let outer = vec![
        Segment::line(Point2::new(10.0, 0.0), Point2::new(90.0, 0.0)),
        Segment::Arc {
            centre: Point2::new(90.0, 10.0),
            start: Point2::new(90.0, 0.0),
            end: Point2::new(100.0, 10.0),
            sense: Sense::Forward,
        },
        Segment::line(Point2::new(100.0, 10.0), Point2::new(100.0, 50.0)),
        Segment::Arc {
            centre: Point2::new(90.0, 50.0),
            start: Point2::new(100.0, 50.0),
            end: Point2::new(90.0, 60.0),
            sense: Sense::Forward,
        },
        Segment::line(Point2::new(90.0, 60.0), Point2::new(10.0, 60.0)),
        Segment::Arc {
            centre: Point2::new(10.0, 50.0),
            start: Point2::new(10.0, 60.0),
            end: Point2::new(0.0, 50.0),
            sense: Sense::Forward,
        },
        Segment::line(Point2::new(0.0, 50.0), Point2::new(0.0, 10.0)),
        Segment::Arc {
            centre: Point2::new(10.0, 10.0),
            start: Point2::new(0.0, 10.0),
            end: Point2::new(10.0, 0.0),
            sense: Sense::Forward,
        },
    ];
    let plain = under(Proofs::Prove, |cx| {
        let reg = Region::new(outer.clone(), Vec::new(), cx.doc.resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let with_holes = under(Proofs::Prove, |cx| {
        let hole_centres = [
            Point2::new(10.0, 10.0),
            Point2::new(90.0, 10.0),
            Point2::new(90.0, 50.0),
            Point2::new(10.0, 50.0),
        ];
        let holes: Vec<Vec<Segment>> = hole_centres
            .iter()
            .map(|&c| vec![Segment::circle(c, 3.0, Sense::Reversed)])
            .collect();
        let reg = Region::new(outer, holes, cx.doc.resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
        .unwrap()
        .body
    });

    let c45 = 10.0 * (PI / 4.0).cos();
    let rim_mids = [
        Point3::new(50.0, 0.0, 10.0),
        Point3::new(90.0 + c45, 10.0 - c45, 10.0),
        Point3::new(100.0, 30.0, 10.0),
        Point3::new(90.0 + c45, 50.0 + c45, 10.0),
        Point3::new(50.0, 60.0, 10.0),
        Point3::new(10.0 - c45, 50.0 + c45, 10.0),
        Point3::new(0.0, 30.0, 10.0),
        Point3::new(10.0 - c45, 10.0 - c45, 10.0),
    ];

    let rot = double_turn();
    for (case_name, body_axis) in [("plain", &plain), ("with_4_holes", &with_holes)] {
        let body_turned = transform_body(body_axis, &rot);
        let frames: [(&str, &Brep, Option<&Affine>); 2] = [
            ("axis", body_axis, None),
            ("turned", &body_turned, Some(&rot)),
        ];
        for (frame_label, b, xform) in frames {
            let picked: Vec<EdgeId> = rim_mids
                .iter()
                .map(|&p| {
                    let q = xform.map_or(p, |xf| xf.apply(p));
                    edge_near(b, q, 0.2)
                })
                .collect();
            assert_eq!(picked.len(), 8);
            let asks = vec![BlendAsk {
                edges: picked,
                size: Size::Radius(Length::from_mm(4.0)),
                section: Section::Circle,
            }];

            // Verify none of the 8 smoothly-chained edges gets a spurious end extension.
            let mut budget = Budget::unlimited();
            let stop = Stop::new();
            let infos =
                scx_blend::tier3::gear1::collect_selected_edges(b, &asks, &mut budget, &stop)
                    .unwrap();
            assert_eq!(infos.len(), 8);
            for info in &infos {
                assert!(
                    !info.end_extension.has_extension() && !info.end_extension.is_unbounded(),
                    "{case_name}/{frame_label}: smooth G1 chain edge {:?} must have zero end extension, got {:?}",
                    info.edge,
                    info.end_extension
                );
            }

            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag =
                    under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
                assert!(
                    diag.gear1.is_clear(),
                    "{case_name}/{frame_label}/{proofs:?}: rounded-corner plate rim r=4 must clear Gear 1, got {:?}",
                    diag.gear1
                );
                assert_eq!(
                    diag.refined.verdict,
                    PlanVerdict::ProvedClear,
                    "{case_name}/{frame_label}/{proofs:?}: expected ProvedClear, got {:?}",
                    diag.refined
                );
                assert!(diag.refined.foreign_obstructions.is_empty());
                assert!(diag.refined.undecided.is_empty());
            }
        }
    }
}

/// Pass-5 Review Point 2: Curved edge (`R = 120` circular arc) whose end leans 3:1 outward.
/// A blind shaft from below at `x = 113.3..113.9, y = -17.6..-16.8, z <= 9.95` lies `4.75` inside
/// the continued `R = 120` circle (past the straight tangent `x = 120`). Carrying the circular arc
/// outward onto the flat end plane catches the shaft in Gear 1, broadphase, and refine while
/// keeping the plain `R = 120` plate without the shaft `Clear` / `ProvedClear`.
#[test]
fn review_pass5_pt2_curved_arc_outward_leaning_end_catches_shaft() {
    let a40 = 40.0_f64.to_radians();
    let p_arc_end = Point2::new(120.0 * a40.cos(), 120.0 * a40.sin());
    let plain_arc = under(Proofs::Prove, |cx| {
        let segs = vec![
            Segment::Arc {
                centre: Point2::ORIGIN,
                start: Point2::new(120.0, 0.0),
                end: p_arc_end,
                sense: Sense::Forward,
            },
            Segment::line(p_arc_end, Point2::ORIGIN),
            Segment::line(Point2::ORIGIN, Point2::new(0.0, -60.0)),
            Segment::line(Point2::new(0.0, -60.0), Point2::new(100.0, -60.0)),
            Segment::line(Point2::new(100.0, -60.0), Point2::new(120.0, 0.0)),
        ];
        let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let with_shaft = under(Proofs::Prove, |cx| {
        let sf = Frame::from_axes(Point3::new(113.3, -17.6, -2.0), Vec3::X, Vec3::Z).unwrap();
        let shaft = block(
            &sf,
            [
                Length::from_mm(0.6),
                Length::from_mm(0.8),
                Length::from_mm(11.95),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&plain_arc, &shaft, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    let a20 = 20.0_f64.to_radians();
    let arc_mid = Point3::new(120.0 * a20.cos(), 120.0 * a20.sin(), 10.0);
    let rot = double_turn();

    // 1. Plain R=120 plate without shaft stays Clear / ProvedClear (axis + double-turned).
    let plain_turned = transform_body(&plain_arc, &rot);
    for (frame_label, b, pt) in [
        ("axis_plain", &plain_arc, arc_mid),
        ("turned_plain", &plain_turned, rot.apply(arc_mid)),
    ] {
        let edge = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
            assert!(
                diag.gear1.is_clear(),
                "{frame_label}/{proofs:?}: plain R=120 outward-end plate must clear Gear 1, got {:?}",
                diag.gear1
            );
            assert_eq!(
                diag.refined.verdict,
                PlanVerdict::ProvedClear,
                "{frame_label}/{proofs:?}: expected ProvedClear, got {:?}",
                diag.refined
            );
        }
    }

    // 2. With blind shaft in the curved continuation: must NOT clear Gear 1 or return ProvedClear
    //    (both round r=6 and chamfer 6, axis + double-turned, Prove + Sample).
    let shaft_turned = transform_body(&with_shaft, &rot);
    for (frame_label, b, pt) in [
        ("axis_shaft", &with_shaft, arc_mid),
        ("turned_shaft", &shaft_turned, rot.apply(arc_mid)),
    ] {
        let edge = edge_near(b, pt, 0.2);
        let ask_variants = [
            (
                "round_r6",
                vec![BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(Length::from_mm(6.0)),
                    section: Section::Circle,
                }],
            ),
            (
                "chamfer_6",
                vec![BlendAsk {
                    edges: vec![edge],
                    size: Size::Chamfer(Chamfer::Equal(Length::from_mm(6.0))),
                    section: Section::Circle,
                }],
            ),
        ];
        for (kind_label, asks) in ask_variants {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag =
                    under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
                assert!(
                    !diag.gear1.is_clear(),
                    "{frame_label}/{kind_label}/{proofs:?}: curved outward-end shaft must NOT clear Gear 1"
                );
                assert_ne!(
                    diag.refined.verdict,
                    PlanVerdict::ProvedClear,
                    "{frame_label}/{kind_label}/{proofs:?}: curved outward-end shaft must NOT return ProvedClear, got {:?}",
                    diag.refined
                );
                assert!(
                    !diag.refined.foreign_obstructions.is_empty(),
                    "{frame_label}/{kind_label}/{proofs:?}: expected confirmed ForeignObstructionEvent in curved continuation, got {:?}",
                    diag.refined
                );
            }
        }
    }
}

/// Pass-6 Review Point 1: In-face (geodesic) edge curvature check.
/// - Cylinder `R = 3, H = 20`, top rim: `r = 3.9` and `r = 4.0` MUST flag `TightEdgeCurvature`
///   and NOT return `Clear` or `ProvedClear`; `r = 3.0` (exact dome) stays allowed (`Clear`).
/// - Blind hole floor edge `R = 3`, `r = 4.0`: MUST flag `TightEdgeCurvature`.
/// - Plate corner `R = 3` picked alone, `r = 4.0`: MUST flag `TightEdgeCurvature`.
#[test]
fn review_pass6_pt1_in_face_edge_curvature_cylinder_hole_and_corner() {
    let rot = double_turn();

    // 1. Cylinder R=3, H=20, whole top rim.
    let cyl = under(Proofs::Prove, |cx| {
        cylinder(
            &Frame::WORLD,
            Length::from_mm(3.0),
            Length::from_mm(20.0),
            cx,
        )
        .unwrap()
        .body
    });
    let cyl_turned = transform_body(&cyl, &rot);
    for (label, b, xform) in [("axis", &cyl, None), ("turned", &cyl_turned, Some(&rot))] {
        let top_rim: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                if let EdgeShape::Curve { curve, interval } = e.shape() {
                    let p = curve.point(interval.mid());
                    let local_p = xform.map_or(p, |xf| xf.inverse().unwrap().apply(p));
                    (local_p.z - 20.0).abs() < 0.2
                } else {
                    false
                }
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert!(!top_rim.is_empty());

        // Exact dome r = 3.0 stays Clear.
        let dome_asks = vec![BlendAsk {
            edges: top_rim.clone(),
            size: Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        }];
        let dome_diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &dome_asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            dome_diag.gear1.is_clear(),
            "cyl/{label}: dome r=3.0 on R=3 cylinder must stay Clear, got {:?}",
            dome_diag.gear1
        );

        // r = 3.9 and r = 4.0 must flag TightEdgeCurvature and NOT return ProvedClear.
        for r in [3.9, 4.0] {
            let asks = vec![BlendAsk {
                edges: top_rim.clone(),
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            }];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag =
                    under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
                assert!(
                    !diag.gear1.is_clear(),
                    "cyl/{label}/r={r}/{proofs:?}: must not clear Gear 1"
                );
                assert!(
                    diag.gear1
                        .flags()
                        .iter()
                        .any(|f| matches!(f, Gear1Flag::TightEdgeCurvature { .. })),
                    "cyl/{label}/r={r}/{proofs:?}: expected TightEdgeCurvature flag, got {:?}",
                    diag.gear1.flags()
                );
                assert_ne!(
                    diag.refined.verdict,
                    PlanVerdict::ProvedClear,
                    "cyl/{label}/r={r}/{proofs:?}: must not return ProvedClear"
                );
            }
        }
    }

    // 2. Blind hole floor edge R=3, r=4.0.
    let blind_hole = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(40.0),
                Length::from_mm(40.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let hole_f = Frame::from_axes(Point3::new(20.0, 20.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let hole = cylinder(&hole_f, Length::from_mm(3.0), Length::from_mm(15.0), cx)
            .unwrap()
            .body;
        boolean(&base, &hole, BooleanOp::Subtract, cx).unwrap().body
    });
    let bh_turned = transform_body(&blind_hole, &rot);
    for (label, b, xform) in [
        ("axis", &blind_hole, None),
        ("turned", &bh_turned, Some(&rot)),
    ] {
        let floor_edges: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                if let EdgeShape::Curve { curve, interval } = e.shape() {
                    let p = curve.point(interval.mid());
                    let lp = xform.map_or(p, |xf| xf.inverse().unwrap().apply(p));
                    (lp.z - 10.0).abs() < 0.2
                        && ((lp.x - 20.0).hypot(lp.y - 20.0) - 3.0).abs() < 0.2
                } else {
                    false
                }
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert!(!floor_edges.is_empty());
        let asks = vec![BlendAsk {
            edges: floor_edges,
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
            "blind_hole/{label}: R=3 floor r=4 must not be Clear/ProvedClear, got {:?}",
            diag.refined
        );
        assert!(
            diag.gear1
                .flags()
                .iter()
                .any(|f| matches!(f, Gear1Flag::TightEdgeCurvature { .. }))
        );
    }

    // 3. Plate corner R=3 picked alone, r=4.0.
    let corner_plate = under(Proofs::Prove, |cx| {
        let segs = vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(37.0, 0.0)),
            Segment::Arc {
                centre: Point2::new(37.0, 3.0),
                start: Point2::new(37.0, 0.0),
                end: Point2::new(40.0, 3.0),
                sense: Sense::Forward,
            },
            Segment::line(Point2::new(40.0, 3.0), Point2::new(40.0, 30.0)),
            Segment::line(Point2::new(40.0, 30.0), Point2::new(0.0, 30.0)),
            Segment::line(Point2::new(0.0, 30.0), Point2::new(0.0, 0.0)),
        ];
        let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(12.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let cp_turned = transform_body(&corner_plate, &rot);
    let c45 = 3.0 * (PI / 4.0).cos();
    let corner_mid = Point3::new(37.0 + c45, 3.0 - c45, 12.0);
    for (label, b, pt) in [
        ("axis", &corner_plate, corner_mid),
        ("turned", &cp_turned, rot.apply(corner_mid)),
    ] {
        let edge = edge_near(b, pt, 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
            "corner/{label}: lone R=3 corner r=4 must not be Clear/ProvedClear, got {:?}",
            diag.refined
        );
        assert!(
            diag.gear1
                .flags()
                .iter()
                .any(|f| matches!(f, Gear1Flag::TightEdgeCurvature { .. }))
        );
    }
}

/// Pass-6 Review Point 2: Tube `R_outer = 10, R_bore = 8, H = 10`, each rim split into two
/// half-circles, all 4 top edges rounded with `r = 1.5` (`3` on a `2`-wide wall). Bore seams
/// rotated `0°`, `45°`, and `90°` relative to outer seams MUST all detect colliding ribs (never
/// dropping collisions due to midpoint direction comparison).
#[test]
fn review_pass6_pt2_seam_rotated_tube_colliding_ribs() {
    for deg in [0.0_f64, 45.0, 90.0] {
        let ang = deg.to_radians();
        let tube = under(Proofs::Prove, |cx| {
            let outer = vec![
                Segment::Arc {
                    centre: Point2::ORIGIN,
                    start: Point2::new(10.0, 0.0),
                    end: Point2::new(-10.0, 0.0),
                    sense: Sense::Forward,
                },
                Segment::Arc {
                    centre: Point2::ORIGIN,
                    start: Point2::new(-10.0, 0.0),
                    end: Point2::new(10.0, 0.0),
                    sense: Sense::Forward,
                },
            ];
            let p0 = Point2::new(8.0 * ang.cos(), 8.0 * ang.sin());
            let p1 = Point2::new(-8.0 * ang.cos(), -8.0 * ang.sin());
            let bore = vec![
                Segment::Arc {
                    centre: Point2::ORIGIN,
                    start: p0,
                    end: p1,
                    sense: Sense::Reversed,
                },
                Segment::Arc {
                    centre: Point2::ORIGIN,
                    start: p1,
                    end: p0,
                    sense: Sense::Reversed,
                },
            ];
            let reg = Region::new(outer, vec![bore], cx.doc.resolution()).unwrap();
            extrude(
                &reg,
                &Frame::WORLD,
                Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
                cx,
            )
            .unwrap()
            .body
        });

        let top_edges: Vec<EdgeId> = tube
            .edges()
            .filter(|e| {
                if let EdgeShape::Curve { curve, interval } = e.shape() {
                    (curve.point(interval.mid()).z - 10.0).abs() < 0.2
                } else {
                    false
                }
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(
            top_edges.len(),
            4,
            "deg={deg}: expected 4 top half-circle edges"
        );

        let asks = vec![BlendAsk {
            edges: top_edges,
            size: Size::Radius(Length::from_mm(1.5)),
            section: Section::Circle,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(&tube, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(!diag.gear1.is_clear(), "deg={deg}: must escalate");
        assert_eq!(
            diag.refined.verdict,
            PlanVerdict::EventsFound,
            "deg={deg}: expected EventsFound, got {:?}",
            diag.refined
        );
        assert!(
            !diag.refined.colliding_ribs.is_empty(),
            "deg={deg}: expected colliding_ribs across 2-wide tube wall, got {:?}",
            diag.refined
        );
        assert!(
            diag.refined.smooth_slivers.is_empty(),
            "deg={deg}: must not emit spurious smooth_slivers, got {:?}",
            diag.refined.smooth_slivers
        );
    }
}

/// Pass-6 Review Point 5: Non-analytic curved NURBS support faces must NEVER be proved
/// curvature-fold-free from 5 sample stations (`UnprovedSupportFold` -> `Undecided`), while
/// provably planar NURBS copies of flat faces stay `Clear`.
#[test]
fn review_pass6_pt5_curved_nurbs_support_not_proved_clear() {
    // Curved NURBS support (nurbs_twin of cylinder R=10, H=20, top edge r=2).
    let cyl = under(Proofs::Prove, |cx| {
        cylinder(
            &Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(20.0),
            cx,
        )
        .unwrap()
        .body
    });
    let nurbs_cyl = scx_bodyq::nurbs_twin(&cyl, &[]).unwrap().body;
    let top_rim: Vec<EdgeId> = nurbs_cyl
        .edges()
        .filter(|e| {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                (curve.point(interval.mid()).z - 20.0).abs() < 0.2
            } else {
                false
            }
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!top_rim.is_empty());
    let asks = vec![BlendAsk {
        edges: top_rim,
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&nurbs_cyl, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag.gear1.is_clear(),
        "curved NURBS support must not claim Gear1Verdict::Clear from 5 samples"
    );
    assert!(
        diag.gear1
            .flags()
            .iter()
            .any(|f| matches!(f, Gear1Flag::UnprovedSupportFold { .. })),
        "expected UnprovedSupportFold flag on curved NURBS support, got {:?}",
        diag.gear1.flags()
    );
    assert_ne!(diag.refined.verdict, PlanVerdict::ProvedClear);
    assert!(
        diag.refined
            .undecided
            .iter()
            .any(|u| u.reason == UndecidedReason::UnprovedSupportFold)
    );

    // Provably planar NURBS copy of a plain block stays Clear!
    let plain_box = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(30.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let nurbs_box = scx_bodyq::nurbs_twin(&plain_box, &[]).unwrap().body;
    let e_box = edge_near(&nurbs_box, Point3::new(15.0, 0.0, 20.0), 0.2);
    let box_asks = vec![BlendAsk {
        edges: vec![e_box],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let box_diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&nurbs_box, &box_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        box_diag.gear1.is_clear(),
        "planar NURBS block should still prove fold-free and Clear, got {:?}",
        box_diag.gear1
    );
}

/// Pass-6 Review Point 6: Rounded-corner plate `100 x 60 x 10` (`R = 10`) escalated by a nearby
/// hole MUST NOT emit false `smooth_slivers` on the 8 smooth rounded-corner neighbors.
#[test]
fn review_pass6_pt6_rounded_corner_plate_no_false_slivers_when_escalated() {
    let outer = vec![
        Segment::line(Point2::new(10.0, 0.0), Point2::new(90.0, 0.0)),
        Segment::Arc {
            centre: Point2::new(90.0, 10.0),
            start: Point2::new(90.0, 0.0),
            end: Point2::new(100.0, 10.0),
            sense: Sense::Forward,
        },
        Segment::line(Point2::new(100.0, 10.0), Point2::new(100.0, 50.0)),
        Segment::Arc {
            centre: Point2::new(90.0, 50.0),
            start: Point2::new(100.0, 50.0),
            end: Point2::new(90.0, 60.0),
            sense: Sense::Forward,
        },
        Segment::line(Point2::new(90.0, 60.0), Point2::new(10.0, 60.0)),
        Segment::Arc {
            centre: Point2::new(10.0, 50.0),
            start: Point2::new(10.0, 60.0),
            end: Point2::new(0.0, 50.0),
            sense: Sense::Forward,
        },
        Segment::line(Point2::new(0.0, 50.0), Point2::new(0.0, 10.0)),
        Segment::Arc {
            centre: Point2::new(10.0, 10.0),
            start: Point2::new(0.0, 10.0),
            end: Point2::new(10.0, 0.0),
            sense: Sense::Forward,
        },
    ];
    let plate_with_close_hole = under(Proofs::Prove, |cx| {
        // Hole at (50, 3) radius 1.5 -> within r=4 of front top edge y=0, forcing escalation.
        let holes = vec![vec![Segment::circle(
            Point2::new(50.0, 3.0),
            1.5,
            Sense::Reversed,
        )]];
        let reg = Region::new(outer, holes, cx.doc.resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let c45 = 10.0 * (PI / 4.0).cos();
    let rim_mids = [
        Point3::new(50.0, 0.0, 10.0),
        Point3::new(90.0 + c45, 10.0 - c45, 10.0),
        Point3::new(100.0, 30.0, 10.0),
        Point3::new(90.0 + c45, 50.0 + c45, 10.0),
        Point3::new(50.0, 60.0, 10.0),
        Point3::new(10.0 - c45, 50.0 + c45, 10.0),
        Point3::new(0.0, 30.0, 10.0),
        Point3::new(10.0 - c45, 10.0 - c45, 10.0),
    ];
    let picked: Vec<EdgeId> = rim_mids
        .iter()
        .map(|&p| edge_near(&plate_with_close_hole, p, 0.2))
        .collect();
    let asks = vec![BlendAsk {
        edges: picked,
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&plate_with_close_hole, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(!diag.gear1.is_clear());
    assert!(
        diag.refined.smooth_slivers.is_empty(),
        "rounded-corner plate must not emit false smooth_slivers on corner neighbors, got {:?}",
        diag.refined.smooth_slivers
    );
}

/// Pass-6 Review Point 7: Tapered wall `5` high at one end and `10` at the other, `r = 5`.
/// Must NOT be reported as a fully collapsed face (`max_remaining_width == 0`) when `5 mm`
/// remain at the tall end.
#[test]
fn review_pass6_pt7_tapered_wall_collapsed_at_one_end_only() {
    let wall = under(Proofs::Prove, |cx| {
        let segs = vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(100.0, 0.0)),
            Segment::line(Point2::new(100.0, 0.0), Point2::new(100.0, 10.0)),
            Segment::line(Point2::new(100.0, 10.0), Point2::new(0.0, 5.0)),
            Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
        ];
        let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let f = Frame::from_axes(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        extrude(
            &reg,
            &f,
            Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
            cx,
        )
        .unwrap()
        .body
    });
    // Top sloping edge on front face (y=0, x=50, z=7.5 in the extruded frame).
    let edge = edge_near(&wall, Point3::new(50.0, 0.0, -7.5), 16.0);
    // Find exact sloping edge spanning height 5 -> 10 on one side face.
    let sloping = wall
        .edges()
        .find(|e| {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                let p0 = curve.point(interval.min());
                let p1 = curve.point(interval.max());
                let dz = (p1.z - p0.z).abs();
                let dx = (p1.x - p0.x).abs();
                dx > 90.0 && (dz - 5.0).abs() < 0.2
            } else {
                false
            }
        })
        .map_or(edge, scx_brep::Edge::id);

    let asks = vec![BlendAsk {
        edges: vec![sloping],
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&wall, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        diag.refined.collapsed_faces.is_empty(),
        "wall 5 high at one end and 10 at the other must not emit CollapsedFaceEvent, got {:?}",
        diag.refined.collapsed_faces
    );
}

/// Pass-6 Review Point 8: Variable-radius `EdgeLaw` (`1 -> 8` along `100 mm`) with a blind shaft
/// at `x = 3..5, y = 2..3, z <= 8` (`2 mm` under top; local `r <= 1.35`). Local evaluation must
/// NOT report confirmed obstructions from global `r_eff_max = 8` (and proves the shaft clear!).
#[test]
fn review_pass6_pt8_variable_radius_local_evaluation() {
    let body_axis = under(Proofs::Prove, |cx| {
        let plate = block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(30.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let sf = Frame::from_axes(Point3::new(3.0, 2.0, -2.0), Vec3::X, Vec3::Z).unwrap();
        let shaft = block(
            &sf,
            [
                Length::from_mm(2.0),
                Length::from_mm(1.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&plate, &shaft, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let rot = double_turn();
    let body_turned = transform_body(&body_axis, &rot);

    for (label, b, xform) in [
        ("axis", &body_axis, None),
        ("turned", &body_turned, Some(&rot)),
    ] {
        let mid_pt = xform.map_or(Point3::new(50.0, 0.0, 10.0), |xf| {
            xf.apply(Point3::new(50.0, 0.0, 10.0))
        });
        let edge = edge_near(b, mid_pt, 0.2);
        let p_small = xform.map_or(Point3::new(0.0, 0.0, 10.0), |xf| {
            xf.apply(Point3::new(0.0, 0.0, 10.0))
        });
        let [v0, v1] = b.edge(edge).unwrap().ends();
        let from_v = if b.vertex(v0).unwrap().point().distance(p_small)
            <= b.vertex(v1).unwrap().point().distance(p_small)
        {
            v0
        } else {
            v1
        };
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[Length::from_mm(1.0), Length::from_mm(8.0)],
            from_v,
        )
        .unwrap();
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::law(law),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
            assert!(
                diag.refined.foreign_obstructions.is_empty(),
                "{label}/{proofs:?}: variable-R 1->8 must NOT confirm obstruction on shaft at x=3..5, got {:?}",
                diag.refined.foreign_obstructions
            );
            assert_eq!(
                diag.refined.verdict,
                PlanVerdict::ProvedClear,
                "{label}/{proofs:?}: local de Casteljau re-clip should prove shaft clear, got {:?}",
                diag.refined
            );
        }
    }
}

/// Pass-6 Review Point 9 + `CodeRabbit` `footprint.rs:45, 133, 169, 175`:
/// - Very sharp `2.29°` wedge (`0.04 rad`, `r = 1`, true setback `~50 mm`) with a slot at `30 mm`
///   must NOT be capped at `20 mm` or return `Clear`/`ProvedClear`.
/// - `LeadIn` flare applies to `Size::Touches` only (not `Size::Radius`).
/// - `Measure::ChordWidth` `EdgeLaw` converts chord width to ball radius.
#[test]
fn review_pass6_pt9_sharp_wedge_and_footprint_laws() {
    // 1. Footprint unit checks for sharp angle, LeadIn gating, and ChordWidth EdgeLaw.
    let theta = 2.29_f64.to_radians(); // ~0.04 rad -> setback ~ 1 / tan(0.02) ~ 50.0 mm
    let dummy_box = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(10.0),
                Length::from_mm(10.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let dummy_edge = dummy_box.edges().next().unwrap().id();
    let dummy_v = dummy_box.edge(dummy_edge).unwrap().ends()[0];

    let sharp_ask = BlendAsk {
        edges: vec![dummy_edge],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let sharp_fp = FootprintRange::from_ask(&sharp_ask, theta);
    assert!(
        sharp_fp.setback_reach > 49.0 && sharp_fp.setback_reach < 51.0,
        "expected ~50 mm setback at 2.29°, got {}",
        sharp_fp.setback_reach
    );

    let lead_section = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(LeadIn::USUAL),
    };
    let rad_lead = FootprintRange::from_ask(
        &BlendAsk {
            edges: vec![dummy_edge],
            size: Size::Radius(Length::from_mm(2.0)),
            section: lead_section,
        },
        0.5 * PI,
    );
    assert!(
        (rad_lead.flare_factor - 1.0).abs() < 1.0e-12 && (rad_lead.r_eff_max - 2.0).abs() < 1.0e-12,
        "Size::Radius must not apply LeadIn flare, got {rad_lead:?}"
    );
    let touch_lead = FootprintRange::from_ask(
        &BlendAsk {
            edges: vec![dummy_edge],
            size: Size::Touches(Length::from_mm(2.0)),
            section: lead_section,
        },
        0.5 * PI,
    );
    assert!(
        touch_lead.flare_factor > 1.5 && touch_lead.r_eff_max > 3.0,
        "Size::Touches must apply LeadIn flare, got {touch_lead:?}"
    );

    let chord_law = EdgeLaw::new(
        Measure::ChordWidth,
        LawRound::CrossSection,
        &[Length::from_mm(4.0), Length::from_mm(4.0)],
        dummy_v,
    )
    .unwrap();
    let chord_fp = FootprintRange::from_ask(
        &BlendAsk {
            edges: vec![dummy_edge],
            size: Size::law(chord_law),
            section: Section::Circle,
        },
        0.5 * PI,
    );
    let expected_r = 0.5 * 4.0 / (0.25 * PI).cos(); // 2 * sqrt(2) ~ 2.8284
    assert!(
        (chord_fp.r_eff_max - expected_r).abs() < 1.0e-9,
        "Measure::ChordWidth EdgeLaw must convert to radius {expected_r}, got {}",
        chord_fp.r_eff_max
    );

    // 2. Geometric 2.29° wedge (`tan(theta) = 0.04`) with a slot at x = 30..35: r = 1 has setback ~50
    //    so it reaches right across the slot at 30 mm (must escalate and NOT return ProvedClear!).
    let wedge_with_slot = under(Proofs::Prove, |cx| {
        let len = 80.0;
        let h_far = len * theta.tan(); // ~3.2 mm at x = 80
        let segs = vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(len, 0.0)),
            Segment::line(Point2::new(len, 0.0), Point2::new(len, h_far)),
            Segment::line(Point2::new(len, h_far), Point2::new(0.0, 0.0)),
        ];
        let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let wedge = extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(40.0)),
            cx,
        )
        .unwrap()
        .body;
        let sf = Frame::from_axes(Point3::new(30.0, -2.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let slot = block(
            &sf,
            [
                Length::from_mm(5.0),
                Length::from_mm(10.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&wedge, &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let sharp_edge = edge_near(&wedge_with_slot, Point3::new(0.0, 0.0, 20.0), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![sharp_edge],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&wedge_with_slot, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
        "2.29° sharp wedge with slot at 30 mm (setback ~50 mm) must not return Clear/ProvedClear, got {:?}",
        diag.refined
    );
}

/// Pass-6 Review Point 10: Bare `R = 120` arc plate (no shaft) must remain `Clear` / `ProvedClear`
/// across arbitrary 3D rotations and translations (never degrading to `Undecided` when turned).
#[test]
fn review_pass6_pt10_bare_r120_arc_plate_rotation_invariant() {
    let a40 = 40.0_f64.to_radians();
    let p_arc_end = Point2::new(120.0 * a40.cos(), 120.0 * a40.sin());
    let plain_arc = under(Proofs::Prove, |cx| {
        let segs = vec![
            Segment::Arc {
                centre: Point2::ORIGIN,
                start: Point2::new(120.0, 0.0),
                end: p_arc_end,
                sense: Sense::Forward,
            },
            Segment::line(p_arc_end, Point2::ORIGIN),
            Segment::line(Point2::ORIGIN, Point2::new(0.0, -60.0)),
            Segment::line(Point2::new(0.0, -60.0), Point2::new(100.0, -60.0)),
            Segment::line(Point2::new(100.0, -60.0), Point2::new(120.0, 0.0)),
        ];
        let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
        .unwrap()
        .body
    });
    let a20 = 20.0_f64.to_radians();
    let arc_mid = Point3::new(120.0 * a20.cos(), 120.0 * a20.sin(), 10.0);

    let turns = [
        ("identity", Affine::IDENTITY),
        ("double_turn", double_turn()),
        (
            "tilted_45_30",
            Affine::rotation(Point3::new(3.0, 7.0, 11.0), Vec3::new(0.8, 0.6, 0.0), 0.785).unwrap()
                * Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.523).unwrap(),
        ),
        (
            "steep_90_60",
            Affine::rotation(
                Point3::new(-10.0, 20.0, -5.0),
                Vec3::new(0.3, 0.5, 0.8),
                1.37,
            )
            .unwrap(),
        ),
    ];

    for (label, xf) in turns {
        let body = transform_body(&plain_arc, &xf);
        let edge = edge_near(&body, xf.apply(arc_mid), 0.2);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(6.0)),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| {
                diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                diag.gear1.is_clear(),
                "{label}/{proofs:?}: bare R=120 plate must clear Gear 1 in every pose, got {:?}",
                diag.gear1
            );
            assert_eq!(
                diag.refined.verdict,
                PlanVerdict::ProvedClear,
                "{label}/{proofs:?}: bare R=120 plate must return ProvedClear in every pose"
            );
        }
    }
}

/// Pass-8 Item (A): Oblique-cut cylinder bars (`60°` and `45°` plane cuts, variable dihedral
/// around the elliptical rim) must never return `Clear`/`ProvedClear` on a shaft pierced by the
/// acute-end blend across ALL three seam placements (`closed`, halves at `x = ±10`, halves at
/// `y = ±10`), square and turned, both proof modes; and a deeper safe shaft (`z = 41`) must NOT
/// emit a false foreign obstruction.
#[test]
fn review_pass8_pt1_oblique_cut_bar_all_three_seams_and_45deg() {
    let build_bar_with_seam = |seam_mode: &str, cut_deg: f64, shaft_x: f64, shaft_top_z: f64| {
        under(Proofs::Prove, |cx| {
            let cyl = match seam_mode {
                "closed" => {
                    cylinder(
                        &Frame::WORLD,
                        Length::from_mm(10.0),
                        Length::from_mm(65.0),
                        cx,
                    )
                    .unwrap()
                    .body
                }
                "halves_x" => {
                    let segs = vec![
                        Segment::Arc {
                            centre: Point2::ORIGIN,
                            start: Point2::new(10.0, 0.0),
                            end: Point2::new(-10.0, 0.0),
                            sense: Sense::Forward,
                        },
                        Segment::Arc {
                            centre: Point2::ORIGIN,
                            start: Point2::new(-10.0, 0.0),
                            end: Point2::new(10.0, 0.0),
                            sense: Sense::Forward,
                        },
                    ];
                    let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
                    extrude(
                        &reg,
                        &Frame::WORLD,
                        Span::new(Length::from_mm(0.0), Length::from_mm(65.0)),
                        cx,
                    )
                    .unwrap()
                    .body
                }
                _ => {
                    let segs = vec![
                        Segment::Arc {
                            centre: Point2::ORIGIN,
                            start: Point2::new(0.0, 10.0),
                            end: Point2::new(0.0, -10.0),
                            sense: Sense::Forward,
                        },
                        Segment::Arc {
                            centre: Point2::ORIGIN,
                            start: Point2::new(0.0, -10.0),
                            end: Point2::new(0.0, 10.0),
                            sense: Sense::Forward,
                        },
                    ];
                    let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
                    extrude(
                        &reg,
                        &Frame::WORLD,
                        Span::new(Length::from_mm(0.0), Length::from_mm(65.0)),
                        cx,
                    )
                    .unwrap()
                    .body
                }
            };
            // Cut off everything above `z = 30 + x * tan(cut_deg)`.
            let rad = cut_deg.to_radians();
            let n_cut = Vec3::new(-rad.sin(), 0.0, rad.cos());
            let x_cut = Vec3::new(rad.cos(), 0.0, rad.sin());
            let cut_frame = Frame::new(Point3::new(0.0, 0.0, 30.0), n_cut, x_cut).unwrap();
            let cutter = block(
                &Frame::new(
                    cut_frame.origin() - x_cut * 40.0 - Vec3::Y * 40.0,
                    n_cut,
                    x_cut,
                )
                .unwrap(),
                [
                    Length::from_mm(80.0),
                    Length::from_mm(80.0),
                    Length::from_mm(80.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let bar = boolean(&cyl, &cutter, BooleanOp::Subtract, cx)
                .unwrap()
                .body;

            // Blind shaft from below (`z = -1..shaft_top_z`) of radius 0.2 at `(shaft_x, 0)`.
            let shaft_frame =
                Frame::new(Point3::new(shaft_x, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
            let shaft = cylinder(
                &shaft_frame,
                Length::from_mm(0.2),
                Length::from_mm(shaft_top_z + 1.0),
                cx,
            )
            .unwrap()
            .body;
            boolean(&bar, &shaft, BooleanOp::Subtract, cx).unwrap().body
        })
    };

    let rot = double_turn();
    // 1. 60-deg cut bar with hitting shaft z=42.5 across ALL THREE seam placements.
    for seam_mode in ["closed", "halves_x", "halves_y"] {
        let bar_hit = build_bar_with_seam(seam_mode, 60.0, 8.6, 42.5);
        let bar_hit_turned = transform_body(&bar_hit, &rot);
        let bar_safe = build_bar_with_seam(seam_mode, 60.0, 8.6, 41.0);

        for (label, body, xf) in [
            ("axis", &bar_hit, Affine::IDENTITY),
            ("turned", &bar_hit_turned, rot),
        ] {
            // Collect all elliptical top-rim edges (bordering the oblique plane near z = 30 + x*tan(60)).
            let rim_edges: Vec<_> = body
                .edges()
                .filter(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let p = xf.inverse().unwrap().apply(curve.point(interval.mid()));
                    let r_xy = (p.x * p.x + p.y * p.y).sqrt();
                    let z_plane = 30.0 + p.x * 60.0_f64.to_radians().tan();
                    (r_xy - 10.0).abs() < 0.05 && (p.z - z_plane).abs() < 0.05
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert!(
                !rim_edges.is_empty(),
                "{seam_mode}/{label}: found no rim edges"
            );
            let asks = vec![BlendAsk {
                edges: rim_edges,
                size: Size::Radius(Length::from_mm(2.0)),
                section: Section::Circle,
            }];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag = under(proofs, |cx| {
                    diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
                })
                .unwrap();
                assert!(
                    !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
                    "{seam_mode}/{label}/{proofs:?}: 60-deg bar z=42.5 shaft must NEVER be Clear/ProvedClear, got {:?} / {:?}",
                    diag.gear1,
                    diag.refined.verdict
                );
                assert!(
                    !diag.refined.foreign_obstructions.is_empty(),
                    "{seam_mode}/{label}/{proofs:?}: 60-deg bar z=42.5 shaft should be detected as ForeignObstructionEvent, got {:?}",
                    diag.refined
                );
            }
        }

        // Safe shaft ending at z=41.0 lies below the round arc -> must NOT confirm a shaft collision!
        let safe_rim: Vec<_> = bar_safe
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let p = curve.point(interval.mid());
                let r_xy = (p.x * p.x + p.y * p.y).sqrt();
                let z_plane = 30.0 + p.x * 60.0_f64.to_radians().tan();
                (r_xy - 10.0).abs() < 0.05 && (p.z - z_plane).abs() < 0.05
            })
            .map(scx_brep::Edge::id)
            .collect();
        let safe_asks = vec![BlendAsk {
            edges: safe_rim,
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        let diag_safe = under(Proofs::Prove, |cx| {
            diagnose_tier3(&bar_safe, &safe_asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            diag_safe.refined.foreign_obstructions.is_empty(),
            "{seam_mode}: 60-deg bar safe shaft z=41.0 must NOT report a false shaft collision, got {:?}",
            diag_safe.refined.foreign_obstructions
        );
    }

    // 2. 45-deg cut bar with hitting shaft at x=9.0 up to z=37.8.
    let bar45 = build_bar_with_seam("closed", 45.0, 9.0, 37.8);
    let rim45: Vec<_> = bar45
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            let r_xy = (p.x * p.x + p.y * p.y).sqrt();
            let z_plane = 30.0 + p.x;
            (r_xy - 10.0).abs() < 0.05 && (p.z - z_plane).abs() < 0.05
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim45.is_empty());
    let asks45 = vec![BlendAsk {
        edges: rim45,
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let diag45 = under(Proofs::Prove, |cx| {
        diagnose_tier3(&bar45, &asks45, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag45.gear1.is_clear() && diag45.refined.verdict != PlanVerdict::ProvedClear,
        "45-deg bar z=37.8 shaft must not be Clear/ProvedClear, got {:?} / {:?}",
        diag45.gear1,
        diag45.refined.verdict
    );
    assert!(
        !diag45.refined.foreign_obstructions.is_empty(),
        "45-deg bar z=37.8 shaft should be confirmed as ForeignObstructionEvent, got {:?}",
        diag45.refined
    );
}

/// Pass-8 Item (B): Asymmetric `Chamfer::Distances(4, 12)` on a `120°` wedge must NOT be clipped
/// by the variable-radius circular re-clip. Shaft `y in [-4.35, -4.15]` up to `z = 22` is detected
/// (not `ProvedClear`), while lower shaft up to `z = 21` is `ProvedClear`, square and turned, both
/// proof modes.
#[test]
fn review_pass8_pt2_asymmetric_chamfer_120deg_wedge_shafts() {
    let build_wedge_with_shaft = |shaft_top_z: f64| {
        under(Proofs::Prove, |cx| {
            // (y, z) cross-section extruded 40 mm along X:
            // flat top y = 0..30 at z = 30, 60-deg-from-horizontal slope (120-deg interior angle)
            // descending toward -y: at y = -15, z = 30 - 15 * tan(60 deg) = 4.019.
            let y_slope = -15.0_f64;
            let z_slope = 30.0 - 15.0 * 60.0_f64.to_radians().tan();
            let pts = [
                Point2::new(y_slope, 0.0),
                Point2::new(30.0, 0.0),
                Point2::new(30.0, 30.0),
                Point2::new(0.0, 30.0),
                Point2::new(y_slope, z_slope),
            ];
            let segs: Vec<Segment> = pts
                .iter()
                .zip(pts.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(a, b))
                .collect();
            let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
            let profile_frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
            let wedge = extrude(
                &reg,
                &profile_frame,
                Span::new(Length::from_mm(0.0), Length::from_mm(40.0)),
                cx,
            )
            .unwrap()
            .body;

            // Blind rectangular shaft from below: x in [10, 30], y in [-4.35, -4.15], z in [-1, shaft_top_z].
            let shaft_frame = Frame::new(Point3::new(10.0, -4.35, -1.0), Vec3::Z, Vec3::X).unwrap();
            let shaft = block(
                &shaft_frame,
                [
                    Length::from_mm(20.0),
                    Length::from_mm(0.20),
                    Length::from_mm(shaft_top_z + 1.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&wedge, &shaft, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    };

    let rot = double_turn();
    let hit_body = build_wedge_with_shaft(22.0);
    let hit_turned = transform_body(&hit_body, &rot);
    let clear_body = build_wedge_with_shaft(21.0);
    let clear_turned = transform_body(&clear_body, &rot);

    for (expect_hit, label, body, xf) in [
        (true, "hit_axis", &hit_body, Affine::IDENTITY),
        (true, "hit_turned", &hit_turned, rot),
        (false, "clear_axis", &clear_body, Affine::IDENTITY),
        (false, "clear_turned", &clear_turned, rot),
    ] {
        let edge = edge_near(body, xf.apply(Point3::new(20.0, 0.0, 30.0)), 0.2);
        let [f0, f1] = body.edge_face_pair(edge).unwrap();
        let top_face = [f0, f1]
            .into_iter()
            .find(|&fid| {
                let f = body.face(fid).unwrap();
                let uvb = f.uv_box().unwrap();
                let mid = f.surface().point(Point2::new(
                    0.5 * (uvb.min().x + uvb.max().x),
                    0.5 * (uvb.min().y + uvb.max().y),
                ));
                let local = xf.inverse().unwrap().apply(mid);
                local.y > 5.0 && (local.z - 30.0).abs() < 0.1
            })
            .unwrap();
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(4.0),
                second: Length::from_mm(12.0),
                along: top_face,
            }),
            section: Section::Chord,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| {
                diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            if expect_hit {
                assert!(
                    !diag.gear1.is_clear() && diag.refined.verdict == PlanVerdict::EventsFound,
                    "{label}/{proofs:?}: asymmetric (4,12) chamfer must detect z=22 shaft, got {:?} / {:?}",
                    diag.gear1,
                    diag.refined
                );
                assert!(
                    !diag.refined.foreign_obstructions.is_empty(),
                    "{label}/{proofs:?}: expected ForeignObstructionEvent on z=22 shaft"
                );
            } else {
                assert_eq!(
                    diag.refined.verdict,
                    PlanVerdict::ProvedClear,
                    "{label}/{proofs:?}: lower shaft z=21 must be ProvedClear, got {:?}",
                    diag.refined
                );
            }
        }
    }
}

/// Pass-8 Item (C): Placed variable-radius law (`1..8` placed via `EdgeLaw::placed` so the edge
/// reads the second half `4.5..8`) on `100 x 40 x 30` box must catch a blind shaft at
/// `x in [3, 5], y in [2, 3], z <= 29.85` (not `ProvedClear`), while a lower shaft `z <= 27` is
/// `ProvedClear`, square and turned, both proof modes.
#[test]
fn review_pass8_pt3_placed_law_second_half_shafts() {
    let build_box_with_shaft = |shaft_top_z: f64| {
        under(Proofs::Prove, |cx| {
            let b = block(
                &Frame::WORLD,
                [
                    Length::from_mm(100.0),
                    Length::from_mm(40.0),
                    Length::from_mm(30.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let shaft_frame = Frame::new(Point3::new(3.0, 2.0, -1.0), Vec3::Z, Vec3::X).unwrap();
            let shaft = block(
                &shaft_frame,
                [
                    Length::from_mm(2.0),
                    Length::from_mm(1.0),
                    Length::from_mm(shaft_top_z + 1.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&b, &shaft, BooleanOp::Subtract, cx).unwrap().body
        })
    };

    let rot = double_turn();
    let hit_body = build_box_with_shaft(29.85);
    let hit_turned = transform_body(&hit_body, &rot);
    let clear_body = build_box_with_shaft(27.0);
    let clear_turned = transform_body(&clear_body, &rot);

    for (expect_hit, label, body, xf) in [
        (true, "hit_axis", &hit_body, Affine::IDENTITY),
        (true, "hit_turned", &hit_turned, rot),
        (false, "clear_axis", &clear_body, Affine::IDENTITY),
        (false, "clear_turned", &clear_turned, rot),
    ] {
        let edge = edge_near(body, xf.apply(Point3::new(50.0, 0.0, 30.0)), 0.2);
        let ev = body.edge(edge).unwrap();
        let EdgeShape::Curve { curve, interval } = ev.shape() else {
            panic!("expected curve");
        };
        let p_lo = xf.inverse().unwrap().apply(curve.point(interval.min()));
        let p_hi = xf.inverse().unwrap().apply(curve.point(interval.max()));
        let ends = ev.ends();
        let (v_start, place_at) = if p_lo.x < p_hi.x {
            let span = interval.max() - interval.min();
            (ends[0], [interval.min() - span, interval.max()])
        } else {
            let span = interval.max() - interval.min();
            (ends[1], [interval.max() + span, interval.min()])
        };
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[Length::from_mm(1.0), Length::from_mm(8.0)],
            v_start,
        )
        .unwrap()
        .placed(edge, place_at);
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::law(law),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| {
                diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            if expect_hit {
                assert!(
                    !diag.gear1.is_clear() && diag.refined.verdict == PlanVerdict::EventsFound,
                    "{label}/{proofs:?}: placed law (4.5..8) must detect z=29.85 shaft, got {:?} / {:?}",
                    diag.gear1,
                    diag.refined
                );
                assert!(
                    !diag.refined.foreign_obstructions.is_empty(),
                    "{label}/{proofs:?}: expected ForeignObstructionEvent on z=29.85 shaft"
                );
            } else {
                assert_eq!(
                    diag.refined.verdict,
                    PlanVerdict::ProvedClear,
                    "{label}/{proofs:?}: lower shaft z=27 must be ProvedClear, got {:?}",
                    diag.refined
                );
            }
        }
    }
}

/// Pass-8 Items (E), (F), (H):
/// - (E) Near-`pi/2` `Chamfer::DistanceAngle(1, pi/2 - 0.00005)` computes `[1, ~20000]` instead of
///   falling back to `[1, 1]`, and escalates on a finite block.
/// - (F) Half-frustum `2 -> 20`, height `100`, generator rounded with `EdgeLaw(1 -> 8)` must NOT
///   emit a false confirmed `SwallowtailEvent` (local radius stays below local curvature radius).
/// - (H) `Size::Radius(1) + Section::Chord` uses the exact triangular chord cut (`x + y <= 1` at
///   `90°`), clearing a blind cavity at inward offsets `(0.6, 0.6)` just like `Chamfer::Equal(1)`.
#[test]
fn review_pass8_pt4_distance_angle_frustum_law_and_radius_chord() {
    // 1. Item (E): DistanceAngle(1, pi/2 - 0.00005) at 90 degrees -> setback ~20000 mm.
    let box_body = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(100.0),
                Length::from_mm(40.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let box_edge = edge_near(&box_body, Point3::new(50.0, 0.0, 20.0), 0.2);
    let faces = box_body.edge_face_pair(box_edge).unwrap();
    let ordered = if faces[0] <= faces[1] {
        faces
    } else {
        [faces[1], faces[0]]
    };
    let da_ask = BlendAsk {
        edges: vec![box_edge],
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: Length::from_mm(1.0),
            angle: std::f64::consts::FRAC_PI_2 - 5.0e-5,
            along: ordered[0],
        }),
        section: Section::Chord,
    };
    let fp = FootprintRange::from_ask_for_faces(&da_ask, ordered, std::f64::consts::FRAC_PI_2);
    assert!(
        fp.face_setbacks[1] > 19_000.0,
        "expected ~20000 mm setback for DistanceAngle(1, pi/2 - 5e-5), got {:?}",
        fp.face_setbacks
    );
    let da_diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&box_body, &[da_ask], &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !da_diag.gear1.is_clear(),
        "DistanceAngle(1, pi/2 - 5e-5) on 40 mm wide block must escalate, got {:?}",
        da_diag.gear1
    );

    // 2. Item (F): Half-frustum 2->20, height 100, generator rounded with EdgeLaw 1->8 ->
    //    local radius stays strictly below local curvature radius -> ZERO false SwallowtailEvent!
    let half_frustum = under(Proofs::Prove, |cx| {
        let frust = cone(
            &Frame::WORLD,
            [Length::from_mm(2.0), Length::from_mm(20.0)],
            Length::from_mm(100.0),
            cx,
        )
        .unwrap()
        .body;
        let cutter_frame = Frame::new(Point3::new(-30.0, -30.0, -5.0), Vec3::Z, Vec3::X).unwrap();
        let cutter = block(
            &cutter_frame,
            [
                Length::from_mm(60.0),
                Length::from_mm(30.0),
                Length::from_mm(110.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&frust, &cutter, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let gen_edge = edge_near(&half_frustum, Point3::new(11.0, 0.0, 50.0), 0.5);
    let gen_ends = half_frustum.edge(gen_edge).unwrap().ends();
    let v_bottom = if half_frustum.vertex(gen_ends[0]).unwrap().point().z
        < half_frustum.vertex(gen_ends[1]).unwrap().point().z
    {
        gen_ends[0]
    } else {
        gen_ends[1]
    };
    let frust_law = EdgeLaw::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[Length::from_mm(1.0), Length::from_mm(8.0)],
        v_bottom,
    )
    .unwrap();
    let frust_asks = vec![BlendAsk {
        edges: vec![gen_edge],
        size: Size::law(frust_law),
        section: Section::Circle,
    }];
    let frust_diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&half_frustum, &frust_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        frust_diag.refined.swallowtails.is_empty(),
        "half-frustum 2->20 with 1->8 law must NOT emit false SwallowtailEvent, got {:?}",
        frust_diag.refined.swallowtails
    );

    // 3. Item (H): Size::Radius(1) + Section::Chord clears a blind cavity at inward offsets
    //    (0.6, 0.6) (sum 1.2 > 1.0) just like Chamfer::Equal(1) + Section::Chord, while catching
    //    a cavity reaching (0.35, 0.35) (sum 0.7 < 1.0).
    let build_chord_pocket = |in_y: f64, in_z: f64| {
        under(Proofs::Prove, |cx| {
            let b = block(
                &Frame::WORLD,
                [
                    Length::from_mm(40.0),
                    Length::from_mm(20.0),
                    Length::from_mm(10.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            let p_frame = Frame::new(Point3::new(15.0, in_y, -1.0), Vec3::Z, Vec3::X).unwrap();
            let p = block(
                &p_frame,
                [
                    Length::from_mm(10.0),
                    Length::from_mm(0.2),
                    Length::from_mm(10.0 - in_z + 1.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&b, &p, BooleanOp::Subtract, cx).unwrap().body
        })
    };
    let clear_pocket = build_chord_pocket(0.6, 0.6);
    let hit_pocket = build_chord_pocket(0.35, 0.35);

    let clear_edge = edge_near(&clear_pocket, Point3::new(20.0, 0.0, 10.0), 0.2);
    for size in [
        Size::Radius(Length::from_mm(1.0)),
        Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
    ] {
        let asks = vec![BlendAsk {
            edges: vec![clear_edge],
            size,
            section: Section::Chord,
        }];
        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(&clear_pocket, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert_eq!(
            diag.refined.verdict,
            PlanVerdict::ProvedClear,
            "Section::Chord must clear (0.6, 0.6) blind cavity, got {:?}",
            diag.refined
        );
    }

    let hit_edge = edge_near(&hit_pocket, Point3::new(20.0, 0.0, 10.0), 0.2);
    let hit_asks = vec![BlendAsk {
        edges: vec![hit_edge],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Chord,
    }];
    let hit_diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&hit_pocket, &hit_asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        hit_diag.refined.verdict == PlanVerdict::EventsFound
            && !hit_diag.refined.foreign_obstructions.is_empty(),
        "Size::Radius(1) + Section::Chord must detect (0.35, 0.35) blind cavity, got {:?}",
        hit_diag.refined
    );
}

/// Pass-9 Body 1: Support bending toward the rolling ball (`r / tan(theta/2)` underestimates reach).
/// - Half-sphere `R = 10` on its flat (`h = 0`), hole `r = 0.2` radially into the sphere at
///   `z = 4.5` (~1 mm deep), across hole angles `0°, 50°, 90°, 170°` (including sphere seam):
///   - `r = 4` (exact sphere reach `7.14`, flat reach `5.53`) catches the hole (square & turned,
///     both proof modes; never `ProvedClear`).
///   - `r = 2` (exact sphere reach `2.52`) clears the hole (`ProvedClear` when square, zero false
///     `ForeignObstructionEvent` when turned).
/// - Sphere cap at `h = 5` (`R = 10, z >= 5`), `r = 2` (exact flat setback `4.79` vs planar
///   `3.46`): a blind shaft into the flat at `rho = 4.2` (`4.46` from rim) is caught (never
///   `ProvedClear`), while a hole at `rho = 1.0` (`7.66` from rim) has zero false collisions.
#[test]
fn review_pass9_pt1_curved_support_half_sphere_and_cap_reach() {
    let build_cut_sphere = |cut_z: f64| {
        under(Proofs::Prove, |cx| {
            let ball = sphere(&Frame::WORLD, Length::from_mm(10.0), cx)
                .unwrap()
                .body;
            let cut_frame =
                Frame::new(Point3::new(-15.0, -15.0, cut_z - 30.0), Vec3::Z, Vec3::X).unwrap();
            let cutter = block(
                &cut_frame,
                [
                    Length::from_mm(30.0),
                    Length::from_mm(30.0),
                    Length::from_mm(30.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&ball, &cutter, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    };

    let rot = double_turn();
    let half_ball = build_cut_sphere(0.0);

    // 1. Half-sphere h = 0 with radial hole r = 0.2 at z = 4.5 across angles 0°, 50°, 90°, 170°.
    for deg in [0.0_f64, 50.0, 90.0, 170.0] {
        let ang = deg.to_radians();
        let radial = Vec3::new(ang.cos(), ang.sin(), 0.0);
        let hole_origin = Point3::new(7.9 * ang.cos(), 7.9 * ang.sin(), 4.5);
        let hole_frame = Frame::new(hole_origin, radial, Vec3::Z).unwrap();
        let body = under(Proofs::Prove, |cx| {
            let hole = cylinder(&hole_frame, Length::from_mm(0.2), Length::from_mm(3.5), cx)
                .unwrap()
                .body;
            boolean(&half_ball, &hole, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let turned = transform_body(&body, &rot);

        for (is_turned, label, b, xf) in [
            (false, "square", &body, Affine::IDENTITY),
            (true, "turned", &turned, rot),
        ] {
            let rim_edges: Vec<EdgeId> = b
                .edges()
                .filter(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let mid = xf
                        .inverse()
                        .unwrap()
                        .apply(curve.point(0.5 * (interval.min() + interval.max())));
                    mid.z.abs() < 0.05 && (mid.x.hypot(mid.y) - 10.0).abs() < 0.05
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert!(!rim_edges.is_empty(), "expected rim edges on half-sphere");

            // r = 4: swallows the hole at z = 4.5 (must NEVER be Clear / ProvedClear).
            let asks_r4 = vec![BlendAsk {
                edges: rim_edges.clone(),
                size: Size::Radius(Length::from_mm(4.0)),
                section: Section::Circle,
            }];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag = under(proofs, |cx| {
                    diagnose_tier3(b, &asks_r4, &CpuSpatialOracle, cx)
                })
                .unwrap();
                assert!(
                    !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
                    "half-sphere r=4 deg={deg} {label}/{proofs:?}: must not be ProvedClear, got {:?} / {:?}",
                    diag.gear1,
                    diag.refined
                );
                assert!(
                    !diag.refined.foreign_obstructions.is_empty()
                        || !diag.refined.cliff_hold_lines.is_empty(),
                    "half-sphere r=4 deg={deg} {label}/{proofs:?}: expected concrete event (cliff or foreign obstruction) for hole at z=4.5, got {:?}",
                    diag.refined
                );
            }

            // r = 2: hole at z = 4.5 is strictly outside reach (2.52 < 4.41).
            let asks_r2 = vec![BlendAsk {
                edges: rim_edges,
                size: Size::Radius(Length::from_mm(2.0)),
                section: Section::Circle,
            }];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag = under(proofs, |cx| {
                    diagnose_tier3(b, &asks_r2, &CpuSpatialOracle, cx)
                })
                .unwrap();
                assert!(
                    diag.refined.foreign_obstructions.is_empty()
                        && diag.refined.cliff_hold_lines.is_empty(),
                    "half-sphere r=2 deg={deg} {label}/{proofs:?}: must NOT flag hole at z=4.5, got {:?}",
                    diag.refined
                );
                if !is_turned {
                    assert!(
                        diag.gear1.is_clear() && diag.refined.verdict == PlanVerdict::ProvedClear,
                        "half-sphere r=2 deg={deg} square/{proofs:?}: expected Clear/ProvedClear, got {:?} / {:?}",
                        diag.gear1,
                        diag.refined
                    );
                }
            }
        }
    }

    // 2. Sphere cap h = 5, r = 2: exact flat contact setback is 4.787 (vs 3.464 planar).
    let cap_h5 = build_cut_sphere(5.0);
    let cap_hit = under(Proofs::Prove, |cx| {
        // Blind hole in the flat at rho = 4.2 (distance 8.660 - 4.2 = 4.460 < 4.787, > 3.464).
        let hf = Frame::new(Point3::new(4.2, 0.0, 4.5), Vec3::Z, Vec3::X).unwrap();
        let h = cylinder(&hf, Length::from_mm(0.2), Length::from_mm(1.5), cx)
            .unwrap()
            .body;
        boolean(&cap_h5, &h, BooleanOp::Subtract, cx).unwrap().body
    });
    let cap_hit_turned = transform_body(&cap_hit, &rot);
    let cap_clear = under(Proofs::Prove, |cx| {
        // Blind hole at rho = 1.0 (distance 7.660 > 4.787, strictly clear).
        let hf = Frame::new(Point3::new(1.0, 0.0, 4.5), Vec3::Z, Vec3::X).unwrap();
        let h = cylinder(&hf, Length::from_mm(0.2), Length::from_mm(1.5), cx)
            .unwrap()
            .body;
        boolean(&cap_h5, &h, BooleanOp::Subtract, cx).unwrap().body
    });

    for (expect_hit, label, b, xf) in [
        (true, "cap_h5_hit_square", &cap_hit, Affine::IDENTITY),
        (true, "cap_h5_hit_turned", &cap_hit_turned, rot),
        (false, "cap_h5_clear_square", &cap_clear, Affine::IDENTITY),
    ] {
        let rim_rho = (100.0_f64 - 25.0).sqrt();
        let rim_edges: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let mid = xf
                    .inverse()
                    .unwrap()
                    .apply(curve.point(0.5 * (interval.min() + interval.max())));
                (mid.z - 5.0).abs() < 0.05 && (mid.x.hypot(mid.y) - rim_rho).abs() < 0.05
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert!(!rim_edges.is_empty(), "{label}: expected cap rim edges");
        let asks = vec![BlendAsk {
            edges: rim_edges,
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
            if expect_hit {
                assert!(
                    !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
                    "{label}/{proofs:?}: flat hole at 4.46 (< exact 4.79) must NOT be ProvedClear, got {:?} / {:?}",
                    diag.gear1,
                    diag.refined
                );
            } else {
                assert!(
                    diag.gear1.is_clear() && diag.refined.verdict == PlanVerdict::ProvedClear,
                    "{label}/{proofs:?}: flat hole at 7.66 (> exact 4.79) must be Clear, got {:?} / {:?}",
                    diag.gear1,
                    diag.refined
                );
            }
        }
    }
}

/// Pass-9 Body 2: Variable `Size::Law` growing past a 45°-leaning end must NOT be clamped to
/// `[0, 1]` and declared `ProvedClear`.
/// - Profile `(0,0), (40,0), (10,30), (0,30)` extruded 40 deep (`y in [0, 40]`), top front edge
///   `x in [0, 10]` rounded with `EdgeLaw` `1 -> 8` toward the leaning end.
/// - Shaft from below at `x in [12.5, 13.2], y in [1.3, 1.8]` up to `z = 26` must NOT be
///   `ProvedClear` (square & turned, both proof modes).
/// - Control shaft up to `z = 18` must NOT emit a false `ForeignObstructionEvent`.
#[test]
fn review_pass9_pt2_variable_law_past_leaning_end() {
    let build_leaning_law_body = |shaft_top_z: f64| {
        under(Proofs::Prove, |cx| {
            // (x, z) profile extruded 40 along +Y:
            // Frame origin (0,0,0), frame.z = +Y (extrude dir), frame.x = +X => frame.y = +Z!
            // Check right-handedness: X × Y_local = Z_frame => (+X) × (-Z) = +Y.
            // So with frame.z = -Y and frame.x = +X, frame.y = (-Y) × (+X) = +Z, and extruding
            // `Span(-40, 0)` puts the solid at y in [0, 40], (u, v) = (x, z)!
            let pts = [
                Point2::new(0.0, 0.0),
                Point2::new(40.0, 0.0),
                Point2::new(10.0, 30.0),
                Point2::new(0.0, 30.0),
            ];
            let segs: Vec<Segment> = pts
                .iter()
                .zip(pts.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(a, b))
                .collect();
            let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
            let profile_frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
            let base = extrude(
                &reg,
                &profile_frame,
                Span::new(Length::from_mm(-40.0), Length::from_mm(0.0)),
                cx,
            )
            .unwrap()
            .body;

            let shaft_frame = Frame::new(Point3::new(12.5, 1.3, -1.0), Vec3::Z, Vec3::X).unwrap();
            let shaft = block(
                &shaft_frame,
                [
                    Length::from_mm(0.7),
                    Length::from_mm(0.5),
                    Length::from_mm(shaft_top_z + 1.0),
                ],
                cx,
            )
            .unwrap()
            .body;
            boolean(&base, &shaft, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    };

    let rot = double_turn();
    let hit_body = build_leaning_law_body(26.0);
    let hit_turned = transform_body(&hit_body, &rot);
    let ctrl_body = build_leaning_law_body(18.0);
    let ctrl_turned = transform_body(&ctrl_body, &rot);

    for (expect_hit, label, body, xf) in [
        (true, "hit_z26_square", &hit_body, Affine::IDENTITY),
        (true, "hit_z26_turned", &hit_turned, rot),
        (false, "ctrl_z18_square", &ctrl_body, Affine::IDENTITY),
        (false, "ctrl_z18_turned", &ctrl_turned, rot),
    ] {
        let edge = edge_near(body, xf.apply(Point3::new(5.0, 0.0, 30.0)), 0.2);
        let ends = body.edge(edge).unwrap().ends();
        let p0 = xf
            .inverse()
            .unwrap()
            .apply(body.vertex(ends[0]).unwrap().point());
        let p1 = xf
            .inverse()
            .unwrap()
            .apply(body.vertex(ends[1]).unwrap().point());
        let v_from = if p0.x < p1.x { ends[0] } else { ends[1] };
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[Length::from_mm(1.0), Length::from_mm(8.0)],
            v_from,
        )
        .unwrap();
        let asks = vec![BlendAsk {
            edges: vec![edge],
            size: Size::law(law),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let diag = under(proofs, |cx| {
                diagnose_tier3(body, &asks, &CpuSpatialOracle, cx)
            })
            .unwrap();
            assert!(
                !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
                "{label}/{proofs:?}: non-constant law past leaning end must NOT be ProvedClear, got {:?} / {:?}",
                diag.gear1,
                diag.refined
            );
            if !expect_hit {
                assert!(
                    diag.refined.foreign_obstructions.is_empty(),
                    "{label}/{proofs:?}: control shaft z=18 must NOT emit a false ForeignObstructionEvent, got {:?}",
                    diag.refined.foreign_obstructions
                );
            }
        }
    }
}

/// Pass-9 Body 3: Two bands overlapping at a right angle beside a cut upright corner.
/// Block `40 x 40 x 30`, one upright corner cut off by `1.0` or `1.5`, both top edges beside the
/// cut rounded with `r = 1` (NOT the short chamfer edge between them). Both `cut = 1.0` and
/// `cut = 1.5` must NOT return `ProvedClear` (square & turned, both proof modes), while a well
/// separated cut (`cut = 5.0`) stays `Clear` / `ProvedClear`.
#[test]
fn review_pass9_pt3_right_angle_overlapping_bands_cut_corner() {
    let build_cut_corner_block = |cut: f64| {
        under(Proofs::Prove, |cx| {
            let pts = [
                Point2::new(cut, 0.0),
                Point2::new(40.0, 0.0),
                Point2::new(40.0, 40.0),
                Point2::new(0.0, 40.0),
                Point2::new(0.0, cut),
            ];
            let segs: Vec<Segment> = pts
                .iter()
                .zip(pts.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(a, b))
                .collect();
            let reg = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
            extrude(
                &reg,
                &Frame::WORLD,
                Span::new(Length::from_mm(0.0), Length::from_mm(30.0)),
                cx,
            )
            .unwrap()
            .body
        })
    };

    let rot = double_turn();
    for (cut, expect_overlap) in [(1.0_f64, true), (1.5_f64, true), (5.0_f64, false)] {
        let body = build_cut_corner_block(cut);
        let turned = transform_body(&body, &rot);
        for (label, b, xf) in [
            ("square", &body, Affine::IDENTITY),
            ("turned", &turned, rot),
        ] {
            let mid_c = 0.5 * (cut + 40.0);
            let ea = edge_near(b, xf.apply(Point3::new(mid_c, 0.0, 30.0)), 0.2);
            let eb = edge_near(b, xf.apply(Point3::new(0.0, mid_c, 30.0)), 0.2);
            let asks = vec![BlendAsk {
                edges: vec![ea, eb],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let diag =
                    under(proofs, |cx| diagnose_tier3(b, &asks, &CpuSpatialOracle, cx)).unwrap();
                if expect_overlap {
                    assert!(
                        !diag.gear1.is_clear() && diag.refined.verdict != PlanVerdict::ProvedClear,
                        "cut={cut} {label}/{proofs:?}: overlapping right-angle bands must NOT be ProvedClear, got {:?} / {:?}",
                        diag.gear1,
                        diag.refined
                    );
                    assert!(
                        diag.refined
                            .undecided
                            .iter()
                            .any(|u| { u.reason == UndecidedReason::OverlappingNonOpposingBands }),
                        "cut={cut} {label}/{proofs:?}: expected OverlappingNonOpposingBands undecided event, got {:?}",
                        diag.refined
                    );
                } else {
                    assert!(
                        diag.gear1.is_clear() && diag.refined.verdict == PlanVerdict::ProvedClear,
                        "cut={cut} {label}/{proofs:?}: well-separated bands must stay Clear/ProvedClear, got {:?} / {:?}",
                        diag.gear1,
                        diag.refined
                    );
                }
            }
        }
    }
}

/// Pass-9 `CodeRabbit` near-parallel segment lower bound: crossing segments with angle `< 1e-6` rad
/// must return `0.0` (never overstating distance), while truly parallel segments keep exact
/// separation.
#[test]
fn review_pass9_pt4_near_parallel_segments_lower_bound() {
    // 1. Two 1 m (1000 mm) crossing segments at angle 5e-7 rad.
    let half_dy = 500.0 * 5.0e-7_f64;
    let d_1m = segment_to_segment_distance(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1_000.0, 0.0, 0.0),
        Point3::new(0.0, -half_dy, 0.0),
        Point3::new(1_000.0, half_dy, 0.0),
    );
    assert_eq!(
        d_1m, 0.0,
        "1 m segments crossing at 5e-7 rad must have lower bound 0.0, got {d_1m}"
    );

    // 2. CodeRabbit exact crossing pair: (0,0,0)-(1_000_000,0,0) and (0,-0.05,0)-(1_000_000,0.05,0).
    let d_cr = segment_to_segment_distance(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1_000_000.0, 0.0, 0.0),
        Point3::new(0.0, -0.05, 0.0),
        Point3::new(1_000_000.0, 0.05, 0.0),
    );
    assert_eq!(
        d_cr, 0.0,
        "CodeRabbit crossing near-parallel segments must have lower bound 0.0, got {d_cr}"
    );

    // 3. Truly parallel segments 5 mm apart keep exact distance 5.0.
    let d_par = segment_to_segment_distance(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1_000.0, 0.0, 0.0),
        Point3::new(0.0, 5.0, 0.0),
        Point3::new(1_000.0, 5.0, 0.0),
    );
    assert!(
        (d_par - 5.0).abs() <= 1.0e-12,
        "parallel segments 5 mm apart must keep exact distance 5.0, got {d_par}"
    );
}
