// Written for solidcorex. Apache-2.0.
//! Integration, contract, determinism, and legacy-vs-Tier-3 comparison tests for the
//! Tier-3 Spatial & Offset-Medial Overflow Planner (`scx_blend::tier3`, Milestones 0–3).

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_algo::spatial::{
    CandidateSitePair, CpuSpatialOracle, OracleQuery, SpatialBandSnapshot, SpatialError,
    SpatialSiteOracle,
};
use scx_blend::tier3::{Gear1Verdict, section_flare_factor};
use scx_blend::{
    BlendAsk, BlendOptions, EdgeLaw, MadeBlend, Size, SpatialPolicy, blend, blend_tier3,
    blend_with_options_and_oracle, blend_with_oracle, diagnose_tier3,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::contract;
use scx_make::{Span, block, cylinder, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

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

fn body_volume(body: &Brep) -> f64 {
    let mut budget = Budget::new(2_000_000);
    volume(
        body,
        RelAccuracy::new(1.0e-7).unwrap(),
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_contract_valid(body: &Brep, label: &str) {
    under(Proofs::Prove, |cx| {
        contract(body, cx, scx_brep::Contacts::default())
            .unwrap_or_else(|e| panic!("{label}: contract failed: {e}"));
    });
}

fn record_bytes(body: &Brep) -> Vec<u8> {
    scx_record::encode(body).unwrap()
}

fn edge_near(body: &Brep, target: Point3, tol: f64) -> EdgeId {
    body.edges()
        .find(|e| e.middle().is_some_and(|m| m.distance(target) < tol))
        .unwrap_or_else(|| panic!("no edge found near {target:?}"))
        .id()
}

/// Mock oracle simulating non-deterministic GPU warp scheduling by reversing, flipping
/// `(site_a, site_b)`, and duplicating the candidates returned by [`CpuSpatialOracle`].
struct ScrambledGpuLikeOracle;

impl SpatialSiteOracle for ScrambledGpuLikeOracle {
    fn query_candidates(
        &self,
        snapshot: &SpatialBandSnapshot,
        query: &OracleQuery,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<CandidateSitePair>, SpatialError> {
        let mut out = CpuSpatialOracle.query_candidates(snapshot, query, budget, stop)?;
        out.reverse();
        for pair in &mut out {
            core::mem::swap(&mut pair.site_a, &mut pair.site_b);
        }
        let dup = out.clone();
        out.extend(dup);
        Ok(out)
    }
}

/// Build a hollow tube (`outer_r = 10`, `inner_r = 9`, `height = 20`) rotated around Z by
/// `seam_deg` to verify seam-invariance (`AGENTS.md`).
fn hollow_tube(outer_r: f64, inner_r: f64, height: f64, seam_deg: f64) -> Brep {
    let rad = seam_deg.to_radians();
    let (s, c) = rad.sin_cos();
    let frame = Frame::from_axes(
        Point3::ORIGIN,
        Vec3::new(c, s, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    under(Proofs::Prove, |cx| {
        let outer = cylinder(
            &frame,
            Length::from_mm(outer_r),
            Length::from_mm(height),
            cx,
        )
        .unwrap()
        .body;
        let inner = cylinder(
            &frame,
            Length::from_mm(inner_r),
            Length::from_mm(height),
            cx,
        )
        .unwrap()
        .body;
        boolean(&outer, &inner, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// Build an extruded rectangular prism whose top face is split into `n_slivers + 1` smooth
/// coplanar strips along the +Y side (simulating split NURBS/imported smooth $G^1$ slivers).
fn block_with_smooth_slivers(
    width_x: f64,
    depth_y: f64,
    height_z: f64,
    sliver_widths: &[f64],
) -> Brep {
    // Extrude along X so the XZ profile has segmented top edges -> split coplanar top faces!
    let mut y_coords = vec![0.0_f64];
    let mut acc = 0.0;
    for &w in sliver_widths {
        acc += w;
        y_coords.push(acc);
    }
    y_coords.push(depth_y);

    let mut segs = Vec::new();
    // Bottom edge: (depth_y, 0) -> (0, 0)
    // Left vertical: (0, 0) -> (0, height_z)
    segs.push(Segment::Line {
        start: Point2::new(0.0, 0.0),
        end: Point2::new(depth_y, 0.0),
    });
    segs.push(Segment::Line {
        start: Point2::new(depth_y, 0.0),
        end: Point2::new(depth_y, height_z),
    });
    // Top segmented smooth edges going from depth_y back down to 0.
    for pair in y_coords.windows(2).rev() {
        let [y0, y1] = *pair else { continue };
        segs.push(Segment::Line {
            start: Point2::new(y1, height_z),
            end: Point2::new(y0, height_z),
        });
    }
    segs.push(Segment::Line {
        start: Point2::new(0.0, height_z),
        end: Point2::new(0.0, 0.0),
    });

    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let frame = Frame::from_axes(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(width_x));
    under(Proofs::Prove, |cx| extrude(&region, &frame, span, cx))
        .unwrap()
        .body
}

#[test]
fn gear1_fast_path_skips_tier3_on_rounded_block() {
    let body = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(60.0),
                Length::from_mm(40.0),
                Length::from_mm(25.0),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let all_edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let asks = vec![BlendAsk {
        edges: all_edges,
        size: Size::Radius(Length::from_mm(6.0)),
        section: Section::Circle,
    }];

    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        diag.gear1.is_clear(),
        "expected Gear1Verdict::Clear on 60x40x25 R=6 block, got {:?}",
        diag.gear1
    );
    assert!(diag.scene.is_none());
    assert!(diag.candidates.is_empty());

    let legacy = under(Proofs::Prove, |cx| blend(&body, &asks, cx)).unwrap();
    let via_oracle = under(Proofs::Prove, |cx| {
        blend_with_oracle(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();

    assert_contract_valid(&via_oracle.done.body, "rounded_block_via_oracle");
    assert_eq!(
        record_bytes(&legacy.done.body),
        record_bytes(&via_oracle.done.body),
        "Gear-1 fast path must be bit-identical to legacy blend"
    );
}

#[test]
fn milestone1_d190_tube_rim_collapse_across_seam_angles() {
    // Tube: outer R=10, inner R=9, wall W=1.0, height=20. Fillet outer top rim at R=1.0 (= W).
    // Closed-form volume: pi*(10^2 - 9^2)*20 - (2*pi*9)*(1 - pi/4)*1^2 - pi*(1 - pi/4)*...
    // Exact Pappus volume removed by quarter-circle of radius 1 at centroid x_c = 10 - 1 + 4/(3*pi)?
    // Actually centroid of the removed spandrel [9..10] x [19..20] outside circle centered at (9, 19):
    // area_spandrel = 1 - pi/4, integral_{x=9}^{10} x*(1 - sqrt(1 - (x-9)^2)) dx.
    // Let u = x - 9 in [0,1]: int_0^1 (9 + u)*(1 - sqrt(1 - u^2)) du
    //   = 9*(1 - pi/4) + (1/2 - 1/3) = 9*(1 - pi/4) + 1/6.
    // Removed volume = 2*pi * (9*(1 - pi/4) + 1/6).
    let expected_vol = PI * (100.0 - 81.0) * 20.0 - 2.0 * PI * (9.0 * (1.0 - PI / 4.0) + 1.0 / 6.0);

    for &seam_deg in &[0.0_f64, 73.0, 197.0] {
        let tube = hollow_tube(10.0, 9.0, 20.0, seam_deg);
        // Find the top outer rim circle (z = 20, radius ~ 10).
        let outer_top = tube
            .edges()
            .find(|e| {
                e.middle().is_some_and(|m| {
                    (m.z - 20.0).abs() < 1.0e-3 && (m.x * m.x + m.y * m.y).sqrt() > 9.5
                })
            })
            .unwrap()
            .id();

        let asks = vec![BlendAsk {
            edges: vec![outer_top],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        }];

        let diag = under(Proofs::Prove, |cx| {
            diagnose_tier3(&tube, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        assert!(
            matches!(diag.gear1, Gear1Verdict::Escalate { .. }),
            "tube rim R=W should escalate to Tier 3 at seam {seam_deg}°"
        );
        assert!(
            !diag.refined.collapsed_faces.is_empty(),
            "expected D190 collapsed face event on tube rim R=W at seam {seam_deg}°"
        );

        let r1 = under(Proofs::Prove, |cx| {
            blend_with_oracle(&tube, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();
        let r2 = under(Proofs::Prove, |cx| {
            blend_with_oracle(&tube, &asks, &CpuSpatialOracle, cx)
        })
        .unwrap();

        assert_contract_valid(&r1.done.body, "tube_rim_collapse");
        assert_eq!(
            record_bytes(&r1.done.body),
            record_bytes(&r2.done.body),
            "tube rim must be bit-identical across runs at seam {seam_deg}°"
        );
        let vol = body_volume(&r1.done.body);
        assert!(
            (vol - expected_vol).abs() < 1.0e-3,
            "tube rim volume mismatch at seam {seam_deg}°: got {vol}, expected {expected_vol}"
        );
        assert!(
            r1.done
                .report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FaceCollapsedToBoundary { .. })),
            "expected FaceCollapsedToBoundary warning at seam {seam_deg}°, got {:?}",
            r1.done.report.warnings
        );
    }
}

#[test]
fn milestone1_smooth_g1_multi_sliver_absorption() {
    // 20x10x10 block whose top face has two narrow smooth coplanar sliver strips (0.4 mm + 0.4 mm)
    // adjacent to the picked y = 0, z = 10 edge; fillet with R = 2.0 mm consumes both slivers!
    let body = block_with_smooth_slivers(20.0, 10.0, 10.0, &[0.4, 0.4]);
    let edge = edge_near(&body, Point3::new(10.0, 0.0, 10.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];

    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag.refined.smooth_slivers.is_empty(),
        "expected SmoothSliverEvent for 2-hop smooth micro-slivers"
    );
    assert!(
        diag.refined.smooth_slivers[0].consumed_slivers.len() >= 2,
        "expected multi-hop (>= 2) smooth sliver chain, got {:?}",
        diag.refined.smooth_slivers
    );

    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &body,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "smooth_multi_sliver");

    // Exact volume of 20x10x10 block with one 20mm edge filleted at R=2:
    let expected_vol = 20.0 * 10.0 * 10.0 - 20.0 * (4.0 - PI);
    let got_vol = body_volume(&res.done.body);
    assert!(
        (got_vol - expected_vol).abs() < 1.0e-3,
        "multi-sliver volume mismatch: got {got_vol}, expected {expected_vol}"
    );
    assert!(
        res.done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::SmoothSliverConsumed)),
        "expected SmoothSliverConsumed warning, got {:?}",
        res.done.report.warnings
    );
    assert!(
        res.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::Tier3SpatialPlan
            }
        )),
        "expected Owed::Tier3SpatialPlan warning in Prove mode"
    );
}

#[test]
fn milestone2_mode_b_sharp_cliff_hold_line_and_scrambled_oracle_determinism() {
    // Thin 20x10x1.5 plate: rounding one top edge (y=0, z=1.5) with R=3.0 > height 1.5
    // hits the sharp bottom cliff edge (y=0, z=0) on the 1.5 mm front wall!
    let body = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Length::from_mm(1.5),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let top_front = edge_near(&body, Point3::new(10.0, 0.0, 1.5), 0.1);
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
        !diag.refined.cliff_hold_lines.is_empty(),
        "expected Mode B CliffHoldLineEvent for R=3.0 on 1.5mm cliff wall"
    );

    let cpu_res = under(Proofs::Prove, |cx| {
        blend_with_options_and_oracle(
            &body,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            &CpuSpatialOracle,
            cx,
        )
    })
    .unwrap();
    let gpu_like_res = under(Proofs::Prove, |cx| {
        blend_with_options_and_oracle(
            &body,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            &ScrambledGpuLikeOracle,
            cx,
        )
    })
    .unwrap();

    assert_contract_valid(&cpu_res.done.body, "mode_b_cliff_hold_line");
    assert_eq!(
        record_bytes(&cpu_res.done.body),
        record_bytes(&gpu_like_res.done.body),
        "Scrambled GPU-like oracle must produce 100% bit-identical Brep vs CpuSpatialOracle"
    );
    assert!(
        cpu_res
            .done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::ClampedAtCliffEdge { .. })),
        "expected ClampedAtCliffEdge warning, got {:?}",
        cpu_res.done.report.warnings
    );
    assert!(
        cpu_res
            .made
            .iter()
            .any(|m| matches!(m.blend(), MadeBlend::OnEdge(_))),
        "expected MadeBlend::OnEdge provenance on cliff hold-line face"
    );
}

#[test]
fn milestone2_nurbs_proxy_bvh_snapshot_is_well_formed() {
    // Extruded elliptical cylinder (curved NURBS/conic wall) rounded along its top rim:
    // verifies snapshot construction with proxy triangles + flat-BVH (ADR-01).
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
    let reg = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let body = under(Proofs::Prove, |cx| {
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
            cx,
        )
    })
    .unwrap()
    .body;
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

    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    let scene = diag
        .scene
        .expect("expected escalated Tier-3 scene on shallow ellipse");
    assert!(scene.snapshot.is_well_formed());
    assert!(
        !scene.snapshot.tris.is_empty(),
        "expected NURBS/elliptic proxy triangles"
    );
    assert!(
        !scene.snapshot.nodes.is_empty(),
        "expected flat BVH over proxy triangles"
    );
}

#[test]
fn milestone3_colliding_selected_blends_merge_at_ssi_ridge_and_g2_flare() {
    // 20x4x10 narrow rib: select BOTH top long edges simultaneously (y=0, z=10 and y=4, z=10).
    let rib = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(4.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let e_front = edge_near(&rib, Point3::new(10.0, 0.0, 10.0), 0.1);
    let e_back = edge_near(&rib, Point3::new(10.0, 4.0, 10.0), 0.1);

    // 1. Equal colliding radii: R1 = 3.0, R2 = 3.0 across 4.0 mm rib (R1 + R2 = 6 > 4).
    let asks_eq = vec![BlendAsk {
        edges: vec![e_front, e_back],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Circle,
    }];
    let eq_res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &rib,
            &asks_eq,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&eq_res.done.body, "colliding_rib_equal");
    assert!(
        eq_res
            .done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::CollidingBlendsMergedAtRidge { .. })),
        "expected CollidingBlendsMergedAtRidge warning on equal colliding rib, got {:?}",
        eq_res.done.report.warnings
    );

    // 2. Unequal colliding radii: R1 = 3.5, R2 = 2.5 across 4.0 mm rib (R1 + R2 = 6 > 4).
    // Note Q4 comparison: Legacy `flat_corner` builds a single R=3.5 corner + CornerAtLarger;
    // Tier-3 D6 merges the two blend tubes along an exact scx-ssi ridge curve!
    let asks_uneq = vec![
        BlendAsk {
            edges: vec![e_front],
            size: Size::Radius(Length::from_mm(3.5)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![e_back],
            size: Size::Radius(Length::from_mm(2.5)),
            section: Section::Circle,
        },
    ];
    let uneq_tier3 = under(Proofs::Prove, |cx| {
        blend_tier3(
            &rib,
            &asks_uneq,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&uneq_tier3.done.body, "colliding_rib_unequal_tier3");
    assert!(
        uneq_tier3
            .done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::CollidingBlendsMergedAtRidge { .. })),
        "expected CollidingBlendsMergedAtRidge on unequal colliding rib"
    );

    // 3. G2 (`Section::Smooth`) exact SCX rail-reach scaling (D8):
    // In SCX, `Fullness::EqualArea` lies on the rolling sphere (1.0x footprint -> Gear-1 Clear
    // at R = 1.6 on a 4.0 mm rib), whereas `Fullness::LeadIn(LeadIn::USUAL)` flares both rails
    // outward by `1.0 + 0.91 * L = 1.91x` (R_eff = 3.056, combined 6.112 > 4.0 -> escalates!).
    let g2_equal = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let g2_lead_in = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(scx_surface::blend::LeadIn::USUAL),
    };
    assert!(
        (section_flare_factor(g2_equal, 0.5 * PI) - 1.0).abs() < 1.0e-12,
        "EqualArea G2 must have exact 1.0x rolling-sphere footprint"
    );
    let lead_flare = section_flare_factor(g2_lead_in, 0.5 * PI);
    assert!(
        (lead_flare - 1.91).abs() < 1.0e-12,
        "LeadIn::USUAL G2 must have exact 1.91x flare, got {lead_flare}"
    );

    let asks_equal_clear = vec![BlendAsk {
        edges: vec![e_front, e_back],
        size: Size::Radius(Length::from_mm(1.6)),
        section: g2_equal,
    }];
    let asks_lead_in_escalate = vec![BlendAsk {
        edges: vec![e_front, e_back],
        size: Size::Radius(Length::from_mm(1.6)),
        section: g2_lead_in,
    }];
    let diag_eq = under(Proofs::Prove, |cx| {
        diagnose_tier3(&rib, &asks_equal_clear, &CpuSpatialOracle, cx)
    })
    .unwrap();
    let diag_li = under(Proofs::Prove, |cx| {
        diagnose_tier3(&rib, &asks_lead_in_escalate, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        diag_eq.gear1.is_clear(),
        "R=1.6 G2 EqualArea on 4mm rib must stay Gear-1 Clear (1.0x footprint)"
    );
    assert!(
        !diag_li.gear1.is_clear(),
        "R=1.6 G2 LeadIn::USUAL on 4mm rib must escalate via exact 1.91x reach"
    );

    // 4. Variable-radius EdgeLaw colliding across the rib (1.5 -> 3.0 mm).
    let v_start = rib.edge(e_front).unwrap().start().id();
    let law_front = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[Length::from_mm(1.5), Length::from_mm(3.0)],
        v_start,
    )
    .unwrap();
    let asks_var = vec![
        BlendAsk {
            edges: vec![e_front],
            size: Size::law(law_front),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![e_back],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        },
    ];
    let diag_var = under(Proofs::Prove, |cx| {
        diagnose_tier3(&rib, &asks_var, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag_var.refined.colliding_ribs.is_empty(),
        "variable-radius 1.5..3.0 + R=2.0 on 4mm rib must flag CollidingRibEvent"
    );
}

#[test]
fn milestone1_d190_exact_resolution_strip_stays_uncollapsed() {
    // Ruling D190: strictly `< Document::resolution()` (1e-5 mm) collapses; width `== eps_res`
    // stays uncollapsed. Verify the exact boundary in Tier-3 refinement.
    let eps = Document::default().resolution().zone().mm();
    let tube = hollow_tube(10.0, 9.0, 20.0, 0.0);
    let outer_top = tube
        .edges()
        .find(|e| {
            e.middle().is_some_and(|m| {
                (m.z - 20.0).abs() < 1.0e-3 && (m.x * m.x + m.y * m.y).sqrt() > 9.5
            })
        })
        .unwrap()
        .id();

    // Wall W = 1.0 mm. Pick R = 1.0 - eps (surviving strip == eps_res): must NOT collapse.
    let asks_keep = vec![BlendAsk {
        edges: vec![outer_top],
        size: Size::Radius(Length::from_mm(1.0 - eps)),
        section: Section::Circle,
    }];
    let diag_keep = under(Proofs::Prove, |cx| {
        diagnose_tier3(&tube, &asks_keep, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        diag_keep.refined.collapsed_faces.is_empty(),
        "D190: surviving strip of exact eps_res ({eps} mm) must NOT collapse, got {:?}",
        diag_keep.refined.collapsed_faces
    );

    // Pick R = 1.0 - 0.25 * eps (surviving strip < eps_res): MUST collapse.
    let asks_collapse = vec![BlendAsk {
        edges: vec![outer_top],
        size: Size::Radius(Length::from_mm(1.0 - 0.25 * eps)),
        section: Section::Circle,
    }];
    let diag_collapse = under(Proofs::Prove, |cx| {
        diagnose_tier3(&tube, &asks_collapse, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag_collapse.refined.collapsed_faces.is_empty(),
        "D190: surviving strip strictly < eps_res ({} mm) must collapse",
        0.25 * eps
    );
}

#[test]
fn milestone2_nonlocal_foreign_boss_detected_by_spatial_oracle() {
    // 30x20x5 base plate with a 6x6x6 boss standing 2.0 mm away from the top-front edge (y=0, z=5).
    // Rounding the top-front edge at R=3.5 reaches past y=2.0 and collides with the non-local boss!
    let housing = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(20.0),
                Length::from_mm(5.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let boss_frame = Frame::from_axes(
            Point3::new(12.0, 2.0, 5.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let boss = block(
            &boss_frame,
            [
                Length::from_mm(6.0),
                Length::from_mm(6.0),
                Length::from_mm(6.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&base, &boss, BooleanOp::Union, cx).unwrap().body
    });

    let front_top = edge_near(&housing, Point3::new(15.0, 0.0, 5.0), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![front_top],
        size: Size::Radius(Length::from_mm(3.5)),
        section: Section::Circle,
    }];

    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&housing, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        matches!(diag.gear1, Gear1Verdict::Escalate { .. }),
        "non-local boss within 2.5*R must escalate Gear 1"
    );
    assert!(
        !diag.refined.foreign_obstructions.is_empty(),
        "Tier-3 spatial oracle must detect the non-local boss as a ForeignObstructionEvent"
    );
}

#[test]
fn q4_legacy_vs_tier3_comparison_matrix() {
    // Runs a broad matrix of representative geometries through both LegacyOnly and Tier3First
    // so behavioral parity, improvements, and gaps between legacy special-case paths and the
    // Tier-3 spatial planner are explicitly measured and verified (Q4).
    let block_clean = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(60.0),
                Length::from_mm(40.0),
                Length::from_mm(25.0),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let all_block_edges: Vec<EdgeId> = block_clean.edges().map(scx_brep::Edge::id).collect();

    let tube = hollow_tube(10.0, 9.0, 20.0, 73.0);
    let tube_outer_top = tube
        .edges()
        .find(|e| {
            e.middle().is_some_and(|m| {
                (m.z - 20.0).abs() < 1.0e-3 && (m.x * m.x + m.y * m.y).sqrt() > 9.5
            })
        })
        .unwrap()
        .id();

    let slivers = block_with_smooth_slivers(20.0, 10.0, 10.0, &[0.4, 0.4]);
    let sliver_edge = edge_near(&slivers, Point3::new(10.0, 0.0, 10.0), 0.1);

    let cliff_plate = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Length::from_mm(1.5),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let cliff_edge = edge_near(&cliff_plate, Point3::new(10.0, 0.0, 1.5), 0.1);

    let cliff_disc = under(Proofs::Prove, |cx| {
        cylinder(
            &Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(1.5),
            cx,
        )
    })
    .unwrap()
    .body;
    let cliff_disc_top = cliff_disc
        .edges()
        .find(|e| e.middle().is_some_and(|m| (m.z - 1.5).abs() < 1.0e-3))
        .unwrap()
        .id();

    let rib = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(4.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let e_front = edge_near(&rib, Point3::new(10.0, 0.0, 10.0), 0.1);
    let e_back = edge_near(&rib, Point3::new(10.0, 4.0, 10.0), 0.1);
    let v_start = rib.edge(e_front).unwrap().start().id();
    let var_law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[Length::from_mm(1.5), Length::from_mm(3.0)],
        v_start,
    )
    .unwrap();

    let housing = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(20.0),
                Length::from_mm(5.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let boss_frame = Frame::from_axes(
            Point3::new(12.0, 2.0, 5.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let boss = block(
            &boss_frame,
            [
                Length::from_mm(6.0),
                Length::from_mm(6.0),
                Length::from_mm(6.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&base, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let housing_edge = edge_near(&housing, Point3::new(15.0, 0.0, 5.0), 0.2);

    let cases: Vec<(&str, &Brep, Vec<BlendAsk>)> = vec![
        (
            "rounded_block_60x40x25_r6",
            &block_clean,
            vec![BlendAsk {
                edges: all_block_edges,
                size: Size::Radius(Length::from_mm(6.0)),
                section: Section::Circle,
            }],
        ),
        (
            "tube_rim_collapse_r1_w1",
            &tube,
            vec![BlendAsk {
                edges: vec![tube_outer_top],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }],
        ),
        (
            "smooth_g1_two_slivers_r2",
            &slivers,
            vec![BlendAsk {
                edges: vec![sliver_edge],
                size: Size::Radius(Length::from_mm(2.0)),
                section: Section::Circle,
            }],
        ),
        (
            "sharp_cliff_ledge_h1.5_r3",
            &cliff_plate,
            vec![BlendAsk {
                edges: vec![cliff_edge],
                size: Size::Radius(Length::from_mm(3.0)),
                section: Section::Circle,
            }],
        ),
        (
            "curved_cliff_disc_h1.5_r3",
            &cliff_disc,
            vec![BlendAsk {
                edges: vec![cliff_disc_top],
                size: Size::Radius(Length::from_mm(3.0)),
                section: Section::Circle,
            }],
        ),
        (
            "equal_colliding_rib_r3",
            &rib,
            vec![BlendAsk {
                edges: vec![e_front, e_back],
                size: Size::Radius(Length::from_mm(3.0)),
                section: Section::Circle,
            }],
        ),
        (
            "unequal_colliding_rib_r3.5_r2.5",
            &rib,
            vec![
                BlendAsk {
                    edges: vec![e_front],
                    size: Size::Radius(Length::from_mm(3.5)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![e_back],
                    size: Size::Radius(Length::from_mm(2.5)),
                    section: Section::Circle,
                },
            ],
        ),
        (
            "variable_radius_colliding_rib",
            &rib,
            vec![
                BlendAsk {
                    edges: vec![e_front],
                    size: Size::law(var_law),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![e_back],
                    size: Size::Radius(Length::from_mm(2.0)),
                    section: Section::Circle,
                },
            ],
        ),
        (
            "housing_near_foreign_boss_r3.5",
            &housing,
            vec![BlendAsk {
                edges: vec![housing_edge],
                size: Size::Radius(Length::from_mm(3.5)),
                section: Section::Circle,
            }],
        ),
    ];

    for (name, body, asks) in cases {
        let legacy = under(Proofs::Prove, |cx| {
            blend_tier3(
                body,
                &asks,
                &BlendOptions::default(),
                SpatialPolicy::LegacyOnly,
                cx,
            )
        });
        let tier3 = under(Proofs::Prove, |cx| {
            blend_tier3(
                body,
                &asks,
                &BlendOptions::default(),
                SpatialPolicy::Tier3,
                cx,
            )
        });

        let leg_summary = match &legacy {
            Ok(b) => {
                assert_contract_valid(&b.done.body, &format!("{name}::legacy"));
                format!(
                    "OK(faces={}, vol={:.4}, warns={})",
                    b.done.body.faces().count(),
                    body_volume(&b.done.body),
                    b.done.report.warnings.len()
                )
            }
            Err(e) => format!("ERR({e})"),
        };
        let t3_summary = match &tier3 {
            Ok(b) => {
                assert_contract_valid(&b.done.body, &format!("{name}::tier3"));
                format!(
                    "OK(faces={}, vol={:.4}, warns={})",
                    b.done.body.faces().count(),
                    body_volume(&b.done.body),
                    b.done.report.warnings.len()
                )
            }
            Err(e) => format!("ERR({e})"),
        };
        eprintln!("[Q4 matrix] {name:34} | Legacy: {leg_summary:42} | Tier3: {t3_summary}");

        if let (Ok(leg), Ok(t3)) = (&legacy, &tier3) {
            let leg_vol = body_volume(&leg.done.body);
            let t3_vol = body_volume(&t3.done.body);
            if matches!(
                name,
                "rounded_block_60x40x25_r6"
                    | "tube_rim_collapse_r1_w1"
                    | "smooth_g1_two_slivers_r2"
                    | "equal_colliding_rib_r3"
            ) {
                assert!(
                    (t3_vol - leg_vol).abs() < 1.0e-3,
                    "{name}: Tier3 volume {t3_vol} != legacy {leg_vol}"
                );
            } else if name == "unequal_colliding_rib_r3.5_r2.5" {
                // Unequal colliding ribs intentionally differ: Tier-3 builds the D6 ssi ridge
                // (2 distinct blend faces meeting at a ridge) vs legacy PF4027 single R=3.5 corner.
                assert!(
                    t3.done.body.faces().count() >= leg.done.body.faces().count(),
                    "{name}: expected Tier-3 ridge to preserve both blend faces"
                );
            }
        }
        if tier3.is_err()
            && matches!(
                name,
                "rounded_block_60x40x25_r6"
                    | "tube_rim_collapse_r1_w1"
                    | "smooth_g1_two_slivers_r2"
                    | "sharp_cliff_ledge_h1.5_r3"
                    | "equal_colliding_rib_r3"
                    | "unequal_colliding_rib_r3.5_r2.5"
            )
        {
            panic!("{name}: expected Tier3First to succeed; got {tier3:?}");
        }
    }
}

#[test]
fn milestone2_closed_loop_curved_cliff_and_multi_edge_cliff_corner() {
    // 1. Closed periodic curved cliff ring (R=10, h=1.5 disc, fillet R=3.0 > h) across two seam
    //    angles (0 deg and 73 deg, AGENTS.md seam-invariance).
    for &seam_deg in &[0.0_f64, 73.0] {
        let rad = seam_deg.to_radians();
        let (s, c) = rad.sin_cos();
        let frame = Frame::from_axes(
            Point3::ORIGIN,
            Vec3::new(c, s, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let disc = under(Proofs::Prove, |cx| {
            cylinder(&frame, Length::from_mm(10.0), Length::from_mm(1.5), cx)
        })
        .unwrap()
        .body;
        let top_rim = disc
            .edges()
            .find(|e| e.middle().is_some_and(|m| (m.z - 1.5).abs() < 1.0e-3))
            .unwrap()
            .id();
        let asks = vec![BlendAsk {
            edges: vec![top_rim],
            size: Size::Radius(Length::from_mm(3.0)),
            section: Section::Circle,
        }];

        let legacy = under(Proofs::Prove, |cx| {
            blend_tier3(
                &disc,
                &asks,
                &BlendOptions::default(),
                SpatialPolicy::LegacyOnly,
                cx,
            )
        })
        .unwrap();
        let tier3 = under(Proofs::Prove, |cx| {
            blend_tier3(
                &disc,
                &asks,
                &BlendOptions::default(),
                SpatialPolicy::Tier3,
                cx,
            )
        })
        .unwrap();
        assert_contract_valid(&tier3.done.body, "closed_curved_cliff_disc");
        assert!(
            tier3
                .done
                .report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::ClampedAtCliffEdge { .. })),
            "closed curved cliff disc at seam {seam_deg}° must execute Mode B hold-line (ClampedAtCliffEdge)"
        );
        let leg_vol = body_volume(&legacy.done.body);
        let t3_vol = body_volume(&tier3.done.body);
        assert!(
            (t3_vol - leg_vol).abs() < 0.05,
            "closed curved cliff disc volume mismatch at seam {seam_deg}°: Tier3={t3_vol}, Legacy={leg_vol}"
        );
    }

    // 2. Multi-edge cliff corner: 20x20x1.5 plate with TWO meeting top edges rounded at R=3.0 > 1.5.
    let plate = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(1.5),
            ],
            cx,
        )
    })
    .unwrap()
    .body;
    let e_front = edge_near(&plate, Point3::new(10.0, 0.0, 1.5), 0.1);
    let e_right = edge_near(&plate, Point3::new(20.0, 10.0, 1.5), 0.1);
    let asks_corner = vec![BlendAsk {
        edges: vec![e_front, e_right],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Circle,
    }];
    let leg_c = under(Proofs::Prove, |cx| {
        blend_tier3(
            &plate,
            &asks_corner,
            &BlendOptions::default(),
            SpatialPolicy::LegacyOnly,
            cx,
        )
    })
    .unwrap();
    let t3_c = under(Proofs::Prove, |cx| {
        blend_tier3(
            &plate,
            &asks_corner,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_c.done.body, "multi_edge_cliff_corner");
    assert!(
        t3_c.done
            .report
            .warnings
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::ClampedAtCliffEdge { .. }))
            .count()
            >= 2,
        "expected ClampedAtCliffEdge warnings for both edges of multi-edge cliff corner"
    );
    let leg_v = body_volume(&leg_c.done.body);
    let t3_v = body_volume(&t3_c.done.body);
    assert!(
        (t3_v - leg_v).abs() < 1.0e-3,
        "multi-edge cliff corner volume mismatch: Tier3={t3_v}, Legacy={leg_v}"
    );
}

#[test]
fn milestone3_foreign_boss_stop_and_cut_under() {
    let housing = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(20.0),
                Length::from_mm(5.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let boss_frame = Frame::from_axes(
            Point3::new(12.0, 2.0, 5.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let boss = block(
            &boss_frame,
            [
                Length::from_mm(6.0),
                Length::from_mm(6.0),
                Length::from_mm(6.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&base, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let front_top = edge_near(&housing, Point3::new(15.0, 0.0, 5.0), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![front_top],
        size: Size::Radius(Length::from_mm(3.5)),
        section: Section::Circle,
    }];

    // WallFoot::Stop: stops flush on the foreign boss wall (exact volume match to legacy).
    let leg_stop = under(Proofs::Prove, |cx| {
        blend_tier3(
            &housing,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::LegacyOnly,
            cx,
        )
    })
    .unwrap();
    let t3_stop = under(Proofs::Prove, |cx| {
        blend_tier3(
            &housing,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_stop.done.body, "foreign_boss_stop_tier3");
    assert!(
        !t3_stop.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::Tier3SpatialPlan
            }
        )),
        "exact analytic Tier-3 foreign-obstacle build should certify clean without Owed::Tier3SpatialPlan, got {:?}",
        t3_stop.done.report.warnings
    );
    assert!(
        !t3_stop.made.is_empty(),
        "expected MadeFace records on analytic Tier-3 foreign-obstacle blend"
    );
    let leg_vol = body_volume(&leg_stop.done.body);
    let t3_vol = body_volume(&t3_stop.done.body);
    assert!(
        (t3_vol - leg_vol).abs() < 1.0e-3,
        "foreign boss WallFoot::Stop volume mismatch: Tier3={t3_vol}, Legacy={leg_vol}"
    );

    // WallFoot::CutUnder: cuts cleanly underneath the boss (removes the extra ~1.0247 mm^3 spandrel).
    let cut_opts = BlendOptions {
        wall_foot: scx_blend::WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    let t3_cut = under(Proofs::Prove, |cx| {
        blend_tier3(&housing, &asks, &cut_opts, SpatialPolicy::Tier3, cx)
    })
    .unwrap();
    assert_contract_valid(&t3_cut.done.body, "foreign_boss_cut_under_tier3");
    let cut_vol = body_volume(&t3_cut.done.body);
    let expected_cut_vol =
        30.0 * 20.0 * 5.0 + 6.0 * 6.0 * 6.0 - 30.0 * (1.0 - PI / 4.0) * 3.5 * 3.5;
    assert!(
        (cut_vol - expected_cut_vol).abs() < 1.0e-3,
        "foreign boss WallFoot::CutUnder volume mismatch: Tier3={cut_vol}, expected={expected_cut_vol}"
    );
    assert!(
        !t3_stop.made.is_empty() && !t3_cut.made.is_empty(),
        "foreign handler must populate Blended::made metadata"
    );
}

#[test]
fn milestone4_chamfer_cliffs_and_mixed_disjoint_edges() {
    // Low-step slab (60 x 30 x 10 at z -10..0) + step (60 x 29.5 x 1.2 at y 0.5..30, z 0..1.2).
    let stepped = under(Proofs::Prove, |cx| {
        let slab = block(
            &Frame::from_axes(
                Point3::new(0.0, 0.0, -10.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(60.0),
                Length::from_mm(30.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let step = block(
            &Frame::from_axes(
                Point3::new(0.0, 0.5, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(60.0),
                Length::from_mm(29.5),
                Length::from_mm(1.2),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&slab, &step, BooleanOp::Union, cx).unwrap().body
    });

    let front = edge_near(&stepped, Point3::new(30.0, 0.0, 0.0), 0.2);
    let top = edge_near(&stepped, Point3::new(30.0, 0.5, 1.2), 0.2);

    // 1. Front chamfer under WallFoot::Stop (clamps to g=0.5 -> removes 60 * 0.25 = 15 mm^3 -> 20109.0).
    let chamf_front = vec![BlendAsk {
        edges: vec![front],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }];
    let t3_cstop = under(Proofs::Prove, |cx| {
        blend_tier3(
            &stepped,
            &chamf_front,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_cstop.done.body, "chamfer_cliff_stop");
    assert!((body_volume(&t3_cstop.done.body) - 20109.0).abs() < 1.0e-3);

    // 2. Front chamfer under WallFoot::CutUnder (full 1x1 triangle -> removes 30 mm^3 -> 20094.0).
    let cut_opts = BlendOptions {
        wall_foot: scx_blend::WallFoot::CutUnder,
        ..BlendOptions::default()
    };
    let t3_ccut = under(Proofs::Prove, |cx| {
        blend_tier3(&stepped, &chamf_front, &cut_opts, SpatialPolicy::Tier3, cx)
    })
    .unwrap();
    assert_contract_valid(&t3_ccut.done.body, "chamfer_cliff_cut_under");
    assert!((body_volume(&t3_ccut.done.body) - 20094.0).abs() < 1.0e-3);
    assert!(!t3_ccut.made.is_empty());

    // 3. Mixed disjoint request (front cliff + clean top) for both round and chamfer.
    let both_round = vec![BlendAsk {
        edges: vec![front, top],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let t3_both_r = under(Proofs::Prove, |cx| {
        blend_tier3(
            &stepped,
            &both_round,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    let leg_both_r = under(Proofs::Prove, |cx| {
        blend_tier3(
            &stepped,
            &both_round,
            &BlendOptions::default(),
            SpatialPolicy::LegacyOnly,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_both_r.done.body, "mixed_both_round");
    assert!(
        (body_volume(&t3_both_r.done.body) - body_volume(&leg_both_r.done.body)).abs() < 1.0e-3
    );

    let both_chamf = vec![BlendAsk {
        edges: vec![front, top],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }];
    let t3_both_c = under(Proofs::Prove, |cx| {
        blend_tier3(
            &stepped,
            &both_chamf,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_both_c.done.body, "mixed_both_chamfer");
    assert!((body_volume(&t3_both_c.done.body) - 20079.0).abs() < 1.0e-3);
}

#[test]
fn milestone4_collinear_slot_bridge_and_boss_revolve() {
    // 1. Stepped block with a rectangular slot parting its concave floor edge (`step_edge_pocket` slot).
    let slotted = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let step_cut = block(
            &Frame::from_axes(
                Point3::new(8.0, -1.0, 6.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(13.0),
                Length::from_mm(22.0),
                Length::from_mm(7.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let stepped = boolean(&base, &step_cut, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let slot = block(
            &Frame::from_axes(
                Point3::new(8.0, 10.0 - 1.3, 2.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(0.5),
                Length::from_mm(2.6),
                Length::from_mm(11.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&stepped, &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    let e1 = edge_near(&slotted, Point3::new(8.0, 4.35, 6.0), 0.3);
    let e2 = edge_near(&slotted, Point3::new(8.0, 15.65, 6.0), 0.3);
    let slot_asks = vec![BlendAsk {
        edges: vec![e1, e2],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let t3_slot = under(Proofs::Prove, |cx| {
        blend_tier3(
            &slotted,
            &slot_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_slot.done.body, "collinear_slot_bridge");
    assert_eq!(t3_slot.done.body.faces().count(), 13);
    assert!(
        (body_volume(&t3_slot.done.body) - 3358.590477).abs() < 1.0e-3,
        "slot bridge volume mismatch: {}",
        body_volume(&t3_slot.done.body)
    );
    assert!(!t3_slot.made.is_empty());

    // 2. Cylindrical boss on a flat plate: concave boss foot built via analytic revolved Torus.
    let boss_plate = under(Proofs::Prove, |cx| {
        let plate = block(
            &Frame::from_axes(
                Point3::new(-15.0, -15.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(30.0),
                Length::from_mm(30.0),
                Length::from_mm(5.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let boss = cylinder(
            &Frame::from_axes(
                Point3::new(0.0, 0.0, 5.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            Length::from_mm(6.0),
            Length::from_mm(10.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&plate, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let foot = boss_plate
        .edges()
        .find(|e| {
            e.middle()
                .is_some_and(|m| (m.z - 5.0).abs() < 1.0e-3 && (m.x * m.x + m.y * m.y).sqrt() < 7.0)
        })
        .unwrap()
        .id();
    let boss_asks = vec![BlendAsk {
        edges: vec![foot],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let leg_boss = under(Proofs::Prove, |cx| {
        blend_tier3(
            &boss_plate,
            &boss_asks,
            &BlendOptions::default(),
            SpatialPolicy::LegacyOnly,
            cx,
        )
    })
    .unwrap();
    let t3_boss = under(Proofs::Prove, |cx| {
        blend_tier3(
            &boss_plate,
            &boss_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_boss.done.body, "concave_boss_revolve");
    assert_eq!(
        t3_boss.done.body.faces().count(),
        leg_boss.done.body.faces().count()
    );
    assert!((body_volume(&t3_boss.done.body) - body_volume(&leg_boss.done.body)).abs() < 1.0e-3);
    // Analytic revolved boss torus must certify clean with 0 Owed::Tier3SpatialPlan debt.
    assert!(
        !t3_boss.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::Tier3SpatialPlan
            }
        )),
        "analytic boss revolve should not owe Tier3SpatialPlan: {:?}",
        t3_boss.done.report.warnings
    );
}

#[test]
fn wave1_overhanging_boss_cylindrical_pocket_and_analytic_certification() {
    // 1. Overhanging boss standing over a block's front edge (`boss_over_edge`, inset = 0, r = 2):
    //    block 40x30x5 + cylinder(R=10.5, H=30) at (0, 0, 5).
    let over_body = under(Proofs::Prove, |cx| {
        let blk = block(
            &Frame::from_axes(
                Point3::new(-20.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(40.0),
                Length::from_mm(30.0),
                Length::from_mm(5.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let boss = cylinder(
            &Frame::from_axes(
                Point3::new(0.0, 0.0, 5.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            Length::from_mm(10.5),
            Length::from_mm(30.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&blk, &boss, BooleanOp::Union, cx).unwrap().body
    });
    let over_foot = over_body
        .edges()
        .find(|e| {
            e.middle()
                .is_some_and(|m| (m.z - 5.0).abs() < 1.0e-3 && m.y > 5.0 && m.y < 15.0)
        })
        .unwrap()
        .id();
    let over_asks = vec![BlendAsk {
        edges: vec![over_foot],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let t3_over = under(Proofs::Prove, |cx| {
        blend_tier3(
            &over_body,
            &over_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_over.done.body, "wave1_boss_over_edge");
    assert_eq!(t3_over.done.body.faces().count(), 10);
    let r_b = 10.5_f64;
    let r_f = 2.0_f64;
    let expected_over_vol = 6000.0
        + 30.0 * PI * r_b * r_b
        + PI * (r_f * r_f * (r_b + 0.5 * r_f)
            - (0.25 * PI * r_f * r_f * (r_b + r_f) - r_f * r_f * r_f / 3.0));
    let got_over_vol = body_volume(&t3_over.done.body);
    assert!(
        (got_over_vol - expected_over_vol).abs() < 1.0e-3,
        "boss_over_edge volume mismatch: got {got_over_vol}, expected {expected_over_vol}"
    );
    assert!(
        !t3_over.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::Tier3SpatialPlan
            }
        )),
        "boss_over_edge should certify clean without Owed::Tier3SpatialPlan"
    );

    // 2. Step edge parted by a round cylindrical pocket (`step_edge_pocket`, a=1.3, d=1.0, r=1.0):
    //    both collinear spans blended into one analytic cylinder with cylindrical pocket subtracted.
    let pocket_body = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let step = block(
            &Frame::from_axes(
                Point3::new(8.0, -1.0, 6.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            [
                Length::from_mm(13.0),
                Length::from_mm(22.0),
                Length::from_mm(7.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let stepped = boolean(&base, &step, BooleanOp::Subtract, cx).unwrap().body;
        let pock = cylinder(
            &Frame::from_axes(
                Point3::new(7.0, 10.0, 2.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            Length::from_mm(1.3),
            Length::from_mm(11.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&stepped, &pock, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let e_lo = pocket_body
        .edges()
        .find(|e| {
            e.middle().is_some_and(|m| {
                (m.x - 8.0).abs() < 1.0e-3 && (m.z - 6.0).abs() < 1.0e-3 && m.y < 8.0
            })
        })
        .unwrap()
        .id();
    let e_hi = pocket_body
        .edges()
        .find(|e| {
            e.middle().is_some_and(|m| {
                (m.x - 8.0).abs() < 1.0e-3 && (m.z - 6.0).abs() < 1.0e-3 && m.y > 12.0
            })
        })
        .unwrap()
        .id();
    let pock_asks = vec![BlendAsk {
        edges: vec![e_lo, e_hi],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    }];
    let leg_pock = under(Proofs::Prove, |cx| {
        blend_tier3(
            &pocket_body,
            &pock_asks,
            &BlendOptions::default(),
            SpatialPolicy::LegacyOnly,
            cx,
        )
    })
    .unwrap();
    let t3_pock = under(Proofs::Prove, |cx| {
        blend_tier3(
            &pocket_body,
            &pock_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&t3_pock.done.body, "wave1_step_edge_pocket_cyl");
    assert!(
        (body_volume(&t3_pock.done.body) - body_volume(&leg_pock.done.body)).abs() < 1.0e-3,
        "step_edge_pocket volume mismatch: t3={} leg={}",
        body_volume(&t3_pock.done.body),
        body_volume(&leg_pock.done.body)
    );
    assert!(
        !t3_pock.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::Tier3SpatialPlan
            }
        )),
        "cylindrical pocket bridge should certify clean without Owed::Tier3SpatialPlan"
    );

    // 3. Repeated Gear-1 call on the same Scratch reuses Scratch::memo cleanly and skips breaks on
    //    AABB-isolated clean rounds.
    let clean_blk = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(30.0),
                Length::from_mm(30.0),
                Length::from_mm(30.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let top_e = edge_near(&clean_blk, Point3::new(15.0, 0.0, 30.0), 0.1);
    let clean_asks = vec![BlendAsk {
        edges: vec![top_e],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let r1 = {
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_tier3(
            &clean_blk,
            &clean_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            &mut cx,
        )
        .unwrap()
    };
    let r2 = {
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_tier3(
            &clean_blk,
            &clean_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            &mut cx,
        )
        .unwrap()
    };
    assert_contract_valid(&r1.done.body, "wave1_isolated_clean_1");
    assert_contract_valid(&r2.done.body, "wave1_isolated_clean_2");
    assert!((body_volume(&r1.done.body) - body_volume(&r2.done.body)).abs() < 1.0e-9);
}

#[test]
fn wave2_analytic_rib_conic_g2_cliffs_and_partial_arc_revolve() {
    // 1. Constant-radius colliding rib on a 20x3x10 rib (R=2.0 on both top edges -> R_a + R_b = 4 > 3):
    //    must merge along an exact SSI ridge AND certify clean without Owed::Tier3SpatialPlan!
    let rib = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(3.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let e_front = edge_near(&rib, Point3::new(10.0, 0.0, 10.0), 0.1);
    let e_back = edge_near(&rib, Point3::new(10.0, 3.0, 10.0), 0.1);
    let rib_asks = vec![BlendAsk {
        edges: vec![e_front, e_back],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let rib_res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &rib,
            &rib_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&rib_res.done.body, "wave2_analytic_colliding_rib");
    assert!(
        rib_res
            .done
            .report
            .warnings
            .iter()
            .any(|w| matches!(w.kind, WarningKind::CollidingBlendsMergedAtRidge { .. })),
        "expected CollidingBlendsMergedAtRidge warning, got {:?}",
        rib_res.done.report.warnings
    );
    assert!(
        !rib_res.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::Sampled {
                owed: Owed::Tier3SpatialPlan
            }
        )),
        "constant-R analytic colliding rib should certify without Owed::Tier3SpatialPlan"
    );

    // 2. Section::Conic(0.6) and Section::Smooth(G2) on a straight cliff plate (20x10x1.5, R=3.0):
    let plate = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(10.0),
                Length::from_mm(1.5),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let cliff_edge = edge_near(&plate, Point3::new(10.0, 0.0, 1.5), 0.1);
    let conic_asks = vec![BlendAsk {
        edges: vec![cliff_edge],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Conic(scx_surface::blend::Rho::new(0.6).unwrap()),
    }];
    let conic_res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &plate,
            &conic_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&conic_res.done.body, "wave2_conic_cliff");
    assert!(body_volume(&conic_res.done.body) < 20.0 * 10.0 * 1.5);

    let g2_asks = vec![BlendAsk {
        edges: vec![cliff_edge],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    }];
    let g2_res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &plate,
            &g2_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&g2_res.done.body, "wave2_g2_cliff");
    assert!(body_volume(&g2_res.done.body) < 20.0 * 10.0 * 1.5);

    // 3. Open circular-arc cliff (semicircular tab of radius 10, thickness 1.5, R=3.0) via
    //    Turn::Partial analytic revolve -> valid solid with analytic Surface::Torus!
    let tab = under(Proofs::Prove, |cx| {
        let segs = vec![
            Segment::Line {
                start: Point2::new(0.0, -10.0),
                end: Point2::new(10.0, -10.0),
            },
            Segment::Arc {
                centre: Point2::new(10.0, 0.0),
                start: Point2::new(10.0, -10.0),
                end: Point2::new(10.0, 10.0),
                sense: Sense::Forward,
            },
            Segment::Line {
                start: Point2::new(10.0, 10.0),
                end: Point2::new(0.0, 10.0),
            },
            Segment::Line {
                start: Point2::new(0.0, 10.0),
                end: Point2::new(0.0, -10.0),
            },
        ];
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(1.5)),
            cx,
        )
        .unwrap()
        .body
    });
    let arc_top = tab
        .edges()
        .find(|e| {
            e.middle()
                .is_some_and(|m| (m.z - 1.5).abs() < 1.0e-3 && m.x > 18.0)
        })
        .unwrap()
        .id();
    let arc_asks = vec![BlendAsk {
        edges: vec![arc_top],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Circle,
    }];
    let arc_res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &tab,
            &arc_asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&arc_res.done.body, "wave2_partial_arc_cliff");
    assert!(
        arc_res
            .done
            .body
            .faces()
            .any(|f| matches!(f.surface(), scx_surface::Surface::Torus(_))),
        "open circular-arc cliff should revolve an exact analytic Surface::Torus via Turn::Partial"
    );
}

#[test]
fn wave3_hold_line_definition_blend_record_roundtrip_and_station_eval() {
    // Thin plate (20x20x3) with a Section::Conic(0.6) cliff hold-line (r=4 > h=3):
    // produces a non-analytic curved NURBS strip face that Q5 Option B promotes in-place into
    // `Surface::Procedural(Definition::Blend(BlendSurface))` carrying `HoldLine`, round-tripped
    // bit-identically through both binary and text `scx-record`, with exact on-demand station eval.
    let plate = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(3.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let top_front = edge_near(&plate, Point3::new(10.0, 0.0, 3.0), 1.0e-3);
    let asks = vec![BlendAsk {
        edges: vec![top_front],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Conic(scx_surface::blend::Rho::new(0.6).unwrap()),
    }];
    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &plate,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "wave3_hold_line_definition_blend");

    // 1. Verify promoted `Definition::Blend` surface carries `HoldLine` and exact station eval.
    let mut found_proc_hold_line = false;
    for f in res.done.body.faces() {
        if let scx_surface::Surface::Procedural(p) = f.surface()
            && let scx_surface::Definition::Blend(bs) = p.definition()
            && let Some(hl) = bs.base().blend().hold_line()
        {
            found_proc_hold_line = true;
            assert_eq!(hl.kept_support, 0);
            assert!(
                hl.min_effective_r.mm() > 0.0 && hl.min_effective_r.mm() <= 4.0 + 1.0e-6,
                "unexpected min_effective_r: {}",
                hl.min_effective_r.mm()
            );
            let t_mid = 0.5 * (hl.cliff_span[0] + hl.cliff_span[1]);
            let st = bs
                .base()
                .blend()
                .hold_line_station(t_mid)
                .expect("on-demand HoldLine station evaluation must succeed at mid-span");
            let d_kept = (st.center - st.kept_point).length();
            let d_cliff = (st.center - st.cliff_point).length();
            assert!(
                (d_kept - st.effective_r).abs() < 1.0e-9
                    && (d_cliff - st.effective_r).abs() < 1.0e-9,
                "HoldLine station center must be equidistant from kept_point and cliff_point: \
                 d_kept={d_kept}, d_cliff={d_cliff}, r={}",
                st.effective_r
            );
        }
    }
    assert!(
        found_proc_hold_line,
        "expected non-analytic Mode B hold-line face to be promoted to Definition::Blend(HoldLine)"
    );
    assert!(
        res.made
            .iter()
            .any(|m| matches!(m.blend(), MadeBlend::Rolled(b) if b.hold_line().is_some())),
        "expected MadeBlend::Rolled with HoldLine metadata on promoted Mode B face"
    );

    // 2. Binary & text `scx-record` canonical bit-identical round-trip (`SurfaceKind::BlendHoldLine`).
    let doc = Document::default();
    let limits = scx_record::Limits::default();
    let bin = scx_record::encode(&res.done.body).expect("binary encode BlendHoldLine");
    let from_bin = scx_record::decode(&bin, &doc, limits).expect("binary decode BlendHoldLine");
    assert_eq!(
        scx_record::encode(&from_bin).unwrap(),
        bin,
        "binary encode -> decode -> encode must be bit-identical for BlendHoldLine"
    );
    let txt = scx_record::write_text(&res.done.body).expect("text encode BlendHoldLine");
    assert!(
        txt.contains("blend_hold_line"),
        "expected text record to contain blend_hold_line tag"
    );
    let from_txt = scx_record::read_text(&txt, &doc, limits).expect("text decode BlendHoldLine");
    assert_eq!(
        scx_record::encode(&from_txt).unwrap(),
        bin,
        "text -> binary round-trip must be bit-identical to direct binary encode"
    );
    assert_contract_valid(&from_bin, "wave3_hold_line_decoded_binary");
}

#[test]
fn wave3_vertex_sharing_mixed_cliff_corner_and_contract_since() {
    // Thin plate (20x20x3), proved upfront so `base.contract_proof()` is populated.
    // Blend BOTH a top horizontal cliff edge (r=4 > h=3, Mode B KeepEdges) AND an adjacent
    // vertical corner edge sharing a corner vertex (r=2.0) in one `blend_tier3` call!
    let plate = under(Proofs::Prove, |cx| {
        block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(3.0),
            ],
            cx,
        )
        .unwrap()
        .body
    });
    let proved_base = under(Proofs::Prove, |cx| {
        contract(&plate, cx, scx_brep::Contacts::default()).unwrap()
    });
    assert!(
        proved_base.body().contract_proof().is_some(),
        "proved base body must carry contract_proof for contract_since"
    );

    let top_front = edge_near(proved_base.body(), Point3::new(10.0, 0.0, 3.0), 1.0e-3);
    let vert_front_right = edge_near(proved_base.body(), Point3::new(20.0, 0.0, 1.5), 1.0e-3);
    let asks = vec![
        BlendAsk {
            edges: vec![top_front],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![vert_front_right],
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        },
    ];
    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            proved_base.body(),
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();

    // Verify incrementally via `verify_tier3_incremental` (`scx_check::contract_since`) and
    // compare against full `scx_check::contract` volume enclosure.
    let inc = under(Proofs::Prove, |cx| {
        scx_blend::verify_tier3_incremental(
            proved_base.body(),
            &res.done.body,
            scx_brep::Contacts::default(),
            cx,
        )
        .expect("verify_tier3_incremental must succeed on vertex-sharing mixed cliff corner")
    });
    let full = under(Proofs::Prove, |cx| {
        contract(&res.done.body, cx, scx_brep::Contacts::default()).unwrap()
    });
    let v_base = body_volume(proved_base.body());
    let v_out = body_volume(&res.done.body);
    assert!(
        v_out < v_base - 10.0 && v_out > 0.0,
        "expected material removed by both top cliff and vertical corner rounds: base={v_base}, out={v_out}"
    );
    let (iv, fv) = (inc.volume(), full.volume());
    assert!(
        iv.lo <= fv.hi && fv.lo <= iv.hi && iv.lo <= v_out && v_out <= iv.hi,
        "incremental contract_since volume enclosure {iv:?} must overlap full {fv:?} and enclose {v_out}"
    );
}

#[test]
fn round2_chamfer_cliff_modes_revolved_and_pick_not_honoured() {
    // 1. Stepped block (60x20x10 base + step at y=0.5, z=10..11.2):
    //    Equal chamfer d=1.0 on front top edge (y=0, z=10) under KeepEdges + WallFoot::Stop
    //    must stop at foot (g=0.5) and emit `PickNotHonoured(DistanceStopsAtEdge)`.
    let stepped = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(60.0),
                Length::from_mm(20.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let step_frame = Frame::from_axes(Point3::new(0.0, 0.5, 10.0), Vec3::X, Vec3::Z).unwrap();
        let step = block(
            &step_frame,
            [
                Length::from_mm(60.0),
                Length::from_mm(19.5),
                Length::from_mm(1.2),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&base, &step, BooleanOp::Union, cx).unwrap().body
    });
    let front = edge_near(&stepped, Point3::new(30.0, 0.0, 10.0), 0.2);

    let ask_eq = vec![BlendAsk {
        edges: vec![front],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }];
    let res_stop = under(Proofs::Prove, |cx| {
        blend_tier3(
            &stepped,
            &ask_eq,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res_stop.done.body, "round2_chamfer_stop_at_foot");
    assert!(
        res_stop.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::PickNotHonoured {
                why: scx_brep::op::NotHonoured::DistanceStopsAtEdge { .. }
            }
        )),
        "expected PickNotHonoured(DistanceStopsAtEdge), got {:?}",
        res_stop.done.report.warnings
    );

    // DistanceAngle chamfer on the same concave foot rolls past (truncated at foot plane)
    // and emits `PickNotHonoured(EdgeRolledPast)`.
    let top_ledge = stepped
        .faces()
        .find(|f| {
            f.bounding_box().is_some_and(|b| {
                (b.min().z - 10.0).abs() < 1e-3
                    && (b.max().z - 10.0).abs() < 1e-3
                    && b.max().y < 1.0
            })
        })
        .unwrap()
        .id();
    let ask_ang = vec![BlendAsk {
        edges: vec![front],
        size: Size::Chamfer(scx_blend::Chamfer::DistanceAngle {
            distance: Length::from_mm(1.0),
            angle: core::f64::consts::FRAC_PI_4,
            along: top_ledge,
        }),
        section: Section::Chord,
    }];
    let res_ang = under(Proofs::Prove, |cx| {
        blend_tier3(
            &stepped,
            &ask_ang,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(
        &res_ang.done.body,
        "round2_chamfer_distance_angle_roll_past",
    );
    assert!(
        res_ang.done.report.warnings.iter().any(|w| matches!(
            w.kind,
            WarningKind::PickNotHonoured {
                why: scx_brep::op::NotHonoured::EdgeRolledPast
            }
        )),
        "expected PickNotHonoured(EdgeRolledPast), got {:?}",
        res_ang.done.report.warnings
    );

    // 2. Revolved circular chamfer on a hollow tube across seam angles (0°, 90°, 180°).
    for seam_deg in [0.0_f64, 90.0, 180.0] {
        let tube = hollow_tube(10.0, 9.0, 20.0, seam_deg);
        let outer_top = tube
            .edges()
            .find(|e| {
                e.middle().is_some_and(|m| {
                    (m.z - 20.0).abs() < 1.0e-3 && (m.x * m.x + m.y * m.y).sqrt() > 9.5
                })
            })
            .unwrap()
            .id();
        let ask_tube = vec![BlendAsk {
            edges: vec![outer_top],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(1.5))),
            section: Section::Chord,
        }];
        let res_tube = under(Proofs::Prove, |cx| {
            blend_tier3(
                &tube,
                &ask_tube,
                &BlendOptions::default(),
                SpatialPolicy::Tier3,
                cx,
            )
        })
        .unwrap();
        assert_contract_valid(&res_tube.done.body, "round2_revolved_tube_chamfer");
        let v_before = body_volume(&tube);
        let v_after = body_volume(&res_tube.done.body);
        assert!(
            v_after < v_before - 10.0 && v_after > 0.0,
            "revolved chamfer at seam {seam_deg}° must remove material cleanly: before={v_before}, after={v_after}"
        );
    }
}

#[test]
fn round2_curved_wall_roll_past_and_slanted_end_clipping() {
    // 1. Curved-wall cliff (`cylinder_cliff`-style cylinder topped by a flat shelf):
    //    Rounding the shelf-cylinder intersection wider than the cylinder's cliff face rolls
    //    smoothly onto the continued cylinder surface under KeepEdges.
    let cyl_bar = under(Proofs::Prove, |cx| {
        let cyl_frame = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let cyl = cylinder(&cyl_frame, Length::from_mm(10.0), Length::from_mm(40.0), cx)
            .unwrap()
            .body;
        let cut_frame = Frame::from_axes(Point3::new(-1.0, -15.0, 8.5), Vec3::X, Vec3::Z).unwrap();
        let cutter = block(
            &cut_frame,
            [
                Length::from_mm(42.0),
                Length::from_mm(30.0),
                Length::from_mm(5.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let flat_top = boolean(&cyl, &cutter, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let bot_frame =
            Frame::from_axes(Point3::new(-1.0, -15.0, -15.0), Vec3::X, Vec3::Z).unwrap();
        let bot_cut = block(
            &bot_frame,
            [
                Length::from_mm(42.0),
                Length::from_mm(30.0),
                Length::from_mm(20.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&flat_top, &bot_cut, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let top_edge = cyl_bar
        .edges()
        .find(|e| {
            e.middle()
                .is_some_and(|m| (m.z - 8.5).abs() < 1e-2 && m.y > 0.0 && (m.x - 20.0).abs() < 5.0)
        })
        .unwrap()
        .id();
    let ask_cyl = vec![BlendAsk {
        edges: vec![top_edge],
        size: Size::Radius(Length::from_mm(4.5)),
        section: Section::Circle,
    }];
    let res_cyl = under(Proofs::Prove, |cx| {
        blend_tier3(
            &cyl_bar,
            &ask_cyl,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res_cyl.done.body, "round2_curved_wall_roll_past");
    assert!(body_volume(&res_cyl.done.body) < body_volume(&cyl_bar));

    // 2. Slanted end-plane chamfer clipping: a trapezoidal prism whose front top edge meets
    //    a slanted end wall at x = 20..24; chamfering wider than the step width clips flush on
    //    the slanted end wall via `slanted_end_plane` + `clip_tool_to_plane`.
    let trap = under(Proofs::Prove, |cx| {
        let segs = vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(20.0, 0.0)),
            Segment::line(Point2::new(20.0, 0.0), Point2::new(24.0, 10.0)),
            Segment::line(Point2::new(24.0, 10.0), Point2::new(0.0, 10.0)),
            Segment::line(Point2::new(0.0, 10.0), Point2::new(0.0, 0.0)),
        ];
        let reg = Region::new(segs, vec![], Document::default().resolution()).unwrap();
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(1.5)),
            cx,
        )
        .unwrap()
        .body
    });
    let front_top = edge_near(&trap, Point3::new(10.0, 0.0, 1.5), 0.2);
    let ask_slant = vec![BlendAsk {
        edges: vec![front_top],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(2.0))),
        section: Section::Chord,
    }];
    let res_slant = under(Proofs::Prove, |cx| {
        blend_tier3(
            &trap,
            &ask_slant,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res_slant.done.body, "round2_slanted_end_chamfer");
    let v_trap = body_volume(&trap);
    let v_out = body_volume(&res_slant.done.body);
    assert!(
        v_out < v_trap - 5.0 && v_out > 0.0,
        "slanted-end chamfer must cut cleanly: before={v_trap}, after={v_out}"
    );
}

#[test]
fn round2_symmetric_foreign_boss_hole_and_leaning_frustum() {
    // 1. Concave fillet along an L-bracket root with a recessed circular blind hole in its
    //    band: Tier-3 clips the concave fill tool against the hole mouth column so the hole
    //    remains open through the fillet.
    let bracket_with_hole = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(40.0),
                Length::from_mm(25.0),
                Length::from_mm(6.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let wall_frame = Frame::from_axes(Point3::new(0.0, 0.0, 6.0), Vec3::X, Vec3::Z).unwrap();
        let wall = block(
            &wall_frame,
            [
                Length::from_mm(40.0),
                Length::from_mm(6.0),
                Length::from_mm(16.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let l_body = boolean(&base, &wall, BooleanOp::Union, cx).unwrap().body;
        let hole_frame = Frame::from_axes(Point3::new(20.0, 8.5, 2.0), Vec3::X, Vec3::Z).unwrap();
        let hole = cylinder(&hole_frame, Length::from_mm(1.5), Length::from_mm(6.0), cx)
            .unwrap()
            .body;
        boolean(&l_body, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let root = edge_near(&bracket_with_hole, Point3::new(20.0, 6.0, 6.0), 0.2);
    let ask_concave = vec![BlendAsk {
        edges: vec![root],
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    }];
    let res_hole = under(Proofs::Prove, |cx| {
        blend_tier3(
            &bracket_with_hole,
            &ask_concave,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res_hole.done.body, "round2_concave_fillet_keeps_hole_open");
    // Volume gain must be strictly less than an unobstructed 40mm R=5 concave fillet
    // because the hole mouth stays open through the fill.
    let full_gain = 40.0 * (1.0 - PI / 4.0) * 25.0;
    let actual_gain = body_volume(&res_hole.done.body) - body_volume(&bracket_with_hole);
    assert!(
        actual_gain > 0.5 * full_gain && actual_gain < full_gain - 1.0,
        "hole must stay open through concave fillet: gain={actual_gain}, full={full_gain}"
    );

    // 2. Convex round past a leaning planar frustum boss (`build_leaning_planar_boss_intersection`):
    //    Boss walls lean inward; round stops against the leaning boss footprint.
    let with_frustum = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(40.0),
                Length::from_mm(25.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let frustum_frame =
            Frame::from_axes(Point3::new(20.0, 5.0, 12.0), Vec3::X, Vec3::Z).unwrap();
        let cone_boss = scx_make::cone(
            &frustum_frame,
            [Length::from_mm(2.2), Length::from_mm(1.2)],
            Length::from_mm(5.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&base, &cone_boss, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let front_top = edge_near(&with_frustum, Point3::new(20.0, 0.0, 12.0), 0.2);
    let ask_convex = vec![BlendAsk {
        edges: vec![front_top],
        size: Size::Radius(Length::from_mm(6.0)),
        section: Section::Circle,
    }];
    let res_boss = under(Proofs::Prove, |cx| {
        blend_tier3(
            &with_frustum,
            &ask_convex,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res_boss.done.body, "round2_convex_round_conical_boss");
    let full_loss = 40.0 * (1.0 - PI / 4.0) * 36.0;
    let actual_loss = body_volume(&with_frustum) - body_volume(&res_boss.done.body);
    assert!(
        actual_loss > 0.5 * full_loss && actual_loss < full_loss - 0.5,
        "conical boss must preserve material under convex round: loss={actual_loss}, full={full_loss}"
    );
}

#[test]
fn round2_opposite_convexity_low_step_pair_s_curve() {
    // Stepped block with shallow riser height H = 3.0 mm; simultaneous convex top round (R=2.0)
    // and concave foot fillet (R=2.0) have combined reach 4.0 > 3.0, triggering LowStepPairEvent.
    let step_body = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(40.0),
                Length::from_mm(30.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let upper_frame = Frame::from_axes(Point3::new(0.0, 15.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let upper = block(
            &upper_frame,
            [
                Length::from_mm(40.0),
                Length::from_mm(15.0),
                Length::from_mm(3.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&base, &upper, BooleanOp::Union, cx).unwrap().body
    });
    let step_foot = edge_near(&step_body, Point3::new(20.0, 15.0, 10.0), 0.2);
    let step_top = edge_near(&step_body, Point3::new(20.0, 15.0, 13.0), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![step_top, step_foot],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];

    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(&step_body, &asks, &CpuSpatialOracle, cx)
    })
    .unwrap();
    assert!(
        !diag.refined.low_step_pairs.is_empty(),
        "expected LowStepPairEvent on shallow step H=3 with R_top=R_foot=2"
    );

    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &step_body,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "round2_low_step_pair_s_curve");
    assert!(!res.made.is_empty());
}

#[test]
fn review_repro1_turned_wall_along_08_06() {
    // PR #4064 review Repro 1: block 30 x 3 x 12 rotated about Z so its long edge runs along
    // (0.8, 0.6), one long top edge rounded with r = 4. Must take off 90.3153 mm^3.
    let frame = Frame::from_axes(Point3::ORIGIN, Vec3::new(0.8, 0.6, 0.0), Vec3::Z).unwrap();
    let wall = under(Proofs::Prove, |cx| {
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
    let top_edge = edge_near(&wall, Point3::new(12.0, 9.0, 12.0), 0.1);
    let asks = vec![BlendAsk {
        edges: vec![top_edge],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &wall,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "review_repro1_turned_wall");
    let removed = body_volume(&wall) - body_volume(&res.done.body);
    assert!(
        (removed - 90.3153).abs() < 1.0e-3,
        "turned wall removed volume mismatch: got {removed:.4}, expected 90.3153"
    );
}

#[test]
fn review_repro2_step_edge_pocket_hole_chamfer_lean50() {
    // PR #4064 review Repro 2: `step_edge_pocket` with feature="hole", blend="chamfer",
    // lean=50 deg, defaults (a=1.3, off=1.25, high=1.0, r=0.6). Must yield volume 3630.7708.
    let body = under(Proofs::Prove, |cx| {
        let base = block(
            &Frame::WORLD,
            [
                Length::from_mm(20.0),
                Length::from_mm(20.0),
                Length::from_mm(12.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let lean = 50.0_f64.to_radians();
        let top = 8.0 + 7.0 * lean.cos() / lean.sin();
        let poly = Region::new(
            vec![
                Segment::Line {
                    start: Point2::new(8.0, 6.0),
                    end: Point2::new(21.0, 6.0),
                },
                Segment::Line {
                    start: Point2::new(21.0, 6.0),
                    end: Point2::new(21.0, 13.0),
                },
                Segment::Line {
                    start: Point2::new(21.0, 13.0),
                    end: Point2::new(top, 13.0),
                },
                Segment::Line {
                    start: Point2::new(top, 13.0),
                    end: Point2::new(8.0, 6.0),
                },
            ],
            Vec::new(),
            base.resolution(),
        )
        .unwrap();
        let step_frame = Frame::from_axes(
            Point3::new(0.0, 21.0, 0.0),
            Vec3::X,
            Vec3::new(0.0, -1.0, 0.0),
        )
        .unwrap();
        let step = extrude(
            &poly,
            &step_frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(22.0)),
            cx,
        )
        .unwrap()
        .body;
        let stepped = boolean(&base, &step, BooleanOp::Subtract, cx).unwrap().body;
        let hole_frame =
            Frame::from_axes(Point3::new(8.0 + 1.25, 10.0, -1.0), Vec3::X, Vec3::Z).unwrap();
        let hole = cylinder(&hole_frame, Length::from_mm(1.3), Length::from_mm(8.0), cx)
            .unwrap()
            .body;
        boolean(&stepped, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    let foot_edge = edge_near(&body, Point3::new(8.0, 4.82, 6.0), 0.5);
    let asks = vec![BlendAsk {
        edges: vec![foot_edge],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(0.6))),
        section: Section::Chord,
    }];
    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &body,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "review_repro2_step_edge_pocket_hole");
    let vol = body_volume(&res.done.body);
    assert!(
        (vol - 3630.7708).abs() < 1.0e-3,
        "step_edge_pocket hole/chamfer/lean=50 volume mismatch: got {vol:.4}, expected 3630.7708"
    );
}

#[test]
fn review_repro3_slanted_step_with_floor_hole() {
    // PR #4064 review Repro 3: outline (0,0),(20,0),(20,16),(10,16),(10,6),(0,6) in (y,z), 40 long
    // along x, cut off where x > 22 + y, hole r=0.5 through floor at (15, 9), foot edge rounded
    // with r = 2. Must add 26.8556 mm^3.
    let body = under(Proofs::Prove, |cx| {
        let doc_res = cx.doc.resolution();
        let pts = [
            Point2::new(0.0, 0.0),
            Point2::new(20.0, 0.0),
            Point2::new(20.0, 16.0),
            Point2::new(10.0, 16.0),
            Point2::new(10.0, 6.0),
            Point2::new(0.0, 6.0),
        ];
        let segs: Vec<Segment> = (0..pts.len())
            .map(|i| Segment::Line {
                start: pts[i],
                end: pts[(i + 1) % pts.len()],
            })
            .collect();
        let profile = Region::new(segs, Vec::new(), doc_res).unwrap();
        // Frame with X=+Y, Z=+X => Y = Z x X = +Z, mapping 2D (y, z) to (0, y, z) extruded along +X.
        let ext_frame = Frame::from_axes(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let step = extrude(
            &profile,
            &ext_frame,
            Span::new(Length::from_mm(0.0), Length::from_mm(40.0)),
            cx,
        )
        .unwrap()
        .body;

        // Cut off half-space x > 22 + y (normal pointing into removed half-space: (1, -1, 0)/sqrt(2)).
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let cut_n = Vec3::new(s, -s, 0.0);
        let cut_ax = Vec3::new(s, s, 0.0);
        let cut_origin = Point3::new(22.0, 0.0, 0.0) - cut_ax * 50.0 - Vec3::Z * 50.0;
        let cut_frame = Frame::from_axes(cut_origin, cut_ax, cut_n).unwrap();
        let cut_box = block(
            &cut_frame,
            [
                Length::from_mm(120.0),
                Length::from_mm(120.0),
                Length::from_mm(60.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        let slanted = boolean(&step, &cut_box, BooleanOp::Subtract, cx)
            .unwrap()
            .body;

        let hole_frame = Frame::from_axes(Point3::new(15.0, 9.0, -1.0), Vec3::X, Vec3::Z).unwrap();
        let hole = cylinder(&hole_frame, Length::from_mm(0.5), Length::from_mm(10.0), cx)
            .unwrap()
            .body;
        boolean(&slanted, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });

    let foot_edge = edge_near(&body, Point3::new(16.0, 10.0, 6.0), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![foot_edge],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &body,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "review_repro3_slanted_step_floor_hole");
    let added = body_volume(&res.done.body) - body_volume(&body);
    assert!(
        (added - 26.8556).abs() < 1.0e-3,
        "slanted step with floor hole added volume mismatch: got {added:.4}, expected 26.8556"
    );
}

#[test]
fn review_repro4_posts_wall_foot_stop_axis_and_rotated() {
    // PR #4064 review Repro 4a (axis-aligned): plate 40 x 20 x 10, front top edge rounded r = 4,
    // round post r = 3 at (10, 5) + cone r = 3.5 -> 1.5 at (30, 5), under WallFoot::Stop.
    // Must take off 133.4560 mm^3 (never cutting under the cone).
    let plate_posts = under(Proofs::Prove, |cx| {
        let plate = block(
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
        let post_frame = Frame::from_axes(Point3::new(10.0, 5.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let post = cylinder(&post_frame, Length::from_mm(3.0), Length::from_mm(6.0), cx)
            .unwrap()
            .body;
        let with_post = boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body;
        let cone_frame = Frame::from_axes(Point3::new(30.0, 5.0, 10.0), Vec3::X, Vec3::Z).unwrap();
        let cone = scx_make::cone(
            &cone_frame,
            [Length::from_mm(3.5), Length::from_mm(1.5)],
            Length::from_mm(8.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&with_post, &cone, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let front_top = edge_near(&plate_posts, Point3::new(20.0, 0.0, 10.0), 0.2);
    let asks = vec![BlendAsk {
        edges: vec![front_top],
        size: Size::Radius(Length::from_mm(4.0)),
        section: Section::Circle,
    }];
    let res = under(Proofs::Prove, |cx| {
        blend_tier3(
            &plate_posts,
            &asks,
            &BlendOptions::default(),
            SpatialPolicy::Tier3,
            cx,
        )
    })
    .unwrap();
    assert_contract_valid(&res.done.body, "review_repro4_axis_post_and_cone");
    let removed = body_volume(&plate_posts) - body_volume(&res.done.body);
    assert!(
        (removed - 133.4560).abs() < 1.0e-3,
        "plate with round post + cone removed volume mismatch: got {removed:.4}, expected 133.4560"
    );

    // PR #4064 review Repro 4b (rotated along (0.8, 0.6)): verify square post, cone, and sphere
    // on the rotated plate under WallFoot::Stop are NEVER silently cut under.
    let rot_x = Vec3::new(0.8, 0.6, 0.0);
    let rot_y = Vec3::new(-0.6, 0.8, 0.0);
    let rot_frame = Frame::from_axes(Point3::ORIGIN, rot_x, Vec3::Z).unwrap();
    let full_unclipped_loss = 40.0 * (1.0 - PI / 4.0) * 16.0;

    let make_rot_plate = |cx: &mut Cx<'_>| {
        block(
            &rot_frame,
            [
                Length::from_mm(40.0),
                Length::from_mm(20.0),
                Length::from_mm(10.0),
            ],
            cx,
        )
        .unwrap()
        .body
    };
    let pt_rot =
        |lx: f64, ly: f64, lz: f64| Point3::ORIGIN + rot_x * lx + rot_y * ly + Vec3::Z * lz;

    // 4b-i: Rotated square post.
    let rot_sq = under(Proofs::Prove, |cx| {
        let p = make_rot_plate(cx);
        let sf = Frame::from_axes(pt_rot(17.0, 2.0, 10.0), rot_x, Vec3::Z).unwrap();
        let sq = block(
            &sf,
            [
                Length::from_mm(6.0),
                Length::from_mm(6.0),
                Length::from_mm(6.0),
            ],
            cx,
        )
        .unwrap()
        .body;
        boolean(&p, &sq, BooleanOp::Union, cx).unwrap().body
    });
    // 4b-ii: Rotated cone post.
    let rot_cone = under(Proofs::Prove, |cx| {
        let p = make_rot_plate(cx);
        let cf = Frame::from_axes(pt_rot(20.0, 5.0, 10.0), rot_x, Vec3::Z).unwrap();
        let cn = scx_make::cone(
            &cf,
            [Length::from_mm(3.5), Length::from_mm(1.5)],
            Length::from_mm(6.0),
            cx,
        )
        .unwrap()
        .body;
        boolean(&p, &cn, BooleanOp::Union, cx).unwrap().body
    });
    // 4b-iii: Rotated sphere boss.
    let rot_sphere = under(Proofs::Prove, |cx| {
        let p = make_rot_plate(cx);
        let spf = Frame::from_axes(pt_rot(20.0, 4.5, 11.0), rot_x, Vec3::Z).unwrap();
        let sp = scx_make::sphere(&spf, Length::from_mm(3.0), cx)
            .unwrap()
            .body;
        boolean(&p, &sp, BooleanOp::Union, cx).unwrap().body
    });

    for (label, b) in [
        ("rot_square_post", &rot_sq),
        ("rot_cone_post", &rot_cone),
        ("rot_sphere_boss", &rot_sphere),
    ] {
        let edge = edge_near(b, pt_rot(20.0, 0.0, 10.0), 0.2);
        let ask = vec![BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(4.0)),
            section: Section::Circle,
        }];
        let out = under(Proofs::Prove, |cx| {
            blend_tier3(b, &ask, &BlendOptions::default(), SpatialPolicy::Tier3, cx)
        });
        if let Ok(done) = out {
            assert_contract_valid(&done.done.body, label);
            let loss = body_volume(b) - body_volume(&done.done.body);
            assert!(
                loss < full_unclipped_loss - 0.5,
                "{label}: WallFoot::Stop must never cut under rotated obstacle (loss={loss:.4}, full={full_unclipped_loss:.4})"
            );
        }
    }
}

#[test]
fn review_certified_nurbs_hull_proxy_bounds_enclose_surface() {
    // Extrude an elliptical cylinder (whose side wall is a curved Surface::Nurbs / procedural
    // surface) and verify `build_tier3_scene`'s certified Bézier hull `FlatProxyTri` bounds
    // strictly enclose sampled surface points (`min_tri_dist <= chord_margin`).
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
    let reg = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let body = under(Proofs::Prove, |cx| {
        extrude(
            &reg,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let top_edge = body
        .edges()
        .find(|e| e.middle().is_some_and(|m| (m.z - 2.0).abs() < 1.0e-3))
        .unwrap()
        .id();
    let diag = under(Proofs::Prove, |cx| {
        diagnose_tier3(
            &body,
            &[BlendAsk {
                edges: vec![top_edge],
                size: Size::Radius(Length::from_mm(3.0)),
                section: Section::Circle,
            }],
            &CpuSpatialOracle,
            cx,
        )
        .unwrap()
    });
    let scene = diag.scene.expect("expected Gear-2 Tier3Scene");
    assert!(
        !scene.snapshot.tris.is_empty(),
        "expected certified proxy triangles for elliptical NURBS/procedural wall"
    );

    let pt_tri_dist = |p: Point3, a: Point3, b: Point3, c: Point3| -> f64 {
        let ab = b - a;
        let ac = c - a;
        let ap = p - a;
        let d1 = ab.dot(ap);
        let d2 = ac.dot(ap);
        if d1 <= 0.0 && d2 <= 0.0 {
            return (p - a).length();
        }
        let bp = p - b;
        let d3 = ab.dot(bp);
        let d4 = ac.dot(bp);
        if d3 >= 0.0 && d4 <= d3 {
            return (p - b).length();
        }
        let vc = d1 * d4 - d3 * d2;
        if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
            let v = d1 / (d1 - d3);
            return (p - (a + ab * v)).length();
        }
        let cp = p - c;
        let d5 = ab.dot(cp);
        let d6 = ac.dot(cp);
        if d6 >= 0.0 && d5 <= d6 {
            return (p - c).length();
        }
        let vb = d5 * d2 - d1 * d6;
        if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
            let w = d2 / (d2 - d6);
            return (p - (a + ac * w)).length();
        }
        let va = d3 * d6 - d5 * d4;
        if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
            let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            return (p - (b + (c - b) * w)).length();
        }
        let denom = va + vb + vc;
        if denom.abs() <= 1.0e-18 {
            return (p - a).length().min((p - b).length()).min((p - c).length());
        }
        let v = vb / denom;
        let w = vc / denom;
        (p - (a + ab * v + ac * w)).length()
    };

    // For every face represented by proxy triangles, verify sampled surface points lie inside
    // the certified `chord_margin` envelope of its triangles.
    let mut checked_faces = 0_usize;
    for (site_idx, entity) in scene.site_entities.iter().enumerate() {
        let scx_blend::tier3::SiteEntity::Face(fid) = *entity else {
            continue;
        };
        let site_id = u32::try_from(site_idx).unwrap();
        let face_tris: Vec<_> = scene
            .snapshot
            .tris
            .iter()
            .filter(|t| t.site_id == site_id)
            .collect();
        if face_tris.is_empty() {
            continue;
        }
        checked_faces += 1;
        let face = body.face(fid).unwrap();
        let uv_box = face.uv_box().unwrap();
        let u0 = uv_box.min().x;
        let u1 = uv_box.max().x;
        let v0 = uv_box.min().y;
        let v1 = uv_box.max().y;
        for iu in 0..=6 {
            for iv in 0..=6 {
                let u = u0 + (u1 - u0) * (f64::from(iu) / 6.0);
                let v = v0 + (v1 - v0) * (f64::from(iv) / 6.0);
                let p = face.surface().point(Point2::new(u, v));
                let enclosed = face_tris.iter().any(|t| {
                    let a = Point3::new(f64::from(t.v0[0]), f64::from(t.v0[1]), f64::from(t.v0[2]));
                    let b = Point3::new(f64::from(t.v1[0]), f64::from(t.v1[1]), f64::from(t.v1[2]));
                    let c = Point3::new(f64::from(t.v2[0]), f64::from(t.v2[1]), f64::from(t.v2[2]));
                    pt_tri_dist(p, a, b, c) <= f64::from(t.chord_margin) + 1.0e-5
                });
                assert!(
                    enclosed,
                    "sampled point {p:?} on face {fid:?} exceeded certified proxy hull margin"
                );
            }
        }
    }
    assert!(
        checked_faces > 0,
        "expected at least one NURBS face checked"
    );
}
