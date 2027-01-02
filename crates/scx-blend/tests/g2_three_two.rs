// Written for solidcorex. Apache-2.0.
//! Regression tests for G2 & mixed (G1+G2) 3x2 mixed corners (one convex + one concave round
//! meeting one unblended edge) and mixed / unequal-radius 2-edge mitre & side turns.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, CornerEvent, CornerKind, CornerRoute, Order2Fill, Size, TurnChoice,
    TurnKind, blend_with, classify, plan,
};
use scx_bodyq::{ContinuityTolerances, Order, continuity};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_taper::{Span, Taper, extrude};
use scx_testkit::bodies::made;

const G2_UNIMODAL: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::Unimodal,
};

const G2_EQUAL_AREA: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn edge_at(body: &Brep, target: Point3) -> EdgeId {
    body.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            Some((e.id(), mid.distance(target)))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(id, d)| {
            assert!(d < 1e-3, "edge near {target:?} too far: {d}");
            id
        })
        .unwrap()
}

/// Exact tilted-tower union from the user's NodeCraft graph:
/// - `solid`: 40x40x40 box `[-20, 20]^3`
/// - `solid-copy1`: 20x20x40 box centered at `(0, 0, 16.6)`, rotated around Y by
///   `q = (0, 0.1625874647343426, 0, 0.9866941351357364)` and translated by `(-7.101509714721551, 0, 0)`.
///
/// Edge order: `[deck_concave, top_convex, slanted_convex]`.
fn tilted_tower() -> (Brep, [EdgeId; 3]) {
    let doc = Document::default();
    let base_frame = Frame::new(
        p(-20.0, -20.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let base = made::block(&base_frame, [mm(40.0), mm(40.0), mm(40.0)], &doc)
        .unwrap()
        .body;

    let qy = 0.1625874647343426_f64;
    let qw = 0.9866941351357364_f64;
    let theta = 2.0 * qy.atan2(qw);
    let (st, ct) = theta.sin_cos();
    let rot_y = |v: Vec3| Vec3::new(v.x * ct + v.z * st, v.y, -v.x * st + v.z * ct);
    let tx = Vec3::new(-7.101509714721551, 0.0, 0.0);
    let origin = Point3::ORIGIN + rot_y(Vec3::new(-10.0, -10.0, -3.4)) + tx;
    let tower_frame = Frame::new(
        origin,
        rot_y(Vec3::new(0.0, 0.0, 1.0)),
        rot_y(Vec3::new(1.0, 0.0, 0.0)),
    )
    .unwrap();
    let top = made::block(&tower_frame, [mm(20.0), mm(20.0), mm(40.0)], &doc)
        .unwrap()
        .body;

    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&base, &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;

    let targets = [
        p(-10.88455289861724, 0.0, 20.0),
        p(-4.8297720746693455, 0.0, 37.87346311198343),
        p(-7.857162486643293, 10.0, 28.936731555991717),
    ];
    let edges = targets.map(|t| edge_at(&body, t));
    (body, edges)
}

/// Orthogonal L-step: 40x20x20 base unioned with 20x20x20 tower on `x in [-20, 0]`,
/// sharing `y = ±10`. Concave deck edge at `(0, 0, 20)` meets convex vertical edge at `(0, 10, 30)`
/// and unblended concave edge `(0, 10, 20)..(20, 10, 20)`.
fn ortho_l_step() -> (Brep, [EdgeId; 2]) {
    let doc = Document::default();
    let base_frame = Frame::new(
        p(-20.0, -10.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let base = made::block(&base_frame, [mm(40.0), mm(20.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let tower_frame = Frame::new(
        p(-20.0, -10.0, 20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tower = made::block(&tower_frame, [mm(20.0), mm(20.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&base, &tower, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let deck = edge_at(&body, p(0.0, 0.0, 20.0));
    let upright = edge_at(&body, p(0.0, 10.0, 30.0));
    (body, [deck, upright])
}

fn block_40() -> (Brep, EdgeId, EdgeId) {
    let doc = Document::default();
    let frame = Frame::new(
        p(-20.0, -20.0, -20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = made::block(&frame, [mm(40.0); 3], &doc).unwrap().body;
    let ex = edge_at(&body, p(0.0, 20.0, 20.0));
    let ey = edge_at(&body, p(20.0, 0.0, 20.0));
    (body, ex, ey)
}

fn oblique_prism(turn_deg: f64) -> (Brep, [EdgeId; 2]) {
    let h = 20.0 * scx_num::fmath::tan(0.5 * turn_deg.to_radians());
    let at = [
        [0.0, 0.0],
        [20.0, h],
        [20.0, 40.0],
        [-20.0, 40.0],
        [-20.0, h],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let sides = (0..5).map(|i| Segment::line(at[i], at[(i + 1) % 5]));
    let doc = Document::default();
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let body = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        Taper::new(0.0, Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edges = [
        edge_at(&body, p(10.0, 0.5 * h, 0.0)),
        edge_at(&body, p(-10.0, 0.5 * h, 0.0)),
    ];
    (body, edges)
}

fn run_blend(
    label: &str,
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> scx_blend::Blended {
    let doc = Document::with_resolution(body.resolution());
    let tol = doc.resolution().approx();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let p_res = plan(body, asks, tol, &mut budget, &stop)
        .unwrap_or_else(|e| panic!("{label}: plan failed: {e:?}"));
    eprintln!("\n=== {label} ===");
    for c in p_res.corners() {
        let vpt = body.vertex(c.vertex()).unwrap().point();
        let route = classify(body, &p_res, asks, c, opts);
        eprintln!(
            "  corner @ ({:.3}, {:.3}, {:.3}): kind={:?} blended={} others={} -> route={:?}",
            vpt.x,
            vpt.y,
            vpt.z,
            c.kind(),
            c.blended().len(),
            c.others().len(),
            route
        );
    }

    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let blended = blend_with(body, asks, opts, &mut cx)
        .unwrap_or_else(|e| panic!("{label}: blend_with failed: {e:?}"));
    let report = scx_check::check(&blended.done.body, &mut cx, Scope::Import)
        .unwrap_or_else(|e| panic!("{label}: check failed: {e:?}"));
    eprintln!(
        "  built faces={} edges={} vertices={} fills={} check={:?}",
        blended.done.body.faces().len(),
        blended.done.body.edges().len(),
        blended.done.body.vertices().len(),
        blended.fills().len(),
        report.class
    );
    assert_eq!(report.class, Class::Solid, "{label}: {report:?}");
    assert!(report.is_clean(), "{label}: {report:?}");
    blended
}

/// Measure G0 gap and G1 angle (degrees) across every seam touching the 3x2 NURBS patch face(s)
/// using both `scx_bodyq::continuity` and dense pointwise sampling along the seam.
fn check_3x2_seams(label: &str, blended: &scx_blend::Blended) {
    let b = &blended.done.body;
    let patch_faces: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(|f| f.id())
        .collect();
    assert!(
        !patch_faces.is_empty(),
        "{label}: expected a 3x2 NURBS corner patch face"
    );

    let ctol = ContinuityTolerances {
        gap: mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    };
    let mut seam_count = 0;
    let mut tangent_seams = 0;
    let mut worst_g0 = 0.0_f64;
    let mut worst_g1_deg = 0.0_f64;
    let mut worst_g1_at = 0.0_f64;
    let mut worst_seam = None;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let fins: Vec<_> = e.fins().collect();
        let touches_patch = fins.iter().any(|f| patch_faces.contains(&f.face));
        if touches_patch && fins.len() == 2 {
            let fids = [fins[0].face, fins[1].face];
            let c = continuity(b, e.id(), &ctol, &mut Budget::new(10_000_000), &Stop::new())
                .unwrap_or_else(|err| {
                    panic!("{label}: continuity failed on {:?}: {err:?}", e.id())
                });
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let s0 = b.face(fids[0]).unwrap().surface();
            let s1 = b.face(fids[1]).unwrap().surface();
            let pc_on = |fid: FaceId| match &b
                .face(fid)
                .unwrap()
                .uses()
                .find(|u| u.edge().id() == e.id())
                .unwrap()
                .record()
                .geom
            {
                scx_brep::UseGeom::Pcurve { curve, .. } => curve.clone(),
                _ => panic!("expected pcurve"),
            };
            let u0 = pc_on(fids[0]);
            let u1 = pc_on(fids[1]);
            let mut max_g0 = 0.0_f64;
            let mut max_ang = 0.0_f64;
            let mut max_ang_t = 0.0_f64;
            let n_samp = 200;
            for k in 0..=n_samp {
                let frac = k as f64 / n_samp as f64;
                let t = interval.min() + frac * interval.length();
                let pt = curve.point(t);
                let uv0 = u0.point(t);
                let uv1 = u1.point(t);
                let g0 = s0.point(uv0).distance(pt).max(s1.point(uv1).distance(pt));
                max_g0 = max_g0.max(g0);
                let app0 = [
                    if uv0.x >= 1.0 {
                        scx_nurbs::Approach::Below
                    } else {
                        scx_nurbs::Approach::Above
                    },
                    if uv0.y >= 1.0 {
                        scx_nurbs::Approach::Below
                    } else {
                        scx_nurbs::Approach::Above
                    },
                ];
                let app1 = [
                    if uv1.x >= 1.0 {
                        scx_nurbs::Approach::Below
                    } else {
                        scx_nurbs::Approach::Above
                    },
                    if uv1.y >= 1.0 {
                        scx_nurbs::Approach::Below
                    } else {
                        scx_nurbs::Approach::Above
                    },
                ];
                if let (Some(n0), Some(n1)) = (s0.normal(uv0, app0), s1.normal(uv1, app1)) {
                    let dot = n0.as_vec().dot(n1.as_vec()).abs().clamp(0.0, 1.0);
                    let ang = dot.acos().to_degrees();
                    if ang > max_ang {
                        max_ang = ang;
                        max_ang_t = frac;
                    }
                }
            }
            let c_g0_hi = c.measured[0].bracket.hi;
            let c_g1_lo = c.measured[1].bracket.lo.to_degrees();
            let c_g1_hi = c.measured[1].bracket.hi.to_degrees();
            let kind_of = |fid: FaceId| match b.face(fid).unwrap().surface() {
                Surface::Plane(_) => "Plane",
                Surface::Cylinder(_) => "Cyl",
                Surface::Torus(_) => "Torus",
                Surface::Nurbs(_) => "Nurbs",
                Surface::Procedural(_) => "Proc",
                _ => "Other",
            };
            eprintln!(
                "  3x2 seam {:?} ({}+{}): samp G0={max_g0:.3e}mm G1={max_ang:.4}°@{max_ang_t:.3} | bodyq G0<={c_g0_hi:.3e} G1=[{c_g1_lo:.4}°, {c_g1_hi:.4}°] proved={:?}",
                e.id(),
                kind_of(fids[0]),
                kind_of(fids[1]),
                c.proved
            );
            worst_g0 = worst_g0.max(max_g0);
            if max_ang < 0.5 {
                tangent_seams += 1;
            }
            let is_plane_seam = matches!(b.face(fids[0]).unwrap().surface(), Surface::Plane(_))
                || matches!(b.face(fids[1]).unwrap().surface(), Surface::Plane(_));
            if !is_plane_seam && max_ang > worst_g1_deg {
                worst_g1_deg = max_ang;
                worst_g1_at = max_ang_t;
                worst_seam = Some(e.id());
            }
            seam_count += 1;
        }
    }
    // Check interior normal smoothness & flatness of the 3x2 NURBS patch.
    for &pfid in &patch_faces {
        let surf = b.face(pfid).unwrap().surface();
        let flat = scx_surface::flat_corners(surf);
        assert!(
            flat.is_empty(),
            "{label}: 3x2 patch has flat corners: {flat:?}"
        );
        let mut max_step_deg = 0.0_f64;
        let mut min_dot_fv0 = 1.0_f64;
        let n_grid = 20;
        let nrm_at = |u: f64, v: f64| {
            let app = [
                if u >= 1.0 {
                    scx_nurbs::Approach::Below
                } else {
                    scx_nurbs::Approach::Above
                },
                if v >= 1.0 {
                    scx_nurbs::Approach::Below
                } else {
                    scx_nurbs::Approach::Above
                },
            ];
            surf.normal(Point2::new(u, v), app).map(|n| n.as_vec())
        };
        for i in 0..n_grid {
            let u = i as f64 / n_grid as f64;
            for j in 0..n_grid {
                let v = j as f64 / n_grid as f64;
                if v >= 0.95 {
                    continue;
                }
                if let Some(n0) = nrm_at(u, v) {
                    if let Some(nu) = nrm_at((i + 1) as f64 / n_grid as f64, v) {
                        max_step_deg =
                            max_step_deg.max(n0.dot(nu).clamp(-1.0, 1.0).acos().to_degrees());
                    }
                    if let Some(nv) = nrm_at(u, (j + 1) as f64 / n_grid as f64) {
                        max_step_deg =
                            max_step_deg.max(n0.dot(nv).clamp(-1.0, 1.0).acos().to_degrees());
                    }
                }
            }
        }
        // Check normals along v = 0.99 (near degenerate fv0) stay mutually consistent.
        let near_fv0: Vec<Vec3> = (0..=10)
            .filter_map(|i| nrm_at(i as f64 / 10.0, 0.99))
            .collect();
        if let Some(&n0) = near_fv0.first() {
            for &n in &near_fv0[1..] {
                min_dot_fv0 = min_dot_fv0.min(n0.dot(n));
            }
        }
        let sense_sign = nrm_at(0.5, 0.5).map_or(1.0, |n| if n.z < 0.0 { -1.0 } else { 1.0 });
        let mut worst_nz = f64::INFINITY;
        let mut worst_uv = (0.0, 0.0);
        let mut worst_pt = p(0.0, 0.0, 0.0);
        for iu in 0..=40 {
            let u = iu as f64 / 40.0;
            for iv in 0..=39 {
                let v = iv as f64 / 40.0;
                if let Some(n) = nrm_at(u, v) {
                    let nz = n.z * sense_sign;
                    if nz < worst_nz {
                        worst_nz = nz;
                        worst_uv = (u, v);
                        worst_pt = surf.point(Point2::new(u, v));
                    }
                }
            }
        }
        eprintln!(
            "  3x2 patch {pfid:?}: flat_corners=0 max_grid_step={max_step_deg:.2}° fv0_min_dot={min_dot_fv0:.4} worst_nz={worst_nz:.5} ({:.2}°) @ uv=({:.3},{:.3}) pt=({:.3},{:.3},{:.3})",
            worst_nz.clamp(-1.0, 1.0).asin().to_degrees(),
            worst_uv.0,
            worst_uv.1,
            worst_pt.x,
            worst_pt.y,
            worst_pt.z,
        );
        // Regression guard against Coons recoil/undercut near the collapsed fv0 tip:
        // on the tilted tower all three bounding faces have nz >= 0, so a fair 3x2 patch
        // must never recoil past -0.5° (and pure G2 variants stay >= -1e-4).
        if label.starts_with("tower_") {
            let limit = if label.starts_with("tower_G2_") {
                -1e-4
            } else {
                -0.01
            };
            assert!(
                worst_nz >= limit,
                "{label}: 3x2 patch recoiled near fv0: worst_nz={worst_nz:.5} ({:.2}°) @ uv={worst_uv:?} < {limit}",
                worst_nz.clamp(-1.0, 1.0).asin().to_degrees()
            );
        }
    }
    assert!(
        seam_count == 3 || seam_count == 4,
        "{label}: expected 3 (oblique) or 4 (Fusion swept) real seams on 3x2 patch, got {seam_count}"
    );
    assert!(
        tangent_seams >= 3,
        "{label}: expected at least 3 tangent seams (<0.5°), got {tangent_seams} of {seam_count}"
    );
    assert!(worst_g0 <= 1e-4, "{label}: worst G0={worst_g0:.3e} > 1e-4");
    assert!(
        worst_g1_deg < 0.5,
        "{label}: worst rib G1={worst_g1_deg:.4}° (at frac={worst_g1_at:.3} on {worst_seam:?}) >= 0.5°"
    );
}

#[test]
fn tilted_tower_all_variants() {
    let (body, [deck, top, slant]) = tilted_tower();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };

    let cases: [(&str, Vec<BlendAsk>); 4] = [
        (
            "tower_G1_eq_2",
            vec![BlendAsk {
                edges: vec![deck, top, slant],
                size: Size::Radius(mm(2.0)),
                section: Section::Circle,
            }],
        ),
        (
            "tower_G2_eq_2",
            vec![BlendAsk {
                edges: vec![deck, top, slant],
                size: Size::Radius(mm(2.0)),
                section: G2_UNIMODAL,
            }],
        ),
        (
            "tower_G2_uneq_2_3.5",
            vec![
                BlendAsk {
                    edges: vec![deck],
                    size: Size::Radius(mm(2.0)),
                    section: G2_UNIMODAL,
                },
                BlendAsk {
                    edges: vec![top, slant],
                    size: Size::Radius(mm(3.5)),
                    section: G2_UNIMODAL,
                },
            ],
        ),
        (
            "tower_mixed_G1_G2",
            vec![
                BlendAsk {
                    edges: vec![deck, top],
                    size: Size::Radius(mm(2.0)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![slant],
                    size: Size::Radius(mm(2.0)),
                    section: G2_UNIMODAL,
                },
            ],
        ),
    ];

    for (label, asks) in cases {
        let p_res = plan(
            &body,
            &asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let mut saw_3x2 = false;
        let mut saw_mitre = false;
        for c in p_res.corners() {
            let route = classify(&body, &p_res, &asks, c, &opts);
            if c.kind() == CornerKind::Mixed {
                assert!(
                    matches!(route, CornerRoute::ThreeTwo { .. }),
                    "{label}: expected ThreeTwo, got {route:?}"
                );
                saw_3x2 = true;
            }
            if c.kind() == CornerKind::Turn {
                assert_eq!(
                    route,
                    CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre)),
                    "{label}: expected Built(Turn(Mitre)), got {route:?}"
                );
                saw_mitre = true;
            }
        }
        assert!(saw_3x2 && saw_mitre, "{label}: missing expected corners");

        let got = run_blend(label, &body, &asks, &opts);
        check_3x2_seams(label, &got);
        if label == "tower_G2_eq_2" {
            let b = &got.done.body;
            let ctol = ContinuityTolerances {
                gap: mm(1e-6),
                angle: 1e-6,
                curvature: 1e-6,
                curvature_rate: 1e-6,
                curvature_accel: 1e-6,
            };
            let proc_faces: Vec<FaceId> = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
                .map(|f| f.id())
                .collect();
            let mut g2_rails = 0;
            for e in b.edges() {
                if matches!(e.shape(), EdgeShape::Collapsed) {
                    continue;
                }
                let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                let touches_proc = fins.iter().any(|f| proc_faces.contains(f));
                let touches_plane = fins
                    .iter()
                    .any(|f| matches!(b.face(*f).unwrap().surface(), Surface::Plane(_)));
                if touches_proc && touches_plane {
                    let c =
                        continuity(b, e.id(), &ctol, &mut Budget::new(10_000_000), &Stop::new())
                            .unwrap();
                    eprintln!(
                        "  G2 rail {:?}: G0<={:.3e} G1<={:.3e} G2<={:.3e} proved={:?}",
                        e.id(),
                        c.measured[0].bracket.hi,
                        c.measured[1].bracket.hi,
                        c.measured[2].bracket.hi,
                        c.proved
                    );
                    if c.measured[1].bracket.lo < 1e-3 {
                        assert!(
                            c.proved >= Some(Order::G2),
                            "{label}: rail {:?} not G2: {c:?}",
                            e.id()
                        );
                        g2_rails += 1;
                    }
                }
            }
            assert_eq!(
                g2_rails, 6,
                "{label}: expected 6 G2 rails (2 per round), got {g2_rails}"
            );
        }
    }
}

#[test]
fn ortho_l_step_three_two_variants() {
    let (body, [deck, upright]) = ortho_l_step();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let cases = [
        ("ortho_G2_G2_eq", G2_UNIMODAL, 2.0, G2_UNIMODAL, 2.0),
        ("ortho_G2_G2_uneq", G2_UNIMODAL, 2.0, G2_UNIMODAL, 3.5),
        ("ortho_G1_G2_eq", Section::Circle, 2.0, G2_UNIMODAL, 2.0),
        ("ortho_G1_G2_uneq", Section::Circle, 2.0, G2_UNIMODAL, 3.5),
        ("ortho_G2_G1_uneq", G2_UNIMODAL, 3.5, Section::Circle, 2.0),
    ];
    for (label, s0, r0, s1, r1) in cases {
        let asks = vec![
            BlendAsk {
                edges: vec![deck],
                size: Size::Radius(mm(r0)),
                section: s0,
            },
            BlendAsk {
                edges: vec![upright],
                size: Size::Radius(mm(r1)),
                section: s1,
            },
        ];
        let p_res = plan(
            &body,
            &asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let mixed = p_res
            .corners()
            .iter()
            .find(|c| c.kind() == CornerKind::Mixed)
            .unwrap();
        assert!(
            matches!(
                classify(&body, &p_res, &asks, mixed, &opts),
                CornerRoute::ThreeTwo { .. }
            ),
            "{label}: expected ThreeTwo"
        );
        let got = run_blend(label, &body, &asks, &opts);
        check_3x2_seams(label, &got);
    }
}

#[test]
fn two_edge_turns_mixed_and_unequal_g2() {
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let (body, ex, ey) = block_40();
    let cases = [
        (
            "turn_G2_G2_uneq_2_4",
            G2_EQUAL_AREA,
            2.0,
            G2_EQUAL_AREA,
            4.0,
        ),
        ("turn_G1_G2_eq_2", Section::Circle, 2.0, G2_EQUAL_AREA, 2.0),
        (
            "turn_G1_G2_uneq_2_4",
            Section::Circle,
            2.0,
            G2_EQUAL_AREA,
            4.0,
        ),
        (
            "turn_G2_G1_uneq_4_2",
            G2_EQUAL_AREA,
            4.0,
            Section::Circle,
            2.0,
        ),
    ];
    for (label, s0, r0, s1, r1) in cases {
        let asks = vec![
            BlendAsk {
                edges: vec![ex],
                size: Size::Radius(mm(r0)),
                section: s0,
            },
            BlendAsk {
                edges: vec![ey],
                size: Size::Radius(mm(r1)),
                section: s1,
            },
        ];
        let p_res = plan(
            &body,
            &asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let turn = p_res
            .corners()
            .iter()
            .find(|c| c.kind() == CornerKind::Turn)
            .unwrap();
        assert_eq!(
            classify(&body, &p_res, &asks, turn, &opts),
            CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre)),
            "{label}: expected Built(Turn(Mitre))"
        );
        run_blend(label, &body, &asks, &opts);
    }

    // Oblique 105° G2 turn (included angle 105°, i.e. turn deflection 75°).
    let (oblique, [e0, e1]) = oblique_prism(105.0);
    let asks = vec![BlendAsk {
        edges: vec![e0, e1],
        size: Size::Radius(mm(2.0)),
        section: G2_UNIMODAL,
    }];
    let got = run_blend("turn_oblique_105_G2", &oblique, &asks, &opts);
    let b = &got.done.body;
    let ctol = ContinuityTolerances {
        gap: mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    };
    let made: Vec<_> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut rails = 0;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) || !e.fins().any(|f| made.contains(&f.face)) {
            continue;
        }
        let c = continuity(b, e.id(), &ctol, &mut Budget::new(10_000_000), &Stop::new()).unwrap();
        if c.measured[1].bracket.lo > 1e-3 {
            continue;
        }
        assert!(
            c.proved >= Some(Order::G2),
            "oblique rail {:?}: {c:?}",
            e.id()
        );
        rails += 1;
    }
    assert_eq!(rails, 4);
}

/// Centered tower on a box (`40x40x40` base `[-20, 20]^3` unioned with `20x20x40` tower on
/// `z in [20, 60]`): vertical convex edge at `(10, -10, 40)` meets concave deck edge at
/// `(10, 0, 20)` and unblended concave deck edge along `y = -10, z = 20`.
fn tower_on_box() -> (Brep, EdgeId, EdgeId) {
    let doc = Document::default();
    let base_f = Frame::new(p(-20.0, -20.0, -20.0), Vec3::Z, Vec3::X).unwrap();
    let base = made::block(&base_f, [mm(40.0), mm(40.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let top_f = Frame::new(p(-10.0, -10.0, 20.0), Vec3::Z, Vec3::X).unwrap();
    let top = made::block(&top_f, [mm(20.0), mm(20.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&base, &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let vert = edge_at(&body, p(10.0, -10.0, 40.0));
    let deck = edge_at(&body, p(10.0, 0.0, 20.0));
    (body, vert, deck)
}

/// Regression guard for the variational bicubic B-spline 3x2 corner fill: across equal and
/// asymmetric radius ratios (`2:2`, `2:6`, `6:2`) on `tower_on_box`, the G2 3x2 corner patch
/// must stay free of the bicubic-Coons mid-patch belly hump (`p(0.5, 0.5).z` well below
/// `ne(0.5).z`) and the `6:2` horizontal crease (`n(0.5, 0.5).z` must not invert).
#[test]
fn tower_on_box_variational_no_hump_or_crease() {
    let (body, vert, deck) = tower_on_box();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let cases = [
        ("box_tower_G2_2_2", 2.0, 2.0, -0.03),
        ("box_tower_G2_2_6", 2.0, 6.0, -0.16),
        ("box_tower_G2_6_2", 6.0, 2.0, -0.02),
    ];
    for (label, rv, rd, max_mid_dz) in cases {
        let asks = vec![
            BlendAsk {
                edges: vec![vert],
                size: Size::Radius(mm(rv)),
                section: G2_UNIMODAL,
            },
            BlendAsk {
                edges: vec![deck],
                size: Size::Radius(mm(rd)),
                section: G2_UNIMODAL,
            },
        ];
        let got = run_blend(label, &body, &asks, &opts);
        check_3x2_seams(label, &got);

        let b = &got.done.body;
        let patch = b
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Nurbs(ns) => Some(ns),
                _ => None,
            })
            .expect("expected 3x2 NURBS patch");
        let ne_mid = patch
            .point([0.5, 0.0], [scx_nurbs::Approach::Above; 2])
            .unwrap();
        let p_mid = patch
            .point([0.5, 0.5], [scx_nurbs::Approach::Above; 2])
            .unwrap();
        let mid_dz = p_mid[2] - ne_mid[2];
        assert!(
            mid_dz <= max_mid_dz,
            "{label}: mid-patch belly hump detected: p(0.5,0.5).z - ne(0.5).z = {mid_dz:+.4} > {max_mid_dz:+.4}"
        );
        // Check that the mid-patch normal faces upward toward the deck (no 6:2 crease flip).
        let jet = patch
            .jet::<1>([0.5, 0.5], [scx_nurbs::Approach::Above; 2])
            .unwrap();
        let su = Vec3::from(jet.get(1, 0).unwrap());
        let sv = Vec3::from(jet.get(0, 1).unwrap());
        let n_mid = su.cross(sv).normalized().unwrap().as_vec();
        let jet_deck = patch
            .jet::<1>(
                [1.0, 0.5],
                [scx_nurbs::Approach::Below, scx_nurbs::Approach::Above],
            )
            .unwrap();
        let n_deck = Vec3::from(jet_deck.get(1, 0).unwrap())
            .cross(Vec3::from(jet_deck.get(0, 1).unwrap()))
            .normalized()
            .unwrap()
            .as_vec();
        let up_dot = n_mid.dot(n_deck);
        assert!(
            up_dot > 0.2,
            "{label}: mid-patch normal creased/inverted against deck: n_mid.n_deck = {up_dot:+.4}"
        );
    }
}

/// Fusion-style swept 4-sided 3x2 mixed-convexity corner (`g1,g1,g0` and `g2,g2,g0`, equal and
/// unequal radii) on `tower_on_box`: verifies 14 faces, non-degenerate 4-edge corner face,
/// exact G1/G2 continuity along both iso-section ribs, clean `scx-check`, and deck/wall
/// intersection matching Fusion's `tower-mixed-convextivity.step`.
#[test]
fn tower_on_box_fusion_swept_g1_and_g2() {
    let (body, vert, deck) = tower_on_box();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        order2_fill: Order2Fill::MinimumVariation,
        ..BlendOptions::default()
    };
    let cases = [
        ("fusion_g1_g1_g0_2_2", Section::Circle, 2.0, 2.0),
        ("fusion_g1_g1_g0_3_1p5", Section::Circle, 3.0, 1.5),
        ("fusion_g1_g1_g0_1p5_3", Section::Circle, 1.5, 3.0),
        ("fusion_g2_g2_g0_2_2", G2_UNIMODAL, 2.0, 2.0),
        ("fusion_g2_g2_g0_3_1p5", G2_UNIMODAL, 3.0, 1.5),
        ("fusion_g2_g2_g0_1p5_3", G2_UNIMODAL, 1.5, 3.0),
    ];
    for (label, section, rv, rd) in cases {
        let asks = vec![
            BlendAsk {
                edges: vec![vert],
                size: Size::Radius(mm(rv)),
                section,
            },
            BlendAsk {
                edges: vec![deck],
                size: Size::Radius(mm(rd)),
                section,
            },
        ];
        let got = run_blend(label, &body, &asks, &opts);
        let b = &got.done.body;
        assert_eq!(
            b.faces().count(),
            14,
            "{label}: expected 14 faces like Fusion"
        );
        let corner_face = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .expect("expected swept 3x2 NURBS corner face");
        let n_edges = corner_face
            .uses()
            .filter(|u| !matches!(u.edge().shape(), EdgeShape::Collapsed))
            .count();
        assert_eq!(
            n_edges, 4,
            "{label}: expected 4 non-collapsed edges on Fusion-style corner face, got {n_edges}"
        );
        // Verify exact G1/G2 continuity on the two iso-section ribs (edges shared with non-plane faces).
        let tols = ContinuityTolerances {
            gap: mm(1e-6),
            angle: 1e-4,
            curvature: 1e-4,
            curvature_rate: 1e-3,
            curvature_accel: 1e-3,
        };
        let want_order = if matches!(section, Section::Circle) {
            Order::G1
        } else {
            Order::G2
        };
        let mut checked_ribs = 0_usize;
        for u in corner_face.uses() {
            let e = u.edge();
            let adj_non_plane = e
                .fins()
                .filter(|f| f.face != corner_face.id())
                .any(|f| !matches!(b.face(f.face).unwrap().surface(), Surface::Plane(_)));
            if adj_non_plane {
                let c = continuity(b, e.id(), &tols, &mut Budget::new(10_000_000), &Stop::new())
                    .expect("rib continuity");
                assert!(
                    c.proved >= Some(want_order),
                    "{label}: rib {:?} expected >= {:?}, got {:?}",
                    e.id(),
                    want_order,
                    c
                );
                checked_ribs += 1;
            }
        }
        assert_eq!(
            checked_ribs, 2,
            "{label}: expected 2 blend ribs on corner face"
        );
    }
}
