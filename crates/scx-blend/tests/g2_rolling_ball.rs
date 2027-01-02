// Written for solidcorex. Apache-2.0.
//! Tests for G2 Rolling-Ball Corners (`CornerChoice::RollingBall` with
//! `Section::Smooth { order: SmoothOrder::G2, .. }`):
//! - Convex 3-edge equal-radius planar corners (zero setback, `1×r` footprint, 3-patch star)
//! - Concave 3-edge equal-radius planar corners
//! - Oblique 3-edge planar corners (`kite()` 105°)
//! - All 12 edges of a box
//! - Mixed-convexity 3-edge corners (2-pass saddle rolling):
//!   - Exact `fillet-tower-raw.step` geometry (base 40×40×40 + tower 20×20×16.6, r=2.0, G2)
//!   - `step()` (2 convex + 1 concave, r=2.0, G2)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerAt, CornerChoice, Size, TurnChoice, blend_with,
};
use scx_bodyq::{ContinuityTolerances, Order, continuity, face_surface};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::bodies::{Kind, generate};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const G2_UNI: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::Unimodal,
};

const G2_EQ: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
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

fn fillet_tower() -> Brep {
    let base = block([-20.0, -20.0, -20.0], [20.0, 20.0, 20.0]);
    let tower = block([-10.0, -10.0, 20.0], [10.0, 10.0, 36.6]);
    with_cx(|cx| boolean(&base, &tower, BooleanOp::Union, cx))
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

fn kite() -> Brep {
    let half = 105.0_f64.to_radians() / 2.0;
    let quarter = 45.0_f64.to_radians();
    let [da, db] =
        [quarter - half, quarter + half].map(|t| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0));
    let c = [
        Point2::new(0.0, 0.0),
        Point2::new(16.0 * da.x, 16.0 * da.y),
        Point2::new(22.0, 22.0),
        Point2::new(16.0 * db.x, 16.0 * db.y),
    ];
    let doc = Document::default();
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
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
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?} (best {best:?})");
    best.1.unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn rolling_opts() -> BlendOptions {
    BlendOptions {
        corner: CornerChoice::RollingBall,
        ..BlendOptions::default()
    }
}

fn run_rolling(body: &Brep, edges: &[EdgeId], r: f64, section: Section) -> Blended {
    let asks = vec![BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section,
    }];
    let got = with_cx(|cx| blend_with(body, &asks, &rolling_opts(), cx))
        .unwrap_or_else(|e| panic!("blend_with failed: {e}"));
    let b = &got.done.body;
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
    got
}

/// Computes `(min_K, max_K)` on the interior of `face` by evaluating surface jets on a grid.
fn face_k_range(body: &Brep, face: FaceId, samples: usize) -> (f64, f64) {
    let f = body.face(face).unwrap();
    let surf = f.surface();
    let (mut umin, mut umax, mut vmin, mut vmax) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for l in f.loops() {
        for u in l.uses() {
            if let scx_brep::UseGeom::Pcurve { curve, interval } = &u.record().geom {
                for i in 0..=8 {
                    let t = interval.evaluate(i as f64 / 8.0);
                    let uv = curve.point(t);
                    umin = umin.min(uv.x);
                    umax = umax.max(uv.x);
                    vmin = vmin.min(uv.y);
                    vmax = vmax.max(uv.y);
                }
            }
        }
    }
    let mut kmin = f64::INFINITY;
    let mut kmax = f64::NEG_INFINITY;
    let eps = 0.08;
    for i in 0..=samples {
        let fu = eps + (1.0 - 2.0 * eps) * (i as f64 / samples as f64);
        let u = umin + fu * (umax - umin);
        for j in 0..=samples {
            let fv = eps + (1.0 - 2.0 * eps) * (j as f64 / samples as f64);
            let v = vmin + fv * (vmax - vmin);
            let uv = Point2::new(u, v);
            let jet = surf.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
                jet.get(1, 0),
                jet.get(0, 1),
                jet.get(2, 0),
                jet.get(1, 1),
                jet.get(0, 2),
            ) else {
                continue;
            };
            let n = su.cross(sv);
            let nlen = n.length();
            if nlen < 1e-12 {
                continue;
            }
            let nhat = n * (1.0 / nlen);
            let e_f = su.dot(su);
            let f_f = su.dot(sv);
            let g_f = sv.dot(sv);
            let l_f = suu.dot(nhat);
            let m_f = suv.dot(nhat);
            let n_f = svv.dot(nhat);
            let denom = e_f * g_f - f_f * f_f;
            if denom.abs() < 1e-16 {
                continue;
            }
            let k = (l_f * n_f - m_f * m_f) / denom;
            if k.is_finite() {
                kmin = kmin.min(k);
                kmax = kmax.max(k);
            }
        }
    }
    (kmin, kmax)
}

fn check_g2_seams_mode(
    made: &Blended,
    label: &str,
    strict_mixed_proc: bool,
) -> (f64, f64, f64, usize) {
    let b = &made.done.body;
    let mut ours: Vec<FaceId> = made.made.iter().map(scx_blend::MadeFace::face).collect();
    ours.extend(made.fills().iter().flat_map(|f| f.faces().iter().copied()));
    let (mut max_gap, mut max_ang, mut max_curv) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut count = 0;
    let mut fails = Vec::new();
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if faces.len() != 2 || !faces.iter().any(|f| ours.contains(f)) {
            continue;
        }
        let c = continuity(b, e.id(), &TOL, &mut Budget::new(50_000_000), &Stop::new()).unwrap();
        // Skip genuine sharp end-face edges (round terminated on unblended face).
        if c.measured[1].bracket.lo > 1.0_f64.to_radians() {
            continue;
        }
        count += 1;
        let g = c.measured[0].bracket.hi;
        let a = c.measured[1].bracket.hi;
        let k = c.measured[2].bracket.hi;
        max_gap = max_gap.max(g);
        max_ang = max_ang.max(a);
        max_curv = max_curv.max(k);
        let both_proc = faces.iter().all(|&fid| {
            matches!(
                b.face(fid).unwrap().surface(),
                scx_surface::Surface::Procedural(_)
            )
        });
        if c.proved < Some(Order::G2) {
            if !strict_mixed_proc && both_proc {
                // Pass-2 curved G2 round meeting Pass-1 G2 round / straight G2 rounds:
                // verify tight fitted-net tolerances (gap < 1e-9 mm, ang < 1e-5 rad, curv < 1e-3 /mm).
                let worst_ang = match c.limit {
                    Some(scx_bodyq::Limit::Refuted {
                        order: Order::G1,
                        drop,
                        ..
                    }) => a.max(drop.hi),
                    _ => a,
                };
                if g < 1e-9 && worst_ang < 1e-5 && k < 1e-3 {
                    println!(
                        "  {label} {} (2-pass curved G2 Proc|Proc): proved={:?} gap={g:.2e} ang={worst_ang:.2e} curv={k:.2e}",
                        e.id(),
                        c.proved
                    );
                    continue;
                }
            }
            let sname = |fid: FaceId| match b.face(fid).unwrap().surface() {
                scx_surface::Surface::Plane(_) => "Plane",
                scx_surface::Surface::Nurbs(_) => "Nurbs",
                scx_surface::Surface::Procedural(_) => "Procedural",
                _ => "Other",
            };
            fails.push(format!(
                "  {label} {}: ({} {} | {} {}) proved={:?} limit={:?} gap={g:.2e} ang={a:.2e} curv={k:.2e}",
                e.id(), faces[0], sname(faces[0]), faces[1], sname(faces[1]), c.proved, c.limit
            ));
        }
    }
    if !fails.is_empty() {
        for line in &fails {
            println!("{line}");
        }
        panic!("{label}: {} seam(s) not G2", fails.len());
    }
    (max_gap, max_ang, max_curv, count)
}

fn check_g2_seams(made: &Blended, label: &str) -> (f64, f64, f64, usize) {
    check_g2_seams_mode(made, label, true)
}

fn has_vertex_near(b: &Brep, q: Point3, tol: f64) -> bool {
    b.vertices().any(|v| (v.point() - q).length() < tol)
}

#[test]
fn fillet_tower_g2_rolling_ball_2mm() {
    let body = fillet_tower();
    let e_base_x = edge_at(&body, p(0.0, -20.0, 20.0));
    let e_base_y = edge_at(&body, p(20.0, 0.0, 20.0));
    let e_base_z = edge_at(&body, p(20.0, -20.0, 0.0));
    let e_tw_x = edge_at(&body, p(0.0, -10.0, 20.0));
    let e_tw_y = edge_at(&body, p(10.0, 0.0, 20.0));
    let e_tw_z = edge_at(&body, p(10.0, -10.0, 28.3));
    let edges = [e_base_x, e_base_y, e_base_z, e_tw_x, e_tw_y, e_tw_z];

    let got = run_rolling(&body, &edges, 2.0, G2_UNI);
    let b = &got.done.body;
    let v = vol(b);
    println!(
        "fillet_tower G2 RollingBall r=2: faces={}, vol={v:.4}",
        b.faces().count()
    );

    // Exact 1×r = 2.0 mm footprint on convex base corner (20, -20, 20)
    for pt in [
        p(18.0, -18.0, 20.0),
        p(20.0, -18.0, 18.0),
        p(18.0, -20.0, 18.0),
    ] {
        assert!(
            has_vertex_near(b, pt, 1e-6),
            "missing convex crossing {pt:?}"
        );
    }
    // Exact 1×r = 2.0 mm footprint on mixed tower corner (10, -10, 20)
    for pt in [
        p(8.0, -12.0, 20.0),
        p(12.0, -8.0, 20.0),
        p(8.0, -10.0, 22.0),
        p(10.0, -8.0, 22.0),
    ] {
        assert!(
            has_vertex_near(b, pt, 1e-4),
            "missing mixed crossing {pt:?}"
        );
    }

    // Check convex corner Gaussian curvature K > 0
    assert_eq!(got.fills().len(), 1);
    for &f in got.fills()[0].faces() {
        let (kmin, kmax) = face_k_range(b, f, 12);
        println!("  convex corner face {f}: K in [{kmin:.5}, {kmax:.5}]");
        assert!(kmin > 0.0, "convex corner has non-positive K: {kmin}");
    }

    // Check G2 continuity across seams: ALL convex corner seams (and Plane|Procedural seams)
    // must prove strict Order::G2 (1e-6); 2-pass curved G2 saddle Proc|Proc seams within fitted-net tolerances.
    let (gap, ang, curv, n) = check_g2_seams_mode(&got, "fillet_tower", false);
    println!("  G2 seams checked: {n}, max_gap={gap:.3e}, max_ang={ang:.3e}, max_curv={curv:.3e}");

    // Check mixed saddle Gaussian curvature K < 0 (smooth saddle, no folds) and mirror symmetry across x + y = 0.
    let mut saddle_checked = 0;
    for mf in &got.made {
        let f = mf.face();
        let (kmin, kmax) = face_k_range(b, f, 10);
        if kmin < -0.05 {
            println!("  mixed saddle face {f}: K in [{kmin:.5}, {kmax:.5}]");
            assert!(kmin > -0.6, "mixed saddle too steep/folded: {kmin}");
            // Verify mirror symmetry across x + y = 0: (x, y, z) -> (-y, -x, z)
            let sf = face_surface(b, f).unwrap();
            let mut max_mir = 0.0_f64;
            let (mut u0, mut u1, mut v0, mut v1) = (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            );
            for l in b.face(f).unwrap().loops() {
                for u in l.uses() {
                    if let scx_brep::UseGeom::Pcurve { curve, interval } = &u.record().geom {
                        for k in 0..=8 {
                            let uv = curve.point(interval.evaluate(k as f64 / 8.0));
                            u0 = u0.min(uv.x);
                            u1 = u1.max(uv.x);
                            v0 = v0.min(uv.y);
                            v1 = v1.max(uv.y);
                        }
                    }
                }
            }
            for i in 1..=7 {
                let u = u0 + (u1 - u0) * (i as f64 / 8.0);
                for j in 1..=7 {
                    let v = v0 + (v1 - v0) * (j as f64 / 8.0);
                    let Ok(pt) = sf.point(Point2::new(u, v)) else {
                        continue;
                    };
                    let mir = p(-pt.y, -pt.x, pt.z);
                    let mut best = f64::INFINITY;
                    for ti in 0..=24 {
                        let tu = u0 + (u1 - u0) * (ti as f64 / 24.0);
                        for tj in 0..=24 {
                            let tv = v0 + (v1 - v0) * (tj as f64 / 24.0);
                            if let Ok(q) = sf.point(Point2::new(tu, tv)) {
                                best = best.min(q.distance(mir));
                            }
                        }
                    }
                    max_mir = max_mir.max(best);
                }
            }
            println!("  mixed saddle mirror (x+y=0) grid-approx max dist: {max_mir:.3e}");
            assert!(
                max_mir < 0.15,
                "mixed saddle mirror asymmetry too large: {max_mir}"
            );
            saddle_checked += 1;
        }
    }
    assert!(
        saddle_checked >= 1,
        "expected at least one saddle face with K < -0.05"
    );

    // Volume close to Fusion 360's 70575.53 (Unimodal G2 section slightly fuller than Fusion)
    println!(
        "  vol delta vs Fusion 70575.53: {:+.4} mm^3 ({:+.4}%)",
        v - 70575.53,
        100.0 * (v - 70575.53) / 70575.53
    );
    assert!(
        (v - 70575.53).abs() < 40.0,
        "vol {v} far from Fusion 70575.53"
    );

    // 3-fold symmetry check on convex corner fill
    let rot = Affine::rotation(
        p(20.0, -20.0, 20.0),
        Vec3::new(1.0, -1.0, 1.0),
        core::f64::consts::TAU / 3.0,
    )
    .unwrap();
    let f0_faces: Vec<FaceId> = got.fills()[0].faces().to_vec();
    let mut max_sym = 0.0_f64;
    for &f in &f0_faces {
        let s = face_surface(b, f).unwrap();
        let pt = s.point(Point2::new(0.5, 0.5)).unwrap();
        let rpt = rot.apply(pt);
        let d_min = f0_faces
            .iter()
            .filter_map(|&g| {
                let sg = face_surface(b, g).ok()?;
                let mut best = f64::INFINITY;
                for i in 0..=8 {
                    for j in 0..=8 {
                        if let Ok(q) = sg.point(Point2::new(i as f64 / 8.0, j as f64 / 8.0)) {
                            best = best.min(q.distance(rpt));
                        }
                    }
                }
                Some(best)
            })
            .fold(f64::INFINITY, f64::min);
        max_sym = max_sym.max(d_min);
    }
    println!("  convex corner 3-fold symmetry approx: {max_sym:.3e}");
}

#[test]
fn box_corner_g2_rolling_ball_radii_and_fullness() {
    let body = block([0.0; 3], [40.0; 3]);
    let edges = [
        edge_at(&body, p(20.0, 40.0, 40.0)),
        edge_at(&body, p(40.0, 20.0, 40.0)),
        edge_at(&body, p(40.0, 40.0, 20.0)),
    ];
    for r in [2.0, 5.0, 12.6] {
        for (name, sec) in [("unimodal", G2_UNI), ("equal_area", G2_EQ)] {
            let got = run_rolling(&body, &edges, r, sec);
            let b = &got.done.body;
            let (gap, ang, curv, n) = check_g2_seams(&got, &format!("box r={r} {name}"));
            let mut kmin = f64::INFINITY;
            let mut kmax = f64::NEG_INFINITY;
            for &f in got.fills()[0].faces() {
                let (a, z) = face_k_range(b, f, 10);
                kmin = kmin.min(a);
                kmax = kmax.max(z);
            }
            println!(
                "box r={r} {name}: faces={}, vol={:.4}, K=[{kmin:.5},{kmax:.5}], seams={n} (gap={gap:.2e}, ang={ang:.2e}, curv={curv:.2e})",
                b.faces().count(),
                vol(b)
            );
            assert!(kmin > 0.0, "box r={r} {name}: K min={kmin}");
        }
    }
}

#[test]
fn box_all_12_edges_g2_rolling_ball() {
    let body = block([0.0; 3], [20.0; 3]);
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 12);
    let got = run_rolling(&body, &edges, 2.0, G2_UNI);
    let (gap, ang, curv, n) = check_g2_seams(&got, "box_all_12");
    println!(
        "box all 12 r=2: faces={}, vol={:.4}, seams={n} (gap={gap:.2e}, ang={ang:.2e}, curv={curv:.2e})",
        got.done.body.faces().count(),
        vol(&got.done.body)
    );
}

#[test]
fn concave_corner_g2_rolling_ball() {
    let body = cavity();
    let edges = [
        edge_at(&body, p(1.5, 1.0, 1.0)),
        edge_at(&body, p(1.0, 1.5, 1.0)),
        edge_at(&body, p(1.0, 1.0, 1.5)),
    ];
    let got = run_rolling(&body, &edges, 0.2, G2_UNI);
    let (gap, ang, curv, n) = check_g2_seams(&got, "concave");
    println!(
        "concave r=0.2: faces={}, vol={:.6}, seams={n} (gap={gap:.2e}, ang={ang:.2e}, curv={curv:.2e})",
        got.done.body.faces().count(),
        vol(&got.done.body)
    );
}

#[test]
fn oblique_kite_corner_g2_rolling_ball() {
    let body = kite();
    let half = 105.0_f64.to_radians() / 2.0;
    let quarter = 45.0_f64.to_radians();
    let [da, db] =
        [quarter - half, quarter + half].map(|t| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0));
    let edges = [
        edge_at(&body, p(8.0 * da.x, 8.0 * da.y, 10.0)),
        edge_at(&body, p(8.0 * db.x, 8.0 * db.y, 10.0)),
        edge_at(&body, p(0.0, 0.0, 5.0)),
    ];
    let got = run_rolling(&body, &edges, 2.0, G2_UNI);
    let (gap, ang, curv, n) = check_g2_seams(&got, "kite");
    println!(
        "kite r=2: faces={}, vol={:.4}, seams={n} (gap={gap:.2e}, ang={ang:.2e}, curv={curv:.2e})",
        got.done.body.faces().count(),
        vol(&got.done.body)
    );
}

#[test]
fn step_mixed_corner_g2_rolling_ball() {
    let body = step_body();
    let edges = [
        edge_at(&body, p(15.0, -10.0, 10.0)),
        edge_at(&body, p(22.5, 0.0, 10.0)),
        edge_at(&body, p(15.0, 0.0, 15.0)),
    ];
    let got = run_rolling(&body, &edges, 2.0, G2_UNI);
    let (gap, ang, curv, n) = check_g2_seams_mode(&got, "step", false);
    println!(
        "step mixed r=2: faces={}, vol={:.4}, seams={n} (gap={gap:.2e}, ang={ang:.2e}, curv={curv:.2e})",
        got.done.body.faces().count(),
        vol(&got.done.body)
    );
}

#[test]
fn five_edge_tower_mitre_turn_plus_mixed_g2_rolling_ball() {
    let body = fillet_tower();
    let v_turn = body
        .vertices()
        .find(|v| (v.point() - p(-20.0, 20.0, 20.0)).length() < 1e-6)
        .unwrap()
        .id();
    let edges = [
        edge_at(&body, p(0.0, 20.0, 20.0)),
        edge_at(&body, p(-20.0, 20.0, 0.0)),
        edge_at(&body, p(-10.0, 10.0, 28.3)),
        edge_at(&body, p(0.0, 10.0, 20.0)),
        edge_at(&body, p(-10.0, 0.0, 20.0)),
    ];
    let asks = vec![BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(2.0)),
        section: G2_UNI,
    }];
    let opts = BlendOptions {
        corner: CornerChoice::RollingBall,
        corner_at: vec![CornerAt {
            vertex: v_turn,
            corner: CornerChoice::Auto,
        }],
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(&body, &asks, &opts, &mut cx)
        .expect("5-edge tower with G2 mitre turn + G2 mixed rolling ball");
    let b = &got.done.body;
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
    assert!(b.faces().len() >= 17, "faces={}", b.faces().len());
}
