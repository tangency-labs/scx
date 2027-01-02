// Written for solidcorex. Apache-2.0.
//! G2 setback corner fills on the Fusion 360 reference tower geometry (`fillet-tower-raw.step`):
//! a 40×40×40 base `[-20, 20]^3` with a 20×20×16.6 tower `[-10, 10]^2 × [20, 36.6]` (11 faces,
//! 24 edges).
//!
//! Two 3-edge corners are blended at `r = 2.0 mm` with `Fullness::Unimodal` at setbacks
//! `3.0 mm (1.5×r)` and `4.0 mm (2.0×r)`, under both `Order2Fill::MinimumVariation` and
//! `Order2Fill::Planar`:
//! - Convex corner `(20, -20, 20)`: edges along `-X`, `+Y`, `-Z`.
//! - Mixed-convexity tower corner `(10, -10, 20)`: 2 horizontal concave edges on `z = 20` and
//!   1 vertical convex edge along `(10, -10, z)`.
//!
//! A 40×40×40 box corner is also checked with `Fullness::Unimodal` +
//! `Order2Fill::MinimumVariation` at `r = 2.0 (sb = 3.0, 4.0)`, `r = 5.0 (sb = 7.5, 10.0)`, and
//! `r = 12.6 (sb = 18.9, 25.2)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, Order2Fill, SetBack, Size, blend_with};
use scx_bodyq::{ContinuityTolerances, Order, continuity, face_surface, trimmed_face};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

const G2_UNIMODAL: Section = Section::Smooth {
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

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The 40×40×40 base `[-20, 20]^3` unioned with the 20×20×16.6 tower `[-10, 10]^2 × [20, 36.6]`
/// (11 faces, 24 edges), matching `fillet-tower-raw.step`.
fn tower() -> Brep {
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
    let tower_frame = Frame::new(
        p(-10.0, -10.0, 20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let top = made::block(&tower_frame, [mm(20.0), mm(20.0), mm(16.6)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&base, &top, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    assert_eq!(body.faces().len(), 11);
    assert_eq!(body.edges().len(), 24);
    body
}

/// The 40×40×40 box `[0, 40]^3`.
fn box40() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(40.0); 3], &Document::default())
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
    assert!(best.0 < 1e-6, "no edge at {q:?} (best dist {})", best.0);
    best.1.unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-6)
        .unwrap_or_else(|| panic!("no vertex at {q:?}"))
        .id()
}

fn check_solid(b: &Brep) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn owed_by(got: &Blended) -> Vec<Owed> {
    sampled_warnings(&got.done.body)
        .into_iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect()
}

fn all_seams_g2(got: &Blended) -> usize {
    let b = &got.done.body;
    let fill: Vec<FaceId> = got
        .fills()
        .iter()
        .flat_map(|f| f.faces().iter().copied())
        .collect();
    let made: Vec<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut n = 0;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let on_fill = e.fins().any(|f| fill.contains(&f.face));
        if !on_fill && !e.fins().any(|f| made.contains(&f.face)) {
            continue;
        }
        let c = continuity(b, e.id(), &TOL, &mut Budget::new(10_000_000), &Stop::new()).unwrap();
        if !on_fill && c.measured[1].bracket.lo > 1.0 {
            continue;
        }
        assert!(c.proved >= Some(Order::G2), "{}: {c:?}", e.id());
        assert!(
            c.measured[2].bracket.hi <= TOL.curvature,
            "{}: {c:?}",
            e.id()
        );
        n += 1;
    }
    n
}

fn off_symmetry(got: &Blended, fill_faces: &[FaceId], a: &Affine) -> f64 {
    let b = &got.done.body;
    let mut worst = 0.0_f64;
    for &f in fill_faces {
        let t = trimmed_face(b, f).unwrap();
        let bx = t.uv_bounds();
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    bx.min().x + (bx.max().x - bx.min().x) * f64::from(i) / 8.0,
                    bx.min().y + (bx.max().y - bx.min().y) * f64::from(j) / 8.0,
                );
                let q = a.apply(t.sample(uv).unwrap().point);
                let d = fill_faces
                    .iter()
                    .map(|&g| {
                        face_surface(b, g)
                            .unwrap()
                            .closest_point(q, None, &mut Budget::unlimited(), &Stop::new())
                            .map_or(f64::INFINITY, |c| c.distance.mm())
                    })
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(d);
            }
        }
    }
    worst
}

fn gaussian_k_range(b: &Brep, faces: &[FaceId]) -> (f64, f64) {
    let mut kmin = f64::INFINITY;
    let mut kmax = f64::NEG_INFINITY;
    for &f in faces {
        let s = b.face(f).unwrap().surface();
        for iu in 0..=20 {
            for iv in 0..=20 {
                let u = 0.005 + 0.99 * f64::from(iu) / 20.0;
                let v = 0.005 + 0.99 * f64::from(iv) / 20.0;
                let jet = s.jet::<2>(Point2::new(u, v), [Approach::Above; 2]);
                let su = jet.get(1, 0).unwrap();
                let sv = jet.get(0, 1).unwrap();
                let suu = jet.get(2, 0).unwrap();
                let suv = jet.get(1, 1).unwrap();
                let svv = jet.get(0, 2).unwrap();
                let n = su.cross(sv);
                let nl = n.length();
                if nl < 1e-12 {
                    continue;
                }
                let nh = n / nl;
                let l = suu.dot(nh);
                let m = suv.dot(nh);
                let nn = svv.dot(nh);
                let e = su.dot(su);
                let ff = su.dot(sv);
                let g = sv.dot(sv);
                let k = (l * nn - m * m) / (e * g - ff * ff);
                kmin = kmin.min(k);
                kmax = kmax.max(k);
            }
        }
    }
    (kmin, kmax)
}

/// Outward normal `n_z` minimum across all mixed tower corner faces, the maximum Gaussian
/// curvature on the vertical convex setback patch, and the symmetry slice
/// `(z, r_diag, n_rad, n_z, K)` along `x = -y`.
fn tower_normal_and_slice(b: &Brep, faces: &[FaceId]) -> (f64, f64, usize, Vec<[f64; 5]>) {
    let out_dir = Vec3::new(1.0, -1.0, 1.0);
    let mut min_nz = f64::INFINITY;
    let mut vert_max_k = f64::NEG_INFINITY;
    let mut neg_count = 0usize;
    let mut slice = Vec::new();
    for &f in faces {
        let s = b.face(f).unwrap().surface();
        // Determine outward orientation of this patch using the center of the patch.
        let jmid = s.jet::<1>(Point2::new(0.5, 0.5), [Approach::Above; 2]);
        let nmid = jmid.get(1, 0).unwrap().cross(jmid.get(0, 1).unwrap());
        let sign = if nmid.dot(out_dir) >= 0.0 { 1.0 } else { -1.0 };
        let pt_00 = s
            .jet::<0>(Point2::new(0.0, 0.0), [Approach::Above; 2])
            .get(0, 0)
            .unwrap();
        let pt_10 = s
            .jet::<0>(Point2::new(1.0, 0.0), [Approach::Above; 2])
            .get(0, 0)
            .unwrap();
        let pt_01 = s
            .jet::<0>(Point2::new(0.0, 1.0), [Approach::Above; 2])
            .get(0, 0)
            .unwrap();
        let pt_u0 = s
            .jet::<0>(Point2::new(0.0, 0.5), [Approach::Above; 2])
            .get(0, 0)
            .unwrap();
        let pt_u1 = s
            .jet::<0>(Point2::new(1.0, 0.5), [Approach::Above; 2])
            .get(0, 0)
            .unwrap();
        let pt_d1 = s
            .jet::<0>(Point2::new(1.0, 1.0), [Approach::Above; 2])
            .get(0, 0)
            .unwrap();
        let is_setback_sym = (pt_u0.x + pt_u0.y).abs() < 1e-4 && (pt_u1.x + pt_u1.y).abs() < 1e-4;
        let is_central_sym = !is_setback_sym && (pt_d1.x + pt_d1.y).abs() < 1e-4;
        let is_star_u_spoke = (pt_00.x + pt_00.y).abs() < 1e-4 && (pt_10.x + pt_10.y).abs() < 1e-4;
        let is_star_v_spoke = (pt_00.x + pt_00.y).abs() < 1e-4 && (pt_01.x + pt_01.y).abs() < 1e-4;
        let is_star_vert_spoke = (is_star_u_spoke && pt_10.z > pt_00.z + 0.5)
            || (is_star_v_spoke && pt_01.z > pt_00.z + 0.5);
        for iu in 0..=40 {
            let u = f64::from(iu) / 40.0;
            for iv in 0..=40 {
                let v = f64::from(iv) / 40.0;
                let jet = s.jet::<2>(Point2::new(u, v), [Approach::Above; 2]);
                let su = jet.get(1, 0).unwrap();
                let sv = jet.get(0, 1).unwrap();
                let n = su.cross(sv) * sign;
                let nl = n.length();
                if nl < 1e-12 {
                    continue;
                }
                let nh = n / nl;
                if nh.z < min_nz {
                    min_nz = nh.z;
                }
                if nh.z < -0.005 {
                    neg_count += 1;
                }
                if is_setback_sym && iu > 0 && iu < 40 && iv > 0 && iv < 40 {
                    let suu = jet.get(2, 0).unwrap();
                    let suv = jet.get(1, 1).unwrap();
                    let svv = jet.get(0, 2).unwrap();
                    let kg = (suu.dot(nh) * svv.dot(nh) - suv.dot(nh) * suv.dot(nh))
                        / (su.dot(su) * sv.dot(sv) - su.dot(sv) * su.dot(sv));
                    vert_max_k = vert_max_k.max(kg);
                }
            }
        }
        // Sample the symmetry slice along x + y == 0 (u varying at v = 0.5 for setback patch,
        // along u == v for central patch, or along v = 0 for radial-star symmetry spokes).
        if is_setback_sym || is_central_sym || is_star_u_spoke {
            let steps = 10;
            for k in 0..=steps {
                let u = f64::from(k) / f64::from(steps);
                let uv = if is_setback_sym {
                    Point2::new(u, 0.5)
                } else if is_star_u_spoke {
                    Point2::new(u, 0.0)
                } else {
                    Point2::new(u, u)
                };
                let jet = s.jet::<2>(uv, [Approach::Above; 2]);
                let pt = jet.get(0, 0).unwrap();
                if (pt.x + pt.y).abs() > 1e-4 {
                    continue;
                }
                let su = jet.get(1, 0).unwrap();
                let sv = jet.get(0, 1).unwrap();
                let suu = jet.get(2, 0).unwrap();
                let suv = jet.get(1, 1).unwrap();
                let svv = jet.get(0, 2).unwrap();
                let n = su.cross(sv) * sign;
                let nl = n.length();
                if nl < 1e-12 {
                    continue;
                }
                let nh = n / nl;
                let r_diag = (pt.x - pt.y) * core::f64::consts::FRAC_1_SQRT_2;
                let n_rad = (nh.x - nh.y) * core::f64::consts::FRAC_1_SQRT_2;
                let l = suu.dot(nh);
                let m = suv.dot(nh);
                let nn = svv.dot(nh);
                let e = su.dot(su);
                let ff = su.dot(sv);
                let g = sv.dot(sv);
                let kg = (l * nn - m * m) / (e * g - ff * ff);
                if is_star_vert_spoke && k > 0 && k < steps {
                    vert_max_k = vert_max_k.max(kg);
                }
                slice.push([pt.z, r_diag, n_rad, nh.z, kg]);
            }
        }
    }
    slice.sort_by(|a, b| b[0].total_cmp(&a[0]));
    (min_nz, vert_max_k, neg_count, slice)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn blend_corner(
    body: &Brep,
    corner: Point3,
    mids: [Point3; 3],
    r: f64,
    setback: f64,
    fill: Order2Fill,
) -> Blended {
    let v = vertex_at(body, corner);
    let edges = mids.map(|q| edge_at(body, q));
    let asks: Vec<BlendAsk> = edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: G2_UNIMODAL,
        })
        .collect();
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&e| SetBack {
                edge: e,
                vertex: Some(v),
                distance: mm(setback),
            })
            .collect(),
        order2_fill: fill,
        ..BlendOptions::default()
    };
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, &opts, &mut cx).unwrap()
}

/// Checks that no point on the convex corner `(20, -20, 20)` fill hooks past its rails at
/// `x = 18.0`, `y = -18.0`, `z = 18.0` on its three adjacent faces.
fn check_convex_no_hooks(b: &Brep, faces: &[FaceId]) {
    let tol = 1e-9;
    for &f in faces {
        let t = trimmed_face(b, f).unwrap();
        let bx = t.uv_bounds();
        for i in 0..=40 {
            let s = f64::from(i) / 40.0;
            for uv in [
                Point2::new(bx.min().x + s * (bx.max().x - bx.min().x), bx.min().y),
                Point2::new(bx.min().x + s * (bx.max().x - bx.min().x), bx.max().y),
                Point2::new(bx.min().x, bx.min().y + s * (bx.max().y - bx.min().y)),
                Point2::new(bx.max().x, bx.min().y + s * (bx.max().y - bx.min().y)),
            ] {
                let pt = t.sample(uv).unwrap().point;
                if (pt.z - 20.0).abs() < 1e-9 {
                    assert!(
                        pt.x <= 18.0 + tol && pt.y >= -18.0 - tol,
                        "deck hook: {pt:?}"
                    );
                } else if (pt.x - 20.0).abs() < 1e-9 {
                    assert!(
                        pt.y >= -18.0 - tol && pt.z <= 18.0 + tol,
                        "x-face hook: {pt:?}"
                    );
                } else if (pt.y + 20.0).abs() < 1e-9 {
                    assert!(
                        pt.x <= 18.0 + tol && pt.z <= 18.0 + tol,
                        "y-face hook: {pt:?}"
                    );
                }
            }
        }
    }
}

/// Checks that the mixed tower corner's `z = 20` deck boundary sweeps cleanly outward around
/// `(10, -10)` (never diving inward into `x < 10 && y > -10`) and returns its midpoint.
fn check_tower_deck_spring(b: &Brep, faces: &[FaceId]) -> Point3 {
    let mut mid_best = (f64::INFINITY, p(0.0, 0.0, 0.0));
    for &f in faces {
        let t = trimmed_face(b, f).unwrap();
        let bx = t.uv_bounds();
        for i in 0..=40 {
            let s = f64::from(i) / 40.0;
            for uv in [
                Point2::new(bx.min().x + s * (bx.max().x - bx.min().x), bx.min().y),
                Point2::new(bx.min().x + s * (bx.max().x - bx.min().x), bx.max().y),
                Point2::new(bx.min().x, bx.min().y + s * (bx.max().y - bx.min().y)),
                Point2::new(bx.max().x, bx.min().y + s * (bx.max().y - bx.min().y)),
            ] {
                let pt = t.sample(uv).unwrap().point;
                if (pt.z - 20.0).abs() < 1e-9 {
                    assert!(
                        pt.x <= 12.0 + 1e-9 && pt.y >= -12.0 - 1e-9,
                        "deck overshoot: {pt:?}"
                    );
                    assert!(
                        !(pt.x < 10.0 - 1e-6 && pt.y > -10.0 + 1e-6),
                        "deck spring dove inward past (10,-10): {pt:?}"
                    );
                    let diag_err = (pt.x + pt.y).abs();
                    if diag_err < mid_best.0 {
                        mid_best = (diag_err, pt);
                    }
                }
            }
        }
    }
    mid_best.1
}

/// Asserts Fusion's `2n`-patch radial star topology: all `2n` faces are 4-sided quads
/// meeting at a single shared `2n`-valent central apex vertex.
fn assert_radial_star_topology(b: &Brep, faces: &[FaceId]) {
    let mut vertex_face_counts = std::collections::BTreeMap::<VertexId, usize>::new();
    for &f in faces {
        let face = b.face(f).unwrap();
        let uses: Vec<_> = face.loops().flat_map(scx_brep::Loop::uses).collect();
        assert_eq!(
            uses.len(),
            4,
            "radial star face {f:?} must be a 4-sided quad"
        );
        let mut verts = std::collections::BTreeSet::new();
        for u in uses {
            let e = b.edge(u.edge().id()).unwrap();
            verts.insert(e.start().id());
            verts.insert(e.end().id());
        }
        for v in verts {
            *vertex_face_counts.entry(v).or_insert(0) += 1;
        }
    }
    let apex_count = vertex_face_counts
        .values()
        .filter(|&&c| c == faces.len())
        .count();
    assert_eq!(
        apex_count,
        1,
        "expected exactly one {}-valent central apex vertex, got counts: {vertex_face_counts:?}",
        faces.len()
    );
}

#[test]
fn tower_convex_and_mixed_corners_mvs_and_planar() {
    let body = tower();
    let convex_corner = p(20.0, -20.0, 20.0);
    let convex_mids = [p(0.0, -20.0, 20.0), p(20.0, 0.0, 20.0), p(20.0, -20.0, 0.0)];
    let convex_turn = Affine::rotation(
        convex_corner,
        Vec3::new(1.0, -1.0, 1.0),
        2.0 * core::f64::consts::PI / 3.0,
    )
    .unwrap();

    let tower_corner = p(10.0, -10.0, 20.0);
    let tower_mids = [
        p(0.0, -10.0, 20.0),
        p(10.0, 0.0, 20.0),
        p(10.0, -10.0, 28.3),
    ];
    let tower_mirror = Affine::reflection(p(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 0.0)).unwrap();

    for fill in [Order2Fill::MinimumVariation, Order2Fill::Planar] {
        for sb in [3.0, 4.0] {
            let gc = blend_corner(&body, convex_corner, convex_mids, 2.0, sb, fill);
            check_solid(&gc.done.body);
            let cfaces = gc.fills()[0].faces();
            let (ckmin, ckmax) = gaussian_k_range(&gc.done.body, cfaces);
            let cowed = owed_by(&gc);
            let cseams = all_seams_g2(&gc);
            let csym = off_symmetry(&gc, cfaces, &convex_turn);
            check_convex_no_hooks(&gc.done.body, cfaces);
            assert_eq!(cseams, 24);
            assert!(csym < 1e-12, "convex sym {csym}");
            if fill == Order2Fill::MinimumVariation {
                assert_eq!(cowed, Vec::<Owed>::new());
                assert!(ckmin >= -1e-4, "convex MVS sb={sb} min_K={ckmin}");
                let max_k_lim = if sb < 3.5 { 0.60 } else { 0.35 };
                assert!(ckmax < max_k_lim, "convex MVS sb={sb} max_K={ckmax}");
                assert_radial_star_topology(&gc.done.body, cfaces);
            }
            println!(
                "CONVEX {fill:?} sb={sb:.1}: K=[{ckmin:+.5},{ckmax:+.5}] owed={} seams={cseams} sym={csym:.2e} vol={:.6}",
                cowed.len(),
                vol(&gc.done.body)
            );

            let gt = blend_corner(&body, tower_corner, tower_mids, 2.0, sb, fill);
            check_solid(&gt.done.body);
            let tfaces = gt.fills()[0].faces();
            let (tkmin, tkmax) = gaussian_k_range(&gt.done.body, tfaces);
            let towed = owed_by(&gt);
            let tseams = all_seams_g2(&gt);
            let tsym = off_symmetry(&gt, tfaces, &tower_mirror);
            let tmid = check_tower_deck_spring(&gt.done.body, tfaces);
            let (min_nz, vert_max_k, neg_nz, slice) = tower_normal_and_slice(&gt.done.body, tfaces);
            assert_eq!(tseams, 24);
            assert!(tsym < 1e-12, "tower sym {tsym}");
            assert!(
                tmid.x > 10.15 && tmid.y < -10.15,
                "tower {fill:?} sb={sb} deck spring midpoint too close to corner: {tmid:?}"
            );
            assert!(
                min_nz >= -0.005,
                "tower {fill:?} sb={sb} undercut min_nz={min_nz} (neg={neg_nz})"
            );
            assert!(
                vert_max_k <= 0.015,
                "tower {fill:?} sb={sb} vertical setback bump max_K={vert_max_k}"
            );
            let tkmax_lim = if sb < 3.5 { 0.07 } else { 0.045 };
            assert!(tkmax <= tkmax_lim, "tower {fill:?} sb={sb} max_K={tkmax}");
            assert!(tkmin >= -0.70, "tower {fill:?} sb={sb} min_K={tkmin}");
            if fill == Order2Fill::MinimumVariation {
                assert_radial_star_topology(&gt.done.body, tfaces);
            }
            println!(
                "TOWER  {fill:?} sb={sb:.1}: K=[{tkmin:+.5},{tkmax:+.5}] vert_max_K={vert_max_k:+.5} min_nz={min_nz:+.5} (neg={neg_nz}) mid=({:.3},{:.3},{:.3}) owed={} seams={tseams} sym={tsym:.2e} vol={:.6}",
                tmid.x,
                tmid.y,
                tmid.z,
                towed.len(),
                vol(&gt.done.body)
            );
            if fill == Order2Fill::MinimumVariation {
                for [z, r_diag, n_rad, n_z, kg] in slice {
                    println!(
                        "  slice sb={sb:.1}: z={z:7.4} r_diag={r_diag:7.4} n_rad={n_rad:+.4} n_z={n_z:+.5} K={kg:+.5}"
                    );
                }
            }
        }
    }
}

#[test]
fn box40_unimodal_mvs_certifies_across_radii_and_setbacks() {
    let body = box40();
    let corner = p(40.0, 40.0, 40.0);
    let mids = [
        p(20.0, 40.0, 40.0),
        p(40.0, 20.0, 40.0),
        p(40.0, 40.0, 20.0),
    ];
    let turn = Affine::rotation(
        corner,
        Vec3::new(1.0, 1.0, 1.0),
        2.0 * core::f64::consts::PI / 3.0,
    )
    .unwrap();
    for (r, sbs) in [(2.0, [3.0, 4.0]), (5.0, [7.5, 10.0]), (12.6, [18.9, 25.2])] {
        for sb in sbs {
            let got = blend_corner(&body, corner, mids, r, sb, Order2Fill::MinimumVariation);
            check_solid(&got.done.body);
            assert_eq!(owed_by(&got), Vec::<Owed>::new(), "r={r} sb={sb}");
            assert_eq!(all_seams_g2(&got), 24, "r={r} sb={sb}");
            let faces = got.fills()[0].faces();
            let (kmin, kmax) = gaussian_k_range(&got.done.body, faces);
            let sym = off_symmetry(&got, faces, &turn);
            assert!(kmin >= -1e-4, "r={r} sb={sb} min_K={kmin}");
            assert!(sym < 1e-12, "r={r} sb={sb} sym={sym}");
            println!(
                "BOX40  MVS r={r:4.1} sb={sb:4.1}: K=[{kmin:+.5},{kmax:+.5}] sym={sym:.2e} vol={:.6}",
                vol(&got.done.body)
            );
        }
    }
}
