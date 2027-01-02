// Written for solidcorex. Apache-2.0.
//! Regression tests for tessellation of `Surface::Procedural(Definition::Blend)` G2
//! `Fullness::Unimodal` fillet faces (both straight and curved) under plain
//! `MeshTolerance::display(0.05)` and `with_min_angle(0.25)`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::{BTreeSet, HashMap};
use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, Fullness, NetFit, Section, Side, Size, SmoothOrder, Support};
use scx_surface::{BlendSurface, Cylinder, Plane, Procedural, Surface};
use scx_tess::{
    DisplayMesh, MeshTolerance, PlanStats, TessSpec, display_mesh, spec_for, tessellate,
};

struct Clamped {
    u: Vec<f64>,
    v: Vec<f64>,
    degrees: [usize; 2],
    p: Vec<Vec<[f64; 3]>>,
    w: Option<Vec<Vec<f64>>>,
}

impl Clamped {
    fn from_net(n: &NurbsSurface<3>) -> Self {
        use ParamAxis::{U, V};
        Self {
            u: n.knots(U).to_vec(),
            v: n.knots(V).to_vec(),
            degrees: [n.degree(U), n.degree(V)],
            p: n.points().rows().map(<[_]>::to_vec).collect(),
            w: n.weights().map(|w| w.rows().map(<[_]>::to_vec).collect()),
        }
    }

    fn corners(&self) -> [[f64; 3]; 4] {
        let (m, n) = (self.p.len() - 1, self.p[0].len() - 1);
        [self.p[0][0], self.p[m][0], self.p[m][n], self.p[0][n]]
    }

    fn sheet_on(&self, surface: Surface) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let [c00, c10, c11, c01] = self.corners().map(|[x, y, z]| {
            d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
                .unwrap()
        });
        let (m, n) = (self.p.len() - 1, self.p[0].len() - 1);
        let (u0, u1) = (
            self.u[self.degrees[0]],
            self.u[self.u.len() - 1 - self.degrees[0]],
        );
        let (v0, v1) = (
            self.v[self.degrees[1]],
            self.v[self.v.len() - 1 - self.degrees[1]],
        );
        let weights = |ws: Vec<usize>, along_v: bool, fixed: usize| {
            self.w.as_ref().map(|w| {
                ws.iter()
                    .map(|&k| if along_v { w[fixed][k] } else { w[k][fixed] })
                    .collect::<Vec<_>>()
            })
        };
        let along_u = |j: usize| {
            let ks: Vec<usize> = (0..=m).collect();
            let pts = ks.iter().map(|&i| self.p[i][j]).collect();
            let k = KnotVector::new(self.degrees[0], self.u.clone()).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts, weights(ks, false, j)).unwrap(),
            ))
        };
        let along_v = |i: usize| {
            let ks: Vec<usize> = (0..=n).collect();
            let pts = ks.iter().map(|&j| self.p[i][j]).collect();
            let k = KnotVector::new(self.degrees[1], self.v.clone()).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts, weights(ks, true, i)).unwrap(),
            ))
        };
        let mut side = |curve: Curve, lo: f64, hi: f64, ends| {
            let shape = EdgeShape::Curve {
                curve,
                interval: Extent1d::new(lo, hi).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let bottom = side(along_u(0), u0, u1, [c00, c10]);
        let right = side(along_v(m), v0, v1, [c10, c11]);
        let top = side(along_u(n), u0, u1, [c01, c11]);
        let left = side(along_v(0), v0, v1, [c00, c01]);
        let line = |origin: [f64; 2], dir: [f64; 2], lo: f64, hi: f64| UseGeom::Pcurve {
            curve: Curve2::Line(
                Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1])).unwrap(),
            ),
            interval: Extent1d::new(lo, hi).unwrap(),
        };
        let (fw, rv) = (Sense::Forward, Sense::Reversed);
        let uses = vec![
            EdgeUse::new(bottom, fw, line([0.0, v0], [1.0, 0.0], u0, u1)),
            EdgeUse::new(right, fw, line([u1, 0.0], [0.0, 1.0], v0, v1)),
            EdgeUse::new(top, rv, line([0.0, v1], [1.0, 0.0], u0, u1)),
            EdgeUse::new(left, rv, line([u0, 0.0], [0.0, 1.0], v0, v1)),
        ];
        let face = FaceRecord::new(surface, [outside, outside], vec![LoopRecord::new(uses)]);
        d.add_face(face).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }
}

fn straight_g2_unimodal(radius: f64, length: f64) -> (Brep, Surface, NurbsSurface<3>) {
    let x = Vec3::X;
    let supports = [Vec3::Z, Vec3::Y].map(|z| {
        let plane = Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap());
        let rail = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        Support::new(
            Arc::new(Surface::Plane(plane)),
            Side::Front,
            Curve2::Line(rail),
        )
    });
    let spine = Curve::Line(Line::new(Point3::ORIGIN, x).unwrap());
    let blend = Blend::new(
        supports,
        spine,
        Size::Constant(Length::from_mm(radius)),
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        },
    )
    .unwrap();
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let run = Extent1d::new(0.0, length).unwrap();
    let net = blend
        .to_nurbs(run, 1e-6, NetFit::Exact, &mut budget, &stop)
        .unwrap();
    let proc_surf = Procedural::new(BlendSurface::from(net)).unwrap();
    let n = proc_surf.net().clone();
    let surf = Surface::Procedural(Arc::new(proc_surf));
    let body = Clamped::from_net(&n).sheet_on(surf.clone());
    (body, surf, n)
}

fn curved_g2_unimodal(
    wall_radius: f64,
    fillet_radius: f64,
    sweep: f64,
) -> (Brep, Surface, NurbsSurface<3>) {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(wall_radius), Sense::Forward).unwrap();
    let plane = Plane::new(frame);
    let cyl_rail =
        Line2::new(Point2::new(0.0, fillet_radius), Vec2::new(wall_radius, 0.0)).unwrap();
    let plane_rail = Curve2::Circle(
        Circle2::new(
            Frame2::WORLD,
            Length::from_mm(wall_radius + fillet_radius),
            Sense::Forward,
        )
        .unwrap(),
    );
    let supports = [
        Support::new(
            Arc::new(Surface::Cylinder(cyl)),
            Side::Front,
            Curve2::Line(cyl_rail),
        ),
        Support::new(Arc::new(Surface::Plane(plane)), Side::Front, plane_rail),
    ];
    let spine = Curve::Circle(
        Circle::new(
            Frame::new(Point3::new(0.0, 0.0, fillet_radius), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(wall_radius + fillet_radius),
            Sense::Forward,
        )
        .unwrap(),
    );
    let blend = Blend::new(
        supports,
        spine,
        Size::Constant(Length::from_mm(fillet_radius)),
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::Unimodal,
        },
    )
    .unwrap();
    let mut budget = Budget::new(10_000_000);
    let stop = Stop::new();
    let run = Extent1d::new(0.0, sweep).unwrap();
    let net = blend
        .to_nurbs(run, 1e-6, NetFit::Exact, &mut budget, &stop)
        .unwrap();
    let proc_surf = Procedural::new(BlendSurface::from(net)).unwrap();
    let n = proc_surf.net().clone();
    let surf = Surface::Procedural(Arc::new(proc_surf));
    let body = Clamped::from_net(&n).sheet_on(surf.clone());
    (body, surf, n)
}

fn spec_display(body: &Brep, min_angle: Option<f64>) -> TessSpec {
    let mut spec = spec_for(&MeshTolerance::display(0.05), body).unwrap();
    if let Some(a) = min_angle {
        spec = spec.with_min_angle(a).unwrap();
    }
    spec
}

#[derive(Debug)]
struct Metrics {
    verts: usize,
    tris: usize,
    interior_verts: usize,
    max_normal_err_deg: f64,
    p95_normal_err_deg: f64,
    min_angle_deg: f64,
    zero_area_tris: usize,
    flipped_tris: usize,
    max_sag: f64,
    unshaped: usize,
    open_interior_edges: usize,
    bad_boundary_edges: usize,
}

fn analyze(
    mesh: &DisplayMesh,
    surface: &Surface,
    net: &NurbsSurface<3>,
    stats: &PlanStats,
) -> Metrics {
    let mut boundary_verts = BTreeSet::new();
    let mut boundary_edges = BTreeSet::new();
    for e in mesh.edges() {
        for &p in &e.points {
            boundary_verts.insert(p);
        }
        for w in e.points.windows(2) {
            boundary_edges.insert((w[0].min(w[1]), w[0].max(w[1])));
        }
    }
    let mut used = BTreeSet::new();
    let mut half_edges: HashMap<(u32, u32), usize> = HashMap::new();
    let mut undir_edges: HashMap<(u32, u32), usize> = HashMap::new();
    for t in mesh.triangles() {
        for &i in t {
            used.insert(i);
        }
        for [a, b] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
            *half_edges.entry((a, b)).or_default() += 1;
            *undir_edges.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let interior_verts = used.iter().filter(|i| !boundary_verts.contains(i)).count();
    let open_interior_edges = undir_edges
        .iter()
        .filter(|(k, _)| !boundary_edges.contains(*k))
        .filter(|(_, c)| **c != 2)
        .count()
        + half_edges
            .iter()
            .filter(|((a, b), _)| !boundary_edges.contains(&((*a).min(*b), (*a).max(*b))))
            .filter(|((a, b), c)| **c != 1 || half_edges.get(&(*b, *a)).copied().unwrap_or(0) != 1)
            .count();
    let bad_boundary_edges = boundary_edges
        .iter()
        .filter(|k| undir_edges.get(*k).copied().unwrap_or(0) != 1)
        .count();

    let mut errs = Vec::new();
    let mut min_angle_deg = f64::INFINITY;
    let mut zero_area_tris = 0;
    let mut flipped_tris = 0;
    let d = net.domain();
    let (u0, u1) = (d.min().x, d.max().x);
    let (v0, v1) = (d.min().y, d.max().y);

    let project = |p: Point3| -> Option<Vec3> {
        let nu = 16;
        let nv = 16;
        let mut best_uv = Point2::new(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let mut best_d2 = f64::INFINITY;
        for i in 0..=nu {
            let u = u0 + (u1 - u0) * (i as f64 / nu as f64);
            for j in 0..=nv {
                let v = v0 + (v1 - v0) * (j as f64 / nv as f64);
                let uv = Point2::new(u, v);
                let d2 = (surface.point(uv) - p).length_squared();
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_uv = uv;
                }
            }
        }
        let mut uv = best_uv;
        for _ in 0..20 {
            let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
            let (Some(q), Some(su), Some(sv)) = (jet.get(0, 0), jet.get(1, 0), jet.get(0, 1))
            else {
                break;
            };
            let r = Vec3::new(q.x - p.x, q.y - p.y, q.z - p.z);
            let g00 = su.dot(su);
            let g01 = su.dot(sv);
            let g11 = sv.dot(sv);
            let det = g00 * g11 - g01 * g01;
            if det.abs() < 1e-24 {
                break;
            }
            let rhs0 = -r.dot(su);
            let rhs1 = -r.dot(sv);
            let du = (g11 * rhs0 - g01 * rhs1) / det;
            let dv = (-g01 * rhs0 + g00 * rhs1) / det;
            uv.x = (uv.x + du).clamp(u0, u1);
            uv.y = (uv.y + dv).clamp(v0, v1);
            if du.abs() < 1e-11 && dv.abs() < 1e-11 {
                break;
            }
        }
        Some(surface.normal(uv, [Approach::Above; 2])?.as_vec())
    };

    for (t, ns) in mesh.triangles().iter().zip(mesh.normals()) {
        let [a, b, c] = t.map(|i| mesh.positions()[i as usize]);
        let area2 = (b - a).cross(c - a).length();
        if area2 <= 1e-12 {
            zero_area_tris += 1;
        } else {
            for (e1, e2) in [(b - a, c - a), (c - b, a - b), (a - c, b - c)] {
                if let Ok(ang) = e1.angle_between(e2) {
                    min_angle_deg = min_angle_deg.min(ang.to_degrees());
                }
            }
            let tn = (b - a).cross(c - a);
            let avg_n = ns[0] + ns[1] + ns[2];
            if tn.dot(avg_n) <= 0.0 {
                flipped_tris += 1;
            }
        }
        for [wa, wb, wc] in [
            [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
        ] {
            let p = Point3::new(
                wa * a.x + wb * b.x + wc * c.x,
                wa * a.y + wb * b.y + wc * c.y,
                wa * a.z + wb * b.z + wc * c.z,
            );
            let ni = (ns[0] * wa + ns[1] * wb + ns[2] * wc).normalized();
            if let (Some(ni), Some(nt)) = (ni, project(p)) {
                let dot = ni.as_vec().dot(nt).abs().clamp(0.0, 1.0);
                errs.push(scx_num::fmath::acos(dot).to_degrees());
            }
        }
    }
    errs.sort_by(f64::total_cmp);
    let max_normal_err_deg = errs.last().copied().unwrap_or(0.0);
    let p95_normal_err_deg = errs
        .get((errs.len() as f64 * 0.95) as usize)
        .copied()
        .unwrap_or(0.0);
    let max_sag = mesh
        .sag()
        .iter()
        .map(|(_, l)| l.mm())
        .fold(0.0_f64, f64::max);

    Metrics {
        verts: used.len(),
        tris: mesh.triangles().len(),
        interior_verts,
        max_normal_err_deg,
        p95_normal_err_deg,
        min_angle_deg,
        zero_area_tris,
        flipped_tris,
        max_sag,
        unshaped: stats.unshaped.len(),
        open_interior_edges,
        bad_boundary_edges,
    }
}

#[test]
fn straight_g2_unimodal_is_compact_rail_aligned_and_smooth() {
    let (sb, ss, sn) = straight_g2_unimodal(2.0, 36.0);
    let nb = Clamped::from_net(&sn).sheet_on(Surface::Nurbs(Arc::new(sn.clone())));

    let mut baseline_plain = None;
    let mut baseline_angled = None;
    for (label, body) in [("Procedural(Blend)", &sb), ("Nurbs(exact_net)", &nb)] {
        for (mode, angle) in [("plain", None), ("min_angle(0.25)", Some(0.25))] {
            let spec = spec_display(body, angle);
            let (m, st) =
                display_mesh(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let met = analyze(&m, &ss, &sn, &st);
            assert!(
                st.unmeshed.is_empty(),
                "{label} [{mode}]: {:?}",
                st.unmeshed
            );
            assert_eq!(met.open_interior_edges, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.bad_boundary_edges, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.zero_area_tris, 0, "{label} [{mode}]: {met:?}");
            assert_eq!(met.flipped_tris, 0, "{label} [{mode}]: {met:?}");
            assert!(
                met.max_sag <= 0.05 + 1e-9,
                "{label} [{mode}]: sag over chord: {met:?}"
            );

            if let Some(a) = angle {
                // When a minimum angle is requested, it must either be met or reported in unshaped.
                assert!(
                    met.unshaped > 0 || met.min_angle_deg >= a.to_degrees() - 1e-2,
                    "{label} [{mode}]: requested angle not met and not reported: {met:?}"
                );
                match baseline_angled {
                    None => baseline_angled = Some((met.verts, met.tris)),
                    Some((v, t)) => {
                        assert_eq!((met.verts, met.tris), (v, t), "{label} [{mode}]: {met:?}");
                    }
                }
                continue;
            }

            assert_eq!(met.unshaped, 0, "{label} [{mode}]: {met:?}");
            assert!(met.tris < 250, "{label} [{mode}]: too many tris: {met:?}");
            assert!(
                met.max_normal_err_deg < 1.0,
                "{label} [{mode}]: max normal err too high: {met:?}"
            );

            // Verify every interior vertex lies on the exact Cartesian product of rail x stations
            // and end (y, z) stations (zero staggered interior vertices near either rail).
            let mut boundary_set = BTreeSet::new();
            let mut rail_xs = BTreeSet::new();
            let mut end_yzs = BTreeSet::new();
            for e in m.edges() {
                for &p in &e.points {
                    boundary_set.insert(p);
                }
                let p0 = m.positions()[e.points[0] as usize];
                let p1 = m.positions()[e.points[e.points.len() - 1] as usize];
                if (p1.x - p0.x).abs() > 1.0 {
                    for &i in &e.points[1..e.points.len() - 1] {
                        rail_xs.insert((m.positions()[i as usize].x * 1e4).round() as i64);
                    }
                } else {
                    for &i in &e.points[1..e.points.len() - 1] {
                        let p = m.positions()[i as usize];
                        end_yzs.insert(((p.y * 1e4).round() as i64, (p.z * 1e4).round() as i64));
                    }
                }
            }
            assert_eq!(
                met.interior_verts,
                rail_xs.len() * end_yzs.len(),
                "{label} [{mode}]: interior count must equal rail_xs * end_yzs"
            );
            for (i, p) in m.positions().iter().enumerate() {
                if !boundary_set.contains(&(i as u32)) {
                    let xk = (p.x * 1e4).round() as i64;
                    let yzk = ((p.y * 1e4).round() as i64, (p.z * 1e4).round() as i64);
                    assert!(
                        rail_xs.contains(&xk) && end_yzs.contains(&yzk),
                        "{label} [{mode}]: staggered interior vertex {p:?}"
                    );
                }
            }

            // Procedural(Blend) and Nurbs(exact_net) must match identically.
            match baseline_plain {
                None => baseline_plain = Some((met.verts, met.tris, met.max_normal_err_deg)),
                Some((v, t, err)) => {
                    assert_eq!((met.verts, met.tris), (v, t), "{label} [{mode}]: {met:?}");
                    assert!(
                        (met.max_normal_err_deg - err).abs() < 1e-9,
                        "{label} [{mode}]: {met:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn curved_g2_unimodal_is_clean_and_accurate() {
    for (wall_r, sweep) in [
        (2.0, std::f64::consts::FRAC_PI_2),
        (6.0, std::f64::consts::FRAC_PI_2),
        (20.0, std::f64::consts::FRAC_PI_2),
    ] {
        let (cb, cs, cn) = curved_g2_unimodal(wall_r, 2.0, sweep);
        for (mode, angle) in [("plain", None), ("min_angle(0.25)", Some(0.25))] {
            let spec = spec_display(&cb, angle);
            let (m, st) = display_mesh(&cb, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let met = analyze(&m, &cs, &cn, &st);
            assert!(
                st.unmeshed.is_empty(),
                "wall_r={wall_r} [{mode}]: {:?}",
                st.unmeshed
            );
            assert_eq!(
                met.open_interior_edges, 0,
                "wall_r={wall_r} [{mode}]: {met:?}"
            );
            assert_eq!(
                met.bad_boundary_edges, 0,
                "wall_r={wall_r} [{mode}]: {met:?}"
            );
            assert_eq!(met.zero_area_tris, 0, "wall_r={wall_r} [{mode}]: {met:?}");
            assert_eq!(met.flipped_tris, 0, "wall_r={wall_r} [{mode}]: {met:?}");
            if let Some(a) = angle {
                assert!(
                    met.unshaped > 0 || met.min_angle_deg >= a.to_degrees() - 1e-2,
                    "wall_r={wall_r} [{mode}]: requested angle not met and not reported: {met:?}"
                );
            } else {
                assert_eq!(met.unshaped, 0, "wall_r={wall_r} [{mode}]: {met:?}");
                assert!(
                    met.min_angle_deg >= 5.0,
                    "wall_r={wall_r} [{mode}]: sliver pinch {met:?}"
                );
                assert!(
                    met.max_normal_err_deg < 2.0,
                    "wall_r={wall_r} [{mode}]: max normal err too high {met:?}"
                );
                assert!(
                    met.p95_normal_err_deg < 1.2,
                    "wall_r={wall_r} [{mode}]: p95 normal err too high {met:?}"
                );
            }
            assert!(
                met.max_sag <= 0.05 + 1e-9,
                "wall_r={wall_r} [{mode}]: sag over chord {met:?}"
            );
        }
    }
}

#[test]
fn straight_g2_unimodal_proved_tessellate_succeeds() {
    let (sb, _, _) = straight_g2_unimodal(2.0, 36.0);
    let spec = spec_display(&sb, None);
    let mesh = tessellate(&sb, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(!mesh.triangles.is_empty());
    assert_eq!(mesh.chord_bound.len(), 1);
    assert!(mesh.chord_bound[0].1 <= spec.chord());
}

fn interp_curve<const N: usize>(pts: &[[f64; N]]) -> NurbsCurve<N> {
    let ts: Vec<f64> = (0..pts.len())
        .map(|i| i as f64 / (pts.len() - 1) as f64)
        .collect();
    scx_nurbs::fit::interpolate(
        pts,
        &ts,
        3,
        &scx_nurbs::fit::End::Point,
        &scx_nurbs::fit::End::Point,
    )
    .unwrap()
    .into_curve()
    .unwrap()
}

/// Helper: builds a single trimmed face on `surface` from a CCW loop of 2D polyline/line/curve
/// pcurves with optional rail splits and mitred/oblique/curved end trims.
fn trimmed_sheet(
    surface: Surface,
    bot_us: &[f64],
    top_us: &[f64],
    v0: f64,
    v1: f64,
    left_u: impl Fn(f64) -> f64,
    right_u: impl Fn(f64) -> f64,
) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let pt3 = |u: f64, v: f64| surface.point(Point2::new(u, v));
    let mk_vert =
        |d: &mut Draft, u: f64, v: f64| d.add_vertex(VertexRecord::new(pt3(u, v))).unwrap();
    let mk_edge_uv = |d: &mut Draft, uv0: Point2, uv1: Point2, ends: [_; 2]| {
        let samples = 16;
        let pts: Vec<[f64; 3]> = (0..=samples)
            .map(|i| {
                let t = i as f64 / samples as f64;
                let u = uv0.x + (uv1.x - uv0.x) * t;
                let v = uv0.y + (uv1.y - uv0.y) * t;
                let p = surface.point(Point2::new(u, v));
                [p.x, p.y, p.z]
            })
            .collect();
        let curve = interp_curve(&pts);
        let lo = curve.knot_vector().domain().min();
        let hi = curve.knot_vector().domain().max();
        let e = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::new(curve)),
                    interval: Extent1d::new(lo, hi).unwrap(),
                },
                ends,
            ))
            .unwrap();
        let pc = Line2::new(uv0, uv1 - uv0).unwrap();
        let use_geom = UseGeom::Pcurve {
            curve: Curve2::Line(pc),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        (e, use_geom)
    };
    let mk_curved_end =
        |d: &mut Draft, u_of_v: &dyn Fn(f64) -> f64, ends: [_; 2]| -> (_, UseGeom) {
            let samples = 16;
            let mut uv_pts = Vec::with_capacity(samples + 1);
            let mut xyz_pts = Vec::with_capacity(samples + 1);
            for i in 0..=samples {
                let t = i as f64 / samples as f64;
                let v = v0 + (v1 - v0) * t;
                let u = u_of_v(v);
                uv_pts.push([u, v]);
                let p = surface.point(Point2::new(u, v));
                xyz_pts.push([p.x, p.y, p.z]);
            }
            let c3 = interp_curve(&xyz_pts);
            let lo3 = c3.knot_vector().domain().min();
            let hi3 = c3.knot_vector().domain().max();
            let c2 = interp_curve(&uv_pts);
            let lo2 = c2.knot_vector().domain().min();
            let hi2 = c2.knot_vector().domain().max();
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(Arc::new(c3)),
                        interval: Extent1d::new(lo3, hi3).unwrap(),
                    },
                    ends,
                ))
                .unwrap();
            let use_geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c2)),
                interval: Extent1d::new(lo2, hi2).unwrap(),
            };
            (e, use_geom)
        };

    let bot_vs: Vec<_> = bot_us.iter().map(|&u| mk_vert(&mut d, u, v0)).collect();
    let top_vs: Vec<_> = top_us.iter().map(|&u| mk_vert(&mut d, u, v1)).collect();
    let mut uses = Vec::new();
    for i in 0..bot_us.len() - 1 {
        let (e, ug) = mk_edge_uv(
            &mut d,
            Point2::new(bot_us[i], v0),
            Point2::new(bot_us[i + 1], v0),
            [bot_vs[i], bot_vs[i + 1]],
        );
        uses.push(EdgeUse::new(e, Sense::Forward, ug));
    }
    let (re, rug) = mk_curved_end(
        &mut d,
        &right_u,
        [*bot_vs.last().unwrap(), *top_vs.last().unwrap()],
    );
    uses.push(EdgeUse::new(re, Sense::Forward, rug));
    for i in (0..top_us.len() - 1).rev() {
        let (e, ug) = mk_edge_uv(
            &mut d,
            Point2::new(top_us[i], v1),
            Point2::new(top_us[i + 1], v1),
            [top_vs[i], top_vs[i + 1]],
        );
        uses.push(EdgeUse::new(e, Sense::Reversed, ug));
    }
    let (le, lug) = mk_curved_end(&mut d, &left_u, [bot_vs[0], top_vs[0]]);
    uses.push(EdgeUse::new(le, Sense::Reversed, lug));

    let face = FaceRecord::new(surface, [outside, outside], vec![LoopRecord::new(uses)]);
    d.add_face(face).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn transpose_net(n: &NurbsSurface<3>) -> NurbsSurface<3> {
    use ParamAxis::{U, V};
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut pts = Vec::with_capacity(rows * cols);
    let mut ws = n.weights().map(|_| Vec::with_capacity(rows * cols));
    for j in 0..cols {
        for i in 0..rows {
            pts.push(*n.points().get(i, j).unwrap());
            if let (Some(out_w), Some(src_w)) = (ws.as_mut(), n.weights()) {
                out_w.push(*src_w.get(i, j).unwrap());
            }
        }
    }
    let ku = KnotVector::new(n.degree(V), n.knots(V).to_vec()).unwrap();
    let kv = KnotVector::new(n.degree(U), n.knots(U).to_vec()).unwrap();
    let net = scx_nurbs_surface::Net::new(cols, rows, pts).unwrap();
    let wn = ws.map(|w| scx_nurbs_surface::Net::new(cols, rows, w).unwrap());
    NurbsSurface::new(ku, kv, net, wn).unwrap()
}

fn trimmed_sheet_v_extrusion(
    surface: Surface,
    bot_vs: &[f64],
    top_vs: &[f64],
    u0: f64,
    u1: f64,
    left_v: impl Fn(f64) -> f64,
    right_v: impl Fn(f64) -> f64,
) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let pt3 = |u: f64, v: f64| surface.point(Point2::new(u, v));
    let mk_vert =
        |d: &mut Draft, u: f64, v: f64| d.add_vertex(VertexRecord::new(pt3(u, v))).unwrap();
    let mk_edge_uv = |d: &mut Draft, uv0: Point2, uv1: Point2, ends: [_; 2]| {
        let samples = 16;
        let pts: Vec<[f64; 3]> = (0..=samples)
            .map(|i| {
                let t = i as f64 / samples as f64;
                let u = uv0.x + (uv1.x - uv0.x) * t;
                let v = uv0.y + (uv1.y - uv0.y) * t;
                let p = surface.point(Point2::new(u, v));
                [p.x, p.y, p.z]
            })
            .collect();
        let curve = interp_curve(&pts);
        let lo = curve.knot_vector().domain().min();
        let hi = curve.knot_vector().domain().max();
        let e = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::new(curve)),
                    interval: Extent1d::new(lo, hi).unwrap(),
                },
                ends,
            ))
            .unwrap();
        let pc = Line2::new(uv0, uv1 - uv0).unwrap();
        let use_geom = UseGeom::Pcurve {
            curve: Curve2::Line(pc),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        (e, use_geom)
    };
    let mk_curved_end =
        |d: &mut Draft, v_of_u: &dyn Fn(f64) -> f64, ends: [_; 2]| -> (_, UseGeom) {
            let samples = 16;
            let mut uv_pts = Vec::with_capacity(samples + 1);
            let mut xyz_pts = Vec::with_capacity(samples + 1);
            for i in 0..=samples {
                let t = i as f64 / samples as f64;
                let u = u0 + (u1 - u0) * t;
                let v = v_of_u(u);
                uv_pts.push([u, v]);
                let p = surface.point(Point2::new(u, v));
                xyz_pts.push([p.x, p.y, p.z]);
            }
            let c3 = interp_curve(&xyz_pts);
            let lo3 = c3.knot_vector().domain().min();
            let hi3 = c3.knot_vector().domain().max();
            let c2 = interp_curve(&uv_pts);
            let lo2 = c2.knot_vector().domain().min();
            let hi2 = c2.knot_vector().domain().max();
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(Arc::new(c3)),
                        interval: Extent1d::new(lo3, hi3).unwrap(),
                    },
                    ends,
                ))
                .unwrap();
            let use_geom = UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c2)),
                interval: Extent1d::new(lo2, hi2).unwrap(),
            };
            (e, use_geom)
        };

    // CCW in (u, v): bottom runs u0->u1 along left_v, right runs v0->v1 at u1,
    // top runs u1->u0 along right_v, left runs v1->v0 at u0.
    let left_vs: Vec<_> = bot_vs.iter().map(|&v| mk_vert(&mut d, u0, v)).collect();
    let right_vs: Vec<_> = top_vs.iter().map(|&v| mk_vert(&mut d, u1, v)).collect();
    let mut uses = Vec::new();
    let (be, bug) = mk_curved_end(&mut d, &left_v, [left_vs[0], right_vs[0]]);
    uses.push(EdgeUse::new(be, Sense::Forward, bug));
    for i in 0..top_vs.len() - 1 {
        let (e, ug) = mk_edge_uv(
            &mut d,
            Point2::new(u1, top_vs[i]),
            Point2::new(u1, top_vs[i + 1]),
            [right_vs[i], right_vs[i + 1]],
        );
        uses.push(EdgeUse::new(e, Sense::Forward, ug));
    }
    let (te, tug) = mk_curved_end(
        &mut d,
        &right_v,
        [*left_vs.last().unwrap(), *right_vs.last().unwrap()],
    );
    uses.push(EdgeUse::new(te, Sense::Reversed, tug));
    for i in (0..bot_vs.len() - 1).rev() {
        let (e, ug) = mk_edge_uv(
            &mut d,
            Point2::new(u0, bot_vs[i]),
            Point2::new(u0, bot_vs[i + 1]),
            [left_vs[i], left_vs[i + 1]],
        );
        uses.push(EdgeUse::new(e, Sense::Reversed, ug));
    }

    let face = FaceRecord::new(surface, [outside, outside], vec![LoopRecord::new(uses)]);
    d.add_face(face).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

#[test]
fn trimmed_straight_g2_blends_stay_compact_watertight_and_smooth() {
    let (_, ss, sn) = straight_g2_unimodal(2.0, 36.0);
    let dom = sn.domain();
    let (u0, u1) = (dom.min().x, dom.max().x);
    let (v0, v1) = (dom.min().y, dom.max().y);
    let du = u1 - u0;
    let dv = v1 - v0;
    let t = |u: f64| (u - u0) / du;
    let s = |v: f64| (v - v0) / dv;
    let lerp_u = |f: f64| u0 + f * du;

    // 1. Mitred straight G2 blend (uses = 4).
    let mitred = trimmed_sheet(
        ss.clone(),
        &[lerp_u(0.0), lerp_u(1.0)],
        &[lerp_u(0.06), lerp_u(0.95)],
        v0,
        v1,
        |v| lerp_u(0.06 * s(v)),
        |v| lerp_u(1.0 - 0.05 * s(v)),
    );
    // 2. Split-rail (uses = 5) + mitred straight G2 blend.
    let split_rail = trimmed_sheet(
        ss.clone(),
        &[lerp_u(0.0), lerp_u(0.42), lerp_u(1.0)],
        &[lerp_u(0.06), lerp_u(0.94)],
        v0,
        v1,
        |v| lerp_u(0.06 * s(v)),
        |v| lerp_u(1.0 - 0.06 * s(v)),
    );
    // 3. Obliquely curved end-trimmed straight G2 blend (3x2 rib-like ends).
    let oblique = trimmed_sheet(
        ss.clone(),
        &[lerp_u(0.0), lerp_u(0.35), lerp_u(0.75), lerp_u(1.0)],
        &[lerp_u(0.08), lerp_u(0.55), lerp_u(0.92)],
        v0,
        v1,
        |v| lerp_u(0.08 * s(v) + 0.03 * scx_num::fmath::sin(std::f64::consts::PI * s(v))),
        |v| lerp_u(1.0 - 0.08 * s(v) - 0.02 * scx_num::fmath::sin(std::f64::consts::PI * s(v))),
    );

    for (label, body) in [
        ("mitred_u", &mitred),
        ("split_rail_u", &split_rail),
        ("oblique_u", &oblique),
    ] {
        let spec = spec_display(body, None);
        let mut budget = Budget::unlimited();
        let (m, st) = display_mesh(body, &spec, &mut budget, &Stop::new()).unwrap();
        let met = analyze(&m, &ss, &sn, &st);
        eprintln!(
            "  {label}: tris={} verts={} interior={} max_nrm={:.3}° p95={:.3}° min_ang={:.1}° sag={:.5} budget_used={}",
            met.tris,
            met.verts,
            met.interior_verts,
            met.max_normal_err_deg,
            met.p95_normal_err_deg,
            met.min_angle_deg,
            met.max_sag,
            budget.used(),
        );
        assert!(st.unmeshed.is_empty(), "{label}: {:?}", st.unmeshed);
        assert_eq!(met.open_interior_edges, 0, "{label}: {met:?}");
        assert_eq!(met.bad_boundary_edges, 0, "{label}: {met:?}");
        assert_eq!(met.zero_area_tris, 0, "{label}: {met:?}");
        assert_eq!(met.flipped_tris, 0, "{label}: {met:?}");
        assert!(met.tris < 500, "{label}: too many tris {met:?}");
        assert!(
            met.max_normal_err_deg < 2.2,
            "{label}: normal deviation too high {met:?}"
        );
        assert!(
            met.max_sag <= 0.05 + 1e-9,
            "{label}: sag over chord {met:?}"
        );
    }

    // 4. Transposed (V-extruded) split-rail + mitred straight G2 blend (symmetry check).
    let sn_v = transpose_net(&sn);
    let ss_v = Surface::Nurbs(Arc::new(sn_v.clone()));
    let dom_v = sn_v.domain();
    let (vu0, vu1) = (dom_v.min().x, dom_v.max().x);
    let (vv0, vv1) = (dom_v.min().y, dom_v.max().y);
    let lerp_v = |f: f64| vv0 + f * (vv1 - vv0);
    let split_v = trimmed_sheet_v_extrusion(
        ss_v.clone(),
        &[lerp_v(0.0), lerp_v(0.45), lerp_v(1.0)],
        &[lerp_v(0.06), lerp_v(0.94)],
        vu0,
        vu1,
        |u| lerp_v(0.06 * ((u - vu0) / (vu1 - vu0))),
        |u| lerp_v(1.0 - 0.06 * ((u - vu0) / (vu1 - vu0))),
    );
    let _ = t;
    let spec = spec_display(&split_v, None);
    let mut budget = Budget::unlimited();
    let (m, st) = display_mesh(&split_v, &spec, &mut budget, &Stop::new()).unwrap();
    let met = analyze(&m, &ss_v, &sn_v, &st);
    eprintln!(
        "  split_rail_v: tris={} verts={} interior={} max_nrm={:.3}° p95={:.3}° min_ang={:.1}° sag={:.5} budget_used={}",
        met.tris,
        met.verts,
        met.interior_verts,
        met.max_normal_err_deg,
        met.p95_normal_err_deg,
        met.min_angle_deg,
        met.max_sag,
        budget.used(),
    );
    assert!(st.unmeshed.is_empty(), "split_rail_v: {:?}", st.unmeshed);
    assert_eq!(met.open_interior_edges, 0, "split_rail_v: {met:?}");
    assert_eq!(met.bad_boundary_edges, 0, "split_rail_v: {met:?}");
    assert_eq!(met.zero_area_tris, 0, "split_rail_v: {met:?}");
    assert_eq!(met.flipped_tris, 0, "split_rail_v: {met:?}");
    assert!(met.tris < 500, "split_rail_v: too many tris {met:?}");
    assert!(
        met.max_normal_err_deg < 2.0,
        "split_rail_v: normal deviation too high {met:?}"
    );
    assert!(
        met.max_sag <= 0.05 + 1e-9,
        "split_rail_v: sag over chord {met:?}"
    );
}

/// Builds a smooth 3-sided curved NURBS corner patch of radius `r` (like a 3x2 G1 corner fill
/// meeting three tangent edges) with the specified boundary side collapsed to a single apex
/// point (and optional rounding perturbation `jitter` on the collapsed row).
fn three_sided_nurbs_patch(
    radius: f64,
    collapsed: scx_nurbs_surface::Boundary,
    jitter: f64,
) -> (Brep, Surface, NurbsSurface<3>) {
    use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
    // Build a smooth spherical-octant-like bicubic Bezier patch (4x4) with v = 1 collapsed to (0,0,r).
    let k = 0.552_284_749_830_793_6; // cubic Bezier quarter-circle constant
    let mut grid = [[[0.0_f64; 3]; 4]; 4];
    let rings = [
        // (xy_scale, z) along v from base (z=0) to apex (z=r)
        (1.0, 0.0),
        (1.0, k),
        (k, 1.0),
        (0.0, 1.0),
    ];
    for (j, &(xy, z)) in rings.iter().enumerate() {
        let base_pts = [
            [radius * xy, 0.0, radius * z],
            [radius * xy, radius * xy * k, radius * z],
            [radius * xy * k, radius * xy, radius * z],
            [0.0, radius * xy, radius * z],
        ];
        for (i, mut p) in base_pts.into_iter().enumerate() {
            if j == 3 && jitter > 0.0 {
                p[0] += jitter * (i as f64 - 1.5);
                p[1] -= jitter * (i as f64 - 1.5);
            }
            grid[i][j] = p;
        }
    }
    // Remap (i, j) so the requested `collapsed` side carries the apex row.
    let mut pts = Vec::with_capacity(16);
    for r in 0..4 {
        for c in 0..4 {
            let p = match collapsed {
                VMax => grid[r][c],
                VMin => grid[r][3 - c],
                UMax => grid[c][r],
                UMin => grid[c][3 - r],
            };
            pts.push(p);
        }
    }
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = scx_nurbs_surface::Net::new(4, 4, pts).unwrap();
    let nurbs = NurbsSurface::new(ku, kv, net, None).unwrap();
    let surface = Surface::Nurbs(Arc::new(nurbs.clone()));

    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let apex_pos = match collapsed {
        VMax => surface.point(Point2::new(0.0, 1.0)),
        VMin => surface.point(Point2::new(0.0, 0.0)),
        UMax => surface.point(Point2::new(1.0, 0.0)),
        UMin => surface.point(Point2::new(0.0, 0.0)),
    };
    let apex = d.add_vertex(VertexRecord::new(apex_pos)).unwrap();
    let v00 = if matches!(collapsed, VMin | UMin) {
        apex
    } else {
        d.add_vertex(VertexRecord::new(surface.point(Point2::new(0.0, 0.0))))
            .unwrap()
    };
    let v10 = if matches!(collapsed, VMin | UMax) {
        apex
    } else {
        d.add_vertex(VertexRecord::new(surface.point(Point2::new(1.0, 0.0))))
            .unwrap()
    };
    let v11 = if matches!(collapsed, VMax | UMax) {
        apex
    } else {
        d.add_vertex(VertexRecord::new(surface.point(Point2::new(1.0, 1.0))))
            .unwrap()
    };
    let v01 = if matches!(collapsed, VMax | UMin) {
        apex
    } else {
        d.add_vertex(VertexRecord::new(surface.point(Point2::new(0.0, 1.0))))
            .unwrap()
    };

    let line = |o: [f64; 2], dir: [f64; 2]| UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::new(Point2::new(o[0], o[1]), Vec2::new(dir[0], dir[1])).unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let mk_side = |d: &mut Draft, side: scx_nurbs_surface::Boundary, ends: [_; 2]| {
        if side == collapsed {
            return d
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, ends))
                .unwrap();
        }
        let iso = |t: f64| match side {
            VMin => Point2::new(t, 0.0),
            UMax => Point2::new(1.0, t),
            VMax => Point2::new(t, 1.0),
            UMin => Point2::new(0.0, t),
        };
        let samples = 16;
        let pts: Vec<[f64; 3]> = (0..=samples)
            .map(|i| {
                let p = surface.point(iso(i as f64 / samples as f64));
                [p.x, p.y, p.z]
            })
            .collect();
        let c = interp_curve(&pts);
        let lo = c.knot_vector().domain().min();
        let hi = c.knot_vector().domain().max();
        d.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(c)),
                interval: Extent1d::new(lo, hi).unwrap(),
            },
            ends,
        ))
        .unwrap()
    };

    let bot = mk_side(&mut d, VMin, [v00, v10]);
    let right = mk_side(&mut d, UMax, [v10, v11]);
    let top = mk_side(&mut d, VMax, [v01, v11]);
    let left = mk_side(&mut d, UMin, [v00, v01]);
    let uses = vec![
        EdgeUse::new(bot, Sense::Forward, line([0.0, 0.0], [1.0, 0.0])),
        EdgeUse::new(right, Sense::Forward, line([1.0, 0.0], [0.0, 1.0])),
        EdgeUse::new(top, Sense::Reversed, line([0.0, 1.0], [1.0, 0.0])),
        EdgeUse::new(left, Sense::Reversed, line([0.0, 0.0], [0.0, 1.0])),
    ];
    let face = FaceRecord::new(
        surface.clone(),
        [outside, outside],
        vec![LoopRecord::new(uses)],
    );
    d.add_face(face).unwrap();
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (body, surface, nurbs)
}

#[test]
fn collapsed_side_nurbs_corner_patch_is_compact_fast_watertight_and_smooth() {
    use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
    for (label, side, jitter) in [
        ("VMax_exact", VMax, 0.0),
        ("VMin_exact", VMin, 0.0),
        ("UMax_exact", UMax, 0.0),
        ("UMin_exact", UMin, 0.0),
        ("VMax_jitter_1e-12", VMax, 1e-12),
    ] {
        let (body, surface, net) = three_sided_nurbs_patch(2.0, side, jitter);
        let spec = spec_display(&body, Some(0.25));
        let mut budget = Budget::new(20_000);
        let (m, st) = display_mesh(&body, &spec, &mut budget, &Stop::new()).unwrap();
        let met = analyze(&m, &surface, &net, &st);
        eprintln!(
            "  {label}: tris={} verts={} interior={} max_nrm={:.3}° p95={:.3}° min_ang={:.1}° sag={:.5} budget_used={}",
            met.tris,
            met.verts,
            met.interior_verts,
            met.max_normal_err_deg,
            met.p95_normal_err_deg,
            met.min_angle_deg,
            met.max_sag,
            budget.used(),
        );
        assert!(st.unmeshed.is_empty(), "{label}: {:?}", st.unmeshed);
        assert_eq!(met.open_interior_edges, 0, "{label}: {met:?}");
        assert_eq!(met.bad_boundary_edges, 0, "{label}: {met:?}");
        assert_eq!(met.zero_area_tris, 0, "{label}: {met:?}");
        assert_eq!(met.flipped_tris, 0, "{label}: {met:?}");
        assert!(met.tris < 600, "{label}: too many tris {met:?}");
        assert!(
            budget.used() <= 20_000,
            "{label}: spent too much budget ({})",
            budget.used()
        );
        assert!(
            met.max_normal_err_deg < 10.0,
            "{label}: normal spike detected {met:?}"
        );
        assert!(
            met.max_sag <= 0.05 + 1e-9,
            "{label}: sag over chord {met:?}"
        );
        // Verify exact smooth outward normal direction at every vertex (no 89-degree flip).
        for (tri, ns) in m.triangles().iter().zip(m.normals()) {
            for (&vi, &n) in tri.iter().zip(ns) {
                let p = m.positions()[vi as usize];
                let radial = Vec3::new(p.x, p.y, p.z).normalized().unwrap().as_vec();
                let dev_deg =
                    scx_num::fmath::acos(n.dot(radial).abs().clamp(0.0, 1.0)).to_degrees();
                assert!(
                    dev_deg < 10.0,
                    "{label}: vertex normal flip at {p:?}: dev={dev_deg:.2}° n={n:?}"
                );
            }
        }
    }
}

/// Point 15: a requested minimum angle on a straight smooth round must be met or reported in
/// `unshaped` (never silently dropped).
#[test]
fn straight_g2_unimodal_respects_requested_min_angle() {
    for (radius, length) in [(2.0, 36.0), (2.0, 400.0)] {
        let (sb, ss, sn) = straight_g2_unimodal(radius, length);
        let nb = Clamped::from_net(&sn).sheet_on(Surface::Nurbs(Arc::new(sn.clone())));
        for (label, body) in [("Procedural", &sb), ("Nurbs", &nb)] {
            for min_angle in [0.25, 0.4, 0.5] {
                let spec = spec_display(body, Some(min_angle));
                let (m, st) =
                    display_mesh(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
                let met = analyze(&m, &ss, &sn, &st);
                assert!(
                    met.unshaped > 0 || met.min_angle_deg >= min_angle.to_degrees() - 1e-2,
                    "{label} (L={length}, angle={min_angle}): sharpest={:.3}° unshaped={}",
                    met.min_angle_deg,
                    met.unshaped
                );
            }
        }
    }
}

/// Point 16: a curved smooth round and its NURBS spline copy must get the exact same mesh
/// (storage representation must not decide how a face is meshed).
#[test]
fn curved_g2_unimodal_procedural_and_nurbs_copy_match() {
    for (wall_r, fillet_r, sweep) in [(40.0, 1.0, 3.0), (10.0, 2.0, 1.5)] {
        let (cb, cs, cn) = curved_g2_unimodal(wall_r, fillet_r, sweep);
        let nb = Clamped::from_net(&cn).sheet_on(Surface::Nurbs(Arc::new(cn.clone())));
        let spec_c = spec_display(&cb, None);
        let spec_n = spec_display(&nb, None);
        let (mc, stc) = display_mesh(&cb, &spec_c, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let (mn, stn) = display_mesh(&nb, &spec_n, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let met_c = analyze(&mc, &cs, &cn, &stc);
        let met_n = analyze(&mn, &cs, &cn, &stn);
        assert_eq!(
            (met_c.verts, met_c.tris),
            (met_n.verts, met_n.tris),
            "wall_r={wall_r} r={fillet_r} sweep={sweep}: procedural={met_c:?} vs nurbs={met_n:?}"
        );
    }
}

/// Point 17b: at fine chord (0.002) with no angle/edge bound, collapsed-pole patches on all
/// four sides stay symmetric and avoid Cartesian-grid triangle bloat near the apex.
#[test]
fn collapsed_side_nurbs_fine_chord_is_compact_on_all_four_sides() {
    use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
    for side in [VMax, VMin, UMax, UMin] {
        let (body, _, _) = three_sided_nurbs_patch(2.0, side, 0.0);
        let spec = spec_for(&MeshTolerance::display(0.002), &body).unwrap();
        let (m, st) = display_mesh(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(st.unmeshed.is_empty(), "{side:?}: {:?}", st.unmeshed);
        assert!(
            m.triangles().len() <= 2_100,
            "{side:?} at chord 0.002: {} tris (too large vs adaptive polar mesher)",
            m.triangles().len()
        );
    }
}
