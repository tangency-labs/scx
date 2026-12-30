// Written for solidcorex. Apache-2.0.
//! Shaping to a smallest angle ([`TessSpec::with_min_angle`], the pin's `MeshSpec` and
//! `MESH_MIN_ANGLE`), held to truth: on a planar body, a cylinder and a NURBS face every
//! triangle's smallest angle in space is at least the angle asked (but at a boundary corner
//! sharper than it), the mesh stays closed and every triangle's points stay within the
//! face's stated bound of the surface (in closed form) and that bound within the chord; a
//! sliver of a face ends with its sharpest triangles named. Unshaped, nothing changes.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, tan};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{
    MAX_MESH_MIN_ANGLE, MESH_MIN_ANGLE, Mesh, PlanStats, ShapeLimit, TessError, TessRefusal,
    TessSpec, plan, tessellate,
};
use scx_testkit::bodies::made::{Span, cylinder, extrude, sphere};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::mesh as oracle;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

fn shaped(chord: f64, angle: f64) -> TessSpec {
    spec(chord).with_min_angle(angle).unwrap()
}

/// `mesh` as the display family draws it: a collapsed edge (its vertex twice) has no
/// polyline there (PF4707), so a certified mesh compares with a plan without them.
fn drawn(mut mesh: Mesh) -> Mesh {
    mesh.edges
        .retain(|line| !line.points.windows(2).all(|w| w[0] == w[1]));
    mesh
}

fn planned(body: &Brep, s: &TessSpec) -> (Mesh, PlanStats) {
    let (mesh, stats) = plan(body, s, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let whole = drawn(tessellate(body, s, &mut Budget::unlimited(), &Stop::new()).unwrap());
    assert_eq!(
        mesh, whole,
        "a plan with nothing left out is tessellate's mesh"
    );
    assert!(stats.unmeshed.is_empty(), "{stats:?}");
    (mesh, stats)
}

/// A prism over the polygon `pts`, 0 to `h` high.
fn prism(pts: &[Point2], h: f64) -> Brep {
    let d = Document::default();
    let ring = (0..pts.len())
        .map(|k| Segment::line(pts[k], pts[(k + 1) % pts.len()]))
        .collect();
    let r = Region::new(ring, vec![], d.resolution()).unwrap();
    extrude(&r, &at(), Span::new(mm(0.0), mm(h)), &d)
        .unwrap()
        .body
}

/// The angle in space at corner `k` of the triangle `p`.
fn corner(p: [Point3; 3], k: usize) -> f64 {
    let (o, u, v) = (p[k], p[(k + 1) % 3], p[(k + 2) % 3]);
    let (x, y) = (u - o, v - o);
    atan2(x.cross(y).length(), x.dot(y))
}

/// The smallest angle of each face's triangles, but a triangle sharpest at a corner between
/// two edge segments (the boundary's own corner, which shaping keeps).
fn sharpest(mesh: &Mesh) -> HashMap<FaceId, f64> {
    let mut boundary = HashSet::new();
    for line in &mesh.edges {
        for w in line.points.windows(2) {
            boundary.insert((w[0].min(w[1]), w[0].max(w[1])));
        }
    }
    let on = |a: u32, b: u32| boundary.contains(&(a.min(b), a.max(b)));
    let mut out: HashMap<FaceId, f64> = HashMap::new();
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let p = t.map(|i| mesh.positions[i as usize]);
        let (angle, k) = (0..3)
            .map(|k| (corner(p, k), k))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        if on(t[k], t[(k + 1) % 3]) && on(t[k], t[(k + 2) % 3]) {
            continue;
        }
        let e = out.entry(scx_tess::face_id(*f)).or_insert(f64::INFINITY);
        *e = e.min(angle);
    }
    out
}

/// The smallest angle of each face's triangles, every corner counted.
fn smallest(mesh: &Mesh) -> HashMap<FaceId, f64> {
    let mut out: HashMap<FaceId, f64> = HashMap::new();
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let p = t.map(|i| mesh.positions[i as usize]);
        let angle = (0..3).map(|k| corner(p, k)).fold(f64::INFINITY, f64::min);
        let e = out.entry(scx_tess::face_id(*f)).or_insert(f64::INFINITY);
        *e = e.min(angle);
    }
    out
}

/// The distance from `q` to a plane, cylinder or sphere, in closed form.
fn distance(surface: &Surface, q: Point3) -> f64 {
    let local = |f: &Frame| {
        let d = q - f.origin();
        (
            d.dot(f.x().as_vec()),
            d.dot(f.y().as_vec()),
            d.dot(f.z().as_vec()),
        )
    };
    match surface {
        Surface::Plane(s) => local(s.frame()).2.abs(),
        Surface::Cylinder(s) => {
            let (x, y, _) = local(s.frame());
            (sqrt(x * x + y * y) - s.radius().mm()).abs()
        }
        Surface::Sphere(s) => {
            let (x, y, z) = local(s.frame());
            (sqrt(x * x + y * y + z * z) - s.radius().mm()).abs()
        }
        _ => panic!("no closed form"),
    }
}

/// Points of triangle `abc` at fixed barycentric weights.
fn samples(a: Point3, b: Point3, c: Point3) -> Vec<Point3> {
    let w = [
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0],
        [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0],
        [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0],
    ];
    w.iter()
        .map(|[x, y, z]| {
            Point3::new(
                x * a.x + y * b.x + z * c.x,
                x * a.y + y * b.y + z * c.y,
                x * a.z + y * b.z + z * c.z,
            )
        })
        .collect()
}

/// Closed and outward (the T13 oracle, folds below `fold_cos`), every stated bound within
/// the chord, and every segment of every polyline a side of each face of its edge once.
fn closed_within(body: &Brep, mesh: &Mesh, chord: f64, fold_cos: f64) {
    let m = oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    };
    let limits = oracle::Limits {
        fold_cos,
        ..oracle::Limits::default()
    };
    let v = oracle::violations(&m, limits);
    assert!(v.is_empty(), "{v:?}");
    for (f, b) in &mesh.chord_bound {
        assert!(b.mm() <= chord * (1.0 + 1e-9), "{f:?} bound {b:?}");
    }
    let mut sides: HashMap<(u32, u32), Vec<FaceId>> = HashMap::new();
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        for k in 0..3 {
            let (x, y) = (t[k], t[(k + 1) % 3]);
            sides
                .entry((x.min(y), x.max(y)))
                .or_default()
                .push(scx_tess::face_id(*f));
        }
    }
    for line in &mesh.edges {
        let mut faces: Vec<FaceId> = body
            .edge(scx_tess::edge_id(line.edge))
            .unwrap()
            .uses()
            .map(|u| u.face().id())
            .collect();
        faces.sort_unstable();
        // A pole's edge is one point, on no triangle's side.
        for w in line.points.windows(2).filter(|w| w[0] != w[1]) {
            let mut on = sides[&(w[0].min(w[1]), w[0].max(w[1]))].clone();
            on.sort_unstable();
            assert_eq!(on, faces, "segment {w:?} of {:?}", line.edge);
        }
    }
}

/// Every triangle's points within its face's stated bound of the surface, in closed form.
fn on_surfaces(body: &Brep, mesh: &Mesh) {
    let bound: HashMap<FaceId, f64> = mesh
        .chord_bound
        .iter()
        .map(|&(f, b)| (scx_tess::face_id(f), b.mm()))
        .collect();
    let scale = 1e-9 * 100.0;
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let surface = body.face(scx_tess::face_id(*f)).unwrap().surface();
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        for q in [a, b, c] {
            assert!(
                distance(surface, q) <= scale,
                "{f:?}: a vertex off its surface"
            );
        }
        for q in samples(a, b, c) {
            let d = distance(surface, q);
            assert!(
                d <= bound[&scx_tess::face_id(*f)] + scale,
                "{f:?}: {d} past {}",
                bound[&scx_tess::face_id(*f)]
            );
        }
    }
}

#[test]
fn a_smallest_angle_out_of_range_is_refused() {
    for a in [
        0.0,
        -0.1,
        f64::NAN,
        MAX_MESH_MIN_ANGLE * 1.001,
        f64::INFINITY,
    ] {
        assert!(
            matches!(
                spec(0.01).with_min_angle(a),
                Err(TessError::Refused(TessRefusal::MinAngle { .. }))
            ),
            "{a}"
        );
    }
    let s = spec(0.01).with_min_angle(MAX_MESH_MIN_ANGLE).unwrap();
    assert_eq!(s.min_angle(), Some(MAX_MESH_MIN_ANGLE));
    assert!((MESH_MIN_ANGLE.to_degrees() - 25.0).abs() < 1e-12);
}

/// A long thin box: unshaped, each face is two slivers of its four corners; shaped, every
/// triangle holds the angle, its long edges cut where the slivers' circumcentres crowd them.
#[test]
fn a_planar_body_holds_the_smallest_angle() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let body = prism(&[q(0.0, 0.0), q(20.0, 0.0), q(20.0, 1.0), q(0.0, 1.0)], 1.5);
    let flat = tessellate(&body, &spec(0.01), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let before = sharpest(&flat)
        .values()
        .copied()
        .fold(f64::INFINITY, f64::min);
    assert!(before < 0.1, "the unshaped box has slivers: {before}");
    for angle in [MESH_MIN_ANGLE, MAX_MESH_MIN_ANGLE] {
        let (mesh, stats) = planned(&body, &shaped(0.01, angle));
        assert!(stats.unshaped.is_empty(), "{stats:?}");
        for (f, a) in sharpest(&mesh) {
            assert!(
                a >= angle * (1.0 - 1e-9),
                "{f:?}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, 0.01, -0.99);
        on_surfaces(&body, &mesh);
        assert!(
            mesh.edges.iter().any(|l| l.points.len() > 2),
            "an edge was cut"
        );
    }
}

/// A tall cylinder: its wall, strips between the rims' samples, is shaped on the surface;
/// its seam is cut; its caps take inner points. The chord still holds on every triangle.
#[test]
fn a_cylinder_holds_the_smallest_angle_and_the_chord() {
    let d = Document::default();
    let body = cylinder(&at(), mm(5.0), mm(20.0), &d).unwrap().body;
    for chord in [0.05, 0.005] {
        let (mesh, stats) = planned(&body, &shaped(chord, MESH_MIN_ANGLE));
        assert!(stats.unshaped.is_empty(), "{chord}: {stats:?}");
        for (f, a) in sharpest(&mesh) {
            assert!(
                a >= MESH_MIN_ANGLE * (1.0 - 1e-9),
                "{chord} {f:?}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, chord, -0.99);
        on_surfaces(&body, &mesh);
    }
}

/// A sphere of radius 10, its poles included, at the pin's settings (chord 0.01, sides at most
/// 2, 25 degrees): each pole is its cap's fan and the rest is shaped in space, so nothing is
/// left sharper than asked, where the pin holds 20 degrees anywhere (the pin's
/// `a_sphere_on_the_mesh_path_keeps_its_angle_at_its_poles`).
#[test]
fn a_sphere_keeps_its_angle_at_its_poles() {
    let d = Document::default();
    let body = sphere(&at(), mm(10.0), &d).unwrap().body;
    for chord in [0.05, 0.01] {
        let s = shaped(chord, MESH_MIN_ANGLE)
            .with_edge_length(mm(2.0))
            .unwrap();
        let (mesh, stats) = planned(&body, &s);
        assert!(stats.unshaped.is_empty(), "{chord}: {stats:?}");
        for (f, a) in sharpest(&mesh) {
            assert!(
                a >= MESH_MIN_ANGLE * (1.0 - 1e-9),
                "{chord} {f:?}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, chord, -0.99);
        on_surfaces(&body, &mesh);
    }
}

/// #2729: widely spaced rows near the tip let shaping put four triangles on
/// a seam segment. Mesh each chord independently, with the pole at either end.
#[test]
fn a_slender_cone_closes_at_the_apex_even_at_a_coarse_chord() {
    check_slender_cone(at(), false, Budget::unlimited);
    let turned = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(3.0, 4.0, 0.0)).unwrap();
    check_slender_cone(turned, true, Budget::unlimited);
}

/// Move the seam without reversing the cone. A finite grant also covers
/// the adaptive rows and refinement of the base.
#[test]
fn a_slender_cone_with_a_turned_seam_fits_a_finite_budget() {
    let turned = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(1.0, 1.0, 0.0)).unwrap();
    check_slender_cone(turned, false, || Budget::new(2_000_000));
}

fn check_slender_cone(frame: Frame, reversed: bool, budget: impl Fn() -> Budget) {
    use scx_num::cert::Proofs;
    use scx_testkit::bodies::made::cone;

    let d = Document::default();
    let (radii, apex) = if reversed {
        ([mm(0.), mm(10.)], 0.)
    } else {
        ([mm(10.), mm(0.)], 60.)
    };
    let body = cone(&frame, radii, mm(60.0), &d).unwrap().body;
    for chord in [1.0, 0.5, 0.1] {
        let spec = shaped(chord, MESH_MIN_ANGLE)
            .with_edge_length(mm(1.5))
            .unwrap();
        let (plan, stats) =
            scx_tess::display_plan(&body, &spec, Proofs::Sample, &mut budget(), &Stop::new())
                .unwrap();
        assert!(
            plan.is_whole() && stats.over_chord.is_empty(),
            "{chord}: {stats:?}"
        );
        assert!(stats.unshaped.is_empty(), "{chord}: {:?}", stats.unshaped);
        let mesh = plan.mesh();
        closed_within(&body, mesh, chord, -0.99);
        let mut turn = 0.0;
        let mut fan = 0;
        for (t, face) in mesh.triangles.iter().zip(&mesh.face_of) {
            let p = t.map(|i| mesh.positions[i as usize]);
            for k in 0..3 {
                let side = p[k].distance(p[(k + 1) % 3]);
                assert!(side <= 1.5, "{chord}: side {side}");
                // At the pole even opposite rulings meet at only 2 atan(1/6).
                // Check the fan spans one turn and enforce the requested
                // angle at every other corner, even in the fan itself.
                if p[k] == Point3::new(0.0, 0.0, apex) {
                    fan += 1;
                    let angle = corner(p, k);
                    assert!(angle > 0.0 && angle <= 2.0 * atan2(1.0, 6.0));
                    let a = p[(k + 1) % 3] - p[k];
                    let b = p[(k + 2) % 3] - p[k];
                    turn += atan2(a.cross(b).z.abs(), a.x * b.x + a.y * b.y);
                } else {
                    assert!(corner(p, k) >= MESH_MIN_ANGLE, "{chord}: {p:?}");
                }
            }
            if matches!(
                body.face(scx_tess::face_id(*face)).unwrap().surface(),
                Surface::Cone(_)
            ) {
                for q in samples(p[0], p[1], p[2]) {
                    // Distance to the meridian line 6 rho = |z - apex|.
                    let gap =
                        (6.0 * sqrt(q.x * q.x + q.y * q.y) - (q.z - apex).abs()).abs() / sqrt(37.0);
                    assert!(gap <= chord, "{chord}: distance from cone {gap}");
                }
            }
        }
        assert!(fan >= 3, "{chord}: {fan} triangles at the apex");
        assert!(
            (turn - core::f64::consts::TAU).abs() < 1e-12,
            "{chord}: {turn}"
        );
    }
}

/// Shaping cuts a thin cone's seam near its apex round after round. Its rows do not follow the
/// cuts there: 17,000 triangles came of it on the shorter cone, in place of under 2,000.
#[test]
fn a_thin_cones_rows_do_not_follow_its_seam_to_the_apex() {
    use scx_num::cert::Proofs;
    use scx_testkit::bodies::made::cone;

    let d = Document::default();
    for height in [30.0, 100.0] {
        let body = cone(&at(), [mm(1.0), mm(0.0)], mm(height), &d)
            .unwrap()
            .body;
        let spec = shaped(0.2, MESH_MIN_ANGLE)
            .with_edge_length(mm(1.0))
            .unwrap();
        let mut budget = Budget::new(1_000_000);
        let (plan, stats) =
            scx_tess::display_plan(&body, &spec, Proofs::Sample, &mut budget, &Stop::new())
                .unwrap_or_else(|e| panic!("{height}: {e:?}"));
        assert!(
            plan.is_whole() && stats.over_chord.is_empty(),
            "{height}: {stats:?}"
        );
        let mesh = plan.mesh();
        closed_within(&body, mesh, 0.2, -1.0);
        assert!(
            mesh.triangles.len() < 6_000,
            "{height}: {}",
            mesh.triangles.len()
        );
    }
}

/// The longest side of a flat face's triangle, and how many triangles the flat faces have.
fn flat_sides(body: &Brep, mesh: &Mesh) -> (f64, usize) {
    let (mut longest, mut count) = (0.0_f64, 0);
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let face = body.face(scx_tess::face_id(*f)).unwrap();
        if matches!(face.surface(), Surface::Plane(_)) {
            let p = t.map(|i| mesh.positions[i as usize]);
            count += 1;
            for k in 0..3 {
                longest = longest.max(p[k].distance(p[(k + 1) % 3]));
            }
        }
    }
    (longest, count)
}

/// Bodies with flat faces of many outlines, and the volume of each.
fn flat_faced() -> Vec<(&'static str, Brep, f64)> {
    use scx_testkit::bodies::made::{Hole, block, cone, plate};
    let d = Document::default();
    let q = |x: f64, y: f64| Point2::new(x, y);
    let hole = |x, y, radius| Hole {
        centre: [x, y],
        radius,
    };
    let holes = [
        hole(5.0, 5.0, 3.0),
        hole(14.0, 5.0, 0.4),
        hole(9.5, 5.0, 1.0),
    ];
    let gone = PI * (9.0 + 0.16 + 1.0);
    let plate = plate(&at(), [20.0, 10.0], mm(2.0), &holes, &d).unwrap();
    let corner = [
        q(0., 0.),
        q(12., 0.),
        q(12., 3.),
        q(3., 3.),
        q(3., 9.),
        q(0., 9.),
    ];
    vec![
        (
            "block",
            block(&at(), [mm(9.0), mm(4.0), mm(2.0)], &d).unwrap().body,
            72.0,
        ),
        (
            "cylinder",
            cylinder(&at(), mm(10.0), mm(20.0), &d).unwrap().body,
            2000.0 * PI,
        ),
        (
            "frustum",
            cone(&at(), [mm(10.0), mm(5.0)], mm(20.0), &d).unwrap().body,
            PI * 20.0 / 3.0 * 175.0,
        ),
        ("holes", plate.body, 2.0 * (200.0 - gone)),
        ("corner", prism(&corner, 1.0), 54.0),
        // Narrower than two rows, and than one.
        (
            "strip",
            prism(&[q(0., 0.), q(12., 0.), q(12., 0.9), q(0., 0.9)], 0.2),
            2.16,
        ),
        (
            "leaning strip",
            prism(&[q(0., 0.), q(12., 5.), q(12., 5.3), q(0., 0.3)], 0.3),
            1.08,
        ),
    ]
}

/// #2729: a side asked holds the flat faces of a shaped mesh as it does the round ones, whatever
/// face is beside them. Compact flat faces, and those of a mesh not shaped, keep the triangles
/// of their boundary.
#[test]
fn a_shaped_meshs_flat_faces_hold_the_edge_length() {
    for (name, body, exact) in flat_faced() {
        for side in [1.5, 0.35] {
            let s = shaped(0.05, MESH_MIN_ANGLE)
                .with_edge_length(mm(side))
                .unwrap();
            let (mesh, stats) = planned(&body, &s);
            let (longest, count) = flat_sides(&body, &mesh);
            assert!(longest <= side * (1.0 + 1e-9), "{name} {side}: {longest}");
            assert!(stats.unshaped.is_empty(), "{name} {side}: {stats:?}");
            closed_within(&body, &mesh, 0.05, -0.99);
            let m = oracle::Mesh {
                vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
                triangles: mesh.triangles.clone(),
            };
            let gap = oracle::volume_gap(&m, exact, oracle::chord_bound(0.05, m.area()));
            assert!(gap.holds(), "{name} {side}: {gap:?}");
            let compact = s.clone().with_faces(scx_tess::FaceModes {
                planar: scx_tess::PlanarFaces::Compact,
                ..Default::default()
            });
            assert!(flat_sides(&body, &planned(&body, &compact).0).1 < count);
        }
    }
}

/// A flat face of many times the points the budget has ends as exhausted.
#[test]
fn a_wide_flat_face_with_a_short_side_ends_with_its_budget() {
    let d = Document::default();
    let body = scx_testkit::bodies::made::block(&at(), [mm(1e3), mm(1e3), mm(0.5)], &d)
        .unwrap()
        .body;
    let s = shaped(0.05, MESH_MIN_ANGLE)
        .with_edge_length(mm(0.5))
        .unwrap();
    let mut budget = Budget::new(300_000);
    let e = plan(&body, &s, &mut budget, &Stop::new()).unwrap_err();
    assert!(matches!(e, TessError::Exhausted { .. }), "{e:?}");
}

const H: f64 = 0.4;
const U: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
const CU: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
const V: [f64; 7] = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
const CV: [f64; 4] = [0.0, 1.0, 0.8, 0.0];

fn greville(knots: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let s = |t: f64| lo + t * (hi - lo);
    (0..knots.len() - 3)
        .map(|i| s(0.5 * (knots[i + 1] + knots[i + 2])))
        .collect()
}

/// The seed-0 block with its top a C1 degree-2 NURBS bump (as `tests/nurbs.rs`), and the
/// top's id.
fn bumped() -> (Brep, FaceId) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let flat = rec.surface.clone();
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let n: Vec3 = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap()
        .into();
    let xu = greville(&U, uv.x_min(), uv.x_max());
    let xv = greville(&V, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (H * CU[i] * CV[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(2, scale(&U, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(2, scale(&V, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

/// The NURBS top is shaped in its scaled `uv` and judged in space; the volume stays within
/// the chord times the area of the exact one.
#[test]
fn a_nurbs_face_holds_the_smallest_angle_and_the_chord() {
    let (body, top) = bumped();
    let acc = RelAccuracy::new(1e-10).unwrap();
    let vol = volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let ar = scx_mass::area(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    for chord in [0.05, 0.005] {
        let (mesh, stats) = planned(&body, &shaped(chord, MESH_MIN_ANGLE));
        assert!(stats.unshaped.is_empty(), "{chord}: {stats:?}");
        let least = sharpest(&mesh);
        assert!(least.contains_key(&top));
        for (f, a) in least {
            assert!(
                a >= MESH_MIN_ANGLE * (1.0 - 1e-9),
                "{chord} {f:?}: {} degrees",
                a.to_degrees()
            );
        }
        closed_within(&body, &mesh, chord, -0.99);
        let m = oracle::Mesh {
            vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: mesh.triangles.clone(),
        };
        let gap = oracle::volume_gap(&m, vol, oracle::chord_bound(chord, ar));
        assert!(gap.holds(), "{chord}: {gap:?}");
    }
}

/// A prism over a 2° wedge: its tip cannot be shaped (every point it adds makes another
/// sliver nearer the corner), so shaping ends at its bounds with the faces short of the
/// angle named, the mesh closed and within the chord, the same twice.
#[test]
fn shaping_a_sliver_ends() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let tip = 2f64.to_radians();
    let body = prism(&[q(0.0, 0.0), q(10.0, 0.0), q(10.0, 10.0 * tan(tip))], 1.0);
    let s = shaped(0.01, MESH_MIN_ANGLE);
    let (mesh, stats) = planned(&body, &s);
    // The body's own edge at the tip turns 178 degrees: no fold is asked of the oracle there.
    closed_within(&body, &mesh, 0.01, -1.0);
    on_surfaces(&body, &mesh);
    for u in &stats.unshaped {
        assert!(u.angle > 0.0 && u.angle < MESH_MIN_ANGLE, "{u:?}");
    }
    // The angle named is the face's sharpest triangle, its boundary's own corners counted
    // (the pin's `smallest_angle`); a corner sharper than the angle is named as such.
    let all = smallest(&mesh);
    for u in &stats.unshaped {
        assert!(
            (all[&scx_tess::face_id(u.face)] - u.angle).abs() < 1e-9,
            "{u:?} {all:?}"
        );
        // A corner sharper than every other angle is named; one as sharp as another angle,
        // which shaping left for its own reason too, may be named beside it (the pin's limits,
        // each reason a triangle stayed for).
        let f = scx_tess::face_id(u.face);
        if all[&f] < sharpest(&mesh)[&f] {
            assert!(u.limits.contains(&ShapeLimit::Corner), "{u:?}");
        }
    }
    let least = sharpest(&mesh);
    for (f, a) in &least {
        let named = stats
            .unshaped
            .iter()
            .any(|u| u.face == scx_tess::face_index(*f));
        assert!(named || *a >= MESH_MIN_ANGLE * (1.0 - 1e-9), "{f:?}: {a}");
    }
    // The tip's faces: its 2 degree corner stays, and near the tip the face is narrower than
    // the chord, so the edge cuts that would widen the triangles there are not asked (the pin's
    // narrow rule, `ShapeLimit::Narrow`) instead of being asked until the cut rounds run out
    // (`Rounds`, before the rule held on planar faces): a cut there only halves the edge toward
    // a sliver no wider than before, so Narrow is the true reason it stops.
    let tips: Vec<_> = stats
        .unshaped
        .iter()
        .filter(|u| u.limits.contains(&ShapeLimit::Corner))
        .collect();
    assert_eq!(tips.len(), 2, "{:?}", stats.unshaped);
    for u in &tips {
        assert!((u.angle - tip).abs() < 1e-9, "{u:?}");
        assert_eq!(u.limits, [ShapeLimit::Narrow, ShapeLimit::Corner], "{u:?}");
    }
    assert_eq!(planned(&body, &s).0, mesh);
}

/// With no smallest angle a mesh is the unshaped one: shaping adds no work to it.
#[test]
fn unshaped_specs_mesh_as_before() {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let body = prism(&[q(0.0, 0.0), q(20.0, 0.0), q(20.0, 1.0), q(0.0, 1.0)], 1.5);
    let (mesh, stats) = planned(&body, &spec(0.01));
    assert!(stats.unshaped.is_empty());
    // Each planar face is its boundary's triangulation: no inner point, no edge cut.
    let edge_points: usize = mesh.edges.iter().map(|l| l.points.len() - 2).sum();
    assert_eq!(mesh.positions.len(), 8 + edge_points);
    assert_eq!(mesh.triangles.len(), 12);
}

/// A half-annulus 1e-4 mm wide and 1 mm high, shaped at a chord of 0.01: its caps and end walls
/// are narrower than the chord everywhere, so the pin's narrow rule (#17669) leaves their
/// slivers uncut and names them Narrow, held against the spec's chord on planar faces as on
/// curved ones; the cylinder walls are shaped. Before the rule held there, the cuts halved the
/// arcs toward the sliver's width round after round.
#[test]
fn a_half_annulus_narrower_than_the_chord_is_named_narrow() {
    use scx_num::frame::Sense;
    let p = |x: f64, y: f64| Point2::new(x, y);
    let (r, w) = (1.0, 1e-4);
    let d = Document::default();
    let ring = vec![
        Segment::line(p(r, 0.0), p(r + w, 0.0)),
        Segment::arc(p(0.0, 0.0), p(r + w, 0.0), p(-r - w, 0.0), Sense::Forward),
        Segment::line(p(-r - w, 0.0), p(-r, 0.0)),
        Segment::arc(p(0.0, 0.0), p(-r, 0.0), p(r, 0.0), Sense::Reversed),
    ];
    let reg = Region::new(ring, vec![], d.resolution()).unwrap();
    let body = extrude(&reg, &at(), Span::new(mm(0.0), mm(1.0)), &d)
        .unwrap()
        .body;
    let s = shaped(0.01, MESH_MIN_ANGLE);
    let (mesh, stats) = planned(&body, &s);
    closed_within(&body, &mesh, 0.01, -0.99);
    on_surfaces(&body, &mesh);
    let planes: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let named: Vec<FaceId> = stats
        .unshaped
        .iter()
        .map(|u| scx_tess::face_id(u.face))
        .collect();
    assert_eq!(named, planes, "{:?}", stats.unshaped);
    for u in &stats.unshaped {
        assert_eq!(u.limits, [ShapeLimit::Narrow], "{u:?}");
    }
    // Bounded: well inside the budget the tests give a body this size.
    let mut budget = Budget::new(200_000);
    let again = tessellate(&body, &s, &mut budget, &Stop::new()).unwrap();
    assert_eq!(again, mesh);
}

/// A sheet of one NURBS face, cubic along `u` (a quarter of a lobe, 20 mm across) and straight
/// along `v` (15 mm high), its four sides the net's boundary rows.
fn wall() -> Brep {
    use scx_brep::{
        Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::NurbsCurve;
    let lobe = [[20.0, 0.0], [20.0, 11.0], [11.0, 20.0], [0.0, 20.0]];
    let h = 15.0;
    let row = |z: f64| lobe.map(|[x, y]| Point3::new(x, y, z));
    let cubic = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let linear = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for p in row(0.0) {
        pts.push([p.x, p.y, 0.0]);
        pts.push([p.x, p.y, h]);
    }
    let surface = NurbsSurface::new(cubic(), linear(), Net::new(4, 2, pts).unwrap(), None).unwrap();
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let (lo, hi) = (row(0.0), row(h));
    let [c00, c10, c11, c01] =
        [lo[0], lo[3], hi[3], hi[0]].map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let along_u = |z: f64| {
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(cubic(), row(z).map(|p| [p.x, p.y, p.z]).to_vec(), None).unwrap(),
        ))
    };
    let along_v = |k: usize| {
        let pts = vec![row(0.0)[k], row(h)[k]]
            .into_iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(linear(), pts, None).unwrap()))
    };
    let mut side = |curve: Curve, ends| {
        let shape = EdgeShape::Curve {
            curve,
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let bottom = side(along_u(0.0), [c00, c10]);
    let right = side(along_v(3), [c10, c11]);
    let top = side(along_u(h), [c01, c11]);
    let left = side(along_v(0), [c00, c01]);
    let line = |o: [f64; 2], dir: [f64; 2]| UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::new(Point2::new(o[0], o[1]), Vec2::new(dir[0], dir[1])).unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let uses = vec![
        EdgeUse::new(bottom, fw, line([0.0, 0.0], [1.0, 0.0])),
        EdgeUse::new(right, fw, line([1.0, 0.0], [0.0, 1.0])),
        EdgeUse::new(top, rv, line([0.0, 1.0], [1.0, 0.0])),
        EdgeUse::new(left, rv, line([0.0, 0.0], [0.0, 1.0])),
    ];
    let face = FaceRecord::new(
        Surface::Nurbs(Arc::new(surface)),
        [outside, outside],
        vec![LoopRecord::new(uses)],
    );
    d.add_face(face).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A NURBS wall straight along its height, whose lattice is drawn at an aspect (PF1805, long
/// along the straight `v`): in the face's frame a segment of its curved sides is long and a
/// triangle on it low, so its circumcentre in space, carried there, sat inside the segment's
/// diametral circle, and the segment was cut every cut round, the triangles on it no less
/// sharp (PF2395: work doubling a round, past any budget). The ball is read in space, as the
/// angle is: the wall is meshed in bounded work, what is left sharper named, the same twice.
#[test]
fn a_wall_drawn_at_an_aspect_is_shaped_in_bounded_work() {
    let body = wall();
    let chord = 0.01;
    let s = shaped(chord, MESH_MIN_ANGLE);
    let mut budget = Budget::new(20_000_000);
    let (mesh, stats) = plan(&body, &s, &mut budget, &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{stats:?}");
    for u in &stats.unshaped {
        assert!(u.angle > 0.0 && u.angle < MESH_MIN_ANGLE, "{u:?}");
    }
    // On the cuts in `uv` it ran past 2e7.
    assert!(budget.used() < 2_000_000, "{}", budget.used());
    assert_eq!(planned(&body, &s).0, mesh);
}
