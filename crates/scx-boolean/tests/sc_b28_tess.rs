// Written for solidcorex. Apache-2.0.
//! SolidCraft's mesh tests on boolean results (batch B28 of row PF3018), restated on scx's
//! boolean and [`plan`]: each test names the SolidCraft test it carries in its doc comment,
//! with its path at SolidCraft's `origin/main` (`crates/kernel-solidcore/src/...`).
//! SolidCraft's `Body::mesh(&MeshTolerance)` is [`plan`] under [`spec_for`]; its export mesh
//! (`MeshSpec::chord`) the same chord shaped to [`MESH_MIN_ANGLE`]. The truths are closed
//! forms, exact counts, the Full check and a closed mesh.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_4, PI};
use scx_num::fmath;
use std::collections::{HashMap, HashSet};

use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MESH_MIN_ANGLE, Mesh, MeshTolerance, PlanStats, TessSpec, plan, spec_for};
use scx_testkit::bodies::made::{Segment, sphere};

use crate::sc::{clean, cuboid, frame, mm, p, prism, rod, run, solids, try_run, volume};

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(
        &frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(r),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn xy() -> scx_num::frame::Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// [`plan`] of `body` under `spec`, with nothing left out.
fn mesh_with(body: &Brep, spec: &TessSpec) -> (Mesh, PlanStats) {
    let (m, stats) = plan(body, spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    (m, stats)
}

/// SolidCraft's `Body::mesh(&MeshTolerance::chord(chord))`.
fn mesh(body: &Brep, chord: f64) -> Mesh {
    mesh_with(body, &spec_for(&MeshTolerance::chord(chord), body).unwrap()).0
}

/// SolidCraft's export mesh at `chord`: shaped to the export's smallest angle.
fn export(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT)
        .unwrap()
        .with_min_angle(MESH_MIN_ANGLE)
        .unwrap()
}

/// Triangle sides with no side running the other way between the same two points, the points
/// within `q` taken as one: 0 for a closed mesh.
fn open_sides(m: &Mesh, q: f64) -> usize {
    let key = |i: u32| {
        let p = m.positions[i as usize];
        [p.x, p.y, p.z].map(|c| (c / q).round() as i64)
    };
    let mut sides: HashMap<([i64; 3], [i64; 3]), u32> = HashMap::new();
    for t in &m.triangles {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *sides.entry((key(a), key(b))).or_default() += 1;
        }
    }
    sides
        .keys()
        .filter(|(a, b)| !sides.contains_key(&(*b, *a)))
        .count()
}

fn corners(m: &Mesh, t: &[u32; 3]) -> [Point3; 3] {
    t.map(|i| m.positions[i as usize])
}

/// The volume and the area the triangles enclose.
fn measure(m: &Mesh) -> (f64, f64) {
    m.triangles.iter().fold((0.0, 0.0), |(v, s), t| {
        let [a, b, c] = corners(m, t).map(|q| q - Point3::ORIGIN);
        (
            v + a.dot(b.cross(c)) / 6.0,
            s + (b - a).cross(c - a).length() / 2.0,
        )
    })
}

fn faces_drawn(m: &Mesh) -> usize {
    m.face_of.iter().copied().collect::<HashSet<_>>().len()
}

/// SolidCraft's `a_ring_touching_itself_at_a_vertex_meshes_strictly`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`): a disc of radius 20, 5 thick, with a
/// boss of radius 10 standing on it tangent inside its rim. The disc's top is a ring whose
/// inner circle touches the outer one at a vertex; it meshes strictly (no face meshed
/// leniently) to its area, 300 pi.
#[test]
fn a_ring_touching_itself_at_a_vertex_meshes_strictly() {
    let disc = prism(
        vec![Segment::circle(p(0.0, 0.0), 20.0, Sense::Forward)],
        vec![],
        &xy(),
        0.0,
        5.0,
    );
    let boss = prism(
        vec![Segment::circle(p(10.0, 0.0), 10.0, Sense::Forward)],
        vec![],
        &xy(),
        5.0,
        15.0,
    );
    let stepped = run(&disc, &boss, BooleanOp::Union);
    clean(&stepped, 1, "stepped");
    let (m, stats) = mesh_with(
        &stepped,
        &spec_for(&MeshTolerance::chord(1e-4), &stepped).unwrap(),
    );
    assert!(stats.lenient.is_empty(), "{:?}", stats.lenient);
    assert_eq!(open_sides(&m, 1e-7), 0);
    let mut ring = HashMap::new();
    for (k, t) in m.triangles.iter().enumerate() {
        let c = corners(&m, t);
        if c.iter().all(|q| (q.z - 5.0).abs() < 1e-9) {
            *ring.entry(m.face_of[k]).or_insert(0.0) +=
                (c[1] - c[0]).cross(c[2] - c[0]).length() / 2.0;
        }
    }
    assert_eq!(ring.len(), 1, "one face at z = 5");
    let area = ring.into_values().sum::<f64>();
    assert!((area - 300.0 * PI).abs() < 0.05, "ring area {area}");
}

/// SolidCraft's `a_small_sphere_void_in_a_large_block_meshes`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`): a sealed void of radius 2 in a 60 mm
/// block, at a hundredth of the body's size: the sphere (one face, its seam its only edge) is
/// meshed, the mesh is closed and encloses the block less the ball to within the chord bound.
#[test]
fn a_small_sphere_void_in_a_large_block_meshes() {
    let block = cuboid([-30.0, -30.0, 0.0], [30.0, 30.0, 60.0]);
    let hollow = run(&block, &ball([0.0, 0.0, 30.0], 2.0), BooleanOp::Subtract);
    clean(&hollow, 1, "hollow");
    let tol = scx_tess::extent(&hollow) * 0.01;
    let m = mesh(&hollow, tol);
    assert_eq!(faces_drawn(&m), hollow.faces().count());
    assert_eq!(open_sides(&m, 1e-6), 0);
    let (v, a) = measure(&m);
    let exact = 216_000.0 - 4.0 / 3.0 * PI * 8.0;
    assert!((v - exact).abs() <= a * tol, "{v} vs {exact}");
}

/// SolidCraft's `a_sphere_meeting_a_plate_at_a_shallow_angle_exports_without_needles_or_folds`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`, #14915): a sphere of radius 20 sunk
/// 0.1 into a 60 x 60 x 10 plate meets its top at about 5.7 degrees. Its export mesh at chords
/// 0.085, 0.098 and 0.110 has no face meshed leniently, is closed, encloses the body's volume
/// (60·60·10 + 4/3·π·20³ less the 0.1 cap, π·0.1²·(60 − 0.1)/3) to within its area times the
/// chord, has no angle under 20 degrees and no triangle facing into the material.
#[test]
fn a_sphere_meeting_a_plate_at_a_shallow_angle_exports_without_needles_or_folds() {
    let plate = cuboid([-30.0, -30.0, -10.0], [30.0, 30.0, 0.0]);
    let center = Point3::new(0.0, 0.0, 19.9);
    let part = run(&plate, &ball([0.0, 0.0, 19.9], 20.0), BooleanOp::Union);
    clean(&part, 1, "part");
    let exact = 36_000.0 + 4.0 / 3.0 * PI * 8000.0 - PI * 0.01 * 59.9 / 3.0;
    assert!((volume(&part) - exact).abs() < 0.01);
    for chord in [0.085, 0.098, 0.110] {
        let (m, stats) = mesh_with(&part, &export(chord));
        assert!(stats.lenient.is_empty(), "{chord}: {:?}", stats.lenient);
        assert_eq!(open_sides(&m, 1e-7), 0, "{chord}");
        let (v, a) = measure(&m);
        assert!(
            (v - exact).abs() <= a * chord,
            "{chord}: volume {v} vs {exact}"
        );
        let mut smallest = 180f64;
        for t in &m.triangles {
            let [a, b, c] = corners(&m, t);
            let corner = |p: Point3, q: Point3, r: Point3| {
                fmath::acos(
                    ((q - p).dot(r - p) / ((q - p).length() * (r - p).length())).clamp(-1.0, 1.0),
                )
                .to_degrees()
            };
            smallest = smallest
                .min(corner(a, b, c))
                .min(corner(b, c, a))
                .min(corner(c, a, b));
            let n = (b - a).cross(c - a);
            let mid = Point3::new(
                (a.x + b.x + c.x) / 3.0,
                (a.y + b.y + c.y) / 3.0,
                (a.z + b.z + c.z) / 3.0,
            );
            // Up on the plate's top, down on its bottom, out of the sphere above the plate, out
            // of the box on its sides.
            let out = if [a, b, c].iter().all(|q| q.z.abs() < 1e-6) {
                Vec3::new(0.0, 0.0, 1.0)
            } else if [a, b, c].iter().all(|q| (q.z + 10.0).abs() < 1e-6) {
                Vec3::new(0.0, 0.0, -1.0)
            } else if mid.z > 0.05 {
                mid - center
            } else {
                Vec3::new(mid.x, mid.y, 0.0)
            };
            assert!(n.dot(out) > 0.0, "{chord}: folded facet {a:?} {b:?} {c:?}");
        }
        assert!(
            smallest > 20.0,
            "{chord}: a needle of {smallest:.3} degrees"
        );
    }
}

/// SolidCraft's `material_changes_preserve_only_unchanged_planar_support_certificates`
/// (`crates/kernel-solidcore/src/face_source_tests.rs`), its geometry: a 10 mm cube less a box
/// from x = 5 on is 500 mm³ (its mesh's volume, the flat faces exact), with six flat faces: five
/// on the cube's own planes and one new wall facing +x at x = 5. SolidCraft's face-source
/// certificates are its own: not restated.
#[test]
fn a_cube_cut_in_half_keeps_five_planes_and_gains_one() {
    let cube = cuboid([0.0; 3], [10.0; 3]);
    let cut = run(
        &cube,
        &cuboid([5.0, -1.0, -1.0], [11.0, 11.0, 11.0]),
        BooleanOp::Subtract,
    );
    clean(&cut, 1, "cut");
    let m = mesh(&cut, 1e-4);
    assert!((measure(&m).0 - 500.0).abs() < 1e-8);
    let mut normals: HashMap<_, (Vec3, Point3)> = HashMap::new();
    for (k, t) in m.triangles.iter().enumerate() {
        normals
            .entry(m.face_of[k])
            .or_insert((m.normals[k][0], m.positions[t[0] as usize]));
    }
    assert_eq!(normals.len(), 6);
    let (mut kept, mut new_wall) = (0, 0);
    for (n, q) in normals.values() {
        if n.x > 0.9 {
            assert!((q.x - 5.0).abs() < 1e-10);
            new_wall += 1;
        } else {
            // On one of the cube's planes: -x at 0, ±y and ±z at 0 or 10.
            let h = n.x * q.x + n.y * q.y + n.z * q.z;
            let on = (n.x + 1.0).abs() < 1e-10 && h.abs() < 1e-10
                || [n.y, n.z].iter().any(|c| (c.abs() - 1.0).abs() < 1e-10)
                    && ((h - 10.0).abs() < 1e-10 || h.abs() < 1e-10);
            assert!(on, "{n:?} {q:?}");
            kept += 1;
        }
    }
    assert_eq!((kept, new_wall), (5, 1));
}

/// SolidCraft's `compact_planar_faces_leave_a_curved_wall_as_it_was`
/// (`crates/kernel-solidcore/src/mesh_memo_tests.rs`, #24520): a 40 x 30 x 6 plate with a hole
/// of radius 5 through it at its export chord: unshaped it has fewer triangles than shaped to
/// the export's smallest angle, both are closed, and they enclose the same volume to within
/// their chord bound of the solid's (the plate less the hole).
#[test]
fn an_unshaped_holed_plate_has_fewer_triangles_and_the_same_volume() {
    let plate = cuboid([0.0; 3], [40.0, 30.0, 6.0]);
    let part = run(
        &plate,
        &rod([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 5.0, 8.0),
        BooleanOp::Subtract,
    );
    clean(&part, 1, "holed plate");
    let tol = (scx_tess::extent(&part) * 2e-4).max(1e-3);
    let spec = spec_for(&MeshTolerance::chord(tol), &part).unwrap();
    let (compact, _) = mesh_with(&part, &spec);
    let (shaped, _) = mesh_with(&part, &spec.with_min_angle(MESH_MIN_ANGLE).unwrap());
    assert!(
        compact.triangles.len() < shaped.triangles.len(),
        "{} against {}",
        compact.triangles.len(),
        shaped.triangles.len()
    );
    let exact = 40.0 * 30.0 * 6.0 - PI * 25.0 * 6.0;
    for m in [&compact, &shaped] {
        assert_eq!(open_sides(m, 1e-7), 0);
        let (v, a) = measure(m);
        assert!((v - exact).abs() <= a * tol, "{v} vs {exact}");
    }
}

/// SolidCraft's `single_prism_intersection_uses_common_height_in_both_orders`
/// (`crates/kernel-solidcore/src/prism.rs`): a cylinder of radius 2.5 standing 17.5 from z = 5
/// with its axis on a box's side face (y = 5), the box over a z range: the intersection is a
/// half cylinder over the common heights, either order, at scales 1 and 0.05, its mesh's box
/// spanning exactly those heights; boxes that only touch or miss the cylinder's caps leave no
/// solid. SolidCraft's operand history is its own: not restated.
#[test]
fn a_half_cylinder_intersection_spans_the_common_heights_in_both_orders() {
    for k in [1.0, 0.05] {
        for (lo, height, expected) in [
            (7.5, 10.0, Some((7.5, 17.5))),
            (15.0, 10.0, Some((15.0, 22.5))),
            (-5.0, 15.0, Some((5.0, 10.0))),
            (22.5, 10.0, None),
            (25.0, 10.0, None),
        ] {
            let a = rod(
                [12.5 * k, 5.0 * k, 5.0 * k],
                [0.0, 0.0, 1.0],
                2.5 * k,
                17.5 * k,
            );
            let b = cuboid(
                [10.0 * k, 5.0 * k, lo * k],
                [22.5 * k, 10.0 * k, (lo + height) * k],
            );
            for (lhs, rhs) in [(&a, &b), (&b, &a)] {
                let what = format!("{lo} {height} {k}");
                let result = try_run(lhs, rhs, BooleanOp::Intersect);
                let Some((bottom, top)) = expected else {
                    let n = result.as_ref().map(solids);
                    assert!(
                        matches!(n, Ok(0)),
                        "{what}: touching or apart, no solid: {n:?}"
                    );
                    continue;
                };
                let body = result.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                clean(&body, 1, &what);
                let want = PI * (2.5 * k) * (2.5 * k) * (top - bottom) * k / 2.0;
                let got = volume(&body);
                assert!((got - want).abs() < want * 1e-9, "{what}: {got} != {want}");
                let m = mesh(&body, k * 1e-3);
                let (zmin, zmax) = m
                    .positions
                    .iter()
                    .fold((f64::MAX, f64::MIN), |(lo, hi), q| {
                        (lo.min(q.z), hi.max(q.z))
                    });
                assert!((zmin - bottom * k).abs() < k * 1e-7, "{what}: {zmin}");
                assert!((zmax - top * k).abs() < k * 1e-7, "{what}: {zmax}");
            }
        }
    }
}

/// SolidCraft's `a_lens_thinner_than_the_tolerance_is_meshed`
/// (`crates/kernel-solidcore/src/thin_face_tests.rs`): a ball of radius 3.75 whose equator lies
/// in a box's top, joined to the box; its circle on the box's side x = 22.5 leaves a lens of
/// about 0.35 mm² between the sphere's patches. The union checks clean, and at a hundredth,
/// 1/400 and a thousandth of its size every face has triangles and the mesh is closed.
#[test]
fn a_lens_thinner_than_the_tolerance_is_meshed() {
    let union = run(
        &ball([20.0, 10.0, 27.5], 3.75),
        &cuboid([15.0, 0.0, 22.5], [22.5, 20.0, 27.5]),
        BooleanOp::Union,
    );
    clean(&union, 1, "union");
    let size = scx_tess::extent(&union);
    for tol in [size * 1e-2, size * 2.5e-3, size * 1e-3] {
        let m = mesh(&union, tol);
        assert_eq!(
            faces_drawn(&m),
            union.faces().count(),
            "faces with triangles at {tol}"
        );
        assert_eq!(open_sides(&m, 1e-3), 0, "open sides at {tol}");
    }
}

/// SolidCraft's `sphere_touching_a_box_edge_unites_soundly`
/// (`crates/kernel-solidcore/src/thin_face_tests.rs`, SolidCraft #1648): a ball of radius 12.5
/// touching a box's bottom edge at (2.5, 7.5, 17.5), joined to the box. The union checks clean
/// and at a hundredth, 1/400 and 6/10000 of its size every face has triangles.
#[test]
fn sphere_touching_a_box_edge_unites_soundly() {
    let union = run(
        &ball([2.5, 15.0, 27.5], 12.5),
        &cuboid([0.0, 0.0, 17.5], [5.0, 7.5, 22.5]),
        BooleanOp::Union,
    );
    clean(&union, 1, "union");
    let size = scx_tess::extent(&union);
    for tol in [size * 1e-2, size * 2.5e-3, size * 6e-4] {
        let m = mesh(&union, tol);
        assert_eq!(faces_drawn(&m), union.faces().count(), "at {tol}");
        assert_eq!(open_sides(&m, 1e-3), 0, "open sides at {tol}");
    }
}

/// SolidCraft's `mesh_memo_tests::plate`: a 300 x 200 x 3 plate with a rod of radius 4 along its
/// edge x = 0..300 at z = 3 and a row of twelve holes of radius 2.6.
fn holed_plate() -> Brep {
    let mut plate = run(
        &cuboid([0.0; 3], [300.0, 200.0, 3.0]),
        &rod([0.0, 0.0, 3.0], [1.0, 0.0, 0.0], 4.0, 300.0),
        BooleanOp::Union,
    );
    for k in 0..12 {
        let hole = rod(
            [20.0 + 22.0 * f64::from(k), 100.0, -1.0],
            [0.0, 0.0, 1.0],
            2.6,
            5.0,
        );
        plate = run(&plate, &hole, BooleanOp::Subtract);
    }
    plate
}

fn same_mesh(a: &Mesh, b: &Mesh) -> bool {
    a.triangles == b.triangles
        && a.face_of == b.face_of
        && a.positions.len() == b.positions.len()
        && a.positions
            .iter()
            .zip(&b.positions)
            .all(|(p, q)| [p.x, p.y, p.z].map(f64::to_bits) == [q.x, q.y, q.z].map(f64::to_bits))
}

/// SolidCraft's `a_mesh_kept_by_record_is_the_mesh_made_afresh`
/// (`crates/kernel-solidcore/src/mesh_memo_tests.rs`), its kernel half: the mesh of the holed
/// plate made again, and the mesh of a copy, are the mesh made first, bit for bit. SolidCraft's
/// mesh memo and split lines are its own: not restated.
#[test]
fn a_mesh_made_again_is_the_mesh_made_first() {
    let body = holed_plate();
    clean(&body, 1, "plate");
    let t = MeshTolerance::chord((scx_tess::extent(&body) * 2e-3).max(1e-3));
    let spec = spec_for(&t, &body).unwrap();
    let (first, _) = mesh_with(&body, &spec);
    let (again, _) = mesh_with(&body, &spec);
    let (copy, _) = mesh_with(&body.clone(), &spec);
    assert!(same_mesh(&first, &again) && same_mesh(&first, &copy));
    assert_eq!(open_sides(&first, 1e-6), 0);
}

/// SolidCraft's `issue_616_tests::lid` (public dimensions): a plate with 3 mm rounded corners, a
/// skirt ring on it, a window and a slot cut through and a notch cut in the skirt. The corners
/// are rounded in the plate's profile here (SolidCraft rounds the box's upright edges: the same
/// solid).
fn lid() -> Brep {
    let (x0, y0, x1, y1, r) = (100.0, 0.0, 176.8, 89.3, 3.0);
    let line = |a: (f64, f64), b: (f64, f64)| Segment::line(p(a.0, a.1), p(b.0, b.1));
    let arc = |c: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        Segment::arc(p(c.0, c.1), p(a.0, a.1), p(b.0, b.1), Sense::Forward)
    };
    let outline = vec![
        line((x0 + r, y0), (x1 - r, y0)),
        arc((x1 - r, y0 + r), (x1 - r, y0), (x1, y0 + r)),
        line((x1, y0 + r), (x1, y1 - r)),
        arc((x1 - r, y1 - r), (x1, y1 - r), (x1 - r, y1)),
        line((x1 - r, y1), (x0 + r, y1)),
        arc((x0 + r, y1 - r), (x0 + r, y1), (x0, y1 - r)),
        line((x0, y1 - r), (x0, y0 + r)),
        arc((x0 + r, y0 + r), (x0, y0 + r), (x0 + r, y0)),
    ];
    let plate = prism(outline, vec![], &xy(), 0.0, 2.4);
    let bx = |c: [f64; 3], s: [f64; 3]| cuboid(c, [c[0] + s[0], c[1] + s[1], c[2] + s[2]]);
    let ring = run(
        &bx([102.65, 2.65, 2.4], [71.5, 84.0, 3.0]),
        &bx([104.15, 4.15, 2.0], [68.5, 81.0, 4.0]),
        BooleanOp::Subtract,
    );
    let mut b = run(&plate, &ring, BooleanOp::Union);
    for (c, s) in [
        ([104.4, 5.4, -1.0], [68.0, 61.0, 8.0]),
        ([116.4, 72.0, -1.0], [44.0, 10.0, 8.0]),
        ([127.4, 84.0, 2.4], [22.0, 6.0, 4.0]),
    ] {
        b = run(&b, &bx(c, s), BooleanOp::Subtract);
    }
    b
}

/// Distance from `q` to the triangle `abc` (brute force).
fn tri_dist(q: Point3, [a, b, c]: [Point3; 3]) -> f64 {
    let n = (b - a).cross(c - a);
    let len = n.length();
    if len == 0.0 {
        return f64::INFINITY;
    }
    let u = n * (1.0 / len);
    let h = (q - a).dot(u);
    let f = q - u * h;
    let seg = |x: Point3, y: Point3| {
        let d = y - x;
        let t = ((f - x).dot(d) / d.dot(d)).clamp(0.0, 1.0);
        (q - (x + d * t)).length()
    };
    if [(a, b), (b, c), (c, a)]
        .iter()
        .all(|(x, y)| (*y - *x).cross(f - *x).dot(n) >= 0.0)
    {
        h.abs()
    } else {
        seg(a, b).min(seg(b, c)).min(seg(c, a))
    }
}

/// A triangle centroid of `from` outside the box `[lo, hi]` that lies on no triangle of `onto`.
fn moved_outside(from: &Mesh, onto: &Mesh, [lo, hi]: [Point3; 2], tol: f64) -> Option<Point3> {
    let tris: Vec<[Point3; 3]> = onto.triangles.iter().map(|t| corners(onto, t)).collect();
    from.triangles.iter().find_map(|t| {
        let [a, b, c] = corners(from, t);
        let q = Point3::new(
            (a.x + b.x + c.x) / 3.0,
            (a.y + b.y + c.y) / 3.0,
            (a.z + b.z + c.z) / 3.0,
        );
        let inside =
            q.x > lo.x && q.y > lo.y && q.z > lo.z && q.x < hi.x && q.y < hi.y && q.z < hi.z;
        (!inside && !tris.iter().any(|t| tri_dist(q, *t) < tol)).then_some(q)
    })
}

/// SolidCraft's `ribs_joined_flush_to_the_lid_change_nothing_else`
/// (`crates/kernel-solidcore/src/issue_616_tests.rs`, SolidCraft #616): four ribs 1.6 x 6 x
/// 11.7 on the lid's plate (z = 2.4), over its skirt, flush with the window's sides. The lid's
/// volume is its closed form; each join adds exactly 1.6·6·11.7 less the 1.35·6·3 inside the
/// skirt (88.02), leaves one solid, and changes no surface away from the rib (every triangle
/// centroid of either mesh outside the rib's box lies on the other mesh); the ribs keep their
/// height, 14.1, in the mesh.
#[test]
fn ribs_joined_flush_to_the_lid_change_nothing_else() {
    let mut b = lid();
    let plate = (76.8 * 89.3 - 4.0 * 9.0 * (1.0 - FRAC_PI_4)) * 2.4;
    let ring = (71.5 * 84.0 - 68.5 * 81.0) * 3.0;
    let want = plate + ring - 68.0 * 61.0 * 2.4 - 44.0 * 10.0 * 2.4 - 22.0 * 1.5 * 3.0;
    assert!((volume(&b) - want).abs() < 1e-6, "{} vs {want}", volume(&b));
    for c in [
        [102.8, 14.0, 2.4],
        [102.8, 48.0, 2.4],
        [172.4, 14.0, 2.4],
        [172.4, 48.0, 2.4],
    ] {
        let what = format!("{c:?}");
        let tool = cuboid(c, [c[0] + 1.6, c[1] + 6.0, c[2] + 11.7]);
        let r = run(&b, &tool, BooleanOp::Union);
        clean(&r, 1, &what);
        assert!(
            (volume(&r) - volume(&b) - 88.02).abs() < 1e-6,
            "{what}: {}",
            volume(&r) - volume(&b)
        );
        let (mb, mr) = (mesh(&b, 0.01), mesh(&r, 0.01));
        let pad = Vec3::new(0.01, 0.01, 0.01);
        let around = [
            Point3::from(c) - pad,
            Point3::new(c[0] + 1.6, c[1] + 6.0, c[2] + 11.7) + pad,
        ];
        assert_eq!(
            moved_outside(&mr, &mb, around, 1e-3),
            None,
            "{what}: new surface away from the rib"
        );
        assert_eq!(
            moved_outside(&mb, &mr, around, 1e-3),
            None,
            "{what}: surface lost away from the rib"
        );
        b = r;
    }
    let top = mesh(&b, 0.01)
        .positions
        .iter()
        .fold(f64::MIN, |z, q| z.max(q.z));
    assert!(
        (top - 14.1).abs() < 1e-9,
        "the ribs keep their height: {top}"
    );
}
