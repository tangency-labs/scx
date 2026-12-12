// Written for solidcorex. Apache-2.0.
//! SolidCraft's mesh tests (batch B28 of row PF3018) restated as scx library tests on scx's
//! own makers and [`plan`]: each test names the SolidCraft test it carries in its doc
//! comment, with its path at SolidCraft's `origin/main` (`crates/kernel-solidcore/src/...`).
//! SolidCraft's `Body::mesh(&MeshTolerance)` is [`plan`] under [`spec_for`]; its export mesh
//! is the same spec shaped to [`MESH_MIN_ANGLE`]. The truths are closed forms (areas,
//! volumes, radii), exact counts and a closed mesh (every triangle side met by one running
//! the other way).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_num::fmath;
use std::collections::HashMap;

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{
    DISPLAY_ANGLE, MAX_MESH_MIN_ANGLE, MESH_MIN_ANGLE, Mesh, MeshTolerance, PlanStats, TessError,
    TessRefusal, TessSpec, face_index, plan, spec_for,
};
use scx_testkit::bodies::made::{self, Span, block, cone, sphere, torus};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn xy() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// SolidCraft's `Body::mesh`: [`plan`] at `tolerance` for the body, every face meshed.
fn mesh(body: &Brep, tolerance: &MeshTolerance) -> (Mesh, PlanStats) {
    let spec = spec_for(tolerance, body).unwrap();
    mesh_with(body, &spec)
}

fn mesh_with(body: &Brep, spec: &TessSpec) -> (Mesh, PlanStats) {
    let (m, stats) = plan(body, spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    (m, stats)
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

/// The volume the triangles enclose.
fn volume(m: &Mesh) -> f64 {
    m.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| m.positions[i as usize] - Point3::ORIGIN);
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// The box of the mesh's points: `[min, max]`.
fn bounds(m: &Mesh) -> [Point3; 2] {
    m.positions.iter().fold(
        [
            Point3::new(f64::MAX, f64::MAX, f64::MAX),
            Point3::new(f64::MIN, f64::MIN, f64::MIN),
        ],
        |[lo, hi], p| {
            [
                Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
            ]
        },
    )
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Resolution::DEFAULT).unwrap()
}

/// The arc about `c` of radius `r` from angle `start` turning `sweep` (SolidCraft's `Seg2::Arc`).
fn arc(c: Point2, r: f64, start: f64, sweep: f64) -> Segment {
    let at = |a: f64| p2(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a));
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(c, at(start), at(start + sweep), sense)
}

fn extrude(r: &Region, start: f64, end: f64) -> Brep {
    made::extrude(
        r,
        &xy(),
        Span::new(mm(start), mm(end)),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// SolidCraft's `round_faces_of_every_kind_are_divided_by_the_angle`
/// (`crates/kernel-solidcore/src/display_mesh_tests.rs`): a sphere, a torus and a cone a few
/// millimetres across, drawn at a 3 mm chord (a body 3 m long's) and the display angle: no
/// triangle side of a curved face turns more than one and a half display angles, the mesh is
/// closed, and there are no more triangles than a full turn of facets each way on every face.
#[test]
fn round_faces_of_every_kind_are_divided_by_the_angle() {
    let d = Document::default();
    let bodies = [
        ("sphere", sphere(&xy(), mm(4.0), &d).unwrap().body),
        ("torus", torus(&xy(), mm(6.0), mm(2.0), &d).unwrap().body),
        // SolidCraft's tapered disc: radius 4, 6 high, its side drafted in by 0.3 rad.
        (
            "cone",
            cone(
                &xy(),
                [mm(4.0), mm(4.0 - 6.0 * fmath::tan(0.3))],
                mm(6.0),
                &d,
            )
            .unwrap()
            .body,
        ),
    ];
    // The most the surface normal turns along one side of a triangle of a curved face.
    let turn = |b: &Brep, m: &Mesh| {
        let flat: HashMap<_, bool> = b
            .faces()
            .map(|f| (face_index(f.id()), matches!(f.surface(), Surface::Plane(_))))
            .collect();
        let mut most = 0.0f64;
        for (k, t) in m.triangles.iter().enumerate() {
            if flat[&m.face_of[k]] {
                continue;
            }
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                let (a, b) = (m.positions[t[i] as usize], m.positions[t[j] as usize]);
                if (a - b).length() <= 1e-9 {
                    continue;
                }
                let (na, nb) = (m.normals[k][i], m.normals[k][j]);
                most = most.max(fmath::acos(na.dot(nb).clamp(-1.0, 1.0)));
            }
        }
        most
    };
    for (name, b) in &bodies {
        let (coarse, _) = mesh(b, &MeshTolerance::chord(3.0));
        let (round, _) = mesh(b, &MeshTolerance::display(3.0));
        // The chord alone leaves facets coarser than the angle, so the angle has work to do.
        assert!(
            turn(b, &coarse) > 1.5 * DISPLAY_ANGLE,
            "{name}: the chord leaves facets of {} degrees",
            turn(b, &coarse).to_degrees()
        );
        // A side crosses at most one facet in each direction.
        assert!(
            turn(b, &round) <= 1.5 * DISPLAY_ANGLE,
            "{name}: a side turns {} degrees",
            turn(b, &round).to_degrees()
        );
        assert_eq!(open_sides(&round, 1e-6), 0, "{name}");
        let faces = b.faces().count();
        assert!(
            round.triangles.len() <= faces * 2 * 36 * 36,
            "{name}: {} triangles",
            round.triangles.len()
        );
    }
}

/// SolidCraft's `bent_sheet`: a `length` long angle of 2 mm sheet, a 100 mm leg along X, a 90
/// degree bend of inner radius 1 (outer 3) about the line x = y = 3, a 40 mm leg along Y,
/// extruded along Z. Its section's area is `97·2 + 37·2 + (3² − 1²)·π/4`.
fn bent_sheet(length: f64) -> (Brep, f64) {
    let line = |a: (f64, f64), b: (f64, f64)| Segment::line(p2(a.0, a.1), p2(b.0, b.1));
    let c = p2(3.0, 3.0);
    let outline = vec![
        line((100.0, 0.0), (100.0, 2.0)),
        line((100.0, 2.0), (3.0, 2.0)),
        arc(c, 1.0, 1.5 * PI, -FRAC_PI_2),
        line((2.0, 3.0), (2.0, 40.0)),
        line((2.0, 40.0), (0.0, 40.0)),
        line((0.0, 40.0), (0.0, 3.0)),
        arc(c, 3.0, PI, FRAC_PI_2),
        line((3.0, 0.0), (100.0, 0.0)),
    ];
    let area = 97.0 * 2.0 + 37.0 * 2.0 + 2.0 * PI;
    (
        extrude(&region(outline, vec![]), 0.0, length),
        area * length,
    )
}

/// SolidCraft's `the_round_display_mesh_stays_closed_and_keeps_its_edges_and_bounds`
/// (`crates/kernel-solidcore/src/display_mesh_tests.rs`): a 3 m bent sheet at its display
/// chord, with and without the display angle. With it the mesh is closed, has the same edges
/// in the same order with the same ends, the same box (flat faces and tangent lines bound it),
/// and encloses a volume closer to the solid's (the section's area times the length).
/// SolidCraft's seam, smooth and sharp edge flags are its display's, not scx's mesh's: not
/// restated.
#[test]
fn the_round_display_mesh_stays_closed_and_keeps_its_edges_and_bounds() {
    let (b, exact) = bent_sheet(3000.0);
    let tol = (scx_tess::extent(&b) * 1e-3).max(1e-3);
    let (coarse, _) = mesh(&b, &MeshTolerance::chord(tol));
    let (round, _) = mesh(&b, &MeshTolerance::display(tol));
    assert_eq!(open_sides(&round, 1e-6), 0);
    assert_eq!(round.edges.len(), coarse.edges.len());
    for (fine, rough) in round.edges.iter().zip(&coarse.edges) {
        assert_eq!(fine.edge, rough.edge);
        assert!(fine.points.len() >= rough.points.len());
        let ends = |e: &scx_tess::EdgePolyline, m: &Mesh| {
            [e.points[0], e.points[e.points.len() - 1]].map(|i| m.positions[i as usize])
        };
        let (f, r) = (ends(fine, &round), ends(rough, &coarse));
        assert!((f[0] - r[0]).length() < 1e-9 && (f[1] - r[1]).length() < 1e-9);
    }
    let (r, c) = (bounds(&round), bounds(&coarse));
    assert!((r[0] - c[0]).length() < 1e-9 && (r[1] - c[1]).length() < 1e-9);
    assert!(
        (volume(&round) - exact).abs() < (volume(&coarse) - exact).abs(),
        "round {} coarse {} exact {exact}",
        volume(&round),
        volume(&coarse)
    );
}

/// SolidCraft's `a_box_is_two_triangles_a_face`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`): a flat face is exact for any
/// triangulation of its boundary, so a box is two triangles a face whatever its size, every
/// point a corner of the box and the mesh closed.
#[test]
fn a_box_is_two_triangles_a_face() {
    let d = Document::default();
    for size in [[20.0, 10.0, 5.0], [40.0, 30.0, 20.0]] {
        let b = block(&xy(), size.map(mm), &d).unwrap().body;
        let (m, s) = mesh(&b, &MeshTolerance::chord(0.05));
        assert_eq!(s.planar, 6, "{size:?}");
        assert_eq!(open_sides(&m, 1e-9), 0, "{size:?}");
        assert_eq!(m.triangles.len(), 12, "{size:?}");
        for p in &m.positions {
            for (c, s) in [p.x, p.y, p.z].into_iter().zip(size) {
                assert!(c == 0.0 || c == s, "{size:?}: {p:?} is no corner");
            }
        }
        assert!((volume(&m) - size.iter().product::<f64>()).abs() < 1e-9 * 8000.0);
    }
}

/// SolidCraft's `orientation_mesh_reuses_missing_face_check_at_matching_tolerance`
/// (`crates/kernel-solidcore/src/tests.rs`): a 10 x 20 x 30 box at scales 0.001, 1 and 1000,
/// meshed at a hundredth of its size (at least 1 µm): every face has triangles, none is
/// left out.
#[test]
fn a_box_at_every_scale_meshes_every_face() {
    let d = Document::default();
    for scale in [0.001, 1.0, 1000.0] {
        let b = block(&xy(), [10.0, 20.0, 30.0].map(|s| mm(s * scale)), &d)
            .unwrap()
            .body;
        let tol = (scx_tess::extent(&b) * 0.01).max(1e-3);
        let (m, stats) = mesh(&b, &MeshTolerance::chord(tol));
        assert!(stats.unmeshed.is_empty(), "{scale}");
        assert!(m.faces_with_triangles(6).iter().all(|f| *f), "{scale}");
        assert_eq!(open_sides(&m, 1e-6 * scale), 0, "{scale}");
    }
}

/// SolidCraft's `a_box_exported_with_compact_planar_faces_is_twelve_triangles`
/// (`crates/kernel-solidcore/src/mesh_memo_tests.rs`, #24520): the 20 x 10 x 5 box at its
/// export chord, unshaped, is the 12 triangles of its six rectangles; shaped to the export's
/// smallest angle it has more, still closed with the box's volume.
#[test]
fn a_box_exported_unshaped_is_twelve_triangles() {
    let b = block(&xy(), [20.0, 10.0, 5.0].map(mm), &Document::default())
        .unwrap()
        .body;
    let spec = spec_for(&MeshTolerance::export_of(scx_tess::extent(&b)), &b).unwrap();
    let (compact, _) = mesh_with(&b, &spec);
    assert_eq!(compact.triangles.len(), 12);
    let (shaped, _) = mesh_with(&b, &spec.with_min_angle(MESH_MIN_ANGLE).unwrap());
    assert!(shaped.triangles.len() > 12, "{}", shaped.triangles.len());
    assert_eq!(open_sides(&shaped, 1e-9), 0);
    assert!((volume(&shaped) - 1000.0).abs() < 1e-9 * 1000.0);
}

/// SolidCraft's `export_mesh_refuses_a_spec_out_of_range_and_gives_a_mesh_bodys_own_triangles`
/// (`crates/kernel-solidcore/src/mesh_memo_tests.rs`), its spec half: a smallest angle past
/// the shaping's bound (31 degrees against 30) is refused, never clamped. Its mesh-body half
/// is scx-mesh's (`sc_b28_mesh.rs`).
#[test]
fn a_smallest_angle_out_of_range_is_refused() {
    let spec = TessSpec::new(mm(0.01), Resolution::DEFAULT).unwrap();
    let past = 31f64.to_radians();
    assert!(past > MAX_MESH_MIN_ANGLE);
    assert!(matches!(
        spec.clone().with_min_angle(past),
        Err(TessError::Refused(TessRefusal::MinAngle { .. }))
    ));
    assert!(spec.with_min_angle(MAX_MESH_MIN_ANGLE).is_ok());
}

/// SolidCraft's `constructed_annulus_sides_follow_exact_source_edges`
/// (`crates/kernel-solidcore/src/face_source_tests.rs`), its geometry: a ring between radii 10
/// and 9 extruded over 0..7, -7..0 and -7..7 has one cylinder wall of each radius and two
/// flat caps, and every mesh point of a wall at a 1 µm chord lies on its circle. SolidCraft's
/// face-source records are its own: not restated.
#[test]
fn an_extruded_ring_meshes_its_walls_on_their_circles() {
    let ring = region(
        vec![Segment::circle(p2(0.0, 0.0), 10.0, Sense::Forward)],
        vec![vec![Segment::circle(p2(0.0, 0.0), 9.0, Sense::Reversed)]],
    );
    for (start, end) in [(0.0, 7.0), (-7.0, 0.0), (-7.0, 7.0)] {
        let b = extrude(&ring, start, end);
        let (m, _) = mesh(&b, &MeshTolerance::chord(0.001));
        let (mut walls, mut caps) = (Vec::new(), 0);
        for f in b.faces() {
            match f.surface() {
                Surface::Cylinder(c) => walls.push((face_index(f.id()), c.radius().mm())),
                Surface::Plane(_) => caps += 1,
                s => panic!("{s:?}"),
            }
        }
        walls.sort_by(|a, b| a.1.total_cmp(&b.1));
        assert_eq!(caps, 2, "{start}..{end}");
        assert_eq!(walls.len(), 2, "{start}..{end}");
        assert!((walls[0].1 - 9.0).abs() < 1e-12 && (walls[1].1 - 10.0).abs() < 1e-12);
        for (face, r) in walls {
            let mut points = 0;
            for (k, t) in m.triangles.iter().enumerate() {
                if m.face_of[k] != face {
                    continue;
                }
                for i in t {
                    let p = m.positions[*i as usize];
                    assert!(
                        (fmath::hypot(p.x, p.y) - r).abs() < 1e-8,
                        "radius {r}: {p:?}"
                    );
                    points += 1;
                }
            }
            assert!(points > 0);
        }
        assert_eq!(open_sides(&m, 1e-7), 0);
    }
}

/// SolidCraft's `a_thin_lune_whose_chords_cross_meshes`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`): a half disc of radius 2.5 less a
/// circle through the same ends 0.03 mm inside it at the middle, its inner side split at
/// 11.25 degrees, extruded 5: at a 0.1 mm chord the outer arc's chords sag past the inner arc.
/// Every face meshes, the mesh is closed, and it encloses the lune's area times 5 to within
/// the chord bound.
#[test]
fn a_thin_lune_whose_chords_cross_meshes() {
    let (r, gap, h, tol) = (2.5f64, 0.03f64, 5.0, 0.1);
    let d = (r * r - (r - gap) * (r - gap)) / (2.0 * (r - gap));
    let (centre, r2) = (p2(-d, 0.0), r - gap + d);
    let top = fmath::atan2(r, d);
    let split = 11.25f64.to_radians();
    let segs = vec![
        arc(p2(0.0, 0.0), r, -0.5 * PI, PI),
        arc(centre, r2, top, split - top),
        arc(centre, r2, split, -top - split),
    ];
    let b = extrude(&region(segs, vec![]), 0.0, h);
    let (m, stats) = mesh(&b, &MeshTolerance::chord(tol));
    assert_eq!(stats.planar + stats.curved + stats.grid, b.faces().count());
    assert_eq!(open_sides(&m, 1e-9), 0);
    // The lune: the half disc less the inner circle's segment right of x = 0.
    let segment = r2 * r2 * top - d * r;
    let lune = 0.5 * PI * r * r - segment;
    let v = volume(&m);
    assert!(v > 0.0, "inside out");
    let area = 2.0 * lune + h * (PI * r + 2.0 * top * r2);
    assert!((v - lune * h).abs() <= tol * area, "{v} vs {}", lune * h);
}

/// SolidCraft's `mesh_corner_normals_survive_welding_reflection_and_nonuniform_scale`
/// (`crates/kernel-solidcore/src/tests.rs`), on scx's mesh motion: a triangle with corner
/// normals (1, 0, 1), (0, 1, 1) and z, reflected in x = 0 and moved by (7, 11, 13), keeps
/// each corner's normal mirrored and of unit length, and is turned round so it still runs
/// counter-clockwise about its normals. A stretch that is not rigid (SolidCraft's -2, 3, 0.5
/// scale) is refused as a motion of a mesh: scx scales a body, not its mesh. SolidCraft's
/// mesh body (made of given triangles and normals) is its own: not restated.
#[test]
fn mesh_corner_normals_survive_a_reflection() {
    let unit = |v: Vec3| v * (1.0 / v.length());
    let normals = [
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let m = Mesh {
        positions: vec![
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
        triangles: vec![[0, 1, 2]],
        normals: vec![normals.map(unit)],
        face_of: vec![scx_tess::FaceIndex::new(0)],
        edges: vec![],
        chord_bound: vec![],
    };
    let mirror = scx_num::math::Affine::from_axes(
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(7.0, 11.0, 13.0),
    );
    let moved = m.transformed(&mirror).unwrap();
    // Turned round: the corner that was second is third, so each normal follows its point.
    let t = moved.triangles[0];
    let [a, b, c] = t.map(|i| moved.positions[i as usize]);
    let want = [
        Point3::new(7.0, 11.0, 13.0),
        Point3::new(7.0, 12.0, 13.0),
        Point3::new(6.0, 11.0, 13.0),
    ];
    assert_eq!([a, b, c], want);
    // The mirrored normals, in the turned round order (first, third, second).
    let expected = [
        Vec3::new(-1.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 1.0),
    ]
    .map(unit);
    for (got, want) in moved.normals[0].iter().zip(expected) {
        assert!((*got - want).length() < 1e-12, "{got:?} vs {want:?}");
        assert!((got.length() - 1.0).abs() < 1e-12);
    }
    assert!((b - a).cross(c - a).z > 0.0, "counter-clockwise about +z");
    let stretch = scx_num::math::Affine::from_axes(
        Vec3::new(-2.0, 0.0, 0.0),
        Vec3::new(0.0, 3.0, 0.0),
        Vec3::new(0.0, 0.0, 0.5),
        Point3::new(7.0, 11.0, 13.0),
    );
    assert_eq!(
        m.transformed(&stretch),
        Err(TessError::Refused(TessRefusal::Motion))
    );
}
