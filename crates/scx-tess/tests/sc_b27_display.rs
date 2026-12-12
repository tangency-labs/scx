// Written for solidcorex. Apache-2.0.
//! PF3018 B27: SolidCraft's display-mesh tests (`crates/kernel-solidcore/src/display_mesh_tests.rs`)
//! restated on scx-tess's display tolerance ([`MeshTolerance`] with [`DISPLAY_ANGLE`]): a
//! large body's small radii are drawn round, each facet turning at most the angle and so
//! sagging at most `1 - cos(angle / 2)` of its radius; below the angle's sag floor nothing is
//! divided for it; an arc the chord already divides finely is left as the chord leaves it;
//! the mesh stays closed. Truth is closed form (the arc's turn and sag) and exact counts.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    missing_docs,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::BTreeMap;

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{DISPLAY_ANGLE, Mesh, MeshTolerance, extent, face_index, spec_for, tessellate};
use scx_testkit::bodies::made::{Span, block, cylinder, extrude};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn xy() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The chord tolerance SolidCraft draws a body with: a thousandth of its size, at least 1 µm
/// (`MeshTolerance::display_of`'s chord).
fn display_tol(b: &Brep) -> f64 {
    MeshTolerance::display_of(extent(b)).chord
}

fn mesh(b: &Brep, t: MeshTolerance) -> Mesh {
    let spec = spec_for(&t, b).unwrap();
    tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn round(b: &Brep) -> Mesh {
    mesh(b, MeshTolerance::display(display_tol(b)))
}

fn coarse(b: &Brep) -> Mesh {
    mesh(b, MeshTolerance::chord(display_tol(b)))
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A `length` long angle of 2 mm sheet: a 100 mm leg along X, a 90 degree bend of inner
/// radius 1 (outer 3) about the line x = y = 3, and a 40 mm leg along Y, extruded along Z.
fn bent_sheet(length: f64) -> Brep {
    let d = Document::default();
    let c = q(3.0, 3.0);
    let outline = vec![
        Segment::line(q(100.0, 0.0), q(100.0, 2.0)),
        Segment::line(q(100.0, 2.0), q(3.0, 2.0)),
        Segment::arc(c, q(3.0, 2.0), q(2.0, 3.0), Sense::Reversed),
        Segment::line(q(2.0, 3.0), q(2.0, 40.0)),
        Segment::line(q(2.0, 40.0), q(0.0, 40.0)),
        Segment::line(q(0.0, 40.0), q(0.0, 3.0)),
        Segment::arc(c, q(0.0, 3.0), q(3.0, 0.0), Sense::Forward),
        Segment::line(q(3.0, 0.0), q(100.0, 0.0)),
    ];
    let r = Region::new(outline, vec![], d.resolution()).unwrap();
    extrude(&r, &xy(), Span::new(mm(0.0), mm(length)), &d)
        .unwrap()
        .body
}

/// A 3000 x 1000 x 2 plate with round holes of `radius` at `centres`.
fn plate_with_holes(centres: &[Point2], radius: f64) -> Brep {
    let d = Document::default();
    let corners = [
        q(0.0, 0.0),
        q(3000.0, 0.0),
        q(3000.0, 1000.0),
        q(0.0, 1000.0),
    ];
    let outer = (0..4)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect();
    let holes = centres
        .iter()
        .map(|c| vec![Segment::circle(*c, radius, Sense::Reversed)])
        .collect();
    let r = Region::new(outer, holes, d.resolution()).unwrap();
    extrude(&r, &xy(), Span::new(mm(0.0), mm(2.0)), &d)
        .unwrap()
        .body
}

/// The faces of a body on cylinders of this radius: the mesh's face index, a point on the
/// axis and its direction.
fn cylinder_faces(b: &Brep, radius: f64) -> Vec<(usize, Point3, Vec3)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) if (c.radius().mm() - radius).abs() < 1e-6 => Some((
                face_index(f.id()).index(),
                c.frame().origin(),
                c.frame().z().as_vec(),
            )),
            _ => None,
        })
        .collect()
}

fn radial(p: Point3, origin: Point3, axis: Vec3) -> f64 {
    let d = p - origin;
    (d - axis * d.dot(axis)).length()
}

fn triangles_of(m: &Mesh, face: usize) -> impl Iterator<Item = [Point3; 3]> + '_ {
    m.triangles
        .iter()
        .zip(&m.face_of)
        .filter(move |(_, f)| f.index() == face)
        .map(|(t, _)| t.map(|k| m.positions[k as usize]))
}

/// How a face on a cylinder is divided around its axis: the angles (radians, sorted, from
/// the first, starting after the widest gap) at which it has vertices.
fn angles_around(m: &Mesh, face: usize, origin: Point3, axis: Vec3) -> Vec<f64> {
    let other = if axis.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let u = axis.cross(other);
    let u = u * (1.0 / u.length());
    let v = axis.cross(u);
    let mut a: Vec<f64> = triangles_of(m, face)
        .flatten()
        .map(|p| (p - origin).dot(v).atan2((p - origin).dot(u)))
        .collect();
    a.sort_by(f64::total_cmp);
    let n = a.len();
    let gap = |i: usize| (a[(i + 1) % n] - a[i]).rem_euclid(TAU);
    let start = (0..n)
        .max_by(|i, j| gap(*i).total_cmp(&gap(*j)))
        .map_or(0, |i| (i + 1) % n);
    let first = a[start];
    let mut out: Vec<f64> = (0..n)
        .map(|i| (a[(start + i) % n] - first).rem_euclid(TAU))
        .collect();
    out.dedup_by(|x, y| (*x - *y).abs() < 1e-7);
    out
}

/// The most a triangle of `face` lies inside the cylinder it is on (its corners are on it).
fn sag(m: &Mesh, face: usize, origin: Point3, axis: Vec3, radius: f64) -> f64 {
    let mut worst = 0.0f64;
    for [a, b, c] in triangles_of(m, face) {
        for p in [a, b, c] {
            assert!(
                (radial(p, origin, axis) - radius).abs() < 1e-6,
                "a corner off the cylinder"
            );
        }
        let mid = |x: Point3, y: Point3| x + (y - x) * 0.5;
        let centre = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        for p in [mid(a, b), mid(b, c), mid(c, a), centre] {
            worst = worst.max((radius - radial(p, origin, axis)).abs());
        }
    }
    worst
}

/// Triangle sides not used by exactly two triangles (a closed mesh has none: shared edges
/// share their indices, research 72 §6.2).
fn open_sides(m: &Mesh) -> usize {
    let mut sides: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in &m.triangles {
        for (p, r) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *sides.entry((p.min(r), p.max(r))).or_default() += 1;
        }
    }
    sides.values().filter(|n| **n != 2).count()
}

/// The polyline segments around a circle of `radius` about `centre` in the plane z = `z`,
/// and the widest angle one of them spans.
fn rim(m: &Mesh, centre: Point2, radius: f64, z: f64) -> (usize, f64) {
    let on = |p: &Point3| {
        (p.z - z).abs() < 1e-6 && ((p.x - centre.x).hypot(p.y - centre.y) - radius).abs() < 1e-6
    };
    let (mut segments, mut widest) = (0, 0.0f64);
    for e in &m.edges {
        let pts: Vec<Point3> = e.points.iter().map(|k| m.positions[*k as usize]).collect();
        if pts.len() < 2 || !pts.iter().all(on) {
            continue;
        }
        for w in pts.windows(2) {
            segments += 1;
            let chord = (w[1] - w[0]).length();
            widest = widest.max(2.0 * (chord / (2.0 * radius)).clamp(0.0, 1.0).asin());
        }
    }
    (segments, widest)
}

/// The segments bounding the face in the plane z = `z` (every edge polyline lying in it).
fn boundary(m: &Mesh, z: f64) -> usize {
    m.edges
        .iter()
        .filter(|e| {
            e.points
                .iter()
                .all(|k| (m.positions[*k as usize].z - z).abs() < 1e-6)
        })
        .map(|e| e.points.len().saturating_sub(1))
        .sum()
}

/// SolidCraft `a_small_bend_on_a_large_sheet_is_meshed_round`
/// (crates/kernel-solidcore/src/display_mesh_tests.rs): a bent sheet 3000 mm long, whose r1
/// and r3 bends sag below the chord tolerance, is drawn round: each bend a quarter turn in
/// facets that each turn at most the angle and sag at most `1 - cos(angle / 2)` of the radius.
#[test]
fn a_small_bend_on_a_large_sheet_is_meshed_round() {
    let b = bent_sheet(3000.0);
    let tol = display_tol(&b);
    // The tolerance is larger than either side's sagitta: 1 - cos 45 degrees of the radius.
    assert!(tol > 3.0 * (1.0 - (PI / 4.0).cos()), "{tol}");
    let round = round(&b);
    let facets = (FRAC_PI_2 / DISPLAY_ANGLE).ceil() as usize;
    assert_eq!(facets, 5);
    for radius in [1.0, 3.0] {
        let faces = cylinder_faces(&b, radius);
        assert_eq!(faces.len(), 1, "one bend face of radius {radius}");
        let (face, origin, axis) = faces[0];
        let a = angles_around(&round, face, origin, axis);
        assert!(
            a.len() > facets,
            "radius {radius}: {} facets across the bend",
            a.len() - 1
        );
        assert!(
            (a[a.len() - 1] - FRAC_PI_2).abs() < 1e-6,
            "the bend is a quarter turn: {a:?}"
        );
        let widest = a.windows(2).map(|w| w[1] - w[0]).fold(0.0, f64::max);
        assert!(
            widest <= DISPLAY_ANGLE * 1.001,
            "radius {radius}: a facet spans {} degrees",
            widest.to_degrees()
        );
        let s = sag(&round, face, origin, axis, radius);
        assert!(
            s <= radius * (1.0 - (DISPLAY_ANGLE / 2.0).cos()) * 1.001 && s < tol,
            "radius {radius}: sag {s}"
        );
    }
    assert_eq!(open_sides(&round), 0);
}

/// SolidCraft `a_small_hole_on_a_large_plate_has_a_round_rim`
/// (crates/kernel-solidcore/src/display_mesh_tests.rs): a hole of radius 2 in a 3 m plate,
/// below the chord tolerance, is a coarse polygon at the chord alone and has at least 18
/// segments, none turning more than the angle, at the display tolerance; its wall follows.
#[test]
fn a_small_hole_on_a_large_plate_has_a_round_rim() {
    let centre = q(30.0, 20.0);
    let b = plate_with_holes(&[centre], 2.0);
    let tol = display_tol(&b);
    assert!(
        tol > 2.0,
        "the hole's radius is below the chord tolerance: {tol}"
    );
    let (coarse, round) = (coarse(&b), round(&b));
    let segments = (TAU / DISPLAY_ANGLE).ceil() as usize;
    assert_eq!(segments, 18);
    for z in [0.0, 2.0] {
        let (n, _) = rim(&coarse, centre, 2.0, z);
        assert!(
            (3..segments).contains(&n),
            "{n} segments around the rim at the chord tolerance"
        );
        let (n, widest) = rim(&round, centre, 2.0, z);
        assert!(n >= segments, "{n} segments around the rim at z = {z}");
        assert!(
            widest <= DISPLAY_ANGLE * 1.001,
            "a segment spans {} degrees",
            widest.to_degrees()
        );
    }
    let walls = cylinder_faces(&b, 2.0);
    assert!(!walls.is_empty());
    for (face, origin, axis) in walls {
        let a = angles_around(&round, face, origin, axis);
        assert!(a.windows(2).map(|w| w[1] - w[0]).fold(0.0, f64::max) <= DISPLAY_ANGLE * 1.001);
        assert!(
            sag(&round, face, origin, axis, 2.0)
                <= 2.0 * (1.0 - (DISPLAY_ANGLE / 2.0).cos()) * 1.001
        );
    }
    assert_eq!(open_sides(&round), 0);
}

/// SolidCraft `a_radius_far_below_the_tolerance_keeps_its_chord_facets`
/// (crates/kernel-solidcore/src/display_mesh_tests.rs): a hole of radius 0.002 in a 3 m plate
/// sags less than the angle's floor (a thousandth of the chord): nothing is divided for the
/// angle. Just above the floor the rim is divided, but coarsely.
#[test]
fn a_radius_far_below_the_tolerance_keeps_its_chord_facets() {
    let centre = q(30.0, 20.0);
    let b = plate_with_holes(&[centre], 0.002);
    let (c, r) = (coarse(&b), round(&b));
    assert_eq!(r.triangles.len(), c.triangles.len());
    assert_eq!(r.edges, c.edges);
    let b = plate_with_holes(&[centre], 0.01);
    let (n, _) = rim(&round(&b), centre, 0.01, 2.0);
    assert!((3..18).contains(&n), "{n} segments");
}

/// SolidCraft `an_arc_the_chord_tolerance_already_divides_finely_is_left_alone`
/// (crates/kernel-solidcore/src/display_mesh_tests.rs): a 40 mm cylinder at 0.01 mm is divided
/// far inside the angle, so the angle changes nothing; nor does it on a body with nothing
/// curved.
#[test]
fn an_arc_the_chord_tolerance_already_divides_finely_is_left_alone() {
    let d = Document::default();
    let b = cylinder(&xy(), mm(20.0), mm(30.0), &d).unwrap().body;
    let (c, r) = (
        mesh(&b, MeshTolerance::chord(0.01)),
        mesh(&b, MeshTolerance::display(0.01)),
    );
    assert_eq!(r.positions, c.positions);
    assert_eq!(r.triangles, c.triangles);
    assert_eq!(r.edges, c.edges);
    let b = block(&xy(), [mm(3000.0), mm(1000.0), mm(2.0)], &d)
        .unwrap()
        .body;
    assert_eq!(round(&b).positions, coarse(&b).positions);
}

/// SolidCraft `a_face_crowded_with_holes_gets_a_coarser_angle_and_bounded_work`
/// (crates/kernel-solidcore/src/display_mesh_tests.rs): 1000 holes of diameter 4 in a 3 m
/// plate. At the full angle the top and bottom faces would each be bounded by more than
/// 20 000 segments; the pin samples a face bounded by more than its `MAX_ANGLE_BOUNDARY`
/// (4096, solidcore-tess mesher/size.rs) segments again at twice the angle, every rim the
/// same share.
#[test]
#[ignore = "PF3222: scx-tess has no crowded-face angle budget (pin MAX_ANGLE_BOUNDARY)"]
fn a_face_crowded_with_holes_gets_a_coarser_angle_and_bounded_work() {
    // The pin's MAX_ANGLE_BOUNDARY (solidcore-tess mesher/size.rs).
    const MAX_ANGLE_BOUNDARY: usize = 4096;
    let centres: Vec<Point2> = (0..50)
        .flat_map(|i| {
            (0..20).map(move |j| q(30.0 + 60.0 * f64::from(i), 25.0 + 50.0 * f64::from(j)))
        })
        .collect();
    let b = plate_with_holes(&centres, 2.0);
    let (coarse, round) = (coarse(&b), round(&b));
    for z in [0.0, 2.0] {
        assert!(
            boundary(&coarse, z) < 6 * centres.len(),
            "{}",
            boundary(&coarse, z)
        );
        let n = boundary(&round, z);
        let (rounder, chord) = (
            rim(&round, centres[0], 2.0, z).0,
            rim(&coarse, centres[0], 2.0, z).0,
        );
        assert!(rounder >= chord, "{rounder} < {chord}");
        assert!(
            n <= MAX_ANGLE_BOUNDARY,
            "{n} segments bound the face at z = {z}"
        );
    }
    let per_rim: Vec<usize> = centres
        .iter()
        .map(|c| rim(&round, *c, 2.0, 2.0).0)
        .collect();
    assert!(
        per_rim.iter().all(|n| *n == per_rim[0] && *n >= 3),
        "{:?}",
        &per_rim[..4]
    );
    assert!(round.triangles.len() < 4 * coarse.triangles.len());
    assert_eq!(open_sides(&round), 0);
    // A plate with few holes keeps the full angle.
    let few = plate_with_holes(&centres[..40], 2.0);
    assert!(rim(&self::round(&few), centres[0], 2.0, 2.0).0 >= 18);
}

/// The 1000-hole plate's kernel half that holds today: the display mesh is closed and every
/// rim is at least as round as the chord leaves it.
#[test]
fn a_face_crowded_with_holes_meshes_closed() {
    let centres: Vec<Point2> = (0..50)
        .flat_map(|i| {
            (0..20).map(move |j| q(30.0 + 60.0 * f64::from(i), 25.0 + 50.0 * f64::from(j)))
        })
        .collect();
    let b = plate_with_holes(&centres, 2.0);
    let (coarse, round) = (coarse(&b), round(&b));
    assert_eq!(open_sides(&round), 0);
    for z in [0.0, 2.0] {
        let (rounder, chord) = (
            rim(&round, centres[0], 2.0, z).0,
            rim(&coarse, centres[0], 2.0, z).0,
        );
        assert!(rounder >= chord, "{rounder} < {chord}");
    }
}

/// SolidCraft `a_case_reports_its_work_and_mesh` (`apps/solidcraft-cli/src/kernel_cases.rs`),
/// its kernel half: a closed 10 mm box meshes to 12 triangles (two per side) with no open
/// side, and its mesh holds 1000 mm³. (The case's work counters are SolidCraft's profiler.)
#[test]
fn a_case_reports_its_work_and_mesh() {
    let d = Document::default();
    let b = block(&xy(), [mm(10.0); 3], &d).unwrap().body;
    assert_eq!(b.faces().count(), 6);
    let m = mesh(&b, MeshTolerance::chord(0.05));
    assert_eq!(m.triangles.len(), 12);
    assert_eq!(open_sides(&m), 0);
    let v: f64 = m
        .triangles
        .iter()
        .map(|t| {
            let [a, c, e] = t.map(|k| m.positions[k as usize].to_vec());
            a.dot(c.cross(e)) / 6.0
        })
        .sum();
    assert!((v - 1000.0).abs() < 1e-9, "{v}");
}

/// SolidCraft's holed plate (`crates/exchange/tests/common/mod.rs` `holed_doc`): a 20 x 20 x
/// 10 box less a radius-3 hole through it along z at (10, 10), drawn here as one region.
fn holed_plate() -> Brep {
    let d = Document::default();
    let corners = [q(0.0, 0.0), q(20.0, 0.0), q(20.0, 20.0), q(0.0, 20.0)];
    let outer = (0..4)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect();
    let hole = vec![Segment::circle(q(10.0, 10.0), 3.0, Sense::Reversed)];
    let r = Region::new(outer, vec![hole], d.resolution()).unwrap();
    extrude(&r, &xy(), Span::new(mm(0.0), mm(10.0)), &d)
        .unwrap()
        .body
}

/// Whether the triangles of mesh face `face` have the side `v`-`w`.
fn face_has_side(m: &Mesh, face: usize, v: u32, w: u32) -> bool {
    m.triangles.iter().zip(&m.face_of).any(|(t, f)| {
        f.index() == face
            && (0..3).any(|k| {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                (a, b) == (v, w) || (a, b) == (w, v)
            })
    })
}

/// SolidCraft `edges_are_named_exact_and_traced_by_the_mesh` (`crates/exchange/tests/topology.rs`),
/// its kernel half: the holed plate's 12 box edges and 2 rim circles (and the hole wall's seam,
/// where its cylinder has one) are each drawn as a chain of triangle sides that both its faces
/// have, from its start vertex to its end vertex; a line's chain is its two ends, a rim's points
/// lie on the circle. (Names are SolidCraft's export.)
#[test]
fn edges_are_named_exact_and_traced_by_the_mesh() {
    let b = holed_plate();
    let m = mesh(&b, MeshTolerance::chord(0.01));
    assert_eq!(open_sides(&m), 0);
    let (mut lines, mut circles) = (0, 0);
    for e in b.edges() {
        let poly = m
            .edges
            .iter()
            .find(|p| scx_tess::edge_id(p.edge) == e.id())
            .unwrap_or_else(|| panic!("{:?} has no polyline", e.id()));
        assert!(poly.points.len() >= 2);
        let faces: Vec<usize> = e.fins().map(|f| face_index(f.face).index()).collect();
        assert_eq!(faces.len(), 2, "a manifold edge has two uses");
        for w in poly.points.windows(2) {
            for &f in &faces {
                assert!(
                    face_has_side(&m, f, w[0], w[1]),
                    "{:?} off face {f}",
                    e.id()
                );
            }
        }
        let at = |k: u32| m.positions[k as usize];
        let [s, t] = e.ends().map(|v| b.vertex(v).unwrap().point());
        assert!((at(poly.points[0]) - s).length() < 1e-9);
        assert!((at(*poly.points.last().unwrap()) - t).length() < 1e-9);
        let scx_brep::EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("{:?} is collapsed", e.id())
        };
        match curve {
            scx_curve::Curve::Line(_) => lines += 1,
            scx_curve::Curve::Circle(c) => {
                circles += 1;
                assert!((c.radius().mm() - 3.0).abs() < 1e-9);
                for &k in &poly.points {
                    let p = at(k);
                    assert!(((p.x - 10.0).hypot(p.y - 10.0) - 3.0).abs() < 1e-6);
                }
            }
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(circles, 2);
    // The 12 box edges, and the wall's seam where scx's cylinder has one.
    assert!(lines == 12 || lines == 13, "{lines}");
}

/// SolidCraft `corners_are_where_edges_end` (`crates/exchange/tests/topology.rs`), its kernel
/// half: the holed plate's corners are the box's 8 and the rims' (seam) ends; each is a mesh
/// vertex; a box corner has three edges.
#[test]
fn corners_are_where_edges_end() {
    let b = holed_plate();
    let m = mesh(&b, MeshTolerance::chord(0.01));
    let rims = b
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            )
        })
        .count();
    assert_eq!(rims, 2);
    // Each closed rim has one vertex: 8 + 2.
    assert_eq!(b.vertices().count(), 10);
    for v in b.vertices() {
        let p = v.point();
        assert!(
            m.positions.iter().any(|q| (*q - p).length() < 1e-9),
            "{p:?} is no mesh vertex"
        );
    }
    let corner = b
        .vertices()
        .find(|v| v.point().to_vec().length() < 1e-9)
        .unwrap();
    let at_corner = b
        .edges()
        .filter(|e| e.ends().contains(&corner.id()))
        .count();
    assert_eq!(at_corner, 3);
}
