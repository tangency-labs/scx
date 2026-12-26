// Written for solidcorex. Apache-2.0.
//! The faceted body (task ME2): truth from closed forms (a box's volume, a cavity's
//! difference), every vertex on the body by the closed-form distances, a gentle cylinder
//! that does not become one plane, and the refusals.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::faceted_volume;
use scx_mesh::{
    Faceted, Fit, MeshCause, MeshError, MeshRefusal, Proof, TriMesh, Weld, faceted,
    vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const ZONE: f64 = 1e-5;

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn run(mesh: &TriMesh, fit: f64, settings: &Settings) -> Result<Faceted, MeshError> {
    let (doc, stop) = (doc(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    faceted(
        mesh,
        Fit {
            deviation: Length::from_mm(fit),
        },
        &mut cx,
    )
}

fn build(mesh: &TriMesh) -> Faceted {
    run(mesh, 1e-3, &Settings::new()).unwrap()
}

/// The quad `a b c d` (counter-clockwise from outside) as an `n` by `n` grid of triangle
/// pairs.
fn quad(soup: &mut Vec<[Point3; 3]>, [a, b, c, d]: [Point3; 4], n: usize) {
    let at = |i: usize, j: usize| {
        let (s, t) = (i as f64 / n as f64, j as f64 / n as f64);
        let lo = a + (b - a) * s;
        let hi = d + (c - d) * s;
        lo + (hi - lo) * t
    };
    for i in 0..n {
        for j in 0..n {
            let (p00, p10, p11, p01) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            soup.push([p00, p10, p11]);
            soup.push([p00, p11, p01]);
        }
    }
}

/// The box from `lo` to `hi`, each face an `n` by `n` grid, facing out (or in, for a
/// cavity).
fn cuboid(lo: Point3, hi: Point3, n: usize, out: bool) -> Vec<[Point3; 3]> {
    let c = |i: usize| {
        p(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    };
    let faces = [
        [0, 2, 3, 1], // z = lo
        [4, 5, 7, 6], // z = hi
        [0, 1, 5, 4], // y = lo
        [2, 6, 7, 3], // y = hi
        [0, 4, 6, 2], // x = lo
        [1, 3, 7, 5], // x = hi
    ];
    let mut soup = Vec::new();
    for f in faces {
        let mut q = f.map(c);
        if !out {
            q.reverse();
        }
        quad(&mut soup, q, n);
    }
    soup
}

fn volume(body: &Brep) -> f64 {
    faceted_volume(body).unwrap()
}

fn assert_vertices_on(mesh: &TriMesh, body: &Brep) {
    let d = vertex_distances(mesh, body, &Stop::new()).unwrap();
    let worst = d.iter().map(|d| d.upper.mm()).fold(0.0, f64::max);
    assert!(worst <= ZONE, "a vertex {worst} from the body");
}

/// A box's corner moved out by `h` along x, inside the resolution: the two triangles of its
/// side stay one face, whose plane passes `h` from the corner. The uses there record it, so the
/// volume does not move with the point it is taken about (row PF7143): unrecorded, it moved by
/// that point's height times the open strip's area, half of `h` times the side.
#[test]
fn a_corner_moved_inside_the_resolution_leaks_no_volume() {
    let h = 4e-6;
    let mut soup = cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 1, true);
    for q in soup.iter_mut().flatten() {
        if *q == p(10.0, 10.0, 10.0) {
            q.x += h;
        }
    }
    let f = build(&mesh(&soup));
    assert_eq!(f.made.body.faces().len(), 6);
    let at = |z: f64| {
        let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let spec = scx_mass::MassSpec::new(accuracy).with_about(p(0.0, 0.0, z));
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let m = scx_mass::mass(&f.made.body, &spec, &mut Scratch::default(), budget, &stop);
        let m = m.unwrap();
        (m.volume, m.error.volume)
    };
    let (v, e) = at(0.0);
    // the moved side adds at most its whole area times `h`
    assert!((v - 1000.0).abs() <= 100.0 * h + e, "{v}");
    for z in [-1e3, 1e3] {
        let (far, off) = at(z);
        assert!(
            (far - v).abs() <= off + e,
            "about {z}: {far} against {v}, stated {off:e} and {e:e}"
        );
        assert!(off < 1e-4, "about {z}: stated {off:e}");
    }
}

fn assert_sources_cover(f: &Faceted, triangles: usize) {
    let mut all: Vec<usize> = f
        .made
        .faces
        .faces
        .iter()
        .flat_map(|s| s.triangles.iter().map(|t| t.index()))
        .collect();
    all.sort_unstable();
    assert_eq!(all, (0..triangles).collect::<Vec<_>>());
    assert_eq!(f.made.faces.faces.len(), f.made.body.faces().len());
}

fn proven(f: &Faceted) {
    assert!(
        matches!(f.proof, Proof::Proven { .. }),
        "not proven: {:?}",
        f.proof
    );
}

#[test]
fn a_cube_has_six_faces_and_volume_1000() {
    for n in [1, 4] {
        let soup = cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), n, true);
        let m = mesh(&soup);
        let f = build(&m);
        assert_eq!(f.made.body.faces().len(), 6, "n = {n}");
        assert_eq!(f.made.body.edges().len(), 12 * n, "n = {n}");
        assert_eq!(volume(&f.made.body), 1000.0);
        assert!(
            f.made
                .body
                .faces()
                .all(|face| matches!(face.surface(), Surface::Plane(_)))
        );
        assert!(f.made.body.vertices().all(|v| v.accuracy().is_none()));
        assert_vertices_on(&m, &f.made.body);
        assert_sources_cover(&f, soup.len());
        proven(&f);
    }
}

#[test]
fn a_cube_with_a_cavity_has_the_difference() {
    let mut soup = cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 2, true);
    soup.extend(cuboid(p(3.0, 3.0, 3.0), p(7.0, 7.0, 7.0), 1, false));
    let m = mesh(&soup);
    let f = build(&m);
    assert_eq!(f.made.body.faces().len(), 12);
    assert_eq!(volume(&f.made.body), 1000.0 - 64.0);
    assert_eq!(f.made.body.regions().filter(|r| r.is_solid()).count(), 1);
    assert_vertices_on(&m, &f.made.body);
    assert_sources_cover(&f, soup.len());
    proven(&f);

    // An island in the cavity, and a second body beside: nesting by winding, not order.
    let mut soup = cuboid(p(4.0, 4.0, 4.0), p(6.0, 6.0, 6.0), 1, true);
    soup.extend(cuboid(p(20.0, 0.0, 0.0), p(21.0, 1.0, 1.0), 1, true));
    soup.extend(cuboid(p(3.0, 3.0, 3.0), p(7.0, 7.0, 7.0), 1, false));
    soup.extend(cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 1, true));
    let m = mesh(&soup);
    let f = build(&m);
    assert_eq!(f.made.body.faces().len(), 24);
    assert_eq!(volume(&f.made.body), 1000.0 - 64.0 + 8.0 + 1.0);
    assert_eq!(f.made.body.regions().filter(|r| r.is_solid()).count(), 3);
    proven(&f);
}

/// The first `k` of `m` wall strips of a cylinder of `radius` and `height` about z (each
/// a pair of triangles, listed first), closed by a flat wall across the chord when
/// `k < m`, and caps fanned from the centre (whole) or from the first corner (part).
fn cylinder(radius: f64, height: f64, m: usize, k: usize) -> Vec<[Point3; 3]> {
    let ring = |i: usize, z: f64| {
        if i.is_multiple_of(m) {
            return p(radius, 0.0, z);
        }
        let a = TAU * (i % m) as f64 / m as f64;
        p(radius * cos(a), radius * sin(a), z)
    };
    let mut soup = Vec::new();
    let mut wall = |i: usize, j: usize| {
        let (a, b) = (ring(i, 0.0), ring(j, 0.0));
        let (c, d) = (ring(j, height), ring(i, height));
        soup.push([a, b, c]);
        soup.push([a, c, d]);
    };
    for i in 0..k {
        wall(i, i + 1);
    }
    if k < m {
        wall(k, 0);
        for i in 1..k {
            soup.push([ring(0, 0.0), ring(i + 1, 0.0), ring(i, 0.0)]);
            soup.push([ring(0, height), ring(i, height), ring(i + 1, height)]);
        }
    } else {
        for i in 0..m {
            soup.push([p(0.0, 0.0, 0.0), ring(i + 1, 0.0), ring(i, 0.0)]);
            soup.push([p(0.0, 0.0, height), ring(i, height), ring(i + 1, height)]);
        }
    }
    soup
}

#[test]
fn a_gentle_cylinder_does_not_become_one_plane() {
    // Strips 2π/4096 apart on a unit circle: each strip's sagitta is 2.9e-7 and the far
    // corner of its neighbour 2.4e-6 off its plane, both under the resolution, so faces
    // grown by comparing neighbours would drift round as one. A sixteenth of the strips,
    // closed by a chord wall, keeps the proof short.
    let (m, k) = (4096, 256);
    let soup = cylinder(1.0, 0.05, m, k);
    let tm = mesh(&soup);
    let f = build(&tm);
    let walls = f.made.body.faces().len() - 3;
    assert!(walls > k / 12, "{walls} wall faces");
    assert!(walls < k / 2, "{walls} wall faces");
    // No face spans more than the angle whose sagitta is the resolution, twice over.
    let span = 2.0 * (2.0 * ZONE).sqrt() * 1.01;
    for s in &f.made.faces.faces {
        let strips = s.triangles.iter().filter(|t| t.index() < 2 * k).count() / 2;
        assert!(
            strips as f64 * TAU / m as f64 <= span,
            "a face of {strips} wall strips"
        );
    }
    assert_vertices_on(&tm, &f.made.body);
    assert_sources_cover(&f, soup.len());
    // The records: each at most the resolution plus rounding.
    for v in f.made.body.vertices() {
        assert!(
            v.accuracy()
                .is_none_or(|a| a.acc.length().mm() <= ZONE * 1.001)
        );
    }
    proven(&f);

    // A coarser cylinder is one face per strip.
    let soup = cylinder(100.0, 10.0, 64, 64);
    let f = build(&mesh(&soup));
    assert_eq!(f.made.body.faces().len(), 66);
}

#[test]
fn far_from_the_origin_the_vertices_are_the_mesh_s() {
    // The pin's representable_large_offsets_keep_the_source_geometry (MR/tests.rs:939).
    let shift = Vec3::new(1e9, 0.0, 0.0);
    let soup: Vec<_> = cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 1, true)
        .iter()
        .map(|t| t.map(|q| q + shift))
        .collect();
    let m = mesh(&soup);
    let f = run(&m, 1e-2, &Settings::new()).unwrap();
    assert_eq!(f.made.body.faces().len(), 6);
    assert!(f.made.body.vertices().all(|v| v.point().x >= 1e9));
    for v in f.made.body.vertices() {
        assert!(m.positions().contains(&v.point()));
    }
}

#[test]
fn refusals_and_endings_are_typed() {
    let soup = cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 1, true);
    let m = mesh(&soup);
    assert!(matches!(
        run(&m, 1e-7, &Settings::new()),
        Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
    ));
    // Not closed.
    let open = mesh(&soup[1..]);
    assert!(matches!(
        run(&open, 1e-3, &Settings::new()),
        Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
    ));
    // Turned inside out.
    let inverted = mesh(&cuboid(p(0.0, 0.0, 0.0), p(1.0, 1.0, 1.0), 1, false));
    assert!(matches!(
        run(&inverted, 1e-3, &Settings::new()),
        Err(MeshError::Refused(MeshRefusal::InsideOut { .. }))
    ));
    // A solid and a cavity on the same triangles: no vertex tells which holds which.
    let mut same = soup.clone();
    same.extend(cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 1, false));
    let r = weld(&same, Weld::Exact, &doc()).map(|m| run(&m, 1e-3, &Settings::new()));
    assert!(!matches!(r, Ok(Ok(_))), "{r:?}");
    // A side shorter than the resolution.
    let tiny = mesh(&cuboid(p(0.0, 0.0, 0.0), p(1e-6, 1.0, 1.0), 1, true));
    assert!(matches!(
        run(&tiny, 1e-3, &Settings::new()),
        Err(MeshError::Refused(MeshRefusal::ShortEdge { .. }))
    ));
    assert!(matches!(
        run(&m, 1e-3, &Settings::new().with_budget(10)),
        Err(MeshError::Exhausted(_))
    ));
    let (doc, stop) = (doc(), Stop::new());
    stop.set();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        faceted(
            &m,
            Fit {
                deviation: Length::from_mm(1e-3)
            },
            &mut cx
        ),
        Err(MeshError::Stopped)
    ));
}

/// The pyramid on a concave quadrilateral of [`coplanar_triangles_facing_opposite_ways_stay_separate_faces`].
fn folded_pyramid(turn: f64, host_first: bool) -> Vec<[Point3; 3]> {
    let (c, s) = (cos(turn), sin(turn));
    let v = [
        p(0.0, 0.0, 0.0),
        p(5.0, 8.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(5.0, 2.0, 0.0),
        p(5.0, 4.0, 6.0),
    ]
    .map(|q| p(q.x + 0.1, c * q.y - s * q.z + 0.3, s * q.y + c * q.z + 0.7));
    let mut order = [
        [0, 2, 3],
        [0, 1, 2],
        [1, 0, 4],
        [2, 1, 4],
        [3, 2, 4],
        [0, 3, 4],
    ];
    if host_first {
        order.swap(0, 1);
    }
    order.iter().map(|t| t.map(|i: usize| v[i])).collect()
}

/// The pin's #24237 (`coplanar_triangles_facing_opposite_ways_stay_separate_faces`): a
/// pyramid on a concave quadrilateral, its base split along the outside diagonal, so the small
/// base triangle lies inside the large one and faces the other way, a fold in the base plane.
/// Listed first, it must not join the large one: the body is the pyramid on the 40 mm2
/// triangle less the 10 mm2 one, its apex 6 above, volume 30 x 6 / 3.
#[test]
fn coplanar_triangles_facing_opposite_ways_stay_separate_faces() {
    for host_first in [false, true] {
        let soup = folded_pyramid(0.0, host_first);
        let m = mesh(&soup);
        let f = run(&m, 0.05, &Settings::new()).unwrap();
        assert_eq!(f.made.body.faces().len(), 5, "host first {host_first}");
        assert!((volume(&f.made.body) - 60.0).abs() <= 1e-7 * 60.0);
        assert_vertices_on(&m, &f.made.body);
        assert_sources_cover(&f, soup.len());
        proven(&f);
    }
}

/// SolidCraft's `a_folded_sliver_refusal_names_the_failed_check` (the pin refuses it): the
/// pyramid with its fold's corner at (5, 1e-5, 0), so the fold is a sliver 1e-5 high. It
/// cancels exactly against its host, as the wider fold does: the body is the pyramid on the
/// quadrilateral (0, 0), (5, 8), (10, 0), (5, 1e-5), of area 40 - 5e-5, apex 6 above, so
/// 5 faces and volume (40 - 5e-5) x 6 / 3.
#[test]
fn a_folded_sliver_cancels_into_its_host() {
    let v = [
        p(0.0, 0.0, 0.0),
        p(5.0, 8.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(5.0, 1e-5, 0.0),
        p(5.0, 4.0, 6.0),
    ];
    let soup: Vec<[Point3; 3]> = [
        [0, 2, 3],
        [0, 1, 2],
        [1, 0, 4],
        [2, 1, 4],
        [3, 2, 4],
        [0, 3, 4],
    ]
    .iter()
    .map(|t| t.map(|i: usize| v[i]))
    .collect();
    let m = mesh(&soup);
    let f = run(&m, 0.05, &Settings::new()).unwrap();
    assert_eq!(f.made.body.faces().len(), 5);
    let truth = (40.0 - 5e-5) * 2.0;
    assert!((volume(&f.made.body) - truth).abs() <= 1e-9 * truth);
    assert_vertices_on(&m, &f.made.body);
    assert_sources_cover(&f, soup.len());
    proven(&f);
}

/// The same pyramid tilted 0.3 about x and moved off the origin: the fold and its host are within the resolution of
/// one plane but not exactly in one (the turned coordinates are rounded), so the fold is not
/// cancelled and the mesh is refused, typed.
#[test]
fn a_fold_not_exactly_in_its_hosts_plane_is_refused() {
    let m = mesh(&folded_pyramid(0.3, false));
    let got = run(&m, 0.05, &Settings::new());
    assert!(
        matches!(
            got,
            Err(MeshError::Unsupported(MeshCause::FoldedFace { .. }))
        ),
        "{:?}",
        got.err()
    );
}

/// A 4 x 4 x 1 block with a square pit in its top, turned 45 deg, corners (2, 0), (3, 1),
/// (2, 2), (1, 1) and its apex (2, 1, 0.5): the pit's corner (2, 0, 1) lies on the top's
/// front edge, so the top meets itself there, two of its wedges between the pit and the
/// front wall. As in the pin's grouping (`faceted::build`, PF4704) the top is one face,
/// whatever order its triangles grow in, its loop turning through each wedge at that corner:
/// 10 faces (top, bottom, 4 walls, 4 pit sides), volume 16 - 2 x 0.5 / 3.
#[test]
fn a_face_that_meets_itself_at_a_corner_is_one_face() {
    let top = |x: f64, y: f64| p(x, y, 1.0);
    let apex = p(2.0, 1.0, 0.5);
    let tops = [
        [top(0.0, 0.0), top(2.0, 0.0), top(1.0, 1.0)],
        [top(0.0, 0.0), top(1.0, 1.0), top(0.0, 4.0)],
        [top(1.0, 1.0), top(2.0, 2.0), top(0.0, 4.0)],
        [top(2.0, 2.0), top(4.0, 4.0), top(0.0, 4.0)],
        [top(2.0, 2.0), top(3.0, 1.0), top(4.0, 4.0)],
        [top(3.0, 1.0), top(4.0, 0.0), top(4.0, 4.0)],
        [top(3.0, 1.0), top(2.0, 0.0), top(4.0, 0.0)],
    ];
    let pit = [
        [top(1.0, 1.0), top(2.0, 0.0), apex],
        [top(2.0, 0.0), top(3.0, 1.0), apex],
        [top(3.0, 1.0), top(2.0, 2.0), apex],
        [top(2.0, 2.0), top(1.0, 1.0), apex],
    ];
    let front = [
        [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), top(2.0, 0.0)],
        [p(0.0, 0.0, 0.0), top(2.0, 0.0), top(0.0, 0.0)],
        [p(4.0, 0.0, 0.0), top(4.0, 0.0), top(2.0, 0.0)],
    ];
    // The bottom and the other three walls, from the block's own faces.
    let block = cuboid(p(0.0, 0.0, 0.0), p(4.0, 4.0, 1.0), 1, true);
    for first_wedge_last in [false, true] {
        let mut soup: Vec<[Point3; 3]> = Vec::new();
        soup.extend(tops);
        if first_wedge_last {
            soup.rotate_left(1);
        }
        soup.extend(pit);
        soup.extend(front);
        soup.extend(&block[..2]);
        soup.extend(&block[6..]);
        let m = mesh(&soup);
        let f = run(&m, 0.05, &Settings::new()).unwrap();
        assert_eq!(
            f.made.body.faces().len(),
            10,
            "first wedge last {first_wedge_last}"
        );
        let truth = 16.0 - 2.0 * 0.5 / 3.0;
        let v = volume(&f.made.body);
        assert!(
            (v - truth).abs() <= 1e-9 * truth,
            "volume {v}, truth {truth}"
        );
        assert_vertices_on(&m, &f.made.body);
        assert_sources_cover(&f, soup.len());
        proven(&f);
    }
}

/// Row KC-8: [`mesh_boolean`] (SolidCraft's `faceted_boolean`): a block less, and with, a mesh
/// cube over its corner, by the closed-form volumes; each tool face reads back to the mesh
/// triangles it stands for.
#[test]
fn a_block_less_a_mesh_cube_over_its_corner_has_the_closed_form_volume() {
    use scx_boolean::BooleanOp;
    use scx_mesh::mesh_boolean;
    use scx_num::frame::Frame;
    let d = doc();
    let block =
        scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &d).unwrap();
    let lo = block
        .body
        .vertices()
        .fold(p(f64::INFINITY, f64::INFINITY, f64::INFINITY), |a, v| {
            let b = v.point();
            p(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z))
        });
    let corner = p(lo.x + 5.0, lo.y + 5.0, lo.z + 5.0);
    let far = p(corner.x + 10.0, corner.y + 10.0, corner.z + 10.0);
    let tool = mesh(&cuboid(corner, far, 2, true));
    for (op, want) in [
        (BooleanOp::Subtract, 875.0),
        (BooleanOp::Union, 1875.0),
        (BooleanOp::Intersect, 125.0),
    ] {
        let (stop, settings) = (Stop::new(), Settings::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let got = mesh_boolean(
            &block.body,
            &tool,
            op,
            Fit {
                deviation: Length::from_mm(1e-3),
            },
            &mut cx,
        )
        .unwrap();
        assert!((volume(&got.done.body) - want).abs() < 1e-9, "{op:?}");
        assert_eq!(got.faces.faces.len(), 6);
        assert!(got.faces.faces.iter().all(|f| f.triangles.len() == 8));
        assert_eq!(got.tool.faces().count(), 6);
    }
    // An open mesh is refused as the faceted body refuses it.
    let mut open = cuboid(corner, far, 1, true);
    open.pop();
    let (stop, settings) = (Stop::new(), Settings::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let refused = mesh_boolean(
        &block.body,
        &mesh(&open),
        BooleanOp::Subtract,
        Fit {
            deviation: Length::from_mm(1e-3),
        },
        &mut cx,
    );
    assert!(
        matches!(
            refused,
            Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
        ),
        "{refused:?}"
    );
}

/// A triangle of no area, its third corner on the side it shares with the base, is taken out and
/// the base split there (row PF7346; it was refused before): the tetrahedron over a base of 1 mm2
/// and 1 mm high.
#[test]
fn a_triangle_of_no_area_is_taken_out() {
    let (a, b) = (p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let (mid, top, apex) = (p(1.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(1.0, 0.5, 1.0));
    let soup = [
        [b, mid, a],
        [top, b, a],
        [apex, a, mid],
        [apex, mid, b],
        [apex, b, top],
        [apex, top, a],
    ];
    let f = build(&mesh(&soup));
    assert_eq!(f.made.body.faces().count(), 4);
    assert!((volume(&f.made.body) - 1.0 / 3.0).abs() < 1e-12);
    assert!(f.made.body.removed().is_empty());
    assert_sources_cover(&f, 6);
}

/// The pin's `notched_prism` (#34327): 10 x 10 x 10 less a 6 x 6 notch at its corner (10, 10),
/// 640 mm3.
fn notched_prism() -> Vec<[Point3; 3]> {
    let ring = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 4.0),
        (4.0, 4.0),
        (4.0, 10.0),
        (0.0, 10.0),
    ];
    let at = |i: usize, z: f64| p(ring[i].0, ring[i].1, z);
    let mut soup = Vec::new();
    for i in 1..5 {
        soup.push([at(0, 0.0), at(i + 1, 0.0), at(i, 0.0)]);
        soup.push([at(0, 10.0), at(i, 10.0), at(i + 1, 10.0)]);
    }
    for i in 0..6 {
        let j = (i + 1) % 6;
        soup.push([at(i, 0.0), at(j, 0.0), at(j, 10.0)]);
        soup.push([at(i, 0.0), at(j, 10.0), at(i, 10.0)]);
    }
    soup
}

/// The soup with its last 12 triangles (a box) starting at each of them in turn, as meshes.
fn box_orders(soup: &[[Point3; 3]]) -> Vec<TriMesh> {
    (0..12)
        .map(|start| {
            let mut turned = soup.to_vec();
            let first = turned.len() - 12;
            turned[first..].rotate_left(start);
            mesh(&turned)
        })
        .collect()
}

/// What a mesh gave: the volume of a body with no finding of the Full check, or why not.
#[derive(Debug, PartialEq)]
enum Got {
    Sound(f64),
    Findings(String),
    /// How deep, in mm.
    Crosses(f64),
    Refused(String),
}

fn got(body: Result<Brep, MeshError>) -> Got {
    let body = match body {
        Ok(body) => body,
        Err(MeshError::Refused(MeshRefusal::ShellsCross { depth, .. })) => {
            return Got::Crosses(depth.mm());
        }
        Err(e) => return Got::Refused(format!("{e:?}")),
    };
    let doc = doc();
    let mut plain = PlainCx::new();
    let full = scx_check::check(&body, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(&body, accuracy, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    if full.is_clean() {
        Got::Sound(v)
    } else {
        Got::Findings(format!("volume {v}, {:?}", full.list))
    }
}

/// Whether both are refused as crossing, `least` to `most` mm deep.
fn crossing(got: &[Got; 2], least: f64, most: f64) -> bool {
    got.iter()
        .all(|g| matches!(g, Got::Crosses(d) if (least..=most).contains(d)))
}

/// What the mesh gives as facets, and reconstructed.
fn outcomes(m: &TriMesh) -> [Got; 2] {
    let doc = doc();
    let fit = |mm: f64| Fit {
        deviation: Length::from_mm(mm),
    };
    let facets = faceted(m, fit(1e-3), &mut PlainCx::new().cx(&doc)).map(|f| f.made.body);
    let made = scx_mesh::reconstruct(m, fit(0.05), &mut PlainCx::new().cx(&doc)).map(|r| r.body);
    [got(facets), got(made)]
}

/// Whether both are sound bodies of the volume `want` within `within`.
fn both(got: &[Got; 2], want: f64, within: f64) -> bool {
    got.iter()
        .all(|g| matches!(g, Got::Sound(v) if (v - want).abs() <= within))
}

/// The pin's `a_cavity_that_crosses_its_solid_is_refused_in_every_facet_order` (#34327): a
/// cavity with one part in the prism and one in its notch is no cavity of it, whichever facet
/// comes first, alone, beside a second solid, and with a solid 100 km away.
#[test]
fn a_cavity_that_crosses_its_solid_is_refused_in_every_facet_order() {
    let mut notch = notched_prism();
    notch.extend(cuboid(p(1.0, 1.0, 4.0), p(7.0, 7.0, 6.0), 1, false));
    let mut beside = cuboid(p(20.0, 20.0, 20.0), p(30.0, 30.0, 30.0), 1, true);
    beside.extend(notch.iter().copied());
    let mut far = cuboid(p(1e8, 20.0, 20.0), p(1e8 + 10.0, 30.0, 30.0), 1, true);
    far.extend(notch.iter().copied());
    let mut built = Vec::new();
    for (name, soup) in [("notch", notch), ("two solids", beside), ("far", far)] {
        for (start, m) in box_orders(&soup).iter().enumerate() {
            let got = outcomes(m);
            // No facet of the cavity is longer than its diagonal.
            if !crossing(&got, 1.0, 9.0) {
                built.push((name, start, got));
            }
        }
    }
    assert!(built.is_empty(), "{built:?}");
}

/// The pin's `a_cavity_that_touches_its_solid_keeps_its_material` (#34327): cavities inside the
/// prism, clear of it or touching it, leave 640 mm3 less their own volume in every facet order.
#[test]
fn a_cavity_that_touches_its_solid_keeps_its_material() {
    let mut wrong = Vec::new();
    for (name, lo, hi) in [
        ("clear of it", p(1.0, 1.0, 4.0), p(3.0, 3.0, 6.0)),
        ("on a face", p(1.0, 1.0, 4.0), p(3.0, 3.0, 10.0)),
        (
            "along an edge of the notch",
            p(1.0, 1.0, 4.0),
            p(4.0, 4.0, 6.0),
        ),
        (
            "against a wall of the notch",
            p(1.0, 5.0, 4.0),
            p(4.0, 7.0, 6.0),
        ),
    ] {
        let mut soup = notched_prism();
        soup.extend(cuboid(lo, hi, 1, false));
        let d = hi - lo;
        let want = 640.0 - d.x * d.y * d.z;
        for (start, m) in box_orders(&soup).iter().enumerate() {
            let got = outcomes(m);
            if !both(&got, want, 1e-6) {
                wrong.push((name, start, got));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// The pin's `a_cavity_with_a_corner_in_a_bar_stays_in_its_block_in_every_facet_order` and its
/// bar through the wall of a hollow block (#34327): a cavity whole in its block is the block's,
/// though a bar crosses it, and the block and the bar are one solid. The bar of 16 x 2 x 2 has 40
/// outside the block and 1 in the cavity (or 6), the other 40 outside and 20 in it.
#[test]
fn a_cavity_with_a_corner_in_a_bar_stays_in_its_block_in_every_facet_order() {
    let mut wrong = Vec::new();
    for (name, x, bar, want) in [
        (
            "corner",
            5.0,
            (p(-10.0, 4.0, 14.0), p(6.0, 6.0, 16.0)),
            7041.0,
        ),
        (
            "on its wall",
            0.0,
            (p(-10.0, 4.0, 14.0), p(6.0, 6.0, 16.0)),
            6546.0,
        ),
        (
            "through",
            5.0,
            (p(10.0, 9.0, 9.0), p(30.0, 11.0, 11.0)),
            7060.0,
        ),
    ] {
        let mut soup = cuboid(p(0.0, 0.0, 0.0), p(20.0, 20.0, 20.0), 1, true);
        soup.extend(cuboid(bar.0, bar.1, 1, true));
        soup.extend(cuboid(p(x, 5.0, 5.0), p(15.0, 15.0, 15.0), 1, false));
        for (start, m) in box_orders(&soup).iter().enumerate() {
            let got = outcomes(m);
            if !both(&got, want, 1e-6) {
                wrong.push((name, start, got));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// A file's name, how it rounds a coordinate, and by how much at most.
type File<'a> = (&'a str, &'a dyn Fn(f64) -> f64, f64);

/// The pin's `a_cavity_that_touched_its_solid_before_the_file_was_rounded_is_not_a_crossing`
/// (#34327): a cavity on a wall of the notch, turned and written as files write it. Its corners
/// pass through the wall by up to the file's rounding. In single precision that is within the
/// resolution, and the cavity touches its solid. In text it can be more; the pin still takes it
/// for a touch, but nothing in the mesh says it was one: it crosses, or it is in the solid and
/// made as it is, the same in every facet order.
///
/// 640 - 3 x 2 x 2 = 628 before rounding. Only x and y are rounded, each by at most `delta`, so a
/// corner moves by at most `sqrt(2) delta` and the volume by at most the walls' area, 40 x 10 of
/// the prism and 10 x 2 of the cavity, times that.
#[test]
fn a_cavity_on_a_wall_keeps_its_side_in_a_rounded_file() {
    let mut soup = notched_prism();
    soup.extend(cuboid(p(1.0, 5.0, 4.0), p(4.0, 7.0, 6.0), 1, false));
    let digits = |c: f64| format!("{c:.5e}").parse::<f64>().unwrap();
    // The largest coordinate turned is under 15, the prism's diagonal.
    let files: [File<'_>; 4] = [
        (
            "single precision",
            &|c| f64::from(c as f32),
            15.0 * f64::from(f32::EPSILON),
        ),
        ("3 decimals", &|c| (c * 1e3).round() / 1e3, 5e-4),
        ("4 decimals", &|c| (c * 1e4).round() / 1e4, 5e-5),
        ("6 significant digits", &digits, 15.0 * 5e-6),
    ];
    let mut wrong = Vec::new();
    for (file, round, delta) in files {
        // Of the pin's 11 angles, with 3 and 4 decimals: built and refused, refused both, both built.
        for step in [1, 2, 7] {
            let angle = f64::from(step) * 0.5;
            let turned: Vec<[Point3; 3]> = soup
                .iter()
                .map(|t| {
                    t.map(|q| {
                        let (s, c) = (sin(angle), cos(angle));
                        p(round(c * q.x - s * q.y), round(s * q.x + c * q.y), q.z)
                    })
                })
                .collect();
            let moved = 420.0 * 2f64.sqrt() * delta;
            let all: Vec<[Got; 2]> = box_orders(&turned).iter().map(outcomes).collect();
            let built = all.iter().all(|got| both(got, 628.0, moved));
            // Two corners moved, each by at most `sqrt(2) delta`.
            let most = 2.0 * 2f64.sqrt() * delta;
            let crosses = all.iter().all(|got| crossing(got, 1e-5, most));
            if !built && (file == "single precision" || !crosses) {
                wrong.push((file, step, all));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong: {:?}",
        wrong.len(),
        wrong.first()
    );
}

/// A pocket whose mouth lies on the cube's face is a recess, 1000 - 64, its rim one with the
/// face's; 1e-3 past the face, a hundred times the resolution, it crosses the cube. In every facet
/// order, and as far as 10 m away.
#[test]
fn a_pocket_flush_with_a_face_is_open_and_one_past_it_crosses() {
    let mut wrong = Vec::new();
    for at in [0.0, 1e4] {
        for (end, sound) in [(10.0, true), (10.001, false)] {
            let mut soup = cuboid(p(at, 0.0, 0.0), p(at + 10.0, 10.0, 10.0), 1, true);
            soup.extend(cuboid(
                p(at + 6.0, 3.0, 3.0),
                p(at + end, 7.0, 7.0),
                1,
                false,
            ));
            for (start, m) in box_orders(&soup).iter().enumerate() {
                let got = outcomes(m);
                let right = if sound {
                    both(&got, 936.0, 1e-6)
                } else {
                    crossing(&got, 1e-3 - 1e-9, 1e-3 + 1e-9)
                };
                if !right {
                    wrong.push((at, end, start, got));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// A cavity 1.8e-5 thick across a wall of the cube, half of it either side, has no side to be on:
/// refused by both, whichever of its facets comes first.
#[test]
fn a_cavity_thinner_than_the_resolution_across_a_wall_is_refused_in_every_facet_order() {
    let mut soup = cuboid(p(0.0, 0.0, 0.0), p(10.0, 10.0, 10.0), 1, true);
    let (lo, hi) = (p(10.0 - 9e-6, 1.0, 4.0), p(10.0 + 9e-6, 2.0, 5.0));
    soup.extend(cuboid(lo, hi, 1, false));
    let got: Vec<[Got; 2]> = box_orders(&soup).iter().map(outcomes).collect();
    let meets = |g: &Got| matches!(g, Got::Refused(why) if why.contains("ShellsMeet"));
    assert!(got.iter().flatten().all(meets), "{got:?}");
}
