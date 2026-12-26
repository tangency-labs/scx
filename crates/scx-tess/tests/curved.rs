// Written for solidcorex. Apache-2.0.
//! Curved faces (research 72 TS3): every MK2 primitive (cylinder, frustum, apex cone either
//! way up, sphere, torus) and an MK3 extrusion with circular holes give meshes that the T13
//! oracle (`scx_testkit::mesh`) passes, closed, manifold, outward and unfolded; every vertex
//! on its surface; every triangle's sampled points within its face's stated chord bound,
//! measured against the closed-form surface; each face's stated bound within the spec's
//! chord; each enclosed volume within chord times area of the closed form; each edge
//! polyline segment a triangle side on both its faces (the crack statement); the same body
//! twice the same mesh; budget and stop end the work.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::collections::HashMap;
use std::f64::consts::PI;

use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::tan;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_tess::{Mesh, TessError, TessSpec, tessellate, tessellate_faces};
use scx_testkit::bodies::made::{Span, cone, cylinder, extrude, sphere, torus};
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

/// Far from the origin, its axes along no coordinate direction.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Resolution::DEFAULT).unwrap()
}

fn mesh_of(body: &Brep, spec: &TessSpec) -> Mesh {
    tessellate(body, spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// A body, its closed-form volume and area.
struct Case {
    name: String,
    body: Brep,
    volume: f64,
    area: f64,
}

/// Every MK2 primitive on `frame`.
fn primitives(frame: &Frame, tag: &str) -> Vec<Case> {
    let d = Document::default();
    let (r, h) = (5.0, 10.0);
    let frustum = |r0: f64, r1: f64| {
        let s = sqrt(h * h + (r1 - r0) * (r1 - r0));
        (
            PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1),
            PI * (r0 + r1) * s + PI * (r0 * r0 + r1 * r1),
        )
    };
    let mut out = Vec::new();
    let mut add = |name: &str, body: Brep, (volume, area): (f64, f64)| {
        out.push(Case {
            name: format!("{tag} {name}"),
            body,
            volume,
            area,
        });
    };
    add(
        "cylinder",
        cylinder(frame, mm(r), mm(h), &d).unwrap().body,
        (PI * r * r * h, 2.0 * PI * r * h + 2.0 * PI * r * r),
    );
    add(
        "frustum",
        cone(frame, [mm(4.0), mm(1.5)], mm(h), &d).unwrap().body,
        frustum(4.0, 1.5),
    );
    add(
        "apex up",
        cone(frame, [mm(4.0), mm(0.0)], mm(h), &d).unwrap().body,
        frustum(4.0, 0.0),
    );
    add(
        "apex down",
        cone(frame, [mm(0.0), mm(3.0)], mm(h), &d).unwrap().body,
        frustum(0.0, 3.0),
    );
    add(
        "sphere",
        sphere(frame, mm(7.0), &d).unwrap().body,
        (4.0 / 3.0 * PI * 343.0, 4.0 * PI * 49.0),
    );
    let (big, small) = (10.0, 3.0);
    add(
        "torus",
        torus(frame, mm(big), mm(small), &d).unwrap().body,
        (
            2.0 * PI * PI * big * small * small,
            4.0 * PI * PI * big * small,
        ),
    );
    // The horn torus (MK4b): the tube meets the axis at a pole.
    let horn = 6.0;
    add(
        "horn torus",
        torus(frame, mm(horn), mm(horn), &d).unwrap().body,
        (
            2.0 * PI * PI * horn * horn * horn,
            4.0 * PI * PI * horn * horn,
        ),
    );
    out
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn square(h: f64) -> Vec<Segment> {
    let pts = [p(-h, -h), p(h, -h), p(h, h), p(-h, h)];
    (0..4)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % 4]))
        .collect()
}

/// A 30 mm square with two circular holes and a slot of two lines and two arcs, 4 mm deep
/// (face.rs's `round_holes`), with its closed-form volume and area.
fn round_holes(frame: &Frame, tag: &str) -> Case {
    let holes = vec![
        vec![Segment::circle(p(-7.0, -7.0), 3.0, Sense::Reversed)],
        vec![Segment::circle(p(7.0, -7.0), 0.5, Sense::Forward)],
        vec![
            Segment::line(p(-6.0, 5.0), p(6.0, 5.0)),
            Segment::arc(p(6.0, 7.0), p(6.0, 5.0), p(6.0, 9.0), Sense::Forward),
            Segment::line(p(6.0, 9.0), p(-6.0, 9.0)),
            Segment::arc(p(-6.0, 7.0), p(-6.0, 9.0), p(-6.0, 5.0), Sense::Forward),
        ],
    ];
    let d = Document::default();
    let r = Region::new(square(15.0), holes, d.resolution()).unwrap();
    let body = extrude(&r, frame, Span::new(mm(-1.0), mm(3.0)), &d)
        .unwrap()
        .body;
    let (h, depth) = (4.0, 4.0);
    let cut = PI * 9.0 + PI * 0.25 + (12.0 * 4.0 + PI * 4.0);
    let rims = 2.0 * PI * 3.0 + 2.0 * PI * 0.5 + (24.0 + 2.0 * PI * 2.0) + 120.0;
    Case {
        name: format!("{tag} round holes"),
        body,
        volume: (900.0 - cut) * h,
        area: 2.0 * (900.0 - cut) + rims * depth,
    }
}

fn adapt(mesh: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: mesh.triangles.clone(),
    }
}

/// The distance from `q` to the face's surface, in closed form in its own frame.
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
        Surface::Cone(s) => {
            let (x, y, z) = local(s.frame());
            let k = tan(s.half_angle());
            // The meridian line `rho = r + k z`; near the surface, its distance.
            (sqrt(x * x + y * y) - s.radius().mm() - k * z).abs() / sqrt(1.0 + k * k)
        }
        Surface::Sphere(s) => {
            let (x, y, z) = local(s.frame());
            (sqrt(x * x + y * y + z * z) - s.radius().mm()).abs()
        }
        Surface::Torus(s) => {
            let (x, y, z) = local(s.frame());
            let w = sqrt(x * x + y * y) - s.major().mm();
            (sqrt(w * w + z * z) - s.minor().mm()).abs()
        }
        _ => panic!("no closed form"),
    }
}

/// Points of triangle `abc` at fixed barycentric weights: its centroid, side midpoints and
/// the centroids of its corner sub-triangles.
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

/// Every check of the module doc, on one body at one chord.
fn check(case: &Case, chord: f64) {
    check_spec(case, chord, &spec(chord));
}

/// [`check`] under the spec `s`, of chord `chord`.
fn check_spec(case: &Case, chord: f64, s: &TessSpec) {
    let name = format!("{} at {chord}", case.name);
    let mesh = mesh_of(&case.body, s);
    let m = adapt(&mesh);
    let horn = case.name.ends_with("horn torus");
    // A horn torus's pole is the tip of two needles (the surface there is `rho = z^2 / 2R`):
    // the fan of triangles round it turns by less than a degree at fine chords, which is no
    // fold of the surface, so its dihedral limit is off.
    let limits = oracle::Limits {
        fold_cos: if horn {
            -1.0
        } else {
            oracle::Limits::default().fold_cos
        },
        ..oracle::Limits::default()
    };
    let mut v = oracle::violations(&m, limits);
    // A horn torus's pole is a pinch: two lobes meet at one vertex, the one violation it has.
    if horn {
        assert!(
            matches!(v[..], [oracle::Violation::NonManifoldVertex { .. }]),
            "{name}: {v:?}"
        );
        v.clear();
    }
    assert!(v.is_empty(), "{name}: {v:?}");
    let gap = oracle::volume_gap(&m, case.volume, oracle::chord_bound(chord, case.area));
    assert!(gap.holds(), "{name}: {gap:?}");
    assert_eq!(mesh.triangles.len(), mesh.face_of.len());
    assert_eq!(mesh.triangles.len(), mesh.normals.len());

    let bound: HashMap<FaceId, f64> = mesh
        .chord_bound
        .iter()
        .map(|&(f, b)| (scx_tess::face_id(f), b.mm()))
        .collect();
    for face in case.body.faces() {
        let b = bound[&face.id()];
        assert!(b <= chord * (1.0 + 1e-9), "{name} {}: bound {b}", face.id());
    }
    // A vertex is on its surface to the frame's rounding; a triangle's points within its
    // face's bound, to the same.
    let scale = 1e-9 * (1.0 + Point3::ORIGIN.distance(mesh.positions[0]));
    for ((t, f), normals) in mesh.triangles.iter().zip(&mesh.face_of).zip(&mesh.normals) {
        let face = case.body.face(scx_tess::face_id(*f)).unwrap();
        let surface = face.surface();
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        for q in [a, b, c] {
            let d = distance(surface, q);
            assert!(d <= scale, "{name} {f:?}: vertex {d} off");
        }
        let limit = bound[&scx_tess::face_id(*f)] + scale;
        for q in samples(a, b, c) {
            let d = distance(surface, q);
            assert!(d <= limit, "{name} {f:?}: {d} past {limit}");
        }
        // The triangle faces the way its corner normals do.
        let n = (b - a).cross(c - a);
        for nk in normals {
            assert!(
                n.dot(*nk) > 0.0,
                "{name} {f:?}: a triangle against its normals {:?} {n:?} {normals:?}",
                [a, b, c]
            );
        }
    }
    // The crack statement: each polyline segment is a triangle side on every face of its
    // edge, once, so both faces meet on it.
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
        let edge = case.body.edge(scx_tess::edge_id(line.edge)).unwrap();
        let mut faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        faces.sort_unstable();
        for w in line.points.windows(2) {
            if w[0] == w[1] {
                continue;
            }
            let mut on = sides
                .get(&(w[0].min(w[1]), w[0].max(w[1])))
                .cloned()
                .unwrap_or_default();
            on.sort_unstable();
            assert_eq!(on, faces, "{name}: segment {w:?} of {:?}", line.edge);
        }
    }
}

#[test]
fn every_primitive_is_closed_on_its_surfaces_and_within_the_chord() {
    for (tag, f) in [("at", at()), ("tilted", tilted())] {
        for case in primitives(&f, tag) {
            for chord in [0.1, 0.01, 0.001] {
                check(&case, chord);
            }
        }
    }
}

/// The pin's `a_small_cylinder_mesh_stays_closed_at_a_coarse_chord` (its
/// `overlapping_seam_edges`): a cylinder of radius 0.25 meshed at a chord as coarse as twice
/// its radius, whose seam's two copies in `(u, v)` are a few segments apart, still has every
/// side of its mesh a side of two triangles.
#[test]
fn a_small_cylinder_mesh_stays_closed_at_a_coarse_chord() {
    let d = Document::default();
    let body = cylinder(&at(), mm(0.25), mm(2.0), &d).unwrap().body;
    for chord in [0.1, 0.5] {
        let mesh = mesh_of(&body, &spec(chord));
        assert!(!mesh.triangles.is_empty());
        let v = oracle::violations(&adapt(&mesh), oracle::Limits::default());
        assert!(v.is_empty(), "chord {chord}: {v:?}");
    }
}

#[test]
fn an_extrusion_with_circular_holes_is_closed() {
    for (tag, f) in [("at", at()), ("tilted", tilted())] {
        let case = round_holes(&f, tag);
        for chord in [0.1, 0.01, 0.001] {
            check(&case, chord);
        }
    }
}

#[test]
fn coarse_and_bounded_specs_hold_their_bounds() {
    // A chord past the radius, an angle bound and an edge-length bound.
    let d = Document::default();
    let bodies = [
        ("sphere", sphere(&at(), mm(2.0), &d).unwrap().body),
        ("torus", torus(&at(), mm(4.0), mm(1.0), &d).unwrap().body),
        (
            "cylinder",
            cylinder(&at(), mm(1.0), mm(6.0), &d).unwrap().body,
        ),
        (
            "cone",
            cone(&at(), [mm(2.0), mm(0.0)], mm(5.0), &d).unwrap().body,
        ),
    ];
    for (name, body) in &bodies {
        for s in [
            spec(5.0),
            spec(0.05).with_angle(0.2).unwrap(),
            spec(0.05).with_edge_length(mm(0.4)).unwrap(),
        ] {
            let mesh = mesh_of(body, &s);
            let v = oracle::violations(&adapt(&mesh), oracle::Limits::default());
            assert!(v.is_empty(), "{name} {s:?}: {v:?}");
            check_sides(name, body, &mesh, &s);
        }
    }
}

/// The curved faces' sides are within the edge length `s` asks, if any; a planar face adds no
/// point (TS2), so its sides are its boundary's.
fn check_sides(name: &str, body: &Brep, mesh: &Mesh, s: &TessSpec) {
    let Some(e) = s.edge_length() else {
        return;
    };
    let curved = mesh.triangles.iter().zip(&mesh.face_of).filter(|(_, f)| {
        !matches!(
            body.face(scx_tess::face_id(**f)).unwrap().surface(),
            Surface::Plane(_)
        )
    });
    for (t, _) in curved {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        for (x, y) in [(a, b), (b, c), (c, a)] {
            assert!(
                x.distance(y) <= e.mm() * (1.0 + 1e-9),
                "{name}: a long side"
            );
        }
    }
}

/// A round bar of radius 5 and length 40 cut by a plane parallel to its axis, `off` from it.
fn cut_bar(off: f64) -> Case {
    let (r, h) = (5.0, 40.0);
    let w = sqrt(r * r - off * off);
    let outline = vec![
        Segment::arc(p(0.0, 0.0), p(off, w), p(off, -w), Sense::Forward),
        Segment::line(p(off, -w), p(off, w)),
    ];
    let d = Document::default();
    let section = Region::new(outline, vec![], d.resolution()).unwrap();
    let body = extrude(&section, &at(), Span::new(mm(0.0), mm(h)), &d)
        .unwrap()
        .body;
    let arc = 2.0 * r * (PI - scx_num::fmath::acos(off / r));
    let section = 0.5 * r * arc + off * w;
    Case {
        name: format!("bar cut {off} from its axis"),
        body,
        volume: section * h,
        area: 2.0 * section + (arc + 2.0 * w) * h,
    }
}

/// An edge length several times the chord's step round a cylinder (PF6049). The rows it asks
/// are that much farther apart than their points, and triangulated in an isometric chart the
/// first centroid put between two of them failed the triangles beside it, a point further along
/// the rows each round, past the rounds: `Defect(Refinement)`.
#[test]
fn a_cylinder_holds_an_edge_length_past_its_chords_step() {
    let bars = [3.0, 4.5, 4.9].map(cut_bar);
    for (chord, edge) in [(0.003, 2.0), (0.01, 2.0), (0.01, 5.0)] {
        let s = spec(chord).with_edge_length(mm(edge)).unwrap();
        for bar in &bars {
            check_spec(bar, chord, &s);
            check_sides(&bar.name, &bar.body, &mesh_of(&bar.body, &s), &s);
        }
    }
    let plate = round_holes(&at(), "bored");
    let s = spec(0.004).with_edge_length(mm(1.0)).unwrap();
    check_spec(&plate, 0.004, &s);
    check_sides(&plate.name, &plate.body, &mesh_of(&plate.body, &s), &s);
}

#[test]
fn the_same_body_gives_the_same_mesh() {
    for case in primitives(&tilted(), "tilted") {
        let s = spec(0.01);
        assert_eq!(
            mesh_of(&case.body, &s),
            mesh_of(&case.body, &s),
            "{}",
            case.name
        );
    }
}

#[test]
fn one_curved_face_alone_meshes_on_the_whole_wireframe() {
    let d = Document::default();
    let made = cylinder(&at(), mm(5.0), mm(10.0), &d).unwrap();
    let s = spec(0.01);
    let wall = made.faces.wall;
    let mesh = tessellate_faces(
        &made.body,
        &s,
        &[wall],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!mesh.triangles.is_empty());
    assert!(
        mesh.face_of
            .iter()
            .all(|f| *f == scx_tess::face_index(wall))
    );
    assert_eq!(mesh.chord_bound.len(), 1);
}

#[test]
fn budget_and_stop_end_the_work() {
    let d = Document::default();
    let body = sphere(&at(), mm(7.0), &d).unwrap().body;
    let s = spec(0.001);
    let mut b = Budget::unlimited();
    tessellate(&body, &s, &mut b, &Stop::new()).unwrap();
    let used = b.used();
    let e = tessellate(&body, &s, &mut Budget::new(used - 1), &Stop::new()).unwrap_err();
    assert!(matches!(e, TessError::Exhausted { .. }), "{e:?}");
    assert!(tessellate(&body, &s, &mut Budget::new(used), &Stop::new()).is_ok());
    let stop = Stop::new();
    stop.set();
    let e = tessellate(&body, &s, &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, TessError::Cancelled);
}

/// The pin's `a_cone_apex_has_the_limit_normal_of_each_of_its_triangles` (#24803): the normal
/// at a cone's apex turns with the way into it, so every triangle there has its own, the
/// cone's closed-form normal midway round the axis between the triangle's other corners (each
/// on one ruling), within half a degree (the surface's turn is not even in its parameter).
#[test]
fn a_cone_apex_has_the_limit_normal_of_each_of_its_triangles() {
    let d = Document::default();
    let (r, h) = (10.0, 20.0);
    let body = cone(&at(), [mm(r), mm(0.0)], mm(h), &d).unwrap().body;
    let mesh = mesh_of(&body, &spec(0.002 * 40.0));
    let apex = |i: u32| {
        let q = mesh.positions[i as usize];
        sqrt(q.x * q.x + q.y * q.y) < 1e-9 && (q.z - h).abs() < 1e-9
    };
    let (mut count, mut worst) = (0, 0.0_f64);
    for (t, normals) in mesh.triangles.iter().zip(&mesh.normals) {
        if !t.iter().any(|&i| apex(i)) {
            continue;
        }
        let (mut c, mut s) = (0.0, 0.0);
        for &i in t.iter().filter(|&&i| !apex(i)) {
            let q = mesh.positions[i as usize];
            let l = sqrt(q.x * q.x + q.y * q.y);
            c += q.x / l;
            s += q.y / l;
        }
        let l = sqrt(c * c + s * s);
        let exact = Vec3::new(c / l * h, s / l * h, r) * (1.0 / sqrt(h * h + r * r));
        for (k, &i) in t.iter().enumerate() {
            if apex(i) {
                let n = normals[k];
                let off = scx_num::fmath::atan2(n.cross(exact).length(), n.dot(exact));
                // `max` would pass over a NaN.
                assert!(off.is_finite(), "apex normal {n:?}");
                worst = worst.max(off);
                count += 1;
            }
        }
    }
    assert!(count > 8, "{count} corners at the apex");
    assert!(
        worst < 0.5_f64.to_radians(),
        "{worst:e} rad off the cone's normal"
    );
}

/// PF1697: a ring torus under a turning bound is meshed for the turn of its normal, not for
/// its tube's radius in every direction. The torus of radii 6 and 2 at a chord of 3 mm and
/// 20 degrees (SolidCraft's display) gave 5,764 triangles where the turn needs about a
/// thousand (the pin's grid gives 2,048), and 21,460 at 10 degrees (the pin 8,192). Each
/// triangle's corner normals stay within the angle of each other, and the mesh is closed.
#[test]
fn a_torus_is_meshed_for_the_turn_of_its_normal() {
    let d = Document::default();
    for frame in [at(), tilted()] {
        let body = torus(&frame, mm(6.0), mm(2.0), &d).unwrap().body;
        for (degrees, most) in [(20.0_f64, 1_600), (10.0, 6_000)] {
            let a = degrees.to_radians();
            let mesh = mesh_of(&body, &spec(3.0).with_angle(a).unwrap());
            let v = oracle::violations(&adapt(&mesh), oracle::Limits::default());
            assert!(v.is_empty(), "{degrees}: {v:?}");
            for normals in &mesh.normals {
                for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                    let (n, m) = (normals[i], normals[j]);
                    let turn = scx_num::fmath::atan2(n.cross(m).length(), n.dot(m));
                    assert!(
                        turn <= a * (1.0 + 1e-9),
                        "{degrees}: corners {turn} rad apart"
                    );
                }
            }
            let count = mesh.triangles.len();
            assert!(count <= most, "{degrees}: {count} triangles, over {most}");
        }
    }
}

/// PF3167 (a regression of PF2851's): a frustum of radii 10 and 5, 10 and 12 high, shaped to a
/// smallest angle of 0.35 rad or 25 degrees (SolidCraft's STL save of a cone and its exchange
/// contract) was refused, `Defect(Refinement)`: shaping asked a node on the seam, which lay
/// between the cone's far-apart rows, and the chord's rounds ran a front round the face. Each
/// meshes, passes every check of the module, and is shaped: no face named unshaped and no
/// triangle sharper than the angle, in fewer triangles than before the regression (41,976 and
/// 5,156 at 0.35 rad; at 25 degrees the finer one was left unshaped in 51,030).
#[test]
fn a_frustum_shaped_to_a_smallest_angle_meshes_within_the_chord() {
    let d = Document::default();
    let (r0, r1) = (10.0, 5.0);
    for (h, chord, most) in [(10.0, 0.001, 42_000), (12.0, 0.01, 5_200)] {
        let slant = sqrt(h * h + (r1 - r0) * (r1 - r0));
        let case = Case {
            name: format!("frustum 10 to 5, {h} high"),
            body: cone(&at(), [mm(r0), mm(r1)], mm(h), &d).unwrap().body,
            volume: PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1),
            area: PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1),
        };
        for min in [0.35, 25.0_f64.to_radians()] {
            let shaped = spec(chord).with_min_angle(min).unwrap();
            check_spec(&case, chord, &shaped);
            let (mesh, stats) =
                scx_tess::plan(&case.body, &shaped, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            let name = format!("{} at {chord}, {min} rad", case.name);
            assert!(
                stats.unmeshed.is_empty() && stats.unshaped.is_empty(),
                "{name}: {stats:?}"
            );
            let count = mesh.triangles.len();
            assert!(count <= most, "{name}: {count} triangles, over {most}");
            for t in &mesh.triangles {
                let p = t.map(|i| mesh.positions[i as usize]);
                for k in 0..3 {
                    let (u, v) = (p[(k + 1) % 3] - p[k], p[(k + 2) % 3] - p[k]);
                    let angle = scx_num::fmath::atan2(u.cross(v).length(), u.dot(v));
                    assert!(
                        angle >= min * (1.0 - 1e-9),
                        "{name}: a corner of {angle} rad"
                    );
                }
            }
        }
    }
}
