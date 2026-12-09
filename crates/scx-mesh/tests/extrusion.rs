// Written for solidcorex. Apache-2.0.
//! Extrusion recognition (research 78 ME4): meshes built here by construction, turned and
//! moved off the world axes, recognised as prisms and checked against the truth, not the
//! pin.
//!
//! - A tessellated plate with a round hole (a 40 x 20 bar and a 20 x 10 tab, the hole of
//!   radius 4 in a 96-gon): volume `(1000 - 16π) * 15` within the fit, 9 faces by
//!   construction, every vertex within the deviation of the prism by the closed-form
//!   distances (independent of the proof), the hole's cylinder at the truth's radius and
//!   axis, and the proof's bounds round the 96-gon's sagitta.
//! - The pin's MR tests that 78's ME4 truth row names: caps tessellated differently
//!   (`MR/tests.rs:238`), the box (`:247`), a zero-area triangle (`:304`), the perforated
//!   plates (`:366`, `:371`) and a 12-gon that would cross its square (`:328`).
//! - What is not an extrusion, typed: a taper past the fit; a ring too coarse for a
//!   circle stays a polygon; a deviation below the resolution, a spent budget and a stop.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{
    Extruded, Fit, MeshError, MeshRefusal, NotExtrusion, Proof, Recognised, Short, TriMesh, Weld,
    extrusion, vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::PlanarError;
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

const fn q(x: f64, y: f64) -> Point2 {
    Point2 { x, y }
}

/// A profile's cap, tessellated: its points, its triangles counter-clockwise seen from
/// `+z`, and its boundary rings with the material on their left, each point with its
/// place along the ring in `[0, 1)` (where the walls join one cap's ring to the other's).
#[derive(Clone, Default)]
struct Cap {
    points: Vec<Point2>,
    triangles: Vec<[usize; 3]>,
    rings: Vec<Vec<(usize, f64)>>,
}

impl Cap {
    /// A ring through `points` (indices), each placed by its length along the ring.
    fn ring_by_length(&mut self, ring: &[usize]) {
        let at = |i: usize| self.points[ring[i % ring.len()]];
        let total: f64 = (0..ring.len()).map(|i| at(i).distance(at(i + 1))).sum();
        let mut run = 0.0;
        let mut out = Vec::new();
        for (i, &v) in ring.iter().enumerate() {
            out.push((v, run / total));
            run += at(i).distance(at(i + 1));
        }
        self.rings.push(out);
    }
}

/// Turned by 0.73 about `(1, 2, 3)` and moved, so no axis is the world's.
fn place(p: Point2, z: f64) -> Point3 {
    let v = Vec3::new(p.x, p.y, z);
    let k = Vec3::new(1.0, 2.0, 3.0);
    let k = k * (1.0 / 14.0_f64.sqrt());
    let (c, s) = (cos(0.73), sin(0.73));
    let r = v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c));
    Point3::new(31.0 + r.x, -17.0 + r.y, 9.0 + r.z)
}

/// The prism's soup: `lower` reversed at `z = 0`, `upper` at `z = h`, and each ring pair
/// bridged by their places (the caps may be tessellated differently).
fn solid(lower: &Cap, upper: &Cap, h: f64) -> Vec<[Point3; 3]> {
    let lo = |i: usize| place(lower.points[i], 0.0);
    let hi = |i: usize| place(upper.points[i], h);
    let mut soup = Vec::new();
    for t in &lower.triangles {
        soup.push([lo(t[0]), lo(t[2]), lo(t[1])]);
    }
    for t in &upper.triangles {
        soup.push([hi(t[0]), hi(t[1]), hi(t[2])]);
    }
    assert_eq!(lower.rings.len(), upper.rings.len());
    for (l, u) in lower.rings.iter().zip(&upper.rings) {
        let (mut i, mut j) = (0, 0);
        while i < l.len() || j < u.len() {
            let next_l = l.get(i + 1).map_or(1.0, |p| p.1);
            let next_u = u.get(j + 1).map_or(1.0, |p| p.1);
            let (li, uj) = (l[i % l.len()].0, u[j % u.len()].0);
            if i < l.len() && (next_l <= next_u || j == u.len()) {
                let ln = l[(i + 1) % l.len()].0;
                soup.push([lo(li), lo(ln), hi(uj)]);
                i += 1;
            } else {
                let un = u[(j + 1) % u.len()].0;
                soup.push([lo(li), hi(un), hi(uj)]);
                j += 1;
            }
        }
    }
    soup
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn recognise(mesh: &TriMesh, fit: f64) -> Result<Recognised<Extruded, NotExtrusion>, MeshError> {
    recognise_within(mesh, fit, Settings::new())
}

fn recognise_within(
    mesh: &TriMesh,
    fit: f64,
    settings: Settings,
) -> Result<Recognised<Extruded, NotExtrusion>, MeshError> {
    let (doc, stop) = (doc(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    extrusion(mesh, Fit { deviation: mm(fit) }, &mut cx)
}

fn found(mesh: &TriMesh, fit: f64) -> Extruded {
    match recognise(mesh, fit).unwrap() {
        Recognised::Found(e) => e,
        Recognised::NotRecognised { why } => panic!("not recognised: {why:?}"),
    }
}

fn why(mesh: &TriMesh, fit: f64) -> NotExtrusion {
    match recognise(mesh, fit).unwrap() {
        Recognised::Found(e) => panic!("recognised: {} faces", e.made.body.faces().len()),
        Recognised::NotRecognised { why } => why,
    }
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every vertex within `fit` of the body by the closed-form distances (not the proof).
fn assert_vertices_within(mesh: &TriMesh, body: &Brep, fit: f64) {
    let d = vertex_distances(mesh, body, &Stop::new()).unwrap();
    let worst = d.iter().map(|d| d.upper.mm()).fold(0.0, f64::max);
    assert!(worst <= fit, "a vertex {worst} from the prism");
}

/// A square of side `2 * half` about `c` round a circle of radius `r` sampled at `m`
/// angles `(k + phase) * TAU / m`, joined at those angles; `m` a multiple of 8 places a
/// square point at each corner (phase 0). Points: the circle `0..m`, the square `m..2m`.
fn annulus(c: Point2, r: f64, half: f64, m: usize, phase: f64) -> Cap {
    let mut cap = Cap::default();
    let angle = |k: usize| (k as f64 + phase) * TAU / m as f64;
    for k in 0..m {
        let a = angle(k);
        cap.points.push(q(c.x + r * cos(a), c.y + r * sin(a)));
    }
    for k in 0..m {
        let corner = (k as f64 + phase) * 8.0 / m as f64;
        let p = if corner.fract() == 0.0 && corner as usize % 2 == 1 {
            let (sx, sy) = match corner as usize {
                1 => (1.0, 1.0),
                3 => (-1.0, 1.0),
                5 => (-1.0, -1.0),
                _ => (1.0, -1.0),
            };
            q(c.x + sx * half, c.y + sy * half)
        } else {
            let (x, y) = (cos(angle(k)), sin(angle(k)));
            let t = half / x.abs().max(y.abs());
            if x.abs() >= y.abs() {
                q(c.x + half * x.signum(), c.y + t * y)
            } else {
                q(c.x + t * x, c.y + half * y.signum())
            }
        };
        cap.points.push(p);
    }
    for k in 0..m {
        let n = (k + 1) % m;
        cap.triangles.push([k, m + k, m + n]);
        cap.triangles.push([k, m + n, n]);
    }
    cap
}

/// The hole's ring of an annulus: its circle clockwise from angle 0, placed by angle.
fn hole_ring(m: usize) -> Vec<(usize, f64)> {
    (0..m).map(|i| ((m - i) % m, i as f64 / m as f64)).collect()
}

/// The plate: a 20 x 20 square with the hole (radius 4 at `(10, 10)`, an `m`-gon), a
/// 20 x 20 bar to its right and a 20 x 10 tab above it; area `1000 - 16π`.
fn plate(m: usize) -> Cap {
    let mut cap = annulus(q(10.0, 10.0), 4.0, 10.0, m, 0.0);
    let s = |k: usize| m + k % m;
    cap.points
        .extend([q(40.0, 0.0), q(40.0, 20.0), q(20.0, 30.0), q(0.0, 30.0)]);
    let (b0, b1, t0, t1) = (2 * m, 2 * m + 1, 2 * m + 2, 2 * m + 3);
    // The bar: a fan from (40, 0) over (40, 20) and the square's right side, downwards.
    let mut side = vec![b1];
    side.extend((0..=m / 4).map(|i| s(m + m / 8 - i)));
    for w in side.windows(2) {
        cap.triangles.push([b0, w[0], w[1]]);
    }
    // The tab: a fan from (20, 30) over (0, 30) and the square's top side, rightwards.
    let mut side = vec![t1];
    side.extend((0..=m / 4).map(|i| s(3 * m / 8 - i)));
    for w in side.windows(2) {
        cap.triangles.push([t0, w[0], w[1]]);
    }
    // The outer ring from (0, 0), counter-clockwise.
    let mut ring: Vec<usize> = (0..m / 4).map(|i| s(5 * m / 8 + i)).collect();
    ring.extend([s(7 * m / 8), b0, b1, s(m / 8), t0, t1]);
    ring.extend((0..m / 4).map(|i| s(3 * m / 8 + i)));
    ring.dedup();
    cap.ring_by_length(&ring);
    cap.rings.push(hole_ring(m));
    cap
}

/// The truth's plate, its hole a 96-gon: its volume within the fit, 9 faces by
/// construction, every vertex within the deviation, the hole's cylinder, and the proof
/// round the sagitta.
#[test]
fn a_plate_with_a_hole_is_its_prism() {
    let (m, h, fit) = (96, 15.0, 0.01);
    let cap = plate(m);
    let mesh = mesh(&solid(&cap, &cap, h));
    let e = found(&mesh, fit);
    let body = &e.made.body;
    // Two caps, six sides and the hole: by construction.
    assert_eq!(body.faces().len(), 9);
    assert_eq!(e.made.faces.solids.len(), 1);
    assert_eq!(
        e.made.faces.solids[0]
            .walls
            .iter()
            .map(Vec::len)
            .sum::<usize>(),
        7
    );
    let truth = (1000.0 - 16.0 * PI) * h;
    let v = volume_of(body);
    // The prism is the truth's (an exact circle through the 96-gon's points) up to the
    // fit's rounding, far inside what the fit allows (the walls moved by the deviation).
    assert!((v - truth).abs() < 1e-6 * truth, "{v} against {truth}");
    let perimeter = 2.0 * (40.0 + 30.0) + TAU * 4.0;
    assert!((v - truth).abs() <= perimeter * h * fit);
    assert_vertices_within(&mesh, body, fit);
    // The hole's wall: a cylinder of radius 4 round the axis through (10, 10).
    let (centre, axis) = (place(q(10.0, 10.0), 0.0), place(q(10.0, 10.0), 1.0));
    let cylinders: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(*c),
            _ => None,
        })
        .collect();
    assert_eq!(cylinders.len(), 1);
    let c = &cylinders[0];
    assert!((c.radius().mm() - 4.0).abs() <= fit);
    let z = c.frame().z().as_vec();
    let off = (centre - c.frame().origin()).cross(z).length();
    assert!(off <= fit, "the axis {off} from the truth's");
    assert!((axis - centre).cross(z).length() < 1e-9);
    // The proof: the true deviation is the 96-gon's sagitta, between its bounds.
    let sagitta = 4.0 * (1.0 - cos(PI / m as f64));
    let Proof::Proven { deviation, lower } = e.proof else {
        panic!("{:?}", e.proof);
    };
    assert!(lower.mm() <= sagitta + 1e-9, "{lower:?} above {sagitta}");
    assert!(
        sagitta <= deviation.mm() + 1e-9 && deviation.mm() <= fit,
        "{deviation:?}"
    );
}

/// `MR/tests.rs:238`: the caps tessellated differently (a 64-gon below, a 72-gon above,
/// the sides subdivided to match) are one extrusion. The pin finds it only through its
/// general reconstruction: its extrusion compares the two caps' boundaries exactly, and
/// its walls must be flat to `3ε`; here the walls need only be within the fit.
#[test]
fn caps_tessellated_differently_are_one_extrusion() {
    let (h, fit) = (15.0, 0.01);
    let mesh = mesh(&solid(&plate(64), &plate(72), h));
    let e = found(&mesh, fit);
    assert_eq!(e.made.body.faces().len(), 9);
    let truth = (1000.0 - 16.0 * PI) * h;
    assert!((volume_of(&e.made.body) - truth).abs() < 1e-6 * truth);
    assert_vertices_within(&mesh, &e.made.body, fit);
}

/// A rectangle's cap, its sides subdivided `n` times.
fn rectangle(w: f64, d: f64, n: usize) -> Cap {
    let mut cap = Cap::default();
    let corners = [q(0.0, 0.0), q(w, 0.0), q(w, d), q(0.0, d)];
    for k in 0..4 {
        let (a, b) = (corners[k], corners[(k + 1) % 4]);
        for i in 0..n {
            let t = i as f64 / n as f64;
            cap.points
                .push(q(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t));
        }
    }
    // A fan from the centre.
    cap.points.push(q(w / 2.0, d / 2.0));
    let (c, k) = (4 * n, 4 * n);
    for i in 0..k {
        cap.triangles.push([c, i, (i + 1) % k]);
    }
    cap.ring_by_length(&(0..k).collect::<Vec<_>>());
    cap
}

/// `MR/tests.rs:247`: the box is a prism of six faces and its volume.
#[test]
fn a_box_is_a_prism() {
    let mesh = mesh(&solid(
        &rectangle(10.0, 20.0, 1),
        &rectangle(10.0, 20.0, 3),
        30.0,
    ));
    let e = found(&mesh, 0.001);
    assert_eq!(e.made.body.faces().len(), 6);
    assert!((volume_of(&e.made.body) - 6000.0).abs() < 1e-6);
    assert!(matches!(e.proof, Proof::Proven { .. }), "{:?}", e.proof);
}

/// `MR/tests.rs:304`: a triangle of no area. One in a cap, its three corners on the
/// boundary, votes for no axis and is a cap triangle like the rest: the 20 x 10 x 5 block.
/// A stray one on an edge of a closed mesh is a third triangle on that edge: the weld
/// refuses it (the pin's reconstruction set it aside; truth over pin, it is not a
/// manifold).
#[test]
fn triangles_of_no_area() {
    let mut cap = Cap {
        points: vec![
            q(0.0, 0.0),
            q(10.0, 0.0),
            q(20.0, 0.0),
            q(20.0, 10.0),
            q(0.0, 10.0),
        ],
        triangles: vec![[0, 1, 2], [0, 2, 3], [0, 3, 4]],
        rings: Vec::new(),
    };
    cap.ring_by_length(&[0, 1, 2, 3, 4]);
    let soup = solid(&cap, &cap, 5.0);
    let e = found(&mesh(&soup), 0.001);
    assert_eq!(e.made.body.faces().len(), 6);
    assert!((volume_of(&e.made.body) - 1000.0).abs() < 1e-6);

    let mut stray = soup.clone();
    let [a, b, _] = soup[3];
    stray.push([a, b, a.midpoint(b)]);
    assert!(matches!(
        weld(&stray, Weld::Exact, &doc()),
        Err(MeshError::Refused(MeshRefusal::NonManifoldEdge { .. }))
    ));
}

/// A perforated plate: a grid of 2 x 2 cells, `2n + 1` a side, every cell at odd `(i, j)`
/// a hole; the outer sides subdivided at every cell.
fn perforated(n: usize) -> Cap {
    let k = 2 * n + 1;
    let at = |i: usize, j: usize| j * (k + 1) + i;
    let mut cap = Cap::default();
    for j in 0..=k {
        for i in 0..=k {
            cap.points.push(q(2.0 * i as f64, 2.0 * j as f64));
        }
    }
    for j in 0..k {
        for i in 0..k {
            if i % 2 == 1 && j % 2 == 1 {
                cap.rings.push(
                    [at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i + 1, j)]
                        .iter()
                        .enumerate()
                        .map(|(r, &v)| (v, r as f64 / 4.0))
                        .collect(),
                );
                continue;
            }
            cap.triangles
                .push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
            cap.triangles
                .push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
        }
    }
    let mut ring: Vec<usize> = (0..k).map(|i| at(i, 0)).collect();
    ring.extend((0..k).map(|j| at(k, j)));
    ring.extend((0..k).map(|i| at(k - i, k)));
    ring.extend((0..k).map(|j| at(0, k - j)));
    let mut outer = cap.clone();
    outer.rings.clear();
    outer.ring_by_length(&ring);
    cap.rings.insert(0, outer.rings.remove(0));
    cap
}

/// `MR/tests.rs:366` and `:371`: perforated plates of 20 x 20 and 7 x 7 square holes are
/// one prism each, every hole a hole of the one region: faces and volume by
/// construction. The pin's nesting is pairwise (and capped at 50 loops, so its 20 x 20
/// plate went to the general reconstruction); here the box tree finds each hole's
/// candidates.
fn assert_perforated(n: usize, h: f64, settings: Settings) -> Proof {
    let cap = perforated(n);
    let mesh = mesh(&solid(&cap, &cap, h));
    let Recognised::Found(e) = recognise_within(&mesh, 0.001, settings).unwrap() else {
        panic!("not recognised");
    };
    let side = 2.0 * (2 * n + 1) as f64;
    let holes = n * n;
    assert_eq!(e.made.body.faces().len(), 2 + 4 + 4 * holes);
    let truth = (side * side - 4.0 * holes as f64) * h;
    assert!((volume_of(&e.made.body) - truth).abs() < 1e-6 * truth);
    e.proof
}

/// `MR/tests.rs:366`. Recognition charges 49,853 units here and the budget grants 50,000,
/// so the proof (minutes in a debug build until ME11's proof is made faster) ends on the
/// budget: still found (78 §3.6), the faces and the volume checked by construction. A
/// change to what recognition charges must move this budget.
#[test]
fn a_plate_of_20_by_20_holes_is_a_prism() {
    let proof = assert_perforated(20, 3.0, Settings::new().with_budget(50_000));
    assert!(
        matches!(
            proof,
            Proof::Unproven {
                why: Short::Exhausted(_)
            }
        ),
        "{proof:?}"
    );
}

/// `MR/tests.rs:371`, proven in full.
#[test]
fn a_plate_of_7_by_7_holes_is_a_prism() {
    let proof = assert_perforated(7, 3.0, Settings::new());
    assert!(matches!(proof, Proof::Proven { .. }), "{proof:?}");
}

/// `MR/tests.rs:328`: a 12-gon hole inside a 2 x 2 square whose circle (radius 1.02)
/// would cross the square: the fit is within the deviation, but the profile is not one,
/// and the mesh is not recognised.
#[test]
fn a_fit_that_crosses_its_square_is_not_a_profile() {
    let mut cap = annulus(q(0.0, 0.0), 1.02, 1.0, 12, 0.5);
    let outer: Vec<usize> = (12..24).collect();
    cap.ring_by_length(&outer);
    cap.rings
        .push((0..12).map(|i| (11 - i, i as f64 / 12.0)).collect());
    let mesh = mesh(&solid(&cap, &cap, 0.2));
    assert!(matches!(
        why(&mesh, 0.05),
        NotExtrusion::Profile(PlanarError::Crossing { .. } | PlanarError::Touching { .. })
    ));
}

/// A plate whose upper cap is the lower grown by more than the fit: the walls taper, and
/// no axis is an extrusion's; within the fit, the taper is the prism's.
#[test]
fn a_taper_is_not_an_extrusion() {
    let lower = rectangle(10.0, 20.0, 1);
    let mut upper = lower.clone();
    for p in &mut upper.points {
        *p = q(p.x * 1.01, p.y * 1.01);
    }
    let mesh = mesh(&solid(&lower, &upper, 30.0));
    assert!(matches!(why(&mesh, 0.01), NotExtrusion::Side { .. }));
    let mut upper = lower.clone();
    for p in &mut upper.points {
        *p = q(p.x * (1.0 + 1e-5), p.y * (1.0 + 1e-5));
    }
    let mesh2 = self::mesh(&solid(&lower, &upper, 30.0));
    let e = found(&mesh2, 0.01);
    assert_eq!(e.made.body.faces().len(), 6);
}

/// A ring of 8 points about a circle, its chords' sagitta far past the fit: an octagon,
/// not a cylinder; and the same at a fit past the sagitta is still an octagon (a circle
/// needs 12 points).
#[test]
fn a_coarse_ring_stays_a_polygon() {
    let mut cap = annulus(q(0.0, 0.0), 3.0, 5.0, 8, 0.0);
    let outer: Vec<usize> = (8..16).collect();
    cap.ring_by_length(&outer);
    cap.rings.push(hole_ring(8));
    let mesh = mesh(&solid(&cap, &cap, 2.0));
    for fit in [0.001, 1.0] {
        let e = found(&mesh, fit);
        assert_eq!(e.made.body.faces().len(), 2 + 4 + 8, "{fit}");
    }
}

/// A deviation below the resolution is refused; a spent budget and a stop end the search.
#[test]
fn refusals_and_endings_are_typed() {
    let cap = plate(48);
    let mesh = mesh(&solid(&cap, &cap, 15.0));
    assert!(matches!(
        recognise(&mesh, 1e-7),
        Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
    ));
    let doc = doc();
    let settings = Settings::new().with_budget(100);
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        extrusion(
            &mesh,
            Fit {
                deviation: mm(0.01)
            },
            &mut cx
        ),
        Err(MeshError::Exhausted(_))
    ));
    let settings = Settings::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        extrusion(
            &mesh,
            Fit {
                deviation: mm(0.01)
            },
            &mut cx
        ),
        Err(MeshError::Stopped)
    ));
}
