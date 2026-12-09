// Written for solidcorex. Apache-2.0.
//! The two-sided distance proof (research 78 ME11, R13): a cube's mesh against the cube
//! proven at 0 plus rounding, both sides; a mesh displaced by a known `d` inside one face
//! bounded in `[d, d + slack]`; a face moved by `d` measured as `d` by the face side; an
//! inscribed prism against its cylinder at the closed-form sagitta, both sides; a chord
//! across a concave body's notch found by the mesh side, where the vertices and the face
//! side see nothing; sampled Hausdorff
//! oracles never above the reported bounds; mesh to mesh both ways; and each refusal and
//! ending (a deviation below the resolution, an unsupported face, an empty mesh, a spent
//! budget, a stop) typed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::TAU;
use scx_brep::op::PlainCx;

use scx_brep::{Brep, Document};
use scx_mesh::{
    Aim, Fit, MeshCause, MeshError, MeshRefusal, Proof, Short, TriMesh, Weld, face_to_mesh,
    mesh_hausdorff, mesh_to_body, mesh_to_mesh, prove_fit, vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, block, cylinder, extrude};

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn cube_body(s: f64) -> Brep {
    block(&Frame::WORLD, [mm(s), mm(s), mm(s)], &doc())
        .unwrap()
        .body
}

fn cylinder_body(r: f64, h: f64) -> Brep {
    cylinder(&Frame::WORLD, mm(r), mm(h), &doc()).unwrap().body
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

/// Each quad's corners counter-clockwise from outside, as two triangles.
fn quads(q: &[[Point3; 4]]) -> Vec<[Point3; 3]> {
    q.iter()
        .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]])
        .collect()
}

/// The cube `[0, s]³`'s six faces as quads, the top (`z = s`) last; the top's corners
/// raised by `lift`.
fn cube_quads(s: f64, lift: f64) -> Vec<[Point3; 4]> {
    let t = s + lift;
    vec![
        [
            p(0.0, 0.0, 0.0),
            p(0.0, s, 0.0),
            p(s, s, 0.0),
            p(s, 0.0, 0.0),
        ],
        [
            p(0.0, 0.0, 0.0),
            p(s, 0.0, 0.0),
            p(s, 0.0, t),
            p(0.0, 0.0, t),
        ],
        [p(0.0, s, 0.0), p(0.0, s, t), p(s, s, t), p(s, s, 0.0)],
        [
            p(0.0, 0.0, 0.0),
            p(0.0, 0.0, t),
            p(0.0, s, t),
            p(0.0, s, 0.0),
        ],
        [p(s, 0.0, 0.0), p(s, s, 0.0), p(s, s, t), p(s, 0.0, t)],
        [p(0.0, 0.0, t), p(s, 0.0, t), p(s, s, t), p(0.0, s, t)],
    ]
}

/// The cube's mesh with its top face a pyramid of four triangles about an apex `d` above
/// the face's centre.
fn cube_with_apex(s: f64, d: f64) -> TriMesh {
    let mut q = cube_quads(s, 0.0);
    let [a, b, c, e] = q.pop().unwrap();
    let mut soup = quads(&q);
    let apex = p(0.5 * s, 0.5 * s, s + d);
    soup.extend([[a, b, apex], [b, c, apex], [c, e, apex], [e, a, apex]]);
    mesh(&soup)
}

/// The prism of `n` sides inscribed in the cylinder of radius `r` from 0 to `h`, its
/// corners on the rims at angles `2 pi k / n`.
fn prism(r: f64, h: f64, n: usize) -> TriMesh {
    let at = |k: usize, z: f64| {
        let a = TAU * (k % n) as f64 / n as f64;
        p(r * cos(a), r * sin(a), z)
    };
    let (c0, c1) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, h));
    let mut soup = Vec::new();
    for k in 0..n {
        soup.push([at(k, 0.0), at(k + 1, 0.0), at(k + 1, h)]);
        soup.push([at(k, 0.0), at(k + 1, h), at(k, h)]);
        soup.push([c0, at(k + 1, 0.0), at(k, 0.0)]);
        soup.push([c1, at(k, h), at(k + 1, h)]);
    }
    mesh(&soup)
}

fn proven(r: Proof) -> (f64, f64) {
    match r {
        Proof::Proven { deviation, lower } => (deviation.mm(), lower.mm()),
        other => panic!("not proven: {other:?}"),
    }
}

fn big() -> Budget {
    Budget::new(1 << 22)
}

// ---- An independent oracle ---------------------------------------------------------------

/// The distance from `q` to the triangle `abc`: Ericson's closest-point regions (Real-Time
/// Collision Detection §5.1.5), in plain floating point, independent of the crate's
/// interval code.
fn oracle_triangle(q: Point3, [a, b, c]: [Point3; 3]) -> f64 {
    let (ab, ac, aq) = (b - a, c - a, q - a);
    let (d1, d2) = (ab.dot(aq), ac.dot(aq));
    if d1 <= 0.0 && d2 <= 0.0 {
        return q.distance(a);
    }
    let bq = q - b;
    let (d3, d4) = (ab.dot(bq), ac.dot(bq));
    if d3 >= 0.0 && d4 <= d3 {
        return q.distance(b);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return q.distance(a + ab * (d1 / (d1 - d3)));
    }
    let cq = q - c;
    let (d5, d6) = (ab.dot(cq), ac.dot(cq));
    if d6 >= 0.0 && d5 <= d6 {
        return q.distance(c);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return q.distance(a + ac * (d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return q.distance(b + (c - b) * w);
    }
    let denom = 1.0 / (va + vb + vc);
    q.distance(a + ab * (vb * denom) + ac * (vc * denom))
}

fn oracle_mesh(q: Point3, m: &TriMesh) -> f64 {
    m.triangles()
        .iter()
        .map(|t| {
            let c = t.map(|v| m.positions()[v.index()]);
            oracle_triangle(q, c)
        })
        .fold(f64::INFINITY, f64::min)
}

/// The largest distance to `to` over a barycentric grid of `k` steps on each of `from`'s
/// triangles: a lower estimate of the one-sided Hausdorff distance.
fn sampled(from: &TriMesh, to: &TriMesh, k: usize) -> f64 {
    let mut worst: f64 = 0.0;
    for t in from.triangles() {
        let [a, b, c] = t.map(|v| from.positions()[v.index()]);
        for i in 0..=k {
            for j in 0..=k - i {
                let (u, v) = (i as f64 / k as f64, j as f64 / k as f64);
                let q = a + (b - a) * u + (c - a) * v;
                worst = worst.max(oracle_mesh(q, to));
            }
        }
    }
    worst
}

// ---- The cube ----------------------------------------------------------------------------

#[test]
fn cube_mesh_against_the_cube_is_proven_at_zero() {
    let body = cube_body(10.0);
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let stop = Stop::new();
    for v in vertex_distances(&m, &body, &stop).unwrap() {
        assert!(
            v.lower.mm() <= v.upper.mm() && v.upper.mm() <= 1e-11,
            "{v:?}"
        );
    }
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Below(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11 && lower == 0.0, "{dev} {lower}");
    // One piece per face: each lies over its two triangles, bounded by rounding alone.
    assert_eq!(budget.used(), 6);
    // The mesh side: one piece per triangle, each flat on its face and inside it.
    let mut budget = big();
    let (dev, lower) =
        proven(mesh_to_body(&m, &body, Aim::Below(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11 && lower <= dev, "{dev} {lower}");
    assert_eq!(budget.used(), 12);
    let mut budget = big();
    let (dev, _) = proven(
        prove_fit(
            &m,
            &body,
            Fit {
                deviation: mm(1e-4),
            },
            &doc(),
            &mut budget,
            &stop,
        )
        .unwrap(),
    );
    assert!(dev <= 1e-11);
    let mut budget = big();
    let (dev, _) =
        proven(mesh_hausdorff(&m, &m, Aim::Within(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11);
    assert_eq!(budget.used(), 24);
}

/// Each quad cut into an `n` by `n` grid of quads, each as two triangles, counter-clockwise
/// as the quad; the quads in `skip` (face, row, column) are left out.
fn grid(q: &[[Point3; 4]], n: usize, skip: &[(usize, usize, usize)]) -> Vec<[Point3; 3]> {
    let mut soup = Vec::new();
    for (f, &[a, b, c, d]) in q.iter().enumerate() {
        let at = |i: usize, j: usize| {
            let (s, t) = (i as f64 / n as f64, j as f64 / n as f64);
            let lo = a + (b - a) * s;
            let hi = d + (c - d) * s;
            lo + (hi - lo) * t
        };
        for i in 0..n {
            for j in 0..n {
                if !skip.contains(&(f, i, j)) {
                    let quad = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                    soup.extend(quads(&[quad]));
                }
            }
        }
    }
    soup
}

#[test]
fn a_finely_meshed_cube_is_proven_one_piece_per_face() {
    // Each face lies over its 128 triangles' shadows, so one piece per face is bounded by
    // rounding alone. The grid is even, so each face's middle is a corner six triangles
    // share: the winding count there must still be one.
    let body = cube_body(10.0);
    let m = mesh(&grid(&cube_quads(10.0, 0.0), 8, &[]));
    let stop = Stop::new();
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Below(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11 && lower == 0.0, "{dev} {lower}");
    assert_eq!(budget.used(), 6);
    let mut budget = big();
    let (dev, _) =
        proven(mesh_to_body(&m, &body, Aim::Below(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11, "{dev}");
    assert_eq!(budget.used(), 6 * 128);
}

#[test]
fn a_hole_in_the_mesh_is_not_covered_by_its_shadow() {
    // The top face's grid quad at row 3, column 3 is left out: its middle is a point of the
    // face 0.625 from the mesh (the quad's sides, 1.25 apart), the farthest any face point
    // lies. The hole's sides are boundary the shadow test must see; were the hole counted
    // covered, the bound would fall below 0.625.
    let body = cube_body(10.0);
    let m = mesh(&grid(&cube_quads(10.0, 0.0), 8, &[(5, 3, 3)]));
    let stop = Stop::new();
    let mut budget = big();
    let slack = 1e-4;
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    assert!(
        lower <= 0.625 && 0.625 <= dev && dev - lower <= slack,
        "{lower} {dev}"
    );
    // Proving the bound below it fails: the mesh is farther.
    let mut budget = big();
    let r = face_to_mesh(&body, &m, Aim::Below(mm(0.6)), &mut budget, &stop).unwrap();
    assert!(matches!(r, Proof::Exceeds { .. }), "{r:?}");
}

#[test]
fn an_apex_displaced_by_d_inside_a_face_is_bounded_in_d_and_d_plus_slack() {
    let (s, d, slack) = (10.0, 0.01, 1e-4);
    let body = cube_body(s);
    let m = cube_with_apex(s, d);
    let stop = Stop::new();
    let vertices = vertex_distances(&m, &body, &stop).unwrap();
    let lower = vertices.iter().map(|v| v.lower.mm()).fold(0.0, f64::max);
    let upper = vertices.iter().map(|v| v.upper.mm()).fold(0.0, f64::max);
    assert!(
        lower <= d && d <= upper && upper - lower < 1e-11,
        "{lower} {upper}"
    );
    let mut budget = big();
    let (face_dev, face_lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    // The face's centre lies 5d / sqrt(25 + d²) from the pyramid's sides, below d.
    let centre = 5.0 * d / (25.0 + d * d).sqrt();
    assert!(
        face_lower <= centre + 1e-12 && centre <= face_dev,
        "{face_lower} {face_dev}"
    );
    assert!(face_dev - face_lower <= slack);
    // Both sides: at least d, at most d plus the slack.
    let bound = upper.max(face_dev);
    assert!(bound >= d * (1.0 - 1e-12) && bound <= d + slack, "{bound}");
    // The fit.
    let fit = |x: f64| {
        prove_fit(
            &m,
            &body,
            Fit { deviation: mm(x) },
            &doc(),
            &mut big(),
            &stop,
        )
        .unwrap()
    };
    let (dev, low) = proven(fit(2.0 * d));
    assert!(low <= d && d <= dev && dev <= 2.0 * d);
    assert!(matches!(fit(0.5 * d), Proof::Exceeds { at_least } if at_least.mm() > 0.5 * d));
}

#[test]
fn a_face_moved_by_d_is_measured_as_d_from_the_face_side() {
    let (s, d, slack) = (10.0, 0.25, 1e-6);
    let body = cube_body(s);
    let m = mesh(&quads(&cube_quads(s, d)));
    let stop = Stop::new();
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    assert!(
        lower <= d && d <= dev && dev - lower <= slack,
        "{lower} {dev}"
    );
    println!("moved face: {} pieces", budget.used());
    // Below a bound under d: refuted by a genuine lower bound.
    let r = face_to_mesh(&body, &m, Aim::Below(mm(0.9 * d)), &mut big(), &stop).unwrap();
    assert!(matches!(r, Proof::Exceeds { at_least } if at_least.mm() > 0.9 * d));
}

// ---- The cylinder ------------------------------------------------------------------------

#[test]
fn an_inscribed_prism_against_its_cylinder_is_the_sagitta() {
    let (r, h, n, slack) = (5.0, 10.0, 16, 1e-3);
    let body = cylinder_body(r, h);
    let m = prism(r, h, n);
    let stop = Stop::new();
    for v in vertex_distances(&m, &body, &stop).unwrap() {
        assert!(v.upper.mm() <= 1e-11, "{v:?}");
    }
    let sagitta = r * (1.0 - cos(core::f64::consts::PI / n as f64));
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    assert!(
        lower <= sagitta && sagitta <= dev && dev - lower <= slack,
        "{lower} {sagitta} {dev}"
    );
    println!("prism {n}: {} pieces", budget.used());
    // The mesh side: a wall facet's chord runs the sagitta inside the surface, a cap's fan
    // triangle lies on the cap; each is bounded at once, one piece per triangle.
    let mut budget = big();
    let (dev, lower) = proven(
        mesh_to_body(
            &m,
            &body,
            Aim::Below(mm(1.001 * sagitta)),
            &mut budget,
            &stop,
        )
        .unwrap(),
    );
    assert!(
        lower <= sagitta && sagitta <= dev,
        "{lower} {sagitta} {dev}"
    );
    assert_eq!(budget.used(), 4 * n as u64);
    let (dev, lower) =
        proven(mesh_to_body(&m, &body, Aim::Within(mm(slack)), &mut big(), &stop).unwrap());
    assert!(
        lower <= sagitta && sagitta <= dev && dev - lower <= slack,
        "{lower} {sagitta} {dev}"
    );
    let (dev, _) = proven(
        prove_fit(
            &m,
            &body,
            Fit {
                deviation: mm(2.0 * sagitta),
            },
            &doc(),
            &mut big(),
            &stop,
        )
        .unwrap(),
    );
    assert!(sagitta <= dev && dev <= 2.0 * sagitta);
    let r = prove_fit(
        &m,
        &body,
        Fit {
            deviation: mm(0.5 * sagitta),
        },
        &doc(),
        &mut big(),
        &stop,
    );
    assert!(matches!(r, Ok(Proof::Exceeds { .. })), "{r:?}");
}

// ---- A concave body ----------------------------------------------------------------------

/// The L-shaped prism: `[0, 2]²` less `[1, 2]²`, from height 0 to 1.
fn l_body() -> Brep {
    let p = Point2::new;
    let corners = [
        p(0.0, 0.0),
        p(2.0, 0.0),
        p(2.0, 1.0),
        p(1.0, 1.0),
        p(1.0, 2.0),
        p(0.0, 2.0),
    ];
    let outer = (0..6)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 6]))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(1.0)), &doc())
        .unwrap()
        .body
}

/// The L prism's exact triangulation, each cap a fan from the corner at the origin.
fn l_soup() -> Vec<[Point3; 3]> {
    let xy = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ];
    let at = |i: usize, z: f64| p(xy[i % 6].0, xy[i % 6].1, z);
    let mut soup = Vec::new();
    for i in 0..6 {
        soup.extend(quads(&[[
            at(i, 0.0),
            at(i + 1, 0.0),
            at(i + 1, 1.0),
            at(i, 1.0),
        ]]));
    }
    for i in 1..5 {
        soup.push([at(0, 1.0), at(i, 1.0), at(i + 1, 1.0)]);
        soup.push([at(0, 0.0), at(i + 1, 0.0), at(i, 0.0)]);
    }
    soup
}

#[test]
fn a_chord_across_a_concave_notch_is_found_by_the_mesh_side() {
    // A fin with its corners on the two walls either side of the notch: its edge from
    // (2, 0.9) to (0.9, 2) at height 0.1 crosses the notch, 0.45 from the body at its
    // middle (1.45, 1.45), the farthest point of the fin.
    let body = l_body();
    let mut soup = l_soup();
    soup.push([p(2.0, 0.9, 0.1), p(0.9, 2.0, 0.1), p(2.0, 0.9, 0.9)]);
    let m = mesh(&soup);
    let truth = 0.45;
    let stop = Stop::new();
    // The vertices all lie on the body, and every face point on the mesh: those two
    // sides, the whole of the fit before the mesh side, see nothing.
    for v in vertex_distances(&m, &body, &stop).unwrap() {
        assert!(v.upper.mm() <= 1e-11, "{v:?}");
    }
    let (dev, _) =
        proven(face_to_mesh(&body, &m, Aim::Below(mm(1e-9)), &mut big(), &stop).unwrap());
    assert!(dev <= 1e-11, "{dev}");
    // The mesh side finds the chord.
    let slack = 1e-3;
    let (dev, lower) =
        proven(mesh_to_body(&m, &body, Aim::Within(mm(slack)), &mut big(), &stop).unwrap());
    assert!(
        lower <= truth && truth <= dev && dev - lower <= slack,
        "{lower} {dev}"
    );
    let fit = |x: f64| {
        prove_fit(
            &m,
            &body,
            Fit { deviation: mm(x) },
            &doc(),
            &mut big(),
            &stop,
        )
        .unwrap()
    };
    assert!(matches!(fit(0.1), Proof::Exceeds { at_least } if at_least.mm() > 0.1));
    let (dev, _) = proven(fit(0.5));
    assert!(truth <= dev && dev <= 0.5);
}

// ---- Oracles -----------------------------------------------------------------------------

/// A small seeded generator (`SplitMix64`), so the oracle cases are fixed.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// An octahedron about `c` with its six corners each moved by up to `jitter`.
fn octahedron(c: Point3, r: f64, jitter: f64, rng: &mut Rng) -> TriMesh {
    let mut j = |v: Vec3| {
        c + v * r + Vec3::new(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5) * jitter
    };
    let x = [j(Vec3::new(1.0, 0.0, 0.0)), j(Vec3::new(-1.0, 0.0, 0.0))];
    let y = [j(Vec3::new(0.0, 1.0, 0.0)), j(Vec3::new(0.0, -1.0, 0.0))];
    let z = [j(Vec3::new(0.0, 0.0, 1.0)), j(Vec3::new(0.0, 0.0, -1.0))];
    let mut soup = Vec::new();
    for (i, &xi) in x.iter().enumerate() {
        for (k, &yk) in y.iter().enumerate() {
            for (l, &zl) in z.iter().enumerate() {
                // Outward: flip when an odd number of the axes point negative.
                if (i + k + l) % 2 == 0 {
                    soup.push([xi, yk, zl]);
                } else {
                    soup.push([xi, zl, yk]);
                }
            }
        }
    }
    mesh(&soup)
}

#[test]
fn sampled_mesh_to_mesh_oracle_never_exceeds_the_bound() {
    let mut rng = Rng(7);
    let stop = Stop::new();
    for case in 0..12 {
        let a = octahedron(p(0.0, 0.0, 0.0), 3.0, 0.8, &mut rng);
        let shift = p(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5);
        let b = octahedron(shift, 2.0 + rng.next(), 1.5, &mut rng);
        for (from, to) in [(&a, &b), (&b, &a)] {
            let truth = sampled(from, to, 40);
            let slack = 1e-3;
            let mut budget = big();
            let (dev, lower) =
                proven(mesh_to_mesh(from, to, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
            assert!(
                truth <= dev * (1.0 + 1e-12),
                "case {case}: sampled {truth} above {dev}"
            );
            assert!(
                lower <= dev && dev - lower <= slack,
                "case {case}: {lower} {dev}"
            );
            // The grid misses at most its spacing.
            assert!(
                lower <= truth + 3.0 * 6.0 / 40.0,
                "case {case}: {lower} {truth}"
            );
        }
        let (both, _) =
            proven(mesh_hausdorff(&a, &b, Aim::Within(mm(1e-3)), &mut big(), &stop).unwrap());
        assert!(both >= sampled(&a, &b, 20).max(sampled(&b, &a, 20)));
    }
}

#[test]
fn sampled_face_oracle_never_exceeds_the_bound() {
    let mut rng = Rng(11);
    let body = cube_body(10.0);
    let stop = Stop::new();
    for case in 0..6 {
        // The cube's mesh with every corner moved by up to a tenth.
        let mut q = cube_quads(10.0, 0.0);
        let mut moved = std::collections::BTreeMap::new();
        for quad in &mut q {
            for v in quad.iter_mut() {
                let key = (v.x as i64, v.y as i64, v.z as i64);
                let off = *moved.entry(key).or_insert_with(|| {
                    Vec3::new(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5) * 0.2
                });
                *v += off;
            }
        }
        let m = mesh(&quads(&q));
        let slack = 1e-3;
        let (dev, lower) =
            proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut big(), &stop).unwrap());
        // The cube's faces sampled on a grid.
        let mut truth: f64 = 0.0;
        let k = 40_u32;
        for i in 0..=k {
            for j in 0..=k {
                let (u, v) = (
                    10.0 * f64::from(i) / f64::from(k),
                    10.0 * f64::from(j) / f64::from(k),
                );
                for q in [
                    p(u, v, 0.0),
                    p(u, v, 10.0),
                    p(u, 0.0, v),
                    p(u, 10.0, v),
                    p(0.0, u, v),
                    p(10.0, u, v),
                ] {
                    truth = truth.max(oracle_mesh(q, &m));
                }
            }
        }
        assert!(
            truth <= dev * (1.0 + 1e-12),
            "case {case}: sampled {truth} above {dev}"
        );
        assert!(
            dev - lower <= slack && lower <= truth + 0.25 * 1.5,
            "case {case}"
        );
    }
}

/// The distance from `q` to the axis-aligned rectangle `lo`..`hi` (one coordinate equal).
fn oracle_rectangle(q: Point3, lo: Point3, hi: Point3) -> f64 {
    let c = p(
        q.x.clamp(lo.x, hi.x),
        q.y.clamp(lo.y, hi.y),
        q.z.clamp(lo.z, hi.z),
    );
    (q - c).length()
}

/// The distance from `q` to the L prism's faces, each a rectangle or two.
fn oracle_l(q: Point3) -> f64 {
    let r = [
        // The caps, each two rectangles.
        (p(0.0, 0.0, 0.0), p(2.0, 1.0, 0.0)),
        (p(0.0, 1.0, 0.0), p(1.0, 2.0, 0.0)),
        (p(0.0, 0.0, 1.0), p(2.0, 1.0, 1.0)),
        (p(0.0, 1.0, 1.0), p(1.0, 2.0, 1.0)),
        // The six walls.
        (p(0.0, 0.0, 0.0), p(2.0, 0.0, 1.0)),
        (p(2.0, 0.0, 0.0), p(2.0, 1.0, 1.0)),
        (p(1.0, 1.0, 0.0), p(2.0, 1.0, 1.0)),
        (p(1.0, 1.0, 0.0), p(1.0, 2.0, 1.0)),
        (p(0.0, 2.0, 0.0), p(1.0, 2.0, 1.0)),
        (p(0.0, 0.0, 0.0), p(0.0, 2.0, 1.0)),
    ];
    r.iter()
        .map(|&(lo, hi)| oracle_rectangle(q, lo, hi))
        .fold(f64::INFINITY, f64::min)
}

/// The distance from `q` to the faces of the cylinder of radius `r` about `z` from 0 to `h`.
fn oracle_cylinder(q: Point3, r: f64, h: f64) -> f64 {
    let rho = hypot(q.x, q.y);
    let wall = hypot(rho - r, q.z - q.z.clamp(0.0, h));
    let cap = |z: f64| hypot(rho - rho.min(r), q.z - z);
    wall.min(cap(0.0)).min(cap(h))
}

/// An exact distance to a body's faces.
type Oracle = dyn Fn(Point3) -> f64;

/// A regular `n`-gon about `(0.5, 0.5)` of radius 0.5, counter-clockwise.
fn gon_corners(n: usize) -> Vec<Point2> {
    (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            Point2::new(0.5 + 0.5 * cos(a), 0.5 + 0.5 * sin(a))
        })
        .collect()
}

/// The polygon `corners` extruded over `z` in `[0, 1]`.
fn gon_prism(corners: &[Point2]) -> Brep {
    let n = corners.len();
    let outer = (0..n)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % n]))
        .collect();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(1.0)), &doc())
        .unwrap()
        .body
}

/// The distance from `q` to the surface of the convex prism [`gon_prism`] of `corners`.
fn oracle_gon(q: Point3, corners: &[Point2]) -> f64 {
    let n = corners.len();
    let mut edge = f64::INFINITY;
    let mut inside = true;
    for i in 0..n {
        let (a, b) = (corners[i], corners[(i + 1) % n]);
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let t = (((q.x - a.x) * dx + (q.y - a.y) * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
        edge = edge.min(hypot(q.x - a.x - t * dx, q.y - a.y - t * dy));
        inside &= dx * (q.y - a.y) - dy * (q.x - a.x) >= 0.0;
    }
    let dz = (-q.z).max(q.z - 1.0).max(0.0);
    if inside && dz == 0.0 {
        edge.min(q.z).min(1.0 - q.z)
    } else if inside {
        dz
    } else {
        hypot(edge, dz)
    }
}

#[test]
fn sampled_mesh_side_oracle_never_exceeds_the_bound() {
    // Random triangles, slivers among them, about a concave body (planes), a cylinder and
    // a 40-sided prism (caps with more rims than the face's rim tree takes unindexed);
    // each triangle's points sampled on a grid against an exact distance to the faces.
    let mut rng = Rng(23);
    let stop = Stop::new();
    let l = l_body();
    let cyl = cylinder_body(1.0, 1.0);
    let gon = gon_corners(40);
    let gon_body = gon_prism(&gon);
    let gon_oracle = move |q| oracle_gon(q, &gon);
    let bodies: [(&Brep, &Oracle, f64); 3] = [
        (&l, &oracle_l, 2.0),
        (&cyl, &|q| oracle_cylinder(q, 1.0, 1.0), 1.0),
        (&gon_body, &gon_oracle, 1.0),
    ];
    for (b, (body, oracle, size)) in bodies.iter().enumerate() {
        for case in 0..10 {
            let mut corner = || {
                p(
                    (rng.next() * 1.4 - 0.2) * size,
                    (rng.next() * 1.4 - 0.2) * size,
                    rng.next() * 1.4 - 0.2,
                )
            };
            let t = [corner(), corner(), corner()];
            let m = mesh(&[t]);
            let slack = 1e-3;
            let (dev, lower) =
                proven(mesh_to_body(&m, body, Aim::Within(mm(slack)), &mut big(), &stop).unwrap());
            let k = 40_u32;
            let mut truth: f64 = 0.0;
            for i in 0..=k {
                for j in 0..=k - i {
                    let (s, w) = (f64::from(i) / f64::from(k), f64::from(j) / f64::from(k));
                    let q = t[0] + (t[1] - t[0]) * s + (t[2] - t[0]) * w;
                    truth = truth.max(oracle(q));
                }
            }
            let spacing = [(t[1] - t[0]), (t[2] - t[1]), (t[0] - t[2])]
                .iter()
                .map(|e| e.length())
                .fold(0.0, f64::max)
                / f64::from(k);
            assert!(
                truth <= dev * (1.0 + 1e-12) + 1e-12,
                "body {b} case {case}: sampled {truth} above {dev}"
            );
            assert!(
                dev - lower <= slack && truth >= dev - slack - spacing,
                "body {b} case {case}: {lower} {dev} {truth}"
            );
        }
    }
}

#[test]
fn tiny_triangles_about_a_many_sided_prism_meet_the_nearest_rim() {
    // A triangle a millionth across is all but a point, so its distance is the point's to
    // within that: the enclosure must hold the exact distance tightly from both sides,
    // whichever of the 40 rims (indexed in the cap's rim tree) is nearest.
    let mut rng = Rng(41);
    let stop = Stop::new();
    let gon = gon_corners(40);
    let body = gon_prism(&gon);
    let w = 1e-6;
    for case in 0..200 {
        let q = p(
            rng.next() * 1.6 - 0.3,
            rng.next() * 1.6 - 0.3,
            rng.next() * 1.6 - 0.3,
        );
        let m = mesh(&[[q, q + Vec3::new(w, 0.0, 0.0), q + Vec3::new(0.0, w, 0.0)]]);
        let truth = oracle_gon(q, &gon);
        let (dev, lower) =
            proven(mesh_to_body(&m, &body, Aim::Within(mm(w)), &mut big(), &stop).unwrap());
        assert!(
            lower <= truth + 2.0 * w && dev >= truth - 1e-12 && dev - lower <= w,
            "case {case} at {q:?}: {lower} {dev} {truth}"
        );
    }
}

/// PF2329 (a1e, research 98): a face's boundary lies on its surface within each use's
/// pcurve bound of its edge's curve, which the rims stand for. A 10 mm cube whose top edge
/// along `y = 0` is recorded 1e-3 and whose two uses of it are bounded 5e-4 (inside the
/// edge's record, so `Face::accuracy` skips them): a point off that edge, `sqrt 2` from it,
/// has an upper bound that covers a boundary 5e-4 off the edge, and a lower bound still
/// under the exact distance.
#[test]
fn a_rim_is_padded_by_its_uses_bounds_its_edges_record_holds() {
    use scx_num::cert::{Basis, Recorded};
    use std::sync::Arc;
    let rec = |x: f64| {
        Some(Arc::new(Recorded {
            acc: scx_num::units::Accuracy::new(mm(x)).unwrap(),
            basis: Basis::Measured,
        }))
    };
    let cube = cube_body(10.0);
    let edge = cube
        .edges()
        .find(|e| {
            e.bounding_box().is_some_and(|b| {
                let m = b.mid();
                m.y.abs() < 1e-2 && (m.z - 10.0).abs() < 1e-2
            })
        })
        .unwrap()
        .id();
    let users: Vec<_> = cube
        .faces()
        .filter(|f| f.uses().any(|u| u.edge().id() == edge))
        .map(scx_brep::Face::id)
        .collect();
    let mut d = cube.edit();
    d.edge_mut(edge).unwrap().accuracy = rec(1e-3);
    for f in users {
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
            .filter(|u| u.edge == edge)
        {
            u.bound = rec(5e-4);
        }
    }
    let (body, _) = d.finish(&doc()).unwrap();
    assert!(body.faces().all(|f| f.accuracy().is_none()), "(a1e)");
    let q = p(5.0, -1.0, 11.0);
    let m = mesh(&[[
        q,
        q + Vec3::new(0.1, 0.0, 0.0),
        q + Vec3::new(0.0, -0.1, 0.0),
    ]]);
    let truth = 2f64.sqrt();
    let at = m.positions().iter().position(|&x| x == q).unwrap();
    let got = vertex_distances(&m, &body, &Stop::new()).unwrap()[at];
    assert!(
        got.upper.mm() >= truth + 5e-4 - 1e-12 && got.lower.mm() <= truth,
        "{got:?}"
    );
}

// ---- Refusals and endings ----------------------------------------------------------------

#[test]
fn a_deviation_below_the_resolution_is_refused() {
    let body = cube_body(10.0);
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let tiny = Resolution::DEFAULT.zone().mm() * 0.5;
    for d in [tiny, f64::NAN, f64::INFINITY] {
        let r = prove_fit(
            &m,
            &body,
            Fit { deviation: mm(d) },
            &doc(),
            &mut big(),
            &Stop::new(),
        );
        assert_eq!(
            r,
            Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
        );
        assert_eq!(r.unwrap_err().name(), "deviation_below_resolution");
    }
}

#[test]
fn a_face_with_no_closed_form_is_unsupported_by_name() {
    // A sphere was this test's example until the cone, sphere and torus got closed forms
    // (ME6q); a NURBS patch (of a sphere's `uv` box) still has none.
    let sphere =
        scx_surface::Sphere::new(Frame::WORLD, mm(5.0), scx_num::frame::Sense::Forward).unwrap();
    let uv = scx_num::extent2d::Extent2d::from_bounds(0.1, 0.55, 0.4, 0.8).unwrap();
    let patch = scx_surface::Surface::Nurbs(std::sync::Arc::new(sphere.to_nurbs(&uv).unwrap()));
    let made = scx_make::face(
        &patch,
        &scx_make::Bound::Box(uv),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let r = vertex_distances(&m, &made.body, &Stop::new());
    match r {
        Err(e @ MeshError::Unsupported(MeshCause::FaceKind { face })) => {
            assert!(made.body.face(face).is_some());
            assert_eq!(e.name(), "unsupported_face_kind");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_empty_mesh_is_refused() {
    let body = cube_body(10.0);
    let m = mesh(&[]);
    let r = face_to_mesh(&body, &m, Aim::Below(mm(1.0)), &mut big(), &Stop::new());
    assert_eq!(r, Err(MeshError::Refused(MeshRefusal::Empty)));
    let r = mesh_to_body(&m, &body, Aim::Below(mm(1.0)), &mut big(), &Stop::new());
    assert_eq!(r, Err(MeshError::Refused(MeshRefusal::Empty)));
}

#[test]
fn a_spent_budget_is_unproven_with_no_deviation() {
    let body = cylinder_body(5.0, 10.0);
    let m = prism(5.0, 10.0, 32);
    let mut budget = Budget::new(5);
    let r = face_to_mesh(&body, &m, Aim::Within(mm(1e-9)), &mut budget, &Stop::new()).unwrap();
    assert!(
        matches!(
            r,
            Proof::Unproven {
                why: Short::Exhausted(_)
            }
        ),
        "{r:?}"
    );
}

#[test]
fn a_stop_is_an_error() {
    let body = cube_body(10.0);
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        face_to_mesh(&body, &m, Aim::Below(mm(1.0)), &mut big(), &stop),
        Err(MeshError::Stopped)
    );
    assert_eq!(vertex_distances(&m, &body, &stop), Err(MeshError::Stopped));
}

#[test]
fn the_search_is_deterministic() {
    let body = cylinder_body(5.0, 10.0);
    let m = prism(5.0, 10.0, 12);
    let run = || {
        let mut budget = big();
        let r = face_to_mesh(&body, &m, Aim::Within(mm(1e-2)), &mut budget, &Stop::new());
        (r, budget.used())
    };
    assert_eq!(run(), run());
}
