// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/display_plan_tests.rs` (B5): a rounded body's display
//! mesh, read through [`scx_tess::display_plan`].

use std::collections::{HashMap, HashSet};

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::{Length, Resolution};
use scx_surface::Surface;
use scx_tess::{Mesh, TessSpec, display_plan, face_index};

use super::{block, cut, cylinder, fillet, p3, vol};

/// Every triangle edge, its ends merged by exact position, is used once each way: the mesh
/// is closed and oriented (no cracks, no T-junctions).
fn assert_watertight(m: &Mesh, name: &str) {
    let key = |i: u32| {
        let p = m.positions[i as usize];
        [
            (p.x + 0.0).to_bits(),
            (p.y + 0.0).to_bits(),
            (p.z + 0.0).to_bits(),
        ]
    };
    let mut uses: HashMap<([u64; 3], [u64; 3]), i32> = HashMap::new();
    for t in &m.triangles {
        for e in 0..3 {
            let (a, b) = (key(t[e]), key(t[(e + 1) % 3]));
            if a != b {
                *uses.entry((a, b)).or_default() += 1;
                *uses.entry((b, a)).or_default() -= 1;
            }
        }
    }
    let open = uses.values().filter(|n| **n != 0).count();
    assert_eq!(open, 0, "{name}: unmatched directed edges");
}

/// The mesh's enclosed volume (divergence theorem) and its area.
fn measure(m: &Mesh) -> (f64, f64) {
    m.triangles.iter().fold((0.0, 0.0), |(v, a), t| {
        let [p, q, r] = t.map(|i| m.positions[i as usize].to_vec());
        (
            v + p.dot(q.cross(r)) / 6.0,
            a + 0.5 * (q - p).cross(r - p).length(),
        )
    })
}

/// `display_plan_tests.rs::flat_faces_beside_curved_ones_stay_watertight_and_within_the_chord`.
/// A 20 x 10 x 5 box with its top edges rounded 1.5, and the box with a 2 mm hole through
/// it, meshed at chord 0.01: closed and oriented, every face meshed within the chord (each
/// face's proved bound), the mesh volume within area × chord of the exact one, and the flat
/// faces carry no interior nodes (SolidCraft read that as fewer flat triangles than curved,
/// which the holed plate's rims do not give scx's mesher: 80 flat to 64 curved).
#[test]
fn flat_faces_beside_curved_ones_stay_watertight_and_within_the_chord() {
    let tol = 0.01;
    let bx = block([0.0; 3], [20.0, 10.0, 5.0]);
    let top = [
        p3(10.0, 0.0, 5.0),
        p3(20.0, 5.0, 5.0),
        p3(10.0, 10.0, 5.0),
        p3(0.0, 5.0, 5.0),
    ];
    let rounded = fillet(&bx, &top, 1.5).unwrap();
    let holed = cut(&bx, &cylinder([10.0, 5.0, -1.0], [0.0, 0.0, 1.0], 2.0, 7.0));
    for (name, body) in [("filleted box", &rounded), ("box with a hole", &holed)] {
        let m = mesh(body, tol);
        assert_watertight(&m, name);
        for f in body.faces() {
            assert!(
                m.face_of.contains(&face_index(f.id())),
                "{name}: face {} unmeshed",
                f.id()
            );
        }
        let worst = m
            .chord_bound
            .iter()
            .map(|(_, c)| c.mm())
            .fold(0.0, f64::max);
        assert!(worst <= tol * 1.05, "{name}: chord {worst}");
        let (got, area) = measure(&m);
        let want = vol(body);
        assert!(got > 0.0, "{name}: inside out");
        assert!(
            (got - want).abs() <= area * tol * 1.5,
            "{name}: {got} vs {want}"
        );
        // A flat face carries no interior nodes: every corner of its triangles is on an edge's
        // polyline, the nodes the curved neighbour set there.
        let key = |i: u32| {
            let p = m.positions[i as usize];
            [
                (p.x + 0.0).to_bits(),
                (p.y + 0.0).to_bits(),
                (p.z + 0.0).to_bits(),
            ]
        };
        let on_edges: HashSet<[u64; 3]> = m
            .edges
            .iter()
            .flat_map(|e| e.points.iter().map(|&i| key(i)))
            .collect();
        let (mut flat, mut curved) = (0, 0);
        for f in body.faces() {
            let tris = m
                .triangles
                .iter()
                .zip(&m.face_of)
                .filter(|(_, x)| **x == face_index(f.id()));
            if matches!(f.surface(), Surface::Plane(_)) {
                for (t, _) in tris {
                    flat += 1;
                    assert!(
                        t.iter().all(|&i| on_edges.contains(&key(i))),
                        "{name}: an interior node on face {}",
                        f.id()
                    );
                }
            } else {
                curved += tris.count();
            }
        }
        assert!(
            flat > 0 && curved > 0,
            "{name}: {flat} flat, {curved} curved triangles"
        );
    }
}

fn mesh(b: &Brep, chord: f64) -> Mesh {
    let spec = TessSpec::new(Length::from_mm(chord), Resolution::DEFAULT).unwrap();
    let (plan, _) = display_plan(
        b,
        &spec,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(plan.is_whole(), "{:?}", plan.unmeshed);
    plan.mesh().clone()
}
