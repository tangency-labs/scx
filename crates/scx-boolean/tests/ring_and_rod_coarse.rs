// Written for solidcorex. Apache-2.0.
//! What a ring torus and a rod across it share, meshed coarsely. The two faces cut the same
//! corners of the edges between them, and one chord across a corner may be a side of both. Each
//! is split until none is shared: splitting one may lay the face on another.
//!
//! **Truth.** The mesh is closed, each side between two triangles, and every triangle of the
//! torus and of the rod lies within the chord of its surface in closed form. No two triangles
//! turn back over each other but where the solid's own edge is as sharp: two faces' triangles,
//! each facing with its surface's closed-form normals. On a display no triangle of the torus faces
//! away from it at a corner either.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::Surface;
use scx_tess::{TessSpec, display_plan, tessellate};
use scx_testkit::bodies::made::{cylinder, torus};
use scx_testkit::mesh as oracle;

/// What is wrong with the mesh at `chord`, the proved one or a display's in the mode given, of the
/// ring of tube 1 and hole `hole` about z and the rod of radius `rod` along y through `(x, z)`,
/// `None` for nothing.
fn wrong(
    hole: f64,
    [x, z]: [f64; 2],
    rod: f64,
    op: BooleanOp,
    chord: f64,
    display: Option<Proofs>,
) -> Option<String> {
    let (mm, doc) = (Length::from_mm, Document::default());
    let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&flat, mm(1.0 + hole), mm(1.0), &doc).unwrap().body;
    let along = Frame::new(Point3::new(x, -5.0, z), Vec3::Y, Vec3::X).unwrap();
    let tool = cylinder(&along, mm(rod), mm(10.0), &doc).unwrap().body;
    let body = boolean(&ring, &tool, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let spec = TessSpec::new(mm(chord), body.resolution()).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let made = match display {
        None => tessellate(&body, &spec, &mut budget, &stop).map_err(|e| format!("{e:?}")),
        Some(mode) => match display_plan(&body, &spec, mode, &mut budget, &stop) {
            Ok((plan, _)) if plan.is_whole() => Ok(plan.mesh().clone()),
            Ok((plan, _)) => Err(format!("{:?}", plan.unmeshed)),
            Err(e) => Err(format!("{e:?}")),
        },
    };
    let m = match made {
        Ok(m) => m,
        Err(e) => return Some(e),
    };
    let closed = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let mut own = oracle::Surfaces {
        face: Vec::new(),
        normals: Vec::new(),
    };
    let (mut far, mut away) = (0.0_f64, 0);
    for (t, &f) in m.triangles.iter().zip(&m.face_of) {
        let on_ring = match body.face(scx_tess::face_id(f)).unwrap().surface() {
            Surface::Torus(_) => true,
            Surface::Cylinder(_) => false,
            other => panic!("{other:?}"),
        };
        let at = t.map(|i| m.positions[i as usize]);
        let [a, b, c] = at;
        own.face.push(f.index());
        own.normals.push(at.map(|q| {
            let n = if on_ring {
                let out = Vec3::new(q.x, q.y, 0.0);
                q - (Point3::ORIGIN + out * ((1.0 + hole) / out.length()))
            } else {
                // The rod's wall faces the axis where the rod is taken away.
                let out = Vec3::new(q.x - x, 0.0, q.z - z);
                if op == BooleanOp::Subtract { -out } else { out }
            };
            let n = n / n.length();
            [n.x, n.y, n.z]
        }));
        let n = (b - a).cross(c - a);
        let against = |k: &[f64; 3]| n.dot(Vec3::new(k[0], k[1], k[2])) <= 0.0;
        if display.is_some() && on_ring && own.normals.last().unwrap().iter().any(against) {
            away += 1;
        }
        for i in 0..=8 {
            for j in 0..=(8 - i) {
                let q = a + (b - a) * (f64::from(i) / 8.0) + (c - a) * (f64::from(j) / 8.0);
                far = far.max(if on_ring {
                    let w = sqrt(q.x * q.x + q.y * q.y) - 1.0 - hole;
                    (sqrt(w * w + q.z * q.z) - 1.0).abs()
                } else {
                    let (u, w) = (q.x - x, q.z - z);
                    (sqrt(u * u + w * w) - rod).abs()
                });
            }
        }
    }
    let bad = oracle::body_violations(&closed, &own, oracle::Limits::default());
    (!bad.is_empty() || away > 0 || far > chord * (1.0 + 1e-9)).then(|| {
        let some = &bad[..bad.len().min(4)];
        format!("{some:?}, {away} facing away, {far} off")
    })
}

#[test]
fn a_ring_and_a_rod_across_it_are_meshed_coarsely() {
    let mut bad = Vec::new();
    for (hole, at, rod, op, chord) in [
        (0.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.2),
        (0.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.4),
        (0.2, [0.5, 0.3], 0.8, BooleanOp::Intersect, 0.15),
        // The rod taken away leaves a thin lip.
        (0.2, [0.5, 0.6], 0.8, BooleanOp::Subtract, 0.25),
        (0.2, [0.5, 0.6], 0.8, BooleanOp::Subtract, 0.4),
        // Holes wider than the tube, whose meshes the narrow holes' rules leave alone.
        (1.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.25),
        (1.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.4),
    ] {
        if let Some(w) = wrong(hole, at, rod, op, chord, None) {
            bad.push(format!(
                "hole {hole}, rod {rod} at {at:?}, chord {chord}: {w}"
            ));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Displays of a ring less a rod that come out clean with a narrow hole's torus held as finely
/// everywhere as its hole asks. On the coarser lattice of a hole bounded apart, read by their sag
/// at a few points alone, the first three had triangles facing away or were refused (PF8585); the
/// fourth, a hole as wide as the tube, was refused when its display was charted as a proved mesh
/// is. The last two were refused as folded with their folds mended once.
#[test]
fn a_ring_less_a_rod_is_displayed_coarsely() {
    let mut bad = Vec::new();
    for (hole, at, rod, chord) in [
        (0.2, [0.5, 0.6], 0.8, 0.15),
        (0.2, [1.0, 0.3], 1.6, 0.1),
        (0.5, [1.5, 0.0], 0.8, 0.2),
        (1.0, [2.5, 0.6], 1.6, 0.2),
        (0.03, [0.45, 0.12], 1.01, 0.26),
        (0.02, [0.43, 0.71], 1.67, 0.31),
    ] {
        for mode in [Proofs::Sample, Proofs::Defer] {
            if let Some(w) = wrong(hole, at, rod, BooleanOp::Subtract, chord, Some(mode)) {
                bad.push(format!(
                    "{mode:?}, hole {hole}, rod {rod} at {at:?}, chord {chord}: {w}"
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A separate ring with a narrow hole does not change how the rest of a display is mended: the
/// triangles off it, or the refusal, are those beside a wide ring there (PF8585). With its longer
/// mending on every face, a ring of hole 1.2 less a block ran for minutes where it is refused in
/// milliseconds alone.
#[test]
fn a_tight_ring_beside_a_wide_one_leaves_its_display_alone() {
    let (mm, doc) = (Length::from_mm, Document::default());
    let ring = |x: f64, hole: f64| {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        torus(&at, mm(1.0 + hole), mm(1.0), &doc).unwrap().body
    };
    let across = Frame::new(Point3::new(0.5, -5.0, 0.3), Vec3::Y, Vec3::X).unwrap();
    let rod = cylinder(&across, mm(1.6), mm(10.0), &doc).unwrap().body;
    let join = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut PlainCx::new().cx(&doc)).unwrap();
    let alone = join(&ring(0.0, 1.0), &rod, BooleanOp::Intersect).body;
    let beside = |hole: f64| join(&alone, &ring(20.0, hole), BooleanOp::Union).body;
    let (tight, wide) = (beside(0.1), beside(1.0));
    // The triangles short of the second ring; `None` for a display that is not whole.
    let short_of_it = |body: &Brep, mode, chord| {
        let spec = TessSpec::new(mm(chord), body.resolution()).unwrap();
        let made = display_plan(body, &spec, mode, &mut Budget::unlimited(), &Stop::new());
        let (plan, _) = made.ok().filter(|(plan, _)| plan.is_whole())?;
        let m = plan.mesh();
        let near = |t: &&[u32; 3]| m.positions[t[0] as usize].x < 10.0;
        Some(m.triangles.iter().filter(near).count())
    };
    for mode in [Proofs::Sample, Proofs::Defer] {
        for chord in [0.1, 0.2, 0.3] {
            assert_eq!(
                short_of_it(&tight, mode, chord),
                short_of_it(&wide, mode, chord),
                "{mode:?}, chord {chord}"
            );
        }
    }
}
