// Written for solidcorex. Apache-2.0.
//! The display mesh of a spline wall that curls down along one side, cut square by the flat ends
//! of a block. The wall's `x` runs with both parameters, so each end is a slanted line in `uv` and
//! crosses the lattice's lines where they crowd in the curl. Three points of an end made a
//! triangle in the end's own plane, folded onto the flat end beside it, and the body was refused.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{Tool, split};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::nurbs_sheet;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_tess::{Mesh, MeshTolerance, display_plan};
use scx_testkit::bodies::made::block;

const LENGTH: f64 = 60.0;
const CHORD: f64 = 0.1;

/// A block split by the wall: flat over 6 mm across, then curling down by 2 mm. Its `x` is
/// `60 u + 2 v`, and its middle row is `rise` higher.
fn body(rise: f64) -> Brep {
    let ks = [0.0, 0.0, 0.0, 0.0, 0.5, 0.8, 0.9, 1.0, 1.0, 1.0, 1.0];
    let across = [
        [-6.0, 0.0],
        [-4.0, 0.0],
        [-1.5, 0.0],
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, -0.4],
        [1.0, -2.0],
    ];
    let mut points = Vec::new();
    for (along, up) in [(0.0, 0.0), (0.5, rise), (1.0, 0.0)] {
        for (j, [y, z]) in across.iter().enumerate() {
            let v = (ks[j + 1] + ks[j + 2] + ks[j + 3]) / 3.0;
            points.push([LENGTH * along + 2.0 * v, *y, z + up]);
        }
    }
    let wall = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(3, ks.to_vec()).unwrap(),
        Net::new(3, 7, points).unwrap(),
        None,
    )
    .unwrap();
    let doc = Document::default();
    let sheet = nurbs_sheet(wall, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(8.0, -5.5, -1.5), Vec3::Z, Vec3::X).unwrap();
    let solid = block(&at, [42.0, 7.5, 3.5].map(Length::from_mm), &doc)
        .unwrap()
        .body;
    let tool = Tool::Sheet {
        sheet: &sheet,
        facing: sheet.faces().next().unwrap().id(),
    };
    split(&solid, &tool, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body
}

/// The sampled mesh of `b` at a turning bound of `degrees`, and the work it took.
fn shown(b: &Brep, degrees: f64) -> (Mesh, u64) {
    let spec = MeshTolerance {
        chord: CHORD,
        angle: Some(degrees.to_radians()),
    }
    .spec(LENGTH, b.resolution())
    .unwrap();
    let mut budget = Budget::new(1 << 32);
    let (plan, _) = display_plan(b, &spec, Proofs::Defer, &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("{degrees}: {e}"));
    assert!(plan.is_whole(), "{degrees}");
    (plan.mesh().clone(), budget.used())
}

/// The body is shown at every turning bound, for a few units of work a triangle: no triangle of
/// the wall stands on it, no two of the body fold back on each other, and each face is whole.
#[test]
fn a_curled_wall_cut_square_is_shown() {
    for rise in [0.0, 0.3] {
        let b = body(rise);
        let mut walls = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let wall = walls.next().unwrap().id().index();
        assert!(walls.next().is_none());
        for degrees in [5.0, 7.0, 10.0, 11.0, 12.0] {
            let what = format!("rise {rise} at {degrees}");
            let (m, work) = shown(&b, degrees);
            assert!(work < 10 * m.triangles.len() as u64, "{what}: {work}");
            let mut sides = BTreeMap::<_, Vec<_>>::new();
            for ((t, f), corners) in m.triangles.iter().zip(&m.face_of).zip(&m.normals) {
                let [a, b, c] = t.map(|i| m.positions[i as usize]);
                let n = (b - a).cross(c - a);
                let n = n / n.length();
                // One in an end's plane is at 90 degrees, one within the chord of the curl at 53.
                if f.index() == wall {
                    assert!(
                        corners.iter().all(|c| c.dot(n) > 0.5),
                        "{what}: {t:?} stands"
                    );
                }
                for [p, q] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
                    sides
                        .entry([p.min(q), p.max(q)])
                        .or_default()
                        .push((f.index(), n));
                }
            }
            let edges: BTreeSet<[u32; 2]> = m
                .edges
                .iter()
                .flat_map(|e| e.points.windows(2))
                .map(|w| [w[0].min(w[1]), w[0].max(w[1])])
                .collect();
            for (side, on) in &sides {
                for (i, (f, n)) in on.iter().enumerate() {
                    let of_face = on.iter().filter(|o| o.0 == *f).count();
                    let whole = if edges.contains(side) { 1 } else { 2 };
                    assert_eq!(of_face, whole, "{what}: face {f} at {side:?}");
                    for (_, o) in &on[i + 1..] {
                        assert!(n.dot(*o) > -0.99, "{what}: a fold at {side:?}");
                    }
                }
            }
        }
    }
}
