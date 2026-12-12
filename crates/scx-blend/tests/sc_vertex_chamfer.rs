// Written for solidcorex. Apache-2.0.
//! SolidCraft's vertex chamfer tests (`crates/engine/tests/unit/cmd/vertex_chamfer_tests.rs`,
//! row PF3018) as scx library tests: [`vertex_chamfers`] works each corner's cut out, and the
//! caller cuts each corner's tool from the block with a Boolean, as SolidCraft's
//! `solid.vertex_chamfer` does. The block is SolidCraft's, 40 x 30 x 10 from the origin. The
//! app's parameter checks (a body named by a number, a missing key) stay the app's.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{VertexChamfer, VertexChamferRefusal, VertexCut, vertex_chamfers};
use scx_brep::Brep;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::{block, cut, p3, rel, sound, vertex_at, vol, with_cx};

const BLOCK: f64 = 40.0 * 30.0 * 10.0;

fn the_block() -> Brep {
    block([0.0; 3], [40.0, 30.0, 10.0])
}

/// The point on the three planes `(n, d)`, `n . p = d`, by Cramer's rule.
fn meet(planes: [(Vec3, f64); 3]) -> Point3 {
    let [(a, da), (b, db), (c, dc)] = planes;
    let det = a.dot(b.cross(c));
    let p = (b.cross(c) * da + c.cross(a) * db + a.cross(b) * dc) * (1.0 / det);
    Point3::new(p.x, p.y, p.z)
}

/// The cut's tool as a body: the tetrahedron of its four half-spaces, each face's ring
/// turned so its normal is the half-space's outward one.
fn tool(c: &VertexCut) -> Brep {
    let planes: Vec<(Vec3, f64)> = c.tool.iter().map(|(n, d)| (**n, *d)).collect();
    // corner j lies on every plane but j
    let corners: Vec<Point3> = (0..4)
        .map(|j| {
            let o: Vec<(Vec3, f64)> = (0..4).filter(|&i| i != j).map(|i| planes[i]).collect();
            meet([o[0], o[1], o[2]])
        })
        .collect();
    let rings: Vec<Vec<usize>> = (0..4)
        .map(|i| {
            let mut r: Vec<usize> = (0..4).filter(|&j| j != i).collect();
            let n = (corners[r[1]] - corners[r[0]]).cross(corners[r[2]] - corners[r[0]]);
            if n.dot(planes[i].0) < 0.0 {
                r.swap(1, 2);
            }
            r
        })
        .collect();
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

/// SolidCraft's `solid.vertex_chamfer`: the corners' cuts, each tool cut from the body.
fn chamfered(b: &Brep, asks: &[([f64; 3], [f64; 3])]) -> Result<Brep, VertexChamferRefusal> {
    let asks: Vec<VertexChamfer> = asks
        .iter()
        .map(|&(at, distances)| VertexChamfer {
            vertex: vertex_at(b, at),
            distances,
        })
        .collect();
    let cuts = vertex_chamfers(b, &asks)?;
    let mut out = b.clone();
    for c in &cuts {
        let before = vol(&out);
        out = cut(&out, &tool(c));
        // the cut takes the corner's tetrahedron alone
        assert!(
            (before - vol(&out) - c.volume).abs() < 1e-9 * BLOCK,
            "{c:?}"
        );
    }
    Ok(out)
}

/// `vertex_chamfer_tests.rs::the_four_top_corners_at_once`: d = 2 at each top corner takes
/// `8 / 6` each and adds one face each.
#[test]
fn the_four_top_corners_at_once() {
    let top = [
        [0.0, 0.0, 10.0],
        [40.0, 0.0, 10.0],
        [0.0, 30.0, 10.0],
        [40.0, 30.0, 10.0],
    ];
    let asks: Vec<_> = top.iter().map(|&p| (p, [2.0; 3])).collect();
    let done = chamfered(&the_block(), &asks).unwrap();
    assert!(
        rel(vol(&done), BLOCK - 4.0 * 8.0 / 6.0) < 1e-9,
        "{}",
        vol(&done)
    );
    assert_eq!(done.faces().count(), 6 + 4);
    sound("four corners", &done);
}

/// `vertex_chamfer_tests.rs::unequal_distances_go_along_x_y_and_z`: 1 along X, 2 along Y and
/// 3 along Z at the far top corner take `1 * 2 * 3 / 6 = 1`.
#[test]
fn unequal_distances_go_along_x_y_and_z() {
    let done = chamfered(&the_block(), &[([40.0, 30.0, 10.0], [1.0, 2.0, 3.0])]).unwrap();
    assert!(rel(vol(&done), BLOCK - 1.0) < 1e-9, "{}", vol(&done));
    let c = &vertex_chamfers(
        &the_block(),
        &[VertexChamfer {
            vertex: vertex_at(&the_block(), [40.0, 30.0, 10.0]),
            distances: [1.0, 2.0, 3.0],
        }],
    )
    .unwrap()[0];
    let mut got = c.points.to_vec();
    got.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    for (g, w) in got
        .iter()
        .zip([[39.0, 30.0, 10.0], [40.0, 28.0, 10.0], [40.0, 30.0, 7.0]])
    {
        assert!((*g - p3(w)).length() < 1e-12, "{got:?}");
    }
}

/// A vertex chamfer ask and the refusal SolidCraft words it with.
type Ask<'a> = (&'a [([f64; 3], [f64; 3])], &'a str);

/// `vertex_chamfer_tests.rs::what_cannot_be_cut_is_refused_and_leaves_the_block`: a distance
/// reaching the end of its edge, a vertex asked twice, two corners whose cuts meet on their
/// edge, and a distance not above zero are refused, and the block is left as it was. (A pick
/// off every vertex is the app's; here a vertex is an id.)
#[test]
fn what_cannot_be_cut_is_refused_and_leaves_the_block() {
    let b = the_block();
    let o = [0.0; 3];
    let cases: [Ask<'_>; 5] = [
        (&[(o, [10.0; 3])], "reaches the end"),
        (&[(o, [1.0; 3]), (o, [1.0; 3])], "twice"),
        (
            &[(o, [20.0, 1.0, 1.0]), ([40.0, 0.0, 0.0], [20.0, 1.0, 1.0])],
            "meet on the edge",
        ),
        (&[(o, [0.0, 1.0, 1.0])], "distance"),
        (&[(o, [-1.0, 1.0, 1.0])], "distance"),
    ];
    for (asks, why) in cases {
        let e = chamfered(&b, asks).unwrap_err();
        let ok = match why {
            "reaches the end" => matches!(e, VertexChamferRefusal::TooLong { .. }),
            "twice" => matches!(e, VertexChamferRefusal::Twice { .. }),
            "meet on the edge" => matches!(e, VertexChamferRefusal::Overlap { .. }),
            _ => matches!(e, VertexChamferRefusal::Distance { .. }),
        };
        assert!(ok, "{why}: {e:?}");
    }
    assert!(rel(vol(&b), BLOCK) < 1e-12);
}
