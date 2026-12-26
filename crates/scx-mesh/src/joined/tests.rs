// Written for solidcorex. Apache-2.0.
//! Which side of a shell another with no point clear of it is on (rows `PF8001`, `PF8084`).

use super::*;

/// The box from `lo` to `hi`, facing out, or in as a cavity.
fn cuboid(lo: [f64; 3], hi: [f64; 3], out: bool) -> Vec<[Point3; 3]> {
    let [a, b] = [lo, hi];
    let at = |i: usize| Point3 {
        x: if matches!(i & 3, 1 | 2) { b[0] } else { a[0] },
        y: if i & 3 >= 2 { b[1] } else { a[1] },
        z: if i >= 4 { b[2] } else { a[2] },
    };
    let quads = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    quads
        .iter()
        .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]])
        .map(|[a, b, c]| if out { [a, b, c] } else { [a, c, b] }.map(at))
        .collect()
}

/// What `apart` makes of the triangles: how many solids and cavities to take out of them.
fn parts(soup: &[[Point3; 3]]) -> Result<Option<[usize; 2]>, MeshError> {
    let (mut positions, mut triangles) = (Vec::new(), Vec::new());
    for t in soup {
        triangles.push(t.map(|p| {
            let known = positions.iter().position(|&q| q == p);
            let at = known.unwrap_or_else(|| {
                positions.push(p);
                positions.len() - 1
            });
            VertexId(u32::try_from(at).unwrap())
        }));
    }
    let mesh = TriMesh::checked(positions, triangles, Length::from_mm(0.0)).unwrap();
    let solids = apart(&mesh, &[], 1e-5, &mut Budget::unlimited(), &Stop::new())?;
    Ok(solids.map(|all| [all.len(), all.iter().map(|s| s.cavities.len()).sum()]))
}

/// The cube of 10 and `cavity`, started at each of the cavity's triangles.
fn sides(cavity: &[[Point3; 3]]) -> Vec<Result<Option<[usize; 2]>, MeshError>> {
    (0..cavity.len())
        .map(|start| {
            let mut soup = cuboid([0.0; 3], [10.0; 3], true);
            let mut cavity = cavity.to_vec();
            cavity.rotate_left(start);
            soup.extend(cavity);
            parts(&soup)
        })
        .collect()
}

/// A box 1.8e-5 thick across a wall, half of it either side: its two lids say opposite sides, so it
/// has none, whichever comes first.
#[test]
fn a_cavity_thinner_than_the_slack_across_a_wall_has_no_side() {
    let thin = cuboid([10.0 - 9e-6, 1.0, 4.0], [10.0 + 9e-6, 2.0, 5.0], false);
    let got = sides(&thin);
    let meets =
        |r: &Result<_, _>| matches!(r, Err(MeshError::Refused(MeshRefusal::ShellsMeet { .. })));
    assert!(got.iter().all(meets), "{got:?}");
}

/// A cavity that lies on the whole of its solid's outside, 4e-6 within it: every triangle says
/// inside.
#[test]
fn a_cavity_that_lies_on_the_whole_of_its_solid_is_in_it() {
    let got = sides(&cuboid([4e-6; 3], [10.0 - 4e-6; 3], false));
    assert!(got.iter().all(|r| matches!(r, Ok(Some([1, 1])))), "{got:?}");
}

/// A plate with no side to be on refuses the mesh wherever it stands in it: before or after two
/// cubes that overlap, or a block with a pocket flush with its face, which alone take a mesh
/// apart.
#[test]
fn a_solid_with_no_side_is_refused_beside_shells_that_are_told() {
    let mut plate = cuboid([0.0; 3], [20.0; 3], true);
    plate.extend(cuboid(
        [20.0 - 9e-6, 5.0, 8.0],
        [20.0 + 9e-6, 6.0, 9.0],
        true,
    ));
    let mut cubes = cuboid([40.0; 3], [60.0; 3], true);
    cubes.extend(cuboid([45.0; 3], [65.0; 3], true));
    let mut pocket = cuboid([80.0; 3], [100.0; 3], true);
    pocket.extend(cuboid([85.0, 85.0, 90.0], [95.0, 95.0, 100.0], false));
    for (other, alone) in [(cubes, [2, 0]), (pocket, [1, 1])] {
        assert_eq!(parts(&other).unwrap(), Some(alone));
        for soup in [
            [plate.clone(), other.clone()],
            [other.clone(), plate.clone()],
        ] {
            let got = parts(&soup.concat());
            assert!(
                matches!(got, Err(MeshError::Refused(MeshRefusal::ShellsMeet { .. }))),
                "{alone:?}: {got:?}"
            );
        }
    }
}
