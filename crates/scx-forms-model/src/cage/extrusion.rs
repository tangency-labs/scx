// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_cage/extrusion.rs` (pin 08ddd4cd09), which has no upstream.
// Changes: controls are `Point3`; the pin's "editable cage budget exceeded" splits into an
// empty cage (`CageError::Invalid`, the pin's reason) and a cage past its caps
// (`CageError::TooLarge`).
//! Stable quad extrusion with explicit cap controls and oriented side faces.
//!
//! | pin (`geom::form_cage::extrusion`) | here |
//! |---|---|
//! | `Wall`, `Extrusion`, `Selection` | [`Wall`], [`Extrusion`], [`Selection`] |
//! | `displaced`, `extrude` | [`displaced`], [`extrude`] |
//! | `key`, `edges`, `boundary_of` | private, same names |

use std::collections::{BTreeMap, BTreeSet};

use scx_num::vector3d::{Point3, Vec3};

use super::{COORDINATE_LIMIT, CageGeometry, MAX_FACES, MAX_POINTS, bad, finite};
use crate::error::{CageError, Result};

/// The least displacement of a real (not influence) extrusion (the pin's `1e-9`).
const MIN_DISPLACEMENT: f64 = 1e-9;

/// The appended wall face and its directed source and cap edges.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Wall {
    /// Face index in the result.
    pub face: usize,
    /// Directed edge on the source cage.
    pub base: [usize; 2],
    /// Directed edge on the cap.
    pub cap: [usize; 2],
}

/// Result of a cage extrusion, retaining source identity.
#[derive(Clone, Debug, PartialEq)]
pub struct Extrusion {
    /// New controls and face cycles.
    pub cage: CageGeometry,
    /// Selected source controls mapped to their cap controls.
    pub cap: BTreeMap<usize, usize>,
    /// Appended side faces in result order.
    pub walls: Vec<Wall>,
}

/// The part of a cage to extrude.
#[derive(Clone, Copy, Debug)]
pub enum Selection<'a> {
    /// Move these face slots onto the cap.
    Faces(&'a [usize]),
    /// Add a strip to these true free edges.
    Boundary(&'a [[usize; 2]]),
}

/// Translate one control within the editable Form coordinate budget.
pub fn displaced(point: Point3, delta: Vec3) -> Result<Point3> {
    let point = point + delta;
    if !point.is_finite() || point.max_dimension() > COORDINATE_LIMIT {
        return Err(bad("extrusion coordinates must remain within 100000 mm"));
    }
    Ok(point)
}

fn key([a, b]: [usize; 2]) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn edges(face: &[usize]) -> impl Iterator<Item = [usize; 2]> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
        .take(face.len())
        .map(|(a, b)| [a, b])
}

fn boundary_of<'a>(
    faces: impl Iterator<Item = &'a Vec<usize>>,
) -> BTreeMap<(usize, usize), Option<[usize; 2]>> {
    let mut boundary = BTreeMap::new();
    for edge in faces.flat_map(|face| edges(face)) {
        boundary
            .entry(key(edge))
            .and_modify(|e| *e = None)
            .or_insert(Some(edge));
    }
    boundary
}

/// Extrude an oriented manifold quad cage without compacting control IDs. A zero
/// displacement is accepted only for replaying the topology of an influence.
pub fn extrude(
    points: &[Point3],
    faces: &[Vec<usize>],
    selected: Selection<'_>,
    delta: Vec3,
    influence: bool,
) -> Result<Extrusion> {
    if points.is_empty() || faces.is_empty() {
        return Err(bad("editable cage budget exceeded"));
    }
    if points.len() > MAX_POINTS || faces.len() > MAX_FACES {
        return Err(CageError::TooLarge { op: "cage" });
    }
    if faces
        .iter()
        .any(|face| face.len() != 4 || face.iter().any(|&v| v >= points.len()))
    {
        return Err(bad("stable extrusion requires an all-quad evaluator"));
    }
    if !finite(delta) || (!influence && delta.length() < MIN_DISPLACEMENT) {
        return Err(bad("extrusion needs a finite nonzero displacement"));
    }
    let (selected_faces, boundary, vertices) = match selected {
        Selection::Faces(ids) => {
            if ids.is_empty() || ids.len() > faces.len() {
                return Err(bad("select distinct existing faces"));
            }
            let selected: BTreeSet<_> = ids.iter().copied().collect();
            if selected.len() != ids.len() {
                return Err(bad("select distinct existing faces"));
            }
            let region = selected
                .iter()
                .map(|&id| {
                    faces
                        .get(id)
                        .ok_or_else(|| bad("select distinct existing faces"))
                })
                .collect::<Result<Vec<_>>>()?;
            let vertices = region
                .iter()
                .flat_map(|f| f.iter().copied())
                .collect::<BTreeSet<_>>();
            let boundary = boundary_of(region.into_iter())
                .into_values()
                .flatten()
                .collect::<Vec<_>>();
            (selected, boundary, vertices)
        }
        Selection::Boundary(ids) => {
            if ids.is_empty() || ids.len() > points.len() {
                return Err(bad("select distinct free evaluator edges to extrude"));
            }
            let unique: BTreeSet<_> = ids.iter().copied().map(key).collect();
            if unique.len() != ids.len() {
                return Err(bad("duplicate extrusion edge"));
            }
            let available = boundary_of(faces.iter());
            let boundary = unique
                .iter()
                .map(|e| {
                    available
                        .get(e)
                        .copied()
                        .flatten()
                        .ok_or_else(|| bad("extrusion requires a true free evaluator edge"))
                })
                .collect::<Result<Vec<_>>>()?;
            let vertices = boundary.iter().flatten().copied().collect();
            (BTreeSet::new(), boundary, vertices)
        }
    };
    let rim: BTreeSet<_> = boundary.iter().flatten().copied().collect();
    if !selected_faces.is_empty() {
        let mut incidence = BTreeMap::<usize, usize>::new();
        for &vertex in boundary.iter().flatten() {
            let degree = incidence.entry(vertex).or_default();
            *degree += 1;
            if *degree > 2 {
                return Err(bad(
                    "extrusion selection has disconnected fans at a control",
                ));
            }
        }
    }
    if points.len() + rim.len() > MAX_POINTS || faces.len() + boundary.len() > MAX_FACES {
        return Err(CageError::TooLarge { op: "cage" });
    }
    if !selected_faces.is_empty()
        && faces
            .iter()
            .enumerate()
            .filter(|(i, _)| !selected_faces.contains(i))
            .flat_map(|(_, f)| f.iter())
            .any(|v| vertices.contains(v) && !rim.contains(v))
    {
        return Err(bad("extrusion selection branches at a control"));
    }
    let mut cage = CageGeometry {
        points: points.to_vec(),
        faces: faces.to_vec(),
    };
    let mut cap = BTreeMap::new();
    for v in vertices {
        let point = displaced(*points.get(v).ok_or_else(|| bad("invalid vertex"))?, delta)?;
        let destination = if rim.contains(&v) {
            let index = cage.points.len();
            cage.points.push(point);
            index
        } else {
            *cage
                .points
                .get_mut(v)
                .ok_or_else(|| bad("missing interior extrusion control"))? = point;
            v
        };
        cap.insert(v, destination);
    }
    for id in selected_faces {
        for v in cage
            .faces
            .get_mut(id)
            .ok_or_else(|| bad("missing cap face slot"))?
        {
            *v = *cap.get(v).ok_or_else(|| bad("missing cap face control"))?;
        }
    }
    let mut walls = Vec::new();
    for [a, b] in boundary {
        let u = *cap
            .get(&a)
            .ok_or_else(|| bad("missing first extrusion cap control"))?;
        let v = *cap
            .get(&b)
            .ok_or_else(|| bad("missing second extrusion cap control"))?;
        let face = cage.faces.len();
        let vertices = match selected {
            Selection::Faces(_) => vec![a, b, v, u],
            Selection::Boundary(_) => vec![b, a, u, v],
        };
        cage.faces.push(vertices);
        walls.push(Wall {
            face,
            base: [a, b],
            cap: [u, v],
        });
    }
    Ok(Extrusion { cage, cap, walls })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cage::{Primitive, build};

    #[test]
    fn face_extrusion_refuses_disconnected_selected_fans_and_keeps_adjacent_strips() {
        let source = build(Primitive::Plane, [2.0; 3], [2, 2, 1], [0.0; 2], &[]).unwrap();
        let points = source.points.clone();
        let faces = source.faces.clone();
        for selection in [&[0, 3][..], &[1, 2][..]] {
            let result = extrude(
                &source.points,
                &source.faces,
                Selection::Faces(selection),
                Vec3::Z,
                false,
            );
            assert!(matches!(
                result,
                Err(CageError::Invalid {
                    why: "extrusion selection has disconnected fans at a control",
                    ..
                })
            ));
            assert_eq!(source.points, points);
            assert_eq!(source.faces, faces);
        }
        let valid = extrude(
            &source.points,
            &source.faces,
            Selection::Faces(&[0, 1]),
            Vec3::Z,
            false,
        )
        .unwrap();
        assert_eq!(valid.walls.len(), 6);
        assert_eq!(valid.cage.faces.len(), source.faces.len() + 6);
        assert_eq!(&valid.cage.points[..source.points.len()], &source.points);
    }

    /// The flat square of side 2 about the origin, as `n` by `n` faces.
    fn plane(n: usize) -> CageGeometry {
        build(Primitive::Plane, [2.0; 3], [n, n, 1], [0.0; 2], &[]).unwrap()
    }

    fn at(cage: &CageGeometry, x: f64, y: f64) -> usize {
        let p = Point3::new(x, y, 0.0);
        cage.points.iter().position(|&q| q == p).unwrap()
    }

    fn lift(cage: &CageGeometry, selected: Selection<'_>) -> Result<Extrusion> {
        extrude(&cage.points, &cage.faces, selected, Vec3::Z, false)
    }

    fn why(result: Result<Extrusion>) -> &'static str {
        match result {
            Err(CageError::Invalid { why, .. }) => why,
            other => panic!("{other:?}"),
        }
    }

    /// Every edge is gone along at most once each way, so faces that share one agree on the side they show.
    fn assert_sides_agree(cage: &CageGeometry) {
        let mut seen = BTreeSet::new();
        for edge in cage.faces.iter().flat_map(|f| edges(f)) {
            assert!(seen.insert(edge), "{edge:?} twice in {:?}", cage.faces);
        }
    }

    #[test]
    fn a_control_inside_the_selected_faces_moves_with_them_and_keeps_its_index() {
        let source = plane(2);
        let centre = at(&source, 0.0, 0.0);
        let out = lift(&source, Selection::Faces(&[0, 1, 2, 3])).unwrap();
        assert_eq!(out.cage.points.len(), 9 + 8);
        assert_eq!(out.cage.faces.len(), 4 + 8);
        assert_eq!(out.cap.len(), 9);
        for (v, &p) in source.points.iter().enumerate() {
            assert_eq!(out.cage.points[out.cap[&v]], p + Vec3::Z);
            if v == centre {
                assert_eq!(out.cap[&v], v);
            } else {
                assert!(out.cap[&v] >= 9);
                assert_eq!(out.cage.points[v], p);
            }
        }
        assert_sides_agree(&out.cage);
        // the lifted faces are the source's, corner by corner, and the open edge is the one it had
        for (lifted, face) in out.cage.faces.iter().zip(&source.faces) {
            let want: Vec<_> = face.iter().map(|v| out.cap[v]).collect();
            assert_eq!(lifted, &want);
        }
        assert_eq!(
            boundary_of(out.cage.faces.iter())
                .into_values()
                .flatten()
                .count(),
            8
        );
        for wall in &out.walls {
            assert!(edges(&out.cage.faces[wall.face]).any(|e| e == wall.base));
            assert_eq!(wall.cap, wall.base.map(|v| out.cap[&v]));
        }
    }

    #[test]
    fn free_edges_grow_a_strip_that_shows_the_same_side() {
        let source = plane(2);
        let [a, b, c] = [(-1.0, -1.0), (0.0, -1.0), (1.0, -1.0)].map(|(x, y)| at(&source, x, y));
        let d = at(&source, -1.0, 0.0);
        // one edge, either way round, one that its face goes along from the higher index to the lower, and two
        // that share a control
        for (picked, points, base) in [
            (&[[a, b]][..], 2, vec![[a, b]]),
            (&[[b, a]][..], 2, vec![[a, b]]),
            (&[[a, d]][..], 2, vec![[d, a]]),
            (&[[c, b], [a, b]][..], 3, vec![[a, b], [b, c]]),
        ] {
            let out = lift(&source, Selection::Boundary(picked)).unwrap();
            assert_eq!(out.cage.points.len(), 9 + points, "{picked:?}");
            assert_eq!(out.cage.points[..9], source.points);
            assert_eq!(out.cage.faces[..4], source.faces);
            let bases: Vec<_> = out.walls.iter().map(|w| w.base).collect();
            assert_eq!(bases, base, "{picked:?}");
            for (i, wall) in out.walls.iter().enumerate() {
                assert_eq!(wall.face, 4 + i);
                let ([a, b], [u, v]) = (wall.base, wall.cap);
                assert_eq!(out.cage.faces[wall.face], [b, a, u, v]);
                assert_eq!(out.cage.points[u], source.points[a] + Vec3::Z);
                assert_eq!(out.cage.points[v], source.points[b] + Vec3::Z);
            }
            assert_sides_agree(&out.cage);
        }
    }

    #[test]
    fn edges_that_are_not_free_or_named_twice_are_refused() {
        const DISTINCT: &str = "select distinct free evaluator edges to extrude";
        const FREE: &str = "extrusion requires a true free evaluator edge";
        const TWICE: &str = "duplicate extrusion edge";
        let source = plane(2);
        let [a, b, centre] =
            [(-1.0, -1.0), (0.0, -1.0), (0.0, 0.0)].map(|(x, y)| at(&source, x, y));
        for (picked, reason) in [
            (&[][..], DISTINCT),
            (&[[a, b]; 10][..], DISTINCT),
            (&[[a, b], [a, b]][..], TWICE),
            (&[[a, b], [b, a]][..], TWICE),
            // between two faces, across a face, and to no control at all
            (&[[b, centre]][..], FREE),
            (&[[a, b], [a, centre]][..], FREE),
            (&[[a, 99]][..], FREE),
        ] {
            assert_eq!(
                why(lift(&source, Selection::Boundary(picked))),
                reason,
                "{picked:?}"
            );
        }
    }

    #[test]
    fn faces_whose_inner_control_holds_another_face_are_refused() {
        let mut source = plane(2);
        let centre = at(&source, 0.0, 0.0);
        // a face standing on the middle of the square, met by the others at that one control
        let new = source.points.len();
        source
            .points
            .extend([[1.0, 1.0], [0.0, 2.0], [-1.0, 1.0]].map(|[x, z]| Point3::new(x, 0.0, z)));
        source.faces.push(vec![centre, new, new + 1, new + 2]);
        let all = lift(&source, Selection::Faces(&[0, 1, 2, 3]));
        assert_eq!(why(all), "extrusion selection branches at a control");
        // with that control on the rim it stays with the face that stands on it
        let out = lift(&source, Selection::Faces(&[0, 1])).unwrap();
        assert_eq!(out.cage.faces[4], source.faces[4]);
        assert_eq!(out.cage.points[centre], source.points[centre]);
    }

    #[test]
    fn a_displacement_is_real_and_stays_within_the_limits() {
        const REAL: &str = "extrusion needs a finite nonzero displacement";
        const WITHIN: &str = "extrusion coordinates must remain within 100000 mm";
        let source = plane(1);
        let moved = |delta, influence| {
            let faces = Selection::Faces(&[0]);
            extrude(&source.points, &source.faces, faces, delta, influence)
        };
        for delta in [Vec3::ZERO, Vec3::Z * 0.9e-9] {
            assert_eq!(why(moved(delta, false)), REAL);
            // only to replay the topology of an influence
            let replayed = moved(delta, true).unwrap();
            assert_eq!(replayed.cage.faces.len(), 5);
            assert_eq!(
                replayed.cage.faces,
                moved(Vec3::Z, false).unwrap().cage.faces
            );
        }
        assert!(moved(Vec3::Z * 1e-9, false).is_ok());
        for influence in [false, true] {
            assert_eq!(why(moved(Vec3::Z * f64::NAN, influence)), REAL);
            for sign in [1.0, -1.0] {
                // the square reaches 1 from the origin along X
                assert!(moved(Vec3::X * (sign * 99_999.0), influence).is_ok());
                assert_eq!(why(moved(Vec3::X * (sign * 99_999.5), influence)), WITHIN);
            }
        }
    }

    #[test]
    fn faces_that_are_not_there_or_named_twice_are_refused_and_so_is_a_cage_that_is_no_quads() {
        const DISTINCT: &str = "select distinct existing faces";
        const QUADS: &str = "stable extrusion requires an all-quad evaluator";
        let source = plane(2);
        for picked in [&[][..], &[0, 0], &[4], &[0, 1, 2, 3, 4]] {
            let got = lift(&source, Selection::Faces(picked));
            assert_eq!(why(got), DISTINCT, "{picked:?}");
        }
        for odd in [vec![0, 1, 2], vec![0, 1, 2, 3, 4], vec![0, 1, 2, 9]] {
            let mut cage = source.clone();
            cage.faces[3] = odd;
            assert_eq!(why(lift(&cage, Selection::Faces(&[0]))), QUADS, "{cage:?}");
        }
        for (points, faces) in [
            (vec![], source.faces.clone()),
            (source.points.clone(), vec![]),
        ] {
            let cage = CageGeometry { points, faces };
            let got = lift(&cage, Selection::Faces(&[0]));
            assert_eq!(why(got), "editable cage budget exceeded");
        }
    }

    #[test]
    fn a_cage_grows_up_to_the_most_controls_and_no_further() {
        let mut source = plane(1);
        let few = source.points.clone();
        for (spare, fits) in [(MAX_POINTS - 8, true), (MAX_POINTS - 7, false)] {
            source.points = few.clone();
            source.points.resize(4 + spare, Point3::ORIGIN);
            let out = lift(&source, Selection::Faces(&[0]));
            if fits {
                assert_eq!(out.unwrap().cage.points.len(), MAX_POINTS);
            } else {
                assert_eq!(out, Err(CageError::TooLarge { op: "cage" }));
            }
        }
    }
}
