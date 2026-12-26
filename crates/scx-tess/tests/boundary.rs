// Written for solidcorex. Apache-2.0.
//! Boundaries whose samples make a bad mesh out of sound faces: a sample on its own edge's end
//! vertex, a corner both its faces cut off, two edges that touch with no vertex for both (one
//! node of both), and faces far thinner than their bend between two samples.
//! Each body is a blend's result (`tests/data`), meshed at a chord of 0.5% of its size.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_record::{Limits, read_text};
use scx_surface::Surface;
use scx_tess::{Mesh, ShapeLimit, TessError, TessSpec, plan, tessellate, tessellate_faces};
use scx_testkit::mesh as oracle;

fn body(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

fn spec(b: &Brep) -> TessSpec {
    let bx = b.bounding_box().unwrap();
    let chord = 0.005 * (bx.max() - bx.min()).length();
    TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap()
}

fn mesh(b: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    tessellate(b, spec, &mut Budget::unlimited(), &Stop::new())
}

fn violations(m: &Mesh) -> Vec<oracle::Violation> {
    let plain = oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let on = oracle::Surfaces {
        face: m.face_of.iter().map(|f| f.index()).collect(),
        normals: m
            .normals
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    oracle::body_violations(&plain, &on, oracle::Limits::default())
}

#[test]
fn no_sample_is_its_edges_own_end_vertex() {
    let b = body(include_str!("data/break_beside_end_vertex.txt"));
    let m = mesh(&b, &spec(&b)).unwrap();
    assert_eq!(violations(&m), vec![]);
    let zone = b.resolution().zone().mm();
    for line in &m.edges {
        let at = |i: &u32| m.positions[*i as usize];
        let [first, inner @ .., last] = line.points.as_slice() else {
            panic!("{:?}: no polyline", line.edge);
        };
        for p in inner {
            let d = (at(p) - at(first))
                .length()
                .min((at(p) - at(last)).length());
            assert!(d > zone, "{:?}: a sample {d} from its end", line.edge);
        }
    }
}

/// Each face's triangles by their corners' positions, bit for bit.
fn by_face(m: &Mesh) -> BTreeMap<FaceId, Vec<[[u64; 3]; 3]>> {
    let mut out: BTreeMap<FaceId, Vec<_>> = BTreeMap::new();
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        let at = t.map(|i| {
            let p = m.positions[i as usize];
            [p.x, p.y, p.z].map(f64::to_bits)
        });
        out.entry(scx_tess::face_id(*f)).or_default().push(at);
    }
    out
}

/// Count the faces that need a shared chord split in the whole body.
fn mended_faces(b: &Brep, spec: &TessSpec) -> usize {
    let m = mesh(b, spec).unwrap();
    assert_eq!(violations(&m), vec![]);
    // The mesh keeps its order: the faces' triangles and bounds by face id.
    assert!(m.face_of.is_sorted());
    assert!(m.chord_bound.is_sorted_by_key(|c| c.0));
    assert_eq!(m.chord_bound.len(), b.faces().count());

    // Alone, a face has no other to share a chord with, so it is meshed once. The whole body
    // differs from that only in the curved faces the mend meshed again, by two more triangles
    // for each chord split.
    let whole = by_face(&m);
    let mut mended = 0;
    for f in b.faces() {
        let one =
            tessellate_faces(b, spec, &[f.id()], &mut Budget::unlimited(), &Stop::new()).unwrap();
        let one = &by_face(&one)[&f.id()];
        let all = &whole[&f.id()];
        if one != all {
            assert!(all.len() > one.len(), "{}", f.id());
            assert!(!matches!(f.surface(), Surface::Plane(_)), "{}", f.id());
            mended += 1;
        }
    }
    mended
}

#[test]
fn a_corner_both_faces_cut_off_needs_no_split_and_a_turned_boss_does() {
    let b = body(include_str!("data/corner_cut_by_both_faces.txt"));
    let spec = spec(&b);
    // The cylinder strips no longer cut off the same corner. Each face
    // alone now gives exactly its triangles in the whole mesh.
    assert_eq!(mended_faces(&b, &spec), 0);

    // Nor do they with the long sides divided, the strips then triangulated on their rows
    // (PF6049; in an isometric chart the two shared an interior chord).
    let divided = spec.with_edge_length(Length::from_mm(10.0)).unwrap();
    assert_eq!(mended_faces(&b, &divided), 0);

    // The turned boss's faces do share one at a tenth of the chord: the mend splits it.
    let b = body(include_str!("data/stepped_boss_turned_30.txt"));
    let chord = Length::from_mm(0.1 * self::spec(&b).chord().mm());
    let fine = TessSpec::new(chord, b.resolution()).unwrap();
    let mended = mended_faces(&b, &fine);
    assert!((1..b.faces().count()).contains(&mended), "{mended}");
}

/// A hole touches its boss from inside along the line (10 sqrt 3, 10), z 6 to 15: one edge of
/// four faces. At a tenth of the chord, with an edge length asked, the mesh is sound but for that
/// line, which the oracle that is not told of it reports in full: each segment of it and each of
/// their ends. Told of these segments and of no other, the oracle finds nothing.
#[test]
fn a_hole_touching_its_boss_is_pinched_along_that_line_alone() {
    let b = body(include_str!("data/stepped_boss_hole_turned_30.txt"));
    let four: Vec<_> = b.edges().filter(|e| e.fins().len() > 2).collect();
    let [touch] = four.as_slice() else {
        panic!("{} edges of more than two faces", four.len());
    };
    assert_eq!(touch.fins().len(), 4);
    let zone = b.resolution().zone().mm();
    let chord = Length::from_mm(0.1 * spec(&b).chord().mm());
    for edge in [3.0, 5.0, 7.0, 10.0] {
        let asked = TessSpec::new(chord, b.resolution())
            .unwrap()
            .with_edge_length(Length::from_mm(edge))
            .unwrap();
        let m = mesh(&b, &asked).unwrap();
        let line = m
            .edges
            .iter()
            .find(|l| scx_tess::edge_id(l.edge) == touch.id())
            .unwrap();
        let mut heights: Vec<f64> = Vec::new();
        for &i in &line.points {
            let p = m.positions[i as usize];
            let (x, y) = (p.x - 10.0 * 3.0_f64.sqrt(), p.y - 10.0);
            let off = (x * x + y * y).sqrt();
            assert!(off <= zone, "edge {edge}: {p:?}");
            heights.push(p.z);
        }
        heights.sort_by(f64::total_cmp);
        assert!((heights[0] - 6.0).abs() <= zone, "edge {edge}: {heights:?}");
        assert!(
            (heights[heights.len() - 1] - 15.0).abs() <= zone,
            "edge {edge}: {heights:?}"
        );
        let segments: Vec<[u32; 2]> = line.points.windows(2).map(|w| [w[0], w[1]]).collect();
        let all = violations(&m);
        assert_eq!(all.len(), 2 * segments.len() + 1, "edge {edge}: {all:?}");
        let plain = oracle::Mesh {
            vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: m.triangles.clone(),
        };
        let left = oracle::pinched_violations(&plain, &segments, oracle::Limits::default());
        assert_eq!(left, vec![], "edge {edge}");
    }
}

/// Two boss rounds' rails touch on the plane between them, at one's seam vertex and with no
/// vertex for the other: the other's sample there is that vertex (`boundary`'s touch at a
/// node), and the mesh is sound, plain and shaped, with no two points within the zone (it was
/// refused with two corners at one point).
#[test]
fn edges_touching_with_no_vertex_for_both_share_a_node() {
    let b = body(include_str!("data/rails_touch_at_a_seam.txt"));
    let zone = b.resolution().zone().mm();
    for s in [spec(&b), spec(&b).with_min_angle(0.2).unwrap()] {
        let m = mesh(&b, &s).unwrap();
        assert_eq!(violations(&m), vec![]);
        for (i, p) in m.positions.iter().enumerate() {
            for q in &m.positions[i + 1..] {
                assert!((*p - *q).length() > zone, "{p:?} {q:?}");
            }
        }
    }
}

/// A round's closed rail touches a straight edge with no vertex there. Shaped, the triangle
/// between the edge and the rail near the touch is narrower than the chord: the pin's narrow
/// rule (#17669) leaves it uncut and names the face Narrow, so the cuts never close in on the
/// touch to leave a triangle with three corners on the edge (the planar face's flat check
/// refuses one). The
/// mesh is checked by the oracle, the touched face's area against its exact area, and no
/// triangle of a plane face lies on one straight edge.
#[test]
fn a_sliver_where_a_rail_touches_a_straight_edge_is_left_narrow() {
    let b = body(include_str!("data/rail_touches_a_straight_edge.txt"));
    let shaped = spec(&b).with_min_angle(0.1).unwrap();
    let m = mesh(&b, &shaped).unwrap();
    assert_eq!(violations(&m), vec![]);
    let (planned, stats) = plan(&b, &shaped, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(planned, m);
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let [narrow] = stats.unshaped.as_slice() else {
        panic!("{:?}", stats.unshaped);
    };
    assert_eq!(narrow.limits, [ShapeLimit::Narrow]);
    let face = b.face(scx_tess::face_id(narrow.face)).unwrap();
    assert!(matches!(face.surface(), Surface::Plane(_)));
    // The face's triangles tile it: its area within the chord over its boundary.
    let at = |i: u32| m.positions[i as usize];
    let tris: Vec<[u32; 3]> = m
        .triangles
        .iter()
        .zip(&m.face_of)
        .filter(|(_, f)| **f == narrow.face)
        .map(|(t, _)| *t)
        .collect();
    let area: f64 = tris
        .iter()
        .map(|t| 0.5 * (at(t[1]) - at(t[0])).cross(at(t[2]) - at(t[0])).length())
        .sum();
    let acc = RelAccuracy::new(1e-10).unwrap();
    let exact = face_area(
        face,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // The face's boundary in the mesh: the sides on one of its triangles only.
    let mut sides: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for t in &tris {
        for k in 0..3 {
            let (x, y) = (t[k], t[(k + 1) % 3]);
            *sides.entry((x.min(y), x.max(y))).or_default() += 1;
        }
    }
    let rim: f64 = sides
        .iter()
        .filter(|(_, n)| **n == 1)
        .map(|((x, y), _)| (at(*y) - at(*x)).length())
        .sum();
    assert!(
        (area - exact).abs() <= shaped.chord().mm() * rim,
        "{area} {exact} {rim}"
    );
    // No triangle of a plane face has its three corners on one straight edge.
    for line in &m.edges {
        let straight = matches!(
            b.edge(scx_tess::edge_id(line.edge)).unwrap().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        if !straight {
            continue;
        }
        for (t, f) in m.triangles.iter().zip(&m.face_of) {
            let plane = matches!(
                b.face(scx_tess::face_id(*f)).unwrap().surface(),
                Surface::Plane(_)
            );
            assert!(
                !plane || !t.iter().all(|i| line.points.contains(i)),
                "{f:?}: {t:?} on {:?}",
                line.edge
            );
        }
    }

    // Coarser, a round has such a triangle and the next is rid of it.
    let chord = Length::from_mm(4.0 * spec(&b).chord().mm());
    let coarse = TessSpec::new(chord, b.resolution()).unwrap();
    let m = mesh(&b, &coarse.with_min_angle(0.2).unwrap()).unwrap();
    assert_eq!(violations(&m), vec![]);
}

/// Meshes `b` with no fold and every triangle within the chord.
fn unfolded(b: &Brep, spec: &TessSpec) {
    let m = mesh(b, spec).unwrap();
    assert_eq!(violations(&m), vec![]);
    for (face, bound) in &m.chord_bound {
        assert!(
            bound.mm() <= spec.chord().mm() * 1.01,
            "{face:?}: {bound:?}"
        );
    }
}

#[test]
fn an_inner_point_out_of_step_with_a_strips_sides_is_left_out() {
    let b = body(include_str!("data/strip_at_a_near_straight_corner.txt"));
    unfolded(&b, &spec(&b));
}

#[test]
fn a_strip_whose_two_sides_samples_do_not_match_gets_points_between() {
    let b = body(include_str!("data/strips_rounds_leave_between.txt"));
    unfolded(&b, &spec(&b));
    unfolded(&b, &spec(&b).with_min_angle(0.2).unwrap());
}

/// At 2% of its size the body's rounds fold back on the next faces' triangles in four places,
/// each mended by meshing the round's face once more with the normal it folds back on.
#[test]
fn a_round_that_folds_back_across_its_edges_is_meshed_again() {
    let b = body(include_str!("data/round_folds_across_its_edge.txt"));
    let chord = Length::from_mm(4.0 * spec(&b).chord().mm());
    let coarse = TessSpec::new(chord, b.resolution()).unwrap();
    let m = mesh(&b, &coarse).unwrap();
    assert_eq!(violations(&m), vec![]);
}
