// Written for solidcorex. Apache-2.0.
//! Boundaries whose edges bound a region and whose polylines do not, mended on the polylines:
//! curves that run closer than their chords sag, and a straight edge that runs back along
//! another. Edges that cross stay refused. Bodies from `tests/data` are blends' results; the
//! others are built here, with their areas and volumes in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, Fin, RegionId,
    ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::{Limits, read_text, write_text};
use scx_surface::{Cylinder, Plane, Surface};
use scx_tess::{Mesh, TessDefect, TessError, TessSpec, plan, tessellate, tessellate_faces};
use scx_testkit::bodies::made::{Span, extrude};
use scx_testkit::mesh as oracle;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn read(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

/// A chord of 0.5% of the size of `b`.
fn spec(b: &Brep) -> TessSpec {
    let bx = b.bounding_box().unwrap();
    TessSpec::new(mm(0.005 * (bx.max() - bx.min()).length()), b.resolution()).unwrap()
}

fn mesh(b: &Brep, spec: &TessSpec) -> Result<Mesh, TessError> {
    tessellate(b, spec, &mut Budget::unlimited(), &Stop::new())
}

fn plain(m: &Mesh) -> oracle::Mesh {
    oracle::Mesh {
        vertices: m.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: m.triangles.clone(),
    }
}

/// `m` is closed, with no fold and no degenerate triangle, and holds `area` and `volume`
/// within its chord.
fn sound(m: &Mesh, chord: f64, area: f64, volume: f64) {
    let on = oracle::Surfaces {
        face: m.face_of.iter().map(|f| f.index()).collect(),
        normals: m
            .normals
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    let o = plain(m);
    assert_eq!(
        oracle::body_violations(&o, &on, oracle::Limits::default()),
        vec![]
    );
    let gap = oracle::volume_gap(&o, volume, oracle::chord_bound(chord, area));
    assert!(gap.holds(), "{gap:?}");
    assert!((o.area() / area - 1.0).abs() < 0.02, "{} {area}", o.area());
}

/// `b`'s area and volume from its surfaces.
fn measure(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-9).unwrap();
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    (
        area(b, acc, &mut s, &mut budget, &stop).unwrap().value,
        volume(b, acc, &mut s, &mut budget, &stop).unwrap().value,
    )
}

/// Blends whose boundaries were refused for their polylines alone: a block's outline round of
/// the notch's own depth, whose rails run along each other on two faces; a full round whose
/// rails share a run; and a round past an inside round, 0.1 mm from it where their chords sag
/// 0.2 and 0.3 mm.
#[test]
fn sound_bodies_with_tangled_polylines_mesh_closed() {
    for text in [
        include_str!("data/rails_run_along_each_other.txt"),
        include_str!("data/full_round_rails_share_a_run.txt"),
        include_str!("data/rounds_nearer_than_their_chords.txt"),
    ] {
        let b = read(text);
        let (area, volume) = measure(&b);
        let flat = spec(&b);
        for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
            let m = mesh(&b, &s).unwrap();
            sound(&m, s.chord().mm(), area, volume);
            let (p, stats) = plan(&b, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(stats.unmeshed.is_empty(), "{stats:?}");
            assert_eq!(p, m);
        }
    }
}

/// Wrong bodies a blend built: a chamfer's edge crosses the plane's inner loop, a chamfer face
/// is a bow-tie, and a round's rail crosses the upright edge it should end on. Their edges
/// cross, and no chord makes a region of them: the mesh refuses the face, and a display plan
/// fills it leniently (the pin's `plan_or_fill`, PF1475), naming it with that refusal and
/// owing `LenientFill`.
#[test]
fn edges_that_cross_are_refused_and_filled_leniently_in_a_plan() {
    for text in [
        include_str!("data/wrong_loops_cross.txt"),
        include_str!("data/wrong_loop_crosses_itself.txt"),
        include_str!("data/wrong_rail_crosses_an_upright.txt"),
    ] {
        let b = read(text);
        for scale in [1.0, 0.1] {
            let chord = mm(scale * spec(&b).chord().mm());
            let flat = TessSpec::new(chord, b.resolution()).unwrap();
            for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
                let TessError::Defect(TessDefect::Crossing { face }) = mesh(&b, &s).unwrap_err()
                else {
                    panic!("another refusal");
                };
                let (m, stats) = plan(&b, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert!(stats.unmeshed.is_empty(), "{stats:?}");
                let filled: Vec<_> = stats.lenient.iter().map(|r| (r.face, r.reason)).collect();
                assert_eq!(
                    filled,
                    [(face, TessError::Defect(TessDefect::Crossing { face }))]
                );
                assert_eq!(stats.owed, Some(Owed::LenientFill));
                assert!(m.face_of.contains(&face));
            }
        }
    }
}

/// A face of [`solid`]: its ring of points, counter-clockwise from its front, and the cells in
/// front and behind, 0 for outside.
type Ring = (Vec<usize>, [usize; 2]);

/// Planar faces on `pts`, about as many solids as their rings name. The vertices are made in
/// the order `made`, and the faces from the last with `back`.
fn solid(pts: &[Point3], rings: &[Ring], made: impl Iterator<Item = usize>, back: bool) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let cells = rings.iter().flat_map(|r| r.1).max().unwrap();
    let mut shells = vec![d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap()];
    for _ in 0..cells {
        let r = d.add_region(true).unwrap();
        shells.push(d.add_shell(ShellRecord::new(r)).unwrap());
    }
    let mut at = vec![None; pts.len()];
    for k in made {
        at[k] = Some(d.add_vertex(VertexRecord::new(pts[k])).unwrap());
    }
    let at: Vec<VertexId> = at.into_iter().map(Option::unwrap).collect();
    let mut lines: BTreeMap<(VertexId, VertexId), EdgeId> = BTreeMap::new();
    // The edge from one vertex to another, made once, from the lower id to the higher.
    let mut line = |d: &mut Draft, a: VertexId, b: VertexId| {
        let (lo, hi) = (a.min(b), a.max(b));
        let e = *lines.entry((lo, hi)).or_insert_with(|| {
            let [p, q] = [lo, hi].map(|v| d.vertex(v).unwrap().point());
            let curve = Curve::Line(Line::new(p, q - p).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve { curve, interval },
                [lo, hi],
            ))
            .unwrap()
        });
        let sense = if a < b {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        (e, sense)
    };
    let mut order: Vec<&Ring> = rings.iter().collect();
    if back {
        order.reverse();
    }
    for (ring, sides) in order {
        let o = pts[ring[0]];
        let next = |i: usize| ring[(i + 1) % ring.len()];
        let normal = (0..ring.len())
            .map(|i| (pts[ring[i]] - o).cross(pts[next(i)] - o))
            .fold(Vec3::new(0.0, 0.0, 0.0), |a, b| a + b);
        let frame = Frame::new(o, normal, pts[ring[1]] - o).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let lp: Vec<_> = (0..ring.len())
            .map(|i| line(&mut d, at[ring[i]], at[next(i)]))
            .collect();
        let loops = d.exact_loops(&surface, &[lp], &doc).unwrap();
        let sides = sides.map(|c| shells[c]);
        d.add_face(FaceRecord::new(surface, sides, loops)).unwrap();
    }
    // Three faces on an edge are listed counter-clockwise about it.
    for (&(a, b), &e) in &lines {
        let [p, q] = [a, b].map(|v| d.vertex(v).unwrap().point());
        let mut fins = d.adjacency_mut(e).unwrap().fins.clone();
        if fins.len() < 3 {
            continue;
        }
        let away = |f: &Fin| {
            let Surface::Plane(plane) = d.face(f.face).unwrap().surface() else {
                panic!("a plane")
            };
            let out = plane.frame().z().cross(q - p);
            match f.sense {
                Sense::Forward => out,
                Sense::Reversed => -out,
            }
        };
        let x = away(&fins[0]);
        let turn = |f: &Fin| {
            let w = away(f);
            let a = x.cross(w).dot(q - p).signum() * x.cross(w).length();
            fmath::atan2(a, x.dot(w)).rem_euclid(core::f64::consts::TAU)
        };
        fins.sort_by(|f, g| turn(f).total_cmp(&turn(g)));
        d.adjacency_mut(e).unwrap().fins = fins;
    }
    d.finish(&doc).unwrap().0
}

/// A block 5 by 8 by 4 with a wedge along `x` from 5 to 10, whose edge is in the block's top: the
/// top's outline goes on along `y = 0` to `x = 10` and comes back to `(5, -off)`. With two
/// `cells`, one more stands on the first upside down, the top between them.
fn spiked(off: f64, cells: usize, made: &[usize], back: bool) -> Brep {
    let mut pts = [(0.0, 0.0), (10.0, 0.0), (5.0, -off), (5.0, 8.0), (0.0, 8.0)]
        .map(|(x, y)| Point3::new(x, y, 0.0))
        .to_vec();
    let above = if cells == 1 { 0 } else { 2 };
    let mut rings = vec![(vec![0, 1, 2, 3, 4], [above, 1])];
    for cell in 1..=cells {
        let (z, first) = (if cell == 1 { -4.0 } else { 4.0 }, pts.len());
        let foot = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (5.0, 4.0 - off),
            (5.0, 8.0),
            (0.0, 8.0),
        ];
        pts.extend(foot.map(|(x, y)| Point3::new(x, y, z)));
        let f = |k: usize| first + k;
        for mut ring in [
            vec![f(5), f(4), f(3), f(2), f(1), f(0)],
            vec![f(0), f(1), 1, 0],
            vec![f(1), f(2), 1],
            vec![f(2), f(3), 2, 1],
            vec![f(3), f(4), 3, 2],
            vec![f(4), f(5), 4, 3],
            vec![f(5), f(0), 0, 4],
        ] {
            if cell == 2 {
                ring.reverse();
            }
            rings.push((ring, [0, cell]));
        }
    }
    let made: Vec<usize> = if made.is_empty() {
        (0..pts.len()).collect()
    } else {
        let rest = (made.len()..pts.len()).rev();
        made.iter().copied().chain(rest).collect()
    };
    solid(&pts, &rings, made.into_iter(), back)
}

fn zone() -> f64 {
    Resolution::DEFAULT.zone().mm()
}

/// The polylines of `m` as points, whichever way each runs.
fn polylines(m: &Mesh) -> Vec<Vec<[u64; 3]>> {
    let mut out: Vec<Vec<[u64; 3]>> = m
        .edges
        .iter()
        .map(|l| {
            let at = |i: &u32| {
                let p = m.positions[*i as usize];
                [p.x, p.y, p.z].map(f64::to_bits)
            };
            let mut ps: Vec<_> = l.points.iter().map(at).collect();
            if ps.last() < ps.first() {
                ps.reverse();
            }
            ps
        })
        .collect();
    out.sort();
    out
}

/// The spike's end vertex on the long edge, or past it by less than the resolution, or past it
/// by more but within the chord, where the two edges' chords cross (the pin's `snap_touches`):
/// the vertex goes into that edge for every face on it (its wall, its cap, and with two cells
/// the wall and the cap of the other), and its distance into the edge's chord. Past the chord
/// the edges cross, and are refused.
#[test]
fn a_vertex_within_the_resolution_of_an_edge_it_runs_back_along_is_put_in() {
    let walls = 60.0 + 40.0 + 8.0 + 20.0 * 2.0_f64.sqrt() + 24.0 + 20.0 + 32.0;
    for cells in [1, 2] {
        for part in [0.0, 0.5, 0.95, 1.05, 10.0] {
            let off = part * zone();
            let b = spiked(off, cells, &[], false);
            let flat = spec(&b);
            for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
                let m = mesh(&b, &s).unwrap_or_else(|e| panic!("{cells} {part} {s:?}: {e}"));
                let area = 40.0 + walls * cells as f64;
                if cells == 1 {
                    sound(&m, 1e-5, area, 200.0);
                }
                assert!((plain(&m).area() - area).abs() < 1e-3);
                let mut held = 0;
                for l in &m.edges {
                    let [first, inner @ .., last] = l.points.as_slice() else {
                        panic!("{:?}: no polyline", l.edge);
                    };
                    let [p, q] = [first, last].map(|i| m.positions[*i as usize]);
                    if !(p.z == 0.0 && q.z == 0.0 && (p - q).length() > 9.0) {
                        assert_eq!(l.chord.mm(), 0.0);
                        continue;
                    }
                    // The long edge has the vertex, `off` away and no more than rounding over.
                    let on = inner.iter().filter(|i| (**i as usize) < b.vertices().len());
                    assert_eq!(on.count(), 1, "{cells} {part}");
                    let chord = l.chord.mm();
                    assert!((off..off + 1e-14).contains(&chord), "{chord}");
                    held += 1;
                }
                assert_eq!(held, 1);
            }
        }
        for over in [1.5, 4.0] {
            let b = spiked(0.0, cells, &[], false);
            let chord = spec(&b).chord().mm();
            let b = spiked(over * chord, cells, &[], false);
            let e = mesh(&b, &spec(&b)).unwrap_err();
            assert!(
                matches!(e, TessError::Defect(TessDefect::Crossing { .. })),
                "{over}: {e}"
            );
        }
    }
}

/// One spiked body with its vertices and its faces made in other orders, and its faces listed
/// in another order: the edges' polylines are the same points.
#[test]
fn the_points_put_in_do_not_depend_on_order() {
    let off = 0.5 * zone();
    let first = spiked(off, 2, &[], false);
    let flat = spec(&first);
    for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
        let want = polylines(&mesh(&first, &s).unwrap());
        for (vertices, back) in [
            ([4, 3, 2, 1, 0], false),
            ([2, 0, 4, 1, 3], true),
            ([0, 1, 2, 3, 4], true),
        ] {
            let b = spiked(off, 2, &vertices, back);
            assert_eq!(polylines(&mesh(&b, &s).unwrap()), want);
            let mut ids: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
            let listed = |ids: &[FaceId]| {
                tessellate_faces(&b, &s, ids, &mut Budget::unlimited(), &Stop::new()).unwrap()
            };
            let there = listed(&ids);
            ids.reverse();
            assert_eq!(listed(&ids), there);
        }
    }
}

/// An edge's end vertex on another edge that neither edge goes on along from there: a touch,
/// refused as it was.
#[test]
fn a_vertex_on_an_edge_it_does_not_run_along_is_refused() {
    let outline = [(0.0, 0.0), (10.0, 0.0), (10.0, 8.0), (5.0, 0.0), (0.0, 8.0)];
    let top = outline.map(|(x, y)| Point3::new(x, y, 0.0));
    let foot = outline.map(|(x, y)| Point3::new(x, y, -4.0));
    let mut pts = [top, foot].concat();
    // The notch's walls lean: only the vertex is on the edge.
    for k in [7, 8, 9] {
        pts[k].y += 2.0;
    }
    let mut rings = vec![(vec![0, 1, 2, 3, 4], [0, 1]), (vec![9, 8, 7, 6, 5], [0, 1])];
    for k in 0..5 {
        let n = (k + 1) % 5;
        rings.push((vec![5 + k, 5 + n, n, k], [0, 1]));
    }
    let b = solid(&pts, &rings, 0..10, false);
    let e = mesh(&b, &spec(&b)).unwrap_err();
    assert!(
        matches!(
            e,
            TessError::Defect(
                TessDefect::Crack { .. }
                    | TessDefect::Crossing { .. }
                    | TessDefect::Duplicate { .. }
            )
        ),
        "{e}"
    );
}

/// A disc of radius 10 in two arcs with a round hole of radius 6, `gap` from it at `(10, 0)`,
/// where the disc's chord passes over the hole.
fn crescent(gap: f64) -> Brep {
    let doc = Document::default();
    let (c, s) = (0.995_004_165_278_025_8, 0.099_833_416_646_828_15);
    let (p, q) = (
        Point2::new(10.0 * c, -10.0 * s),
        Point2::new(10.0 * c, 10.0 * s),
    );
    let o = Point2::new(0.0, 0.0);
    let ring = vec![
        Segment::arc(o, p, q, Sense::Forward),
        Segment::arc(o, q, p, Sense::Forward),
    ];
    let hole = vec![Segment::circle(
        Point2::new(4.0 - gap, 0.0),
        6.0,
        Sense::Forward,
    )];
    let r = Region::new(ring, vec![hole], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    extrude(&r, &frame.unwrap(), Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// Circles down to five times the resolution apart are cut until their chords part.
#[test]
fn near_misses_are_cut_until_the_chords_part() {
    let pi = core::f64::consts::PI;
    for gap in [0.02, 1e-3, 5.0 * zone()] {
        let b = crescent(gap);
        let s = TessSpec::new(mm(0.5), b.resolution()).unwrap();
        let (area, volume) = (128.0 * pi + 128.0 * pi, 256.0 * pi);
        let m = mesh(&b, &s).unwrap();
        let gap_of = oracle::volume_gap(&plain(&m), volume, oracle::chord_bound(0.5, area));
        assert!(gap_of.holds(), "{gap_of:?}");
        let on = oracle::violations(&plain(&m), oracle::Limits::default());
        assert_eq!(on, vec![], "{gap}");
    }
}

/// A quarter disc of radius 10 with a notch cut from below, whose corner stands `gap` inside the
/// arc near the arc's start, where the arc's chord passes over it; its outline begun at side
/// `first`.
fn notched(gap: f64, first: usize) -> Brep {
    let doc = Document::default();
    let at = Point2::new;
    let t = 0.025;
    let r = (10.0 - gap) / (1.0 + t * t);
    let corner = at(r * (1.0 - t * t), r * 2.0 * t);
    let ends = [
        at(10.0, 0.0),
        at(0.0, 10.0),
        at(0.0, 0.0),
        at(4.0, 0.0),
        at(4.0, corner.y),
        corner,
        at(corner.x, 0.0),
    ];
    let mut ring = vec![Segment::arc(ends[2], ends[0], ends[1], Sense::Forward)];
    ring.extend((1..7).map(|k| Segment::line(ends[k], ends[(k + 1) % 7])));
    ring.rotate_left(first);
    let r = Region::new(ring, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    extrude(&r, &frame.unwrap(), Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// Edges farther apart than the resolution are cut until their chords part, wherever the
/// outline begins, so whichever was made first. Nearer, they meet: the corner goes into the
/// arc's chord where the two cross (the pin's `snap_touches`), and the cap is pinched there.
/// The round wall's first mesh then runs along the notch's upright edge at the corner, where
/// the body touches itself: a side of four triangles, two of the notch's walls and two of the
/// round wall, each pair one each way round (the pin's mesh). That is no crack; the round
/// wall's triangles there fold back on the walls', and the wall is meshed again against them,
/// off the edge. The mesh is then closed, a 2-manifold with no fold, and holds the volume, as
/// [`tessellate`] and [`plan`] give it, with nothing left touching.
#[test]
fn the_resolution_parts_edges_mended_from_edges_meshed_where_they_meet() {
    let gap = 4.0 * zone();
    for first in 0..7 {
        let made = write_text(&notched(gap, first)).unwrap();
        for out in [1.1, 2.0, 0.99, 0.5] {
            // The same body in a document whose resolution the gap is `out` times.
            let doc = Document::with_resolution(Resolution::new(mm(gap / out)).unwrap());
            let b = read_text(&made, &doc, Limits::default()).unwrap();
            let s = TessSpec::new(mm(0.5), b.resolution()).unwrap();
            let (m, stats) = plan(&b, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(
                (stats.unmeshed, stats.pinched),
                (vec![], vec![]),
                "{first} {out}"
            );
            let (area, volume) = measure(&b);
            let gap_of = oracle::volume_gap(&plain(&m), volume, oracle::chord_bound(0.5, area));
            assert!(gap_of.holds(), "{gap_of:?}");
            let on = oracle::violations(&plain(&m), oracle::Limits::default());
            assert_eq!(on, vec![], "{first} {out}");
            assert_eq!(mesh(&b, &s).unwrap(), m, "{first} {out}");
        }
    }
}

/// The node a pinch puts into the arc's chord is the notch's corner, which stands `gap` inside
/// the circle of radius 10 (its radius is `10 - gap` by construction). Where the arc and the
/// corner are nearer than the resolution the arc's polyline holds that corner, off the circle
/// by `gap`; where they are farther the polyline is cut on the circle instead and holds no such
/// node. Either way the polyline's `chord` bounds its own deviation from the circle, read
/// exactly: a segment between two nodes comes no nearer the centre than the centre's distance
/// from the segment, so it is off the circle by at most `10 -` that (the pin's `touch` adds the
/// node's distance to the chord).
#[test]
fn the_node_a_touch_snaps_in_is_recorded_in_the_arcs_chord() {
    let gap = 4.0 * zone();
    for first in 0..7 {
        let made = write_text(&notched(gap, first)).unwrap();
        for (out, snapped) in [(1.1, false), (2.0, false), (0.99, true), (0.5, true)] {
            let doc = Document::with_resolution(Resolution::new(mm(gap / out)).unwrap());
            let b = read_text(&made, &doc, Limits::default()).unwrap();
            let s = TessSpec::new(mm(0.5), b.resolution()).unwrap();
            let m = mesh(&b, &s).unwrap();
            assert_eq!(
                oracle::violations(&plain(&m), oracle::Limits::default()),
                vec![],
                "{first} {out}"
            );
            let radius = |i: u32| {
                let p = m.positions[i as usize];
                fmath::hypot(p.x, p.y)
            };
            let mut arcs = 0;
            for l in &m.edges {
                // The quarter circle's edges: more than a segment, both ends on the circle.
                let [a, .., z] = l.points.as_slice() else {
                    continue;
                };
                if l.points.len() < 3
                    || (radius(*a) - 10.0).abs() > 1e-9
                    || (radius(*z) - 10.0).abs() > 1e-9
                {
                    continue;
                }
                arcs += 1;
                let has = l
                    .points
                    .iter()
                    .any(|i| (radius(*i) - (10.0 - gap)).abs() < 1e-9);
                assert_eq!(
                    has, snapped,
                    "{first} {out}: the corner on the arc's polyline"
                );
                // The true deviation of the polyline from the circle.
                let mut deviation: f64 = 0.0;
                for w in l.points.windows(2) {
                    let [p, q] = [w[0], w[1]].map(|i| m.positions[i as usize]);
                    let (p, q) = (Point2::new(p.x, p.y), Point2::new(q.x, q.y));
                    let d = q - p;
                    let f = (-(p.x * d.x + p.y * d.y) / (d.x * d.x + d.y * d.y)).clamp(0.0, 1.0);
                    let near = fmath::hypot(p.x + f * d.x, p.y + f * d.y);
                    deviation = deviation.max(10.0 - near);
                }
                assert!(
                    l.chord.mm() >= deviation - 1e-9 && l.chord.mm() <= 0.5,
                    "{first} {out}: chord {} deviation {deviation}",
                    l.chord.mm()
                );
                if snapped {
                    assert!(deviation >= gap * 0.99, "{first} {out}: {deviation}");
                }
            }
            // The cap's and the base's arcs.
            assert_eq!(arcs, 2, "{first} {out}");
        }
    }
}

/// A plate 4 x 4 x 1 with two triangular holes through it that touch at a vertex (the pin's
/// `closed_boundary` weld: its mesher's `loops_touching_at_a_shared_vertex_bound_the_face`).
/// No body has such a face to mesh: the planar region refuses the loops by name
/// (`holes_touching_at_a_vertex_are_refused...`), and a body built face by face with the same
/// holes is refused at its finish, `vertex_on_two_loops`, on the cap that has the shared vertex
/// on two of its loops. The weld is reached only in the curved mesher's own unit tests
/// (`loops_touching_at_a_shared_vertex_bound_the_face`, `a_slit_in_a_face_has_the_face_on_both_sides`
/// in `curved.rs`), so the row's "through a face to a closed mesh" has no body to run on.
fn plate_with_touching_holes() -> Result<Brep, Box<scx_brep::Unfinished>> {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let cell = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(cell)).unwrap();
    // The outline's corners, then hole A's (1,1) (1,3) and hole B's (3,3) (3,1), and the shared
    // (2,2): each at the top (z = 1) and the foot (z = 0).
    let xy: [[f64; 2]; 9] = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 4.0],
        [0.0, 4.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [3.0, 3.0],
        [3.0, 1.0],
        [2.0, 2.0],
    ];
    let top: Vec<VertexId> = xy
        .iter()
        .map(|p| {
            d.add_vertex(VertexRecord::new(Point3::new(p[0], p[1], 1.0)))
                .unwrap()
        })
        .collect();
    let foot: Vec<VertexId> = xy
        .iter()
        .map(|p| {
            d.add_vertex(VertexRecord::new(Point3::new(p[0], p[1], 0.0)))
                .unwrap()
        })
        .collect();
    let mut lines: BTreeMap<(VertexId, VertexId), EdgeId> = BTreeMap::new();
    let mut line = |d: &mut Draft, a: VertexId, b: VertexId| {
        let (lo, hi) = (a.min(b), a.max(b));
        let e = *lines.entry((lo, hi)).or_insert_with(|| {
            let [p, q] = [lo, hi].map(|v| d.vertex(v).unwrap().point());
            let curve = Curve::Line(Line::new(p, q - p).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            d.add_edge(EdgeGeom::new(
                EdgeShape::Curve { curve, interval },
                [lo, hi],
            ))
            .unwrap()
        });
        (
            e,
            if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            },
        )
    };
    // Counter-clockwise from above, the outline; clockwise, the holes.
    let outline = [0, 1, 2, 3];
    let holes = [[4, 5, 8], [8, 6, 7]];
    let rings: Vec<Vec<usize>> = core::iter::once(outline.to_vec())
        .chain(holes.iter().map(|h| h.to_vec()))
        .collect();
    let x = Vec3::new(1.0, 0.0, 0.0);
    for (up, vs) in [(true, &top), (false, &foot)] {
        let normal = Vec3::new(0.0, 0.0, if up { 1.0 } else { -1.0 });
        let surface = Surface::Plane(Plane::new(
            Frame::new(vs_point(&d, vs[0]), normal, x).unwrap(),
        ));
        let loops: Vec<Vec<(EdgeId, Sense)>> = rings
            .iter()
            .map(|r| {
                let mut r = r.clone();
                if !up {
                    r.reverse();
                }
                (0..r.len())
                    .map(|k| line(&mut d, vs[r[k]], vs[r[(k + 1) % r.len()]]))
                    .collect()
            })
            .collect();
        let loops = d.exact_loops(&surface, &loops, &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [outside, inside], loops))
            .unwrap();
    }
    // The walls, each facing out of the plate, from every side of every ring.
    for ring in &rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            let q = [top[b], top[a], foot[a], foot[b]];
            let lp: Vec<(EdgeId, Sense)> =
                (0..4).map(|i| line(&mut d, q[i], q[(i + 1) % 4])).collect();
            let o = vs_point(&d, top[a]);
            let u = vs_point(&d, top[b]) - o;
            let normal = u.cross(Vec3::new(0.0, 0.0, 1.0));
            let surface = Surface::Plane(Plane::new(Frame::new(o, normal, u).unwrap()));
            let loops = d.exact_loops(&surface, &[lp], &doc).unwrap();
            d.add_face(FaceRecord::new(surface, [outside, inside], loops))
                .unwrap();
        }
    }
    d.finish(&doc).map(|(b, _)| b)
}

fn vs_point(d: &Draft, v: VertexId) -> Point3 {
    d.vertex(v).unwrap().point()
}

#[test]
fn holes_that_touch_at_a_vertex_are_no_body() {
    let Err(refused) = plate_with_touching_holes() else {
        panic!("a plate whose holes touch at a vertex finished");
    };
    assert!(
        matches!(
            refused.cause,
            scx_brep::FinishCause::Structure(scx_brep::StructureCause::VertexOnTwoLoops { .. })
        ),
        "{:?}",
        refused.cause
    );
}

/// Row `PF560`: the pin's `untangle` also mends the chords of a curved face's edges that cross
/// where the edges run closer than the chords sag; scx mends planar faces only. No body is
/// known whose curved face needs it: a cylinder of radius 10 between two planes tilted 0.3 and
/// 0.3035 (rise per run), 0.04 apart at its axis, so the band between its two ellipse edges
/// narrows to 0.0055 at x = 10, closer than the chords of every spec below, built by scx's
/// boolean and kept as a record. Its band is a face of a cylinder, its boundary in the
/// face's pcurves, and the mesh is whole at each chord: closed, outward, unfolded, with the
/// volume `pi 10^2 0.04` (the plane gap is odd in x, so its mean over the disc is 0.04).
/// One whose chords do cross on a curved face is the test after it (TG153).
#[test]
fn edges_of_a_curved_face_closer_than_their_chords_sag_mesh_whole() {
    let b = read(include_str!("data/thin_slab_on_a_cylinder.txt"));
    let (area, volume) = measure(&b);
    assert!(
        (volume - core::f64::consts::PI * 100.0 * 0.04).abs() < 1e-6,
        "the record's volume {volume}"
    );
    for chord in [0.02, 0.05, 0.1] {
        let s = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let m = mesh(&b, &s).unwrap_or_else(|e| panic!("chord {chord}: {e:?}"));
        sound(&m, chord, area, volume);
    }
}

/// A round whose rail on a plate's top touches two holes' rims, at one hole's seam vertex and
/// on the other's rim at its own seam (`scx-blend`'s `touching_loops`, r 12): each touch is one
/// node of both loops, and the mesh is whole at each chord.
#[test]
fn loops_touching_at_a_node_of_one_share_it_and_mesh_whole() {
    let b = read(include_str!("data/rail_touches_two_holes.txt"));
    let (area, volume) = measure(&b);
    for chord in [0.02, 0.05, 0.1, spec(&b).chord().mm()] {
        let s = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let m = mesh(&b, &s).unwrap_or_else(|e| panic!("chord {chord}: {e:?}"));
        sound(&m, chord, area, volume);
        for touch in [Point3::new(16.0, 25.0, 8.0), Point3::new(64.0, 25.0, 8.0)] {
            let near = m
                .positions
                .iter()
                .filter(|p| (**p - touch).length() <= zone())
                .count();
            assert_eq!(near, 1, "chord {chord}: points at {touch:?}");
        }
    }
}

/// Row `TG153` (bodyq 12): the pin's `untangle` on a curved face. A cylinder of radius 10
/// between two planes `z = 0.3 x` and `z = 0.5 x + 2.003` is 0.003 thick at `x = -10` (the
/// middle of its wall, away from the seam), closer than the chords of the two ellipse edges
/// sag. The edges are sampled apart, so at these chords the band's boundary crosses itself in
/// its (u, v) and the face is refused; the mend cuts both chords on their curves at the
/// crossing (the curves are proved apart) and the mesh is whole: closed, outward, unfolded,
/// within the chord, with the volume `pi 10^2 2.003` (the planes' difference is odd in x, so
/// its mean over the disc is the constant). Counted by instrumenting `boundary::found` (not
/// kept): at 0.03, 0.05, 0.07, 0.1 and 0.15 the band's mend cuts, 4 or 8 at a time; at the
/// other chords the chords do not cross and nothing is mended. A plan holds the same mesh.
#[test]
fn a_near_miss_on_a_curved_face_is_cut_where_the_chords_cross_and_the_mesh_is_whole() {
    let b = read(include_str!("data/slab_pinched_on_a_cylinder.txt"));
    let (area, volume) = measure(&b);
    close_to(volume, core::f64::consts::PI * 100.0 * 2.003, 1e-9);
    for chord in [0.03, 0.05, 0.07, 0.1, 0.15] {
        let s = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let m = mesh(&b, &s).unwrap_or_else(|e| panic!("chord {chord}: {e:?}"));
        sound(&m, chord, area, volume);
        let (p, stats) = plan(&b, &s, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty(), "chord {chord}: {stats:?}");
        assert_eq!(p, m, "chord {chord}");
    }
}

fn close_to(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs(), "{a} vs {b}");
}

/// Two round bars of radius 1 and height 1 standing side by side, overlapping by 8e-6 (under
/// the resolution) about the line `x = y = 0`, in one body: each wall's seam is that line
/// (4e-6 off it), so its edge has four uses (each wall's twice), and the two walls stand back
/// to back across it (PF3144, the class of SolidCraft's almost-overlapping bosses, whose union
/// keeps the overlap as one such line). Bars exactly tangent are refused (`RadialOrder`).
fn bars_tangent_along_a_line() -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let cell = d.add_region(true).unwrap();
    let solid = d.add_shell(ShellRecord::new(cell)).unwrap();
    let foot = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let head = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 1.0)))
        .unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let seam = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), up).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
            [foot, head],
        ))
        .unwrap();
    for side in [-1.0, 1.0] {
        let centre = side * (1.0 - 4e-6);
        // The frame's x points from the axis to the line: each wall's seam is there.
        let x = Vec3::new(0.0, -side, 0.0);
        let axis = Frame::new(Point3::new(0.0, centre, 0.0), up, x).unwrap();
        let mut rim = |z: f64, v: VertexId| {
            let frame = Frame::new(Point3::new(0.0, centre, z), up, x).unwrap();
            let circle = Circle::new(frame, mm(1.0), Sense::Forward).unwrap();
            let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
            let shape = EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: turn,
            };
            (d.add_edge(EdgeGeom::new(shape, [v, v])).unwrap(), frame)
        };
        let (low, at_foot) = rim(0.0, foot);
        let (high, at_head) = rim(1.0, head);
        let wall = Surface::Cylinder(Cylinder::new(axis, mm(1.0), Sense::Forward).unwrap());
        let caps = [
            (
                Frame::new(at_foot.origin(), -up, x).unwrap(),
                (low, Sense::Reversed),
            ),
            (at_head, (high, Sense::Forward)),
        ];
        let loops = [vec![
            (low, Sense::Forward),
            (seam, Sense::Forward),
            (high, Sense::Reversed),
            (seam, Sense::Reversed),
        ]];
        let faces = core::iter::once((wall, loops.to_vec()))
            .chain(caps.map(|(frame, use_)| (Surface::Plane(Plane::new(frame)), vec![vec![use_]])));
        for (surface, loops) in faces {
            let loops = d.exact_loops(&surface, &loops, &doc).unwrap();
            d.add_face(FaceRecord::new(surface, [outside, solid], loops))
                .unwrap();
        }
    }
    d.order_fins(seam, doc.resolution().zone().mm()).unwrap();
    d.finish(&doc).unwrap().0
}

/// Row `PF3144`: two faces that stand back to back across an edge with four uses (two bars
/// tangent along a line) mesh. A triangle folds back only on the one beside it about the edge,
/// which runs the side the other way; the other wall's triangle that runs it the same way is
/// across the line from it, its normal opposite by the bars' shape. Taken for a fold, every
/// round halved the line's segments until the cut rounds ran out (31559 points, about 40 s on
/// SolidCraft's bosses, then `Folded`). Every chord here meshes, closed but for the line's
/// four uses, within the chord of the volume `2 pi`, and the triangles beside each other about
/// the line stand back to back as the walls do (a knife edge), not turned over. A plan holds the same triangles.
#[test]
fn walls_back_to_back_across_a_line_with_four_uses_mesh() {
    let b = bars_tangent_along_a_line();
    let volume = 2.0 * core::f64::consts::PI;
    let area = 2.0 * 4.0 * core::f64::consts::PI;
    for chord in [0.4, 0.1, 0.01, 0.001] {
        let s = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let m = mesh(&b, &s).unwrap_or_else(|e| panic!("chord {chord}: {e:?}"));
        let (p, _) = scx_tess::display_plan(
            &b,
            &s,
            scx_num::cert::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("chord {chord}: {e:?}"));
        assert_eq!(p.mesh().triangles, m.triangles, "chord {chord}");
        let o = plain(&m);
        let on = oracle::Surfaces {
            face: m.face_of.iter().map(|f| f.index()).collect(),
            normals: m
                .normals
                .iter()
                .map(|n| n.map(|n| [n.x, n.y, n.z]))
                .collect(),
        };
        // Each segment of the line has four triangles, and its two ends are where the walls'
        // fans meet; nothing else.
        let line: Vec<u32> = (0..m.positions.len() as u32)
            .filter(|&i| {
                let q = m.positions[i as usize];
                q.x == 0.0 && q.y == 0.0
            })
            .collect();
        for v in oracle::body_violations(&o, &on, oracle::Limits::default()) {
            match v {
                oracle::Violation::NonManifoldEdge { edge, uses: 4 } => {
                    assert!(
                        edge.iter().all(|i| line.contains(i)),
                        "chord {chord}: {v:?}"
                    );
                }
                oracle::Violation::NonManifoldVertex { vertex } => {
                    assert!(line.contains(&vertex), "chord {chord}: {v:?}");
                }
                _ => panic!("chord {chord}: {v:?}"),
            }
        }
        // Beside each other about the line: two triangles of the two walls running a side of
        // it opposite ways. They stand back to back as the walls do (a knife edge), each
        // corner of one in front of the other's plane: never turned over each other.
        let front = |k: usize, of: usize| {
            let [a, b, c] = m.triangles[of].map(|i| m.positions[i as usize]);
            let n = (b - a).cross(c - a);
            m.triangles[k]
                .iter()
                .all(|&i| n.dot(m.positions[i as usize] - a) >= 0.0)
        };
        let mut pairs = 0;
        for (i, (&t, f)) in m.triangles.iter().zip(&m.face_of).enumerate() {
            for (p, q) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                if !(line.contains(&p) && line.contains(&q)) {
                    continue;
                }
                for (k, _) in m
                    .triangles
                    .iter()
                    .zip(&m.face_of)
                    .enumerate()
                    .filter(|(_, (u, g))| *g != f && runs(**u, q, p))
                {
                    assert!(front(k, i) && front(i, k), "chord {chord}: {i} {k}");
                    pairs += 1;
                }
            }
        }
        assert!(pairs >= 2, "chord {chord}: {pairs}");
        let gap = oracle::volume_gap(&o, volume, oracle::chord_bound(chord, area));
        assert!(gap.holds(), "chord {chord}: {gap:?}");
    }
}

/// Whether triangle `t` runs from `p` to `q`.
fn runs(t: [u32; 3], p: u32, q: u32) -> bool {
    [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])].contains(&(p, q))
}

/// A sphere of radius 5 centred at (-8, 5.45, 8) cut from a box.
/// Its two circular openings on z = 10 and y = 5.45 + sqrt(21) +
/// 0.0001 are disjoint. In the tilted chart the first interior
/// fold repair leaves a repeated centroid between the two rims.
#[test]
fn a_thin_bridge_between_round_openings_needs_shorter_shared_chords() {
    let b = read(include_str!("data/neighbouring_round_openings.txt"));
    check_chords(&b, &[0.05, 0.025, 0.01, 0.05]);
}

/// Radius 10 at z = 0, unit slope, clipped below a plane inclined
/// 0.05 radians about a horizontal direction, with a clearance of
/// 0.003 at the closest point of the lower rim. The ellipse stays
/// separate from the circle. Refining only the interior used to
/// repeat a centroid against a chord of the ellipse.
#[test]
fn a_shallow_conical_band_needs_both_sides_of_the_chord_cut() {
    let b = read(include_str!("data/shallow_conical_band.txt"));
    check_chords(&b, &[0.05, 0.025, 0.01, 0.005, 0.05]);
}

// A cylinder of radius 10 displaced 0.20001 laterally relative to
// two conical end cuts. One end contains a sub-resolution strip.
// That strip must not prevent a cut on the other end of the bar.
#[test]
fn a_distant_cusp_does_not_block_a_shared_chord_cut() {
    let b = read(include_str!("data/eccentric_bevels.txt"));
    check_chords(&b, &[0.02, 0.02762214635103564, 0.04, 0.08, 0.1, 0.02]);
}

/// A plate's top edge, a straight line and an arc of radius 21, chamfered 0.01 and 0.1 along the
/// arc. The cone's band ends in a cusp on the plate's side, whose unresolved segments used to keep
/// the band's own rims from being cut: `display_mesh` left a face out at these chords.
#[test]
fn a_narrow_chamfer_of_an_arc_is_whole_beside_its_own_cusp() {
    for text in [
        include_str!("data/chamfer_0_01_on_an_arc_top_edge.txt"),
        include_str!("data/chamfer_0_01_on_an_arc_top_edge_joined.txt"),
        include_str!("data/chamfer_0_1_on_an_arc_top_edge.txt"),
    ] {
        check_chords(&read(text), &[0.66, 0.13, 0.033, 0.66]);
    }
}

fn check_chords(b: &Brep, chords: &[f64]) {
    let (area, volume) = measure(b);
    let mut cache = scx_tess::DisplayCache::default();
    for &chord in chords {
        let spec = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let (display, stats) = scx_tess::display_mesh_cached(
            b,
            &spec,
            &mut cache,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let cold =
            scx_tess::display_mesh(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(cold.0, display);
        assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
        assert!(stats.lenient.is_empty());
        for f in b.faces() {
            assert!(
                display
                    .face_of()
                    .iter()
                    .any(|i| i.index() == f.id().index())
            );
        }
        // Check the cached triangles themselves. Face coverage alone
        // would miss a crack along a shared chord.
        sound(&shown_mesh(&display), chord, area, volume);
        sound(&mesh(b, &spec).unwrap(), chord, area, volume);
    }
}

/// `b` with its one curved face as its exact NURBS form in the same `uv`.
fn curved_as_nurbs(b: &Brep) -> Brep {
    let mut d = b.edit();
    let mut swapped = 0;
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Plane(_)) {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
            swapped += 1;
        }
    }
    assert_eq!(swapped, 1);
    d.finish(&Document::default()).unwrap().0
}

/// The two openings' body and its NURBS twin under every proof mode of the display plan, the
/// sampled display mesh and the strict one, shaped and not: no face is left out or filled
/// leniently, and each mesh is closed, unfolded and holds the body's area and volume.
#[test]
fn the_bridge_between_round_openings_meshes_in_every_mode_and_as_nurbs() {
    let own = read(include_str!("data/neighbouring_round_openings.txt"));
    let (area, volume) = measure(&own);
    meshes_in_every_mode(&own, &[0.05, 0.02], area, volume);
}

/// The shallow band the same way, its area and volume in closed form: the slanted cut's shadow
/// along the axis is an ellipse of area `s`, the solid is the cone over the cut from the apex
/// 10 below the rim less the cone over the rim, and the wall's area is its shadow's by the
/// slope.
#[test]
fn a_shallow_conical_band_meshes_in_every_mode_and_as_nurbs() {
    let own = read(include_str!("data/shallow_conical_band.txt"));
    let e = fmath::tan(0.05);
    let p = 10.0 + 0.003 + 10.0 * e;
    let pi = core::f64::consts::PI;
    let q = 1.0 - e * e;
    let s = pi * p * p / (q * q.sqrt());
    let base = pi * 100.0;
    let volume = (s * p - base * 10.0) / 3.0;
    let area = base + s * (1.0 + e * e).sqrt() + (s - base) * 2.0_f64.sqrt();
    let (a, v) = measure(&own);
    close_to(a, area, 1e-6);
    close_to(v, volume, 1e-6);
    meshes_in_every_mode(&own, &[0.05, 0.025, 0.01], area, volume);
}

fn shown_mesh(d: &scx_tess::DisplayMesh) -> Mesh {
    Mesh {
        positions: d.positions().to_vec(),
        triangles: d.triangles().to_vec(),
        normals: d.normals().to_vec(),
        face_of: d.face_of().to_vec(),
        ..Mesh::default()
    }
}

fn meshes_in_every_mode(own: &Brep, chords: &[f64], area: f64, volume: f64) {
    use scx_num::cert::Proofs;
    let twin = curved_as_nurbs(own);
    for (form, b) in [("own", own), ("twin", &twin)] {
        for &chord in chords {
            let flat = TessSpec::new(mm(chord), b.resolution()).unwrap();
            for s in [flat.clone(), flat.with_min_angle(0.2).unwrap()] {
                let mut unlimited = Budget::unlimited();
                let (shown, stats) =
                    scx_tess::display_mesh(b, &s, &mut unlimited, &Stop::new()).unwrap();
                assert!(stats.unmeshed.is_empty(), "{form} {chord}: {stats:?}");
                assert!(stats.lenient.is_empty(), "{form} {chord}: {stats:?}");
                sound(&shown_mesh(&shown), chord, area, volume);
                for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
                    let (p, stats) =
                        scx_tess::display_plan(b, &s, proofs, &mut unlimited, &Stop::new())
                            .unwrap();
                    let at = format!("{form} {chord} {proofs:?}");
                    assert!(stats.unmeshed.is_empty(), "{at}: {stats:?}");
                    assert!(stats.lenient.is_empty(), "{at}: {stats:?}");
                    sound(p.mesh(), chord, area, volume);
                }
                sound(&mesh(b, &s).unwrap(), chord, area, volume);
            }
        }
    }
}

/// The two rims of the bevel on a cylinder of radius ten meet
/// at one vertex. At a chord of 0.1 the first triangle folded
/// between the unmatched first samples of the two curves.
#[test]
fn a_tangent_bevel_resolves_the_first_rung() {
    let b = read(include_str!("data/touching_bevel.txt"));
    check_contact(&b, &[0.1, 0.05, 0.025, 0.01, 0.1]);
}

/// A bevel 0.2 wide whose rims meet off both seams. At a chord of
/// 0.01 the rung that first resolves the strip is not the first one
/// walked out from the vertex.
#[test]
fn a_narrow_tangent_bevel_resolves_a_later_rung() {
    let b = read(include_str!("data/touching_bevel_narrow.txt"));
    check_contact(&b, &[0.1, 0.01, 0.1]);
}

fn check_contact(b: &Brep, chords: &[f64]) {
    let (area, volume) = measure(b);
    let mut cache = scx_tess::DisplayCache::default();
    for &chord in chords {
        let spec = TessSpec::new(mm(chord), b.resolution()).unwrap();
        let (display, stats) = scx_tess::display_mesh_cached(
            b,
            &spec,
            &mut cache,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let cold =
            scx_tess::display_mesh(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(cold.0, display);
        assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
        assert!(stats.lenient.is_empty());
        for f in b.faces() {
            assert!(
                display
                    .face_of()
                    .iter()
                    .any(|i| i.index() == f.id().index())
            );
        }
        // Check the cached triangles themselves. Face coverage alone
        // would miss a crack along a shared chord.
        let shown = Mesh {
            positions: display.positions().to_vec(),
            triangles: display.triangles().to_vec(),
            normals: display.normals().to_vec(),
            face_of: display.face_of().to_vec(),
            ..Mesh::default()
        };
        sound(&shown, chord, area, volume);
        sound(&mesh(b, &spec).unwrap(), chord, area, volume);
    }
}
