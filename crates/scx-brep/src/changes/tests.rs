// Written for solidcorex. Apache-2.0.
//! The events each draft write records, the lineage the operation declares, the order of a
//! split's pieces, and `carry` across edits and compaction (63 §6.4's `Changes` oracles).
//!
//! The provenance tests of the pin (`solidcore-ops/src/tests.rs`, READ) are written there
//! against operations; here the same events are made by hand on a strip of square faces.

use std::collections::BTreeMap;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::leave_out;
use crate::*;

mod chains;
mod ports;
mod stopped;

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

fn plane(z: f64) -> Surface {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Surface::Plane(Plane::new(frame))
}

/// The straight edge from `p` to `q` over `[0, 1]`.
fn segment(d: &mut Draft, ends: [VertexId; 2]) -> EdgeId {
    let [p, q] = ends.map(|v| d.vertex(v).unwrap().point());
    let line = Line::new(p, q - p).unwrap();
    let shape = EdgeShape::Curve {
        curve: Curve::Line(line),
        interval: unit(),
    };
    d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

/// A use of `edge` in the plane `z = 0`, whose uv is its xy.
fn use_of(d: &Draft, edge: EdgeId, sense: Sense) -> EdgeUse {
    let e = d.edge(edge).unwrap();
    let [p, q] = [e.start(), e.end()].map(|v| v.unwrap().point());
    let pc = Line2::new(Point2::new(p.x, p.y), Vec2::new(q.x - p.x, q.y - p.y)).unwrap();
    let geom = UseGeom::Pcurve {
        curve: Curve2::Line(pc),
        interval: unit(),
    };
    EdgeUse::new(edge, sense, geom)
}

/// The square loop over `bottom`, `right`, `top` and `left`, counter-clockwise.
fn square(d: &Draft, [bottom, right, top, left]: [EdgeId; 4]) -> LoopRecord {
    LoopRecord::new(vec![
        use_of(d, bottom, Sense::Forward),
        use_of(d, right, Sense::Forward),
        use_of(d, top, Sense::Reversed),
        use_of(d, left, Sense::Reversed),
    ])
}

/// `n` unit squares in a row along x, in the outside region's shell.
struct Strip {
    draft: Draft,
    shell: ShellId,
    faces: Vec<FaceId>,
    /// `(i, 0)` and `(i, 1)`.
    verts: Vec<[VertexId; 2]>,
    bottom: Vec<EdgeId>,
    top: Vec<EdgeId>,
    /// At `x = i`.
    rungs: Vec<EdgeId>,
}

fn strip(n: usize) -> Strip {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let verts: Vec<[VertexId; 2]> = (0..=n)
        .map(|i| {
            [0.0, 1.0].map(|y| {
                d.add_vertex(VertexRecord::new(Point3::new(i as f64, y, 0.0)))
                    .unwrap()
            })
        })
        .collect();
    let rungs: Vec<EdgeId> = verts.iter().map(|&v| segment(&mut d, v)).collect();
    let bottom: Vec<EdgeId> = (0..n)
        .map(|i| segment(&mut d, [verts[i][0], verts[i + 1][0]]))
        .collect();
    let top: Vec<EdgeId> = (0..n)
        .map(|i| segment(&mut d, [verts[i][1], verts[i + 1][1]]))
        .collect();
    let faces = (0..n)
        .map(|i| {
            let lp = square(&d, [bottom[i], rungs[i + 1], top[i], rungs[i]]);
            d.add_face(FaceRecord::new(plane(0.0), [shell, shell], vec![lp]))
                .unwrap()
        })
        .collect();
    Strip {
        draft: d,
        shell,
        faces,
        verts,
        bottom,
        top,
        rungs,
    }
}

/// The strip, finished, and a draft of it.
fn edit_of(n: usize) -> (Strip, Brep) {
    let s = strip(n);
    let (body, _) = s.draft.clone().finish(&Document::default()).unwrap();
    let draft = body.edit();
    (Strip { draft, ..s }, body)
}

/// Finishes `d`, checking only its references: these edits are bookkeeping, and most do not
/// leave a valid body (a removed face's edges left loose, a lone vertex beside a face), which
/// the full check refuses.
fn done(d: Draft) -> (Brep, Changes) {
    d.finish_references_only(Document::default()).unwrap()
}

#[test]
fn a_built_body_is_all_created_and_free() {
    let s = strip(2);
    let (_, changes) = done(s.draft);
    assert_eq!(changes.faces.created.len(), 2);
    assert_eq!(changes.edges.created.len(), 7);
    assert_eq!(changes.vertices.created.len(), 6);
    assert!(
        changes
            .faces
            .created
            .iter()
            .all(|(_, o)| o.as_slice() == [Origin::Free])
    );
    assert!(changes.faces.replaced.is_empty() && changes.faces.removed.is_empty());
}

#[test]
fn an_edit_that_touches_nothing_changes_nothing() {
    let (mut s, _) = edit_of(2);
    let d = &mut s.draft;
    let f = s.faces[0];
    // Writes that change nothing, and radial order, which is not a record of its own.
    let _ = d.face_mut(f).unwrap();
    let ends = d.edge_mut(s.bottom[0]).unwrap().ends;
    d.edge_mut(s.bottom[0]).unwrap().ends = ends;
    let p = d.vertex_mut(s.verts[0][0]).unwrap().point;
    d.vertex_mut(s.verts[0][0]).unwrap().point = p;
    d.adjacency_mut(s.rungs[1]).unwrap().fins.reverse();
    let _ = d.region_mut(RegionId::OUTSIDE).unwrap();
    d.edit_face(f, |_| ()).unwrap();
    let (_, changes) = done(s.draft);
    assert!(changes.is_empty(), "{changes:?}");
    assert_eq!(changes, Changes::default());
}

#[test]
fn each_write_reports_its_touch() {
    let (mut s, _) = edit_of(3);
    let d = &mut s.draft;
    let [f0, f1, f2] = [s.faces[0], s.faces[1], s.faces[2]];
    d.face_mut(f2).unwrap().surface = plane(0.5);
    d.face_mut(f1).unwrap().loops[0].uses.rotate_left(1);
    // A boundary write, then a geometry write: geometry wins.
    d.face_mut(f0).unwrap().loops[0].uses.rotate_left(1);
    d.face_mut(f0).unwrap().surface = plane(0.25);
    let (e0, e1, e2) = (s.top[0], s.top[1], s.top[2]);
    let (curve, interval) = line_x();
    d.attach_curve(e0, curve, interval).unwrap();
    // Attaching the curve it has already: no change.
    let same = d.edge(s.top[1]).unwrap().shape().cloned();
    if let Some(EdgeShape::Curve { curve, interval }) = same {
        d.attach_curve(s.top[1], curve, interval).unwrap();
    }
    d.edge_mut(e1).unwrap().ends.swap(0, 1);
    d.edge_mut(e2).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1e-6)).unwrap(),
        basis: Basis::Measured,
    }));
    d.vertex_mut(s.verts[3][1]).unwrap().point = Point3::new(3.0, 1.5, 0.0);
    let (_, changes) = done(s.draft);
    assert_eq!(
        changes.faces.replaced,
        [
            (f0, Touch::Geometry),
            (f1, Touch::Boundary),
            (f2, Touch::Geometry)
        ]
    );
    assert_eq!(
        changes.edges.replaced,
        [
            (e0, Touch::Geometry),
            (e1, Touch::Boundary),
            (e2, Touch::Geometry)
        ]
    );
    assert_eq!(
        changes.vertices.replaced,
        [(s.verts[3][1], Touch::Geometry)]
    );
    // Only the records written: the faces round the moved vertex are not listed.
    assert_eq!(changes.faces.touch(f1), Some(Touch::Boundary));
    assert!(changes.faces.created.is_empty() && changes.edges.removed.is_empty());
}

fn line_x() -> (Curve, Extent1d) {
    // The top edge's own line at twice the speed: the same points, a new curve.
    let l = Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(2.0, 0.0, 0.0)).unwrap();
    (Curve::Line(l), Extent1d::new(0.0, 0.5).unwrap())
}

#[test]
fn adds_and_removes() {
    let (mut s, _) = edit_of(2);
    let d = &mut s.draft;
    let gone = d.remove_face(s.faces[1]).unwrap();
    assert_eq!(gone.loops.len(), 1);
    d.remove_edge(s.bottom[1]).unwrap();
    // Written, then removed: removed only.
    d.vertex_mut(s.verts[2][0]).unwrap().point = Point3::new(9.0, 0.0, 0.0);
    d.remove_vertex(s.verts[2][0]).unwrap();
    d.remove_vertex(s.verts[2][1]).unwrap();
    d.remove_edge(s.rungs[2]).unwrap();
    d.remove_edge(s.top[1]).unwrap();
    // Made and removed in the one edit: not there at all.
    let brief = d
        .add_vertex(VertexRecord::new(Point3::new(5.0, 5.0, 0.0)))
        .unwrap();
    d.remove_vertex(brief).unwrap();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.5, 0.5, 0.0)))
        .unwrap();
    d.shell_mut(s.shell).unwrap().lone_vertices.push(v);
    let (_, changes) = done(s.draft);
    assert_eq!(changes.faces.removed, [s.faces[1]]);
    let mut edges = vec![s.bottom[1], s.rungs[2], s.top[1]];
    edges.sort_unstable();
    assert_eq!(changes.edges.removed, edges);
    assert_eq!(changes.vertices.removed, s.verts[2]);
    assert!(changes.vertices.replaced.is_empty());
    assert_eq!(changes.vertices.created.len(), 1);
    assert_eq!(changes.vertices.created[0].0, v);
    assert_eq!(
        changes.vertices.origins(v).unwrap().as_slice(),
        [Origin::Free]
    );
}

/// One square cut down the middle at `x = 0.5`. `keep_left` says which half keeps the
/// face's id (and each cut edge's). Returns the draft and the halves, left then right.
fn cut(keep_left: bool) -> (Strip, Draft, [FaceId; 2], [[EdgeId; 2]; 2]) {
    let (s, _) = edit_of(1);
    let mut d = s.draft.clone();
    let (f, b, t) = (s.faces[0], s.bottom[0], s.top[0]);
    let mid = [0.0, 1.0].map(|y| {
        d.add_vertex(VertexRecord::new(Point3::new(0.5, y, 0.0)))
            .unwrap()
    });
    for &v in &mid {
        d.derive(v, Origin::Free).unwrap();
    }
    let m = segment(&mut d, mid);
    // Each cut edge: the half that keeps the id is rewritten, the other is new.
    let halves = |d: &mut Draft, e: EdgeId, y: usize| {
        let [a, z] = [s.verts[0][y], s.verts[1][y]];
        let (kept_ends, new_ends) = if keep_left {
            ([a, mid[y]], [mid[y], z])
        } else {
            ([mid[y], z], [a, mid[y]])
        };
        let kept_line = {
            let [p, q] = kept_ends.map(|v| d.vertex(v).unwrap().point());
            Line::new(p, q - p).unwrap()
        };
        let g = d.edge_mut(e).unwrap();
        g.ends = kept_ends;
        g.shape = EdgeShape::Curve {
            curve: Curve::Line(kept_line),
            interval: unit(),
        };
        let n = segment(d, new_ends);
        d.derive(n, Origin::Edge(e)).unwrap();
        if keep_left { [e, n] } else { [n, e] }
    };
    let bs = halves(&mut d, b, 0);
    let ts = halves(&mut d, t, 1);
    let (l, r) = (s.rungs[0], s.rungs[1]);
    let left = [bs[0], m, ts[0], l];
    let right = [bs[1], r, ts[1], m];
    let (kept, new) = if keep_left {
        (left, right)
    } else {
        (right, left)
    };
    let lp = square(&d, kept);
    d.edit_face(f, |rec| rec.loops = vec![lp]).unwrap();
    let lp = square(&d, new);
    let g = d
        .add_face(FaceRecord::new(plane(0.0), [s.shell, s.shell], vec![lp]))
        .unwrap();
    d.derive(g, Origin::Face(f)).unwrap();
    let faces = if keep_left { [f, g] } else { [g, f] };
    (s, d, faces, [bs, ts])
}

#[test]
fn a_split_lists_its_pieces_by_what_bounds_them() {
    for keep_left in [true, false] {
        let (s, d, [left, right], [bs, ts]) = cut(keep_left);
        let (_, changes) = done(d);
        let f = s.faces[0];
        // The halves are listed left, then right, whichever kept the id: the left is
        // bounded by the rung at x = 0, which is numbered before the one at x = 1.
        assert_eq!(
            changes.faces.split,
            [Split {
                from: f,
                pieces: vec![left, right],
            }],
            "keep_left {keep_left}"
        );
        assert_eq!(changes.faces.touch(f), Some(Touch::Boundary));
        let new = if keep_left { right } else { left };
        assert_eq!(
            changes.faces.origins(new).unwrap().as_slice(),
            [Origin::Face(f)]
        );
        // Each cut edge: its halves, by their ends (the old vertex's side first).
        for (e, halves) in [(s.bottom[0], bs), (s.top[0], ts)] {
            let split = changes.edges.split_of(e).unwrap();
            assert_eq!(split.pieces, halves, "keep_left {keep_left}");
            assert_eq!(changes.edges.touch(e), Some(Touch::Geometry));
        }
        // The cut edge and its vertices are free.
        assert_eq!(changes.edges.created.len(), 3);
        assert_eq!(changes.vertices.created.len(), 2);
    }
}

#[test]
fn pieces_bounded_alike_are_ordered_by_where_they_lie() {
    // Two new lone-vertex faces cut from one, bounded by new free edges alone: the same
    // key, so their uv decides.
    let (s, _) = edit_of(1);
    let mut d = s.draft;
    let f = s.faces[0];
    let lone = |d: &mut Draft, x: f64| {
        let v = d
            .add_vertex(VertexRecord::new(Point3::new(x, 0.5, 0.0)))
            .unwrap();
        let e = d
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap();
        let u = EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::new(x, 0.5)));
        let g = d
            .add_face(FaceRecord::new(
                plane(0.0),
                [s.shell, s.shell],
                vec![LoopRecord::new(vec![u])],
            ))
            .unwrap();
        d.derive(g, Origin::Face(f)).unwrap();
        g
    };
    let right = lone(&mut d, 0.75);
    let left = lone(&mut d, 0.25);
    d.remove_face(f).unwrap();
    let (_, changes) = done(d);
    assert_eq!(changes.faces.split_of(f).unwrap().pieces, [left, right]);
    // The face cut is gone, and listed as removed.
    assert_eq!(changes.faces.removed, [f]);
}

#[test]
fn merges_name_the_survivor_through_chains() {
    let (mut s, _) = edit_of(4);
    let d = &mut s.draft;
    let [f0, f1, f2, f3] = [s.faces[0], s.faces[1], s.faces[2], s.faces[3]];
    // f0 into f1, then f1 into f2: f2 took in both.
    assert!(d.merge_face(f0, f1).is_some());
    assert!(d.merge_face(f1, f2).is_some());
    assert!(d.merge_face(f1, f2).is_none(), "f1 is gone");
    assert!(d.merge_face(f2, f2).is_none(), "one face");
    // A merge into a new face makes the absorbed one an origin of it.
    let lp = square(d, [s.bottom[3], s.rungs[4], s.top[3], s.rungs[3]]);
    let rec = FaceRecord::new(plane(0.0), [s.shell, s.shell], vec![lp]);
    d.remove_face(f3).unwrap();
    let n = d.add_face(rec).unwrap();
    // The rung between f0 and f1 merged into f1's right rung: an edge merge, with no edge
    // removed.
    assert!(d.merge_edge(s.rungs[1], s.rungs[2]).is_some());
    // A vertex merged into one later removed: removed, with the edges at x = 0.
    for e in [s.rungs[0], s.bottom[0], s.top[0]] {
        d.remove_edge(e).unwrap();
    }
    assert!(d.merge_vertex(s.verts[0][0], s.verts[0][1]).is_some());
    d.remove_vertex(s.verts[0][1]).unwrap();
    let mut d2 = s.draft.clone();
    let (_, changes) = done(s.draft);
    assert_eq!(
        changes.faces.merged,
        [Merge {
            survivor: f2,
            absorbed: vec![f0, f1],
            taken: vec![],
        }]
    );
    assert_eq!(changes.faces.removed, [f3]);
    assert_eq!(
        changes.edges.merged,
        [Merge {
            survivor: s.rungs[2],
            absorbed: vec![s.rungs[1]],
            taken: vec![],
        }]
    );
    let mut es = vec![s.rungs[0], s.bottom[0], s.top[0]];
    es.sort_unstable();
    assert_eq!(changes.edges.removed, es);
    let mut vs = vec![s.verts[0][0], s.verts[0][1]];
    vs.sort_unstable();
    assert_eq!(changes.vertices.removed, vs);
    // Into a new face: an origin, not a merge.
    assert!(d2.merge_face(f2, n).is_some());
    let (_, changes) = done(d2);
    assert!(changes.faces.merged.is_empty());
    assert_eq!(
        changes.faces.origins(n).unwrap().as_slice(),
        [Origin::Face(f0), Origin::Face(f1), Origin::Face(f2)]
    );
}

/// Row PF7052: a face cut in two whose own id is removed, its one piece left merged into a
/// neighbour: only the merge's `taken` names it, no split and no new face. `kept` names the
/// neighbour. Taken twice, by both neighbours, it went to both; one of those cut by a later
/// edit, to each piece of the cut and the other. An operand's face of the same number is not
/// it, and a face removed whole went nowhere.
#[test]
fn a_face_goes_where_its_merged_pieces_went() {
    let (s, _) = edit_of(4);
    let [left, f, right, last] = [s.faces[0], s.faces[1], s.faces[2], s.faces[3]];
    let piece = |d: &mut Draft, of: Origin| {
        let g = d
            .add_face(FaceRecord::new(plane(0.0), [s.shell, s.shell], Vec::new()))
            .unwrap();
        d.derive(g, of).unwrap();
        g
    };
    // one piece, merged away
    let mut d = s.draft.clone();
    let g = piece(&mut d, Origin::Face(f));
    d.remove_face(f).unwrap();
    d.merge_face(g, right).unwrap();
    let (_, c) = done(d);
    assert_eq!(c.faces.removed, [f]);
    assert!(c.faces.created.is_empty() && c.faces.split.is_empty());
    assert_eq!(c.faces.kept(f), [right]);
    assert_eq!(c.faces.kept(right), [right]);
    // two pieces, one to each side
    let mut d = s.draft.clone();
    let (g, h) = (
        piece(&mut d, Origin::Face(f)),
        piece(&mut d, Origin::Face(f)),
    );
    d.remove_face(f).unwrap();
    d.merge_face(g, right).unwrap();
    d.merge_face(h, left).unwrap();
    let (body, c) = done(d);
    let mut to = c.faces.kept(f);
    to.sort_unstable();
    assert_eq!(to, [left, right]);
    // then the right one cut
    let mut d = body.edit();
    let cut = piece(&mut d, Origin::Face(right));
    let (body, next) = done(d);
    let both = c.then(next, &body, |o| o);
    let mut to = both.faces.kept(f);
    to.sort_unstable();
    assert_eq!(to, [left, right, cut]);
    // the tool's face of `f`'s number, and `f` gone whole
    let mut d = s.draft.clone();
    let g = piece(
        &mut d,
        Origin::Operand(Operand::from_raw(1), Entity::Face(f)),
    );
    d.remove_face(f).unwrap();
    d.merge_face(g, last).unwrap();
    let (_, c) = done(d);
    assert_eq!(c.faces.merged.len(), 1);
    assert!(c.faces.kept(f).is_empty());
}

/// [`Draft::derive_parts`], its work not paid for.
fn part(
    d: &mut Draft,
    from: FaceId,
    made: &[FaceId],
    holds: impl FnMut(Origin, FaceId) -> bool,
) -> Result<(), LineageError> {
    let free = |_| Ok::<(), std::convert::Infallible>(());
    let Ok(done) = d.derive_parts(from, made, holds, free);
    done
}

/// A face that took others in and is then parted hands each on to the part it lies in: the face of the
/// body, an operand's, and its own id where a part holds some of it. What no part holds but the face
/// itself stays with it, and so it is for a new face that took them in, and for a face that came to it
/// through another that goes elsewhere.
#[test]
fn a_parted_face_hands_on_what_each_part_holds() {
    let (s, _) = edit_of(3);
    let [f, g, h] = [s.faces[0], s.faces[1], s.faces[2]];
    let tool = |n: usize| Origin::Operand(Operand::from_raw(1), Entity::Face(s.faces[n]));
    let empty = |d: &mut Draft| {
        d.add_face(FaceRecord::new(plane(0.0), [s.shell, s.shell], Vec::new()))
            .unwrap()
    };
    for (new, chained) in [(false, false), (true, false), (false, true), (true, true)] {
        let mut d = s.draft.clone();
        let from = if new {
            let n = empty(&mut d);
            d.derive(n, Origin::Face(f)).unwrap();
            n
        } else {
            f
        };
        for i in [0, 1, 2] {
            let piece = empty(&mut d);
            d.derive(piece, tool(i)).unwrap();
            d.merge_face(piece, from).unwrap();
        }
        d.merge_face(h, if chained { g } else { from }).unwrap();
        d.merge_face(g, from).unwrap();
        let (a, b) = (empty(&mut d), empty(&mut d));
        let in_a = [Origin::Face(f), Origin::Face(g), tool(0)];
        let in_b = [Origin::Face(f), tool(0), tool(1)];
        part(&mut d, from, &[a, b], |o, e| {
            if e == a {
                in_a.contains(&o)
            } else if e == b {
                in_b.contains(&o)
            } else {
                [Origin::Face(f), Origin::Face(h), tool(2)].contains(&o)
            }
        })
        .unwrap();
        assert!(part(&mut d, from, &[g], |_, _| true).is_err(), "g is gone");
        assert!(part(&mut d, from, &[h], |_, _| true).is_err(), "h is old");
        let (_, c) = done(d);
        let faces = &c.faces;
        assert_eq!(
            faces.origins(a).unwrap().as_slice(),
            in_a,
            "{new}, {chained}"
        );
        assert_eq!(
            faces.origins(b).unwrap().as_slice(),
            in_b,
            "{new}, {chained}"
        );
        let went = |id: FaceId| {
            let mut to = faces.kept(id);
            to.sort_unstable();
            to
        };
        assert_eq!(went(g), [a], "{new}, {chained}");
        assert_eq!(went(h), [from], "{new}, {chained}");
        assert!(went(f).contains(&a), "{new}, {chained}");
        let tools = |n: usize| -> Vec<FaceId> {
            (faces.from_operand(Operand::from_raw(1), s.faces[n])).collect()
        };
        assert_eq!(
            [tools(0), tools(1), tools(2)],
            [vec![a, b], vec![b], vec![from]],
            "{new}, {chained}"
        );
    }
}

/// An origin that neither a part nor the face itself is said to hold stays with the face: none is lost,
/// whether the face is the body's or a new one. And a refused call records nothing.
#[test]
fn an_origin_no_part_holds_stays_with_the_parted_face() {
    let (s, _) = edit_of(3);
    let [f, g, h] = [s.faces[0], s.faces[1], s.faces[2]];
    let tool = Origin::Operand(Operand::from_raw(1), Entity::Face(g));
    for new in [false, true] {
        let mut d = s.draft.clone();
        let mut empty = || {
            let rec = FaceRecord::new(plane(0.0), [s.shell, s.shell], Vec::new());
            d.add_face(rec).unwrap()
        };
        let [piece, new_one, n] = [empty(), empty(), empty()];
        let from = if new { n } else { f };
        d.derive(piece, tool).unwrap();
        d.merge_face(piece, from).unwrap();
        // `h` comes to it through `g`, which goes to the part
        d.merge_face(h, g).unwrap();
        d.merge_face(g, from).unwrap();
        // the second of `made` is refused, and the first has got nothing
        assert!(part(&mut d, from, &[new_one, f], |_, _| true).is_err());
        let in_new = |o: Origin, e: FaceId| o == Origin::Face(g) && e == new_one;
        part(&mut d, from, &[new_one], in_new).unwrap();
        let (_, c) = done(d);
        assert_eq!(
            c.faces.origins(new_one).unwrap().as_slice(),
            [Origin::Face(g)],
            "{new}"
        );
        assert_eq!(c.faces.kept(g), [new_one], "{new}");
        assert_eq!(c.faces.kept(h), [from], "{new}");
        let tools: Vec<FaceId> = c.faces.from_operand(Operand::from_raw(1), g).collect();
        assert_eq!(tools, [from], "{new}");
    }
}

/// A face cut in two before: one piece went into `f`, and what was left of it, under its own id, into
/// `h`. Parting `f` hands the piece on to the part it lies in, and leaves the other with `h`.
#[test]
fn a_part_takes_no_face_that_went_elsewhere() {
    let (s, _) = edit_of(3);
    let [f, g, h] = [s.faces[0], s.faces[1], s.faces[2]];
    let mut d = s.draft.clone();
    let mut empty = || {
        let rec = FaceRecord::new(plane(0.0), [s.shell, s.shell], Vec::new());
        d.add_face(rec).unwrap()
    };
    let [piece, new_one] = [empty(), empty()];
    d.derive(piece, Origin::Face(g)).unwrap();
    d.merge_face(piece, f).unwrap();
    d.merge_face(g, h).unwrap();
    let in_new = |o: Origin, e: FaceId| (o == Origin::Face(g)) == (e == new_one);
    part(&mut d, f, &[new_one], in_new).unwrap();
    let (_, c) = done(d);
    let mut to = c.faces.kept(g);
    to.sort_unstable();
    assert_eq!(to, [h, new_one]);
    assert_eq!(c.faces.kept(f), [f]);
    let of = c.faces.origins(new_one).unwrap();
    assert_eq!(of.as_slice(), [Origin::Face(g)]);
}

/// Three unit squares in a row made one, and the left one cut off again. Whether the middle one came to
/// the right one straight or through the left, it stays there, and the new left one names the left alone.
#[test]
fn a_part_takes_nothing_along_that_came_through_it() {
    for chained in [false, true] {
        let (s, _) = edit_of(3);
        let [a, b, c] = [s.faces[0], s.faces[1], s.faces[2]];
        let mut d = s.draft;
        d.merge_face(b, if chained { a } else { c }).unwrap();
        d.merge_face(a, c).unwrap();
        let (on, back) = (Sense::Forward, Sense::Reversed);
        let round = [
            (s.bottom[1], on),
            (s.bottom[2], on),
            (s.rungs[3], on),
            (s.top[2], back),
            (s.top[1], back),
            (s.rungs[1], back),
        ];
        let round = LoopRecord::new(round.map(|(e, sense)| use_of(&d, e, sense)).to_vec());
        d.edit_face(c, |face| face.loops = vec![round]).unwrap();
        d.remove_edge(s.rungs[2]).unwrap();
        let left = square(&d, [s.bottom[0], s.rungs[1], s.top[0], s.rungs[0]]);
        let left = FaceRecord::new(plane(0.0), [s.shell, s.shell], vec![left]);
        let left = d.add_face(left).unwrap();
        let in_left = |o: Origin, e: FaceId| (o == Origin::Face(a)) == (e == left);
        part(&mut d, c, &[left], in_left).unwrap();
        let (_, log) = d.finish(&Document::default()).unwrap();
        let of = log.faces.origins(left).unwrap();
        assert_eq!(of.as_slice(), [Origin::Face(a)], "{chained}");
        let went = [a, b, c].map(|f| log.faces.kept(f));
        assert_eq!(went, [vec![left], vec![c], vec![c]], "{chained}");
    }
}

/// What a face took in is paid for before it is read, and a short grant records nothing. Each merge is
/// followed once: four times as many in one chain take at most four times the work.
#[test]
fn what_a_parted_face_took_in_is_paid_for() {
    let work = |n: usize| {
        let (s, _) = edit_of(n);
        let mut d = s.draft;
        for pair in s.faces.windows(2) {
            d.merge_face(pair[0], pair[1]).unwrap();
        }
        let (from, first) = (s.faces[n - 1], s.faces[0]);
        let rec = FaceRecord::new(plane(0.0), [s.shell, s.shell], Vec::new());
        let new_one = d.add_face(rec).unwrap();
        let in_new = |o: Origin, e: FaceId| (o == Origin::Face(first)) == (e == new_one);
        let within = |d: &mut Draft, grant: u64| {
            let mut used = 0;
            let paid = d.derive_parts(from, &[new_one], in_new, |units| {
                used += units;
                if used <= grant { Ok(()) } else { Err(units) }
            });
            paid.map(|told| {
                told.unwrap();
                used
            })
        };
        let all = within(&mut d.clone(), u64::MAX).unwrap();
        for grant in 0..all {
            let mut short = d.clone();
            assert!(within(&mut short, grant).is_err(), "{grant} of {all}");
            let (_, c) = done(short);
            assert_eq!(c.faces.kept(first), [from], "{grant} of {all}");
            let of = c.faces.origins(new_one).unwrap();
            assert_eq!(of.as_slice(), [Origin::Free], "{grant} of {all}");
        }
        assert_eq!(within(&mut d, all), Ok(all));
        all
    };
    let (few, many) = (work(8), work(32));
    assert!(many > 3 * few && many <= 4 * few, "{few} and {many}");
}

/// Where no merge is to be followed, a stop is heard all the same: set while an origin is looked at with a
/// part, it ends the walk before 64 more looks, and set at the last one, before anything is recorded. The
/// history is as it was. What is paid is the parts and, at once, each origin with every part and the face.
#[test]
fn a_stop_is_heard_among_origins_that_no_merge_brought() {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    for n in [1_u32, 8, 64, 200] {
        let mut d = Draft::new();
        let origin = |i: u32| Origin::Operand(Operand::from_raw(1), VertexId::from_raw(i).into());
        let mut vertex = |x: u32| {
            let at = Point3::new(f64::from(x), 0.0, 0.0);
            d.add_vertex(VertexRecord::new(at)).unwrap()
        };
        let from = vertex(0);
        let made: Vec<VertexId> = (1..=n).map(&mut vertex).collect();
        for i in 0..n {
            d.derive(from, origin(i)).unwrap();
        }
        // the last part holds the first origin, and so on
        let mine: BTreeMap<VertexId, Origin> = (made.iter().rev().copied())
            .zip((0..n).map(origin))
            .collect();
        let log = |d: Draft| done(d).1;
        let before = log(d.clone());
        // the stop is set at look `at`
        let run = |d: &mut Draft, at: u64| {
            let (looks, mut paid) = (AtomicU64::new(0), Vec::new());
            let holds = |o: Origin, v: VertexId| {
                looks.fetch_add(1, Relaxed);
                mine.get(&v) == Some(&o)
            };
            let told = d.derive_parts(from, &made, holds, |units| {
                if units > 0 {
                    paid.push(units);
                }
                if looks.load(Relaxed) >= at {
                    Err(())
                } else {
                    Ok(())
                }
            });
            (told, looks.load(Relaxed), paid)
        };
        let m = u64::from(n);
        let mut parted = d.clone();
        let (told, all, paid) = run(&mut parted, u64::MAX);
        assert_eq!(told, Ok(Ok(())));
        let after = log(parted);
        for (&v, &o) in &mine {
            assert_eq!(after.vertices.origins(v).unwrap().as_slice(), [o], "{n}");
        }
        assert_eq!(paid, [m, (m + 1) * (m + 1)], "{n}");
        for at in [1, 2, 63, 64, 65, all / 2, all - 1, all] {
            if at == 0 || at > all {
                continue;
            }
            let mut stopped = d.clone();
            let (told, looks, _) = run(&mut stopped, at);
            assert_eq!(told, Err(()), "{at} of {all}");
            assert!(looks - at < 64, "{n}: {looks} looks, the stop at {at}");
            assert!(log(stopped) == before, "{n}: the stop at {at} of {all}");
        }
    }
}

/// An operand's face goes to every new face made of it, alone or with another operand's, then to
/// each face of the body that took in a piece of it. Not to the face it was only found lying on,
/// and not by its number alone: another operand's face, the body's own and an edge of that number
/// are not it.
#[test]
fn an_operands_face_goes_where_its_pieces_went() {
    let (s, _) = edit_of(3);
    let own = [s.faces[0], s.faces[1], s.faces[2]];
    let [body, tool, other] = [0, 1, 2].map(Operand::from_raw);
    let face = |n: u32| FaceId::from_raw(n);
    let of = |operand, n| Origin::Operand(operand, Entity::Face(face(n)));
    let mut d = s.draft;
    let mut made = |from: &[Origin]| {
        let record = FaceRecord::new(plane(0.0), [s.shell, s.shell], Vec::new());
        let f = d.add_face(record).unwrap();
        for &o in from {
            d.derive(f, o).unwrap();
        }
        f
    };
    let whole = made(&[of(tool, 10)]);
    let shared = made(&[of(tool, 11), of(other, 11)]);
    // 12 in three pieces and 13 in two: the last of 12 and both of 13 go into the body's faces
    let pieces = [(); 2].map(|()| made(&[of(tool, 12)]));
    let gone = [12, 13, 13].map(|n| made(&[of(tool, n)]));
    let named = made(&[of(body, 10)]);
    let cut = made(&[Origin::Face(own[0])]);
    // made of the tool's edge 15, so not of its face 15
    made(&[Origin::Operand(tool, Entity::Edge(EdgeId::from_raw(15)))]);
    for (piece, into) in gone.into_iter().zip([own[0], own[2], own[1]]) {
        d.merge_face(piece, into).unwrap();
    }
    d.coincident(tool, face(14), own[0]).unwrap();
    let (_, c) = done(d);
    let went = |operand, f: FaceId| c.faces.from_operand(operand, f).collect::<Vec<_>>();
    assert_eq!(went(tool, face(10)), [whole]);
    assert_eq!(went(tool, face(11)), [shared]);
    assert_eq!(went(other, face(11)), [shared]);
    assert_eq!(went(tool, face(12)), [pieces[0], pieces[1], own[0]]);
    assert_eq!(went(tool, face(13)), [own[1], own[2]]);
    assert_eq!(c.faces.coincident.len(), 1);
    for (operand, f) in [(tool, 14), (tool, 15), (other, 10), (other, 12)] {
        assert_eq!(went(operand, face(f)), [], "face {f} of {operand:?}");
    }
    // the operand numbered 0 is one like the others; the body's own ids are for `kept`
    assert_eq!(went(body, face(10)), [named]);
    assert_eq!(went(body, own[0]), []);
    assert_eq!(c.faces.kept(own[0]), [own[0], cut]);
    // each kind goes by its own list
    let mut edges = c.edges.from_operand(tool, EdgeId::from_raw(10));
    assert_eq!(edges.next(), None);
}

/// A new face that took in a piece of the operand's face it is a piece of itself is one answer, not
/// a new entity and a survivor: what a new face takes in joins its own origins, in one edit and in
/// two joined. So with pieces that reach one face by several ways, and with a face of the body that
/// took one in and then went into a new face.
#[test]
fn a_face_that_took_in_its_own_operand_s_piece_is_one_answer() {
    fn made(d: &mut Draft, shell: ShellId, n: u32) -> FaceId {
        let record = FaceRecord::new(plane(0.0), [shell, shell], Vec::new());
        let f = d.add_face(record).unwrap();
        let of = Entity::Face(FaceId::from_raw(n));
        d.derive(f, Origin::Operand(Operand::from_raw(1), of))
            .unwrap();
        f
    }
    fn went(c: &Changes, n: u32) -> Vec<FaceId> {
        let answers = c
            .faces
            .from_operand(Operand::from_raw(1), FaceId::from_raw(n));
        answers.collect()
    }
    let (s, _) = edit_of(3);
    let (own, shell, mut d) = (s.faces, s.shell, s.draft);
    // 10 in two pieces, one into the other, which takes in 11 too
    let new = made(&mut d, shell, 10);
    for n in [10, 11] {
        let piece = made(&mut d, shell, n);
        d.merge_face(piece, new).unwrap();
    }
    // 12 in two pieces into one face of the body, one of them by way of a new face of 13
    let way = made(&mut d, shell, 13);
    for into in [way, own[0]] {
        let piece = made(&mut d, shell, 12);
        d.merge_face(piece, into).unwrap();
    }
    d.merge_face(way, own[0]).unwrap();
    // 14 into the new face, and into a face of the body that then goes there as well
    for into in [new, own[1]] {
        let piece = made(&mut d, shell, 14);
        d.merge_face(piece, into).unwrap();
    }
    d.merge_face(own[1], new).unwrap();
    let (body, first) = done(d);
    for n in [10, 11, 14] {
        assert_eq!(went(&first, n), [new], "face {n}");
    }
    for n in [12, 13] {
        assert_eq!(went(&first, n), [own[0]], "face {n}");
    }

    // The next edit started with `new`, so there it is a survivor. Joined, it is a new face again.
    let mut d = body.edit();
    let second = made(&mut d, shell, 10);
    for (n, into) in [(10, new), (12, own[0]), (15, new)] {
        let piece = made(&mut d, shell, n);
        d.merge_face(piece, into).unwrap();
    }
    let (after, next) = done(d);
    assert_eq!(went(&next, 10), [second, new]);
    let both = first.then(next, &after, |k| k);
    assert_eq!(went(&both, 10), [new, second]);
    for n in [11, 14, 15] {
        assert_eq!(went(&both, n), [new], "face {n}");
    }
    for n in [12, 13] {
        assert_eq!(went(&both, n), [own[0]], "face {n}");
    }
}

#[test]
fn derive_refuses_what_it_cannot_name() {
    let (mut s, _) = edit_of(1);
    let d = &mut s.draft;
    let f = s.faces[0];
    let refused = d.derive(f, Origin::Free).unwrap_err();
    assert_eq!(refused, LineageError::NotCreated { entity: f.into() });
    assert_eq!(
        (refused.kind(), refused.name()),
        (scx_num::error::ErrorKind::Refused, "not_created")
    );
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(2.0, 0.0, 0.0)))
        .unwrap();
    let dead = d
        .add_vertex(VertexRecord::new(Point3::new(3.0, 0.0, 0.0)))
        .unwrap();
    d.remove_vertex(dead).unwrap();
    let refused = d.derive(v, Origin::Vertex(dead)).unwrap_err();
    assert_eq!(refused.name(), "unknown_origin");
    let refused = d
        .derive(v, Origin::Offset(Entity::Shell(s.shell)))
        .unwrap_err();
    assert_eq!(refused.name(), "unknown_origin");
    assert_eq!(
        d.derive(dead, Origin::Free).unwrap_err().name(),
        "not_created"
    );
    // An origin naming a new entity stands for its origins; an offset of it, for their
    // offsets. Operands are another body's ids, not checked.
    let w = d
        .add_vertex(VertexRecord::new(Point3::new(4.0, 0.0, 0.0)))
        .unwrap();
    d.derive(v, Origin::Vertex(s.verts[0][0])).unwrap();
    d.derive(
        v,
        Origin::Operand(Operand::from_raw(1), Entity::Vertex(VertexId::from_raw(9))),
    )
    .unwrap();
    d.derive(w, Origin::Offset(Entity::Vertex(v))).unwrap();
    let (_, changes) = done(s.draft);
    assert_eq!(
        changes.vertices.origins(w).unwrap().as_slice(),
        [
            Origin::Offset(Entity::Vertex(s.verts[0][0])),
            Origin::Operand(Operand::from_raw(1), Entity::Vertex(VertexId::from_raw(9))),
        ]
    );
}

#[test]
fn coincidences_follow_the_survivor() {
    let (mut s, _) = edit_of(2);
    let d = &mut s.draft;
    let op = Operand::from_raw(1);
    let theirs = FaceId::from_raw(7);
    d.coincident(op, theirs, s.faces[0]).unwrap();
    d.merge_face(s.faces[0], s.faces[1]).unwrap();
    let absent = d.coincident(op, theirs, s.faces[0]).unwrap_err();
    assert_eq!(absent.entity, Entity::Face(s.faces[0]));
    let (_, changes) = done(s.draft);
    assert_eq!(
        changes.faces.coincident,
        [Coincidence {
            operand: op,
            entity: theirs,
            onto: s.faces[1],
        }]
    );
}

#[test]
fn the_same_edit_twice_gives_equal_changes() {
    let a = done(cut(true).1).1;
    let b = done(cut(true).1).1;
    assert_eq!(a, b);
    assert!(a.faces.split.windows(2).all(|w| w[0].from < w[1].from));
    assert!(a.edges.split.windows(2).all(|w| w[0].from < w[1].from));
    assert!(a.edges.created.windows(2).all(|w| w[0].0 < w[1].0));
}

/// Tags as sets of numbers, joined at every merge and coincidence: the pin's provenance
/// test rule.
struct Join;

impl Carry<Vec<u32>> for Join {
    fn split(&self, from: &Vec<u32>) -> Option<Vec<u32>> {
        Some(from.clone())
    }

    fn merge(&self, values: &[&Vec<u32>]) -> Option<Vec<u32>> {
        let mut all: Vec<u32> = values.iter().flat_map(|v| v.iter().copied()).collect();
        all.sort_unstable();
        all.dedup();
        Some(all)
    }

    fn coincident(&self, onto: Option<&Vec<u32>>, from: &Vec<u32>) -> Option<Vec<u32>> {
        let mut all = onto.cloned().unwrap_or_default();
        all.extend(from);
        all.sort_unstable();
        all.dedup();
        Some(all)
    }

    fn offset(&self, from: &Vec<u32>) -> Option<Vec<u32>> {
        Some(from.clone())
    }
}

fn tags<I: Tracked>(ids: &[I]) -> BTreeMap<I, Vec<u32>> {
    ids.iter()
        .enumerate()
        .map(|(k, &id)| (id, vec![k as u32]))
        .collect()
}

#[test]
fn carry_hands_a_split_face_to_both_pieces() {
    let (s, d, [left, right], [bs, _]) = cut(false);
    let (_, changes) = done(d);
    let own = tags(&s.faces);
    let carried = carry(&changes.faces, &own, &[], &Join);
    assert_eq!(carried.get(&left), Some(&vec![0]));
    assert_eq!(carried.get(&right), Some(&vec![0]));
    // The edges: both halves of the cut bottom carry, and the new middle edge nothing.
    let own = tags(&s.bottom);
    let carried = carry(&changes.edges, &own, &[], &Join);
    assert_eq!(carried.len(), 2);
    assert!(bs.iter().all(|e| carried.get(e) == Some(&vec![0])));
}

#[test]
fn carry_joins_merges_and_coincidences() {
    let (mut s, _) = edit_of(4);
    let d = &mut s.draft;
    let f = &s.faces;
    d.merge_face(f[0], f[1]).unwrap();
    d.coincident(Operand::from_raw(1), FaceId::from_raw(0), f[3])
        .unwrap();
    d.remove_face(f[2]).unwrap();
    // A face from two operands' faces (a union's coincident faces): merged.
    let lp = square(d, [s.bottom[2], s.rungs[3], s.top[2], s.rungs[2]]);
    let both = d
        .add_face(FaceRecord::new(plane(0.0), [s.shell, s.shell], vec![lp]))
        .unwrap();
    d.derive(both, Origin::Face(f[2])).unwrap();
    d.derive(
        both,
        Origin::Operand(Operand::from_raw(1), Entity::Face(FaceId::from_raw(1))),
    )
    .unwrap();
    let (_, changes) = done(s.draft);
    let own = tags(f);
    let tool: BTreeMap<FaceId, Vec<u32>> = [
        (FaceId::from_raw(0), vec![10]),
        (FaceId::from_raw(1), vec![11]),
    ]
    .into();
    let carried = carry(&changes.faces, &own, &[&BTreeMap::new(), &tool], &Join);
    assert_eq!(carried.get(&f[0]), None);
    assert_eq!(carried.get(&f[1]), Some(&vec![0, 1]));
    assert_eq!(carried.get(&f[2]), None);
    assert_eq!(carried.get(&f[3]), Some(&vec![3, 10]));
    assert_eq!(carried.get(&both), Some(&vec![2, 11]));
}

#[test]
fn carry_takes_an_offset_and_leaves_a_free_entity_bare() {
    let (mut s, _) = edit_of(1);
    let d = &mut s.draft;
    let f = s.faces[0];
    let lp = square(d, [s.bottom[0], s.rungs[1], s.top[0], s.rungs[0]]);
    let wall = d
        .add_face(FaceRecord::new(
            plane(0.0),
            [s.shell, s.shell],
            vec![lp.clone()],
        ))
        .unwrap();
    d.derive(wall, Origin::Offset(f.into())).unwrap();
    let free = d
        .add_face(FaceRecord::new(plane(0.0), [s.shell, s.shell], vec![lp]))
        .unwrap();
    // A face made along an edge: a cross-kind origin carries nothing between kinds.
    d.derive(free, Origin::Edge(s.bottom[0])).unwrap();
    let (_, changes) = done(s.draft);
    // An offset is not a piece: no split.
    assert!(changes.faces.split.is_empty());
    let carried = carry(&changes.faces, &tags(&s.faces), &[], &Join);
    assert_eq!(carried.get(&wall), Some(&vec![0]));
    assert_eq!(carried.get(&f), Some(&vec![0]));
    assert_eq!(carried.get(&free), None);
}

#[test]
fn carry_across_an_edit_then_compact() {
    let (mut s, _) = edit_of(3);
    let d = &mut s.draft;
    d.remove_face(s.faces[0]).unwrap();
    d.remove_edge(s.bottom[0]).unwrap();
    d.remove_edge(s.top[0]).unwrap();
    d.remove_edge(s.rungs[0]).unwrap();
    for v in s.verts[0] {
        d.remove_vertex(v).unwrap();
    }
    let (body, changes) = done(s.draft);
    let own = tags(&s.faces);
    let carried = carry(&changes.faces, &own, &[], &Join);
    let (compact, map) = body.compact();
    assert!(!map.is_identity());
    let renumbered = map.renumber(carried);
    // Faces were not renumbered (face 0's slot... is empty, so the others move down).
    assert_eq!(renumbered.len(), 2);
    for (id, tag) in &renumbered {
        assert!(compact.face(*id).is_some());
        let old = s.faces[tag[0] as usize];
        assert_eq!(map.face(old), Some(*id));
    }
    let edges = map.renumber(carry(&changes.edges, &tags(&s.rungs), &[], &Join));
    assert_eq!(
        edges.values().cloned().collect::<Vec<_>>(),
        [vec![1], vec![2], vec![3]]
    );
}

#[test]
fn edit_face_keeps_the_fins_in_step() {
    let (mut s, _) = edit_of(2);
    let d = &mut s.draft;
    let f = s.faces[0];
    // Swap the face onto the other square's edges: its fins leave the old ones.
    let lp = square(d, [s.bottom[1], s.rungs[2], s.top[1], s.rungs[1]]);
    d.edit_face(f, |rec| rec.loops = vec![lp]).unwrap();
    d.remove_face(s.faces[1]).unwrap();
    for e in [s.bottom[0], s.top[0], s.rungs[0]] {
        assert_eq!(d.edge(e).unwrap().fins().count(), 0);
    }
    let fins: Vec<Fin> = d.edge(s.rungs[1]).unwrap().fins().collect();
    assert_eq!(fins, [Fin::new(f, Sense::Reversed)]);
    let (_, changes) = done(s.draft);
    assert_eq!(changes.faces.touch(f), Some(Touch::Boundary));

    // A seam: one edge used twice by the face, in both senses. Dropping one use drops
    // the fin of that sense only.
    let (mut s, _) = edit_of(1);
    let d = &mut s.draft;
    let f = s.faces[0];
    let r = s.rungs[0];
    let back = use_of(d, r, Sense::Forward);
    d.edit_face(f, |rec| rec.loops[0].uses.push(back)).unwrap();
    let senses = |d: &Draft| -> Vec<bool> {
        d.edge(r)
            .unwrap()
            .fins()
            .map(|fin| fin.sense == Sense::Forward)
            .collect()
    };
    assert_eq!(senses(d), [false, true]);
    d.edit_face(f, |rec| {
        rec.loops[0]
            .uses
            .retain(|u| !(u.edge == r && u.sense == Sense::Reversed));
    })
    .unwrap();
    assert_eq!(senses(d), [true]);
    assert_eq!(d.edit_face(FaceId::from_raw(40), |_| ()), None);
}

#[test]
fn an_edit_then_nothing_is_the_edit() {
    for keep_left in [true, false] {
        let (_, d, _, _) = cut(keep_left);
        let (body, first) = done(d);
        let (after, next) = done(body.edit());
        assert!(next.is_empty());
        assert_eq!(
            first.clone().then(next, &after, |o| o),
            first,
            "keep_left {keep_left}"
        );
    }
}

#[test]
fn what_one_edit_makes_and_the_next_removes_is_in_neither() {
    let (s, d, [left, right], _) = cut(true);
    let (body, first) = done(d);
    let f = s.faces[0];
    assert_eq!(left, f);
    let mut d = body.edit();
    d.remove_face(right).unwrap();
    // A face the second edit makes from the first's new face stands for that face's origins.
    let g = d
        .add_face(FaceRecord::new(plane(1.0), [s.shell, s.shell], Vec::new()))
        .unwrap();
    d.derive(g, Origin::Face(right)).unwrap();
    let (after, next) = done(d);
    let both = first.then(next, &after, |o| o);
    assert!(both.faces.removed.is_empty());
    assert!(both.faces.created.iter().all(|(id, _)| *id != right));
    assert_eq!(both.faces.origins(g).unwrap().as_slice(), [Origin::Face(f)]);
    assert_eq!(both.faces.touch(f), Some(Touch::Boundary));
    // `f`'s pieces are itself and `g`, ordered as within one edit.
    let split = both.faces.split_of(f).unwrap();
    assert_eq!(split.pieces.len(), 2);
    assert!(split.pieces.contains(&f) && split.pieces.contains(&g));
}

/// One edit merges `f0` into `f1`; the next cuts `g` from `f1`. Walking the edits takes `f0`
/// to `f1` and then to both of `f1`'s pieces, so the composed `g` comes from `f0` as well as
/// `f1`, as it does when one edit merges and then cuts (`Log::resolve` reads a survivor as
/// itself and all it took in, the entities it absorbed among them).
#[test]
fn a_cut_from_an_earlier_merges_survivor_comes_from_what_it_absorbed() {
    let (mut s, _) = edit_of(2);
    let [f0, f1] = [s.faces[0], s.faces[1]];
    let shell = s.shell;
    assert!(s.draft.merge_face(f0, f1).is_some());
    let mut once = s.draft.clone();
    let (body, first) = done(s.draft);
    let cut = |d: &mut Draft| {
        let g = d
            .add_face(FaceRecord::new(plane(0.0), [shell, shell], Vec::new()))
            .unwrap();
        d.derive(g, Origin::Face(f1)).unwrap();
        g
    };
    let mut d = body.edit();
    let g = cut(&mut d);
    let (after, next) = done(d);
    let both = first.then(next, &after, |o| o);
    assert_eq!(
        both.faces.origins(g).unwrap().as_slice(),
        [Origin::Face(f0), Origin::Face(f1)]
    );
    // The same two edits made as one give the same changes.
    assert_eq!(cut(&mut once), g);
    let (_, once) = done(once);
    assert_eq!(both, once);
}

/// The index of the changes says of every entity what [`EntityChanges::kept`] does, in its order,
/// for a unit an entry, and ends at the entry its charge refuses.
#[test]
fn the_index_of_the_changes_says_what_kept_does() {
    let body = edit_of(7).1;
    let f: Vec<FaceId> = body.faces().map(Face::id).collect();
    let [a, b, c, d, e, g, h] = f[..] else {
        panic!("{f:?}")
    };
    let changes = EntityChanges {
        // `a` merged into a new face, `c` whose piece `b` took in, `h` gone for good
        removed: vec![a, c, h],
        merged: vec![Merge {
            survivor: b,
            absorbed: vec![d],
            taken: vec![Origin::Face(c), Origin::Face(e)],
        }],
        // `e` keeps its id on one piece, and `b` took another in
        split: vec![Split {
            from: e,
            pieces: vec![b, e, g],
        }],
        created: vec![
            (
                g,
                Origins::new(vec![Origin::Face(a), Origin::Face(d), Origin::Face(e)]),
            ),
            (h, Origins::new(vec![Origin::Offset(a.into())])),
        ],
        ..EntityChanges::default()
    };
    let read = |limit: usize| {
        let mut used = 0;
        let index = changes.kept_index(|n| {
            used += n;
            if used > limit { Err(used) } else { Ok(()) }
        });
        (index, used)
    };
    let (index, used) = read(usize::MAX);
    let index = index.unwrap();
    for &x in &f {
        assert_eq!(index.of(x).collect::<Vec<_>>(), changes.kept(x), "{x:?}");
    }
    assert_eq!(index.of(e).collect::<Vec<_>>(), [e, b, g]);
    assert_eq!(index.of(d).collect::<Vec<_>>(), [b, g]);
    assert_eq!(index.of(h).count(), 0);
    // Three removed, a merge of one with two taken, a split of three, three origins and one.
    assert_eq!(used, 3 + 4 + 4 + 4);
    for limit in 0..used {
        assert_eq!(read(limit).0.err(), Some(limit + 1));
    }
}

/// The index says of every face of every operand what [`EntityChanges::from_operand`] does, in its
/// order, and takes an operand's face for no other of the same number.
#[test]
fn the_index_of_the_changes_says_what_came_of_an_operand() {
    let body = edit_of(4).1;
    let f: Vec<FaceId> = body.faces().map(Face::id).collect();
    let [a, b, c, d] = f[..] else { panic!("{f:?}") };
    let [first, second] = [0, 1].map(Operand::from_raw);
    let of = |operand, id: FaceId| Origin::Operand(operand, id.into());
    let changes = EntityChanges {
        merged: vec![Merge {
            survivor: b,
            absorbed: vec![],
            taken: vec![of(second, a)],
        }],
        created: vec![
            (c, Origins::new(vec![of(first, a), of(second, a)])),
            (d, Origins::new(vec![Origin::Face(a), of(second, b)])),
        ],
        ..EntityChanges::default()
    };
    let index = changes.kept_index(|_| Ok::<_, ()>(())).unwrap();
    for operand in [first, second] {
        for &x in &f {
            let want: Vec<_> = changes.from_operand(operand, x).collect();
            assert_eq!(index.of_operand(operand, x).collect::<Vec<_>>(), want);
        }
    }
    assert_eq!(index.of_operand(first, a).collect::<Vec<_>>(), [c]);
    assert_eq!(index.of_operand(second, a).collect::<Vec<_>>(), [c, b]);
    assert_eq!(index.of_operand(second, b).collect::<Vec<_>>(), [d]);
    assert_eq!(index.of_operand(first, b).count(), 0);
}

/// [`Changes::map_operand_origins`] rewrites `created` and `merged.taken` across faces, edges
/// and vertices, enforces canonical `Origins` and `Merge::taken` invariants, drops empty merges,
/// clears `coincident`, and leaves `replaced`, `removed` and `split` untouched.
#[test]
fn map_operand_origins_rewrites_created_and_merged_taken_canonically() {
    let f0 = FaceId::from_raw(0);
    let f1 = FaceId::from_raw(1);
    let f2 = FaceId::from_raw(2);
    let f3 = FaceId::from_raw(3);
    let f4 = FaceId::from_raw(4);
    let e0 = EdgeId::from_raw(0);
    let e1 = EdgeId::from_raw(1);
    let e2 = EdgeId::from_raw(2);
    let v0 = VertexId::from_raw(0);
    let v1 = VertexId::from_raw(1);
    let op1 = Operand::from_raw(1);
    let op2 = Operand::from_raw(2);

    let mut changes = Changes {
        faces: EntityChanges {
            replaced: vec![(f0, Touch::Boundary)],
            created: vec![
                // Operand 1 maps to multiple unsorted origins + Free; Operand 2 maps to empty.
                (
                    f3,
                    Origins::new(vec![
                        Origin::Operand(op1, Entity::Face(f2)),
                        Origin::Face(f1),
                    ]),
                ),
                (
                    f4,
                    Origins::new(vec![Origin::Operand(op2, Entity::Face(f0))]),
                ),
            ],
            merged: vec![
                // Survivor absorbs f1 and took an operand origin that expands to survivor,
                // absorbed, Free, duplicate, and a new real origin f2.
                Merge {
                    survivor: f0,
                    absorbed: vec![f1],
                    taken: vec![Origin::Operand(op1, Entity::Face(f0))],
                },
                // Survivor with no absorbed faces whose only taken origin becomes Free -> dropped.
                Merge {
                    survivor: f2,
                    absorbed: Vec::new(),
                    taken: vec![Origin::Operand(op2, Entity::Face(f0))],
                },
                // Survivor with absorbed face whose taken origin becomes Free -> merge stays with empty taken.
                Merge {
                    survivor: f3,
                    absorbed: vec![f4],
                    taken: vec![Origin::Operand(op2, Entity::Face(f1))],
                },
            ],
            coincident: vec![Coincidence {
                operand: op1,
                entity: f0,
                onto: f1,
            }],
            removed: vec![f4],
            split: vec![Split {
                from: f0,
                pieces: vec![f0, f3],
            }],
        },
        edges: EntityChanges {
            created: vec![(
                e2,
                Origins::new(vec![Origin::Operand(op1, Entity::Edge(e0))]),
            )],
            merged: vec![Merge {
                survivor: e0,
                absorbed: Vec::new(),
                taken: vec![Origin::Operand(op1, Entity::Edge(e1))],
            }],
            coincident: vec![Coincidence {
                operand: op1,
                entity: e0,
                onto: e1,
            }],
            ..EntityChanges::default()
        },
        vertices: EntityChanges {
            merged: vec![Merge {
                survivor: v0,
                absorbed: Vec::new(),
                taken: vec![Origin::Operand(op1, Entity::Vertex(v1))],
            }],
            coincident: vec![Coincidence {
                operand: op1,
                entity: v0,
                onto: v1,
            }],
            ..EntityChanges::default()
        },
    };

    changes.map_operand_origins(|op, entity| match (op, entity) {
        (o, Entity::Face(f)) if o == op1 && f == f2 => {
            vec![
                Origin::Free,
                Origin::Face(f2),
                Origin::Face(f0),
                Origin::Face(f2),
            ]
        }
        (o, Entity::Face(f)) if o == op1 && f == f0 => {
            vec![
                Origin::Face(f2),
                Origin::Face(f0), // survivor: stripped from taken
                Origin::Face(f1), // absorbed: stripped from taken
                Origin::Free,     // Free: stripped from taken
                Origin::Face(f2), // duplicate: deduplicated
            ]
        }
        (o, Entity::Edge(e)) if o == op1 => vec![Origin::Offset(Entity::Edge(e))],
        (o, Entity::Vertex(v)) if o == op1 => vec![Origin::Vertex(v)],
        _ => Vec::new(),
    });

    // Created origins sorted, deduplicated, Free dropped beside real origins, empty -> [Free].
    assert_eq!(
        changes.faces.origins(f3).unwrap().as_slice(),
        [Origin::Face(f0), Origin::Face(f1), Origin::Face(f2)]
    );
    assert_eq!(
        changes.faces.origins(f4).unwrap().as_slice(),
        [Origin::Free]
    );
    assert_eq!(
        changes.edges.origins(e2).unwrap().as_slice(),
        [Origin::Offset(Entity::Edge(e0))]
    );

    // Merged taken rewritten across all three kinds; empty absorbed+taken merge dropped.
    assert_eq!(
        changes.faces.merged,
        vec![
            Merge {
                survivor: f0,
                absorbed: vec![f1],
                taken: vec![Origin::Face(f2)],
            },
            Merge {
                survivor: f3,
                absorbed: vec![f4],
                taken: Vec::new(),
            },
        ]
    );
    assert_eq!(
        changes.edges.merged,
        vec![Merge {
            survivor: e0,
            absorbed: Vec::new(),
            taken: vec![Origin::Offset(Entity::Edge(e1))],
        }]
    );
    assert_eq!(
        changes.vertices.merged,
        vec![Merge {
            survivor: v0,
            absorbed: Vec::new(),
            taken: vec![Origin::Vertex(v1)],
        }]
    );

    // Coincidences cleared; replaced, removed, and split preserved.
    assert!(changes.faces.coincident.is_empty());
    assert!(changes.edges.coincident.is_empty());
    assert!(changes.vertices.coincident.is_empty());
    assert_eq!(changes.faces.replaced, vec![(f0, Touch::Boundary)]);
    assert_eq!(changes.faces.removed, vec![f4]);
    assert_eq!(
        changes.faces.split,
        vec![Split {
            from: f0,
            pieces: vec![f0, f3],
        }]
    );

    // `kept` now resolves the remapped `taken` face `f2` to survivor `f0` and created `f3`.
    assert_eq!(changes.faces.kept(f2), vec![f2, f3, f0]);
}

/// [`Changes::map_origins`] transforms non-operand origins as well as operand origins.
#[test]
fn map_origins_transforms_all_origin_kinds() {
    let f0 = FaceId::from_raw(0);
    let f1 = FaceId::from_raw(1);
    let f2 = FaceId::from_raw(2);
    let mut changes = Changes {
        faces: EntityChanges {
            created: vec![(f2, Origins::new(vec![Origin::Face(f0)]))],
            merged: vec![Merge {
                survivor: f1,
                absorbed: Vec::new(),
                taken: vec![Origin::Face(f0)],
            }],
            ..EntityChanges::default()
        },
        ..Changes::default()
    };

    changes.map_origins(|o| match o {
        Origin::Face(f) if f == f0 => vec![Origin::Offset(Entity::Face(f0))],
        other => vec![other],
    });

    assert_eq!(
        changes.faces.origins(f2).unwrap().as_slice(),
        [Origin::Offset(Entity::Face(f0))]
    );
    assert_eq!(
        changes.faces.merged,
        vec![Merge {
            survivor: f1,
            absorbed: Vec::new(),
            taken: vec![Origin::Offset(Entity::Face(f0))],
        }]
    );
}

/// What a survivor took in is held against what it absorbed in one pass: 10,000 absorbed faces and
/// 10,000 edges taken, the last absorbed face taken too, and the offset of an absorbed face, which
/// is not that face.
#[test]
fn mapped_origins_leave_out_what_was_absorbed() {
    let absorbed: Vec<FaceId> = (1..=10_000).map(FaceId::from_raw).collect();
    let last = Origin::Face(FaceId::from_raw(10_000));
    let offset = Origin::Offset(Entity::Face(FaceId::from_raw(10_000)));
    let edges: Vec<Origin> = (0..10_000)
        .map(|k| Origin::Edge(EdgeId::from_raw(k)))
        .collect();
    let mut faces = EntityChanges {
        merged: vec![Merge {
            survivor: FaceId::from_raw(0),
            absorbed: absorbed.clone(),
            taken: edges.iter().copied().chain([offset]).collect(),
        }],
        ..EntityChanges::default()
    };
    // the first edge stands for the last face too
    faces.map_origins(|o| {
        if o == edges[0] {
            vec![last, o]
        } else {
            vec![o]
        }
    });
    let mut want: Vec<Origin> = edges.iter().copied().chain([offset]).collect();
    want.sort_unstable();
    assert_eq!(faces.merged[0].taken, want);
    assert_eq!(faces.merged[0].absorbed, absorbed);
}

/// [`leave_out`] compares at most as often as the two lists are long together.
#[test]
fn leaving_out_is_one_pass() {
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
    struct Counted<'a>(u32, &'a AtomicUsize);
    impl PartialEq for Counted<'_> {
        fn eq(&self, other: &Self) -> bool {
            self.cmp(other).is_eq()
        }
    }
    impl Eq for Counted<'_> {}
    impl Ord for Counted<'_> {
        fn cmp(&self, other: &Self) -> std::cmp::Ordering {
            self.1.fetch_add(1, Relaxed);
            self.0.cmp(&other.0)
        }
    }
    impl PartialOrd for Counted<'_> {
        fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(other))
        }
    }
    let n = 10_000;
    // all below, all above, one of two at each place, and only the last one met
    for (from, step) in [(0, 1), (2 * n, 1), (0, 2), (n - 1, 1)] {
        let count = AtomicUsize::new(0);
        let mut list: Vec<_> = (n..2 * n).map(|k| Counted(k, &count)).collect();
        let out: Vec<u32> = (0..n).map(|k| from + k * step).collect();
        leave_out(&mut list, out.iter().map(|&k| Counted(k, &count)));
        assert!(
            count.load(Relaxed) <= 20_000,
            "{from} {step}: {}",
            count.load(Relaxed)
        );
        let left: Vec<u32> = list.iter().map(|c| c.0).collect();
        let want: Vec<u32> = (n..2 * n)
            .filter(|k| out.binary_search(k).is_err())
            .collect();
        assert_eq!(left, want, "{from} {step}");
    }
}

/// `then_by` on `grant` units, stopped at its payment `stop` where one is given: the changes, or which of the two
/// ended it, with the units and the payments made.
fn paid_then(
    [first, next]: [&Changes; 2],
    body: &Brep,
    grant: usize,
    stop: Option<usize>,
) -> (Result<Changes, &'static str>, usize, usize) {
    let (mut used, mut times) = (0, 0);
    let got = first.clone().then_by(
        next.clone(),
        body,
        |o| o,
        |n| {
            assert!(n <= 1024, "{n} on one payment");
            if stop == Some(times) {
                return Err("stopped");
            }
            times += 1;
            used += n;
            if used > grant { Err("spent") } else { Ok(()) }
        },
    );
    (got, used, times)
}

/// What composing `both` costs: it gives what [`Changes::then`] does, and one unit short, or stopped at any
/// payment, it ends there.
fn price(both: [&Changes; 2], body: &Brep) -> usize {
    let (got, used, times) = paid_then(both, body, usize::MAX, None);
    let [first, next] = both.map(Clone::clone);
    assert_eq!(got.unwrap(), first.then(next, body, |o| o));
    assert!(paid_then(both, body, used, None).0.is_ok());
    if used > 0 {
        assert_eq!(paid_then(both, body, used - 1, None).0, Err("spent"));
    }
    // each of the first and the last, and some between
    let every = (times / 50).max(1);
    for k in (0..times).filter(|k| k % every == 0 || k + 10 > times) {
        assert_eq!(paid_then(both, body, usize::MAX, Some(k)).0, Err("stopped"));
    }
    used
}

/// A piece cut from a face of many edges, then an edit of nothing: the two pieces are put in order by all that
/// bounds them, so the price grows by a use and its edge for each edge more, though no edit names one.
#[test]
fn composing_is_paid_for_by_the_unchanged_boundary_it_reads() {
    let of = |n: usize| {
        let mut s = strip(n);
        let d = &mut s.draft;
        let uses = |d: &Draft| {
            (s.bottom.iter())
                .map(|&e| use_of(d, e, Sense::Forward))
                .collect()
        };
        let lp = LoopRecord::new(uses(d));
        let face = d
            .add_face(FaceRecord::new(plane(0.0), [s.shell, s.shell], vec![lp]))
            .unwrap();
        let (body, _) = done(s.draft);
        let mut d = body.edit();
        let piece = d
            .add_face(FaceRecord::new(plane(1.0), [s.shell, s.shell], Vec::new()))
            .unwrap();
        d.derive(piece, Origin::Face(face)).unwrap();
        let (body, first) = done(d);
        assert_eq!(first.faces.split.len(), 1);
        let (after, next) = done(body.edit());
        price([&first, &next], &after)
    };
    let [few, some, many] = [4, 40, 400].map(of);
    assert_eq!((some - few, many - some), (2 * 36, 2 * 360));
}

/// One face the first edit makes of `n`, and `n` the next makes of that one: `n * n` origins come out, and each
/// is paid for.
#[test]
fn composing_is_paid_for_by_every_origin_as_often_as_it_is_named() {
    for n in [8, 64, 256] {
        let (s, _) = edit_of(1);
        let id = FaceId::from_raw;
        let mut first = Changes::default();
        let from = (0..n).map(|k| Origin::Face(id(k))).collect();
        first.faces.created.push((id(1000), Origins::new(from)));
        let mut next = Changes::default();
        next.faces.created = (0..n)
            .map(|k| (id(2000 + k), Origins::new(vec![Origin::Face(id(1000))])))
            .collect();
        next.faces.removed.push(id(1000));
        let (body, _) = done(s.draft);
        let used = price([&first, &next], &body);
        let both = first.then(next, &body, |o| o);
        let out: usize = (both.faces.created.iter())
            .map(|(_, os)| os.as_slice().len())
            .sum();
        assert_eq!(out, (n * n) as usize);
        assert!(used >= out, "{used} for {out}");
    }
}

/// Entries that add nothing to what comes out are paid for as they are passed: a second edit's replacements of
/// the first's own creations, each on a payment of its own, a stop in the middle of them heard; and the first's
/// merges into survivors the second removes.
#[test]
fn composing_is_paid_for_by_the_entries_it_skips() {
    let (s, _) = edit_of(1);
    let (body, _) = done(s.draft);
    let id = |k: usize| FaceId::from_raw(u32::try_from(k).unwrap());
    let n = 8192;
    let mut first = Changes::default();
    first.faces.created = (0..n)
        .map(|k| (id(1000 + k), Origins::new(vec![Origin::Free])))
        .collect();
    let run = |skipped: usize, stop: Option<usize>| {
        let mut next = Changes::default();
        next.faces.replaced = (0..skipped)
            .map(|k| (id(1000 + k), Touch::Boundary))
            .collect();
        paid_then([&first, &next], &body, usize::MAX, stop)
    };
    let (none, used, times) = run(0, None);
    for skipped in [1, 6, n] {
        let (got, more, calls) = run(skipped, None);
        assert_eq!(got, none, "{skipped}");
        assert_eq!((more - used, calls - times), (skipped, skipped));
    }
    // after them come the creations once more, an entry and an origin each, and little else
    let (_, all, calls) = run(n, None);
    let within = calls - 2 * n - n / 2;
    let (got, spent, _) = run(n, Some(within));
    assert_eq!(got, Err("stopped"));
    assert!(
        spent < all - 2 * n && spent > all - 3 * n,
        "{spent} of {all}"
    );

    let merges = |n: usize| {
        let (mut first, mut next) = (Changes::default(), Changes::default());
        first.faces.merged = (0..n)
            .map(|k| Merge {
                survivor: id(1000 + k),
                absorbed: vec![id(20_000 + k)],
                taken: Vec::new(),
            })
            .collect();
        next.faces.removed = (0..n).map(|k| id(1000 + k)).collect();
        price([&first, &next], &body)
    };
    // the merge three times, what it absorbed twice, the removal; both faces three times on their way out
    assert_eq!(merges(300) - merges(100), 200 * 12);
}

/// Two edits joined through a Boolean pay for it: what [`Changes::reunite`] gives, on the exact price and
/// on no less, stopped at any payment, and for every coincidence and every origin it names.
#[test]
fn reuniting_is_paid_for_by_all_that_comes_from_the_other_edit() {
    let id = FaceId::from_raw;
    let of = |n: u32| {
        let (body, _) = done(edit_of(1).0.draft);
        // the other edit made one face of `n`; the Boolean lays that one on a face it made, on the survivor
        // of a merge, on one it took away and on `n` it left alone, and `n` faces more on the first of these
        let mut other = Changes::default();
        let from = (0..n).map(|k| Origin::Face(id(10_000 + k))).collect();
        other.faces.created.push((id(50_000), Origins::new(from)));
        let mut first = Changes::default();
        first.faces.removed.push(id(9_000));
        let mut boolean = Changes::default();
        let new = Origins::new(vec![Origin::Face(id(1))]);
        boolean.faces.created.push((id(40_000), new));
        boolean.faces.removed.push(id(2));
        boolean.faces.merged.push(Merge {
            survivor: id(3),
            absorbed: vec![id(4)],
            taken: Vec::new(),
        });
        let on = |onto: u32, face: u32| Coincidence {
            onto: id(onto),
            operand: Operand::from_raw(1),
            entity: id(face),
        };
        let mut lie = vec![on(40_000, 50_000), on(3, 50_000), on(2, 50_000)];
        lie.extend((0..n).map(|k| on(100 + k, 50_000)));
        lie.extend((0..n).map(|k| on(40_000, 20_000 + k)));
        boolean.faces.coincident = lie;
        let run = |grant: usize, stop: Option<usize>| {
            let (mut used, mut times) = (0, 0);
            let got = first
                .clone()
                .reunite_by(&other, boolean.clone(), &body, |k| {
                    assert!(k <= 1024, "{k} on one payment");
                    if stop == Some(times) {
                        return Err("stopped");
                    }
                    times += 1;
                    used += k;
                    if used > grant { Err("spent") } else { Ok(()) }
                });
            (got, used, times)
        };
        let (got, used, times) = run(usize::MAX, None);
        let got = got.unwrap();
        assert_eq!(got, first.clone().reunite(&other, boolean.clone(), &body));
        assert!(run(used, None).0.is_ok());
        assert_eq!(run(used - 1, None).0, Err("spent"));
        for k in 0..times {
            assert_eq!(run(usize::MAX, Some(k)).0, Err("stopped"));
        }
        // the new face has the `n` origins and the `n` faces, the merge and each other survivor the `n`
        let made = got.faces.created.iter().find(|(f, _)| *f == id(40_000));
        assert_eq!(made.unwrap().1.as_slice().len(), 2 * n as usize + 1);
        let taken = got.faces.merged.iter().map(|m| m.taken.len());
        let taken: usize = taken.sum();
        assert_eq!(taken, (n * (n + 1)) as usize);
        assert_eq!(got.faces.merged.len(), n as usize + 1);
        (used, taken + 2 * n as usize)
    };
    for n in [1, 8, 40] {
        let (used, named) = of(n);
        assert!(used >= named, "{used} for {named}");
    }
}
