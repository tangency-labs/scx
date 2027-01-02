// Written for solidcorex. Apache-2.0.
//! Straight edges of no length, left out of their loops (the pin's `Builder::line_of_no_length`
//! and `Builder::bound`, SolidCraft #31758).
//!
//! Some writers leave an `EDGE_CURVE` on a `LINE` that starts and ends at one point: on one
//! `VERTEX_POINT`, or on two written at the same coordinates. A line meets a point once, so the
//! edge has no length whatever its line is, and the loop is the one without it. On a circle or
//! a closed spline the same two ends are a full turn, which stays the edge it is.
//!
//! Only an edge its loops run on without is left out: in each of them the use before it ends
//! at the vertex where the use after it starts, and the edge is at that point. Otherwise a vertex is written wrong, not an edge too many, and
//! the edge stays for the build to refuse by its name
//! ([`BuildError::Degenerate`](crate::import::BuildError::Degenerate)). The pin leaves out only
//! an edge between two `VERTEX_POINT`s and refuses one on a single vertex.
//!
//! It comes after the faces the build leaves out as too narrow ([`super::slivers`]), and looks
//! only at what they leave: such an edge may be a side of one, and goes with it. That holds also
//! where the loop of another face does not run on without the edge: the body is whole without
//! both, and the edge is noted beside the face.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::part42::read::MAX_GEOM_DEPTH;
use scx_p21::{Exchange, Param};

use super::{Reading, each_edge_loop};
use crate::ImportedBody;
use crate::import::Note;

/// Whether the `EDGE_CURVE` `edge` lies on a `LINE`, bare or as the 3D curve of a surface curve
/// or the basis of a trimmed one, under as many of them as the reader follows
/// ([`MAX_GEOM_DEPTH`]; a reference that leads back to itself ends there). Read from the
/// entities' names alone: the direction of a line under an edge of no length is often none.
pub(super) fn on_line(ex: &Exchange, edge: u64) -> bool {
    let curve = |id: u64, record: &str, at: usize| -> Option<u64> {
        ex.get(id)?.record(record)?.get(at)?.as_ref_id()
    };
    let mut at = curve(edge, "EDGE_CURVE", 3);
    for _ in 0..=MAX_GEOM_DEPTH {
        let Some(id) = at else { return false };
        let Some(e) = ex.get(id) else { return false };
        if e.record("LINE").is_some() {
            return true;
        }
        at = [
            "SURFACE_CURVE",
            "SEAM_CURVE",
            "INTERSECTION_CURVE",
            "BOUNDED_SURFACE_CURVE",
            "TRIMMED_CURVE",
        ]
        .into_iter()
        .filter_map(|name| e.record(name))
        // The wrapped curve is the first reference of its record, after the name where the
        // record has one (a part of a complex instance has none).
        .find_map(|p| p.iter().take(2).find_map(Param::as_ref_id));
    }
    false
}

/// Adds `face` to the faces that hold an edge, of which two are kept. That says whether there is
/// one and whether there is one beside any given face, and a file may bound any number of faces
/// by one loop.
fn hold(faces: &mut BTreeSet<u64>, face: u64) {
    if faces.len() < 2 {
        faces.insert(face);
    }
}

impl Reading<'_> {
    /// The edges of no length ([`Joins::no_length`](super::Joins)) that a loop of `body` still
    /// uses, each with two at most ([`hold`]) of the faces whose loops do not run on without it:
    /// the use before it does not end at the vertex the use after it starts at, or the edge is
    /// not at that point. A use without an orientation is one of these wherever it stands: the
    /// build reads no orientation of an edge left out, and would not refuse it. The loops are
    /// taken as the build reads them, without the faces and edges left out so far.
    pub(super) fn left_by_loops(&self, body: &ImportedBody) -> BTreeMap<u64, BTreeSet<u64>> {
        let joins = &self.joins;
        let gone = |e: &u64| joins.collapsed.contains(e) || joins.cut.contains(e);
        let none: BTreeSet<u64> = (joins.no_length.iter().copied())
            .filter(|e| !gone(e))
            .collect();
        let mut held: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
        if none.is_empty() {
            return held;
        }
        // What a loop holds back is the same for each face it bounds, and two are kept: a loop
        // is read for two faces at most.
        let mut read: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
        let wanted = |face, l| {
            let faces = read.entry(l).or_default();
            !joins.dropped.contains(&face) && faces.len() < 2 && faces.insert(face)
        };
        each_edge_loop(self.ex, body, wanted, |face, lp| {
            if !lp.iter().any(|(e, _)| none.contains(e)) {
                return;
            }
            // The loop as the build reads it.
            let lp: Vec<(u64, Option<bool>)> = lp
                .iter()
                .map(|&(e, way)| {
                    let (e, against) = joins.edge(e);
                    (e, way.map(|forward| forward != against))
                })
                .filter(|(e, _)| !gone(e))
                .collect();
            for (e, way) in lp.iter().filter(|(e, _)| none.contains(e)) {
                let wrong = held.entry(*e).or_default();
                if way.is_none() {
                    hold(wrong, face);
                }
            }
            // Each run of such edges, between the uses either side of it, round the loop's end.
            let Some(first) = lp.iter().position(|(e, _)| !none.contains(e)) else {
                // A loop of nothing else is refused by the build.
                return;
            };
            let mut before = None;
            let mut run: Vec<u64> = Vec::new();
            for &(e, way) in lp.iter().cycle().skip(first).take(lp.len() + 1) {
                if none.contains(&e) {
                    run.push(e);
                    continue;
                }
                let [start, end] = match self.ends_of(e).zip(way) {
                    Some(([a, z], true)) => [Some(a), Some(z)],
                    Some(([a, z], false)) => [Some(z), Some(a)],
                    None => [None, None],
                };
                // The edge's own vertex may be a second one written at the corner's point.
                let met = |x: &u64| {
                    let at = |v: u64| before == Some(v) || self.same_point(before, v);
                    before == start && self.ends_of(*x).is_some_and(|[v, _]| at(v))
                };
                for x in run.drain(..).filter(|x| !met(x)) {
                    hold(held.entry(x).or_default(), face);
                }
                before = end;
            }
        });
        held
    }

    /// Whether the file writes the vertices `a` and `b` at one point (their coordinates equal).
    fn same_point(&self, a: Option<u64>, b: u64) -> bool {
        let at = |v: u64| self.vertex_at(v);
        a.and_then(at).is_some_and(|p| at(b) == Some(p))
    }

    /// Leaves out each `EDGE_CURVE` of no length on a `LINE` ([`Joins::no_length`](super::Joins))
    /// that `body` still uses and every loop using it runs on without
    /// ([`Self::left_by_loops`]), each noted ([`Note::EdgeCollapsed`]). A body with none left is
    /// as it was.
    pub(super) fn no_length(&mut self, body: &ImportedBody) {
        let left: Vec<(u64, [u64; 2])> = (self.left_by_loops(body).into_iter())
            .filter(|(_, wrong)| wrong.is_empty())
            .filter_map(|(e, _)| Some((e, self.file_ends(e)?)))
            .collect();
        if left.is_empty() {
            return;
        }
        self.joins.collapsed.extend(left.iter().map(|(e, _)| *e));
        // One between two vertices at one point was read as closed on its one vertex.
        let collapsed = &self.joins.collapsed;
        self.joins
            .notes
            .retain(|n| !matches!(n, Note::EndsJoined { edge, .. } if collapsed.contains(edge)));
        self.joins.notes.extend(
            (left.into_iter()).map(|(edge, vertices)| Note::EdgeCollapsed { edge, vertices }),
        );
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use scx_brep::Document;
    use scx_p21::part42::read::Reader;

    use super::super::{Assembler, Joins, ReadOptions};
    use super::*;
    use crate::read::read;

    /// Writes one entity into `s` and gives its id.
    fn add(s: &mut String, n: &mut u64, entity: &str) -> u64 {
        *n += 1;
        writeln!(s, "#{n}={entity};").unwrap();
        *n
    }

    /// `faces` faces on one plane, all bounded by one `EDGE_LOOP`: the three sides of a
    /// triangle, then `still` edges on `LINE`s from a corner to itself, each used `way`. The
    /// corner is the one the loop is back at after the sides or, where not `met`, the next one.
    fn one_loop(faces: usize, still: usize, way: &str, met: bool) -> (Exchange, Vec<u64>) {
        let (mut s, mut n) = (String::new(), 0);
        let mut w = |entity: String| add(&mut s, &mut n, &entity);
        let list = |ids: &[u64]| {
            let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
            ids.join(",")
        };
        let points =
            ["0.,0.,0.", "9.,0.,0.", "0.,9.,0."].map(|p| w(format!("CARTESIAN_POINT('',({p}))")));
        let vertices = points.map(|p| w(format!("VERTEX_POINT('',#{p})")));
        let mut edge = |from: usize, to: usize, along: &str| {
            let d = w(format!("DIRECTION('',({along}))"));
            let v = w(format!("VECTOR('',#{d},1.)"));
            let line = w(format!("LINE('',#{},#{v})", points[from]));
            let (from, to) = (vertices[from], vertices[to]);
            w(format!("EDGE_CURVE('',#{from},#{to},#{line},.T.)"))
        };
        let sides = [(0, 1, "1.,0.,0."), (1, 2, "-1.,1.,0."), (2, 0, "0.,-1.,0.")]
            .map(|(from, to, along)| edge(from, to, along));
        let at = usize::from(!met);
        let extra: Vec<u64> = (0..still).map(|_| edge(at, at, "1.,0.,0.")).collect();
        let uses: Vec<u64> = (sides.iter().map(|e| (e, ".T.")))
            .chain(extra.iter().map(|e| (e, way)))
            .map(|(e, way)| w(format!("ORIENTED_EDGE('',*,*,#{e},{way})")))
            .collect();
        let shared = w(format!("EDGE_LOOP('',({}))", list(&uses)));
        let [z, x] = ["0.,0.,1.", "1.,0.,0."].map(|d| w(format!("DIRECTION('',({d}))")));
        let place = w(format!("AXIS2_PLACEMENT_3D('',#{},#{z},#{x})", points[0]));
        let plane = w(format!("PLANE('',#{place})"));
        let made: Vec<u64> = (0..faces)
            .map(|_| {
                let bound = w(format!("FACE_OUTER_BOUND('',#{shared},.T.)"));
                w(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
            })
            .collect();
        let shell = w(format!("OPEN_SHELL('',({}))", list(&made)));
        let model = w(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        let mm = w("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
        let rad = w("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
        let context = w(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))\
             REPRESENTATION_CONTEXT('',''))"
        ));
        w(format!("SHAPE_REPRESENTATION('',(#{model}),#{context})"));
        let text = format!(
            "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
             FILE_NAME('t','',(''),(''),'','','');\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{s}ENDSEC;\nEND-ISO-10303-21;\n"
        );
        (scx_p21::parse(&text).unwrap().exchange, extra)
    }

    /// What [`Reading::left_by_loops`] says of the one body of `ex` with the edges `still` and
    /// its first `dropped` faces left out.
    fn left(ex: &Exchange, still: &[u64], dropped: usize) -> BTreeMap<u64, BTreeSet<u64>> {
        let imported = read(ex, &ReadOptions::default()).unwrap();
        let body = &imported.bodies[0];
        let doc = Document::default();
        let context = &body.context;
        let reading = Reading {
            ex,
            body,
            curveless: None,
            owed: Vec::new(),
            reader: Reader::new(ex, context.units),
            locals: crate::geom::refined::Locals::default(),
            asm: Assembler::new(
                &doc,
                body.kind,
                context.uncertainty,
                body.proved_to,
                Vec::new(),
                None,
            ),
            joins: Joins {
                no_length: still.iter().copied().collect(),
                dropped: (body.shells[0].faces.iter().take(dropped))
                    .map(|f| f.entity)
                    .collect(),
                ..Joins::default()
            },
            left: BTreeSet::new(),
            poly_sides: BTreeMap::new(),
            next_side: 0,
            short_side: f64::INFINITY,
            by_0_8: None,
        };
        reading.left_by_loops(body)
    }

    /// A file may bound any number of faces by one loop. An edge of no length its loop does not
    /// run on without, or uses with no orientation, is kept with two of those faces at most,
    /// which is all that is asked: whether there is one, and whether there is one beside a given
    /// face.
    #[test]
    fn a_loop_many_faces_share_is_kept_with_two_of_them() {
        for (way, met, held) in [
            (".T.", true, false),
            (".T.", false, true),
            ("$", true, true),
            ("$", false, true),
        ] {
            for faces in [1, 2, 3, 50] {
                let (ex, still) = one_loop(faces, 20, way, met);
                let left = left(&ex, &still, 0);
                let what = format!("{faces} faces, used {way}, at its corner {met}");
                assert!(left.keys().eq(&still), "{what}: {left:?}");
                let want = if held { faces.min(2) } else { 0 };
                let kept: Vec<usize> = left.values().map(BTreeSet::len).collect();
                assert_eq!(kept, [want; 20], "{what}");
            }
        }
    }

    /// A loop whose first face is left out still bounds the others: its edges of no length are
    /// found by them, and by no face once all are left out.
    #[test]
    fn a_loop_is_asked_of_the_faces_that_stay() {
        let (ex, still) = one_loop(3, 2, ".T.", false);
        for (dropped, faces) in [(0, 2), (1, 2), (2, 1)] {
            let left = left(&ex, &still, dropped);
            assert!(left.keys().eq(&still), "{dropped} left out: {left:?}");
            assert!(left.values().all(|f| f.len() == faces), "{left:?}");
        }
        assert!(left(&ex, &still, 3).is_empty());
    }
}
