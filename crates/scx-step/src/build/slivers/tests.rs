// Written for solidcorex. Apache-2.0.
//! The faces and loops of a body held once each, and what the sliver and lens searches ask of
//! them, against the plain walk over every face's own copy; and the work and storage, counted.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_base::hash::Rng;
use scx_num::budget::Stop;
use scx_p21::Exchange;

use super::{FileFaces, Left, Sets, Use, file_faces, made_one};
use crate::{ImportedBody, ReadOptions};

const VERTEX: u64 = 1_000_000;
const EDGE: u64 = 2_000_000;
const LOOP: u64 = 3_000_000;
const FACE: u64 = 4_000_000;
/// Each edge's two `ORIENTED_EDGE`s, against it and along it.
const USE: u64 = 5_000_000;
/// Each loop's `FACE_BOUND`.
const BOUND: u64 = 6_000_000;

/// A sheet body as a file writes it: each edge's two vertices, each loop's uses of the edges,
/// each face's loops, and the shell's list of faces, all by place.
#[derive(Default)]
struct Sheet {
    edges: Vec<[u64; 2]>,
    loops: Vec<Vec<(u64, bool)>>,
    faces: Vec<Vec<u64>>,
    listed: Vec<u64>,
}

impl Sheet {
    fn read(&self) -> (Exchange, ImportedBody) {
        let list = |ids: Vec<u64>| {
            let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
            format!("({})", ids.join(","))
        };
        let mut s = String::from(
            "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=DIRECTION('',(0.,0.,1.));\n\
             #3=DIRECTION('',(1.,0.,0.));\n#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);\n\
             #5=PLANE('',#4);\n#6=VECTOR('',#3,1.);\n#7=LINE('',#1,#6);\n",
        );
        let vertices: BTreeSet<u64> = self.edges.iter().flatten().copied().collect();
        for v in vertices {
            let _ = writeln!(s, "#{}=VERTEX_POINT('',#1);", VERTEX + v);
        }
        for (k, [a, z]) in (0..).zip(&self.edges) {
            let (e, a, z) = (EDGE + k, VERTEX + a, VERTEX + z);
            let _ = writeln!(s, "#{e}=EDGE_CURVE('',#{a},#{z},#7,.T.);");
            let _ = writeln!(s, "#{}=ORIENTED_EDGE('',*,*,#{e},.F.);", USE + 2 * k);
            let _ = writeln!(s, "#{}=ORIENTED_EDGE('',*,*,#{e},.T.);", USE + 2 * k + 1);
        }
        for (k, uses) in (0..).zip(&self.loops) {
            let l = LOOP + k;
            let uses = uses.iter().map(|&(e, f)| USE + 2 * e + u64::from(f));
            let _ = writeln!(s, "#{l}=EDGE_LOOP('',{});", list(uses.collect()));
            let _ = writeln!(s, "#{}=FACE_BOUND('',#{l},.T.);", BOUND + k);
        }
        for (f, loops) in (FACE..).zip(&self.faces) {
            let bounds = list(loops.iter().map(|l| BOUND + l).collect());
            let _ = writeln!(s, "#{f}=ADVANCED_FACE('',{bounds},#5,.T.);");
        }
        let faces = list(self.listed.iter().map(|f| FACE + f).collect());
        let text = format!(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{s}\
             #10=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
             #11=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
             #12=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#10,#11))\
             REPRESENTATION_CONTEXT('',''));\n\
             #13=OPEN_SHELL('',{faces});\n#14=SHELL_BASED_SURFACE_MODEL('',(#13));\n\
             #15=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#14),#12);\n\
             ENDSEC;\nEND-ISO-10303-21;\n"
        );
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let mut read = crate::read(&ex, &ReadOptions::default()).unwrap();
        assert_eq!(read.skipped, []);
        (ex, read.bodies.remove(0))
    }

    /// The faces as the body lists them, each with a copy of its own of every loop.
    fn plain(&self) -> Vec<(u64, Vec<Vec<Use>>)> {
        let copy = |l: &u64| -> Vec<Use> {
            let uses = self.loops[*l as usize].iter();
            uses.map(|&(e, f)| (EDGE + e, f)).collect()
        };
        (self.listed.iter())
            .map(|&f| (FACE + f, self.faces[f as usize].iter().map(copy).collect()))
            .collect()
    }
}

/// How many uses `faces` holds, in its loops and in its index.
fn held(faces: &FileFaces) -> usize {
    faces.loops.iter().map(|l| l.uses.len()).sum::<usize>() + faces.by_edge.len()
}

/// Many faces on one loop, one face with one bound many times over, and one face listed many
/// times, each of which a file states in a few bytes a time: the loop's uses are held once (and
/// once in the index), not once a face. A copy a face held 250,000.
#[test]
fn a_loop_is_held_once_however_many_faces_it_bounds() {
    const N: u64 = 500;
    let ring = Sheet {
        edges: (0..N).map(|i| [i, (i + 1) % N]).collect(),
        loops: vec![(0..N).map(|e| (e, true)).collect()],
        ..Sheet::default()
    };
    let shared = Sheet {
        faces: vec![vec![0]; N as usize],
        listed: (0..N).collect(),
        ..ring
    };
    let bounds = Sheet {
        faces: vec![vec![0; N as usize]],
        listed: vec![0],
        edges: shared.edges.clone(),
        loops: shared.loops.clone(),
    };
    let listed = Sheet {
        faces: vec![vec![0]],
        listed: vec![0; N as usize],
        edges: shared.edges.clone(),
        loops: shared.loops.clone(),
    };
    for sheet in [shared, bounds, listed] {
        let copies: usize = (sheet.plain().iter())
            .map(|(_, loops)| loops.iter().map(Vec::len).sum::<usize>())
            .sum();
        assert_eq!(copies, 250_000);
        let (ex, body) = sheet.read();
        let faces = file_faces(&ex, &body);
        assert_eq!(held(&faces), 1000);
        assert_eq!(faces.listed.len(), sheet.listed.len());
        assert_eq!(faces.loops[0].bounds, 500);
        // No face of a loop other bounds share is searched for pairs.
        assert!(faces.faces.iter().all(|f| faces.only_loop(f).is_none()));
    }
}

/// A random sheet of few edges and vertices, so that uses, loops, faces and listings repeat: a
/// face on each loop, some on one more, and now and then a face listed again.
fn random(rng: &mut Rng) -> Sheet {
    let mut below = |n: u64| rng.next_u64() % n;
    let (edges, loops) = (1 + below(9), 1 + below(6));
    Sheet {
        edges: (0..edges).map(|_| [below(5), below(5)]).collect(),
        loops: (0..loops)
            .map(|_| {
                (0..below(5))
                    .map(|_| (below(edges), below(2) == 0))
                    .collect()
            })
            .collect(),
        faces: (0..loops)
            .map(|l| match below(4) {
                0 => vec![l, below(loops)],
                _ => vec![l],
            })
            .collect(),
        listed: (0..loops)
            .chain((0..below(2)).map(|_| below(loops)))
            .collect(),
    }
}

/// Over seeded sheets, what the searches ask of the faces is what the walk over every face's own
/// copy of its loops answers: the loops themselves, the body's edges, how often an edge is used,
/// and the face across it.
#[test]
fn the_faces_answer_as_the_walk_over_their_copies() {
    let mut rng = Rng::new(0x51f7);
    let (mut across, mut shared) = (0, 0);
    for _ in 0..3000 {
        let sheet = random(&mut rng);
        let plain = sheet.plain();
        let (ex, body) = sheet.read();
        let faces = file_faces(&ex, &body);

        let mut uses: BTreeMap<u64, usize> = BTreeMap::new();
        for u in plain.iter().flat_map(|(_, loops)| loops.iter().flatten()) {
            *uses.entry(u.0).or_default() += 1;
        }
        assert_eq!(faces.listed.len(), plain.len());
        // The body's edges, each where a face first uses it.
        let mut seen = BTreeSet::new();
        let used = plain.iter().flat_map(|(_, loops)| loops.iter().flatten());
        let firsts: Vec<u64> = used.map(|u| u.0).filter(|e| seen.insert(*e)).collect();
        let edges = super::super::body_edges(&ex, &body);
        assert_eq!(edges.iter().map(|e| e.0).collect::<Vec<_>>(), firsts);
        for (k, (&at, (entity, loops))) in faces.listed.iter().zip(&plain).enumerate() {
            let face = &faces.faces[at];
            assert_eq!(face.entity, *entity);
            let own = face.loops.iter().map(|&l| &faces.loops[l].uses);
            assert!(own.eq(loops));
            // The face the walk finds across `e`: the first other one that uses it.
            let bounding = |e: u64| {
                plain
                    .iter()
                    .enumerate()
                    .position(|(g, (_, loops))| g != k && loops.iter().flatten().any(|u| u.0 == e))
            };
            let [es] = loops.as_slice() else {
                assert!(faces.only_loop(face).is_none());
                continue;
            };
            let twice = |e: u64| uses.get(&e) == Some(&2);
            let only = faces.only_loop(face);
            if only.is_none_or(|(l, _)| faces.loops[l].bounds > 1) {
                // A loop another bound shares: no two of its edges part two faces from this one,
                // and its edges alone are another face's whole loop.
                shared += 1;
                for (a, _) in es.iter().filter(|(e, _)| twice(*e)) {
                    for (b, _) in es.iter().filter(|(e, _)| twice(*e)) {
                        assert_eq!(bounding(*a), bounding(*b));
                    }
                }
                assert!(
                    plain
                        .iter()
                        .enumerate()
                        .any(|(g, (_, o))| g != k && o.contains(es))
                );
            }
            let Some((l, found)) = only else {
                // Bounds more than two: a use of each at every one.
                assert!(es.iter().all(|(e, _)| uses[e] > 2));
                continue;
            };
            assert_eq!(found, es.as_slice());
            for &(e, _) in es {
                assert_eq!(faces.used_twice(e), twice(e));
                // Where one loop is both bounds, no face is across.
                let parted = twice(e) && faces.loops[l].bounds == 1;
                assert_eq!(faces.twice(e).is_some(), parted);
                let Some(other) = faces.across(e, l) else {
                    continue;
                };
                across += usize::from(other != at);
                // The face itself where no other one uses the edge.
                assert_eq!(faces.faces[other].entity, plain[bounding(e).unwrap_or(k)].0);
            }
        }
    }
    assert!(
        across > 300 && shared > 300,
        "{across} across, {shared} shared"
    );
}

/// Over seeded sheets and a run of random collapses on each, whether one more breaks the body is
/// what a walk over all its edges says.
#[test]
fn what_is_left_answers_as_the_walk_over_the_body() {
    let mut rng = Rng::new(0x1ef7);
    let mut said = [0, 0];
    for _ in 0..3000 {
        let sheet = random(&mut rng);
        let plain = sheet.plain();
        let (ex, body) = sheet.read();
        let faces = file_faces(&ex, &body);
        let mut joins = super::super::Joins::default();
        let ends = |joins: &super::super::Joins, e: u64| {
            let ends = sheet.edges[(e - EDGE) as usize];
            ends.map(|v| joins.find(VERTEX + v))
        };
        // An edge collapsed before the first face is judged.
        let mut below = |n: u64| rng.next_u64() % n;
        if below(2) == 0 {
            let e = EDGE + below(sheet.edges.len() as u64);
            let [a, z] = ends(&joins, e);
            joins.join(a, z);
            joins.collapsed.insert(e);
        }
        let mut left = Left::new(&faces, &joins.collapsed, |e| Some(ends(&joins, e)));
        for &at in &faces.listed {
            let Some((_, es)) = faces.only_loop(&faces.faces[at]) else {
                continue;
            };
            let short: BTreeSet<u64> = (es.iter().map(|u| u.0))
                .filter(|e| joins.collapsed.contains(e) || below(2) == 0)
                .collect();
            let mut sets: Sets<u64> = Sets::default();
            let mut joined = Vec::new();
            for &e in &short {
                let [p, q] = ends(&joins, e).map(|v| sets.root(v));
                if p != q {
                    sets.join(p, q);
                    joined.push([p.min(q), p.max(q)]);
                }
            }
            let gone = |e: &u64| short.contains(e) || joins.collapsed.contains(e);
            let used = plain.iter().flat_map(|(_, loops)| loops.iter().flatten());
            let turned_back = used.map(|u| u.0).filter(|e| !gone(e)).any(|e| {
                let [a, z] = ends(&joins, e);
                a != z && sets.root(a) == sets.root(z)
            });
            let broken = left.broken_by(&short, &sets, &joins.collapsed, |e| Some(ends(&joins, e)));
            assert_eq!(broken, turned_back);
            said[usize::from(broken)] += 1;
            if broken {
                continue;
            }
            joins.collapsed.extend(&short);
            for [a, z] in joined {
                let was = [joins.find(a), joins.find(z)];
                if joins.join(a, z) {
                    left.join(was, joins.find(a));
                }
            }
        }
    }
    assert!(said.into_iter().all(|n| n > 300), "{said:?}");
}

/// A ribbon of strips, each between two rungs, every strip's rails collapsed in turn: one more
/// collapse reads the few edges at its own vertices. Read again over the whole body it took
/// every edge for every strip.
#[test]
fn a_collapse_is_judged_by_the_edges_at_its_vertices() {
    const N: u64 = 400;
    // Strip i: rung i (vertices 2i, 2i + 1), rail 2i + 1 to 2i + 3, rung i + 1, rail 2i + 2 to 2i;
    // the strips share no vertex, each with rungs of its own.
    let mut sheet = Sheet::default();
    for i in 0..N {
        let v = 4 * i;
        let e = sheet.edges.len() as u64;
        sheet
            .edges
            .extend([[v, v + 1], [v + 1, v + 2], [v + 2, v + 3], [v + 3, v]]);
        sheet.loops.push((e..e + 4).map(|e| (e, true)).collect());
        // The long sides' other faces, one either side.
        for side in [e, e + 2] {
            sheet.loops.push(vec![(side, false)]);
        }
        sheet
            .faces
            .extend([vec![3 * i], vec![3 * i + 1], vec![3 * i + 2]]);
    }
    sheet.listed = (0..3 * N).collect();
    let (ex, body) = sheet.read();
    let faces = file_faces(&ex, &body);
    let ends = |e: u64| Some(sheet.edges[(e - EDGE) as usize].map(|v| VERTEX + v));
    let mut left = Left::new(&faces, &BTreeSet::new(), ends);
    let mut collapsed = BTreeSet::new();
    let mut asked = 0;
    for i in 0..N {
        let (v, e) = (VERTEX + 4 * i, EDGE + 4 * i);
        let short = BTreeSet::from([e + 1, e + 3]);
        let mut sets: Sets<u64> = Sets::default();
        sets.join(v + 1, v + 2);
        sets.join(v, v + 3);
        assert!(!left.broken_by(&short, &sets, &collapsed, |e| {
            asked += 1;
            ends(e)
        }));
        collapsed.extend(short);
        left.join([v + 1, v + 2], v + 1);
        left.join([v, v + 3], v);
    }
    // Two long edges, each met at both its ends: 4 a strip, where the body has 1600 edges.
    assert_eq!(asked, 4 * N as usize);
}

/// Short edges that already close on their vertex make no two vertices one: no edge of the
/// others at that vertex is asked about, however many there are. One beside them that does join
/// two vertices is told as before.
#[test]
fn an_edge_closed_on_its_vertex_asks_nothing() {
    let (sets, joined) = made_one(&[[7, 7], [7, 7], [9, 9]]);
    assert_eq!((sets.keys().count(), joined), (0, vec![]));
    let (sets, joined) = made_one(&[[7, 7], [7, 3], [3, 7], [7, 7], [9, 9], [3, 5]]);
    assert!(sets.keys().eq([3, 5, 7]));
    assert_eq!(joined, [[3, 7], [3, 5]]);
    assert_eq!([3, 5, 7, 9].map(|v| sets.root(v)), [3, 3, 3, 9]);
}

/// Whether the faces joined to one leave no border reads each of their loops, bounds and uses once and
/// is asked before each, with four times the holes too, and ends where the asking ends it, in the
/// middle of a face's bounds as well.
#[test]
fn the_faces_joined_to_one_are_walked_once() {
    // Two faces on both sides of a rim of two edges, the first with `n` holes of one edge each; a cap
    // on every hole where `capped`.
    let sheet = |n: u64, capped: bool| {
        let mut sheet = Sheet {
            edges: vec![[0, 1], [1, 0]],
            loops: vec![vec![(0, true), (1, true)], vec![(1, false), (0, false)]],
            faces: vec![vec![0], vec![1]],
            ..Sheet::default()
        };
        for k in 0..n {
            sheet.edges.push([2 + k, 2 + k]);
            let hole = sheet.loops.len() as u64;
            sheet.loops.push(vec![(2 + k, false)]);
            sheet.faces[0].push(hole);
            if capped {
                sheet.loops.push(vec![(2 + k, true)]);
                sheet.faces.push(vec![hole + 1]);
            }
        }
        sheet.listed = (0..sheet.faces.len() as u64).collect();
        sheet
    };
    for n in [100, 400] {
        for capped in [false, true] {
            let (ex, body) = sheet(n, capped).read();
            let faces = file_faces(&ex, &body);
            // Loops, bounds and uses: two, two and four, and one of each for a hole and for a cap.
            let all = 8 + if capped { 6 * n } else { 3 * n };
            let start = faces.faces[1].loops[0];
            let mut asked = 0;
            let walk = faces.joined(start, &mut || {
                asked += 1;
                Some(())
            });
            let (met, closed) = walk.unwrap();
            assert_eq!((asked, closed), (all, capped), "{n}");
            assert_eq!(met.len(), faces.loops.len(), "{n}");
            // From the second face: its loop, bound and uses, the rim's loop, then the bounds.
            for last in [0, 1, 4, 5 + n / 2, all - 1] {
                let (stop, mut asked) = (Stop::new(), 0);
                let walk = faces.joined(start, &mut || {
                    stop.check().ok()?;
                    asked += 1;
                    if asked > last {
                        stop.set();
                    }
                    Some(())
                });
                let ended = if last + 1 == all {
                    walk.is_some()
                } else {
                    walk.is_none()
                };
                assert!(ended, "{n}, {last}");
                assert_eq!(asked, last + 1, "{n}");
            }
        }
    }
}
