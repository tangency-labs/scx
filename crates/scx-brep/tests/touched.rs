// Written for solidcorex. Apache-2.0.
//! A draft of a finished body checks only what it touched (research 63 §6.14), and must
//! refuse exactly when checking the whole body would, with the same cause.
//!
//! Every generated body (BR8) is finished, then edited a few rounds at random: valid edits
//! that keep it finishing (a vertex nudged within the resolution, a face replaced, a wire
//! added and removed, records written unchanged, an edge's fins listed from another fin)
//! and edits that break one rule or several (records removed under their references,
//! loose vertices and edges, fins dropped, doubled or swapped out of radial order, uses
//! re-sensed, sides swapped, empty shells and regions, ends swapped, a curve left
//! pending). Each round `finish` and `finish_checking_all` must agree; where both
//! finish, the bodies' boxes must agree too, with each other and with boxes built afresh.
//! A round that finishes is the base of the next, so drafts of drafts, base wires and
//! seeded boxes are covered.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_base::hash::Rng;
use scx_brep::{
    Brep, Document, Draft, EdgeId, FaceId, FaceSide, FinishCause, RegionId, ShellId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};

struct Dice(Rng);

impl Dice {
    fn below(&mut self, n: usize) -> usize {
        (self.0.next_u64() % n.max(1) as u64) as usize
    }

    fn chance(&mut self, num: usize, den: usize) -> bool {
        self.below(den) < num
    }

    fn pick<T: Copy>(&mut self, items: &[T]) -> Option<T> {
        (!items.is_empty()).then(|| items[self.below(items.len())])
    }
}

fn faces(d: &Draft) -> Vec<FaceId> {
    d.faces().map(scx_brep::Face::id).collect()
}
fn edges(d: &Draft) -> Vec<EdgeId> {
    d.edges().map(scx_brep::Edge::id).collect()
}
fn vertices(d: &Draft) -> Vec<VertexId> {
    d.vertices().map(scx_brep::Vertex::id).collect()
}
/// The edges of more than two fins.
fn radial_edges(d: &Draft) -> Vec<EdgeId> {
    d.edges()
        .filter(|e| e.fins().len() > 2)
        .map(scx_brep::Edge::id)
        .collect()
}
fn shells(d: &Draft) -> Vec<ShellId> {
    d.shells().map(scx_brep::Shell::id).collect()
}

/// The ops, by name; the first `VALID` keep a valid body valid.
const OPS: [&str; 39] = [
    "nudge vertex",
    "rotate fins",
    "loosen vertex",
    "loosen edge",
    "replace face",
    "add wire",
    "remove wire",
    "touch edge",
    "touch face",
    "touch shell",
    "vertex into new",
    "face into new",
    "move rigidly",
    "mirror",
    "move vertex",
    "remove face",
    "remove edge",
    "remove vertex",
    "add loose vertex",
    "add loose edge",
    "re-sense use",
    "swap sides",
    "reverse fins",
    "swap fins",
    "drop fin",
    "double fin",
    "wire with fins",
    "lone vertex",
    "empty shell",
    "bare region",
    "remove shell",
    "remove region",
    "swap ends",
    "merge vertices",
    "clear loops",
    "solid outside",
    "move shell",
    "pending edge",
    "move wire",
];
const VALID: usize = 14;

/// A recorded accuracy far inside any check's reach, but enough to grow boxes.
fn loose(dice: &mut Dice) -> Arc<Recorded> {
    let mm = [1e-7, 1e-6, 1e-5][dice.below(3)];
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// Applies op `op` to `d`; whether it found something to act on.
fn apply(d: &mut Draft, op: usize, dice: &mut Dice) -> Option<()> {
    match OPS[op] {
        "nudge vertex" => {
            let v = dice.pick(&vertices(d))?;
            let p = d.vertex_mut(v)?;
            p.point += Vec3::new(1e-12, 0.0, 0.0);
        }
        "loosen vertex" => {
            let v = dice.pick(&vertices(d))?;
            d.vertex_mut(v)?.accuracy = Some(loose(dice));
        }
        "loosen edge" => {
            let e = dice.pick(&edges(d))?;
            d.edge_mut(e)?.accuracy = Some(loose(dice));
        }
        "replace face" => {
            let f = dice.pick(&faces(d))?;
            let rec = d.remove_face(f)?;
            d.add_face(rec).ok()?;
        }
        "add wire" => {
            // A copy of a face's edge, as a wire of the shell on one of its sides.
            let e = dice.pick(&edges(d))?;
            let fin = d.edge(e)?.fins().next()?;
            let side = if dice.chance(1, 2) {
                FaceSide::Front
            } else {
                FaceSide::Back
            };
            let shell = d.face(fin.face)?.record().side(side);
            let geom = d.edge(e)?.geometry().clone();
            let w = d.add_edge(geom).ok()?;
            d.shell_mut(shell)?.wires.push(w);
        }
        "remove wire" => {
            let (s, w) = d
                .shells()
                .find_map(|s| Some((s.id(), *s.record().wires.last()?)))?;
            d.shell_mut(s)?.wires.pop();
            d.remove_edge(w)?;
        }
        "vertex into new" => {
            // A copy of a vertex takes its edges, and the vertex merges into the copy: a kept
            // entity gone into a new one.
            let v = dice.pick(&vertices(d))?;
            let copy = d.vertex(v)?.record().clone();
            let at: Vec<EdgeId> = d
                .edges()
                .filter(|e| e.ends().contains(&v))
                .map(scx_brep::Edge::id)
                .collect();
            let n = d.add_vertex(copy).ok()?;
            for e in at {
                for end in &mut d.edge_mut(e)?.ends {
                    if *end == v {
                        *end = n;
                    }
                }
            }
            for s in shells(d) {
                if d.shell(s)?.record().lone_vertices.contains(&v) {
                    for lone in &mut d.shell_mut(s)?.lone_vertices {
                        if *lone == v {
                            *lone = n;
                        }
                    }
                }
            }
            d.merge_vertex(v, n)?;
        }
        "face into new" => {
            let f = dice.pick(&faces(d))?;
            let copy = d.face(f)?.record().clone();
            let n = d.add_face(copy).ok()?;
            d.merge_face(f, n)?;
        }
        "move rigidly" => {
            // Every record written at once, through the transform's own writes.
            let turn =
                Affine::rotation(Point3::new(0.3, -1.2, 0.7), Vec3::new(1.0, 2.0, -0.5), 0.9)
                    .ok()?;
            let a = Affine::translation(Vec3::new(4.0, -3.5, 12.25)) * turn;
            d.transform(&a, &Document::default()).ok()?;
        }
        "mirror" => {
            // As a move, and every edge's fins reversed.
            let a =
                Affine::reflection(Point3::new(0.5, 1.0, -2.0), Vec3::new(0.3, -1.0, 0.8)).ok()?;
            d.transform(&a, &Document::default()).ok()?;
        }
        "touch edge" => {
            let e = dice.pick(&edges(d))?;
            d.edge_mut(e)?;
        }
        "touch face" => {
            let f = dice.pick(&faces(d))?;
            d.face_mut(f)?;
        }
        "touch shell" => {
            let s = dice.pick(&shells(d))?;
            d.shell_mut(s)?;
        }
        "move vertex" => {
            let v = dice.pick(&vertices(d))?;
            let p = d.vertex_mut(v)?;
            p.point += Vec3::new(0.25, -0.125, 0.0625);
        }
        "remove face" => {
            let f = dice.pick(&faces(d))?;
            d.remove_face(f)?;
        }
        "remove edge" => {
            let e = dice.pick(&edges(d))?;
            d.remove_edge(e)?;
        }
        "remove vertex" => {
            let v = dice.pick(&vertices(d))?;
            d.remove_vertex(v)?;
        }
        "add loose vertex" => {
            let v = dice.pick(&vertices(d))?;
            let p = d.vertex(v)?.point();
            d.add_vertex(VertexRecord::new(p)).ok()?;
        }
        "add loose edge" => {
            let e = dice.pick(&edges(d))?;
            let geom = d.edge(e)?.geometry().clone();
            d.add_edge(geom).ok()?;
        }
        "re-sense use" => {
            let f = dice.pick(&faces(d))?;
            let n = d.face(f)?.record().loops.first()?.uses.len();
            let i = dice.below(n);
            d.edit_face(f, |r| {
                if let Some(u) = r.loops.first_mut().and_then(|l| l.uses.get_mut(i)) {
                    u.sense = match u.sense {
                        Sense::Forward => Sense::Reversed,
                        Sense::Reversed => Sense::Forward,
                    };
                }
            })?;
        }
        "swap sides" => {
            let f = dice.pick(&faces(d))?;
            d.face_mut(f)?.sides.reverse();
        }
        "reverse fins" => {
            let e = dice.pick(&edges(d))?;
            d.adjacency_mut(e)?.fins.reverse();
        }
        "rotate fins" => {
            // The same cyclic order, listed from another fin.
            let e = dice.pick(&radial_edges(d))?;
            d.adjacency_mut(e)?.fins.rotate_left(1);
        }
        "swap fins" => {
            // Opposite fins of four, or two of three: out of radial order, and where the
            // sectors are a solid and the outside by turns, with the sides still agreeing.
            let e = dice.pick(&radial_edges(d))?;
            d.adjacency_mut(e)?.fins.swap(0, 2);
        }
        "drop fin" => {
            let e = dice.pick(&edges(d))?;
            d.adjacency_mut(e)?.fins.pop()?;
        }
        "double fin" => {
            let e = dice.pick(&edges(d))?;
            let a = d.adjacency_mut(e)?;
            let fin = *a.fins.first()?;
            a.fins.push(fin);
        }
        "wire with fins" => {
            let e = dice.pick(&edges(d))?;
            let s = dice.pick(&shells(d))?;
            d.shell_mut(s)?.wires.push(e);
        }
        "lone vertex" => {
            let v = dice.pick(&vertices(d))?;
            let s = dice.pick(&shells(d))?;
            d.shell_mut(s)?.lone_vertices.push(v);
        }
        "empty shell" => {
            d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).ok()?;
        }
        "bare region" => {
            d.add_region(dice.chance(1, 2)).ok()?;
        }
        "remove shell" => {
            let s = dice.pick(&shells(d))?;
            d.remove_shell(s)?;
        }
        "remove region" => {
            let regions: Vec<RegionId> = d.regions().map(scx_brep::Region::id).collect();
            let r = dice.pick(&regions[1..])?;
            d.remove_region(r)?;
        }
        "swap ends" => {
            let e = dice.pick(&edges(d))?;
            d.edge_mut(e)?.ends.reverse();
        }
        "merge vertices" => {
            let vs = vertices(d);
            let (a, b) = (dice.pick(&vs)?, dice.pick(&vs)?);
            d.merge_vertex(a, b)?;
        }
        "clear loops" => {
            let f = dice.pick(&faces(d))?;
            d.face_mut(f)?.loops.clear();
        }
        "solid outside" => {
            d.region_mut(RegionId::OUTSIDE)?.solid = true;
        }
        "move shell" => {
            let s = dice.pick(&shells(d))?;
            let regions: Vec<RegionId> = d.regions().map(scx_brep::Region::id).collect();
            let r = dice.pick(&regions)?;
            d.shell_mut(s)?.region = r;
        }
        "pending edge" => {
            let e = dice.pick(&edges(d))?;
            let ends = d.edge(e)?.ends();
            d.add_edge_pending(ends).ok()?;
        }
        "move wire" => {
            // Both ends to a new vertex: the wire comes apart from its shell.
            let w = d.shells().find_map(|s| s.record().wires.first().copied())?;
            let p = d.vertex(d.edge(w)?.ends()[0])?.point();
            let v = d.add_vertex(VertexRecord::new(p)).ok()?;
            d.edge_mut(w)?.ends = [v, v];
        }
        _ => unreachable!(),
    }
    Some(())
}

/// The finished bodies' boxes agree: the body's box, and the faces meeting each face's box
/// and a few boxes around vertices.
fn same_boxes(a: &Brep, b: &Brep, label: &str) {
    assert_eq!(a.bounding_box(), b.bounding_box(), "{label}: body box");
    let ids = |br: &Brep, q| {
        br.faces_meeting(q)
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>()
    };
    for f in a.faces().step_by(3) {
        if let Some(q) = f.bounding_box() {
            assert_eq!(ids(a, q), ids(b, q), "{label}: faces meeting {:?}", f.id());
        }
    }
    for v in a.vertices().step_by(5) {
        if let Some(q) = scx_num::extent3d::Extent3d::from_point(v.point()) {
            assert_eq!(ids(a, q), ids(b, q), "{label}: faces meeting {:?}", v.id());
        }
    }
}

fn outcome(
    r: Result<(Brep, scx_brep::Changes), Box<scx_brep::Unfinished>>,
) -> Result<Brep, FinishCause> {
    r.map(|(b, _)| b).map_err(|u| u.cause)
}

/// Runs four rounds of edits on each of `kinds` for 32 seeds, each op drawn by `draw`, and
/// checks `finish` against `finish_checking_all`; the outcomes by cause, and the ops run.
fn rounds(
    kinds: &[Kind],
    mut draw: impl FnMut(&mut Dice) -> usize,
) -> (BTreeMap<String, usize>, [usize; OPS.len()]) {
    let doc = Document::default();
    let mut tally: BTreeMap<String, usize> = BTreeMap::new();
    let mut ran = [0usize; OPS.len()];
    for &kind in kinds {
        for seed in 1..=32u64 {
            let mut dice = Dice(Rng::new(seed * 7919 + kind as u64));
            let size = 1 + dice.below(3);
            let g = generate(kind, seed, size).unwrap();
            let mut body = g.draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
            for round in 0..4 {
                // The base's cells filled or not: the stars and boxes paths both run.
                if dice.chance(1, 2) {
                    let _ = body.bounding_box();
                }
                if dice.chance(1, 2)
                    && let Some(v) = body.vertices().next()
                {
                    let _ = v.edges().count();
                }
                let mut d = if dice.chance(1, 3) {
                    body.clone().into_draft()
                } else {
                    body.edit()
                };
                let n = 1 + dice.below(3);
                for _ in 0..n {
                    let op = draw(&mut dice);
                    if apply(&mut d, op, &mut dice).is_some() {
                        ran[op] += 1;
                    }
                }
                let label = format!("{} seed {seed} size {size} round {round}", kind.name());
                let touched = outcome(d.clone().finish(&doc));
                // Deliberately leave some jobs to the caller, and complete
                // the others in the opposite order to the validation walk.
                let scheduled = outcome(d.clone().finish_scheduled(&doc, &|n, run| {
                    for i in (0..n).rev().step_by(2) {
                        run(i);
                    }
                }));
                match (&touched, &scheduled) {
                    (Ok(a), Ok(b)) => {
                        assert!(a.same_content(b), "{label}");
                        same_boxes(a, b, &label);
                    }
                    (Err(a), Err(b)) => assert_eq!(a, b, "{label}"),
                    _ => panic!("scheduling changed the outcome of {label}"),
                }
                let mut budget = Budget::unlimited();
                let paid = outcome(d.clone().finish_within(&doc, &mut budget, &Stop::new()));
                match (&touched, &paid) {
                    (Ok(a), Ok(b)) => assert!(a.same_content(b), "{label}"),
                    (Err(a), Err(b)) => assert_eq!(a, b, "{label}"),
                    _ => panic!("a budget changed the outcome of {label}"),
                }
                let all = outcome(d.finish_checking_all(&doc));
                match (touched, all) {
                    (Ok(a), Ok(b)) => {
                        *tally.entry("finished".into()).or_default() += 1;
                        same_boxes(&a, &b, &label);
                        let mut fresh = a.clone();
                        fresh.shed_cells();
                        same_boxes(&a, &fresh, &label);
                        body = a;
                    }
                    (Err(a), Err(b)) => {
                        assert_eq!(a, b, "{label}");
                        let name = format!("{a:?}");
                        let name = name
                            .split([' ', '(', '{'])
                            .take(2)
                            .collect::<Vec<_>>()
                            .join(" ");
                        *tally.entry(name).or_default() += 1;
                        break;
                    }
                    (a, b) => panic!("{label}: touched {:?}, all {:?}", a.err(), b.err()),
                }
            }
        }
    }
    eprintln!("outcomes: {tally:#?}");
    (tally, ran)
}

#[test]
fn finishing_the_touched_records_agrees_with_checking_all() {
    // Valid ops half the time, so rounds go on.
    let (tally, ran) = rounds(&Kind::ALL, |dice| {
        if dice.chance(1, 2) {
            dice.below(VALID)
        } else {
            dice.below(OPS.len())
        }
    });
    for (op, n) in OPS.iter().zip(ran) {
        assert!(n > 0, "op {op} never ran");
    }
    // The run reaches many causes, not one, the radial order among them.
    assert!(tally.len() >= 12, "{tally:?}");
    assert!(tally.contains_key("Geometry RadialOrder"), "{tally:?}");
}

#[test]
fn the_radial_order_is_checked_where_an_edit_wrote_its_inputs() {
    // Bodies with edges of three and four fins, under the edits that write what the rule
    // reads: fins, faces, edges, and every record at once.
    let ops = [
        "rotate fins",
        "swap fins",
        "reverse fins",
        "replace face",
        "touch face",
        "touch edge",
        "face into new",
        "move rigidly",
        "mirror",
    ]
    .map(|name| OPS.iter().position(|&o| o == name).unwrap());
    let (tally, _) = rounds(&[Kind::Stack, Kind::Checker, Kind::Touching], |dice| {
        ops[dice.below(ops.len())]
    });
    assert!(
        tally.get("Geometry RadialOrder").is_some_and(|&n| n >= 10),
        "{tally:?}"
    );
}

#[test]
fn scheduled_long_spline_rims_keep_the_first_bad_use_in_walk_order() {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::atomic::{AtomicUsize, Ordering};

    let doc = Document::default();
    let outline: Vec<_> = (0..48)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 48.;
            [8. * scx_num::fmath::cos(a), 8. * scx_num::fmath::sin(a)]
        })
        .collect();
    let mut d = scx_testkit::bodies::bowed_prism(&outline, 4., (0.25, [0., 4.]), &doc).unwrap();
    let cap = faces(&d)
        .into_iter()
        .find(|&f| d.face(f).unwrap().record().loops[0].uses.len() == 48)
        .unwrap();
    let rim = d.face(cap).unwrap().record().loops[0].uses.clone();
    for u in &rim {
        let ends = d.edge(u.edge).unwrap().ends();
        let [a, b] = ends.map(|v| d.vertex(v).unwrap().point());
        let points = [a, a + (b - a) * 0.5, b].map(Point3::to_array).to_vec();
        let curve = NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            points,
            Some(vec![2.; 3]),
        )
        .unwrap();
        let EdgeShape::Curve { curve: c, .. } = &mut d.edge_mut(u.edge).unwrap().shape else {
            panic!()
        };
        *c = Curve::Nurbs(Arc::new(curve));
    }
    let mut d = d.finish(&doc).unwrap().0.edit();
    d.transform(&Affine::translation(Vec3::new(1., -3., 5.)), &doc)
        .unwrap();
    let rim = d.face(cap).unwrap().record().loops[0].uses.clone();
    for bad in [false, true] {
        let mut trial = d.clone();
        if bad {
            // Different 12-use chunks. Dispatch the later one first.
            for k in [17, 39] {
                trial.face_mut(cap).unwrap().loops[0].uses[k].geom = rim[k + 1].geom.clone();
            }
        }
        let a = outcome(trial.clone().finish(&doc));
        let jobs = AtomicUsize::new(0);
        let b = outcome(trial.finish_scheduled(&doc, &|n, run| {
            jobs.fetch_max(n, Ordering::Relaxed);
            for i in (0..n).rev() {
                run(i);
            }
        }));
        assert!(jobs.load(Ordering::Relaxed) >= 8);
        match (bad, a, b) {
            (false, Ok(x), Ok(y)) => {
                assert!(x.same_content(&y));
                same_boxes(&x, &y, "split spline cap");
            }
            (true, Err(FinishCause::Geometry(x)), Err(FinishCause::Geometry(y))) => {
                assert_eq!(x, y);
            }
            (_, x, y) => panic!("unexpected results {:?}, {:?}", x.err(), y.err()),
        }
    }
}

#[test]
fn spline_shells_keep_their_side_after_a_frame_change() {
    use scx_brep::OrientationCause;
    use scx_nurbs_surface::{
        Net, NurbsSurface,
        ParamAxis::{U, V},
    };
    use scx_surface::Surface;
    let doc = Document::default();
    let poly = [[-2., -1.], [2., -1.], [3., 1.], [0.5, 2.], [-2., 1.]];
    let base = scx_testkit::bodies::bowed_prism(&poly, 4., (0.25, [0., 4.]), &doc).unwrap();
    let turn = Affine::rotation(Point3::new(0.1, -0.5, 1.3), Vec3::new(2., -3., 1.), 0.7).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(1., 2., 3.)).unwrap();
    for rational in [false, true] {
        let mut d = base.clone();
        if rational {
            for id in faces(&d) {
                let f = d.face_mut(id).unwrap();
                if let Surface::Nurbs(n) = &f.surface {
                    let p = n.points();
                    let weights =
                        Net::new(p.nrows(), p.ncols(), vec![2.; p.points().len()]).unwrap();
                    f.surface = Surface::Nurbs(Arc::new(
                        NurbsSurface::new(
                            n.knot_vector(U).clone(),
                            n.knot_vector(V).clone(),
                            p.clone(),
                            Some(weights),
                        )
                        .unwrap(),
                    ));
                }
            }
        }
        for change in [None, Some(&turn), Some(&mirror)] {
            let mut placed = d.clone();
            if let Some(a) = change {
                placed.transform(a, &doc).unwrap();
            }
            let body = placed.finish_checking_all(&doc).unwrap().0;
            let mut inverted = body.edit();
            for f in body.faces() {
                inverted.face_mut(f.id()).unwrap().sides.swap(0, 1);
            }
            let err = inverted.finish_checking_all(&doc).unwrap_err();
            assert!(
                matches!(
                    err.cause,
                    FinishCause::Orientation(OrientationCause::Inward { .. })
                ),
                "{err}"
            );
        }
    }
}
