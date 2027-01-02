// Written for solidcorex. Apache-2.0.
//! A boss taken off its support and made a solid of its own (rows `PF10803`, `PF10851`).
//!
//! A concave blend only adds material, so a boss it runs into stays as it is: the blend of the body
//! without the boss, united with the boss. Both are read off the body with no geometry computed. The body
//! without it is the body less the boss's faces, its foot's loop dropped from the support. The boss is its
//! own faces, closed by the support's surface inside that loop. So a boss on a net stays on its net, one
//! that leans or widens is put back as it is and not by the column of its foot, and what is left of its foot
//! is told as pieces of the foot's edges.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, Draft, EdgeId, Entity, FaceId, FaceRecord, FaceSide, Fin, LoopRecord, Origin,
    RegionId, ShellId, ShellRecord, VertexId,
};

use super::{TAKEN_OFF, Walk, operand_origins};
use crate::InsertError;
use crate::pole_fault::unfinished;

/// A boss that is taken off and put back as the module says.
pub(super) struct Alone {
    /// Its faces, its bores' among them.
    pub(super) faces: BTreeSet<FaceId>,
    /// Its foot's place among its support's loops.
    pub(super) at: usize,
}

/// Which of a face's two sides the solid made of its copy lies on.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Of {
    /// Where the body's material is: a boss.
    Matter,
    /// Where the body's air is: a hole, its mouth a loop of the face it is drilled in.
    Air,
}

/// The boss `faces` whose foot is loop `at` of `support`, proved an inner one by the caller, where the two
/// meet nothing else: every edge of the boss is between two of its faces, or in that loop, every corner has
/// only its edges, and the same material and air lie on both sides of the whole. `None` else.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn of(
    body: &Brep,
    (support, at): (FaceId, usize),
    faces: BTreeSet<FaceId>,
    walk: &mut Walk<'_>,
) -> Result<Option<Alone>, InsertError> {
    let Some(base) = body.face(support) else {
        return Ok(None);
    };
    let shells = |f: scx_brep::Face<'_>| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id());
    let held: BTreeSet<_> = shells(base).into_iter().collect();
    let (mut rim, mut own) = (BTreeSet::new(), BTreeSet::new());
    for &f in &faces {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if !shells(face).iter().all(|s| held.contains(s)) {
            return Ok(None);
        }
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if !own.insert(e.id()) {
                continue;
            }
            for fin in e.fins() {
                walk.step()?;
                if fin.face == support {
                    rim.insert(e.id());
                } else if !faces.contains(&fin.face) {
                    return Ok(None);
                }
            }
        }
    }
    let mut corners = BTreeSet::new();
    for &e in &own {
        for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
            if !corners.insert(v) {
                continue;
            }
            for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                walk.step()?;
                if !own.contains(&x.id()) {
                    return Ok(None);
                }
            }
        }
    }
    let Some(l) = base.record().loops.get(at) else {
        return Ok(None);
    };
    for _ in &l.uses {
        walk.step()?;
    }
    let whole = l.uses.len() == rim.len() && l.uses.iter().all(|u| rim.contains(&u.edge));
    Ok(whole.then_some(Alone { faces, at }))
}

/// `body` without the `bosses`, each with its support, all taken off in one walk of them.
///
/// # Errors
///
/// [`InsertError::Finish`] where what is left is no body; a spent budget and a stop.
pub(super) fn without(
    body: &Brep,
    bosses: &[(FaceId, &Alone)],
    walk: &mut Walk<'_>,
    cx: &Cx<'_>,
) -> Result<(Brep, Changes), InsertError> {
    let mut draft = body.edit();
    let mut feet: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for (support, boss) in bosses {
        feet.entry(*support).or_default().insert(boss.at);
        for &f in &boss.faces {
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                walk.step()?;
                edges.insert(u.edge().id());
                vertices.extend(u.edge().ends());
            }
            draft.remove_face(f);
        }
    }
    for e in edges {
        walk.step()?;
        draft.remove_edge(e);
    }
    for v in vertices {
        walk.step()?;
        draft.remove_vertex(v);
    }
    for (support, gone) in feet {
        let loops = body.face(support).map_or(0, |f| f.record().loops.len());
        for _ in 0..loops {
            walk.step()?;
        }
        draft.edit_face(support, |f| {
            let mut at = 0;
            f.loops.retain(|_| {
                at += 1;
                !gone.contains(&(at - 1))
            });
        });
    }
    draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))
}

/// The `boss` on `support` of `body`, or the hole ([`Of`]), as a solid, made of its own records and the cap alone, so that its cost is
/// the boss's and not the body's. Each entity but the cap is named as the body's it is a copy of. What
/// the body notes stays with the body without the boss. `None` where a record is not copied.
///
/// # Errors
///
/// [`InsertError::Finish`] where it is no solid; a spent budget and a stop.
pub(super) fn solid(
    body: &Brep,
    support: FaceId,
    (boss, of): (&Alone, Of),
    walk: &mut Walk<'_>,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    match copied(body, support, (boss, of), walk)? {
        Some(draft) => (draft.finish(cx.doc))
            .map(|(made, changes)| {
                // a draft names only entities of its own as they are: the body's come in as an operand's
                let own = |e| vec![Origin::of(e).unwrap_or(Origin::Free)];
                Some((made, operand_origins(changes, own)))
            })
            .map_err(unfinished(cx.doc.resolution())),
        None => Ok(None),
    }
}

/// The records of [`solid`], each marked [`TAKEN_OFF`] with the body's it is a copy of. The last face is the
/// cap, the support's surface inside the boss's foot: that loop, proved an inner one where the boss was read
/// ([`of`]), run the other way, so an outer one. Each use is paid for before it is copied; the surfaces and
/// curves are shared.
fn copied(
    body: &Brep,
    support: FaceId,
    (boss, matter): (&Alone, Of),
    walk: &mut Walk<'_>,
) -> Result<Option<Draft>, InsertError> {
    let mut draft = Draft::new();
    let from = |e: Entity| Origin::Operand(TAKEN_OFF, e);
    let Some(base) = body.face(support).map(scx_brep::Face::record) else {
        return Ok(None);
    };
    let Some(foot) = base.loops.get(boss.at) else {
        return Ok(None);
    };
    let mut shells: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for was in base.sides {
        let Some(shell) = body.shell(was) else {
            return Ok(None);
        };
        if shells.contains_key(&was) {
            continue;
        }
        let region = if shell.region().is_solid() == (matter == Of::Matter) {
            draft.add_region(true)
        } else {
            Ok(RegionId::OUTSIDE)
        };
        let Ok(made) = region.and_then(|r| draft.add_shell(ShellRecord::new(r))) else {
            return Ok(None);
        };
        shells.insert(was, made);
    }
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut faces: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for &was in boss.faces.iter().chain([&support]) {
        let Some(face) = body.face(was).map(scx_brep::Face::record) else {
            return Ok(None);
        };
        let capped = was == support;
        let of = if capped {
            core::slice::from_ref(foot)
        } else {
            face.loops.as_slice()
        };
        let mut loops = Vec::new();
        for l in of {
            let mut uses = Vec::new();
            for i in 0..l.uses.len() {
                walk.step()?;
                let i = if capped { l.uses.len() - 1 - i } else { i };
                uses.extend(l.uses.get(i).cloned());
            }
            loops.push(LoopRecord::new(uses));
        }
        for u in loops.iter_mut().flat_map(|l| &mut l.uses) {
            walk.step()?;
            if capped {
                u.sense = u.sense.reversed();
            }
            if let Some(&made) = edges.get(&u.edge) {
                u.edge = made;
                continue;
            }
            let Some(edge) = body.edge(u.edge) else {
                return Ok(None);
            };
            let mut geom = edge.geometry().clone();
            for end in &mut geom.ends {
                if let Some(&made) = vertices.get(end) {
                    *end = made;
                    continue;
                }
                let Some(v) = body.vertex(*end) else {
                    return Ok(None);
                };
                let Ok(made) = draft.add_vertex(v.record().clone()) else {
                    return Ok(None);
                };
                if draft.derive(made, from((*end).into())).is_err() {
                    return Ok(None);
                }
                vertices.insert(*end, made);
                *end = made;
            }
            let Ok(made) = draft.add_edge(geom) else {
                return Ok(None);
            };
            if draft.derive(made, from(u.edge.into())).is_err() {
                return Ok(None);
            }
            edges.insert(u.edge, made);
            u.edge = made;
        }
        let [Some(&front), Some(&back)] = face.sides.map(|s| shells.get(&s)) else {
            return Ok(None);
        };
        let sides = if capped { [back, front] } else { [front, back] };
        let mut rec = FaceRecord::new(face.surface.clone(), sides, loops);
        if !capped {
            rec.made_over.clone_from(&face.made_over);
        }
        let Ok(made) = draft.add_face(rec) else {
            return Ok(None);
        };
        // the cap is new
        if !capped && draft.derive(made, from(was.into())).is_err() {
            return Ok(None);
        }
        faces.insert(was, made);
    }
    // where more than two faces meet, in the order they lie about the edge: the cap lies where the support did
    for (&was, &made) in &edges {
        walk.step()?;
        let Some(edge) = body.edge(was).filter(|e| e.fins().count() > 2) else {
            continue;
        };
        let turned = |f: &Fin| {
            let sense = if f.face == support {
                f.sense.reversed()
            } else {
                f.sense
            };
            Some(Fin::new(*faces.get(&f.face)?, sense))
        };
        let fins: Option<Vec<Fin>> = edge.fins().map(|f| turned(&f)).collect();
        if let (Some(fins), Some(adj)) = (fins, draft.adjacency_mut(made)) {
            adj.fins = fins.into_iter().collect();
        }
    }
    Ok(Some(draft))
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, block, extrude};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent3d::Extent3d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};

    use super::super::not_clear;
    use super::*;

    /// A slab 0..60 x 0..10 x -4..0 with `n` posts 2 wide and 3 high along it, and its top.
    pub(in super::super) fn posts(n: u32) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = |x: f64, y: f64, z: f64, size: [f64; 3], cx: &mut Cx<'_>| {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let frame = Frame::new(Point3::new(x, y, z), up, Vec3::new(1.0, 0.0, 0.0));
            block(&frame.unwrap(), size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let mut body = at(0.0, 0.0, -4.0, [60.0, 10.0, 4.0], &mut plain.cx(&doc));
        for i in 0..n {
            let x = 2.0 + 4.0 * f64::from(i);
            let post = at(x, 4.0, -1.0, [2.0, 2.0, 4.0], &mut plain.cx(&doc));
            body = boolean(&body, &post, BooleanOp::Union, &mut plain.cx(&doc))
                .unwrap()
                .body;
        }
        let loops = usize::try_from(n).unwrap() + 1;
        let top = body
            .faces()
            .find(|f| f.loops().count() == loops)
            .unwrap()
            .id();
        (body, top)
    }

    /// `read` as a whole, then stopped before each unit it pays for in a walk, and on every grant below its
    /// work: each ends right there. The work of the whole.
    pub(in super::super) fn at_every_unit(read: Read<'_>) -> u64 {
        let run = |limit: Option<u64>, fuse: Option<u64>| {
            let stop = Stop::new();
            let mut budget = limit.map_or_else(Budget::unlimited, Budget::new);
            let mut walk = Walk::new(&mut budget, &stop);
            walk.fuse = fuse;
            let out = read(&mut walk);
            let left = walk.fuse;
            (out, budget.used(), left)
        };
        let (whole, work, left) = run(None, Some(u64::MAX));
        whole.unwrap();
        let polls = u64::MAX - left.unwrap();
        for k in 0..polls {
            let (out, used, _) = run(None, Some(k));
            assert!(matches!(out, Err(InsertError::Stopped)), "{k} of {polls}");
            assert!(k <= used && used < work, "{k}: {used} of {work}");
        }
        for k in 0..work {
            let (out, ..) = run(Some(k), None);
            assert!(
                matches!(out, Err(InsertError::Exhausted(_))),
                "{k} of {work}"
            );
        }
        work
    }

    /// A slab 0..10 x 0..10 x -4..0 with a post of `n` sides, 1.5 round (5, 5) and 3 high, and its top.
    pub(in super::super) fn many_sided(n: u32) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), up, Vec3::new(1.0, 0.0, 0.0));
        let slab = [10.0, 10.0, 4.0].map(Length::from_mm);
        let slab = block(&frame(-4.0).unwrap(), slab, &mut plain.cx(&doc)).unwrap();
        let body = boolean(
            &slab.body,
            &pillar(n, -1.0, 4.0),
            BooleanOp::Union,
            &mut plain.cx(&doc),
        );
        let body = body.unwrap().body;
        let top = body.faces().find(|f| f.loops().count() == 2).unwrap().id();
        (body, top)
    }

    /// A post of `n` sides, 1.5 round (5, 5), `height` high from `z` up.
    pub(in super::super) fn pillar(n: u32, z: f64, height: f64) -> Brep {
        prism(n, 1.5, z, height)
    }

    /// [`pillar`], `r` round its axis.
    pub(in super::super) fn prism(n: u32, r: f64, z: f64, height: f64) -> Brep {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let at = |i: u32| {
            let t = core::f64::consts::TAU * f64::from(i % n) / f64::from(n);
            let (s, c) = scx_num::fmath::sin_cos(t);
            Point2::new(5.0 + r * c, 5.0 + r * s)
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let foot = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(height));
        extrude(&region, &foot, span, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// A post of many sides, so that its foot and its lid are long loops: found, copied with its cap and
    /// taken off, each stopped or spent at any unit on the way, the first one included.
    #[test]
    fn a_dense_cap_is_paid_for_as_it_is_read() {
        let doc = Document::default();
        let (body, top) = many_sided(200);
        let free = Stop::new();
        let mut budget = Budget::unlimited();
        let mut walk = Walk::new(&mut budget, &free);
        let boss = of(&body, (top, 1), faces(&body, top, 1), &mut walk);
        let boss = boss.unwrap().unwrap();
        assert_eq!(boss.faces.len(), 201);
        let mut plain = PlainCx::new();
        let made = solid(&body, top, (&boss, Of::Matter), &mut walk, &plain.cx(&doc));
        let made = made.unwrap().unwrap().0;
        assert_eq!((made.faces().count(), made.edges().count()), (202, 600));
        // 1200 uses in all: each is copied, then told its edge
        let read = |w: &mut Walk<'_>| copied(&body, top, (&boss, Of::Matter), w).map(drop);
        assert!(at_every_unit(&read) >= 2 * 1200 / 16);
        // each use, and both sides of each edge
        let sides = faces(&body, top, 1);
        let read = |w: &mut Walk<'_>| of(&body, (top, 1), sides.clone(), w).map(drop);
        assert!(at_every_unit(&read) >= (1000 + 1200) / 16);
    }

    /// The faces across the edges of `top`'s loop `at`, with those across theirs.
    pub(in super::super) fn faces(body: &Brep, top: FaceId, at: usize) -> BTreeSet<FaceId> {
        let across = |e: EdgeId| {
            body.edge(e)
                .unwrap()
                .fins()
                .map(|f| f.face)
                .collect::<Vec<_>>()
        };
        let foot = body.face(top).unwrap().loops().nth(at).unwrap();
        let mut found: BTreeSet<_> = foot.uses().flat_map(|u| across(u.edge().id())).collect();
        found.remove(&top);
        for f in found.clone() {
            let uses = body.face(f).unwrap().uses();
            found.extend(uses.flat_map(|u| across(u.edge().id())));
        }
        found.remove(&top);
        found
    }

    /// One boss is read off a body of many for what one of a few costs, and ten for ten times that.
    #[test]
    fn a_boss_costs_its_own_faces() {
        let doc = Document::default();
        let stop = Stop::new();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let work = |n: u32| {
            let (body, top) = posts(n);
            let mut each = Vec::new();
            let mut bosses = Vec::new();
            for at in 1..=usize::try_from(n).unwrap() {
                let mut budget = Budget::unlimited();
                let mut walk = Walk::new(&mut budget, &stop);
                let boss = of(&body, (top, at), faces(&body, top, at), &mut walk);
                let boss = boss.unwrap().unwrap();
                let (made, changes) = solid(&body, top, (&boss, Of::Matter), &mut walk, &cx)
                    .unwrap()
                    .unwrap();
                assert_eq!((made.faces().count(), made.edges().count()), (6, 12));
                // each but the cap is the body's own
                let named = made.faces().filter(|f| {
                    let from = changes.faces.origins(f.id()).unwrap();
                    from.iter()
                        .any(|o| matches!(o, Origin::Face(w) if boss.faces.contains(w)))
                });
                assert_eq!(named.count(), 5);
                each.push(budget.used());
                bosses.push(boss);
            }
            let all: Vec<_> = bosses.iter().map(|b| (top, b)).collect();
            let mut budget = Budget::unlimited();
            let bare = without(&body, &all, &mut Walk::new(&mut budget, &stop), &cx)
                .unwrap()
                .0;
            assert_eq!((bare.faces().count(), bare.vertices().count()), (6, 8));
            (each, budget.used())
        };
        let ((few, two), (many, twelve)) = (work(2), work(12));
        assert!(
            few.iter().chain(&many).all(|w| *w == few[0]),
            "{few:?} {many:?}"
        );
        assert!(twelve <= 6 * two, "{two} {twelve}");
    }

    /// A read of a boss, its answer dropped.
    pub(in super::super) type Read<'a> = &'a dyn Fn(&mut Walk<'_>) -> Result<(), InsertError>;

    /// A stop set while a boss is read, and a grant that ends there, are said within a unit's entities.
    #[test]
    fn a_read_ends_where_it_is_stopped_or_spent() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let (body, top) = posts(3);
        let boss = |walk: &mut Walk<'_>| of(&body, (top, 2), faces(&body, top, 2), walk);
        let free = Stop::new();
        let mut budget = Budget::unlimited();
        let whole = boss(&mut Walk::new(&mut budget, &free)).unwrap().unwrap();
        let reads: [Read<'_>; 3] = [
            &|w| boss(w).map(drop),
            &|w| solid(&body, top, (&whole, Of::Matter), w, &cx).map(drop),
            &|w| without(&body, &[(top, &whole)], w, &cx).map(drop),
        ];
        stopped_or_spent(&reads);
    }

    /// Each of `reads`, longer than a unit's entities, stopped once it has begun and on a grant of one unit.
    pub(in super::super) fn stopped_or_spent(reads: &[Read<'_>]) {
        let free = Stop::new();
        for (i, read) in reads.iter().enumerate() {
            let stop = Stop::new();
            let mut budget = Budget::unlimited();
            let mut walk = Walk::new(&mut budget, &stop);
            walk.step().unwrap();
            // the read has begun its block
            stop.set();
            assert!(matches!(read(&mut walk), Err(InsertError::Stopped)), "{i}");
            assert_eq!(budget.used(), 1, "{i}");
            let mut budget = Budget::new(1);
            let spent = read(&mut Walk::new(&mut budget, &free));
            assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{i}");
            assert_eq!(budget.used(), 2, "{i}");
        }
    }

    /// A round without a box, or a boss's face without one, is not told clear of the other.
    #[test]
    fn a_missing_box_is_no_clear_neighbour() {
        let at =
            |x: f64| Extent3d::hull([Point3::new(x, 0.0, 0.0), Point3::new(x + 1.0, 1.0, 1.0)]);
        let round = FaceId::from_raw(7);
        assert_eq!(not_clear(&[at(0.0), at(1.0)], &[(round, at(3.0))]), None);
        assert_eq!(
            not_clear(&[at(0.0), at(3.5)], &[(round, at(3.0))]),
            Some(round)
        );
        assert_eq!(
            not_clear(&[at(0.0), None], &[(round, at(3.0))]),
            Some(round)
        );
        assert_eq!(
            not_clear(&[at(0.0), at(1.0)], &[(round, None)]),
            Some(round)
        );
        assert_eq!(not_clear(&[None], &[]), None);
    }
}
