// Written for solidcorex. Apache-2.0.
//! The sides of concave rounds' regions that stand free of the body (row PF10754). A concave
//! round's region adds only its round: any other face of it that neither the body nor another
//! region covers is a lip, and the size is refused. One side may stand free for a while: where a
//! round runs on smoothly into the next of its chain, the section the two share, until the next
//! one's region lies against it. That side is told by the face the region was made with and the
//! end it was cut at, carried through each Boolean by its origins, never by the plane it lies in:
//! the two ends of a half circle lie in one plane, and only one of them may be shared. It is read
//! as soon as that next region is in, before any other can cover what is left of it.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Changes, Entity, FaceId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{CornerKind, Cut, NetEnd, Plan, Round, Tool, at_end, unit};
use crate::InsertError;
use crate::fill_past_rim::SQUARE;
use crate::flat::Halt;

/// An end of a round: the round's index, and which of its ends.
pub(super) type End = (usize, usize);

/// The faces of a round's region that are its shared sections, each with the end it is cut at.
pub(super) type Marked = BTreeMap<FaceId, usize>;

/// Charges `work` and asks the stop.
pub(super) fn pay(work: usize, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    budget.charge(work as u64)?;
    stop.check()?;
    Ok(())
}

/// The vertices of `plan` where a round runs on smoothly into the next of its chain. At a turn (a
/// boss's upright edge) this trim cuts both rounds on their mitre plane. That is right only where
/// the turn is the mitre, which the caller says ([`super::crease_routed`]): round an edge square to the
/// floor the ball swings ([`crate::TurnKind::Swept`]).
pub(super) fn plain_joins(
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<VertexId>, InsertError> {
    let mut out = BTreeSet::new();
    for c in plan.corners() {
        pay(1, budget, stop)?;
        if c.kind() == CornerKind::Join(crate::JoinKind::Plain) {
            out.insert(c.vertex());
        }
    }
    Ok(out)
}

/// Each end of `rounds` (their chain and their end vertices, in order) with the one end it shares
/// a section with: where just two ends of two rounds meet, at a vertex of `joins` in one chain, or
/// at a turn of `mitred`, whose section both are cut at (row PF10771).
pub(super) fn pairs(
    (joins, mitred): (&BTreeSet<VertexId>, &BTreeSet<VertexId>),
    rounds: impl Iterator<Item = (usize, [VertexId; 2])>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<End, End>, InsertError> {
    let mut at: BTreeMap<VertexId, Vec<(usize, End)>> = BTreeMap::new();
    for (i, (chain, ends)) in rounds.enumerate() {
        pay(1, budget, stop)?;
        for (k, v) in ends.into_iter().enumerate() {
            if joins.contains(&v) || mitred.contains(&v) {
                at.entry(v).or_default().push((chain, (i, k)));
            }
        }
    }
    let mut out = BTreeMap::new();
    for (v, ends) in &at {
        if let [(c, a), (d, b)] = ends[..]
            && (c == d || mitred.contains(v))
            && a.0 != b.0
        {
            out.insert(a, b);
            out.insert(b, a);
        }
    }
    Ok(out)
}

/// Where a region is cut at one end: a point of the plane, the direction out of the region, and
/// for a turned round a point of its axis and the axis: the section lies on the end's own side of
/// it.
#[derive(Clone, Copy)]
struct Section {
    at: Point3,
    out: Vec3,
    about: Option<(Point3, Vec3)>,
}

/// The faces of `w`, the region of the round `r` cut by `cuts`, that are its section at an end of
/// `shared`, with that end. None at an end cut by more than its plane.
pub(super) fn sections(
    w: &Brep,
    r: &Round,
    (cuts, shared): (&[Option<Cut>; 2], [bool; 2]),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marked, InsertError> {
    let mut ends = [None; 2];
    for (k, slot) in ends.iter_mut().enumerate() {
        let (Some(true), Some(v), Some(c)) = (
            shared.get(k).copied(),
            r.ends.get(k),
            cuts.get(k).and_then(Option::as_ref),
        ) else {
            continue;
        };
        let (into, _, _) = at_end(r, *v);
        // (a mitre's plane leans off the square of the edge)
        *slot = c.plain().map(|(at, normal)| Section {
            at,
            out: if normal.dot(into) > 0.0 {
                -normal
            } else {
                normal
            },
            about: r.turned.map(|t| (t.centre, t.axis)),
        });
    }
    on_sections(w, ends, tol, budget, stop)
}

fn on_sections(
    w: &Brep,
    ends: [Option<Section>; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marked, InsertError> {
    let mut out = BTreeMap::new();
    if ends.iter().all(Option::is_none) {
        return Ok(out);
    }
    for f in w.faces() {
        pay(1 + f.uses().count(), budget, stop)?;
        if !matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        let Some((_, n)) = f.outward_flat() else {
            continue;
        };
        let on = |s: &Section| {
            let beside = s.about.map(|(centre, axis)| {
                let from = s.at - centre;
                (centre, unit(from - axis * from.dot(axis)))
            });
            n.dot(s.out) > 0.0
                && n.cross(s.out).length() <= SQUARE
                && f.uses().all(|u| {
                    let p = u.start().point();
                    (p - s.at).dot(s.out).abs() <= tol
                        && beside
                            .is_none_or(|(centre, d)| d.is_some_and(|d| (p - centre).dot(d) > tol))
                })
        };
        let [a, b] = ends.map(|s| s.is_some_and(|s| on(&s)));
        if a != b {
            out.insert(f.id(), usize::from(b));
        }
    }
    Ok(out)
}

/// The shared sections among the faces of a body, each with its end; or other faces told by what made
/// them, each with its `K` ([`Walled`]).
#[derive(Debug)]
pub(super) struct Sides<K = End> {
    of: BTreeMap<FaceId, K>,
    at: BTreeMap<K, BTreeSet<FaceId>>,
}

/// The faces of a region, or of a tool, that a wall the region was kept behind cut
/// ([`super::region_behind`]), and nothing else: they lie on that wall's own surface carried on.
pub(super) type Walled = Sides<()>;

impl<K> Default for Sides<K> {
    fn default() -> Self {
        Self {
            of: BTreeMap::new(),
            at: BTreeMap::new(),
        }
    }
}

impl<K: Copy + Ord> Sides<K> {
    pub(super) fn insert(&mut self, f: FaceId, end: K) {
        self.remove(f);
        self.of.insert(f, end);
        self.at.entry(end).or_default().insert(f);
    }

    fn remove(&mut self, f: FaceId) {
        if let Some(end) = self.of.remove(&f)
            && let Some(at) = self.at.get_mut(&end)
        {
            at.remove(&f);
            if at.is_empty() {
                self.at.remove(&end);
            }
        }
    }

    pub(super) fn get(&self, f: FaceId) -> Option<K> {
        self.of.get(&f).copied()
    }

    /// Whether none is left.
    pub(super) fn is_empty(&self) -> bool {
        self.of.is_empty()
    }

    /// Takes these over a Boolean that added a body with the sections `new` (operand 1): a face
    /// made of one end's section alone is that section still, and a face made of anything else
    /// besides is none. `false` where one of these was lost so, in a face that stands.
    pub(super) fn follow(
        &mut self,
        changes: &Changes,
        made: &Brep,
        new: &Self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        self.carry(changes, made, new, budget, stop)
            .map_err(|h| match h {
                Halt::Exhausted(e) => InsertError::Exhausted(e),
                Halt::Stopped => InsertError::Stopped,
            })
    }

    /// [`Self::follow`], a spent budget and a stop as [`Halt`].
    fn carry(
        &mut self,
        changes: &Changes,
        made: &Brep,
        new: &Self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let mut pay = |work: usize| -> Result<(), Halt> {
            budget.charge(work as u64)?;
            stop.check()?;
            Ok(())
        };
        let c = &changes.faces;
        let mine = |o: &Origin| match o {
            Origin::Face(g) => self.get(*g),
            _ => None,
        };
        let vote = |o: &Origin| match o {
            Origin::Operand(k, Entity::Face(g)) if k.raw() == 1 => new.get(*g),
            o => mine(o),
        };
        let mut add: Vec<(FaceId, K)> = Vec::new();
        let mut gone: Vec<FaceId> = Vec::new();
        let mut whole = true;
        // `split` is not read: it lists the pieces that are partly something else as well. The piece that
        // keeps its id keeps its mark unless a merge below says otherwise, and every new one is in `created`.
        for (f, origins) in &c.created {
            pay(1 + origins.iter().count())?;
            if let Some(end) = one(origins.iter().map(vote)) {
                add.push((*f, end));
            } else if origins.iter().any(|o| mine(o).is_some()) && made.face(*f).is_some() {
                whole = false;
            }
        }
        for m in &c.merged {
            pay(1 + m.absorbed.len() + m.taken.len())?;
            let old = || core::iter::once(&m.survivor).chain(&m.absorbed);
            let all = old().map(|f| self.get(*f)).chain(m.taken.iter().map(vote));
            if let Some(end) = one(all) {
                add.push((m.survivor, end));
            } else if made.face(m.survivor).is_some()
                && (old().any(|f| self.get(*f).is_some())
                    || m.taken.iter().any(|o| mine(o).is_some()))
            {
                whole = false;
                gone.push(m.survivor);
            }
            gone.extend(&m.absorbed);
        }
        pay(c.removed.len())?;
        gone.extend(&c.removed);
        for f in gone {
            self.remove(f);
        }
        for (f, end) in add {
            if made.face(f).is_some() {
                self.insert(f, end);
            }
        }
        Ok(whole)
    }
}

impl Walled {
    /// Takes these over a Boolean that kept the region behind a wall, whose solid was operand 1: what it
    /// made of that solid alone, the wall cut.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn cut(
        &mut self,
        changes: &Changes,
        made: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let c = &changes.faces;
        let mut wall = Self::default();
        let made_of = c.created.iter().map(|(_, o)| o.iter());
        for o in made_of.flatten() {
            budget.charge(1)?;
            stop.check()?;
            if let Origin::Operand(k, Entity::Face(f)) = o
                && k.raw() == 1
            {
                wall.insert(*f, ());
            }
        }
        self.carry(changes, made, &wall, budget, stop)?;
        Ok(())
    }
}

/// The one end all of `votes` name, if they do.
fn one<K: Copy + Eq>(mut votes: impl Iterator<Item = Option<K>>) -> Option<K> {
    let first = votes.next()??;
    votes.all(|v| v == Some(first)).then_some(first)
}

/// The shared sections that stand free of the body until the round they are shared with is added.
pub(super) struct Waiting<'a> {
    pairs: &'a BTreeMap<End, End>,
    sides: Sides,
    /// The rounds added so far.
    added: BTreeSet<usize>,
}

impl<'a> Waiting<'a> {
    pub(super) const fn new(pairs: &'a BTreeMap<End, End>) -> Self {
        Self {
            pairs,
            sides: Sides {
                of: BTreeMap::new(),
                at: BTreeMap::new(),
            },
            added: BTreeSet::new(),
        }
    }

    /// Reads the union `changes`, `made` its body, that added the regions of the rounds `members`
    /// with the shared sections `new`, `free` the sides of them it left alone ([`lips`]). `false`
    /// where a side stands free that may not: one that is no shared section, or one shared with a
    /// round that is in.
    pub(super) fn added(
        &mut self,
        (changes, made): (&Changes, &Brep),
        (members, new): (&[usize], &Sides),
        free: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if !self.sides.follow(changes, made, new, budget, stop)? {
            return Ok(false);
        }
        self.added.extend(members);
        for &m in members {
            pay(1, budget, stop)?;
            // what the round's own sections leave of those they were to cover
            let left = [(m, 0), (m, 1)]
                .iter()
                .filter_map(|e| self.pairs.get(e))
                .any(|e| self.sides.at.contains_key(e));
            if left {
                return Ok(false);
            }
        }
        for f in free {
            pay(1, budget, stop)?;
            let waits = self
                .sides
                .get(*f)
                .and_then(|e| self.pairs.get(&e))
                .is_some_and(|(next, _)| !self.added.contains(next));
            if !waits {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether no side waits.
    pub(super) fn is_done(&self) -> bool {
        self.sides.is_empty()
    }
}

/// What of the body a region's side may lie on or run on from: its net faces' surfaces, and the
/// rounds' ends on a net end face's cylinder, by round.
pub(super) struct Beside<'a> {
    nets: Vec<&'a Surface>,
    ends: BTreeMap<usize, Vec<&'a NetEnd>>,
}

impl<'a> Beside<'a> {
    pub(super) fn of(
        body: &'a Brep,
        net_ends: &'a [NetEnd],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut nets = Vec::new();
        for f in body.faces() {
            pay(1, budget, stop)?;
            if matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
                nets.push(f.surface());
            }
        }
        let mut ends: BTreeMap<usize, Vec<&NetEnd>> = BTreeMap::new();
        for e in net_ends {
            pay(1, budget, stop)?;
            ends.entry(e.round).or_default().push(e);
        }
        Ok(Self { nets, ends })
    }
}

/// The faces of `made` that the union that added `tool` (`changes`, operand 1) made of the tool
/// alone, no round's: the sides of a region the body does not cover. A side on one of the body's
/// net faces lies on the body's own band ([`super::band_cap`]), and one on the cylinder a net end
/// face stands for where that cylinder ended its round (row PF6974) runs on from the body's own
/// face: on an end face that is no net the two are one face. Nor is one that a wall the region was kept
/// behind cut ([`Walled`]), all of it: that is the body's own side carried on, a face apart from it where
/// the round comes between the two (row PF13512). It is told by the cut that made it, never by where it
/// lies: a side of another region close to that wall is asked as any other. What hangs over has a side on
/// the round's support as well.
pub(super) fn lips(
    (changes, made): (&Changes, &Brep),
    tool: &Tool,
    beside: &Beside<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, InsertError> {
    let of_a_side = |o: &Origin| match o {
        Origin::Operand(k, Entity::Face(f)) if k.raw() == 1 => {
            tool.faces.get(f).is_none_or(|(_, round)| !round)
        }
        _ => false,
    };
    let mut out = Vec::new();
    for (id, origins) in &changes.faces.created {
        pay(1 + origins.iter().count(), budget, stop)?;
        if origins.iter().next().is_none() || !origins.iter().all(of_a_side) {
            continue;
        }
        let Some(face) = made.face(*id) else {
            continue;
        };
        if matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
            pay(beside.nets.len(), budget, stop)?;
            if beside.nets.contains(&face.surface()) {
                continue;
            }
        }
        // (its origins are paid for above)
        let cut = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if tool.walled.get(*f).is_some());
        if origins.iter().all(cut) {
            continue;
        }
        let mut ended = false;
        if !beside.ends.is_empty() {
            for m in &tool.members {
                let ends = beside.ends.get(m).map_or(&[][..], Vec::as_slice);
                pay(1 + ends.len(), budget, stop)?;
                ended |= ends.iter().any(|e| e.made(face, tol));
            }
        }
        if !ended {
            out.push(*id);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Document, Operand, Origins};
    use scx_make::{Turn, revolve};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    fn v(k: usize) -> VertexId {
        VertexId::from_raw(u32::try_from(k).unwrap())
    }

    /// The paired ends of `n` links in a closed chain, link `k` from vertex `k` to the next.
    fn ring(n: usize, budget: &mut Budget, stop: &Stop) -> Result<BTreeMap<End, End>, InsertError> {
        let joins = (0..n).map(v).collect();
        let links = (0..n).map(|k| (0, [v(k), v((k + 1) % n)]));
        pairs((&joins, &BTreeSet::new()), links, budget, stop)
    }

    /// A half ring about z, from (6, 0) over y > 0 to (-6, 0), 2 wide and 1 high.
    fn half_ring() -> Brep {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let p = [[6.0, 0.0], [8.0, 0.0], [8.0, 1.0], [6.0, 1.0]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|k| Segment::line(p[k], p[(k + 1) % 4]))
            .collect();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        // the half plane x > 0, z up; turned about its own y
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let turn = Turn::Partial {
            from: 0.0,
            to: core::f64::consts::PI,
        };
        revolve(&region, &frame, turn, &mut cx).unwrap().body
    }

    /// Both ends of a half circle lie in one plane and look out of the region the same way. The
    /// section of the end that is shared is that end's alone.
    #[test]
    fn a_half_circles_ends_are_told_apart() {
        let w = half_ring();
        let axis = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let end = |x: f64| Section {
            at: Point3::new(x, 0.0, 0.0),
            out: Vec3::new(0.0, -1.0, 0.0),
            about: Some(axis),
        };
        let read = |ends| on_sections(&w, ends, 1e-5, &mut Budget::unlimited(), &Stop::new());
        let side = |f: FaceId| {
            let start = w.face(f).unwrap().uses().next().unwrap().start();
            start.point().x > 0.0
        };
        let both = read([Some(end(6.0)), Some(end(-6.0))]).unwrap();
        let mut told: Vec<(bool, usize)> = both.iter().map(|(f, k)| (side(*f), *k)).collect();
        told.sort_unstable();
        assert_eq!(told, [(false, 1), (true, 0)]);
        for (k, ends) in [[Some(end(6.0)), None], [None, Some(end(-6.0))]]
            .into_iter()
            .enumerate()
        {
            let one = read(ends).unwrap();
            let told: Vec<(bool, usize)> = one.iter().map(|(f, k)| (side(*f), *k)).collect();
            assert_eq!(told, [(k == 0, k)]);
        }
        // a plane that leans by less than the normals tell, through a point far out in the
        // section's plane, stands 5e-5 off it here
        let far = Section {
            at: Point3::new(1e5, 0.0, 0.0),
            out: Vec3::new(5e-10, -1.0, 0.0),
            about: None,
        };
        assert!(read([Some(far), None]).unwrap().is_empty());
    }

    /// A body to read steps on: its first faces stand for the faces a union made.
    struct Steps {
        body: Brep,
        faces: Vec<FaceId>,
    }

    impl Steps {
        fn new() -> Self {
            let body = half_ring();
            let faces = body.faces().map(scx_brep::Face::id).collect();
            Self { body, faces }
        }

        /// A union that made face `f` of `origins`, and took away the faces `gone`.
        fn changes(&self, made: &[(usize, Vec<Origin>)], gone: &[usize]) -> Changes {
            let mut c = Changes::default();
            let list = made
                .iter()
                .map(|(f, o)| (self.faces[*f], Origins::new(o.clone())));
            c.faces.created = list.collect();
            c.faces.removed = gone.iter().map(|f| self.faces[*f]).collect();
            c
        }
    }

    /// The tool's face `f`.
    fn tool(f: u32) -> Origin {
        Origin::Operand(Operand::from_raw(1), Entity::Face(FaceId::from_raw(f)))
    }

    /// The sections `(face, end)` of a tool.
    fn cut(at: &[(u32, End)]) -> Sides {
        let mut s = Sides::default();
        for (f, end) in at {
            s.insert(FaceId::from_raw(*f), *end);
        }
        s
    }

    /// A half circle that runs on into the next round at one end and stops at the other, whichever
    /// is added first. Its shared section waits; its other end's side is refused at once, before
    /// any later region could take it away. Tool face 1 is the shared section, tool face 2 the
    /// side at the other end.
    #[test]
    fn a_half_circle_waits_at_its_shared_end_alone() {
        let s = Steps::new();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let joins = [v(1)].into();
        for (half, next) in [(0, 1), (1, 0)] {
            // the half circle ends at v1, where the next starts
            let ends = if half == 0 {
                [(0, [v(0), v(1)]), (0, [v(1), v(2)])]
            } else {
                [(0, [v(1), v(2)]), (0, [v(0), v(1)])]
            };
            let pairs = pairs(
                (&joins, &BTreeSet::new()),
                ends.into_iter(),
                &mut budget,
                &stop,
            )
            .unwrap();
            assert_eq!(pairs.get(&(half, 1)), Some(&(next, 0)));
            assert_eq!(pairs.len(), 2);
            let own = cut(&[(1, (half, 1))]);
            // (what the half circle's union leaves free, whether it may)
            for (free, stands) in [(vec![1], true), (vec![2], false), (vec![1, 2], false)] {
                let made: Vec<_> = free
                    .iter()
                    .enumerate()
                    .map(|(k, f)| (k, vec![tool(*f)]))
                    .collect();
                let c = s.changes(&made, &[]);
                let lips: Vec<FaceId> = (0..free.len()).map(|k| s.faces[k]).collect();
                let step = (&c, &s.body);
                let mut w = Waiting::new(&pairs);
                let first = w.added(step, (&[half], &own), &lips, &mut budget, &stop);
                assert_eq!(first.unwrap(), stands, "{half} first: {free:?}");
                // the next round in before it: nothing may stand
                let mut w = Waiting::new(&pairs);
                let none = Changes::default();
                let other = cut(&[(1, (next, 0))]);
                let before = w.added((&none, &s.body), (&[next], &other), &[], &mut budget, &stop);
                assert!(before.unwrap());
                let after = w.added(step, (&[half], &own), &lips, &mut budget, &stop);
                assert!(!after.unwrap(), "{next} first: {free:?}");
            }
        }
    }

    /// A side that waits is read when the round it is shared with is in: gone, it is done; a part
    /// of it left is refused then, as is one that ran together with another face before.
    #[test]
    fn a_waiting_side_is_read_when_the_next_round_is_in() {
        let s = Steps::new();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let links = [(0, [v(0), v(1)]), (0, [v(1), v(2)]), (1, [v(3), v(4)])];
        let pairs = pairs(
            (&[v(1)].into(), &BTreeSet::new()),
            links.into_iter(),
            &mut budget,
            &stop,
        )
        .unwrap();
        let waiting = || {
            let mut w = Waiting::new(&pairs);
            let c = s.changes(&[(0, vec![tool(1)])], &[]);
            let own = cut(&[(1, (0, 1))]);
            let ok = w.added(
                (&c, &s.body),
                (&[0], &own),
                &[s.faces[0]],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert!(ok.unwrap() && !w.is_done());
            w
        };
        let mut step = |w: &mut Waiting<'_>, c: &Changes, round: usize| {
            let own = cut(&[]);
            w.added((c, &s.body), (&[round], &own), &[], &mut budget, &stop)
                .unwrap()
        };
        let f0 = Origin::Face(s.faces[0]);
        // covered, and left as it stands
        let mut w = waiting();
        assert!(step(&mut w, &s.changes(&[], &[0]), 1) && w.is_done());
        assert!(!step(&mut waiting(), &Changes::default(), 1));
        // a part of it left, under another name
        assert!(!step(&mut waiting(), &s.changes(&[(1, vec![f0])], &[0]), 1));
        // another round between: it waits on, in part, and what is left is still read
        let mut w = waiting();
        assert!(step(&mut w, &s.changes(&[(1, vec![f0])], &[0]), 2) && !w.is_done());
        assert!(!step(&mut w, &Changes::default(), 1));
        // run together with a face of the body, or of the other round
        for with in [Origin::Face(s.faces[2]), tool(7)] {
            let c = s.changes(&[(1, vec![f0, with])], &[0]);
            assert!(!step(&mut waiting(), &c, 2), "{with:?}");
        }
    }

    /// The pairs of a closed chain of many links, and a union that made many faces, cost what they
    /// hold: a side refused last is found, a short grant is spent and a stop is heard on the way.
    #[test]
    fn many_links_and_faces_are_read_once() {
        let n = 4_000;
        let mut budget = Budget::unlimited();
        let all = ring(n, &mut budget, &Stop::new()).unwrap();
        assert_eq!(all.len(), 2 * n);
        assert!(budget.used() <= 2 * n as u64, "{}", budget.used());
        let stopped = Stop::new();
        stopped.set();
        let short = || Budget::new(n as u64 / 2);
        assert!(matches!(
            ring(n, &mut short(), &Stop::new()),
            Err(InsertError::Exhausted(_))
        ));
        assert!(matches!(
            ring(n, &mut Budget::unlimited(), &stopped),
            Err(InsertError::Stopped)
        ));

        // face 0 made of one shared section over and over, the last time of a side as well
        let s = Steps::new();
        let own = cut(&[(1, (0, 1))]);
        let mut made = vec![(0, vec![tool(1)]); n];
        let read = |made: &[(usize, Vec<Origin>)], budget: &mut Budget, stop: &Stop| {
            let mut w = Waiting::new(&all);
            let free: Vec<FaceId> = made.iter().map(|(f, _)| s.faces[*f]).collect();
            let c = s.changes(made, &[]);
            w.added((&c, &s.body), (&[0], &own), &free, budget, stop)
        };
        let mut budget = Budget::unlimited();
        assert!(read(&made, &mut budget, &Stop::new()).unwrap());
        assert!(budget.used() <= 4 * n as u64, "{}", budget.used());
        made.push((1, vec![tool(2)]));
        assert!(!read(&made, &mut Budget::unlimited(), &Stop::new()).unwrap());
        assert!(matches!(
            read(&made, &mut short(), &Stop::new()),
            Err(InsertError::Exhausted(_))
        ));
        assert!(matches!(
            read(&made, &mut Budget::unlimited(), &stopped),
            Err(InsertError::Stopped)
        ));
    }

    /// `size` from the corner `at`, along the axes.
    fn bar(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let [x, y, z] = at;
        let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let size = size.map(scx_num::units::Length::from_mm);
        scx_make::block(&frame, size, cx).unwrap().body
    }

    /// A region's top, cut by a wall, is parted in two by a post of the tool's other member, whose own top
    /// runs on from one of the two parts. That part is a lip, whether it has kept the face's id (`x` = 4)
    /// or is new (`x` = -2), and the other is none. With the post alone both are the wall's. A shared
    /// section is followed in the same way (row PF13512).
    #[test]
    fn a_side_partly_another_regions_is_no_walls() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut free = Budget::unlimited();
        let tol = doc.resolution().approx().mm();
        let tops = |b: &Brep| -> Vec<FaceId> {
            let level = |z: f64| (z - 1.0).abs() <= tol;
            let on = |f: &scx_brep::Face| f.uses().all(|u| level(u.start().point().z));
            b.faces()
                .filter(|f| on(f))
                .map(scx_brep::Face::id)
                .collect()
        };
        // (the two members run together only within y from 0 to 2)
        let wide = |b: &Brep, f: FaceId| {
            let mut uses = b.face(f).unwrap().uses();
            uses.any(|u| u.start().point().y < -tol)
        };
        for (slab, swapped) in [Some(4.0), Some(-2.0), None]
            .into_iter()
            .flat_map(|x| [(x, false), (x, true)])
        {
            let long = bar([0.0; 3], [10.0, 2.0, 2.0], &mut cx);
            let under = bar([-2.0, -2.0, -1.0], [14.0, 6.0, 2.0], &mut cx);
            let cut = boolean(&long, &under, BooleanOp::Intersect, &mut cx).unwrap();
            let mut walled = Walled::default();
            walled
                .cut(&cut.changes, &cut.body, &mut free, &stop)
                .unwrap();
            let top = tops(&cut.body);
            assert_eq!(walled.of.keys().copied().collect::<Vec<_>>(), top);
            let mut shared = Sides::default();
            shared.insert(top[0], (0, 1));
            let mut other = bar([4.0, -1.0, 0.25], [2.0, 4.0, 1.75], &mut cx);
            if let Some(x) = slab {
                let slab = bar([x, -1.0, 0.25], [8.0, 4.0, 0.75], &mut cx);
                other = boolean(&slab, &other, BooleanOp::Union, &mut cx)
                    .unwrap()
                    .body;
            }
            let of = |b: &Brep, m: usize| b.faces().map(|f| (f.id(), (m, false))).collect();
            let of_cut = of(&cut.body, 0);
            let a = (cut.body, of_cut, (shared, walled));
            let of_other = of(&other, 1);
            let b = (other, of_other, (Sides::default(), Walled::default()));
            let (a, b) = if swapped { (b, a) } else { (a, b) };
            let (body, faces, (sides, walled)) =
                super::super::united(a, b, &[], 0, &mut free, &mut cx).unwrap();
            let parts = tops(&body);
            let mixed = parts.iter().filter(|f| wide(&body, **f)).count();
            assert_eq!((parts.len(), mixed), (2, usize::from(slab.is_some())));
            for f in parts {
                let pure = !wide(&body, f);
                let told = (walled.get(f), sides.get(f));
                let want = (pure.then_some(()), pure.then_some((0, 1)));
                assert_eq!(told, want, "{slab:?} {swapped} {f:?}");
            }
            let tool = Tool {
                members: vec![0, 1],
                body,
                faces,
                sides,
                walled,
            };
            let plate = bar([-5.0, -5.0, -1.0], [22.0, 12.0, 1.5], &mut cx);
            let done = boolean(&plate, &tool.body, BooleanOp::Union, &mut cx).unwrap();
            let beside = Beside::of(&plate, &[], &mut free, &stop).unwrap();
            let step = (&done.changes, &done.body);
            let lips = lips(step, &tool, &beside, tol, &mut free, &stop).unwrap();
            let parts = tops(&done.body);
            assert_eq!(parts.len(), 2);
            for f in parts {
                let lip = wide(&done.body, f);
                assert_eq!(lips.contains(&f), lip, "{slab:?} {swapped} {f:?}");
            }
        }
    }

    /// Two regions in one tool stand out over a plate. A wall of radius 20 cut the first; the side of the
    /// second lies on a cylinder three quarters of the tolerance off it in place and in radius, so that it
    /// stands one and a half out. Only what the wall cut is let off, also where a rib of the body parts it in two, whichever
    /// region comes first (row PF13512).
    #[test]
    fn a_side_is_let_off_by_the_wall_that_cut_it() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut free = Budget::unlimited();
        let tol = doc.resolution().approx().mm();
        let by = 0.75 * tol;
        for swapped in [false, true] {
            for ribbed in [false, true] {
                let mut region = |y: f64, off: f64, m: usize| {
                    let w = bar([10.0, y, 0.0], [14.0, 2.0, 1.0], &mut cx);
                    let at = Point3::new(off, 0.0, 0.0);
                    let size = (20.0 + off, 0.0);
                    let mut all = Budget::unlimited();
                    let cut = super::super::cut_by_cone(
                        &w,
                        at,
                        at,
                        Vec3::Z,
                        size,
                        true,
                        &mut all,
                        &mut cx,
                    );
                    let cut = cut.unwrap().unwrap();
                    let mut walled = Walled::default();
                    // (the second's is another region's side, no wall's)
                    if off == 0.0 {
                        walled
                            .cut(&cut.changes, &cut.body, &mut Budget::unlimited(), &stop)
                            .unwrap();
                        assert_eq!(walled.of.len(), 1);
                    }
                    let faces = cut.body.faces().map(|f| (f.id(), (m, false))).collect();
                    (cut.body, faces, (Sides::default(), walled))
                };
                let (a, b) = if swapped {
                    (region(5.0, by, 0), region(-1.0, 0.0, 1))
                } else {
                    (region(-1.0, 0.0, 0), region(5.0, by, 1))
                };
                let (body, faces, (sides, walled)) =
                    super::super::united(a, b, &[], 0, &mut free, &mut cx).unwrap();
                let tool = Tool {
                    members: vec![0, 1],
                    body,
                    faces,
                    sides,
                    walled,
                };
                let mut plate = bar([0.0, -4.0, -1.0], [19.0, 12.0, 1.5], &mut cx);
                if ribbed {
                    let rib = bar([0.0, -0.25, -1.0], [30.0, 0.5, 3.0], &mut cx);
                    plate = boolean(&plate, &rib, BooleanOp::Union, &mut cx)
                        .unwrap()
                        .body;
                }
                let done = boolean(&plate, &tool.body, BooleanOp::Union, &mut cx).unwrap();
                let beside = Beside::of(&plate, &[], &mut free, &stop).unwrap();
                let step = (&done.changes, &done.body);
                let lips = lips(step, &tool, &beside, tol, &mut free, &stop).unwrap();
                let round = |wide: bool| -> Vec<FaceId> {
                    let on = |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() > 20.0 + 0.5 * by) == wide);
                    let of = done.body.faces().filter(|f| on(f.surface()));
                    of.map(scx_brep::Face::id).collect()
                };
                let (cut, near) = (round(false), round(true));
                assert_eq!((cut.len(), near.len()), (1 + usize::from(ribbed), 1));
                assert!(cut.iter().all(|f| !lips.contains(f)), "{swapped} {ribbed}");
                assert!(near.iter().all(|f| lips.contains(f)), "{swapped} {ribbed}");
            }
        }
    }
}
