// Written for solidcorex. Apache-2.0.
//! Which round left which edge, where several rounds between the same two faces go all the way
//! round and no other face stands beside them: both mouths of a cross hole, the two edges of a ring
//! cut by a leaning plane (issue 2828).
//!
//! A wall that closes on itself has a seam, and the seam that ended at a round ends, with the round
//! off and the faces moved, at the edge the round left. The seam keeps its id through both steps.
//! Which of its two ends is which is told by the way it runs ([`same_end`]); no curve is compared
//! with another.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Changes, Edge, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};

use super::Carried;
use super::feet::pay;
use crate::error::OffsetError;

/// The line of edges each round left, for the rounds whose seams tell it. Lines are numbered.
#[derive(Debug, Default)]
pub(super) struct Ended {
    /// The line each round left: no two rounds have the same.
    own: BTreeMap<FaceId, usize>,
    /// The line each edge is of.
    of: BTreeMap<EdgeId, usize>,
}

/// The lines found so far, and the line through each vertex between two supports.
#[derive(Default)]
struct Lines {
    of: BTreeMap<EdgeId, usize>,
    through: BTreeMap<([FaceId; 2], VertexId), usize>,
    /// Which of a pair of supports each face of the moved body is, a cut one's pieces too.
    sides: BTreeMap<[FaceId; 2], BTreeMap<FaceId, usize>>,
    count: usize,
}

impl Ended {
    /// Reads the seams at each of `carried` that shares both its supports with another, and follows
    /// the edges between the two supports from where they end now. A seam that was cut or is gone, or
    /// that ends on no such edge now (a mouth that shrank clear of it), tells nothing. A round is left
    /// out, not told, where no seam tells, where two of them end on two lines, and where another round
    /// has the same line. A unit is paid for each round, and for each use, vertex and
    /// edge before it is looked at.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    pub(super) fn read(
        body: &Brep,
        (moved, changes): (&Brep, &Changes),
        carried: &[Carried],
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Self, OffsetError> {
        let key = |c: &Carried| {
            let [a, b] = c.supports;
            [a.min(b), a.max(b)]
        };
        let mut sharing: BTreeMap<[FaceId; 2], usize> = BTreeMap::new();
        for c in carried {
            pay((budget, stop))?;
            *sharing.entry(key(c)).or_default() += 1;
        }
        let mut lines = Lines::default();
        // the rounds of each line, and the line of each round
        let mut rounds: BTreeMap<usize, usize> = BTreeMap::new();
        let mut own: BTreeMap<FaceId, usize> = BTreeMap::new();
        for c in carried {
            pay((budget, stop))?;
            let several = sharing.get(&key(c)).is_some_and(|n| *n > 1);
            if !several {
                continue;
            }
            let mut on: BTreeSet<usize> = BTreeSet::new();
            for v in seams_end(body, (moved, changes), c, (budget, stop))? {
                on.extend(lines.follow((moved, changes), key(c), v, (budget, stop))?);
            }
            if let (Some(line), true) = (on.first(), on.len() == 1)
                && own.insert(c.face, *line).is_none()
            {
                *rounds.entry(*line).or_default() += 1;
            }
        }
        own.retain(|_, line| rounds.get(line) == Some(&1));
        Ok(Self { own, of: lines.of })
    }

    /// The line the round `f` left; `None` where no seam tells.
    pub(super) fn piece(&self, f: FaceId) -> Option<usize> {
        self.own.get(&f).copied()
    }

    /// Whether edge `e` is of the line the round `f` left; `None` where no seam tells, or `e` is of no
    /// line that was followed.
    pub(super) fn left(&self, f: FaceId, e: EdgeId) -> Option<bool> {
        Some(self.piece(f)? == *self.of.get(&e)?)
    }

    /// Which of `pieces` each line is; `None` for a line that is in several. A unit is paid for each
    /// edge before it is looked up; nothing where no round was told.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    pub(super) fn among<'e>(
        &self,
        pieces: impl Iterator<Item = &'e [EdgeId]>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<BTreeMap<usize, Option<usize>>, OffsetError> {
        let mut out: BTreeMap<usize, Option<usize>> = BTreeMap::new();
        if self.own.is_empty() {
            return Ok(out);
        }
        for (i, piece) in pieces.enumerate() {
            for e in piece {
                pay((budget, stop))?;
                let Some(line) = self.of.get(e) else { continue };
                let at = out.entry(*line).or_insert(Some(i));
                if *at != Some(i) {
                    *at = None;
                }
            }
        }
        Ok(out)
    }
}

/// Where the seams of `c`'s supports that ended at `c` end now, those that are still whole.
fn seams_end(
    body: &Brep,
    (moved, changes): (&Brep, &Changes),
    c: &Carried,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<BTreeSet<VertexId>, OffsetError> {
    let mut seen: BTreeSet<VertexId> = BTreeSet::new();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    let Some(face) = body.face(c.face) else {
        return Ok(ends);
    };
    for u in face.uses() {
        for v in u.edge().ends() {
            pay((budget, stop))?;
            let Some(at) = body.vertex(v).filter(|_| seen.insert(v)) else {
                continue;
            };
            for seam in at.edges() {
                pay((budget, stop))?;
                if !is_seam_of(&seam, c.supports) {
                    continue;
                }
                let id = seam.id();
                let now = moved
                    .edge(id)
                    .filter(|_| changes.edges.split_of(id).is_none());
                ends.extend(now.and_then(|now| same_end(body, &seam, v, moved, &now)));
            }
        }
    }
    Ok(ends)
}

impl Lines {
    /// The line through the vertex `from` of `moved` of edges between the two `supports`, every edge
    /// that hangs together with it; `None` where none ends there. A line is followed once.
    fn follow(
        &mut self,
        (moved, changes): (&Brep, &Changes),
        supports: [FaceId; 2],
        from: VertexId,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<usize>, OffsetError> {
        pay((budget, stop))?;
        if let Some(line) = self.through.get(&(supports, from)) {
            return Ok(Some(*line));
        }
        let line = self.count;
        let sides = match self.sides.entry(supports) {
            Entry::Occupied(read) => read.into_mut(),
            Entry::Vacant(new) => {
                let mut sides = BTreeMap::new();
                for (i, s) in supports.into_iter().enumerate() {
                    sides.insert(s, i);
                    for f in changes.faces.split_of(s).iter().flat_map(|cut| &cut.pieces) {
                        pay((budget, stop))?;
                        sides.insert(*f, i);
                    }
                }
                new.insert(sides)
            }
        };
        let mut some = false;
        let mut open = vec![from];
        while let Some(v) = open.pop() {
            pay((budget, stop))?;
            let Some(at) = moved.vertex(v) else { continue };
            if self.through.insert((supports, v), line).is_some() {
                continue;
            }
            for e in at.edges() {
                pay((budget, stop))?;
                let mut fins = e.fins().map(|n| sides.get(&n.face).copied());
                let (a, b, none) = (fins.next(), fins.next(), fins.next());
                let between = matches!((a, b), (Some(Some(a)), Some(Some(b))) if a != b);
                if between && none.is_none() {
                    some = true;
                    self.of.insert(e.id(), line);
                    open.extend(e.ends().into_iter().filter(|w| *w != v));
                }
            }
        }
        if !some {
            self.through.remove(&(supports, from));
            return Ok(None);
        }
        self.count += 1;
        Ok(Some(line))
    }
}

/// Whether both uses of `edge` are on one of `faces`.
fn is_seam_of(edge: &Edge<'_>, faces: [FaceId; 2]) -> bool {
    let mut fins = edge.fins().map(|n| n.face);
    let (a, b, none) = (fins.next(), fins.next(), fins.next());
    a.is_some_and(|a| faces.contains(&a)) && a == b && none.is_none()
}

/// The end of `now`, the seam `was` after the move, that is `v`'s. The seam may be written the other
/// way round now; its ends are paired so that it still runs the way it ran, less than a right angle
/// off from end to end. Moving it along, or longer or shorter, does not change that. A move that turns
/// a seam by more than a right angle would exchange its ends, which is not noticed here. A straight seam
/// of a wall that moves along its own normals keeps its direction; for a curved one it is taken to hold,
/// not proved. `None` for a seam that closes on itself, or
/// that lies square to where it lay.
fn same_end(
    body: &Brep,
    was: &Edge<'_>,
    v: VertexId,
    moved: &Brep,
    now: &Edge<'_>,
) -> Option<VertexId> {
    let ([a, b], [p, q]) = (was.ends(), now.ends());
    if a == b || p == q {
        return None;
    }
    let along = body.vertex(b)?.point() - body.vertex(a)?.point();
    let new = moved.vertex(q)?.point() - moved.vertex(p)?.point();
    let way = along.dot(new);
    if way > 0.0 {
        Some(if v == a { p } else { q })
    } else if way < 0.0 {
        Some(if v == a { q } else { p })
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_blend::{BlendAsk, Size as AskSize};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, PlainCx};
    use scx_brep::{Document, Split};
    use scx_num::extent3d::Extent3d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;
    use scx_surface::blend::Section;

    use super::super::Route;
    use super::*;

    /// A bar along x with `holes` holes through it along z, and the same with every mouth rounded.
    /// The rounded one keeps the ids of walls and seams, so the sharp one stands for the body after
    /// the rounds came off.
    fn bars(holes: u32, cx: &mut Cx<'_>) -> (Brep, Brep) {
        let mm = Length::from_mm;
        let along = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let long = 10.0 * f64::from(holes);
        let mut sharp = scx_make::cylinder(&along, mm(6.0), mm(long), cx)
            .unwrap()
            .body;
        for i in 0..holes {
            let at = Point3::new(10.0 * f64::from(i) + 5.0, 0.0, -10.0);
            let up = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let hole = scx_make::cylinder(&up, mm(2.0), mm(20.0), cx).unwrap();
            sharp = boolean(&sharp, &hole.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let round_wall =
            |f: FaceId| matches!(sharp.face(f).unwrap().surface(), Surface::Cylinder(_));
        let mouths = sharp
            .edges()
            .filter(|e| {
                let on: BTreeSet<FaceId> = e.fins().map(|n| n.face).collect();
                on.len() == 2 && on.into_iter().all(round_wall)
            })
            .map(Edge::id)
            .collect();
        let ask = BlendAsk {
            edges: mouths,
            size: AskSize::Radius(mm(0.5)),
            section: Section::Circle,
        };
        let rounded = scx_blend::blend(&sharp, &[ask], cx).unwrap().done.body;
        (sharp, rounded)
    }

    /// The rounds of `rounded`, each between its two walls.
    fn carried(sharp: &Brep, rounded: &Brep) -> Vec<Carried> {
        let new = |f: FaceId| sharp.face(f).is_none();
        rounded
            .faces()
            .filter(|f| new(f.id()))
            .map(|f| {
                let walls: BTreeSet<FaceId> = f
                    .uses()
                    .flat_map(|u| u.edge().fins().map(|n| n.face))
                    .filter(|g| !new(*g))
                    .collect();
                let walls: Vec<FaceId> = walls.into_iter().collect();
                Carried {
                    face: f.id(),
                    supports: walls.try_into().unwrap(),
                    size: AskSize::Radius(Length::from_mm(0.5)),
                    section: Section::Circle,
                    route: Route::Reblend,
                    linked: false,
                    picked: false,
                    stretches: None,
                }
            })
            .collect()
    }

    fn read(
        (sharp, rounded): &(Brep, Brep),
        changes: &Changes,
        rounds: &[Carried],
        limit: u64,
        stop: &Stop,
    ) -> (Result<Ended, OffsetError>, u64) {
        let mut budget = Budget::new(limit);
        let told = Ended::read(rounded, (sharp, changes), rounds, (&mut budget, stop));
        (told, budget.used())
    }

    #[test]
    fn each_mouth_is_told_its_own_line_in_any_order() {
        let doc = Document::default();
        let both = bars(2, &mut PlainCx::new().cx(&doc));
        let (sharp, rounded) = &both;
        let mut rounds = carried(sharp, rounded);
        assert_eq!(rounds.len(), 4);
        for turned in [false, true] {
            if turned {
                rounds.reverse();
                for c in &mut rounds {
                    c.supports.reverse();
                }
            }
            let ended = read(&both, &Changes::default(), &rounds, u64::MAX, &Stop::new());
            let ended = ended.0.unwrap();
            for c in &rounds {
                // the round lies over its own mouth: above the axis, or below it
                let above = |b: Extent3d| b.min().z + b.max().z > 0.0;
                let up = above(rounded.face(c.face).unwrap().bounding_box().unwrap());
                let lines: Vec<_> = sharp
                    .edges()
                    .filter(|e| c.supports.iter().all(|s| e.fins().any(|n| n.face == *s)))
                    .collect();
                assert!(lines.len() >= 2);
                for e in lines {
                    let own = above(e.bounding_box().unwrap()) == up;
                    assert_eq!(ended.left(c.face, e.id()), Some(own));
                }
            }
        }
    }

    #[test]
    fn a_seam_that_was_cut_tells_nothing() {
        let doc = Document::default();
        let both = bars(1, &mut PlainCx::new().cx(&doc));
        let rounds = carried(&both.0, &both.1);
        let mut changes = Changes::default();
        for e in both.0.edges() {
            changes.edges.split.push(Split {
                from: e.id(),
                pieces: vec![e.id()],
            });
        }
        changes.edges.split.sort_by_key(|s| s.from);
        let ended = read(&both, &changes, &rounds, u64::MAX, &Stop::new());
        let ended = ended.0.unwrap();
        assert!(rounds.iter().all(|c| ended.piece(c.face).is_none()));
    }

    /// The work grows with the rounds, every unit of it is asked for before it is done, and a stop comes
    /// before the first.
    #[test]
    fn the_work_is_paid_and_grows_with_the_rounds() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (mut used, go) = (Vec::new(), Stop::new());
        for holes in [2, 8] {
            let both = bars(holes, &mut plain.cx(&doc));
            let rounds = carried(&both.0, &both.1);
            let none = Changes::default();
            let (told, all) = read(&both, &none, &rounds, u64::MAX, &Stop::new());
            assert_eq!(told.unwrap().own.len(), rounds.len());
            assert!(read(&both, &none, &rounds, all, &Stop::new()).0.is_ok());
            for short in 0..all {
                let told = read(&both, &none, &rounds, short, &Stop::new()).0;
                assert!(
                    matches!(told, Err(OffsetError::Exhausted)),
                    "{short} of {all}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let (told, spent) = read(&both, &none, &rounds, u64::MAX, &stop);
            assert!(matches!(told, Err(OffsetError::Stopped)));
            assert_eq!(spent, 0);
            let ended = read(&both, &none, &rounds, u64::MAX, &Stop::new())
                .0
                .unwrap();
            let edges: Vec<EdgeId> = ended.of.keys().copied().collect();
            let most = edges.len() as u64;
            let ask = |limit, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = ended.among([edges.as_slice()].into_iter(), (&mut budget, stop));
                (got, budget.used())
            };
            let (at, spent) = ask(most, &go);
            assert_eq!((at.unwrap().len(), spent), (rounds.len(), most));
            assert!(matches!(ask(most - 1, &go).0, Err(OffsetError::Exhausted)));
            assert!(matches!(ask(most, &stop), (Err(OffsetError::Stopped), 0)));
            used.push(all);
        }
        assert_eq!(used[1], 4 * used[0], "{used:?}");
    }
}
