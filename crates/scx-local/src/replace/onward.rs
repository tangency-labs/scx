// Written for solidcorex. Apache-2.0.
//! Edges that close one after the other: one that closes only once the edge beside it has flipped (#4799).
//!
//! A bar's wall `w0` runs on into a slanted one `w1`, and its roof falls in a run `r1` between a level run `r0` and a
//! rising one `r2`. The corner of the two walls stands under `r2`. Moved out, `w1` takes it back along `w0`, past the
//! fold of `r1` and `r2`: the edge of `w0` and `r2` closes, and `w1` and `r1` meet instead ([`super::flip`]). From there
//! the corner goes on under `r1`, and past the fold of `r0` and `r1` the edge of `w0` and `r1` closes as well. By the
//! body as given it only grew shorter at its other end: nothing asked it again, and the plan left it running backwards.
//!
//! So the flips are made in the order they happen, each on the edges as the one before leaves them, and after each the
//! four edges round it are asked with their new ends. It goes on until every edge asked runs the right way. The edge
//! that a flip makes keeps the name of the one that went, until [`super::flip::build`] makes it.
//!
//! Where the corner stops on a fold, or a hair past it, the edge behind it ends with no length. It is squeezed out once
//! the flips are made, its two corners one.
//!
//! **When an edge closes** is told as in [`super::in_turn`], from one flip to the next, but for analytic planes alone:
//! every face round it is one that keeps its direction, so each corner goes evenly along a line.
//!
//! **The first edge may be one that [`Work::reshape`] sets aside.** Where the edge upright between the walls seems to
//! close as well, read by a corner that is gone by then, it gives up an edge beside it whose own faces stay. Here both
//! are asked, and the one that closes first goes.
//!
//! **Where it is not told** the flips stay as they were without this, all of them in the move, and what comes out is
//! what came out before: mostly a refusal, or a body built another way, and that one can be wrong. So it is at a face
//! round the edge that is no analytic plane (a net that lies in one is none here) or turns, a corner of more than three faces or one that a split, a
//! step or a squeeze places, two edges at one corner that close together within the tolerance or both end with no
//! length, an edge made here that closes again, a face with only three edges left, and a whole body offset inward,
//! where an edge may turn over and stay ([`super::ear`]).
//!
//! **Where a face beside the moved one can run on** past the first fold, and the face behind that fold stays, the flips
//! stay as they were too ([`Work::can_run_on`]): a wall goes out over a step down in the roof, or in under one that
//! rises again behind a valley. What comes out there is a body with a lip, and a word on it (Brett's D188), which a move
//! saved before there was a choice ([`PastEnd::AsBefore`](crate::PastEnd::AsBefore)) keeps, or a refusal.
//!
//! **Not for a space a moved face sweeps** ([`Stage::Step`]). It reaches no further than the faces beside the moved one,
//! and would stand in for the move without what lies past the second fold. Refused, the move is made without it. Only
//! where the move is to stop at the ends of those faces is that space what is asked ([`Stage::Stopping`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, FaceId, Fin, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};

use super::flip::{Around, Flip, leaves_a_lip, plane, third};
use super::joints::turn;
use super::{LocalError, Stage, Work, absent};

/// An edge as it stands on the way.
#[derive(Clone, Copy)]
struct Link {
    /// Its two faces, and which loop of each it is in.
    faces: [(FaceId, usize); 2],
    ends: [VertexId; 2],
    /// The way it runs, from its first end to its second.
    run: Vec3,
    /// A flip on the way made it.
    made: bool,
}

/// A corner that goes evenly from `from`, where it is at the part `since` of the move, to `to` at its end.
#[derive(Clone, Copy)]
struct Corner {
    since: f64,
    from: Point3,
    to: Point3,
    /// It stands where it stood in the body.
    still: bool,
}

impl Corner {
    fn at(self, part: f64) -> Point3 {
        if part <= self.since {
            return self.from;
        }
        self.from + (self.to - self.from) * ((part - self.since) / (1.0 - self.since))
    }
}

/// A point and the normal of each of four planes: of an edge's own two faces, then of the two at its ends.
type Planes = [(Point3, Vec3); 4];

/// Whether an edge closes before the end of the move.
enum Closes {
    Never,
    At(f64),
    /// It has no length at the end of the move.
    Last,
    /// It had no length to begin with.
    Untold,
}

/// What something else than the flips followed takes: the corners it places, and the edges it takes out of their loops.
pub(super) struct Settled {
    pub(super) corners: BTreeSet<VertexId>,
    pub(super) gone: BTreeSet<EdgeId>,
}

/// The edges round the flips, as the flips so far leave them.
#[derive(Default)]
struct Way {
    /// `None` for one that is no straight edge of two faces.
    edges: BTreeMap<EdgeId, Option<Link>>,
    corners: BTreeMap<VertexId, (Corner, Vec<EdgeId>)>,
    /// How many edges a loop has, without those that something else takes.
    left: BTreeMap<(FaceId, usize), usize>,
    flips: Vec<Flip>,
    /// The edges with no length at the end.
    last: BTreeSet<EdgeId>,
}

/// The flips to make in their order, and the edges to squeeze out after them, each with the corner kept and the one
/// merged into it.
#[derive(Default)]
pub(super) struct Followed {
    pub(super) flips: Vec<Flip>,
    pub(super) squeezed: Vec<(EdgeId, VertexId, VertexId)>,
}

impl Way {
    fn link(&self, e: EdgeId) -> Option<Link> {
        self.edges.get(&e).copied().flatten()
    }

    /// How far edge `e` runs its own way at the part `part` of the move.
    fn long(&self, e: EdgeId, part: f64) -> Option<f64> {
        let link = self.link(e)?;
        let [a, b] = link
            .ends
            .map(|v| self.corners.get(&v).map(|c| c.0.at(part)));
        Some((b? - a?).dot(link.run))
    }

    /// When edge `e` closes; one that ends shorter than `zone`, either way round, has no length then.
    fn closes(&self, e: EdgeId, zone: f64, tol: f64) -> Option<Closes> {
        let left = self.long(e, 1.0)?;
        if left > zone {
            return Some(Closes::Never);
        }
        let since = self
            .link(e)?
            .ends
            .map(|v| self.corners.get(&v).map(|c| c.0.since));
        let since = since[0]?.max(since[1]?);
        let was = self.long(e, since)?;
        if was <= tol {
            return Some(Closes::Untold);
        }
        Some(if left >= -zone {
            Closes::Last
        } else {
            Closes::At(since + (1.0 - since) * was / (was - left))
        })
    }

    /// The faces and edges round `e`, as [`super::flip::around`] reads them off the body.
    fn around(&self, e: EdgeId, link: Link) -> Option<Around> {
        let own = link.faces.map(|f| f.0);
        let at = |v: VertexId| {
            let others: Vec<EdgeId> = (self.corners.get(&v)?.1.iter().copied())
                .filter(|x| *x != e)
                .collect();
            let [x, y] = others[..] else { return None };
            let of = |x| Some((x, self.link(x)?.faces.map(|f| f.0)));
            third([of(x)?, of(y)?], own)
        };
        let [(s0, w0, a0), (s1, w1, a1)] = [at(link.ends[0])?, at(link.ends[1])?];
        (s0 != s1).then_some(Around {
            wall_edges: [w0, w1],
            across_edges: [a0, a1],
            sides: [s0, s1],
        })
    }

    /// Takes the edge of `link` out of its two loops; `None` where one has too few left.
    fn lose(&mut self, link: Link) -> Option<()> {
        for lp in link.faces {
            let n = self.left.get_mut(&lp)?;
            *n = n.checked_sub(1).filter(|n| *n >= 3)?;
        }
        Some(())
    }

    /// Puts `flip` of the edge `link` in, which closes at the part `part`; `None` where a face has too few edges left.
    fn take(&mut self, flip: Flip, link: Link, part: f64) -> Option<()> {
        let [a, b] = flip.ends;
        let from = self.corners.get(&a)?.0.at(part);
        let run = flip.q - flip.p;
        let ([w0, w1], [a0, a1]) = (flip.wall_edges, flip.across_edges);
        // The loop of a side is that of its edge beside the corner.
        let side = |x: EdgeId, s: FaceId| self.link(x)?.faces.into_iter().find(|f| f.0 == s);
        let sides = [side(w0, flip.sides[0])?, side(w1, flip.sides[1])?];
        self.lose(link)?;
        for lp in sides {
            *self.left.get_mut(&lp)? += 1;
        }
        for x in [w1, a0] {
            let to = self.link(x)?;
            let ends = flip.leaves(x, to.ends);
            self.edges.insert(x, Some(Link { ends, ..to }));
        }
        let made = Link {
            faces: sides,
            ends: [a, b],
            run: run.normalized()?.as_vec(),
            made: true,
        };
        self.edges.insert(flip.edge, Some(made));
        for (v, to, beside) in [(a, flip.p, [w0, w1]), (b, flip.q, [a0, a1])] {
            let corner = Corner {
                since: part,
                from,
                to,
                still: false,
            };
            self.corners
                .insert(v, (corner, vec![flip.edge, beside[0], beside[1]]));
        }
        self.flips.push(flip);
        Some(())
    }
}

impl Work<'_, '_> {
    /// Follows `flips` on along the edges round them (module docs), and takes those it followed out of them. Nothing
    /// where the ones in `flips` are all there is or it is not told. `vertices` are the corners' new places before any
    /// flip, `settled` what something else takes, `aside` the flips that gave way to one of `flips`.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent; an entity the body lacks.
    pub(super) fn onward(
        &mut self,
        vertices: &BTreeMap<VertexId, Point3>,
        changed: &BTreeSet<EdgeId>,
        mut settled: Settled,
        (flips, aside): (&mut Vec<Flip>, &[Flip]),
    ) -> Result<Followed, LocalError> {
        if self.moves.inset || self.stage == Stage::Step {
            return Ok(Followed::default());
        }
        let mut given = BTreeSet::new();
        for flip in flips.iter() {
            turn(1, self.budget, self.stop)?;
            let flat = flip.curve.is_none() && flip.stop.is_none();
            if flat && self.closing(flip, vertices)?.is_some() {
                given.insert(flip.edge);
            } else {
                settled.corners.extend(flip.ends);
                settled.gone.insert(flip.edge);
            }
        }
        let mut all = given.clone();
        for flip in aside {
            turn(1, self.budget, self.stop)?;
            if flip.curve.is_none() && self.closing(flip, vertices)?.is_some() {
                all.insert(flip.edge);
            }
        }
        let Some(mut way) = self.follow(&all, vertices, changed, &settled)? else {
            return Ok(Followed::default());
        };
        // Nothing more than was given, each flip by itself: they are made as they are.
        let mut ends = BTreeSet::new();
        let apart = (way.flips.iter().flat_map(|f| f.ends)).all(|v| ends.insert(v));
        let made: BTreeSet<EdgeId> = way.flips.iter().map(|f| f.edge).collect();
        if apart && made == given && way.last.is_empty() {
            return Ok(Followed::default());
        }
        let mut squeezed = Vec::with_capacity(way.last.len());
        for e in std::mem::take(&mut way.last) {
            let Some(link) = way.link(e) else { continue };
            let still = |v: &VertexId| way.corners.get(v).is_some_and(|c| c.0.still);
            // A corner that stood still stays where it is.
            let [keep, gone] = match link.ends {
                [a, b] if still(&b) => [b, a],
                ends => ends,
            };
            let at = way.corners.get(&keep).map(|c| c.0.to);
            if let (Some(at), Some(corner)) = (at, way.corners.get_mut(&gone)) {
                corner.0.to = at;
            }
            squeezed.push((e, keep, gone));
        }
        // A new edge runs between its corners as the last flip leaves them.
        let mut made = std::mem::take(&mut way.flips);
        for flip in &mut made {
            let ends = way.link(flip.edge).map(|l| l.ends);
            let at = |v: VertexId| way.corners.get(&v).map(|c| c.0.to);
            if let Some([Some(p), Some(q)]) = ends.map(|e| e.map(at)) {
                (flip.p, flip.q) = (p, q);
            }
        }
        flips.retain(|f| !given.contains(&f.edge));
        Ok(Followed {
            flips: made,
            squeezed,
        })
    }

    /// The flips from `given` on, or `None` where they are not told.
    fn follow(
        &mut self,
        given: &BTreeSet<EdgeId>,
        vertices: &BTreeMap<VertexId, Point3>,
        changed: &BTreeSet<EdgeId>,
        settled: &Settled,
    ) -> Result<Option<Way>, LocalError> {
        let (zone, tol) = (self.res.zone().mm(), self.tol);
        let mut way = Way::default();
        let mut ask: Vec<EdgeId> = given.iter().copied().collect();
        // The edges that close as it stands, and at which part of the move.
        let mut due: BTreeMap<EdgeId, f64> = BTreeMap::new();
        // Not one that a flip made, nor one that something else places an end of or that is not to be asked.
        let free = |work: &Self, e: EdgeId, link: &Link| {
            let held = link.ends.iter().any(|v| settled.corners.contains(v));
            !held && !link.made && (work.passing || changed.contains(&e))
        };
        // perf: five edges asked again for each flip, and the closings there are looked through for the first.
        loop {
            for e in std::mem::take(&mut ask) {
                turn(1, self.budget, self.stop)?;
                due.remove(&e);
                way.last.remove(&e);
                self.read(&mut way, e, &settled.gone)?;
                let Some(link) = way.link(e) else {
                    if given.contains(&e) {
                        return Ok(None);
                    }
                    continue;
                };
                for v in link.ends {
                    self.meet_at(&mut way, v, vertices, &settled.gone)?;
                }
                match way.closes(e, zone, tol) {
                    Some(Closes::At(part)) => drop(due.insert(e, part)),
                    Some(Closes::Never) => {}
                    Some(Closes::Last) => drop(way.last.insert(e)),
                    Some(Closes::Untold) | None => return Ok(None),
                }
            }
            turn(due.len(), self.budget, self.stop)?;
            let first = due.iter().min_by(|a, b| a.1.total_cmp(b.1));
            let Some((&e, &part)) = first else {
                break;
            };
            let Some(link) = way.link(e).filter(|link| free(self, e, link)) else {
                return Ok(None);
            };
            // Its four faces, and its edges at two corners.
            turn(8, self.budget, self.stop)?;
            let Some(flip) = self.flips_there(&way, e, link)? else {
                return Ok(None);
            };
            if self.stage == Stage::Final && self.can_stay(&way, link, &flip)? {
                return Ok(None);
            }
            // Past the fold by a hair, and no edge between the other two faces either: all four meet in one place, as
            // in [`Work::reshape`].
            if flip.p.distance(flip.q) <= zone {
                if way.long(e, 1.0).is_none_or(|long| long < -tol) {
                    return Ok(None);
                }
                due.remove(&e);
                way.last.insert(e);
                continue;
            }
            ask.extend(flip.wall_edges.iter().chain(&flip.across_edges));
            // Another one at a corner of it, with no length left then either: no order is told.
            if ask
                .iter()
                .any(|x| due.contains_key(x) && way.long(*x, part).is_none_or(|l| l <= tol))
            {
                return Ok(None);
            }
            if way.take(flip, link, part).is_none() {
                return Ok(None);
            }
            ask.push(e);
        }
        // What has no length left goes, where it is the only such edge at its corners and its faces keep three edges.
        let mut ends = BTreeSet::new();
        for e in way.last.clone() {
            turn(8, self.budget, self.stop)?;
            let Some(link) = way.link(e).filter(|link| free(self, e, link)) else {
                return Ok(None);
            };
            let alone = link.ends.iter().all(|v| ends.insert(*v));
            if !alone || way.lose(link).is_none() || self.flat_round(&way, e, link)?.is_none() {
                return Ok(None);
            }
        }
        Ok(Some(way))
    }

    /// Whether `flip`, the first at its corners, is one that a move saved before may not have made: one of its sides
    /// stays, the other one passes it, and a face of its edge can run on there ([`Work::can_run_on`]).
    fn can_stay(&mut self, way: &Way, link: Link, flip: &Flip) -> Result<bool, LocalError> {
        let given = |v: &VertexId| way.corners.get(v).is_some_and(|c| c.0.since == 0.0);
        let own = link.faces.map(|f| f.0);
        let moves = |f: &FaceId| self.new.contains_key(f);
        if !link.ends.iter().all(given) {
            return Ok(false);
        }
        let (by, v) = match flip.sides.each_ref().map(moves) {
            [true, false] => (flip.sides[0], flip.ends[1]),
            [false, true] => (flip.sides[1], flip.ends[0]),
            _ => return Ok(false),
        };
        self.can_run_on((flip.edge, own), v, by)
    }

    /// What is round edge `e` as the way so far leaves it, and the new planes of its own two faces and of the two at its
    /// ends; `None` where one is no plane that keeps its direction, or a corner has more than three faces.
    fn flat_round(
        &mut self,
        way: &Way,
        e: EdgeId,
        link: Link,
    ) -> Result<Option<(Around, Planes)>, LocalError> {
        let (Some(around), [Some(a), Some(b)]) = (
            way.around(e, link),
            link.ends.map(|v| way.corners.get(&v).map(|c| c.0)),
        ) else {
            return Ok(None);
        };
        let reach = a.from.distance(b.from) + a.from.distance(a.to) + b.from.distance(b.to);
        let [(w, _), (x, _)] = link.faces;
        let mut planes = Vec::with_capacity(4);
        for f in [w, x, around.sides[0], around.sides[1]] {
            if !self.keeps_its_direction(f, reach)? {
                return Ok(None);
            }
            planes.extend(plane(self.surface_of(f)?));
        }
        Ok(<[_; 4]>::try_from(planes).ok().map(|p| (around, p)))
    }

    /// The flip of edge `e` as the way so far leaves it; `None` where the faces round it do not tell it.
    fn flips_there(
        &mut self,
        way: &Way,
        e: EdgeId,
        link: Link,
    ) -> Result<Option<Flip>, LocalError> {
        let Some((around, planes)) = self.flat_round(way, e, link)? else {
            return Ok(None);
        };
        let [Some(a), Some(b)] = link.ends.map(|v| way.corners.get(&v).map(|c| c.0)) else {
            return Ok(None);
        };
        let Some(flip) = self.flip(e, link.ends, &around, planes, [a.to, b.to]) else {
            return Ok(None);
        };
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<Fin> = edge.fins().collect();
        let &[first, second] = fins.as_slice() else {
            return Ok(None);
        };
        // At a corner that stands still the moved plane may cut a face across behind it instead.
        for (v, corner) in link.ends.into_iter().zip([a, b]) {
            let far = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
            if corner.still && leaves_a_lip(self.body, &flip, [first, second], far) {
                return Ok(None);
            }
        }
        Ok(Some(flip))
    }

    /// Reads edge `e` off the body, where the way has not come to it.
    fn read(
        &mut self,
        way: &mut Way,
        e: EdgeId,
        gone: &BTreeSet<EdgeId>,
    ) -> Result<(), LocalError> {
        if way.edges.contains_key(&e) {
            return Ok(());
        }
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let mut faces = Vec::with_capacity(2);
        for fin in edge.fins() {
            let face = body.face(fin.face).ok_or_else(|| absent(fin.face.into()))?;
            turn(face.loops().len(), self.budget, self.stop)?;
            let uses = face.loops().map(scx_brep::Loop::len).sum();
            turn(uses, self.budget, self.stop)?;
            for (i, lp) in face.loops().enumerate() {
                if lp.uses().any(|u| u.edge().id() == e) {
                    let left = || lp.uses().filter(|u| !gone.contains(&u.edge().id())).count();
                    way.left.entry((fin.face, i)).or_insert_with(left);
                    faces.push((fin.face, i));
                }
            }
        }
        let straight = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        let run = (edge.end().point() - edge.start().point()).normalized();
        let link = match (faces.as_slice(), run) {
            (&[one, two], Some(run)) if straight && one.0 != two.0 => Some(Link {
                faces: [one, two],
                ends: [edge.start().id(), edge.end().id()],
                run: run.as_vec(),
                made: false,
            }),
            _ => None,
        };
        way.edges.insert(e, link);
        Ok(())
    }

    /// Reads corner `v` and the edges at it off the body, where the way has not come to it.
    fn meet_at(
        &mut self,
        way: &mut Way,
        v: VertexId,
        vertices: &BTreeMap<VertexId, Point3>,
        gone: &BTreeSet<EdgeId>,
    ) -> Result<(), LocalError> {
        if way.corners.contains_key(&v) {
            return Ok(());
        }
        let body = self.body;
        let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        turn(vertex.edges().count(), self.budget, self.stop)?;
        let at: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
        for &e in &at {
            self.read(way, e, gone)?;
        }
        let (from, to) = (vertex.point(), vertices.get(&v).copied());
        let corner = Corner {
            since: 0.0,
            from,
            to: to.unwrap_or(from),
            still: to.is_none(),
        };
        way.corners.insert(v, (corner, at));
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, FaceId, VertexId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::super::{LocalError, Work};

    /// The lines `y = m x + c` of an outline's runs.
    type Lines = Vec<[f64; 2]>;

    fn lines(outline: &[[f64; 2]]) -> Lines {
        let line = |w: &[[f64; 2]]| {
            let m = (w[1][1] - w[0][1]) / (w[1][0] - w[0][0]);
            [m, w[0][1] - m * w[0][0]]
        };
        outline.windows(2).map(line).collect()
    }

    /// Run `i` of `l` out by `d`, square to itself.
    fn out(mut l: Lines, i: usize, d: f64) -> Lines {
        l[i][1] += d * (1.0 + l[i][0] * l[i][0]).sqrt();
        l
    }

    fn folds(l: &Lines) -> Vec<f64> {
        let fold = |w: &[[f64; 2]]| (w[1][1] - w[0][1]) / (w[0][0] - w[1][0]);
        l.windows(2).map(fold).collect()
    }

    fn on(l: &Lines, i: usize, x: f64) -> f64 {
        l[i][0] * x + l[i][1]
    }

    /// A bar from x = -15 to 10 under `roof` and behind a wall of two runs. Its corners once the lines are those of
    /// `to`, each where its own faces meet; and the faces of the wall's second run and the roof's run `moved`.
    struct Bar {
        body: Brep,
        places: BTreeMap<VertexId, Point3>,
        moved: [FaceId; 2],
    }

    fn bar([wall, roof]: [&Lines; 2], to: [&Lines; 2], moved: usize) -> Bar {
        let (turn, ridges) = (folds(wall)[0], folds(roof));
        let under = ridges.iter().filter(|x| **x < turn).count();
        // Each corner by the runs it is on, at the moved lines as at the given ones.
        let corners = |[w, r]: [&Lines; 2]| {
            let (fold, over) = (folds(w)[0], folds(r));
            let ends = |i: usize| match i {
                0 => -15.0,
                i if i > over.len() => 10.0,
                i => over[i - 1],
            };
            let mut all = vec![
                Point3::new(-15.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
                Point3::new(10.0, on(w, 1, 10.0), 0.0),
                Point3::new(fold, on(w, 0, fold), 0.0),
                Point3::new(-15.0, on(w, 0, -15.0), 0.0),
            ];
            for i in 0..=r.len() {
                let (x, z) = (ends(i), on(r, i.min(r.len() - 1), ends(i)));
                let run = usize::from(i > under);
                all.extend([Point3::new(x, 0.0, z), Point3::new(x, on(w, run, x), z)]);
            }
            all.push(Point3::new(fold, on(w, 0, fold), on(r, under, fold)));
            all
        };
        let n = roof.len();
        let (back, top, apex) = (|i: usize| 5 + 2 * i, |i: usize| 6 + 2 * i, 7 + 2 * n);
        let mut behind = vec![0, 1];
        behind.extend((0..=n).rev().map(back));
        let mut first = vec![4];
        first.extend((0..=under).map(top));
        first.extend([apex, 3]);
        let mut second = vec![3, apex];
        second.extend((under + 1..=n).map(top));
        second.push(2);
        let mut loops = vec![
            vec![0, 4, 3, 2, 1],
            behind,
            vec![0, back(0), top(0), 4],
            vec![1, 2, top(n), back(n)],
            first,
            second,
        ];
        for i in 0..n {
            let mut run = vec![back(i), back(i + 1), top(i + 1)];
            run.extend((i == under).then_some(apex));
            run.push(top(i));
            loops.push(run);
        }
        let (was, now) = (corners([wall, roof]), corners(to));
        let doc = Document::default();
        let made = scx_make::polyhedron(&was, &loops, &mut PlainCx::new().cx(&doc));
        let body = made.unwrap().body;
        let places = body.vertices().filter_map(|v| {
            let i = was.iter().position(|p| p.distance(v.point()) < 1e-9)?;
            (was[i].distance(now[i]) > 1e-9).then_some((v.id(), now[i]))
        });
        let places = places.collect();
        let facing = |n: Vec3| {
            let mut all = body.faces().filter(|f| {
                f.outward_flat().is_some_and(|(_, out)| {
                    (out - n.normalized().unwrap().as_vec()).length() < 1e-9
                })
            });
            all.next().unwrap().id()
        };
        let moved = [
            facing(Vec3::new(-wall[1][0], 1.0, 0.0)),
            facing(Vec3::new(-roof[moved][0], 0.0, 1.0)),
        ];
        Bar {
            body,
            places,
            moved,
        }
    }

    /// The bar of #4799, its slanted wall out by `wall` and the roof's rising run by `roof`.
    fn given(wall: f64, roof: f64) -> (Bar, [f64; 2]) {
        let w = lines(&[[-15.0, 8.0], [0.0, 8.0], [10.0, 9.5]]);
        let r = lines(&[
            [-20.0, 9.0],
            [-5.0, 9.0],
            [-2.0, 6.0],
            [2.0, 10.0],
            [12.0, 10.0],
        ]);
        let (to, high) = (out(w.clone(), 1, wall), out(r.clone(), 2, roof));
        (bar([&w, &r], [&to, &high], 2), [wall, roof])
    }

    /// The edges that flip in order, and where the corners stand then.
    type Found = (usize, usize, Vec<Point3>);

    fn flips(
        (bar, by): &(Bar, [f64; 2]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Found, LocalError> {
        let (body, mut places) = (&bar.body, bar.places.clone());
        let doc = Document::default();
        let mut work = Work::new(body, doc.resolution(), budget, stop);
        // As for a move of faces, where an edge between two that stay is asked too.
        work.passing = true;
        let (mut changed, mut touched) = (BTreeSet::new(), BTreeSet::new());
        for (&f, &d) in bar.moved.iter().zip(by).filter(|m| *m.1 != 0.0) {
            let face = body.face(f).unwrap();
            let (Surface::Plane(p), (_, out)) = (face.surface(), face.outward_flat().unwrap())
            else {
                unreachable!("a polyhedron's face")
            };
            let (at, z, x) = (p.frame().origin(), p.frame().z(), p.frame().x());
            let to = Frame::new(at + out * d, z.as_vec(), x.as_vec()).unwrap();
            work.new.insert(f, Surface::Plane(Plane::new(to)));
            changed.extend(face.uses().map(|u| u.edge().id()));
        }
        for &v in places.keys() {
            touched.extend(body.vertex(v).unwrap().edges().map(scx_brep::Edge::id));
        }
        touched.extend(&changed);
        let (none, curves) = (BTreeSet::new(), BTreeMap::new());
        let found = work.reshape(&touched, &changed, &mut places, &none, (&curves, None))?;
        let at = found.flips.iter().flat_map(|f| f.ends).map(|v| places[&v]);
        Ok((found.flips.len(), found.in_order.len(), at.collect()))
    }

    fn all(wall: f64, roof: f64) -> Found {
        flips(&given(wall, roof), &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// The wall's corner goes past two folds: the second edge closes only once the first has flipped. Both flip, and
    /// the corner stands under the roof's level run, 9 over the floor.
    #[test]
    fn a_second_edge_flips_after_the_first() {
        let (flips, in_order, at) = all(2.215_106_8, 1.0);
        assert_eq!((flips, in_order), (2, 2));
        let rise = 2.215_106_8 * 1.0225_f64.sqrt();
        let x = -rise / 0.15;
        let fold = -5.0;
        let along = |x: f64| 8.0 + 0.15 * x + rise;
        for to in [
            Point3::new(x, 8.0, 9.0),
            Point3::new(fold, along(fold), 9.0),
        ] {
            assert!(at.iter().any(|p| p.distance(to) < 1e-9), "{to:?} in {at:?}");
        }
    }

    /// The corner stops on the second fold: one edge flips and the next one, with no length left, is squeezed out. The
    /// fold's own corner stays where it was.
    #[test]
    fn a_corner_that_stops_on_a_fold_is_one_with_it() {
        let (flips, in_order, at) = all(0.75 / 1.0225_f64.sqrt(), 1.0);
        assert_eq!((flips, in_order), (1, 2));
        let fold = Point3::new(-5.0, 8.0, 9.0);
        assert!(at.iter().any(|p| p.distance(fold) < 1e-12), "{at:?}");
    }

    /// The wall alone: the first edge is one of two faces that stay, and the upright edge of the walls seems to close too,
    /// far under the floor. It gives way to that one in the first look, and goes first all the same.
    #[test]
    fn the_first_edge_may_be_one_that_gave_way() {
        let (flips, in_order, at) = all(2.215_106_8, 0.0);
        assert_eq!((flips, in_order), (2, 2));
        let corner = Point3::new(-2.215_106_8 * 1.0225_f64.sqrt() / 0.15, 8.0, 9.0);
        assert!(at.iter().any(|p| p.distance(corner) < 1e-9), "{at:?}");
    }

    /// The wall leans the other way and goes in: behind the first fold, a valley, the roof's rising run can run on, and
    /// the flips stay as they were found.
    #[test]
    fn a_face_that_can_run_on_is_left_to_the_caller() {
        let w = lines(&[[-15.0, 8.0], [0.0, 8.0], [10.0, 6.5]]);
        let r = lines(&[
            [-20.0, 9.0],
            [-5.0, 9.0],
            [-2.0, 6.0],
            [2.0, 10.0],
            [12.0, 10.0],
        ]);
        let to = out(w.clone(), 1, -1.0);
        let given = (bar([&w, &r], [&to, &r], 2), [-1.0, 0.0]);
        let (_, in_order, _) = flips(&given, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(in_order, 0);
    }

    /// Past one fold it is one flip, made as it was without this; past none there is none.
    #[test]
    fn one_flip_is_left_to_itself() {
        assert_eq!((all(0.5, 1.0).0, all(0.5, 1.0).1), (1, 0));
        assert_eq!((all(0.2, 1.0).0, all(0.2, 1.0).1), (0, 0));
    }

    /// A roof of ever steeper falls, `n` of them, and a wall that goes in, its corner past them all: what it costs grows
    /// with them.
    #[test]
    fn more_folds_cost_more() {
        let cost = |n: u32| {
            let w = lines(&[[-15.0, 8.0], [0.0, 8.0], [10.0, 6.5]]);
            let (mut x, mut z, step) = (-10.0, 40.0, 9.0 / f64::from(n));
            let mut roof = vec![[-20.0, z], [x, z]];
            for i in 1..=n {
                x += step;
                z -= step * f64::from(i) / f64::from(n);
                roof.push([x, z]);
            }
            roof.push([12.0, z - 2.0 * (12.0 - x)]);
            let r = lines(&roof);
            let to = out(w.clone(), 1, -2.0);
            let last = r.len() - 1;
            let bar = bar([&w, &r], [&to, &r], last);
            let mut budget = Budget::unlimited();
            let (flips, in_order, _) =
                flips(&(bar, [-2.0, 0.0]), &mut budget, &Stop::new()).unwrap();
            assert_eq!((flips, in_order), (n as usize + 1, n as usize + 1));
            budget.used()
        };
        let (few, many) = (cost(3), cost(30));
        assert!(many > 5 * few, "{many} for thirty falls, {few} for three");
    }

    /// Every grant short of the whole cost ends as that, and a stop that is set is heard.
    #[test]
    fn a_short_grant_is_no_answer() {
        let given = given(2.215_106_8, 1.0);
        let mut whole = Budget::unlimited();
        flips(&given, &mut whole, &Stop::new()).unwrap();
        assert!(whole.used() > 0);
        for grant in 0..whole.used() {
            let got = flips(&given, &mut Budget::new(grant), &Stop::new());
            assert!(matches!(&got, Err(e) if e.spent()), "{grant}: {got:?}");
        }
        assert!(flips(&given, &mut Budget::new(whole.used()), &Stop::new()).is_ok());
        let stop = Stop::new();
        stop.set();
        let got = flips(&given, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(LocalError::Stopped)), "{got:?}");
    }
}
